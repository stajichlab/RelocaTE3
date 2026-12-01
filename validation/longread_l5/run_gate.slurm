#!/usr/bin/bash -l
#SBATCH -p epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=04:00:00
#SBATCH -J rt3-lr-l5-gate
#SBATCH -o logs/longread_l5_gate.%j.log
#
# Long-read L5 gate: genotype class and allele fraction of lr-genotype, and
# the short-read-format files of lr-export read by `relocaTE3 cohort`, on the
# simulated Chr3 long-read genotype panel.
#
# Two panels, same truth genome:
#   genotype (PANEL)    : ont-hq and hifi at 30x; 200 insertions, 40 each of
#                         homozygous, heterozygous, somatic 10/20/40%. Each
#                         sample runs all eight stages (lr-align ... lr-place,
#                         lr-genotype, lr-export); each reference-only control
#                         runs through lr-genotype.
#   l4 (L4_PANEL)       : the main L4 panel (ont-hq and hifi at 5x and 20x),
#                         sample and control through lr-place, scored with the
#                         L4 scorer: reported only, to confirm the L4 numbers
#                         are unchanged.
# Read sets go to $OUT/<panel>/<platform>_<sample>[_control]/.
# score_genotypes.py scores each genotype-panel sample with its control into
# $OUT/gate.tsv (label genotype:<platform>_<sample>), plus
# $OUT/genotype/<platform>_<sample>.per_group.tsv and .af_calibration.tsv;
# score_placement.py scores each L4-panel sample into $OUT/l4_check.tsv.
# A match is a PASS site within MAX_DIST bp of a truth site naming its family
# (greedy one-to-one, the L3 rule).
#
# Cohort check: `relocaTE3 cohort` on the genotype-panel exports'
# characTErized tables, as NAME=PATH with NAME = <platform>_cov<coverage>x
# (also the lr-export --sample, so the strain column matches), into
# $OUT/cohort/. OK when cohort succeeds, the data rows of
# cohort.characTErized.txt equal the summed data rows of its inputs, and each
# input has as many data rows as its lr-export wrote PASS sites (timing.tsv).
#
# GATE: PASS when
#   genotype panel, 30x row of ont-hq and of hifi:
#     germline_accuracy >= MIN_GERMLINE, af_median_abs_err <= MAX_AF_ERR;
#   the cohort check is OK;
# otherwise GATE: FAIL (a missing row or value fails). The script exits 0
# either way: read the verdict from the log.
#
# Partition epyc: the abPOA consensus engine needs AVX2 (it dies with SIGILL
# on the Opteron nodes); --consensus-engine auto falls back to spoa, which is
# slower and needs ~4-5 GB per worker for 11 kb elements, hence 48 GB.
#
# Usage, from the repo root (see validation/longread_l5/README.md):
#   mkdir -p logs && sbatch validation/longread_l5/run_gate.slurm
# Overridable: PANEL, L4_PANEL, GENOME, TE_LIBRARY, L4_TE_LIBRARY, OUT,
# MAX_DIST, MIN_GERMLINE, MAX_AF_ERR, CONSENSUS_ENGINE, LONG_TE_MIN
# (environment variables).
#
# Rerun-safe, per stage: each stage is skipped when its output (<set>.lr.bam +
# .bai, <set>.signatures.tsv.gz, <set>.clusters.tsv.gz, <set>.te_hits.tsv.gz,
# <set>.calls.tsv.gz, <set>.sites.tsv.gz + <set>.te_insertions.fa,
# <set>.genotypes.tsv.gz, ALL.repeat.all_nonref_insert.characTErized.txt)
# exists. A BAM without its .bai, a sites table without its FASTA, or other
# lr-export files without the characTErized table are refused, and so is a
# skipped stage's output that is older than an input it was made from (an
# earlier stage was rebuilt): remove the set directory and resubmit.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"

THREADS="${SLURM_CPUS_PER_TASK:-1}"
PANEL="${PANEL:-tests/data/longread_genotype}"
L4_PANEL="${L4_PANEL:-tests/data/longread_small}"
GENOME="${GENOME:-tests/data/sim_genome/MSU7.Chr3_2M.fa}"
TE_LIBRARY="${TE_LIBRARY:-$PANEL/config/te_library.source.fa}"
L4_TE_LIBRARY="${L4_TE_LIBRARY:-$L4_PANEL/config/te_library.fa}"
OUT="${OUT:-validation/longread_l5/output}"
MAX_DIST="${MAX_DIST:-50}"
MIN_GERMLINE="${MIN_GERMLINE:-0.90}"
MAX_AF_ERR="${MAX_AF_ERR:-0.10}"
CONSENSUS_ENGINE="${CONSENSUS_ENGINE:-auto}"
LONG_TE_MIN="${LONG_TE_MIN:-4000}"
GATE_COVERAGE=30
GATE_PLATFORMS=(ont-hq hifi)
L4_TIERS=spanning
# lr-export file names, passed explicitly: the short-read defaults.
EXPORT_TARGET=ALL
EXPORT_TE_NAME=repeat
EXPORT_STEM="$EXPORT_TARGET.$EXPORT_TE_NAME.all_nonref_insert"
GENOTYPE_SCORER="validation/longread_l5/score_genotypes.py"
L4_SCORER="validation/longread_l4/score_placement.py"
GATE_TSV="$OUT/gate.tsv"
L4_TSV="$OUT/l4_check.tsv"
COHORT_DIR="$OUT/cohort"

echo "[$(date '+%F %T')] RelocaTE3 long-read L5 gate"

# --- checks -----------------------------------------------------------------
command -v pixi >/dev/null 2>&1 || { echo "ERROR: pixi not on PATH" >&2; exit 127; }
for f in "$PANEL/panel_manifest.tsv" "$PANEL/truth_events.tsv" \
  "$L4_PANEL/panel_manifest.tsv" "$L4_PANEL/truth_events.tsv" \
  "$GENOME" "$TE_LIBRARY" "$L4_TE_LIBRARY" "$GENOTYPE_SCORER" "$L4_SCORER"; do
  if [[ ! -f "$f" ]]; then
    echo "ERROR: missing input: $f" >&2
    exit 1
  fi
done

COMMIT="$(git rev-parse HEAD)"
DIRTY="$(git status --porcelain | wc -l)"
CPU_MODEL="$(awk -F': ' '/^model name/ { print $2; exit }' /proc/cpuinfo 2>/dev/null || true)"
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then
  AVX2="yes"
else
  AVX2="no (abPOA unavailable; auto falls back to spoa)"
fi

echo "  host          : $(hostname)"
echo "  job id        : ${SLURM_JOB_ID:-none}"
echo "  cpu model     : ${CPU_MODEL:-unknown}"
echo "  avx2          : $AVX2"
echo "  repo          : $(pwd)"
echo "  commit        : $COMMIT (dirty files: $DIRTY)"
echo "  genotype panel: $PANEL -> $(readlink -f "$PANEL")"
echo "  l4 panel      : $L4_PANEL -> $(readlink -f "$L4_PANEL")"
echo "  genome        : $GENOME"
echo "  te library    : $TE_LIBRARY (genotype panel)"
echo "  l4 te library : $L4_TE_LIBRARY"
echo "  out           : $OUT"
echo "  threads       : $THREADS"
echo "  consensus     : $CONSENSUS_ENGINE (requested)"
echo "  max dist      : $MAX_DIST bp"
echo "  long te min   : $LONG_TE_MIN bp (l4 check)"
echo "  gate          : ${GATE_COVERAGE}x ${GATE_PLATFORMS[*]}: germline_accuracy >=" \
  "$MIN_GERMLINE, af_median_abs_err <= $MAX_AF_ERR; cohort check OK"
echo "  version       : $(pixi run --frozen relocaTE3 --version 2>/dev/null || echo unknown)"

mkdir -p "$OUT"

# --- per read set -----------------------------------------------------------
# require_fresh <set dir> <output> <input>...: refuse a skipped stage's output
# that is older than an input it was made from (that input was rebuilt since).
require_fresh() {
  local dir="$1" out="$2" input
  shift 2
  for input in "$@"; do
    if [[ "$out" -ot "$input" ]]; then
      echo "ERROR: $out is older than its input $input (an earlier stage was" \
        "rebuilt); remove $dir and resubmit" >&2
      exit 1
    fi
  done
}

# run_set <panel dir> <panel key> <set> <platform> <reads, relative to panel>
#         <te library> <last stage: place|genotype|export> [<export sample>]
run_set() {
  local panel="$1" key="$2" name="$3" platform="$4" reads="$1/$5"
  local library="$6" last="$7" export_sample="${8:-}"
  local dir="$OUT/$key/$name"
  local bam="$dir/$name.lr.bam"
  local sigs="$dir/$name.signatures.tsv.gz"
  local clusters="$dir/$name.clusters.tsv.gz"
  local hits="$dir/$name.te_hits.tsv.gz"
  local calls="$dir/$name.calls.tsv.gz"
  local sites="$dir/$name.sites.tsv.gz"
  local fasta="$dir/$name.te_insertions.fa"
  local genotypes="$dir/$name.genotypes.tsv.gz"
  local characterized="$dir/$EXPORT_STEM.characTErized.txt"
  local tag="$key:$name" f

  # Each stage refuses to overwrite its output and writes it atomically, so
  # an existing output means that stage finished: skip it.
  if [[ -f "$bam" && ! -f "$bam.bai" ]]; then
    echo "ERROR: $bam exists without $bam.bai (interrupted lr-align);" \
      "remove $dir and resubmit" >&2
    exit 1
  fi
  if [[ -f "$bam" ]]; then
    echo "[$(date '+%F %T')] $tag: lr-align skipped ($bam exists)"
  else
    if [[ ! -f "$reads" ]]; then
      echo "ERROR: missing reads for $tag: $reads" >&2
      exit 1
    fi
    echo "[$(date '+%F %T')] $tag: lr-align ($platform, $reads)"
    pixi run --frozen relocaTE3 lr-align --sample "$name" -o "$dir" \
      --genome "$GENOME" --read-type "$platform" --reads "$reads" \
      --threads "$THREADS"
  fi
  if [[ -f "$sigs" ]]; then
    require_fresh "$dir" "$sigs" "$bam"
    echo "[$(date '+%F %T')] $tag: lr-signatures skipped ($sigs exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-signatures"
    pixi run --frozen relocaTE3 lr-signatures --sample "$name" -o "$dir" \
      --bam "$bam" --read-type "$platform" --genome "$GENOME"
  fi
  if [[ -f "$clusters" ]]; then
    require_fresh "$dir" "$clusters" "$sigs"
    echo "[$(date '+%F %T')] $tag: lr-cluster skipped ($clusters exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-cluster"
    pixi run --frozen relocaTE3 lr-cluster --sample "$name" -o "$dir" \
      --signatures "$sigs"
  fi
  if [[ -f "$hits" ]]; then
    require_fresh "$dir" "$hits" "$sigs"
    echo "[$(date '+%F %T')] $tag: lr-annotate skipped ($hits exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-annotate"
    pixi run --frozen relocaTE3 lr-annotate --sample "$name" -o "$dir" \
      --signatures "$sigs" --te-library "$library" --threads "$THREADS"
  fi
  if [[ -f "$calls" ]]; then
    require_fresh "$dir" "$calls" "$clusters" "$sigs" "$hits"
    echo "[$(date '+%F %T')] $tag: lr-call skipped ($calls exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-call"
    pixi run --frozen relocaTE3 lr-call --sample "$name" -o "$dir" \
      --clusters "$clusters" --signatures "$sigs" --te-hits "$hits"
  fi
  # lr-place writes the FASTA first and the sites table last: the table marks
  # completion, so a table without its FASTA was not made by lr-place.
  if [[ -f "$sites" && ! -f "$fasta" ]]; then
    echo "ERROR: $sites exists without $fasta; remove $dir and resubmit" >&2
    exit 1
  fi
  if [[ -f "$sites" ]]; then
    require_fresh "$dir" "$sites" "$calls" "$clusters" "$sigs"
    echo "[$(date '+%F %T')] $tag: lr-place skipped ($sites exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-place (consensus engine $CONSENSUS_ENGINE)"
    pixi run --frozen relocaTE3 lr-place --sample "$name" -o "$dir" \
      --calls "$calls" --clusters "$clusters" --signatures "$sigs" \
      --genome "$GENOME" --te-library "$library" \
      --consensus-engine "$CONSENSUS_ENGINE" --threads "$THREADS"
  fi
  if [[ "$last" == "place" ]]; then
    echo "[$(date '+%F %T')] $tag: done"
    return
  fi
  if [[ -f "$genotypes" ]]; then
    require_fresh "$dir" "$genotypes" "$sites" "$clusters" "$sigs" "$bam"
    echo "[$(date '+%F %T')] $tag: lr-genotype skipped ($genotypes exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-genotype"
    pixi run --frozen relocaTE3 lr-genotype --sample "$name" -o "$dir" \
      --sites "$sites" --clusters "$clusters" --signatures "$sigs" --bam "$bam"
  fi
  if [[ "$last" == "genotype" ]]; then
    echo "[$(date '+%F %T')] $tag: done"
    return
  fi
  # lr-export renames characTErized.txt into place last: it marks completion.
  # Any other export file (or the staging directory) without it is left from
  # an interrupted run, and lr-export would refuse to overwrite it.
  if [[ ! -f "$characterized" ]]; then
    for f in "$dir/.$EXPORT_TARGET.$EXPORT_TE_NAME.lr-export.partial" \
      "$dir/$EXPORT_STEM".*; do
      if [[ -e "$f" || -L "$f" ]]; then
        echo "ERROR: $f exists without $characterized (interrupted" \
          "lr-export); remove $dir and resubmit" >&2
        exit 1
      fi
    done
  fi
  if [[ -f "$characterized" ]]; then
    require_fresh "$dir" "$characterized" "$genotypes"
    echo "[$(date '+%F %T')] $tag: lr-export skipped ($characterized exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-export (sample $export_sample)"
    pixi run --frozen relocaTE3 lr-export --sample "$export_sample" -o "$dir" \
      --genotypes "$genotypes" --genome "$GENOME" --target "$EXPORT_TARGET" \
      --te-name "$EXPORT_TE_NAME"
  fi
  echo "[$(date '+%F %T')] $tag: done"
}

# Manifest columns: sample platform coverage replicate reads control_reads.
# Read on fd 3 so the commands in the loop cannot consume the manifest from
# stdin; "|| [[ -n $sample ]]" keeps a last line without a trailing newline.
# ROWS entries: panel key, panel dir, sample, platform, coverage (tab-separated).
ROWS=()
# run_panel <panel key> <panel dir> <te library> <sample last stage>
#           <control last stage>
run_panel() {
  local key="$1" panel="$2" library="$3" sample_last="$4" control_last="$5"
  local n=0 sample platform coverage replicate reads control_reads
  while IFS=$'\t' read -r -u 3 sample platform coverage replicate reads control_reads \
    || [[ -n "$sample" ]]; do
    # A manifest written with CRLF line ends leaves "\r" on the last field.
    control_reads="${control_reads%$'\r'}"
    [[ "$sample" == "sample" || -z "$sample" ]] && continue
    ROWS+=("$key"$'\t'"$panel"$'\t'"$sample"$'\t'"$platform"$'\t'"$coverage")
    n=$((n + 1))
    run_set "$panel" "$key" "${platform}_${sample}" "$platform" "$reads" \
      "$library" "$sample_last" "${platform}_cov${coverage}x"
    run_set "$panel" "$key" "${platform}_${sample}_control" "$platform" \
      "$control_reads" "$library" "$control_last"
  done 3<"$panel/panel_manifest.tsv"
  if [[ $n -eq 0 ]]; then
    echo "ERROR: no rows in $panel/panel_manifest.tsv" >&2
    exit 1
  fi
}

run_panel genotype "$PANEL" "$TE_LIBRARY" export genotype
run_panel l4 "$L4_PANEL" "$L4_TE_LIBRARY" place place

# --- scoring ----------------------------------------------------------------
# gate.tsv, l4_check.tsv and each per-group and AF-calibration table are
# written to .tmp and moved into place.
GATE_TMP="$GATE_TSV.tmp"
L4_TMP="$L4_TSV.tmp"
rm -f "$GATE_TMP" "$L4_TMP"
GATE_HEADER=(--header)
L4_HEADER=(--header)
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  name="${platform}_${sample}"
  if [[ "$key" == "genotype" ]]; then
    per_group="$OUT/$key/$name.per_group.tsv"
    calibration="$OUT/$key/$name.af_calibration.tsv"
    rm -f "$per_group.tmp" "$calibration.tmp"
    pixi run --frozen python "$GENOTYPE_SCORER" --truth "$panel/truth_events.tsv" \
      --genotypes "$OUT/$key/$name/$name.genotypes.tsv.gz" \
      --control "$OUT/$key/${name}_control/${name}_control.genotypes.tsv.gz" \
      --max-dist "$MAX_DIST" --label "$key:$name" "${GATE_HEADER[@]}" \
      --per-group "$per_group.tmp" --af-calibration "$calibration.tmp" >>"$GATE_TMP"
    mv "$per_group.tmp" "$per_group"
    mv "$calibration.tmp" "$calibration"
    GATE_HEADER=()
  else
    pixi run --frozen python "$L4_SCORER" --truth "$panel/truth_events.tsv" \
      --sites "$OUT/$key/$name/$name.sites.tsv.gz" \
      --control "$OUT/$key/${name}_control/${name}_control.sites.tsv.gz" \
      --tiers "$L4_TIERS" --max-dist "$MAX_DIST" \
      --te-library "$L4_TE_LIBRARY" --long-te-min "$LONG_TE_MIN" \
      --label "$key:$name" "${L4_HEADER[@]}" >>"$L4_TMP"
    L4_HEADER=()
  fi
done
mv "$GATE_TMP" "$GATE_TSV"
mv "$L4_TMP" "$L4_TSV"

echo
echo "[$(date '+%F %T')] $GATE_TSV"
column -t -s $'\t' "$GATE_TSV"

for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  [[ "$key" == "genotype" ]] || continue
  name="${platform}_${sample}"
  echo
  echo "Per-group ($OUT/$key/$name.per_group.tsv):"
  column -t -s $'\t' "$OUT/$key/$name.per_group.tsv"
  echo
  echo "AF calibration, expected_vaf vs called AF ($OUT/$key/$name.af_calibration.tsv):"
  column -t -s $'\t' "$OUT/$key/$name.af_calibration.tsv"
done

echo
echo "[$(date '+%F %T')] $L4_TSV (reported only; compare docs/2026-11-26-long-read-l4.md)"
column -t -s $'\t' "$L4_TSV"

# --- cohort check -----------------------------------------------------------
# data_rows <file>: non-empty lines after the header.
data_rows() {
  awk 'NR > 1 && $0 != "" { n++ } END { print n + 0 }' "$1"
}

# export_records <timing.tsv>: records_out of the last ok lr-export row.
export_records() {
  awk -F'\t' '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["stage"] == "lr-export" && $col["status"] == "ok" { v = $col["records_out"] }
    END { print v }' "$1"
}

echo
echo "[$(date '+%F %T')] cohort check ($COHORT_DIR)"
COHORT_OK="OK"
COHORT_ARGS=()
EXPECTED=0
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  [[ "$key" == "genotype" ]] || continue
  name="${platform}_${sample}"
  table="$OUT/$key/$name/$EXPORT_STEM.characTErized.txt"
  if [[ ! -f "$table" || ! -f "$OUT/$key/$name/timing.tsv" ]]; then
    echo "  missing $table or its timing.tsv"
    COHORT_OK="FAIL"
    continue
  fi
  n="$(data_rows "$table")"
  pass="$(export_records "$OUT/$key/$name/timing.tsv")"
  echo "  input ${platform}_cov${coverage}x=$table: $n data rows;" \
    "lr-export PASS sites ${pass:-missing}"
  if [[ "$n" != "$pass" ]]; then
    echo "  input ${platform}_cov${coverage}x: data rows $n != PASS sites ${pass:-missing}"
    COHORT_OK="FAIL"
  fi
  EXPECTED=$((EXPECTED + n))
  COHORT_ARGS+=("${platform}_cov${coverage}x=$table")
done
if [[ ${#COHORT_ARGS[@]} -lt 2 ]]; then
  echo "  fewer than two genotype-panel exports (${#COHORT_ARGS[@]})"
  COHORT_OK="FAIL"
fi
# cohort replaces its own earlier outputs atomically (cohort.py); a failure
# fails the check, not the script.
if pixi run --frozen relocaTE3 cohort -i "${COHORT_ARGS[@]}" -o "$COHORT_DIR"; then
  GOT="$(data_rows "$COHORT_DIR/cohort.characTErized.txt")"
  if [[ "$GOT" == "$EXPECTED" ]]; then
    echo "  cohort.characTErized.txt: $GOT data rows == $EXPECTED (sum of inputs)"
  else
    echo "  cohort.characTErized.txt: $GOT data rows != $EXPECTED (sum of inputs)"
    COHORT_OK="FAIL"
  fi
else
  echo "  relocaTE3 cohort failed (exit $?)"
  COHORT_OK="FAIL"
fi
echo "COHORT CHECK: $COHORT_OK"

# --- consensus engine and timing --------------------------------------------
# sites_engine <sites file>: the consensus_engine= value of its schema line.
# "|| true": head closing the pipe early must not fail the script.
sites_engine() {
  { gzip -cd "$1" 2>/dev/null || true; } | head -n 1 | tr '\t' '\n' \
    | sed -n 's/^consensus_engine=//p'
}

echo
echo "Consensus engine used (from each sites file's schema line):"
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  for name in "${platform}_${sample}" "${platform}_${sample}_control"; do
    engine="$(sites_engine "$OUT/$key/$name/$name.sites.tsv.gz")"
    echo "  $key:$name: ${engine:-unknown}"
  done
done

echo
echo "Per-stage timing (from each set's timing.tsv; last ok row per stage):"
{
  printf 'set\tstage\twall_s\tmax_rss_mb\trecords_in\trecords_out\tstatus\n'
  for row in "${ROWS[@]}"; do
    IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
    for name in "${platform}_${sample}" "${platform}_${sample}_control"; do
      timing="$OUT/$key/$name/timing.tsv"
      [[ -f "$timing" ]] || continue
      awk -F'\t' -v OFS='\t' -v set="$key:$name" '
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        $col["status"] != "ok" { next }  # e.g. FileExistsError rows from reruns
        { last[$col["stage"]] = set OFS $col["stage"] OFS $col["wall_s"] OFS \
            $col["max_rss_mb"] OFS $col["records_in"] OFS $col["records_out"] \
            OFS $col["status"]; order[$col["stage"]] = NR }
        END {
          n = 0
          for (s in order) keys[++n] = s
          for (i = 1; i <= n; i++)
            for (j = i + 1; j <= n; j++)
              if (order[keys[j]] < order[keys[i]]) { t = keys[i]; keys[i] = keys[j]; keys[j] = t }
          for (i = 1; i <= n; i++) print last[keys[i]]
        }' "$timing"
    done
  done
} | column -t -s $'\t'

# --- verdict ----------------------------------------------------------------
# gate_value <label> <column>: that column of the label's gate.tsv row.
gate_value() {
  awk -F'\t' -v set="$1" -v c="$2" '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["label"] == set { print $col[c] }' "$GATE_TSV"
}

VERDICT="PASS"

# check_rows <panel key> <platform> <metric:op:limit>...: every row of that
# panel and platform at GATE_COVERAGE must meet each check (op ">=" or "<=");
# no such row, or an empty value -> FAIL.
check_rows() {
  local key="$1" platform="$2" n_rows=0 row row_key panel sample row_platform
  local coverage name check metric op limit value
  shift 2
  for row in "${ROWS[@]}"; do
    IFS=$'\t' read -r row_key panel sample row_platform coverage <<<"$row"
    [[ "$row_key" == "$key" && "$row_platform" == "$platform" \
      && "$coverage" == "$GATE_COVERAGE" ]] || continue
    n_rows=$((n_rows + 1))
    name="$key:${platform}_${sample}"
    for check in "$@"; do
      IFS=':' read -r metric op limit <<<"$check"
      value="$(gate_value "$name" "$metric")"
      if awk -v v="$value" -v o="$op" -v m="$limit" 'BEGIN {
          if (v == "") exit 1
          exit !(o == ">=" ? (v + 0 >= m + 0) : (v + 0 <= m + 0)) }'; then
        echo "  $name: $metric $value $op $limit"
      else
        echo "  $name: $metric ${value:-missing} fails $op $limit"
        VERDICT="FAIL"
      fi
    done
  done
  if [[ $n_rows -eq 0 ]]; then
    echo "  $key:$platform: no ${GATE_COVERAGE}x row"
    VERDICT="FAIL"
  fi
}

echo
echo "Checks:"
for platform in "${GATE_PLATFORMS[@]}"; do
  check_rows genotype "$platform" "germline_accuracy:>=:$MIN_GERMLINE" \
    "af_median_abs_err:<=:$MAX_AF_ERR"
done
echo "  cohort check: $COHORT_OK"
[[ "$COHORT_OK" == "OK" ]] || VERDICT="FAIL"

echo
echo "GATE: $VERDICT"
echo "[$(date '+%F %T')] finished"
exit 0
