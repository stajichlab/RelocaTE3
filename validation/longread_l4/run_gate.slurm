#!/usr/bin/bash -l
#SBATCH -p epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=04:00:00
#SBATCH -J rt3-lr-l4-gate
#SBATCH -o logs/longread_l4_gate.%j.log
#
# Long-read L4 gate: exact placement (breakpoint and TSD) of lr-align ->
# lr-signatures -> lr-cluster -> lr-annotate -> lr-call -> lr-place on the
# simulated Chr3 long-read panels.
#
# Two panels, same truth genome and TE library:
#   main  (PANEL)       : ont-hq and hifi at 5x and 20x; spanning calls scored.
#   short (SHORT_PANEL) : ont-hq 20x, ~4 kb reads; spanning and clip-only
#                         calls scored.
# For each panel_manifest.tsv row, the sample reads and the reference-only
# control reads are each run through the six stages into
# $OUT/<panel>/<platform>_<sample>[_control]/, then score_placement.py scores
# each sample's sites with its control into $OUT/gate.tsv (label
# <panel>:<platform>_<sample>), plus $OUT/<panel>/<platform>_<sample>.per_family.tsv
# and .tsd_lengths.tsv. A match is a PASS site of a scored tier within
# MAX_DIST bp of a truth site naming its family (greedy one-to-one).
#
# GATE: PASS when
#   main panel, 20x row of ont-hq and of hifi: recall >= MIN_RECALL,
#     precision >= MIN_PRECISION, bp_exact_rate >= MIN_BP_EXACT,
#     tsd_exact_rate >= MIN_TSD_EXACT;
#   short panel, ont-hq 20x row: recall >= MIN_SHORT_RECALL,
#     precision >= MIN_SHORT_PRECISION;
# otherwise GATE: FAIL (a missing row fails). The script exits 0 either way:
# read the verdict from the log.
#
# Partition epyc: the abPOA consensus engine needs AVX2 (it dies with SIGILL
# on the Opteron nodes); --consensus-engine auto falls back to spoa, which is
# slower and needs ~4-5 GB per worker for 11 kb elements, hence 48 GB.
#
# Usage, from the repo root (see validation/longread_l4/README.md):
#   mkdir -p logs && sbatch validation/longread_l4/run_gate.slurm
# Overridable: PANEL, SHORT_PANEL, GENOME, TE_LIBRARY, OUT, MAX_DIST,
# MIN_RECALL, MIN_PRECISION, MIN_BP_EXACT, MIN_TSD_EXACT, MIN_SHORT_RECALL,
# MIN_SHORT_PRECISION, CONSENSUS_ENGINE, LONG_TE_MIN (environment variables).
#
# Rerun-safe, per stage: each stage is skipped when its output (<set>.lr.bam +
# .bai, <set>.signatures.tsv.gz, <set>.clusters.tsv.gz, <set>.te_hits.tsv.gz,
# <set>.calls.tsv.gz, <set>.sites.tsv.gz + <set>.te_insertions.fa) exists. A
# BAM without its .bai or a sites table without its FASTA is refused, and so
# is a skipped stage's output that is older than an input it was made from (an
# earlier stage was rebuilt): remove the set directory and resubmit.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"

THREADS="${SLURM_CPUS_PER_TASK:-1}"
PANEL="${PANEL:-tests/data/longread_small}"
SHORT_PANEL="${SHORT_PANEL:-tests/data/longread_short}"
GENOME="${GENOME:-tests/data/sim_genome/MSU7.Chr3_2M.fa}"
TE_LIBRARY="${TE_LIBRARY:-$PANEL/config/te_library.fa}"
OUT="${OUT:-validation/longread_l4/output}"
MAX_DIST="${MAX_DIST:-50}"
MIN_RECALL="${MIN_RECALL:-0.95}"
MIN_PRECISION="${MIN_PRECISION:-0.95}"
MIN_BP_EXACT="${MIN_BP_EXACT:-0.90}"
MIN_TSD_EXACT="${MIN_TSD_EXACT:-0.90}"
MIN_SHORT_RECALL="${MIN_SHORT_RECALL:-0.80}"
MIN_SHORT_PRECISION="${MIN_SHORT_PRECISION:-0.95}"
CONSENSUS_ENGINE="${CONSENSUS_ENGINE:-auto}"
LONG_TE_MIN="${LONG_TE_MIN:-4000}"
GATE_COVERAGE=20
GATE_PLATFORMS=(ont-hq hifi)
SHORT_GATE_PLATFORM=ont-hq
MAIN_TIERS=spanning
SHORT_TIERS=spanning,clip_only
SCORER="validation/longread_l4/score_placement.py"
GATE_TSV="$OUT/gate.tsv"

echo "[$(date '+%F %T')] RelocaTE3 long-read L4 gate"

# --- checks -----------------------------------------------------------------
command -v pixi >/dev/null 2>&1 || { echo "ERROR: pixi not on PATH" >&2; exit 127; }
for f in "$PANEL/panel_manifest.tsv" "$PANEL/truth_events.tsv" \
  "$SHORT_PANEL/panel_manifest.tsv" "$SHORT_PANEL/truth_events.tsv" \
  "$GENOME" "$TE_LIBRARY" "$SCORER"; do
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
echo "  main panel    : $PANEL -> $(readlink -f "$PANEL")"
echo "  short panel   : $SHORT_PANEL -> $(readlink -f "$SHORT_PANEL")"
echo "  genome        : $GENOME"
echo "  te library    : $TE_LIBRARY"
echo "  out           : $OUT"
echo "  threads       : $THREADS"
echo "  consensus     : $CONSENSUS_ENGINE (requested)"
echo "  max dist      : $MAX_DIST bp"
echo "  long te min   : $LONG_TE_MIN bp"
echo "  main gate     : ${GATE_COVERAGE}x ${GATE_PLATFORMS[*]}: recall >= $MIN_RECALL," \
  "precision >= $MIN_PRECISION, bp_exact_rate >= $MIN_BP_EXACT," \
  "tsd_exact_rate >= $MIN_TSD_EXACT (tiers $MAIN_TIERS)"
echo "  short gate    : ${GATE_COVERAGE}x $SHORT_GATE_PLATFORM: recall >= $MIN_SHORT_RECALL," \
  "precision >= $MIN_SHORT_PRECISION (tiers $SHORT_TIERS)"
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
run_set() {
  local panel="$1" key="$2" name="$3" platform="$4" reads="$1/$5"
  local dir="$OUT/$key/$name"
  local bam="$dir/$name.lr.bam"
  local sigs="$dir/$name.signatures.tsv.gz"
  local clusters="$dir/$name.clusters.tsv.gz"
  local hits="$dir/$name.te_hits.tsv.gz"
  local calls="$dir/$name.calls.tsv.gz"
  local sites="$dir/$name.sites.tsv.gz"
  local fasta="$dir/$name.te_insertions.fa"
  local tag="$key:$name"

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
      --signatures "$sigs" --te-library "$TE_LIBRARY" --threads "$THREADS"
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
      --genome "$GENOME" --te-library "$TE_LIBRARY" \
      --consensus-engine "$CONSENSUS_ENGINE" --threads "$THREADS"
  fi
  echo "[$(date '+%F %T')] $tag: done"
}

# Manifest columns: sample platform coverage replicate reads control_reads.
# Read on fd 3 so the commands in the loop cannot consume the manifest from
# stdin; "|| [[ -n $sample ]]" keeps a last line without a trailing newline.
# ROWS entries: panel key, panel dir, sample, platform, coverage (tab-separated).
ROWS=()
# run_panel <panel key> <panel dir>
run_panel() {
  local key="$1" panel="$2" n=0
  local sample platform coverage replicate reads control_reads
  while IFS=$'\t' read -r -u 3 sample platform coverage replicate reads control_reads \
    || [[ -n "$sample" ]]; do
    [[ "$sample" == "sample" || -z "$sample" ]] && continue
    ROWS+=("$key"$'\t'"$panel"$'\t'"$sample"$'\t'"$platform"$'\t'"$coverage")
    n=$((n + 1))
    run_set "$panel" "$key" "${platform}_${sample}" "$platform" "$reads"
    run_set "$panel" "$key" "${platform}_${sample}_control" "$platform" "$control_reads"
  done 3<"$panel/panel_manifest.tsv"
  if [[ $n -eq 0 ]]; then
    echo "ERROR: no rows in $panel/panel_manifest.tsv" >&2
    exit 1
  fi
}

run_panel main "$PANEL"
run_panel short "$SHORT_PANEL"

# --- scoring ----------------------------------------------------------------
# gate.tsv, each per-family table and each TSD-length table are written to
# .tmp and moved into place.
TMP="$GATE_TSV.tmp"
rm -f "$TMP"
HEADER=(--header)
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  name="${platform}_${sample}"
  tiers="$MAIN_TIERS"
  [[ "$key" == "short" ]] && tiers="$SHORT_TIERS"
  per_family="$OUT/$key/$name.per_family.tsv"
  tsd_lengths="$OUT/$key/$name.tsd_lengths.tsv"
  rm -f "$per_family.tmp" "$tsd_lengths.tmp"
  pixi run --frozen python "$SCORER" --truth "$panel/truth_events.tsv" \
    --sites "$OUT/$key/$name/$name.sites.tsv.gz" \
    --control "$OUT/$key/${name}_control/${name}_control.sites.tsv.gz" \
    --tiers "$tiers" --max-dist "$MAX_DIST" \
    --te-library "$TE_LIBRARY" --long-te-min "$LONG_TE_MIN" \
    --label "$key:$name" "${HEADER[@]}" \
    --per-family "$per_family.tmp" --tsd-lengths "$tsd_lengths.tmp" >>"$TMP"
  mv "$per_family.tmp" "$per_family"
  mv "$tsd_lengths.tmp" "$tsd_lengths"
  HEADER=()
done
mv "$TMP" "$GATE_TSV"

echo
echo "[$(date '+%F %T')] $GATE_TSV"
column -t -s $'\t' "$GATE_TSV"

for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  name="${platform}_${sample}"
  echo
  echo "Per-family ($OUT/$key/$name.per_family.tsv):"
  column -t -s $'\t' "$OUT/$key/$name.per_family.tsv"
  echo
  echo "TSD lengths, truth vs called ($OUT/$key/$name.tsd_lengths.tsv):"
  column -t -s $'\t' "$OUT/$key/$name.tsd_lengths.tsv"
done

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

# check_rows <panel key> <platform> <metric:min>...: every row of that panel
# and platform at GATE_COVERAGE must meet each metric's minimum; none -> FAIL.
check_rows() {
  local key="$1" platform="$2" n_rows=0 row row_key panel sample row_platform
  local coverage name check metric min value
  shift 2
  for row in "${ROWS[@]}"; do
    IFS=$'\t' read -r row_key panel sample row_platform coverage <<<"$row"
    [[ "$row_key" == "$key" && "$row_platform" == "$platform" \
      && "$coverage" == "$GATE_COVERAGE" ]] || continue
    n_rows=$((n_rows + 1))
    name="$key:${platform}_${sample}"
    for check in "$@"; do
      metric="${check%%:*}"
      min="${check#*:}"
      value="$(gate_value "$name" "$metric")"
      if awk -v v="$value" -v m="$min" 'BEGIN { exit !(v != "" && v + 0 >= m + 0) }'; then
        echo "  $name: $metric $value >= $min"
      else
        echo "  $name: $metric ${value:-missing} < $min"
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
  check_rows main "$platform" "recall:$MIN_RECALL" "precision:$MIN_PRECISION" \
    "bp_exact_rate:$MIN_BP_EXACT" "tsd_exact_rate:$MIN_TSD_EXACT"
done
check_rows short "$SHORT_GATE_PLATFORM" "recall:$MIN_SHORT_RECALL" \
  "precision:$MIN_SHORT_PRECISION"

echo
echo "GATE: $VERDICT"
echo "[$(date '+%F %T')] finished"
exit 0
