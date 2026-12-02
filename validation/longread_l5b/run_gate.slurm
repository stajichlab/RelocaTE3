#!/usr/bin/bash -l
#SBATCH -p epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=04:00:00
#SBATCH -J rt3-lr-l5b-gate
#SBATCH -o logs/longread_l5b_gate.%j.log
#
# Long-read L5b gate: reference-TE absence (lr-absence) on the simulated Chr3
# absence panel, and the ref_te_boundary filter of lr-place on the L4 short
# panel; the L5 genotype panel is rerun with the filter on (reported).
#
# Three panels, same reference (tests/data/sim_genome/MSU7.Chr3_2M.fa) and
# one annotation (REF_TE_ANNOTATION, the absence panel's RepeatMasker GFF3,
# with FAMILY_MAP mapping its names to TE library families):
#   absence (ABSENCE_PANEL)  : ont-hq and hifi at 30x; 40 annotated copies
#                              deleted (21 homozygous, 19 heterozygous). Each
#                              sample and its reference-only control run
#                              lr-align and lr-absence --annotation (non-TE
#                              classes skipped, the default).
#   short (SHORT_PANEL)      : the L4 short panel (ont-hq 20x, ~4 kb reads).
#                              Sample and control run lr-align ... lr-call,
#                              then lr-place twice: without the annotation
#                              (<set>/) and with --ref-te-annotation
#                              (<set>/flagged/).
#   genotype (GENOTYPE_PANEL): the L5 genotype panel (ont-hq and hifi 30x).
#                              Sample and control run lr-align ... lr-call,
#                              lr-place with --ref-te-annotation, lr-genotype.
# Read sets go to $OUT/<panel>/<platform>_<sample>[_control]/.
#
# Scoring:
#   $OUT/gate.tsv        score_absence.py per absence sample with --control
#                        (label absence:<platform>_<sample>), plus
#                        $OUT/absence/<platform>_<sample>.per_bin.tsv;
#   $OUT/flag_check.tsv  L4 score_placement.py (tiers spanning,clip_only) on
#                        the short sample, unflagged and flagged (labels
#                        short:<set>:unflagged, short:<set>:flagged);
#   $OUT/l5_check.tsv    L5 score_genotypes.py per genotype sample, flagged
#                        (reported; compare docs/2026-11-30-long-read-l5.md).
#
# GATE: PASS when
#   absence panel, 30x row of ont-hq and of hifi: recall >= MIN_RECALL,
#     precision >= MIN_PRECISION, class_accuracy >= MIN_CLASS_ACCURACY,
#     control_called <= MAX_CONTROL_CALLED;
#   flag check, short panel ont-hq 20x: tp(flagged) >= tp(unflagged) (no true
#     site lost) and n_scored - tp (false PASS sites) of the flagged run
#     <= MAX_FLAGGED_FP (0: the L4 run's 6 clip-only false calls are its only
#     false PASS sites, docs/2026-11-26-long-read-l4.md);
# otherwise GATE: FAIL (a missing row or value fails). The script exits 0
# either way: read the verdict from the log.
#
# Partition epyc: the abPOA consensus engine needs AVX2 (it dies with SIGILL
# on the Opteron nodes); --consensus-engine auto falls back to spoa, which is
# slower and needs ~4-5 GB per worker for 11 kb elements, hence 48 GB.
#
# Usage, from the repo root (see validation/longread_l5b/README.md):
#   mkdir -p logs && sbatch validation/longread_l5b/run_gate.slurm
# Overridable: ABSENCE_PANEL, SHORT_PANEL, GENOTYPE_PANEL, GENOME,
# REF_TE_ANNOTATION, FAMILY_MAP, SHORT_TE_LIBRARY, GENOTYPE_TE_LIBRARY, OUT,
# MAX_DIST, MIN_RECALL, MIN_PRECISION, MIN_CLASS_ACCURACY,
# MAX_CONTROL_CALLED, MAX_FLAGGED_FP, CONSENSUS_ENGINE, LONG_TE_MIN
# (environment variables).
#
# Rerun-safe, per stage: each stage is skipped when its output (<set>.lr.bam +
# .bai, <set>.ref_absence.tsv.gz, <set>.signatures.tsv.gz,
# <set>.clusters.tsv.gz, <set>.te_hits.tsv.gz, <set>.calls.tsv.gz,
# <set>.sites.tsv.gz + <set>.te_insertions.fa, <set>.genotypes.tsv.gz)
# exists. A BAM without its .bai or a sites table without its FASTA is
# refused, and so is a skipped stage's output that is older than an input it
# was made from (an earlier stage was rebuilt, or the annotation or family map
# changed), and a skipped absence or flagged sites table whose recorded
# annotation sha256 is not REF_TE_ANNOTATION's (or an unflagged sites table
# that records one): remove the set directory and resubmit.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"

THREADS="${SLURM_CPUS_PER_TASK:-1}"
ABSENCE_PANEL="${ABSENCE_PANEL:-tests/data/longread_absence}"
SHORT_PANEL="${SHORT_PANEL:-tests/data/longread_short}"
GENOTYPE_PANEL="${GENOTYPE_PANEL:-tests/data/longread_genotype}"
GENOME="${GENOME:-tests/data/sim_genome/MSU7.Chr3_2M.fa}"
REF_TE_ANNOTATION="${REF_TE_ANNOTATION:-$ABSENCE_PANEL/config/annotation.gff3}"
FAMILY_MAP="${FAMILY_MAP:-validation/longread_l5b/family_map.tsv}"
SHORT_TE_LIBRARY="${SHORT_TE_LIBRARY:-$SHORT_PANEL/config/te_library.fa}"
GENOTYPE_TE_LIBRARY="${GENOTYPE_TE_LIBRARY:-$GENOTYPE_PANEL/config/te_library.source.fa}"
OUT="${OUT:-validation/longread_l5b/output}"
MAX_DIST="${MAX_DIST:-50}"
MIN_RECALL="${MIN_RECALL:-0.90}"
MIN_PRECISION="${MIN_PRECISION:-0.95}"
MIN_CLASS_ACCURACY="${MIN_CLASS_ACCURACY:-0.90}"
MAX_CONTROL_CALLED="${MAX_CONTROL_CALLED:-0}"
MAX_FLAGGED_FP="${MAX_FLAGGED_FP:-0}"
CONSENSUS_ENGINE="${CONSENSUS_ENGINE:-auto}"
LONG_TE_MIN="${LONG_TE_MIN:-4000}"
GATE_COVERAGE=30
GATE_PLATFORMS=(ont-hq hifi)
SHORT_GATE_PLATFORM=ont-hq
SHORT_GATE_COVERAGE=20
SHORT_TIERS=spanning,clip_only
ABSENCE_SCORER="validation/longread_l5b/score_absence.py"
L4_SCORER="validation/longread_l4/score_placement.py"
GENOTYPE_SCORER="validation/longread_l5/score_genotypes.py"
GATE_TSV="$OUT/gate.tsv"
FLAG_TSV="$OUT/flag_check.tsv"
L5_TSV="$OUT/l5_check.tsv"

echo "[$(date '+%F %T')] RelocaTE3 long-read L5b gate"

# --- checks -----------------------------------------------------------------
command -v pixi >/dev/null 2>&1 || { echo "ERROR: pixi not on PATH" >&2; exit 127; }
for f in "$ABSENCE_PANEL/panel_manifest.tsv" "$ABSENCE_PANEL/truth_absence.tsv" \
  "$SHORT_PANEL/panel_manifest.tsv" "$SHORT_PANEL/truth_events.tsv" \
  "$GENOTYPE_PANEL/panel_manifest.tsv" "$GENOTYPE_PANEL/truth_events.tsv" \
  "$GENOME" "$REF_TE_ANNOTATION" "$FAMILY_MAP" "$SHORT_TE_LIBRARY" \
  "$GENOTYPE_TE_LIBRARY" "$ABSENCE_SCORER" "$L4_SCORER" "$GENOTYPE_SCORER"; do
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
ANNOTATION_SHA="$(sha256sum "$REF_TE_ANNOTATION" | cut -d' ' -f1)"

echo "  host          : $(hostname)"
echo "  job id        : ${SLURM_JOB_ID:-none}"
echo "  cpu model     : ${CPU_MODEL:-unknown}"
echo "  avx2          : $AVX2"
echo "  repo          : $(pwd)"
echo "  commit        : $COMMIT (dirty files: $DIRTY)"
echo "  absence panel : $ABSENCE_PANEL -> $(readlink -f "$ABSENCE_PANEL")"
echo "  short panel   : $SHORT_PANEL -> $(readlink -f "$SHORT_PANEL")"
echo "  genotype panel: $GENOTYPE_PANEL -> $(readlink -f "$GENOTYPE_PANEL")"
echo "  genome        : $GENOME"
echo "  annotation    : $REF_TE_ANNOTATION (sha256 $ANNOTATION_SHA)"
echo "  family map    : $FAMILY_MAP"
echo "  te libraries  : $SHORT_TE_LIBRARY (short), $GENOTYPE_TE_LIBRARY (genotype)"
echo "  out           : $OUT"
echo "  threads       : $THREADS"
echo "  consensus     : $CONSENSUS_ENGINE (requested)"
echo "  max dist      : $MAX_DIST bp (short and genotype scoring)"
echo "  gate          : absence ${GATE_COVERAGE}x ${GATE_PLATFORMS[*]}: recall >=" \
  "$MIN_RECALL, precision >= $MIN_PRECISION, class_accuracy >=" \
  "$MIN_CLASS_ACCURACY, control_called <= $MAX_CONTROL_CALLED; flag check" \
  "short ${SHORT_GATE_COVERAGE}x $SHORT_GATE_PLATFORM: tp not lower," \
  "false PASS sites <= $MAX_FLAGGED_FP"
echo "  version       : $(pixi run --frozen relocaTE3 --version 2>/dev/null || echo unknown)"

mkdir -p "$OUT"

# --- stages -----------------------------------------------------------------
# require_fresh <set dir> <output> <input>...: refuse a skipped stage's output
# that is older than an input it was made from (that input was rebuilt since).
require_fresh() {
  local dir="$1" out="$2" input
  shift 2
  for input in "$@"; do
    if [[ "$out" -ot "$input" ]]; then
      echo "ERROR: $out is older than its input $input (an earlier stage was" \
        "rebuilt or the input changed); remove $dir and resubmit" >&2
      exit 1
    fi
  done
}

# schema_value <table.tsv.gz> <key>: the <key>= value of its schema line.
# "|| true": head closing the pipe early must not fail the script.
schema_value() {
  { gzip -cd "$1" 2>/dev/null || true; } | head -n 1 | tr '\t' '\n' \
    | sed -n "s/^$2=//p"
}

# require_annotation <set dir> <table> <key> <expected sha256 or empty>:
# refuse a skipped table whose recorded annotation sha256 differs.
require_annotation() {
  local dir="$1" table="$2" key="$3" want="$4" got
  got="$(schema_value "$table" "$key")"
  if [[ "$got" != "$want" ]]; then
    echo "ERROR: $table records $key '${got}', expected '${want}'" \
      "(made with another annotation); remove $dir and resubmit" >&2
    exit 1
  fi
}

# align_set <tag> <dir> <set> <platform> <reads>
align_set() {
  local tag="$1" dir="$2" name="$3" platform="$4" reads="$5"
  local bam="$dir/$name.lr.bam"
  # Each stage refuses to overwrite its output and writes it atomically, so
  # an existing output means that stage finished: skip it.
  if [[ -f "$bam" && ! -f "$bam.bai" ]]; then
    echo "ERROR: $bam exists without $bam.bai (interrupted lr-align);" \
      "remove $dir and resubmit" >&2
    exit 1
  fi
  if [[ -f "$bam" ]]; then
    echo "[$(date '+%F %T')] $tag: lr-align skipped ($bam exists)"
    return
  fi
  if [[ ! -f "$reads" ]]; then
    echo "ERROR: missing reads for $tag: $reads" >&2
    exit 1
  fi
  echo "[$(date '+%F %T')] $tag: lr-align ($platform, $reads)"
  pixi run --frozen relocaTE3 lr-align --sample "$name" -o "$dir" \
    --genome "$GENOME" --read-type "$platform" --reads "$reads" \
    --threads "$THREADS"
}

# absence_set <tag> <dir> <set>
absence_set() {
  local tag="$1" dir="$2" name="$3"
  local bam="$dir/$name.lr.bam" absences="$dir/$name.ref_absence.tsv.gz"
  if [[ -f "$absences" ]]; then
    require_fresh "$dir" "$absences" "$bam" "$REF_TE_ANNOTATION"
    require_annotation "$dir" "$absences" annotation_sha256 "$ANNOTATION_SHA"
    echo "[$(date '+%F %T')] $tag: lr-absence skipped ($absences exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-absence"
    pixi run --frozen relocaTE3 lr-absence --sample "$name" -o "$dir" \
      --bam "$bam" --annotation "$REF_TE_ANNOTATION"
  fi
}

# insertion_set <tag> <dir> <set> <platform> <te library>: lr-signatures ...
# lr-call.
insertion_set() {
  local tag="$1" dir="$2" name="$3" platform="$4" library="$5"
  local bam="$dir/$name.lr.bam"
  local sigs="$dir/$name.signatures.tsv.gz"
  local clusters="$dir/$name.clusters.tsv.gz"
  local hits="$dir/$name.te_hits.tsv.gz"
  local calls="$dir/$name.calls.tsv.gz"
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
}

# place_set <tag> <set dir> <set> <te library> <place dir> <flag: yes|no>:
# lr-place on the set's calls into <place dir>; with "yes" the reference TE
# annotation and family map are passed (filter ref_te_boundary).
place_set() {
  local tag="$1" dir="$2" name="$3" library="$4" pdir="$5" flag="$6"
  local sigs="$dir/$name.signatures.tsv.gz"
  local clusters="$dir/$name.clusters.tsv.gz"
  local calls="$dir/$name.calls.tsv.gz"
  local sites="$pdir/$name.sites.tsv.gz"
  local fasta="$pdir/$name.te_insertions.fa"
  local extra=() fresh_inputs=("$calls" "$clusters" "$sigs") want=""
  if [[ "$flag" == "yes" ]]; then
    extra=(--ref-te-annotation "$REF_TE_ANNOTATION" --family-map "$FAMILY_MAP")
    fresh_inputs+=("$REF_TE_ANNOTATION" "$FAMILY_MAP")
    want="$ANNOTATION_SHA"
  fi
  # lr-place writes the FASTA first and the sites table last: the table marks
  # completion, so a table without its FASTA was not made by lr-place.
  if [[ -f "$sites" && ! -f "$fasta" ]]; then
    echo "ERROR: $sites exists without $fasta; remove $dir and resubmit" >&2
    exit 1
  fi
  if [[ -f "$sites" ]]; then
    require_fresh "$dir" "$sites" "${fresh_inputs[@]}"
    require_annotation "$dir" "$sites" ref_te_annotation_sha256 "$want"
    echo "[$(date '+%F %T')] $tag: lr-place (ref_te_boundary $flag) skipped ($sites exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-place (ref_te_boundary $flag," \
      "consensus engine $CONSENSUS_ENGINE)"
    pixi run --frozen relocaTE3 lr-place --sample "$name" -o "$pdir" \
      --calls "$calls" --clusters "$clusters" --signatures "$sigs" \
      --genome "$GENOME" --te-library "$library" \
      --consensus-engine "$CONSENSUS_ENGINE" --threads "$THREADS" "${extra[@]}"
  fi
}

# genotype_set <tag> <set dir> <set>
genotype_set() {
  local tag="$1" dir="$2" name="$3"
  local bam="$dir/$name.lr.bam"
  local sigs="$dir/$name.signatures.tsv.gz"
  local clusters="$dir/$name.clusters.tsv.gz"
  local sites="$dir/$name.sites.tsv.gz"
  local genotypes="$dir/$name.genotypes.tsv.gz"
  if [[ -f "$genotypes" ]]; then
    require_fresh "$dir" "$genotypes" "$sites" "$clusters" "$sigs" "$bam"
    echo "[$(date '+%F %T')] $tag: lr-genotype skipped ($genotypes exists)"
  else
    echo "[$(date '+%F %T')] $tag: lr-genotype"
    pixi run --frozen relocaTE3 lr-genotype --sample "$name" -o "$dir" \
      --sites "$sites" --clusters "$clusters" --signatures "$sigs" --bam "$bam"
  fi
}

# run_set <panel key> <panel dir> <set> <platform> <reads, relative to panel>
run_set() {
  local key="$1" panel="$2" name="$3" platform="$4" reads="$2/$5"
  local dir="$OUT/$key/$name" tag="$key:$name"
  align_set "$tag" "$dir" "$name" "$platform" "$reads"
  case "$key" in
    absence)
      absence_set "$tag" "$dir" "$name"
      ;;
    short)
      insertion_set "$tag" "$dir" "$name" "$platform" "$SHORT_TE_LIBRARY"
      place_set "$tag" "$dir" "$name" "$SHORT_TE_LIBRARY" "$dir" no
      place_set "$tag" "$dir" "$name" "$SHORT_TE_LIBRARY" "$dir/flagged" yes
      ;;
    genotype)
      insertion_set "$tag" "$dir" "$name" "$platform" "$GENOTYPE_TE_LIBRARY"
      place_set "$tag" "$dir" "$name" "$GENOTYPE_TE_LIBRARY" "$dir" yes
      genotype_set "$tag" "$dir" "$name"
      ;;
  esac
  echo "[$(date '+%F %T')] $tag: done"
}

# Manifest columns: sample platform coverage replicate reads control_reads.
# Read on fd 3 so the commands in the loop cannot consume the manifest from
# stdin; "|| [[ -n $sample ]]" keeps a last line without a trailing newline.
# ROWS entries: panel key, panel dir, sample, platform, coverage (tab-separated).
ROWS=()
# run_panel <panel key> <panel dir>
run_panel() {
  local key="$1" panel="$2"
  local n=0 sample platform coverage replicate reads control_reads
  while IFS=$'\t' read -r -u 3 sample platform coverage replicate reads control_reads \
    || [[ -n "$sample" ]]; do
    # A manifest written with CRLF line ends leaves "\r" on the last field.
    control_reads="${control_reads%$'\r'}"
    [[ "$sample" == "sample" || -z "$sample" ]] && continue
    ROWS+=("$key"$'\t'"$panel"$'\t'"$sample"$'\t'"$platform"$'\t'"$coverage")
    n=$((n + 1))
    run_set "$key" "$panel" "${platform}_${sample}" "$platform" "$reads"
    run_set "$key" "$panel" "${platform}_${sample}_control" "$platform" \
      "$control_reads"
  done 3<"$panel/panel_manifest.tsv"
  if [[ $n -eq 0 ]]; then
    echo "ERROR: no rows in $panel/panel_manifest.tsv" >&2
    exit 1
  fi
}

run_panel absence "$ABSENCE_PANEL"
run_panel short "$SHORT_PANEL"
run_panel genotype "$GENOTYPE_PANEL"

# --- scoring ----------------------------------------------------------------
# gate.tsv, flag_check.tsv, l5_check.tsv and each per-bin table are written to
# .tmp and moved into place.
GATE_TMP="$GATE_TSV.tmp"
FLAG_TMP="$FLAG_TSV.tmp"
L5_TMP="$L5_TSV.tmp"
rm -f "$GATE_TMP" "$FLAG_TMP" "$L5_TMP"
GATE_HEADER=(--header)
FLAG_HEADER=(--header)
L5_HEADER=(--header)
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  name="${platform}_${sample}"
  dir="$OUT/$key/$name"
  cdir="$OUT/$key/${name}_control"
  case "$key" in
    absence)
      per_bin="$OUT/$key/$name.per_bin.tsv"
      rm -f "$per_bin.tmp"
      pixi run --frozen python "$ABSENCE_SCORER" \
        --truth "$panel/truth_absence.tsv" \
        --absences "$dir/$name.ref_absence.tsv.gz" \
        --annotation "$REF_TE_ANNOTATION" \
        --control "$cdir/${name}_control.ref_absence.tsv.gz" \
        --label "$key:$name" "${GATE_HEADER[@]}" --per-bin "$per_bin.tmp" >>"$GATE_TMP"
      mv "$per_bin.tmp" "$per_bin"
      GATE_HEADER=()
      ;;
    short)
      for variant in unflagged flagged; do
        sub=""
        [[ "$variant" == "flagged" ]] && sub="/flagged"
        pixi run --frozen python "$L4_SCORER" --truth "$panel/truth_events.tsv" \
          --sites "$dir$sub/$name.sites.tsv.gz" \
          --control "$cdir$sub/${name}_control.sites.tsv.gz" \
          --tiers "$SHORT_TIERS" --max-dist "$MAX_DIST" \
          --te-library "$SHORT_TE_LIBRARY" --long-te-min "$LONG_TE_MIN" \
          --label "$key:$name:$variant" "${FLAG_HEADER[@]}" >>"$FLAG_TMP"
        FLAG_HEADER=()
      done
      ;;
    genotype)
      pixi run --frozen python "$GENOTYPE_SCORER" \
        --truth "$panel/truth_events.tsv" \
        --genotypes "$dir/$name.genotypes.tsv.gz" \
        --control "$cdir/${name}_control.genotypes.tsv.gz" \
        --max-dist "$MAX_DIST" --label "$key:$name" "${L5_HEADER[@]}" >>"$L5_TMP"
      L5_HEADER=()
      ;;
  esac
done
mv "$GATE_TMP" "$GATE_TSV"
mv "$FLAG_TMP" "$FLAG_TSV"
mv "$L5_TMP" "$L5_TSV"

echo
echo "[$(date '+%F %T')] $GATE_TSV"
column -t -s $'\t' "$GATE_TSV"

for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  [[ "$key" == "absence" ]] || continue
  name="${platform}_${sample}"
  echo
  echo "Recall by copy length ($OUT/$key/$name.per_bin.tsv):"
  column -t -s $'\t' "$OUT/$key/$name.per_bin.tsv"
done

echo
echo "[$(date '+%F %T')] $FLAG_TSV (L4 scorer, tiers $SHORT_TIERS)"
column -t -s $'\t' "$FLAG_TSV"

# Sites lr-place flagged ref_te_boundary, per short/genotype set: how many,
# and how many had no other filter (PASS without the flag), by tier.
echo
echo "ref_te_boundary sites (flagged lr-place runs):"
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
  [[ "$key" == "absence" ]] && continue
  for name in "${platform}_${sample}" "${platform}_${sample}_control"; do
    sites="$OUT/$key/$name/$name.sites.tsv.gz"
    [[ "$key" == "short" ]] && sites="$OUT/$key/$name/flagged/$name.sites.tsv.gz"
    printf '  %s: ' "$key:$name"
    pixi run --frozen python -c '
import sys
from collections import Counter
from RelocaTE3.longread.model import FilterReason
from RelocaTE3.longread.tables import read_sites
_, sites = read_sites(sys.argv[1])
flag = FilterReason.REF_TE_BOUNDARY
hit = [s for s in sites if flag in s.call.filters]
only = Counter(s.call.tier.value for s in hit if s.call.filters == (flag,))
print(f"{len(hit)} flagged, {sum(only.values())} otherwise PASS"
      + "".join(f" ({t} {n})" for t, n in sorted(only.items())))
' "$sites" || echo "unreadable"
  done
done

echo
echo "[$(date '+%F %T')] $L5_TSV (reported only; compare docs/2026-11-30-long-read-l5.md)"
column -t -s $'\t' "$L5_TSV"

# --- timing -----------------------------------------------------------------
echo
echo "Per-stage timing (from each timing.tsv; last ok row per stage):"
{
  printf 'set\tstage\twall_s\tmax_rss_mb\trecords_in\trecords_out\tstatus\n'
  for row in "${ROWS[@]}"; do
    IFS=$'\t' read -r key panel sample platform coverage <<<"$row"
    for name in "${platform}_${sample}" "${platform}_${sample}_control"; do
      for timing in "$OUT/$key/$name/timing.tsv" "$OUT/$key/$name/flagged/timing.tsv"; do
        [[ -f "$timing" ]] || continue
        set_label="$key:$name"
        [[ "$timing" == */flagged/timing.tsv ]] && set_label="$key:$name:flagged"
        awk -F'\t' -v OFS='\t' -v set="$set_label" '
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
  done
} | column -t -s $'\t'

# --- verdict ----------------------------------------------------------------
# tsv_value <file> <label> <column>: that column of the label's row.
tsv_value() {
  awk -F'\t' -v set="$2" -v c="$3" '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["label"] == set { print $col[c] }' "$1"
}

VERDICT="PASS"

# check_value <name> <metric> <value> <op> <limit>: op ">=" or "<="; an empty
# value fails.
check_value() {
  local name="$1" metric="$2" value="$3" op="$4" limit="$5"
  if awk -v v="$value" -v o="$op" -v m="$limit" 'BEGIN {
      if (v == "") exit 1
      exit !(o == ">=" ? (v + 0 >= m + 0) : (v + 0 <= m + 0)) }'; then
    echo "  $name: $metric $value $op $limit"
  else
    echo "  $name: $metric ${value:-missing} fails $op $limit"
    VERDICT="FAIL"
  fi
}

echo
echo "Checks:"
for platform in "${GATE_PLATFORMS[@]}"; do
  n_rows=0
  for row in "${ROWS[@]}"; do
    IFS=$'\t' read -r key panel sample row_platform coverage <<<"$row"
    [[ "$key" == "absence" && "$row_platform" == "$platform" \
      && "$coverage" == "$GATE_COVERAGE" ]] || continue
    n_rows=$((n_rows + 1))
    name="absence:${platform}_${sample}"
    for check in "recall:>=:$MIN_RECALL" "precision:>=:$MIN_PRECISION" \
      "class_accuracy:>=:$MIN_CLASS_ACCURACY" "control_called:<=:$MAX_CONTROL_CALLED"; do
      IFS=':' read -r metric op limit <<<"$check"
      check_value "$name" "$metric" "$(tsv_value "$GATE_TSV" "$name" "$metric")" \
        "$op" "$limit"
    done
  done
  if [[ $n_rows -eq 0 ]]; then
    echo "  absence:$platform: no ${GATE_COVERAGE}x row"
    VERDICT="FAIL"
  fi
done

n_rows=0
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r key panel sample row_platform coverage <<<"$row"
  [[ "$key" == "short" && "$row_platform" == "$SHORT_GATE_PLATFORM" \
    && "$coverage" == "$SHORT_GATE_COVERAGE" ]] || continue
  n_rows=$((n_rows + 1))
  name="short:${SHORT_GATE_PLATFORM}_${sample}"
  tp_before="$(tsv_value "$FLAG_TSV" "$name:unflagged" tp)"
  tp_after="$(tsv_value "$FLAG_TSV" "$name:flagged" tp)"
  scored_before="$(tsv_value "$FLAG_TSV" "$name:unflagged" n_scored)"
  scored_after="$(tsv_value "$FLAG_TSV" "$name:flagged" n_scored)"
  fp_before="" fp_after=""
  [[ -n "$tp_before" && -n "$scored_before" ]] && fp_before=$((scored_before - tp_before))
  [[ -n "$tp_after" && -n "$scored_after" ]] && fp_after=$((scored_after - tp_after))
  echo "  $name: false PASS sites ${fp_before:-missing} unflagged ->" \
    "${fp_after:-missing} flagged; tp ${tp_before:-missing} -> ${tp_after:-missing}"
  check_value "$name:flagged" "tp" "$tp_after" ">=" "${tp_before:-NaN}"
  [[ -n "$tp_before" ]] || { echo "  $name:unflagged: tp missing"; VERDICT="FAIL"; }
  check_value "$name:flagged" "false_pass" "$fp_after" "<=" "$MAX_FLAGGED_FP"
done
if [[ $n_rows -eq 0 ]]; then
  echo "  short:$SHORT_GATE_PLATFORM: no ${SHORT_GATE_COVERAGE}x row"
  VERDICT="FAIL"
fi

echo
echo "GATE: $VERDICT"
echo "[$(date '+%F %T')] finished"
exit 0
