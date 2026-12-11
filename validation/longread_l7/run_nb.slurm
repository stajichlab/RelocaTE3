#!/usr/bin/bash -l
#SBATCH -p epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=48:00:00
#SBATCH -J rt3-lr-l7-nb
#SBATCH -o logs/longread_l7_nb.%j.log
#
# Long-read L7 gate 3: a full real whole-genome run on THIS checkout, from
# FASTQ (plans/2026-12-09-long-read-l7-design.md, "Gate"). Sample NB (rice
# Nipponbare, the reference line), ONT, 45 GB FASTQ, mPing library, MSU7
# genome and its RepeatMasker .out:
#   /usr/bin/time -v relocaTE3 run-all --read-type ont-hq -1 READS -g GENOME
#     -T TE_LIBRARY --repeatmasker ANNOTATION --te-name mPing
#     --consensus-engine abpoa -n NB -o $OUT/NB --threads 8
# Before L7 this run ran out of memory in lr-place (~101 GB peak) and spent
# 22 h 40 min in lr-genotype; L7 should finish inside 48 GB.
#
# Reported at the end: per-stage wall time, peak RSS and status from
# $OUT/NB/longread/timing.tsv and $OUT/NB/results/timing.tsv; the whole run's
# wall time and peak RSS (/usr/bin/time -v, $OUT/run_all.time.txt); the
# number of PASS insertions (data rows of
# results/ALL.mPing.all_nonref_insert.characTErized.txt; the previous run,
# with the duplicate-signature fix, had 4); the sites / genotypes rows and how
# many are skipped / not_genotyped; the ref_absence rows (unannotated rows are
# not genotyped).
#
# Last line: `NB RUN: COMPLETED` (exit 0) or `NB RUN: FAILED (exit N)` (the
# script exits N).
#
# Partition epyc: abPOA needs AVX2; the script stops on a node without it.
# The genome must already be indexable in place (MSU_r7.fa.fai exists).
#
# Usage, from the repo root (see validation/longread_l7/README.md):
#   mkdir -p logs && sbatch validation/longread_l7/run_nb.slurm
# Overridable (environment variables): READS, GENOME, TE_LIBRARY, ANNOTATION,
# TE_NAME, READ_TYPE, SAMPLE, OUT, CONSENSUS_ENGINE, DRY_RUN.
# DRY_RUN=1 checks the inputs and prints the command without running it.
#
# Not rerun-safe by design: an existing non-empty OUT is refused, so every
# measurement is from one clean run. Move OUT aside (or set OUT) to rerun.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
REPO="$(pwd)"

THREADS="${SLURM_CPUS_PER_TASK:-8}"
READS="${READS:-/rhome/nmath020/bigdata/nanopore_data/UCD_03.16.2026_EG4_NB/concat_fq/NB.ont.fq.gz}"
GENOME="${GENOME:-/bigdata/stajichlab/nmath020/pop2_and_pop3_analysis/find_TE/genome/MSU_r7.fa}"
TE_LIBRARY="${TE_LIBRARY:-/bigdata/wesslerlab/shared/Rice/Nathan/rice/make_simulated_genome/make_simulation_new/input/TE_lib/mping_superfam_header.fa}"
ANNOTATION="${ANNOTATION:-/bigdata/stajichlab/nmath020/pop2_and_pop3_analysis/find_TE/repeatmasker/test2_5.11.25/MSU_r7.fa.out}"
TE_NAME="${TE_NAME:-mPing}"
READ_TYPE="${READ_TYPE:-ont-hq}"
SAMPLE="${SAMPLE:-NB}"
OUT="${OUT:-/bigdata/stajichlab/nmath020/relocate3_l7_nb}"
CONSENSUS_ENGINE="${CONSENSUS_ENGINE:-abpoa}"
DRY_RUN="${DRY_RUN:-0}"
TARGET=ALL
STEM="$TARGET.$TE_NAME.all_nonref_insert"

echo "[$(date '+%F %T')] RelocaTE3 long-read L7 real NB run (this checkout, from FASTQ)"

# --- checks -----------------------------------------------------------------
command -v pixi >/dev/null 2>&1 || { echo "ERROR: pixi not on PATH" >&2; exit 127; }
if [[ ! -x /usr/bin/time ]]; then
  echo "ERROR: /usr/bin/time not found (needed for peak RSS)" >&2
  exit 127
fi
for f in "$READS" "$GENOME" "$TE_LIBRARY" "$ANNOTATION"; do
  if [[ ! -f "$f" ]]; then
    echo "ERROR: missing input: $f" >&2
    exit 1
  fi
done
case "$CONSENSUS_ENGINE" in
  abpoa|spoa) ;;
  *) echo "ERROR: CONSENSUS_ENGINE must be abpoa or spoa, got '$CONSENSUS_ENGINE'" >&2
     exit 1 ;;
esac
OUT_ABS="$(realpath -m "$OUT")"
if [[ -e "$OUT_ABS" && ! -d "$OUT_ABS" ]]; then
  echo "ERROR: OUT $OUT_ABS exists and is not a directory" >&2
  exit 1
fi
if [[ -d "$OUT_ABS" && -n "$(ls -A "$OUT_ABS")" ]]; then
  echo "ERROR: OUT $OUT_ABS is not empty; move it aside or set OUT (each" \
    "measurement must come from one clean run)" >&2
  exit 1
fi

COMMIT="$(git rev-parse HEAD 2>/dev/null || echo unknown)"
DIRTY="$(git status --porcelain 2>/dev/null | wc -l)"
CPU_MODEL="$(awk -F': ' '/^model name/ { print $2; exit }' /proc/cpuinfo 2>/dev/null || true)"
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then AVX2="yes"; else AVX2="no"; fi

echo "  host          : $(hostname)"
echo "  job id        : ${SLURM_JOB_ID:-none}"
echo "  job memory    : ${SLURM_MEM_PER_NODE:-unknown} MB"
echo "  cpu model     : ${CPU_MODEL:-unknown}"
echo "  avx2          : $AVX2"
echo "  repo          : $REPO"
echo "  commit        : $COMMIT (dirty files: $DIRTY)"
echo "  reads         : $READS ($(du -h "$READS" | cut -f1))"
echo "  genome        : $GENOME"
echo "  te library    : $TE_LIBRARY"
echo "  annotation    : $ANNOTATION"
echo "  te name       : $TE_NAME"
echo "  read type     : $READ_TYPE"
echo "  sample        : $SAMPLE"
echo "  consensus     : $CONSENSUS_ENGINE (pinned)"
echo "  threads       : $THREADS"
echo "  out           : $OUT_ABS"
[[ "$DRY_RUN" == 1 ]] && echo "  dry run       : the command is printed, not run"

if [[ "$CONSENSUS_ENGINE" == abpoa && "$AVX2" != yes && "$DRY_RUN" != 1 ]]; then
  echo "ERROR: abPOA needs AVX2 and this node has none; submit to epyc" >&2
  exit 1
fi

show() {
  local w out=()
  for w in "$@"; do
    if [[ "$w" =~ ^[A-Za-z0-9_./:=,@%+-]+$ ]]; then out+=("$w"); else out+=("$(printf '%q' "$w")"); fi
  done
  echo "  + ${out[*]}"
}

DIR="$OUT_ABS/$SAMPLE"
TIME_FILE="$OUT_ABS/run_all.time.txt"
CMD=(/usr/bin/time -v -o "$TIME_FILE" pixi run --frozen relocaTE3 run-all
  --read-type "$READ_TYPE" -1 "$READS" -g "$GENOME" -T "$TE_LIBRARY"
  --repeatmasker "$ANNOTATION" --te-name "$TE_NAME" --target "$TARGET"
  --consensus-engine "$CONSENSUS_ENGINE" -n "$SAMPLE" -o "$DIR" --threads "$THREADS")

echo
echo "[$(date '+%F %T')] run-all"
show "${CMD[@]}"
if [[ "$DRY_RUN" == 1 ]]; then
  echo
  echo "NB RUN: DRY RUN (nothing run)"
  exit 0
fi
mkdir -p "$OUT_ABS"
echo "  version       : $(pixi run --frozen relocaTE3 --version 2>/dev/null || echo unknown)"
status=0
"${CMD[@]}" || status=$?
echo "[$(date '+%F %T')] run-all exited $status"

# --- summary ----------------------------------------------------------------
# timing_rows <timing.tsv>: stage, wall (s and h:mm:ss), peak RSS, status,
# by column name.
timing_rows() {
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    { w = $col["wall_s"]; printf "  %-14s %10.1f s  %3d:%02d:%02d  %9s MB  %s\n",
        $col["stage"], w, int(w / 3600), int(w % 3600 / 60), int(w % 60),
        $col["max_rss_mb"], $col["status"] }' "$1"
}
# table_rows <table.tsv.gz> <column> <value>: "rows=N <value>=K".
table_rows() {
  gzip -cd "$1" | awk -F'\t' -v c="$2" -v v="$3" '
    NR == 1 { next }
    NR == 2 { for (i = 1; i <= NF; i++) if ($i == c) k = i; next }
    NF { n++; if ($k == v) m++ }
    END { printf "rows=%d %s=%d\n", n, v, m }'
}

echo
echo "Per-stage time (longread/timing.tsv, results/timing.tsv):"
printf '  %-14s %12s  %9s  %12s  %s\n' stage wall h:mm:ss peak_rss status
for t in "$DIR/longread/timing.tsv" "$DIR/results/timing.tsv"; do
  if [[ -f "$t" ]]; then timing_rows "$t"; else echo "  (no $t)"; fi
done

echo
echo "Whole run-all (/usr/bin/time -v, $TIME_FILE):"
if [[ -f "$TIME_FILE" ]]; then
  grep -E 'Elapsed \(wall clock\)|Maximum resident set size|Exit status' "$TIME_FILE" \
    | sed 's/^[[:space:]]*/  /'
  awk -F': ' '/Maximum resident set size/ { printf "  peak RSS: %.1f GB\n", $2 / 1048576 }' \
    "$TIME_FILE"
else
  echo "  (no $TIME_FILE)"
fi

echo
echo "Rows:"
for spec in "sites placement skipped" "genotypes genotype not_genotyped" \
  "ref_absence genotype unannotated_deletion"; do
  read -r table column value <<<"$spec"
  f="$DIR/longread/$SAMPLE.$table.tsv.gz"
  if [[ -f "$f" ]]; then
    echo "  $table: $(table_rows "$f" "$column" "$value")"
  else
    echo "  $table: (no $f)"
  fi
done
CHAR="$DIR/results/$STEM.characTErized.txt"
if [[ -f "$CHAR" ]]; then
  echo "  PASS insertions ($CHAR): $(($(wc -l <"$CHAR") - 1)) (previous run with the dupsig fix: 4)"
  sed 's/^/    /' "$CHAR"
else
  echo "  PASS insertions: (no $CHAR)"
fi

echo
if [[ $status -eq 0 ]]; then
  echo "NB RUN: COMPLETED"
else
  echo "NB RUN: FAILED (exit $status)"
fi
echo "[$(date '+%F %T')] finished"
exit "$status"
