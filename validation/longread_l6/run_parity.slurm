#!/usr/bin/bash -l
#SBATCH -p epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=04:00:00
#SBATCH -J rt3-lr-l6-parity
#SBATCH -o logs/longread_l6_parity.%j.log
#
# Long-read L6 gate 2: the Nextflow pipeline's long-read outputs equal
# `relocaTE3 run-all --read-type`'s on the small Chr3 long-read panel, 20x,
# HiFi and ONT-HQ (plans/2026-12-02-long-read-l6-design.md, "Gate").
#
# For each manifest row at COVERAGE whose platform is in PLATFORMS (sample
# name <platform>_<manifest sample>, e.g. hifi_cov20x_rep1):
#   1. run-all  : relocaTE3 run-all --read-type <platform> -1 <reads> ...
#                 -n <name> -o $OUT/cli/<name>
#   2. pipeline : one `nextflow run` on a sheet of all those samples
#                 (-profile pixi), --outdir $OUT/nf, so $OUT/nf/<name>/
#   3. compare  : compare_outputs.py $OUT/cli/<name> $OUT/nf/<name>
#                 -> $OUT/compare/<name>.tsv
# Both runs use the same inputs, the same copy of the genome ($OUT/ref/),
# the same pixi env (PIXI_ENV, default `pipeline`, the env of the pipeline's
# tasks under -profile pixi) and the same pinned consensus engine (auto can
# pick abPOA on one node and spoa on another).
#
# Compared: every file under each sample's longread/ and results/, .gz
# unzipped, BAMs as `samtools view` records (no header: its @PG lines hold
# each run's paths), other files line by line. Not compared: timing.tsv (run
# time; the pipeline does not publish it), alignment indexes (presence only),
# and the `genome` row of <name>.lr.meta.tsv (the genome's resolved path: the
# pipeline's genome is staged from its own index task). A file on one side
# only is a difference. The pipeline's cohort/, multiqc/ and pipeline_info/
# have no run-all counterpart and are not compared.
#
# GATE: PARITY: PASS when every sample compares identical (and there is at
# least one sample per platform in PLATFORMS); otherwise PARITY: FAIL. The
# script exits 0 either way: read the verdict from the log.
#
# Partition epyc: the abPOA consensus engine needs AVX2 (SIGILL on the
# Opteron nodes); with CONSENSUS_ENGINE=abpoa the script stops on a node
# without AVX2. The pipeline runs its tasks locally inside this job, capped
# at this job's CPUs and memory ($OUT/resources.config).
#
# Usage, from the repo root (see validation/longread_l6/README.md):
#   mkdir -p logs && sbatch validation/longread_l6/run_parity.slurm
# Overridable (environment variables): PANEL, GENOME, TE_LIBRARY, ANNOTATION,
# OUT, COVERAGE, PLATFORMS, CONSENSUS_ENGINE, PIXI_ENV, MEM_GB, DRY_RUN.
# DRY_RUN=1 checks the inputs and prints the commands without running them.
#
# Rerun-safe: a run-all sample is skipped when its
# results/<stem>.characTErized.txt exists; the pipeline is skipped when every
# sample's characTErized table exists under $OUT/nf, and otherwise rerun with
# -resume (work dir $OUT/work, launch dir $OUT/nf_launch). The comparison
# always reruns. Remove $OUT/cli/<name> or $OUT/nf (and $OUT/work) to redo a
# side.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
REPO="$(pwd)"

THREADS="${SLURM_CPUS_PER_TASK:-8}"
MEM_GB="${MEM_GB:-$(( ${SLURM_MEM_PER_NODE:-32768} / 1024 ))}"
PANEL="${PANEL:-tests/data/longread_small}"
GENOME="${GENOME:-tests/data/sim_genome/MSU7.Chr3_2M.fa}"
TE_LIBRARY="${TE_LIBRARY:-$PANEL/config/te_library.fa}"
ANNOTATION="${ANNOTATION:-tests/data/sim_genome/MSU7.Chr3_2M.RepeatMasker.gff3}"
OUT="${OUT:-validation/longread_l6/output}"
COVERAGE="${COVERAGE:-20}"
PLATFORMS="${PLATFORMS:-hifi ont-hq}"
CONSENSUS_ENGINE="${CONSENSUS_ENGINE:-abpoa}"
PIXI_ENV="${PIXI_ENV:-pipeline}"
DRY_RUN="${DRY_RUN:-0}"
# run-all's and the pipeline's defaults; they name the results/ tables.
TARGET=ALL
TE_NAME=repeat
STEM="$TARGET.$TE_NAME.all_nonref_insert"
COMPARER="validation/longread_l6/compare_outputs.py"

echo "[$(date '+%F %T')] RelocaTE3 long-read L6 parity check (pipeline vs run-all)"

# --- checks -----------------------------------------------------------------
command -v pixi >/dev/null 2>&1 || { echo "ERROR: pixi not on PATH" >&2; exit 127; }
for f in "$PANEL/panel_manifest.tsv" "$GENOME" "$TE_LIBRARY" "$ANNOTATION" \
  "$COMPARER" main.nf; do
  if [[ ! -f "$f" ]]; then
    echo "ERROR: missing input: $f (run from the repository root)" >&2
    exit 1
  fi
done
case "$CONSENSUS_ENGINE" in
  abpoa|spoa) ;;
  *) echo "ERROR: CONSENSUS_ENGINE must be abpoa or spoa (auto may differ by node)," \
       "got '$CONSENSUS_ENGINE'" >&2; exit 1 ;;
esac
read -r -a PLATFORM_LIST <<<"$PLATFORMS"
if [[ ${#PLATFORM_LIST[@]} -eq 0 ]]; then
  echo "ERROR: PLATFORMS is empty" >&2
  exit 1
fi

COMMIT="$(git rev-parse HEAD)"
DIRTY="$(git status --porcelain | wc -l)"
CPU_MODEL="$(awk -F': ' '/^model name/ { print $2; exit }' /proc/cpuinfo 2>/dev/null || true)"
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then
  AVX2="yes"
else
  AVX2="no"
fi

echo "  host          : $(hostname)"
echo "  job id        : ${SLURM_JOB_ID:-none}"
echo "  cpu model     : ${CPU_MODEL:-unknown}"
echo "  avx2          : $AVX2"
echo "  repo          : $REPO"
echo "  commit        : $COMMIT (dirty files: $DIRTY)"
echo "  panel         : $PANEL -> $(readlink -f "$PANEL")"
echo "  genome        : $GENOME (copied to $OUT/ref/)"
echo "  te library    : $TE_LIBRARY"
echo "  annotation    : $ANNOTATION"
echo "  out           : $OUT"
echo "  coverage      : ${COVERAGE}x"
echo "  platforms     : ${PLATFORM_LIST[*]}"
echo "  consensus     : $CONSENSUS_ENGINE (pinned, both runs)"
echo "  pixi env      : $PIXI_ENV"
echo "  threads       : $THREADS"
echo "  memory        : $MEM_GB GB (pipeline cap)"
echo "  version       : $(pixi run --frozen -e "$PIXI_ENV" relocaTE3 --version 2>/dev/null || echo unknown)"
[[ "$DRY_RUN" == 1 ]] && echo "  dry run       : commands are printed, not run"

if [[ "$CONSENSUS_ENGINE" == abpoa && "$AVX2" != yes && "$DRY_RUN" != 1 ]]; then
  echo "ERROR: abPOA needs AVX2 and this node has none; submit to epyc or set" \
    "CONSENSUS_ENGINE=spoa" >&2
  exit 1
fi

# Prints a command on one line, quoting only the words that need it.
show() {
  local w out=()
  for w in "$@"; do
    if [[ "$w" =~ ^[A-Za-z0-9_./:=,@%+-]+$ ]]; then out+=("$w"); else out+=("$(printf '%q' "$w")"); fi
  done
  echo "  + ${out[*]}"
}
# run CMD...: run it, or print it under DRY_RUN=1.
run() {
  show "$@"
  [[ "$DRY_RUN" == 1 ]] || "$@"
}

OUT_ABS="$(realpath -m "$OUT")"
PANEL_ABS="$(realpath "$PANEL")"
REF="$OUT_ABS/ref/$(basename "$GENOME")"
TE_ABS="$(realpath "$TE_LIBRARY")"
ANNOTATION_ABS="$(realpath "$ANNOTATION")"
SHEET="$OUT_ABS/samplesheet.csv"

# --- samples ----------------------------------------------------------------
# Manifest columns: sample platform coverage replicate reads control_reads
# (reads relative to the panel, or absolute). Read on fd 3; "|| [[ -n ... ]]"
# keeps a last line without a trailing newline.
NAMES=()
declare -A READS=() TYPE=()
while IFS=$'\t' read -r -u 3 sample platform coverage _replicate reads _control \
  || [[ -n "$sample" ]]; do
  reads="${reads%$'\r'}"
  [[ "$sample" == "sample" || -z "$sample" ]] && continue
  [[ "$coverage" == "$COVERAGE" ]] || continue
  [[ " ${PLATFORM_LIST[*]} " == *" $platform "* ]] || continue
  name="${platform}_${sample}"
  [[ "$reads" == /* ]] || reads="$PANEL_ABS/$reads"
  if [[ ! -f "$reads" ]]; then
    echo "ERROR: missing reads for $name: $reads" >&2
    exit 1
  fi
  NAMES+=("$name")
  READS[$name]="$reads"
  TYPE[$name]="$platform"
done 3<"$PANEL/panel_manifest.tsv"

for platform in "${PLATFORM_LIST[@]}"; do
  found=0
  for name in "${NAMES[@]}"; do
    [[ "${TYPE[$name]}" == "$platform" ]] && found=1
  done
  if [[ $found -eq 0 ]]; then
    echo "ERROR: no ${COVERAGE}x $platform row in $PANEL/panel_manifest.tsv" >&2
    exit 1
  fi
done
echo "  samples       : ${NAMES[*]}"

if [[ "$DRY_RUN" != 1 ]]; then
  mkdir -p "$OUT_ABS/ref" "$OUT_ABS/cli" "$OUT_ABS/compare" "$OUT_ABS/nf_launch"
  # One copy of the genome for both runs: run-all may index it in place, and
  # the tracked fixture must not change. Refreshed only when it differs.
  if ! cmp -s "$GENOME" "$REF"; then
    cp "$GENOME" "$REF.tmp"
    mv "$REF.tmp" "$REF"
  fi
fi

# --- 1. run-all, one sample at a time --------------------------------------
echo
echo "[$(date '+%F %T')] 1. run-all"
for name in "${NAMES[@]}"; do
  dir="$OUT_ABS/cli/$name"
  if [[ -f "$dir/results/$STEM.characTErized.txt" ]]; then
    echo "[$(date '+%F %T')] $name: run-all skipped ($dir/results/$STEM.characTErized.txt exists)"
    continue
  fi
  echo "[$(date '+%F %T')] $name: run-all (${TYPE[$name]}, ${READS[$name]})"
  run pixi run --frozen -e "$PIXI_ENV" relocaTE3 run-all \
    --read-type "${TYPE[$name]}" -1 "${READS[$name]}" -g "$REF" -T "$TE_ABS" \
    --repeatmasker "$ANNOTATION_ABS" --consensus-engine "$CONSENSUS_ENGINE" \
    --target "$TARGET" --te-name "$TE_NAME" \
    -n "$name" -o "$dir" --threads "$THREADS"
done

# --- 2. the pipeline, all samples in one run --------------------------------
echo
echo "[$(date '+%F %T')] 2. pipeline"
NF_DONE=1
for name in "${NAMES[@]}"; do
  [[ -f "$OUT_ABS/nf/$name/results/$STEM.characTErized.txt" ]] || NF_DONE=0
done
if [[ $NF_DONE -eq 1 ]]; then
  echo "[$(date '+%F %T')] pipeline skipped (every sample's characTErized table exists under $OUT/nf)"
else
  if [[ "$DRY_RUN" != 1 ]]; then
    # Sheet and resource caps, rewritten each run (deterministic contents).
    {
      echo "sample,fastq_1,fastq_2,read_type"
      for name in "${NAMES[@]}"; do
        echo "$name,${READS[$name]},,${TYPE[$name]}"
      done
    } >"$SHEET.tmp"
    mv "$SHEET.tmp" "$SHEET"
    cat >"$OUT_ABS/resources.config.tmp" <<EOF
// Written by validation/longread_l6/run_parity.slurm: tasks run locally in
// the job, within its CPUs and memory.
executor {
    name = 'local'
    cpus = $THREADS
    memory = '$MEM_GB GB'
}
process {
    resourceLimits = [cpus: $THREADS, memory: $MEM_GB.GB]
}
EOF
    mv "$OUT_ABS/resources.config.tmp" "$OUT_ABS/resources.config"
    echo "  sheet         : $SHEET"
    sed 's/^/    /' "$SHEET"
  fi
  # Launched from $OUT/nf_launch so -resume finds this run's .nextflow cache,
  # not another run's in the repo root.
  if [[ "$DRY_RUN" != 1 ]]; then cd "$OUT_ABS/nf_launch"; fi
  run pixi run --manifest-path "$REPO/pixi.toml" --frozen -e nf \
    nextflow -log "$OUT_ABS/nextflow.log" run "$REPO" -profile pixi \
    -c "$OUT_ABS/resources.config" -work-dir "$OUT_ABS/work" -resume \
    --pixi_env "$REPO/.pixi/envs/$PIXI_ENV" \
    --input "$SHEET" --genome "$REF" --te_library "$TE_ABS" \
    --long_read_ref_te_annotation "$ANNOTATION_ABS" \
    --consensus_engine "$CONSENSUS_ENGINE" \
    --target "$TARGET" --te_name "$TE_NAME" \
    --outdir "$OUT_ABS/nf"
  cd "$REPO"
fi

# --- 3. compare -------------------------------------------------------------
echo
echo "[$(date '+%F %T')] 3. compare"
VERDICT="PASS"
for name in "${NAMES[@]}"; do
  report="$OUT_ABS/compare/$name.tsv"
  if [[ "$DRY_RUN" == 1 ]]; then
    show pixi run --frozen -e "$PIXI_ENV" python "$COMPARER" \
      "$OUT_ABS/cli/$name" "$OUT_ABS/nf/$name"
    continue
  fi
  # Exit 0 identical, 1 different, 2 usage error (e.g. a missing side); any
  # non-zero fails the check, not the script.
  status=0
  pixi run --frozen -e "$PIXI_ENV" python "$COMPARER" \
    "$OUT_ABS/cli/$name" "$OUT_ABS/nf/$name" >"$report.tmp" 2>&1 || status=$?
  mv "$report.tmp" "$report"
  echo "  $name ($report, exit $status):"
  sed 's/^/    /' "$report"
  if [[ $status -ne 0 ]]; then
    VERDICT="FAIL"
  fi
done

# The consensus engine each side recorded (schema line of the sites table).
# "|| true": head closing the pipe early must not fail the script.
sites_engine() {
  { gzip -cd "$1" 2>/dev/null || true; } | head -n 1 | tr '\t' '\n' \
    | sed -n 's/^consensus_engine=//p'
}
if [[ "$DRY_RUN" != 1 ]]; then
  echo
  echo "Consensus engine used (sites schema line):"
  for name in "${NAMES[@]}"; do
    echo "  $name: run-all $(sites_engine "$OUT_ABS/cli/$name/longread/$name.sites.tsv.gz")," \
      "pipeline $(sites_engine "$OUT_ABS/nf/$name/longread/$name.sites.tsv.gz")"
  done
fi

echo
if [[ "$DRY_RUN" == 1 ]]; then
  echo "PARITY: DRY RUN (nothing run)"
else
  echo "PARITY: $VERDICT"
fi
echo "[$(date '+%F %T')] finished"
exit 0
