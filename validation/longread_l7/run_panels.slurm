#!/usr/bin/bash -l
#SBATCH -p epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=08:00:00
#SBATCH -J rt3-lr-l7-panels
#SBATCH -o logs/longread_l7_panels.%j.log
#
# Long-read L7 gate 2: `relocaTE3 run-all --read-type <platform>` writes the
# same results/ files before L7 (BEFORE_COMMIT, default 59b2eb8 = main
# 2dcbaac + the duplicate-signature fix) and with L7 (this checkout), on the
# tiny fixture and the small, genotype and absence panels
# (plans/2026-12-09-long-read-l7-design.md, "Gate").
#
# Samples (name <dataset>_<platform>[_<manifest sample>]):
#   tiny     : tests/data/longread_tiny, reads/{hifi,ont-hq}.fastq.gz, its own
#              reference.fa, te_library.fa and annotation.gff3
#   small    : SMALL_PANEL rows at SMALL_COVERAGE (20x), hifi and ont-hq;
#              Chr3 2 Mb genome, $SMALL_PANEL/config/te_library.fa, the Chr3
#              RepeatMasker GFF3 (as the L6 gate)
#   genotype : GENOTYPE_PANEL rows at 30x, hifi and ont-hq; Chr3 2 Mb,
#              $GENOTYPE_PANEL/config/te_library.source.fa, the Chr3 GFF3
#   absence  : ABSENCE_PANEL rows at 30x, hifi and ont-hq; Chr3 2 Mb, the
#              genotype panel's library (as the L5b gate),
#              $ABSENCE_PANEL/config/annotation.gff3 and the L5b family map
# Each sample runs twice with the same inputs, the same genome copy
# ($OUT/ref/<dataset>/) and the same pinned consensus engine:
#   1. before : a detached worktree of BEFORE_COMMIT at BEFORE_DIR (made with
#               `git worktree add --detach` and `pixi install --frozen` if
#               missing) -> $OUT/before/<name>
#   2. after  : this checkout -> $OUT/after/<name>
#   3. compare: compare_results.py $OUT/before/<name> $OUT/after/<name>
#               -> $OUT/compare/<name>.tsv
# Every file under results/ is compared byte for byte (timing.tsv ignored);
# longread/ sites, genotypes and ref_absence row counts are reported (before,
# after, and the after side's skipped / not_genotyped / unannotated rows) but
# do not decide the verdict.
#
# GATE: PASS when every sample's results/ is identical; otherwise GATE: FAIL.
# The script exits 0 either way: read the verdict from the log.
#
# Partition epyc: abPOA needs AVX2 (SIGILL on the Opteron nodes); with
# CONSENSUS_ENGINE=abpoa the script stops on a node without AVX2. `auto` is
# refused (it may pick a different engine on another node).
#
# Usage, from the repo root (see validation/longread_l7/README.md):
#   mkdir -p logs && sbatch validation/longread_l7/run_panels.slurm
# Overridable (environment variables): TINY, SMALL_PANEL, GENOTYPE_PANEL,
# ABSENCE_PANEL (default: RELOCATE3_LR_{SMALL,GENOTYPE,ABSENCE}_PANEL, else
# tests/data/longread_{small,genotype,absence}), SMALL_COVERAGE,
# PANEL_COVERAGE, PLATFORMS, GENOME, CHR3_ANNOTATION, FAMILY_MAP,
# BEFORE_COMMIT, BEFORE_DIR, OUT, CONSENSUS_ENGINE, DRY_RUN.
# DRY_RUN=1 checks the inputs and prints the commands without running them
# (and without creating the before worktree or OUT).
#
# Rerun-safe: a run is skipped when its results/<stem>.characTErized.txt
# exists (otherwise run-all is rerun and resumes its own finished stages).
# Each side records its commit in $OUT/<side>/COMMIT; a different commit is
# refused (remove $OUT/<side> to redo that side). The comparison always
# reruns.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
REPO="$(pwd)"

THREADS="${SLURM_CPUS_PER_TASK:-8}"
TINY="${TINY:-tests/data/longread_tiny}"
SMALL_PANEL="${SMALL_PANEL:-${RELOCATE3_LR_SMALL_PANEL:-tests/data/longread_small}}"
GENOTYPE_PANEL="${GENOTYPE_PANEL:-${RELOCATE3_LR_GENOTYPE_PANEL:-tests/data/longread_genotype}}"
ABSENCE_PANEL="${ABSENCE_PANEL:-${RELOCATE3_LR_ABSENCE_PANEL:-tests/data/longread_absence}}"
SMALL_COVERAGE="${SMALL_COVERAGE:-20}"
PANEL_COVERAGE="${PANEL_COVERAGE:-30}"
PLATFORMS="${PLATFORMS:-hifi ont-hq}"
GENOME="${GENOME:-tests/data/sim_genome/MSU7.Chr3_2M.fa}"
CHR3_ANNOTATION="${CHR3_ANNOTATION:-tests/data/sim_genome/MSU7.Chr3_2M.RepeatMasker.gff3}"
FAMILY_MAP="${FAMILY_MAP:-validation/longread_l5b/family_map.tsv}"
BEFORE_COMMIT="${BEFORE_COMMIT:-59b2eb8}"
BEFORE_DIR="${BEFORE_DIR:-$(dirname "$REPO")/RelocaTE3-l7-before}"
OUT="${OUT:-validation/longread_l7/output}"
CONSENSUS_ENGINE="${CONSENSUS_ENGINE:-abpoa}"
DRY_RUN="${DRY_RUN:-0}"
# run-all's defaults; they name the results/ tables.
TARGET=ALL
TE_NAME=repeat
STEM="$TARGET.$TE_NAME.all_nonref_insert"
COMPARER="validation/longread_l7/compare_results.py"

echo "[$(date '+%F %T')] RelocaTE3 long-read L7 panels gate (results/ before vs after L7)"

# --- checks -----------------------------------------------------------------
command -v pixi >/dev/null 2>&1 || { echo "ERROR: pixi not on PATH" >&2; exit 127; }
command -v git >/dev/null 2>&1 || { echo "ERROR: git not on PATH" >&2; exit 127; }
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
for f in "$TINY/reference.fa" "$TINY/te_library.fa" "$TINY/annotation.gff3" \
  "$SMALL_PANEL/panel_manifest.tsv" "$SMALL_PANEL/config/te_library.fa" \
  "$GENOTYPE_PANEL/panel_manifest.tsv" "$GENOTYPE_PANEL/config/te_library.source.fa" \
  "$ABSENCE_PANEL/panel_manifest.tsv" "$ABSENCE_PANEL/config/annotation.gff3" \
  "$GENOME" "$CHR3_ANNOTATION" "$FAMILY_MAP" "$COMPARER"; do
  if [[ ! -f "$f" ]]; then
    echo "ERROR: missing input: $f (run from the repository root; link the" \
      "panels under tests/data or set RELOCATE3_LR_*_PANEL)" >&2
    exit 1
  fi
done
BEFORE_SHA="$(git rev-parse --verify --quiet "$BEFORE_COMMIT^{commit}" || true)"
if [[ -z "$BEFORE_SHA" ]]; then
  echo "ERROR: BEFORE_COMMIT $BEFORE_COMMIT is not a commit in this repository" >&2
  exit 1
fi

AFTER_SHA="$(git rev-parse HEAD)"
DIRTY="$(git status --porcelain | wc -l)"
CPU_MODEL="$(awk -F': ' '/^model name/ { print $2; exit }' /proc/cpuinfo 2>/dev/null || true)"
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then AVX2="yes"; else AVX2="no"; fi
OUT_ABS="$(realpath -m "$OUT")"
BEFORE_ABS="$(realpath -m "$BEFORE_DIR")"

echo "  host          : $(hostname)"
echo "  job id        : ${SLURM_JOB_ID:-none}"
echo "  cpu model     : ${CPU_MODEL:-unknown}"
echo "  avx2          : $AVX2"
echo "  after (repo)  : $REPO @ $AFTER_SHA (dirty files: $DIRTY)"
echo "  before        : $BEFORE_ABS @ $BEFORE_SHA ($BEFORE_COMMIT)"
echo "  tiny          : $TINY"
echo "  small panel   : $SMALL_PANEL -> $(readlink -f "$SMALL_PANEL") (${SMALL_COVERAGE}x)"
echo "  genotype panel: $GENOTYPE_PANEL -> $(readlink -f "$GENOTYPE_PANEL") (${PANEL_COVERAGE}x)"
echo "  absence panel : $ABSENCE_PANEL -> $(readlink -f "$ABSENCE_PANEL") (${PANEL_COVERAGE}x)"
echo "  genome (chr3) : $GENOME"
echo "  annotation    : $CHR3_ANNOTATION (small, genotype)"
echo "  family map    : $FAMILY_MAP (absence)"
echo "  platforms     : ${PLATFORM_LIST[*]}"
echo "  consensus     : $CONSENSUS_ENGINE (pinned, both sides)"
echo "  threads       : $THREADS"
echo "  out           : $OUT_ABS"
[[ "$DRY_RUN" == 1 ]] && echo "  dry run       : commands are printed, not run"
if [[ "$DIRTY" -ne 0 ]]; then
  echo "WARNING: this checkout has $DIRTY uncommitted change(s); the after side" \
    "is not exactly $AFTER_SHA"
fi

if [[ "$CONSENSUS_ENGINE" == abpoa && "$AVX2" != yes && "$DRY_RUN" != 1 ]]; then
  echo "ERROR: abPOA needs AVX2 and this node has none; submit to epyc or set" \
    "CONSENSUS_ENGINE=spoa" >&2
  exit 1
fi

# Prints a command on one line, quoting only the words that need it.
show() {
  local w out=()
  for w in "$@"; do
    if [[ "$w" =~ ^[A-Za-z0-9_./:=,@%+^{}-]+$ ]]; then out+=("$w"); else out+=("$(printf '%q' "$w")"); fi
  done
  echo "  + ${out[*]}"
}
# run CMD...: run it, or print it under DRY_RUN=1.
run() {
  show "$@"
  [[ "$DRY_RUN" == 1 ]] || "$@"
}

# --- samples ----------------------------------------------------------------
NAMES=()
declare -A READS=() TYPE=() DATASET=() LIBRARY=() ANNOTATION=() FMAP=() SRC_GENOME=()

# add_sample <name> <dataset> <platform> <reads> <genome> <library> <annotation> <family map|"">
add_sample() {
  if [[ ! -f "$4" ]]; then
    echo "ERROR: missing reads for $1: $4" >&2
    exit 1
  fi
  NAMES+=("$1")
  DATASET[$1]="$2"; TYPE[$1]="$3"; READS[$1]="$(realpath "$4")"
  SRC_GENOME[$1]="$5"; LIBRARY[$1]="$(realpath "$6")"
  ANNOTATION[$1]="$(realpath "$7")"
  FMAP[$1]="${8:+$(realpath "$8")}"
}

# add_panel <dataset> <panel> <coverage> <library> <annotation> <family map|"">:
# every manifest row at <coverage> whose platform is in PLATFORMS. Manifest
# columns: sample platform coverage replicate reads control_reads (reads
# relative to the panel, or absolute). Read on fd 3; "|| [[ -n ... ]]" keeps
# a last line without a trailing newline.
add_panel() {
  local dataset="$1" panel="$2" coverage="$3" library="$4" annotation="$5" fmap="$6"
  local panel_abs sample platform cov _rep reads _control platform_want found
  panel_abs="$(realpath "$panel")"
  for platform_want in "${PLATFORM_LIST[@]}"; do
    found=0
    while IFS=$'\t' read -r -u 3 sample platform cov _rep reads _control \
      || [[ -n "$sample" ]]; do
      reads="${reads%$'\r'}"
      [[ "$sample" == "sample" || -z "$sample" ]] && continue
      [[ "$cov" == "$coverage" && "$platform" == "$platform_want" ]] || continue
      [[ "$reads" == /* ]] || reads="$panel_abs/$reads"
      add_sample "${dataset}_${platform}_${sample}" "$dataset" "$platform" "$reads" \
        "$GENOME" "$library" "$annotation" "$fmap"
      found=1
    done 3<"$panel/panel_manifest.tsv"
    if [[ $found -eq 0 ]]; then
      echo "ERROR: no ${coverage}x $platform_want row in $panel/panel_manifest.tsv" >&2
      exit 1
    fi
  done
}

for platform in "${PLATFORM_LIST[@]}"; do
  add_sample "tiny_$platform" tiny "$platform" "$TINY/reads/$platform.fastq.gz" \
    "$TINY/reference.fa" "$TINY/te_library.fa" "$TINY/annotation.gff3" ""
done
add_panel small "$SMALL_PANEL" "$SMALL_COVERAGE" "$SMALL_PANEL/config/te_library.fa" \
  "$CHR3_ANNOTATION" ""
add_panel genotype "$GENOTYPE_PANEL" "$PANEL_COVERAGE" \
  "$GENOTYPE_PANEL/config/te_library.source.fa" "$CHR3_ANNOTATION" ""
add_panel absence "$ABSENCE_PANEL" "$PANEL_COVERAGE" \
  "$GENOTYPE_PANEL/config/te_library.source.fa" "$ABSENCE_PANEL/config/annotation.gff3" \
  "$FAMILY_MAP"
echo "  samples       : ${NAMES[*]}"

# --- before checkout --------------------------------------------------------
echo
echo "[$(date '+%F %T')] before checkout"
if [[ -e "$BEFORE_ABS" ]]; then
  have="$(git -C "$BEFORE_ABS" rev-parse HEAD 2>/dev/null || true)"
  if [[ "$have" != "$BEFORE_SHA" ]]; then
    echo "ERROR: $BEFORE_ABS exists but is at '${have:-not a git checkout}', not" \
      "$BEFORE_SHA; remove it (git worktree remove) or set BEFORE_DIR" >&2
    exit 1
  fi
  if [[ -n "$(git -C "$BEFORE_ABS" status --porcelain --untracked-files=no)" ]]; then
    echo "ERROR: $BEFORE_ABS has uncommitted changes to tracked files" >&2
    exit 1
  fi
  echo "  $BEFORE_ABS exists at $BEFORE_SHA"
else
  run git worktree add --detach "$BEFORE_ABS" "$BEFORE_COMMIT"
fi
# Installs the env if needed (a no-op when it matches pixi.lock).
run pixi install --manifest-path "$BEFORE_ABS/pixi.toml" --frozen

declare -A CHECKOUT=([before]="$BEFORE_ABS" [after]="$REPO")
declare -A SHA=([before]="$BEFORE_SHA" [after]="$AFTER_SHA")
if [[ "$DRY_RUN" != 1 ]]; then
  for side in before after; do
    echo "  $side version : $(pixi run --manifest-path "${CHECKOUT[$side]}/pixi.toml" \
      --frozen relocaTE3 --version 2>/dev/null || echo unknown)"
  done
fi

# --- genome copies and commit stamps ----------------------------------------
if [[ "$DRY_RUN" != 1 ]]; then
  for side in before after; do
    stamp="$OUT_ABS/$side/COMMIT"
    mkdir -p "$OUT_ABS/$side"
    if [[ -f "$stamp" && "$(cat "$stamp")" != "${SHA[$side]}" ]]; then
      echo "ERROR: $OUT_ABS/$side was made at $(cat "$stamp"), not ${SHA[$side]};" \
        "remove $OUT_ABS/$side to redo that side" >&2
      exit 1
    fi
    echo "${SHA[$side]}" >"$stamp"
  done
  mkdir -p "$OUT_ABS/compare"
fi
# One genome copy per dataset, used by both sides: run-all may index it in
# place, and the tracked fixtures must not change. Refreshed only when it
# differs from the source.
declare -A REF=()
for name in "${NAMES[@]}"; do
  ds="${DATASET[$name]}"
  REF[$name]="$OUT_ABS/ref/$ds/$(basename "${SRC_GENOME[$name]}")"
  if [[ "$DRY_RUN" != 1 ]] && ! cmp -s "${SRC_GENOME[$name]}" "${REF[$name]}"; then
    mkdir -p "$OUT_ABS/ref/$ds"
    cp "${SRC_GENOME[$name]}" "${REF[$name]}.tmp"
    mv "${REF[$name]}.tmp" "${REF[$name]}"
  fi
done

# --- 1-2. run-all, before then after ---------------------------------------
STEP=1
for side in before after; do
  echo
  echo "[$(date '+%F %T')] $STEP. run-all, $side (${CHECKOUT[$side]})"
  STEP=$((STEP + 1))
  for name in "${NAMES[@]}"; do
    dir="$OUT_ABS/$side/$name"
    if [[ -f "$dir/results/$STEM.characTErized.txt" ]]; then
      echo "[$(date '+%F %T')] $side $name: skipped ($dir/results/$STEM.characTErized.txt exists)"
      continue
    fi
    extra=()
    [[ -n "${FMAP[$name]}" ]] && extra=(--family-map "${FMAP[$name]}")
    echo "[$(date '+%F %T')] $side $name: run-all (${TYPE[$name]}, ${READS[$name]})"
    run pixi run --manifest-path "${CHECKOUT[$side]}/pixi.toml" --frozen relocaTE3 run-all \
      --read-type "${TYPE[$name]}" -1 "${READS[$name]}" -g "${REF[$name]}" \
      -T "${LIBRARY[$name]}" --repeatmasker "${ANNOTATION[$name]}" "${extra[@]}" \
      --consensus-engine "$CONSENSUS_ENGINE" --target "$TARGET" --te-name "$TE_NAME" \
      -n "$name" -o "$dir" --threads "$THREADS"
  done
done

# --- 3. compare -------------------------------------------------------------
echo
echo "[$(date '+%F %T')] 3. compare (results/ byte for byte; longread/ row counts)"
VERDICT="PASS"
COUNTS="EQUAL"
for name in "${NAMES[@]}"; do
  report="$OUT_ABS/compare/$name.tsv"
  if [[ "$DRY_RUN" == 1 ]]; then
    show pixi run --frozen python "$COMPARER" "$OUT_ABS/before/$name" "$OUT_ABS/after/$name"
    continue
  fi
  # Exit 0 identical, 1 different, 2 usage error (e.g. a side without
  # results/); any non-zero fails the gate, not the script.
  status=0
  pixi run --frozen python "$COMPARER" "$OUT_ABS/before/$name" "$OUT_ABS/after/$name" \
    >"$report.tmp" 2>&1 || status=$?
  mv "$report.tmp" "$report"
  echo "  $name ($report, exit $status):"
  sed 's/^/    /' "$report"
  [[ $status -eq 0 ]] || VERDICT="FAIL"
  grep -q '^COUNTS: EQUAL$' "$report" || COUNTS="DIFFERENT"
done

if [[ "$DRY_RUN" != 1 ]]; then
  echo
  echo "Row counts (longread/; before, after, after's skipped / not_genotyped / unannotated):"
  printf '  %-34s %-12s %s\n' sample table counts
  for name in "${NAMES[@]}"; do
    awk -F'\t' -v n="$name" '$1 == "ROWS" { printf "  %-34s %-12s %s %s %s\n", n, $2, $3, $4, $5 }' \
      "$OUT_ABS/compare/$name.tsv"
  done
  echo "ROW COUNTS: $COUNTS (reported; not part of the verdict)"
fi

echo
if [[ "$DRY_RUN" == 1 ]]; then
  echo "GATE: DRY RUN (nothing run)"
else
  echo "GATE: $VERDICT"
fi
echo "[$(date '+%F %T')] finished"
exit 0
