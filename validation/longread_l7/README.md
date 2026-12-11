# Long-read L7 gates (results unchanged; real NB run)

Gates 2 and 3 of `plans/2026-12-09-long-read-l7-design.md` ("Gate"). L7
makes `lr-place` and `lr-genotype` skip calls `lr-call` filtered (rows kept,
marked `skipped` / `not_genotyped`) and stops `lr-absence` genotyping
unannotated deletions. Nothing in `results/` may change.

| Script | Checks | Verdict line |
|---|---|---|
| `run_panels.slurm` | `run-all` before L7 (`59b2eb8`) and with L7 write byte-identical `results/` on the tiny fixture and the small, genotype and absence panels | `GATE: PASS` / `GATE: FAIL` |
| `run_nb.slurm` | a full real whole-genome ONT run (NB, mPing) finishes on L7; per-stage time, peak RSS, PASS count | `NB RUN: COMPLETED` / `NB RUN: FAILED (exit N)` |

## Run

From the repo root (each script `cd`s to `SLURM_SUBMIT_DIR`):

```bash
mkdir -p logs && sbatch validation/longread_l7/run_panels.slurm
mkdir -p logs && sbatch validation/longread_l7/run_nb.slurm
```

The panels are found under `tests/data/longread_{small,genotype,absence}`
or, when not linked, through the test-suite variables (exported into the
job by `sbatch`):

```bash
P=/rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new/results
mkdir -p logs && RELOCATE3_LR_SMALL_PANEL=$P/chr3_lr_small \
  RELOCATE3_LR_GENOTYPE_PANEL=$P/chr3_lr_genotype \
  RELOCATE3_LR_ABSENCE_PANEL=$P/chr3_lr_absence \
  sbatch validation/longread_l7/run_panels.slurm
```

Print the commands without running anything (no worktree or output made):

```bash
SLURM_SUBMIT_DIR=$PWD DRY_RUN=1 bash validation/longread_l7/run_panels.slurm
SLURM_SUBMIT_DIR=$PWD DRY_RUN=1 bash validation/longread_l7/run_nb.slurm
```

Both request partition `epyc` (abPOA needs AVX2; with `abpoa` they stop on
a node without it) and 8 CPUs. Panels: 32 GB, 8 h (16 `run-all` runs of a
few minutes each on the Chr3 2 Mb genome). NB: 48 GB, 48 h.

## run_panels.slurm

Samples (`<dataset>_<platform>[_<manifest sample>]`, platforms `hifi` and
`ont-hq`):

| Dataset | Reads | Genome | TE library | `--repeatmasker` |
|---|---|---|---|---|
| `tiny` | `tests/data/longread_tiny/reads/<platform>.fastq.gz` | its `reference.fa` | its `te_library.fa` | its `annotation.gff3` |
| `small` | `SMALL_PANEL` rows at 20x | `tests/data/sim_genome/MSU7.Chr3_2M.fa` | `$SMALL_PANEL/config/te_library.fa` | Chr3 RepeatMasker GFF3 (as L6) |
| `genotype` | `GENOTYPE_PANEL` rows at 30x | Chr3 2 Mb | `$GENOTYPE_PANEL/config/te_library.source.fa` | Chr3 RepeatMasker GFF3 |
| `absence` | `ABSENCE_PANEL` rows at 30x | Chr3 2 Mb | the genotype panel's library (as L5b) | `$ABSENCE_PANEL/config/annotation.gff3` + `--family-map validation/longread_l5b/family_map.tsv` |

Steps, for every sample:

1. **before**: `pixi run --manifest-path $BEFORE_DIR/pixi.toml --frozen
   relocaTE3 run-all --read-type <platform> -1 <reads> -g <genome copy> -T
   <library> --repeatmasker <annotation> [--family-map ...]
   --consensus-engine abpoa --target ALL --te-name repeat -n <name> -o
   $OUT/before/<name> --threads 8`. `BEFORE_DIR` (default
   `../RelocaTE3-l7-before`) is a detached worktree of `BEFORE_COMMIT`
   (default `59b2eb8`: main `2dcbaac` plus the duplicate-signature fix),
   made with `git worktree add --detach` when missing, then `pixi install
   --frozen` (a no-op when installed). An existing `BEFORE_DIR` at another
   commit, or with changed tracked files, is refused. `pixi.lock` is the
   same at `59b2eb8` and on this branch, so both sides use the same tools.
2. **after**: the same command with this checkout's `pixi.toml`, into
   `$OUT/after/<name>`.
3. **compare**: `compare_results.py $OUT/before/<name> $OUT/after/<name>`
   -> `$OUT/compare/<name>.tsv`.

Both sides use the same genome copy (`$OUT/ref/<dataset>/`, so tracked
fixtures are never indexed in place) and the same pinned consensus engine
(`auto` is refused: it may pick abPOA on one node and spoa on another).

`compare_results.py` (tests: `tests/longread_l7_gate_test.py`):

- every file under `results/` paired by relative path and compared **byte
  for byte**: `OK`, `DIFF` (first differing line, both sides), `ONLY_BEFORE`
  / `ONLY_AFTER`; `timing.tsv` is `IGNORED` (wall time). Ends `RESULTS:
  IDENTICAL (...)` or `RESULTS: DIFFERENT (...)`;
- `longread/` row counts, reported but not part of the verdict:
  `ROWS sites before=N after=M skipped_after=K`, likewise `genotypes`
  (`not_genotyped_after`) and `ref_absence` (`unannotated_after`). L7 keeps
  one row per call, so `before` and `after` should be equal: `COUNTS:
  EQUAL`. Exit 0 identical, 1 different, 2 a side without `results/`.

| Variable | Default |
|---|---|
| `TINY` | `tests/data/longread_tiny` |
| `SMALL_PANEL` / `GENOTYPE_PANEL` / `ABSENCE_PANEL` | `RELOCATE3_LR_{SMALL,GENOTYPE,ABSENCE}_PANEL`, else `tests/data/longread_{small,genotype,absence}` |
| `SMALL_COVERAGE` | `20` |
| `PANEL_COVERAGE` | `30` (genotype and absence) |
| `PLATFORMS` | `hifi ont-hq` (each needs a row in every panel) |
| `GENOME` | `tests/data/sim_genome/MSU7.Chr3_2M.fa` |
| `CHR3_ANNOTATION` | `tests/data/sim_genome/MSU7.Chr3_2M.RepeatMasker.gff3` |
| `FAMILY_MAP` | `validation/longread_l5b/family_map.tsv` (absence only) |
| `BEFORE_COMMIT` | `59b2eb8` |
| `BEFORE_DIR` | `../RelocaTE3-l7-before` (next to this checkout) |
| `OUT` | `validation/longread_l7/output` (gitignored) |
| `CONSENSUS_ENGINE` | `abpoa` (`abpoa` or `spoa`) |
| `DRY_RUN` | `0` (`1`: print the commands only) |

Read the log `logs/longread_l7_panels.<jobid>.log`: header (host, CPU, AVX2,
both commits, inputs, samples), `before checkout`, `1. run-all, before`,
`2. run-all, after` (each command prefixed `+`, or `skipped`), `3. compare`
(each sample's report), a row-count table and `ROW COUNTS: EQUAL` /
`DIFFERENT`, then `GATE: PASS` or `GATE: FAIL`. The script exits 0 either
way.

Rerun: a run is skipped when its
`results/ALL.repeat.all_nonref_insert.characTErized.txt` exists (otherwise
`run-all` reruns and resumes its finished stages). Each side records its
commit in `$OUT/<side>/COMMIT`; a later run at another commit is refused, so
results of two commits are never mixed: remove `$OUT/after` (or
`$OUT/before`) to redo that side. The comparison always reruns. Clean up the
before checkout afterwards with `git worktree remove ../RelocaTE3-l7-before`.

## run_nb.slurm

One run on this checkout, from FASTQ:

```text
/usr/bin/time -v -o $OUT/run_all.time.txt pixi run --frozen relocaTE3 run-all
  --read-type ont-hq -1 NB.ont.fq.gz -g MSU_r7.fa -T mping_superfam_header.fa
  --repeatmasker MSU_r7.fa.out --te-name mPing --target ALL
  --consensus-engine abpoa -n NB -o $OUT/NB --threads 8
```

| Variable | Default |
|---|---|
| `READS` | `/rhome/nmath020/bigdata/nanopore_data/UCD_03.16.2026_EG4_NB/concat_fq/NB.ont.fq.gz` (45 GB) |
| `GENOME` | `/bigdata/stajichlab/nmath020/pop2_and_pop3_analysis/find_TE/genome/MSU_r7.fa` |
| `TE_LIBRARY` | `/bigdata/wesslerlab/shared/Rice/Nathan/rice/make_simulated_genome/make_simulation_new/input/TE_lib/mping_superfam_header.fa` |
| `ANNOTATION` | `/bigdata/stajichlab/nmath020/pop2_and_pop3_analysis/find_TE/repeatmasker/test2_5.11.25/MSU_r7.fa.out` |
| `TE_NAME` / `READ_TYPE` / `SAMPLE` | `mPing` / `ont-hq` / `NB` |
| `OUT` | `/bigdata/stajichlab/nmath020/relocate3_l7_nb` |
| `CONSENSUS_ENGINE` | `abpoa` |
| `DRY_RUN` | `0` |

An existing non-empty `OUT` is refused: every number must come from one
clean run (move it aside to rerun). The log
`logs/longread_l7_nb.<jobid>.log` ends with:

- per-stage wall time (s and h:mm:ss), peak RSS and status from
  `NB/longread/timing.tsv` and `NB/results/timing.tsv`;
- the whole run's wall time and peak RSS (`$OUT/run_all.time.txt`);
- `sites` / `genotypes` rows and how many are `skipped` / `not_genotyped`;
  `ref_absence` rows and how many are `unannotated_deletion` (not
  genotyped);
- PASS insertions: data rows of
  `NB/results/ALL.mPing.all_nonref_insert.characTErized.txt` (and the rows
  themselves). The previous run with the duplicate-signature fix had 4;
- `NB RUN: COMPLETED`, or `NB RUN: FAILED (exit N)` (the script exits N).

Before L7 this run reached 1.76M signatures and 461,913 calls; `lr-place`
peaked at about 101 GB (out of memory at 48 GB), `lr-genotype` took 22 h 40
min, and `lr-absence` was still running at a 24 h limit.
