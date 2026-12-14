# Long-read L8 gate 2 (panels: precision up, recall kept)

Gate 2 of `plans/2026-12-13-long-read-l8-design.md` ("Gates"). L8 adds the
clip-only `low_te_fraction` filter and the `shared_reads` filter to
`lr-call`. On every panel sample, the PASS insertions after L8 must be at
least as precise as before, and recall may drop by at most 0.5 percentage
points; every true insertion lost is listed.

| Script | Does |
|---|---|
| `run_panels.slurm` | `run-all` before L8 (`fad14a5`) and with L8 on the tiny fixture and the small, genotype and absence panels, then scores both sides |
| `score_panels.py` | scores each side's PASS calls against the panel truth; prints `LOST` lines and `GATE: PASS` / `GATE: FAIL` |

## Run

From the repo root (the script `cd`s to `SLURM_SUBMIT_DIR`):

```bash
P=/rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new/results
mkdir -p logs && RELOCATE3_LR_SMALL_PANEL=$P/chr3_lr_small \
  RELOCATE3_LR_GENOTYPE_PANEL=$P/chr3_lr_genotype \
  RELOCATE3_LR_ABSENCE_PANEL=$P/chr3_lr_absence \
  sbatch validation/longread_l8/run_panels.slurm
```

(or link the panels under `tests/data/longread_{small,genotype,absence}`
and drop the variables). Print the commands and the samples table without
running anything (no worktree or output made):

```bash
SLURM_SUBMIT_DIR=$PWD DRY_RUN=1 RELOCATE3_LR_SMALL_PANEL=... bash validation/longread_l8/run_panels.slurm
```

Partition `epyc` (abPOA needs AVX2; with `abpoa` the script stops on a node
without it), 8 CPUs, 32 GB, 8 h: 20 `run-all` runs on the Chr3 2 Mb genome
(L7's 16 runs of a few minutes each, plus the small panel's 5x rows).

## Samples

Platforms `hifi` and `ont-hq`; names `<dataset>_<platform>[_<manifest sample>]`.
The run-all arguments per dataset are the L7 panel gate's
(`validation/longread_l7/run_panels.slurm`), the same on both sides (L8's
`--shared-read-window` stays at its default on the after side: 500,000
since `bfb8632`, 50,000 in the first gate run, job 33015784).

| Dataset | Reads | Genome | TE library | `--repeatmasker` | Truth |
|---|---|---|---|---|---|
| `tiny` | `tests/data/longread_tiny/reads/<platform>.fastq.gz` | its `reference.fa` | its `te_library.fa` | its `annotation.gff3` | `truth_insertions.tsv` (4 homozygous, 1 heterozygous) |
| `small` | `SMALL_PANEL` rows at 5x and 20x (all the panel has) | `tests/data/sim_genome/MSU7.Chr3_2M.fa` | `$SMALL_PANEL/config/te_library.fa` | Chr3 RepeatMasker GFF3 | `truth_events.tsv` (200 homozygous) |
| `genotype` | `GENOTYPE_PANEL` rows at 30x (the only coverage) | Chr3 2 Mb | `$GENOTYPE_PANEL/config/te_library.source.fa` | Chr3 RepeatMasker GFF3 | `truth_events.tsv` (40 each: homozygous, heterozygous, somatic 10/20/40%) |
| `absence` | `ABSENCE_PANEL` rows at 30x (the only coverage) | Chr3 2 Mb | the genotype panel's library | `$ABSENCE_PANEL/config/annotation.gff3` + `--family-map validation/longread_l5b/family_map.tsv` | none: reference-TE deletions only, so every insertion call is false |

## Steps

1. **before**: `pixi run --manifest-path $BEFORE_DIR/pixi.toml --frozen
   relocaTE3 run-all --read-type <platform> -1 <reads> -g <genome copy> -T
   <library> --repeatmasker <annotation> [--family-map ...]
   --consensus-engine abpoa --target ALL --te-name repeat -n <name> -o
   $OUT/before/<name> --threads 8`. `BEFORE_DIR` (default
   `../RelocaTE3-l8-before`) is a detached worktree of `BEFORE_COMMIT`
   (default `fad14a5`, main before L8), made with `git worktree add
   --detach` when missing, then `pixi install --frozen`. An existing
   `BEFORE_DIR` at another commit, or with changed tracked files, is
   refused.
2. **after**: the same command with this checkout's `pixi.toml`, into
   `$OUT/after/<name>`. A failed `run-all` (either side) is logged as a
   `WARNING` and the sample then fails scoring (missing file).
3. **score**: `$OUT/samples.tsv` (`sample dataset truth before after`) ->
   `score_panels.py --samples ... --summary $OUT/score/summary.tsv --lost
   $OUT/score/lost.tsv`, printed to the log and saved as
   `$OUT/score/report.txt`.

Both sides use the same genome copy (`$OUT/ref/<dataset>/`) and the same
pinned consensus engine (`auto` is refused).

## Scoring (`score_panels.py`)

Tests: `tests/longread_l8_gate_test.py`.

- **Calls**: the rows of `results/ALL.repeat.all_nonref_insert.characTErized.txt`
  (lr-export writes only PASS sites there). Position = the `end` of
  `chrom:start..end`, which is the 0-based insertion point (the truth's
  coordinate); family = the `TE` column.
- **Families** are compared after normalizing: text before the first `#`,
  stripped, case-folded. (The L3/L4 scorers compare names exactly; nothing
  to reuse there.)
- **Matching**: the L3 `greedy_match` (reused): one-to-one, same
  chromosome, within 10 bp, same family, nearest first. The 100 bp match is
  reported (`tp_100bp`, `precision_100bp`, `recall_100bp`) but does not
  decide the verdict.
- **Per sample**: TP, FP, FN, precision, recall before and after; recall by
  truth group (`homozygous`, `heterozygous`, `somatic_<N>`); false calls
  removed / new (same chromosome, position, family); `LOST` lines (truth
  event, group, family, position, and the call that found it before) and
  `GAINED` lines.
- **Verdict**: a sample with truth passes iff `precision_after >=
  precision_before` (no calls counts as precision 1) and `recall_after >=
  recall_before - 0.005`, as exact fractions. A sample without truth (the
  absence panel) passes iff false calls after <= before. A missing file
  fails the sample. `GATE: PASS` iff every sample passes; exit 0 either
  way.

## Variables

| Variable | Default |
|---|---|
| `TINY` | `tests/data/longread_tiny` |
| `SMALL_PANEL` / `GENOTYPE_PANEL` / `ABSENCE_PANEL` | `RELOCATE3_LR_{SMALL,GENOTYPE,ABSENCE}_PANEL`, else `tests/data/longread_{small,genotype,absence}` |
| `SMALL_COVERAGES` | `5 20` |
| `PANEL_COVERAGE` | `30` (genotype and absence) |
| `PLATFORMS` | `hifi ont-hq` |
| `GENOME` | `tests/data/sim_genome/MSU7.Chr3_2M.fa` |
| `CHR3_ANNOTATION` | `tests/data/sim_genome/MSU7.Chr3_2M.RepeatMasker.gff3` |
| `FAMILY_MAP` | `validation/longread_l5b/family_map.tsv` (absence only) |
| `BEFORE_COMMIT` | `fad14a5` |
| `BEFORE_DIR` | `../RelocaTE3-l8-before` |
| `OUT` | `validation/longread_l8/output` (gitignored) |
| `CONSENSUS_ENGINE` | `abpoa` (`abpoa` or `spoa`) |
| `DRY_RUN` | `0` (`1`: print the commands only) |

## Log and rerun

`logs/longread_l8_panels.<jobid>.log`: header (host, CPU, AVX2, both
commits, inputs, samples), `before checkout`, `1. run-all, before`, `2.
run-all, after` (each command prefixed `+`, or `skipped`), `3. score` (the
samples table, each sample's block with its `LOST` lines and verdict, a
summary table), then `GATE: PASS` or `GATE: FAIL`.

A run is skipped when its `results/...characTErized.txt` exists. Each side
records its commit in `$OUT/<side>/COMMIT`; a later run at another commit is
refused, so remove `$OUT/after` after new commits on this branch (the before
side can stay). Scoring always reruns. Clean up afterwards with `git
worktree remove ../RelocaTE3-l8-before`.

Note: the log's `version` lines come from the editable install's metadata
(set at `pixi install` time), so they can name an older commit; the `commit`
lines record the code that actually ran.
