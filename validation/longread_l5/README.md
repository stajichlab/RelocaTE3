# Long-read L5 gate

Checks that `relocaTE3 lr-genotype` gives each long-read site the right
genotype class and allele fraction, and that `lr-export` writes per-sample
files that `relocaTE3 cohort` reads unchanged. The panel is the simulated
Chr3 long-read genotype panel (200 insertions: 40 homozygous, 40
heterozygous, and 40 each somatic at cellular fraction 10/20/40%).

Design and decisions: `plans/2026-11-30-long-read-l5-design.md` (section
"Decisions (2026-11-30)" and "Gate"); plan:
`plans/2026-11-30-long-read-l5-plan.md` (Task 8). Builds on the L4 gate
(`validation/longread_l4/`).

**Gate:**

- Genotype panel (`tests/data/longread_genotype`), 30x, on both `ont-hq`
  and `hifi`: `germline_accuracy` >= 0.90 (of the matched homozygous and
  heterozygous truth sites, the share whose called class equals the truth
  class) and `af_median_abs_err` <= 0.10 (median of |called AF -
  `expected_vaf`| over matched heterozygous and somatic sites).
- Cohort check: `relocaTE3 cohort` on the two genotype-panel exports runs,
  and `cohort.characTErized.txt` has as many data rows as its two inputs
  together; each input has as many data rows as its `lr-export` wrote PASS
  sites.

A match is a PASS site of the `spanning` or `clip_only` tier within 50 bp of
a truth site that names the truth family; matching is greedy one-to-one, the
L3 rule (`score_genotypes.py`). Recall, precision, per-group class counts
(including somatic recall and class per fraction), AF calibration, control
false calls and the L4 panel rerun are reported, not gated.

Why: L5 adds genotyping and the short-read file formats so that cohort,
MultiQC and the Nextflow pipeline work on long-read samples. The L4 panel is
rerun through `lr-place` to confirm the L4 numbers did not move.

## Run

From the repo root, on a checkout with the pixi `default` env installed and
both panels linked (gitignored symlinks; see `docs/long-read-test-panel.md`):

```bash
mkdir -p logs && sbatch validation/longread_l5/run_gate.slurm
```

The job requests partition `epyc`, 8 CPUs, 48 GB and 4 h, as the L4 gate:
the abPOA consensus engine needs AVX2 and dies with SIGILL on the cluster's
Opteron nodes. With `CONSENSUS_ENGINE=auto` (the default) `lr-place` falls
back to spoa when abPOA cannot load; spoa is slower and needs about 4-5 GB
per worker for 11 kb elements.

Measured 2026-11-30 (job 32609224, node r26, AMD EPYC 7713, 8 CPUs, commit
`3a43396`): 3 min 30 s wall (sacct Elapsed) with the ONT-HQ 30x sample's
stages already present from an earlier attempt, so expect ~4-5 min from
scratch; peak memory 7.0 GB (sacct MaxRSS of the batch step, 7039336K),
well under the 48 GB requested. Largest single stage: `lr-align` 2.0 GB,
`lr-place` 1.8 GB. Results: `docs/2026-11-30-long-read-l5.md`.

Overridable environment variables:

| Variable | Default |
|---|---|
| `PANEL` | `tests/data/longread_genotype` (genotype panel) |
| `L4_PANEL` | `tests/data/longread_small` (main L4 panel, reported only) |
| `GENOME` | `tests/data/sim_genome/MSU7.Chr3_2M.fa` |
| `TE_LIBRARY` | `$PANEL/config/te_library.source.fa` (plain family names) |
| `L4_TE_LIBRARY` | `$L4_PANEL/config/te_library.fa` (the same sequences) |
| `OUT` | `validation/longread_l5/output` |
| `MAX_DIST` | 50 (bp) |
| `MIN_GERMLINE` | 0.90 (`germline_accuracy`, 30x rows) |
| `MAX_AF_ERR` | 0.10 (`af_median_abs_err`, 30x rows) |
| `CONSENSUS_ENGINE` | `auto` (`auto`, `abpoa` or `spoa`) |
| `LONG_TE_MIN` | 4000 (bp; L4 check long-TE subset) |

Each panel's own `truth_events.tsv` is used. The genotype classifier's
parameters (`lr-genotype --error-rate`, `--somatic-af`, `--min-depth`,
`--min-mapq`) are left at their defaults; changing them is a maintainer
decision, not gate tuning.

## Read the log

`logs/longread_l5_gate.<jobid>.log`, in order:

1. Run parameters: host, CPU model and whether it has AVX2, commit (and
   dirty file count), both panels, genome, TE libraries, requested consensus
   engine, thresholds, `relocaTE3 --version`.
2. One line per stage per read set, `<panel>:<set>`: run, or skipped
   because its output exists. Genotype-panel samples run eight stages
   (to `lr-export`), their controls seven (to `lr-genotype`); L4-panel sets
   six (to `lr-place`).
3. `gate.tsv`, then each genotype-panel sample's per-group table and AF
   calibration table.
4. `l4_check.tsv` (L4 scorer columns), to compare with
   `docs/2026-11-26-long-read-l4.md`.
5. The cohort check: per input, its data rows and its `lr-export` PASS
   sites; the cohort row count against the sum; then `COHORT CHECK: OK` or
   `COHORT CHECK: FAIL`.
6. The consensus engine each read set actually used, read from its sites
   file's schema line.
7. The timing summary: the last `status == ok` row per stage of each set's
   `timing.tsv` (reruns append `FileExistsError` rows, which are dropped).
8. One check line per gated row and metric, e.g.
   `genotype:hifi_cov30x_rep1: germline_accuracy 0.9750 >= 0.90`, the
   cohort check, then the verdict line `GATE: PASS` or `GATE: FAIL`. A
   gated row or value missing from `gate.tsv` prints `missing` and fails.
   The job exits 0 either way.

## Rerun behaviour

Each stage is skipped when its output exists (each stage writes its output
atomically): `<set>.lr.bam` + `.bai` (`lr-align`), `<set>.signatures.tsv.gz`
(`lr-signatures`), `<set>.clusters.tsv.gz` (`lr-cluster`),
`<set>.te_hits.tsv.gz` (`lr-annotate`), `<set>.calls.tsv.gz` (`lr-call`),
`<set>.sites.tsv.gz` + `<set>.te_insertions.fa` (`lr-place`),
`<set>.genotypes.tsv.gz` (`lr-genotype`),
`ALL.repeat.all_nonref_insert.characTErized.txt` (`lr-export`, which renames
it into place last).

The job stops with an error, asking you to remove that set directory and
resubmit, when:

- a BAM exists without its `.bai` (an interrupted `lr-align`);
- a sites table exists without its FASTA;
- another `ALL.repeat.all_nonref_insert.*` file, or the
  `.ALL.repeat.lr-export.partial` staging directory, exists without the
  characTErized table (an interrupted `lr-export`);
- a stage's existing output is older than an input it was made from, i.e. an
  earlier stage was rebuilt after it. As in L4, plus: genotypes are checked
  against the sites, clusters, signatures and BAM; the characTErized table
  against the genotypes.

To rerun only genotyping and export, delete each set's
`<set>.genotypes.tsv.gz` and `ALL.repeat.all_nonref_insert.*` files, or use a
new `OUT`.

Scoring and the cohort always rerun. `gate.tsv`, `l4_check.tsv`, the
per-group and the AF-calibration tables are written to a `.tmp` file and
moved into place; `relocaTE3 cohort` replaces its own earlier outputs in
`$OUT/cohort/` atomically.

## Outputs

`$OUT/<panel>/<platform>_<sample>/` and
`$OUT/<panel>/<platform>_<sample>_control/` (`<panel>` is `genotype` or
`l4`), one per read set: the L4 files (`<set>.lr.bam` + `.bai`,
`<set>.lr.meta.tsv`, `<set>.signatures.tsv.gz`, `<set>.clusters.tsv.gz`,
`<set>.te_hits.tsv.gz`, `<set>.calls.tsv.gz`, `<set>.sites.tsv.gz`,
`<set>.te_insertions.fa`) and `timing.tsv`; genotype-panel sets add
`<set>.genotypes.tsv.gz`, and genotype-panel samples the `lr-export` files
`ALL.repeat.all_nonref_insert.{txt,gff}`, the tiers `.raw`, `.all` and
`.high_conf` (`.txt`/`.gff`; `.all` equals `.raw`, as no reference TE
annotation is passed) and `.characTErized.{txt,gff}`. The export's strain
column is `<platform>_cov<coverage>x` (e.g. `hifi_cov30x`).

`$OUT/gate.tsv`, one row per genotype-panel sample (`score_genotypes.py`),
labelled `genotype:<platform>_<sample>`:

| Column | Meaning |
|---|---|
| `label` | `genotype:<platform>_<sample>` |
| `n_truth` | truth sites in `truth_events.tsv` |
| `n_scored` | scored sites (PASS, tier `spanning` or `clip_only`) |
| `tp` | matched (truth, site) pairs |
| `recall`, `precision` | `tp / n_truth`, `tp / n_scored` |
| `germline_matched` | matched homozygous + heterozygous truth sites |
| `germline_correct` | of those, called class = truth class |
| `germline_accuracy` | `germline_correct / germline_matched` (gated at 30x) |
| `af_n` | matched heterozygous + somatic truth sites |
| `af_median_abs_err` | median \|allele_fraction - expected_vaf\| over them (gated at 30x) |
| `control_scored` | scored sites on the control: all false positives |

`$OUT/genotype/<platform>_<sample>.per_group.tsv`: per truth group
(`homozygous`, `heterozygous`, `somatic_10`, `somatic_20`, `somatic_40`):
`n_truth`, `tp`, `recall`, called-class counts, median called AF, median
`expected_vaf`, median absolute AF error.

`$OUT/genotype/<platform>_<sample>.af_calibration.tsv`: per distinct
`expected_vaf`, the called AF of the matched sites (`n`, mean, median, 10th
and 90th percentiles).

`$OUT/l4_check.tsv`: `score_placement.py` rows (label `l4:<platform>_<sample>`)
for the main L4 panel, spanning tier; columns as in
`validation/longread_l4/README.md`. Reported only.

`$OUT/cohort/`: `cohort.characTErized.txt`, `cohort.genotype_matrix.tsv`,
`cohort.summary_mqc.tsv` from `relocaTE3 cohort` on the two genotype-panel
exports.

Score one sample by hand (the per-group and calibration paths must not
exist):

```bash
pixi run --frozen python validation/longread_l5/score_genotypes.py \
  --truth tests/data/longread_genotype/truth_events.tsv \
  --genotypes validation/longread_l5/output/genotype/hifi_cov30x_rep1/hifi_cov30x_rep1.genotypes.tsv.gz \
  --control validation/longread_l5/output/genotype/hifi_cov30x_rep1_control/hifi_cov30x_rep1_control.genotypes.tsv.gz \
  --label genotype:hifi_cov30x_rep1 --header
```
