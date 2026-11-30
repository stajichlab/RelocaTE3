# Long-read L4 gate

Checks that `relocaTE3 lr-align` -> `lr-signatures` -> `lr-cluster` ->
`lr-annotate` -> `lr-call` -> `lr-place` places the true insertions of the
simulated Chr3 long-read panels at the exact breakpoint, with the exact TSD,
and that clip-only calls from shorter reads are placed too.

Design and decisions: `plans/2026-11-25-long-read-l4-design.md` (section
"Decisions (2026-11-25)" and "Gate"); plan:
`plans/2026-11-26-long-read-l4-plan.md`. Builds on the L3 gate
(`validation/longread_l3/`).

**Gate:**

- Main panel (`tests/data/longread_small`), 20x, on both `ont-hq` and `hifi`,
  PASS spanning sites scored: recall >= 0.95 and precision >= 0.95 (the L3
  bar, still required), and of the matched sites `bp_exact_rate` >= 0.90
  (breakpoint equals the truth position) and `tsd_exact_rate` >= 0.90 (TSD
  sequence equals the truth TSD).
- Short-read-length panel (`tests/data/longread_short`, ONT-HQ, ~4 kb reads),
  20x, PASS spanning and clip-only sites scored: recall >= 0.80 and precision
  >= 0.95. These thresholds were proposed before a baseline existed (design:
  "thresholds set after a baseline run"); if the first run fails them, the
  numbers go to the maintainer rather than being tuned.

A match is a scored site within 50 bp of a truth site that names the truth
family; matching is greedy one-to-one, the L3 rule (`score_placement.py`).
The 5x rows, the TSD-length distribution, per-family tables, the long-TE
(>= 4 kb) subset, placement counts (`one_sided`, `unplaced`), composite
splits and the control sites are reported, not gated.

Why: L3 calls had the right family but a position 3-12 bp left of truth and
no TSD; L4 exists to make the breakpoint and TSD exact, and to place
insertions that no read spans (clip-only), which the short-read panel
exercises.

## Run

From the repo root, on a checkout with the pixi `default` env installed and
both panels linked (gitignored symlinks; see `docs/long-read-test-panel.md`):

```bash
mkdir -p logs && sbatch validation/longread_l4/run_gate.slurm
```

The job requests partition `epyc`: the abPOA consensus engine needs AVX2 and
dies with SIGILL on the cluster's Opteron nodes. With `CONSENSUS_ENGINE=auto`
(the default) `lr-place` falls back to spoa when abPOA cannot load; spoa is
slower and needs about 4-5 GB per worker for 11 kb elements, hence 48 GB for
8 CPUs.

Measured (job 32486572, 2026-11-26, node r32, AMD EPYC 7713, engine
abPOA on every set, 8 CPUs): **2 min 25 s** wall for all ten read sets
(both panels); job peak RSS **6.6 GB** (sacct MaxRSS); largest single
stage 2.0 GB (`lr-align`, main ONT-HQ 20x), `lr-place` at most 1.6 GB.
With the spoa fallback expect several times longer and ~5 GB per
consensus worker. Results: `docs/2026-11-26-long-read-l4.md`.

Overridable environment variables:

| Variable | Default |
|---|---|
| `PANEL` | `tests/data/longread_small` |
| `SHORT_PANEL` | `tests/data/longread_short` |
| `GENOME` | `tests/data/sim_genome/MSU7.Chr3_2M.fa` |
| `TE_LIBRARY` | `$PANEL/config/te_library.fa` (used for both panels) |
| `OUT` | `validation/longread_l4/output` |
| `MAX_DIST` | 50 (bp) |
| `MIN_RECALL` | 0.95 (main panel) |
| `MIN_PRECISION` | 0.95 (main panel) |
| `MIN_BP_EXACT` | 0.90 (main panel) |
| `MIN_TSD_EXACT` | 0.90 (main panel) |
| `MIN_SHORT_RECALL` | 0.80 (short panel) |
| `MIN_SHORT_PRECISION` | 0.95 (short panel) |
| `CONSENSUS_ENGINE` | `auto` (`auto`, `abpoa` or `spoa`) |
| `LONG_TE_MIN` | 4000 (bp; long-TE subset, reported only) |

Each panel's own `truth_events.tsv` is used; both panels share the same truth
genome, truth table and TE library.

## Read the log

`logs/longread_l4_gate.<jobid>.log`, in order:

1. Run parameters: host, CPU model and whether it has AVX2, commit (and
   dirty file count), both panels, genome, TE library, requested consensus
   engine, thresholds.
2. One line per stage per read set, `<panel>:<set>`: run, or skipped
   because its output exists.
3. `gate.tsv`, then each sample's per-family table and TSD-length table.
4. The consensus engine each read set actually used, read from its sites
   file's schema line (`consensus_engine=abpoa` or `spoa`).
5. The timing summary: the last `status == ok` row per stage (including
   `lr-place`) of each set's `timing.tsv` (reruns append `FileExistsError`
   rows, which are dropped).
6. One check line per gated row and metric, e.g.
   `main:hifi_cov20x_rep1: bp_exact_rate 0.9700 >= 0.90`, then the verdict
   line `GATE: PASS` or `GATE: FAIL`. A gated row missing from `gate.tsv`
   prints `missing` and fails. The job exits 0 either way.

## Rerun behaviour

Each stage is skipped when its output exists (each stage writes its output
atomically): `<set>.lr.bam` + `.bai` (`lr-align`), `<set>.signatures.tsv.gz`
(`lr-signatures`), `<set>.clusters.tsv.gz` (`lr-cluster`),
`<set>.te_hits.tsv.gz` (`lr-annotate`), `<set>.calls.tsv.gz` (`lr-call`),
`<set>.sites.tsv.gz` + `<set>.te_insertions.fa` (`lr-place`).

The job stops with an error, asking you to remove that set directory and
resubmit, when:

- a BAM exists without its `.bai` (an interrupted `lr-align`);
- a sites table exists without its FASTA;
- a stage's existing output is older than an input it was made from, i.e. an
  earlier stage was rebuilt after it. Signatures are checked against the BAM,
  clusters and TE hits against the signatures, calls against the clusters,
  signatures and TE hits, sites against the calls, clusters and signatures.

To rerun only placement (e.g. with another `CONSENSUS_ENGINE`), delete the
`<set>.sites.tsv.gz` and `<set>.te_insertions.fa` of each set, or use a new
`OUT`.

Scoring always reruns; `gate.tsv`, the per-family tables and the TSD-length
tables are written to a `.tmp` file and moved into place.

## Outputs

`$OUT/<panel>/<platform>_<sample>/` and
`$OUT/<panel>/<platform>_<sample>_control/` (`<panel>` is `main` or `short`),
one per read set: the L3 files (`<set>.lr.bam` + `.bai`,
`<set>.lr.meta.tsv`, `<set>.signatures.tsv.gz`, `<set>.clusters.tsv.gz`,
`<set>.te_hits.tsv.gz`, `<set>.calls.tsv.gz`), plus `<set>.sites.tsv.gz` and
`<set>.te_insertions.fa` from `lr-place`, and `timing.tsv`. The control
reads come from the reference with no inserts.

`$OUT/gate.tsv`, one row per sample (`score_placement.py`), labelled
`<panel>:<platform>_<sample>`. Scored sites are the PASS sites of the
scored tiers (`spanning` for `main`; `spanning,clip_only` for `short`):

| Column | Meaning |
|---|---|
| `label` | `<panel>:<platform>_<sample>` |
| `n_truth` | truth sites in `truth_events.tsv` |
| `n_scored` | scored sites |
| `tp` | matched (truth, site) pairs: same chrom, within `MAX_DIST` bp, same family |
| `recall` | `tp / n_truth` (gated at 20x) |
| `precision` | `tp / n_scored` (gated at 20x) |
| `f1` | `2 * tp / (n_truth + n_scored)` |
| `bp_exact`, `bp_exact_rate` | matched pairs with breakpoint = truth position, and that over `tp` (rate gated, main panel) |
| `tsd_exact`, `tsd_exact_rate` | matched pairs with the truth TSD sequence, and that over `tp` (rate gated, main panel) |
| `placed`, `unplaced`, `one_sided` | scored sites by placement (`placed` = `consensus` + `single_read`) |
| `split_sites` | scored sites split from a composite insert |
| `n_long`, `tp_long`, `recall_long` | truth sites whose TE is >= `LONG_TE_MIN` bp, matched, recall |
| `control_scored` | scored sites on the control: all false positives |

`$OUT/<panel>/<platform>_<sample>.per_family.tsv`: `family n_truth tp
recall n_scored precision bp_exact tsd_exact`, one row per family in the
truth or in the scored sites.

`$OUT/<panel>/<platform>_<sample>.tsd_lengths.tsv`: `truth_tsd_length
called_tsd_length n` over matched pairs.

Score one sample by hand (the per-family and TSD-length paths must not
exist):

```bash
pixi run --frozen python validation/longread_l4/score_placement.py \
  --truth tests/data/longread_small/truth_events.tsv \
  --sites validation/longread_l4/output/main/hifi_cov20x_rep1/hifi_cov20x_rep1.sites.tsv.gz \
  --control validation/longread_l4/output/main/hifi_cov20x_rep1_control/hifi_cov20x_rep1_control.sites.tsv.gz \
  --te-library tests/data/longread_small/config/te_library.fa \
  --label main:hifi_cov20x_rep1 --header
```
