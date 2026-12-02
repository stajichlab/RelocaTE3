# Long-read L5b gate

Checks two things:

- `relocaTE3 lr-absence` finds the annotated reference TE copies that the
  long reads lack, and says whether each one is gone from both haplotypes
  (homozygous) or from one (heterozygous).
- The `lr-place --ref-te-annotation` filter `ref_te_boundary` removes the
  clip-only false calls at reference Truncator/RIRE3 copies on the L4 short
  panel without losing a true site.

The absence panel is the simulated Chr3 absence panel: 40 annotated copies
deleted, 21 homozygous and 19 heterozygous, across five length bins.

Design and decisions: `plans/2026-12-01-long-read-l5b-design.md` (section
"Decisions (2026-12-01)", row "Gate"); plan:
`plans/2026-12-01-long-read-l5b-plan.md` (Tasks 7 and 8). Builds on the L4
and L5 gates (`validation/longread_l4/`, `validation/longread_l5/`).

**Gate:**

- Absence panel (`tests/data/longread_absence`), 30x, on both `ont-hq` and
  `hifi`: `recall` >= 0.90, `precision` >= 0.95, `class_accuracy` >= 0.90
  (of the matched copies, the share called with the truth class), and
  `control_called` <= 0 (no absence called on the reference-only control).
- Flag check, L4 short panel (`tests/data/longread_short`), `ont-hq` 20x,
  tiers `spanning,clip_only`: the flagged run's `tp` is not lower than the
  unflagged run's (no true site lost), and the flagged run has no false PASS
  site (`n_scored - tp` <= 0). The L4 run's only false PASS sites were its 6
  clip-only calls at Chr3:731212-732408 (Truncator) and
  Chr3:1648662-1651158 (RIRE3) (`docs/2026-11-26-long-read-l4.md`), so 0
  means all 6 are filtered. Any other false site would also fail the check;
  the log prints the false PASS count before and after so the two cases can
  be told apart.

A called absence is an `lr-absence` row with genotype `homozygous` or
`heterozygous`. It matches a truth copy when it names the same copy id, or
when its deletion span overlaps the copy by at least 80% of each one's
length; matching is greedy one-to-one, largest overlap first
(`score_absence.py`). One truth copy, TE111569 (OSTE26, 969 bp,
heterozygous), has RepeatMasker class Satellite. `lr-absence` skips non-TE
classes by default, so the scorer leaves it out of the scored truth and
counts it in `n_truth_non_te`: 39 copies are scored.

Reported, not gated: recall and class by length bin, unannotated deletions,
the `ref_te_boundary` counts of every flagged `lr-place` run, and the L5
genotype panel rerun with the filter on (`l5_check.tsv`).

## Run

From the repo root, on a checkout with the pixi `default` env installed and
the three panels linked (gitignored symlinks; see
`docs/long-read-test-panel.md`):

```bash
mkdir -p logs && sbatch validation/longread_l5b/run_gate.slurm
```

The job requests partition `epyc`, 8 CPUs, 48 GB and 4 h, as the L4 and L5
gates: the abPOA consensus engine needs AVX2 and dies with SIGILL on the
cluster's Opteron nodes. With `CONSENSUS_ENGINE=auto` (the default)
`lr-place` falls back to spoa when abPOA cannot load. Measured
(`sacct -j <job> -o JobID,Elapsed,MaxRSS`, batch step): from scratch 5 min
34 s, peak RSS 6.2 GB (job 32648227, MaxRSS 6170708K); the rerun after the
`ref_te_boundary` change, reusing every unchanged stage's output, 1 min
08 s, 5.9 GB (job 32649307, 5869732K). Results:
`docs/2026-12-02-long-read-l5b.md`.

Overridable environment variables:

| Variable | Default |
|---|---|
| `ABSENCE_PANEL` | `tests/data/longread_absence` |
| `SHORT_PANEL` | `tests/data/longread_short` (L4 short panel) |
| `GENOTYPE_PANEL` | `tests/data/longread_genotype` (L5 panel, reported only) |
| `GENOME` | `tests/data/sim_genome/MSU7.Chr3_2M.fa` (all three panels) |
| `REF_TE_ANNOTATION` | `$ABSENCE_PANEL/config/annotation.gff3` |
| `FAMILY_MAP` | `validation/longread_l5b/family_map.tsv` |
| `SHORT_TE_LIBRARY` | `$SHORT_PANEL/config/te_library.fa` |
| `GENOTYPE_TE_LIBRARY` | `$GENOTYPE_PANEL/config/te_library.source.fa` |
| `OUT` | `validation/longread_l5b/output` |
| `MAX_DIST` | 50 (bp; short and genotype scoring) |
| `MIN_RECALL` | 0.90 (absence, 30x rows) |
| `MIN_PRECISION` | 0.95 (absence, 30x rows) |
| `MIN_CLASS_ACCURACY` | 0.90 (absence, 30x rows) |
| `MAX_CONTROL_CALLED` | 0 (absence controls) |
| `MAX_FLAGGED_FP` | 0 (false PASS sites, flagged short run) |
| `CONSENSUS_ENGINE` | `auto` (`auto`, `abpoa` or `spoa`) |
| `LONG_TE_MIN` | 4000 (bp; L4 scorer long-TE subset) |

**Annotation and family map.** All three panels use the same Chr3 2 Mb
reference, so one annotation serves them all: the absence panel's lifted
RepeatMasker GFF3. It has a copy id (`ID=`, the truth `copy_id`) and a
class (`Class=`) for each copy. The BED next to it has neither, so the
scorer cannot use it. The `ref_te_boundary` filter compares the site
family (a TE library name, e.g. `Truncator`) with the copy family (the
first word of the RepeatMasker name, e.g. `TRUNCATOR2_OS`). Without a map,
no library family matches any copy except `Gaijin`.
`family_map.tsv` maps the RepeatMasker names of the library families to
the library names: `TRUNCATOR2_OS` -> `Truncator`, `RIRE3_LTR` -> `RIRE3`,
`RIRE2_LTR` and `RIRE2_I-int` -> `RIRE2`, `BAJIE_LTR` -> `Bajie`. These are
the 68 library-family copies counted in the design (43 Gaijin, 16 RIRE2,
4 Truncator, 4 Bajie, 1 RIRE3). `lr-absence` gets no map: its scoring does
not use the family.

`lr-absence` parameters (`--min-overlap`, `--min-depth`, `--error-rate`,
`--somatic-af`, ...) are left at their defaults; changing them is a
maintainer decision, not gate tuning.

## Read the log

`logs/longread_l5b_gate.<jobid>.log`, in order:

1. Run parameters: host, CPU model and whether it has AVX2, commit (and
   dirty file count), the three panels, genome, annotation (with its
   sha256), family map, TE libraries, requested consensus engine,
   thresholds, `relocaTE3 --version`.
2. One line per stage per read set, `<panel>:<set>`: run, or skipped
   because its output exists. Absence sets run `lr-align` and `lr-absence`.
   Short sets run `lr-align` ... `lr-call`, then `lr-place` twice
   (`ref_te_boundary no`, then `yes`). Genotype sets run `lr-align` ...
   `lr-call`, `lr-place` (`ref_te_boundary yes`) and `lr-genotype`.
3. `gate.tsv`, then each absence sample's per-length-bin table.
4. `flag_check.tsv` (L4 scorer columns; rows `...:unflagged` and
   `...:flagged`).
5. Per flagged `lr-place` run: how many sites got `ref_te_boundary`, and how
   many of them had no other filter (they would have PASSed), by tier.
6. `l5_check.tsv` (L5 scorer columns), to compare with
   `docs/2026-11-30-long-read-l5.md`.
7. The timing summary: the last `status == ok` row per stage of each
   `timing.tsv` (the flagged short `lr-place` runs are listed as
   `short:<set>:flagged`).
8. One check line per gated row and metric, e.g.
   `absence:hifi_cov30x_rep1: recall 0.9744 >= 0.90`. Then, for the
   flag check, `false PASS sites 6 unflagged -> 0 flagged; tp 196 -> 196`
   and its two checks. Last comes the verdict line, `GATE: PASS` or
   `GATE: FAIL`. A gated row or value missing from its table prints
   `missing` (or `no 30x row`) and fails. The job exits 0 either way.

## Rerun behaviour

Each stage is skipped when its output exists (each stage writes its output
atomically): `<set>.lr.bam` + `.bai` (`lr-align`), `<set>.ref_absence.tsv.gz`
(`lr-absence`), `<set>.signatures.tsv.gz` (`lr-signatures`),
`<set>.clusters.tsv.gz` (`lr-cluster`), `<set>.te_hits.tsv.gz`
(`lr-annotate`), `<set>.calls.tsv.gz` (`lr-call`), `<set>.sites.tsv.gz` +
`<set>.te_insertions.fa` (`lr-place`; the flagged short run in
`<set>/flagged/`), `<set>.genotypes.tsv.gz` (`lr-genotype`).

The job stops with an error, asking you to remove that set directory and
resubmit, when:

- a BAM exists without its `.bai` (an interrupted `lr-align`);
- a sites table exists without its FASTA;
- a skipped stage's output is older than an input it was made from: as in
  L5, plus the absence table against the BAM and the annotation, and a
  flagged sites table against the annotation and the family map;
- a skipped absence table or flagged sites table records an annotation
  sha256 (`annotation_sha256`, `ref_te_annotation_sha256` in its schema
  line) other than `REF_TE_ANNOTATION`'s, or an unflagged sites table
  records one at all.

Scoring always reruns. `gate.tsv`, `flag_check.tsv`, `l5_check.tsv` and the
per-bin tables are written to a `.tmp` file and moved into place.

## Outputs

`$OUT/<panel>/<platform>_<sample>/` and
`$OUT/<panel>/<platform>_<sample>_control/` (`<panel>` is `absence`, `short`
or `genotype`), one per read set, each with `timing.tsv`:

- absence: `<set>.lr.bam` + `.bai`, `<set>.lr.meta.tsv`,
  `<set>.ref_absence.tsv.gz`;
- short: the L4 files (`<set>.lr.bam` ... `<set>.sites.tsv.gz`,
  `<set>.te_insertions.fa`), unflagged; `flagged/` holds the flagged
  `lr-place` run's sites, FASTA and `timing.tsv`;
- genotype: the L4 files (flagged `lr-place`) and `<set>.genotypes.tsv.gz`.

`$OUT/gate.tsv`, one row per absence-panel sample (`score_absence.py`),
labelled `absence:<platform>_<sample>`:

| Column | Meaning |
|---|---|
| `label` | `absence:<platform>_<sample>` |
| `n_truth` | scored truth copies (non-TE classes left out) |
| `n_truth_non_te` | truth copies of non-TE RepeatMasker classes (1: TE111569, Satellite) |
| `n_called` | absence rows called `homozygous` or `heterozygous` |
| `tp` | matched (truth copy, called row) pairs |
| `recall`, `precision` | `tp / n_truth`, `tp / n_called` (gated at 30x) |
| `class_matched` | matched pairs (= `tp`) |
| `class_correct` | of those, called class = truth class |
| `class_accuracy` | `class_correct / class_matched` (gated at 30x) |
| `unannotated` | `unannotated_deletion` rows (deletions matching no copy) |
| `control_called` | called rows on the control: all false (gated, 0) |

`$OUT/absence/<platform>_<sample>.per_bin.tsv`: per copy length bin (`<500`,
`500-999`, `1000-2999`, `3000-5999`, `>=6000`): `n_truth`, `tp`, `recall`,
`class_correct`, and over the matched calls the median `allele_fraction`,
`alt_reads` and `ref_reads`.

`$OUT/flag_check.tsv`: `score_placement.py` rows for the short sample,
`short:<set>:unflagged` and `short:<set>:flagged`; columns as in
`validation/longread_l4/README.md`. False PASS sites are `n_scored - tp`.

`$OUT/l5_check.tsv`: `score_genotypes.py` rows (label
`genotype:<platform>_<sample>`) for the genotype panel with the filter on;
columns as in `validation/longread_l5/README.md`. Reported only.

Score one absence sample by hand (the per-bin path must not exist):

```bash
pixi run --frozen python validation/longread_l5b/score_absence.py \
  --truth tests/data/longread_absence/truth_absence.tsv \
  --absences validation/longread_l5b/output/absence/hifi_cov30x_rep1/hifi_cov30x_rep1.ref_absence.tsv.gz \
  --annotation tests/data/longread_absence/config/annotation.gff3 \
  --control validation/longread_l5b/output/absence/hifi_cov30x_rep1_control/hifi_cov30x_rep1_control.ref_absence.tsv.gz \
  --label absence:hifi_cov30x_rep1 --header
```

`--include-somatic` also counts `somatic_loss` rows as called;
`--include-non-te` scores the Satellite copy too (use it with an
`lr-absence --include-non-te` run).
