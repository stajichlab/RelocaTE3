# Long-read L5: genotyping and short-read-format outputs — implementation plan

> **Implemented 2026-11-30.** Final details that differ from this text are listed in docs/2026-11-30-long-read-l5.md ("Where the plan and the code differ").

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task.

**Goal:** Add `lr-genotype` (allele fraction + genotype class per site from
alt and ref reads) and `lr-export` (the short-read per-sample files), and
pass the L5 gate on a new mixed-class Chr3 long-read panel.

**Architecture:** Two new stages after `lr-place`. `genotype.py`: pure
functions (Wilson interval, binomial genotype likelihoods, ref-read test on
one alignment) plus one pysam pass over the BAM. `export.py`: pure format
transform reusing the short-read writers (`write_insertion_tiers`, the GFF
writer, the characterize header). New table `lr-genotypes`. Test data built
outside RelocaTE3 and only symlinked.

**Tech Stack:** Python 3.12 (pixi), pysam, pytest; simulate_data
`te_benchmark_panel` (PBSIM3 + ccs) in make_simulation_new.

Design: `plans/2026-11-30-long-read-l5-design.md` (approved 2026-11-30).

---

## Fixed facts

| Name | Value |
|---|---|
| Worktree | `/bigdata/stajichlab/nmath020/github/github_tools/RelocaTE/RelocaTE3_jason/RelocaTE3-lr-l5`, branch `feat/long-read-l5` from main `ba393ae` |
| Toolkit | `/rhome/nmath020/bigdata/github/github_tools/data_sim/simulate_data`, local branch `feat/refactor-replan` (f3ed180) |
| Workspace | `/rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new`; template pipeline `pipeline/make_riceTElib_lr_benchmark/` + `config/riceTElib_lr_benchmark.toml` |
| Panel builder | `simulate-data` module `te_benchmark_panel`: classes homozygous, heterozygous, somatic_10/20/40 (`--events-per-class`); components baseline 0.60 / clone40 0.20 / clone20 0.10 / clone10 0.10; long-read platforms with a reference-only control per sample; truth columns include `biological_class`, `cellular_fraction`, **`expected_vaf`** (homozygous 1.0, heterozygous 0.5, somatic = cellular_fraction / 2, i.e. 0.05 / 0.10 / 0.20), `tsd`, `te_family` |
| Expected alt reads at 30x | homozygous 30, heterozygous 15, somatic_40 6, somatic_20 3, somatic_10 1.5 (mostly below `min_support` 2) |
| Existing panels | `tests/data/longread_small`, `tests/data/longread_short` (symlinks exist in the worktree) |
| Short-read formats | `all_nonref_insert.txt` rows (`insertions.py` ~line 207): `TE TSD sample chrom start..end strand T: R: L: ST: SR: SL: <family columns>`; tiers: `insertions.write_insertion_tiers(table, sample, reference_ins=None)`; characterize header (`characterize.py` ~line 494): `strain TE TSD chromosome.pos strand avg_flankers spanners status TE_family_support ... TE_family_resolution` (18 columns); `cohort` reads `*.all_nonref_insert.characTErized.txt` |
| Run tests | `pixi run --frozen python -m pytest -o addopts="" -q -p no:cacheprovider <files>` |
| Lint | `PRE_COMMIT_HOME=/scratch/nmath020/$SLURM_JOB_ID/pre-commit pixi exec --spec pre-commit --spec python=3.11 pre-commit run --files <files>` |

Rules: compute only on compute nodes or via sbatch (SLURM logs on shared
storage: /scratch is node-local); never bare `git stash`; short-read
modules imported, never edited; one implementer per worktree; no
simulation code in RelocaTE3; commits end with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and
`Claude-Session: https://claude.ai/code/session_01CT7G8cegsRz9swmwiAErPL`.

---

### Task 0: baseline
Symlinks resolve and are untracked; full suite on a compute node (expected
~1335 passed). No commit.

### Task D1: mixed-class Chr3 genotype panel (workspace; toolkit only if needed)
- New `pipeline/make_chr3_lr_genotype/` + `config/chr3_lr_genotype.toml`
  modeled on `make_riceTElib_lr_benchmark` and the conventions of
  `make_chr3_lr_small` (provenance, `.complete` guards, flock, checksums,
  `build_info.tsv` with `pipeline_sha256`, logs in
  `logs/chr3_lr_genotype/`, `#!/usr/bin/bash -l`, `set -euo pipefail`,
  README). Output `results/chr3_lr_genotype/`.
- Inputs: the Chr3 2 Mb reference used by the small panel
  (`input/chr3_lr_small/`, checksummed); the TE library: the small panel's
  14-family `te_library.fa` (so family names match RelocaTE3 runs on the
  other panels); whatever `--known-del` annotation `te_benchmark_panel`
  requires for this reference (derive from existing inputs; if none
  exists, stop and report what is needed).
- Settings: Chr3 only, `events_per_class = 40` (200 events), long-read
  platforms ONT-HQ and HiFi, coverage 30, replicates 1, TSD 3–5 (default),
  seed 916.
- Write a RelocaTE3-style `panel_manifest.tsv` (`sample platform coverage
  replicate reads control_reads`) and `truth_events.tsv` at the panel root
  (the toolkit's truth already has `event_id chrom position te_family
  strand tsd tsd_length biological_class` plus `cellular_fraction` and
  `expected_vaf`; if column names differ, add a small step that writes the
  RelocaTE3 names, keeping the toolkit's file untouched).
- If `te_benchmark_panel` cannot do any of this (e.g. no way to restrict to
  the given reference, or no long-read stage at a single coverage), make
  the smallest toolkit change in a toolkit worktree on a new branch with
  tests, merge into local `feat/refactor-replan`, and report.
- Submit via sbatch (`epyc`), wait, report job ids, runtime, read stats,
  truth class counts, and a check that `expected_vaf` matches the rule
  above.

### Task D2: RelocaTE3 link and shape test
`tests/data/longread_genotype` symlink (+ `.gitignore`);
`tests/longread_genotype_panel_test.py` (lookup env
`RELOCATE3_LR_GENOTYPE_PANEL`, else the link; skip naming the path): two
manifest rows (ont-hq, hifi; 30x) with reads and controls; 200 truth rows,
40 per class group; `expected_vaf` present. Docs section in
`docs/long-read-test-panel.md`. Commit `tests: link the long-read genotype
panel`.

---

### Task 1: model and `lr-genotypes` table
- `model.py`: frozen `Genotype(site: Site, alt_reads: int, ref_reads: int,
  allele_fraction: float, af_low: float, af_high: float, genotype: str,
  genotype_lr: float)`; validation: counts >= 0; 0 <= af_low <=
  allele_fraction <= af_high <= 1 (allele_fraction 0.0 when depth 0);
  genotype in `GENOTYPES = ("homozygous", "heterozygous",
  "somatic_insertion", "other")`.
- `tables.py`: `GENOTYPE_SCHEMA = "lr-genotypes"`, columns = `SITE_COLUMNS`
  + `alt_reads ref_reads allele_fraction af_low af_high genotype
  genotype_lr`; `write_genotypes(..., consensus_engine)` /
  `read_genotypes` reusing the site field helpers; floats 4 dp.
- Tests: round trip; bad values refused. Commit.

### Task 2: genotype logic (pure)
`src/RelocaTE3/longread/genotype.py`:
```python
REF_FLANK = 100; MIN_MAPQ = 20; MIN_INDEL = 50; MIN_CLIP = 100
ERROR_RATE = 0.02; SOMATIC_MAX = 0.35; MIN_DEPTH = 5

def wilson_interval(k: int, n: int, z: float = 1.96) -> tuple[float, float]
def classify(k: int, n: int, *, error_rate=ERROR_RATE, somatic_max=SOMATIC_MAX,
             min_depth=MIN_DEPTH) -> tuple[str, float]
    # log-likelihoods (scipy not needed: use math.lgamma/log):
    # hom p=1-e; het p=0.5; somatic p = clamp(k/n, e, somatic_max);
    # absent p=e -> "other". Best wins; returns (class, margin over runner-up).
    # n < min_depth -> ("other", 0.0).
def is_ref_read(aln: pysam.AlignedSegment, bp: int, *, flank=REF_FLANK,
                min_mapq=MIN_MAPQ, min_indel=MIN_INDEL, min_clip=MIN_CLIP) -> bool
    # not unmapped/secondary; mapq >= min_mapq; reference_start <= bp - flank;
    # reference_end >= bp + flank; walking the CIGAR, no I/D >= min_indel whose
    # reference position lies in [bp - flank, bp + flank]; a soft clip >= min_clip
    # counts only if its reference position (alignment start/end) is in the window.
```
Tests: Wilson for (0,10), (5,10), (10,10) against hand values; classify at
30/0 -> homozygous, 15/15 -> heterozygous, 3/27 and 6/24 -> somatic,
0/30 -> other, 2/2 -> other (depth), margin > 0; boundary pins (the
smallest k at n=30 that flips somatic -> heterozygous, computed by hand
from the likelihoods and written in the test); is_ref_read with pysam-built
`AlignedSegment`s: crossing read true; stops 1 bp short false; 60 bp
deletion in window false, outside window true; 150 bp soft clip at the
window false; MAPQ 10 false; secondary false. Commit.

### Task 3: genotype run + `lr-genotype` CLI
- `genotype_sites(sites, clusters, signatures, bam, *, reference_fasta=None,
  params...) -> list[Genotype]`: alt reads = distinct read_ids of the site's
  call signatures (union of its clusters); for each site (sorted) fetch
  `[bp - flank, bp + flank]`, count distinct read names passing
  `is_ref_read` and not in the alt set; AF, Wilson, classify.
- `lr-genotype`: `--sample -o --sites --calls --clusters --signatures --bam
  [--genome (CRAM)] [--error-rate] [--somatic-max] [--min-depth]
  [--min-mapq]`; inputs share read_type/reference_id (sites/calls/clusters/
  signatures) and the BAM sidecar check (reuse `_check_meta`); output
  `<sample>.genotypes.tsv.gz` (consensus_engine carried from the sites
  meta); timing `lr-genotype`; logs counts by class; help "Long reads, 7/8:
  genotype sites"; renumber the others to /8.
- Tests: synthetic BAM via pysam with 10 ref reads and the site's alt reads
  -> AF; end to end (needs tools) on the synthetic insert through seven
  stages -> homozygous, AF 1.0. Commit.

### Task 4: export (pure) — coordinates, rows, characterize
- Read the short-read code to pin conventions: what `ins.start`/`ins.end`
  mean in `all_nonref_insert.txt` (1-based TSD span? junction?) and in
  `chromosome.pos` (`Chr3:1132975..1132977`), what TSD text is written when
  unknown, and what the family columns contain (`_te_family_metadata_columns`).
  Write the rule in `export.py`'s docstring with file:line references.
- Cross-check on data: the short-read acceptance fixture
  (`tests/data/sim_genome`, see `tests/acceptance_test.py`) has truth
  positions; pick 3 truth sites and show the short-read row's
  `start..end` vs truth `position`/`tsd_length`; the long-read row for the
  same truth site must produce the same `start..end`. Put the 3 cases in a
  test as literal expectations (computed from short-read code reading, not
  by running export).
- `export_rows(genotypes, sample) -> (nonref_lines, characterized_lines)`:
  PASS sites only; `T:` alt, `L:`/`R:` per design (spanning reads + that
  side's clips), `ST:0 SR:0 SL:0`; family columns built from the call
  (family, family_fraction, ...) in the same column order/format as the
  short-read writer; characterize line with the exact header, `avg_flankers`
  = alt (format as the short-read writer formats floats), `spanners` = ref,
  `status` = genotype.
- GFF: call the short-read GFF writers if they accept plain values, else
  write lines matching their format (golden test).
- Commit.

### Task 5: `lr-export` CLI and cohort compatibility
- `lr-export`: `--sample -o --genotypes [--te-name (default: "ALL"? use the
  same <TE> token the short-read path uses for multi-family runs — check)]`;
  writes `<target>.<te-name>.all_nonref_insert.txt/.gff`, runs
  `write_insertion_tiers` on it, writes `characTErized.txt/.gff`; refuse
  existing; timing `lr-export`; help "Long reads, 8/8".
  Note 2026-11-30: names follow the short-read path with its defaults
  (`--target ALL`, `--te-name repeat`); the sample is the strain column
  only, so one sample per `--outdir` (was `<sample>.<TE>.*`).
- Tests: golden files; `relocaTE3 cohort` (call `RelocaTE3.cli.main`) on two
  long-read exports -> genotype matrix rows = union of PASS sites; on one
  long-read + one short-read characTErized file (use a short-read fixture
  file from tests/data or one produced by an existing test helper) -> no
  header error. Commit.

### Task 6: panel end-to-end test
`tests/longread_genotype_panel_test.py` gains (or a new file) an e2e on the
HiFi 30x set: eight stages; assert >= 70 PASS sites matched to homozygous/
heterozygous truth and >= 90% of them correctly classed; median |AF -
expected_vaf| <= 0.10. Report timing and numbers. Commit.

### Task 7: scorer `validation/longread_l5/score_genotypes.py`
Reuse L3/L4 matching (import from `validation/longread_l3/score_calls.py`;
position = breakpoint, family = first of families). Truth adds
`biological_class`, `cellular_fraction`, `expected_vaf`.
Columns: `label n_truth n_scored tp recall precision germline_matched
germline_correct germline_accuracy af_n af_median_abs_err control_scored`
plus per-group outputs: `--per-class PATH` (group = homozygous /
heterozygous / somatic_10 / somatic_20 / somatic_40: n_truth, tp, recall,
class counts, median AF, median abs AF error) and `--af-calibration PATH`
(bins of expected_vaf vs called AF). Germline = matched homozygous +
heterozygous; correct = called class equals truth class; AF error over
matched heterozygous + somatic. Tests by hand. Commit.

### Task 8: gate script `validation/longread_l5/run_gate.slurm` + README
Copy the L4 gate; add `lr-genotype` and `lr-export` (skip/stale rules);
panel = genotype panel (2 rows) + rerun of the main L4 panel scored with
the L4 scorer (reported). Cohort check: run `relocaTE3 cohort` on the two
genotype-panel exports; assert rows in `cohort.characTErized.txt` = sum of
PASS sites; record. Verdict: both 30x rows germline_accuracy >= 0.90,
af_median_abs_err <= 0.10, cohort check OK. Commit.

### Task 9: run the gate (controller)
sbatch; read; if a threshold fails, stop and report (no silent tuning; the
classification defaults are options, but changing them is a maintainer
decision).

### Task 10: docs and PR
Results note `docs/2026-12-xx-long-read-l5.md` (gate, per-class table, AF
calibration, cohort check, timing, the expected_vaf = CCF/2 fact, known
limits, plan vs code); "Implemented" pointers; full suite; lint; push
over HTTPS; PR; merge only when the maintainer says so.
