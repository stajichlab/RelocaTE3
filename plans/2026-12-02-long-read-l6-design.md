# Long-read L6: Nextflow and one-command CLI (design)

**Date:** 2026-12-02 (America/Los_Angeles)
**Status:** approved by the maintainer 2026-12-02; implementation plan next.
**Parent:** `plans/2026-11-09-long-read-algorithm-proposal.md` milestone L6
(decision 6: `run-all`, `run-batch` and the pipeline sample sheet gain
`--read-type`). Builds on L2–L5b (`docs/2026-12-02-long-read-l5b.md`).

## Purpose

Run long-read samples through the Nextflow pipeline and through one CLI
command, side by side with short-read samples, into one cohort.

## Decisions (2026-12-02)

| Question | Decision |
|---|---|
| Scope | L6 = Nextflow + `run-all`/`run-batch --read-type` only. Real-data validation (the lab's ONT lines, NB, parents, RILs) and comparison with other TE callers are NOT RelocaTE3 work: they belong in `relocate-benchmark`, together with the final large R2 / R3 / other-tools benchmark and its dashboard (calls, memory, run time) before the first release |
| Structure | Approach A: a long-read subworkflow with one module per stage; the main workflow branches samples by `read_type`; both paths feed the same `cohort` and MultiQC. Rejected: one `run-all` module per sample (coarse resume and resources); a separate long-read entry workflow (no mixed cohorts) |
| CI test data | A tiny long-read fixture (~100 kb Chr3 slice, a few insertions, one deleted reference copy, HiFi + ONT-HQ ~10x, a few MB) built with the simulate_data toolkit in make_simulation_new and COPIED into `tests/data/longread_tiny/`, so CI runs the long-read test profile |
| Long-read annotation parameter (decided 2026-12-04, maintainer) | KEEP `long_read_ref_te_annotation`. Why: short-read find-reference reads only a RepeatMasker `.out`; the committed Chr3 `.out` lacks TE110814 (the fixture's deleted copy), and the full annotation exists only as GFF3, so one `repeatmasker` value cannot serve both read types. Optional: without it long-read samples fall back to `repeatmasker`. Pipeline-only: `run-all` runs one read type, so its `--repeatmasker` can point straight at a GFF3 |

## Sample sheet and parameters

- Sheet columns: `sample,fastq_1,fastq_2,genotype_bam,read_type,bam`.
  `read_type` defaults to `short` (existing sheets unchanged); long-read rows
  (`ont`, `ont-hq`, `hifi`, `clr`) give reads in `fastq_1` (several rows of
  one sample are joined, like short-read lanes) or an existing BAM/CRAM in
  `bam`. Schema rules: `fastq_2` and `genotype_bam` only for `short`; `bam`
  only for long reads; exactly one of `fastq_1`/`bam` per long-read row; one
  read type per sample.
- Parameters: `te_library` (reused); `repeatmasker` (reused: the reference
  TE annotation; for long-read samples it enables `lr-absence` and the
  `ref_te_boundary` flag and is passed to `lr-export`); new
  `ref_te_family_map` (optional), `consensus_engine` (default `auto`). All
  in `nextflow_schema.json`, kept in step with the CLI by the schema test.
- `long_read_ref_te_annotation` (pipeline-only, optional; kept by
  maintainer decision 2026-12-04, see Decisions): the long-read samples'
  reference TE annotation (RepeatMasker `.out`, GFF3 or BED), in place of
  `repeatmasker`, which short-read find-reference reads as `.out` only.
  Unset: long-read samples use `repeatmasker`. `run-all` has no such option:
  it runs one read type, so its `--repeatmasker` can be a GFF3.

## CLI

`run-all` and `run-batch` gain `--read-type` (default `short`, unchanged).
For a long-read type they run `lr-align` -> `lr-signatures` -> `lr-cluster`
-> `lr-annotate` -> `lr-call` -> `lr-place` -> `lr-genotype` -> `lr-export`
(+ `lr-absence` when an annotation is given) into the same per-sample layout
(`<outdir>/results/ALL.<te>.*` plus a long-read folder for stage tables).
Short-read options given with a long-read type, or the reverse, are
rejected with a clear error (proposal decision 6).

## Pipeline

- `subworkflows/local/long_read_sample.nf`: one module per stage
  (`RELOCATE3_LR_ALIGN` … `RELOCATE3_LR_EXPORT`, `RELOCATE3_LR_ABSENCE`);
  labels give `lr-align` and `lr-place` more CPUs and memory.
- `workflows/relocate3.nf` branches the grouped samples by `read_type`;
  long-read characTErized tables join the short-read ones for `cohort`.
- Outputs per sample under `<outdir>/<sample>/` in the short-read layout.
- `test_longread` profile: one sheet with a HiFi, an ONT-HQ and a short-read
  sample (tiny fixture + the existing Chr3 short-read fixture).

## Gate

1. CI: `test_longread` runs end to end (pixi profile in CI as the short
   `test` profile does); the cohort combines all three samples.
2. Cluster (sbatch): on the small 20x panel (HiFi and ONT-HQ), the
   pipeline's long-read tables and short-read-format files equal the CLI
   run's (`run-all --read-type`), comparing unzipped contents.
3. Short-read profile and its existing parity check unchanged.

## Execution

Data first (tiny fixture), then RelocaTE3 tasks. Worktree `RelocaTE3-lr-l6`,
branch `feat/long-read-l6`; one subagent per task with reviews; one PR.
