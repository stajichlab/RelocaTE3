# Long-read L6: Nextflow and one-command CLI — implementation plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task.

**Goal:** Long-read samples run through `run-all`/`run-batch --read-type`
and through the Nextflow pipeline next to short-read samples, into one
cohort; a CI test profile on a tiny copied fixture; pipeline = CLI on the
small panel.

**Architecture:** a CLI driver for the long-read stage chain; schema and
sheet parsing gain `read_type` and `bam`; nine long-read modules and a
`long_read_sample` subworkflow; the main workflow branches by read type.

**Tech Stack:** Python 3.12 (pixi), Nextflow + nf-schema + nf-test (pixi
env `nf`), pytest.

Design: `plans/2026-12-02-long-read-l6-design.md` (approved 2026-12-02).

---

## Fixed facts

| Name | Value |
|---|---|
| Worktree | `/bigdata/stajichlab/nmath020/github/github_tools/RelocaTE/RelocaTE3_jason/RelocaTE3-lr-l6`, branch `feat/long-read-l6` from main `a9c96bc` |
| Pipeline | `main.nf` (samplesheetToList + `groupLanes`), `workflows/relocate3.nf`, `subworkflows/local/{one_sample,prepare_genome,software_environment,te_search_scatter}.nf`, `modules/local/*/main.nf` (header comment documents inputs/outputs; `versions.yml`), `conf/{base,modules,test,hpcc}.config`, `nextflow_schema.json`, `assets/schema_input.json`, `nf-test.config`, `tests/nextflow/` |
| Pipeline tests | `tests/nextflow_{schema,profiles,modules_args,boolean_params,resume,startup,parity_script}_test.py`, `tests/pipeline_test.py`, `tests/pipeline_docs_test.py` |
| CI | `.github/workflows/ci.yml`: pytest (pipeline env), `pixi run -e nf nf-test test`, `pixi run -e nf nextflow lint .` |
| Existing params | `te_library`, `repeatmasker` (RM .out; reused as the long-read reference TE annotation), `te_name` ('repeat'), `target` ('ALL') |
| Long-read CLI | `lr-align`, `lr-signatures`, `lr-cluster`, `lr-annotate`, `lr-call`, `lr-place` (`--ref-te-annotation`, `--family-map`, `--consensus-engine`), `lr-genotype`, `lr-export` (`--ref-te-annotation`, `--ref-absence`, `--target`, `--te-name`), `lr-absence` (`--annotation`, `--family-map`) |
| Panels | `tests/data/longread_{small,short,genotype,absence}` (links) |
| Run tests | `pixi run --frozen python -m pytest -o addopts="" -q -p no:cacheprovider <files>`; nf-test `pixi run -e nf nf-test test <path>` |
| Lint | `PRE_COMMIT_HOME=/scratch/nmath020/$SLURM_JOB_ID/pre-commit pixi exec --spec pre-commit --spec python=3.11 pre-commit run --files <files>`; `pixi run -e nf nextflow lint .` |

Rules: compute on compute nodes or via sbatch; never bare `git stash`;
one implementer per worktree; no simulation code in RelocaTE3 (the tiny
fixture is built in make_simulation_new and copied); no real-data or
cross-tool tests here (relocate-benchmark); commits end with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and
`Claude-Session: https://claude.ai/code/session_01CT7G8cegsRz9swmwiAErPL`.

---

### Task 0: baseline
Links resolve; full pytest suite + `nf-test test` + `nextflow lint` on a
compute node; record counts. No commit.

### Task D1: tiny long-read fixture (workspace; toolkit only if needed)
`pipeline/make_chr3_lr_tiny/` in make_simulation_new: a ~100 kb slice of
the Chr3 2 Mb fixture with 4–6 library-family insertions (incl. one
homozygous, one heterozygous) and one deleted annotated reference copy
(homozygous), HiFi and ONT-HQ ~10x (enough reads for min support), plus
the slice's RepeatMasker annotation (RM `.out` or GFF3) and the 14-family
library; LF-only TSVs; total under ~5 MB. Truth tables. Then copy the
result into RelocaTE3 `tests/data/longread_tiny/` (reads gzipped, a
`PROVENANCE.md` naming the workspace pipeline, toolkit commit and
checksums). Commit `tests: tiny long-read fixture (copied from
make_simulation_new)`.

### Task 1: `run-all`/`run-batch --read-type`
Read `cmd_run_all`/`cmd_run_batch` in `src/RelocaTE3/cli.py`. Add
`--read-type {short,ont,ont-hq,hifi,clr}` (default short). A long-read
type runs the eight stages (+ `lr-absence` when `--repeatmasker` is given,
passed as the annotation; `lr-place`/`lr-export` get it as
`--ref-te-annotation`) in-process via the long-read command functions,
writing `<outdir>/longread/` stage tables and `<outdir>/results/ALL.<te>.*`.
Reject short-read-only options with a long-read type and the reverse
(clear message; list them). Skip completed stages on rerun (outputs exist),
as run-all does. `run-batch` passes `read_type` from its sheet. TDD:
option validation; a synthetic end-to-end run (needs tools); rerun skips.
Commit.

### Task 2: sample sheet schema and parsing
`assets/schema_input.json` (+ `nextflow_schema.json` params
`ref_te_family_map`, `consensus_engine`): `read_type` (enum, default
short), `bam` (path, `.bam`/`.cram`); the rules from the design
(`fastq_2`/`genotype_bam` short only; `bam` long only; exactly one of
fastq_1/bam for long rows; one read type per sample — enforce the last in
`groupLanes` with a clear error). `groupLanes` emits read_type in meta.
Update the schema/param sync tests and add sheet validation tests
(nf-test or pytest invoking nextflow as the existing tests do). Commit.

### Task 3: long-read modules
`modules/local/relocate3_lr_{align,signatures,cluster,annotate,call,place,genotype,export,absence}/main.nf`
in the existing module style (header comment, tag, label, inputs as
`[meta, ...]`, `versions.yml`, `export TMPDIR`); `conf/modules.config`
publish rules under `<outdir>/<sample>/longread/` and `results/`; labels
(`process_high` for lr-align/lr-place, `process_medium` lr-annotate/
lr-absence, else `process_single`). Update `tests/nextflow_modules_args_test.py`
if it enumerates modules. Module nf-tests only where the repo already has
them for short-read modules. Commit.

### Task 4: subworkflow and workflow branching
`subworkflows/local/long_read_sample.nf` (stage chain; absence and flag
only when `params.repeatmasker`); `workflows/relocate3.nf` branches the
grouped samples by `meta.read_type` (short -> existing path unchanged; long
-> LONG_READ_SAMPLE); characTErized tables from both feed RELOCATE3_COHORT;
versions mixed. `nextflow lint` clean. Commit.

### Task 5: `test_longread` profile and CI
`conf/test_longread.config` + a sheet `tests/data/samplesheet_longread.csv`
(HiFi + ONT-HQ from `longread_tiny`, one short-read sample from the Chr3
fixture); profile in `nextflow.config`; an nf-test pipeline test asserting
per-sample outputs and a 3-sample cohort; CI picks it up via
`nf-test test`. Run it locally (compute node). Commit.

### Task 6: parity check script `validation/longread_l6/run_parity.slurm`
On the small 20x panel (HiFi, ONT-HQ): run `run-all --read-type` (CLI) and
the pipeline (pixi profile) into separate outdirs; compare unzipped long-read
tables and the short-read-format files row for row (ignoring timing files
and gzip headers); print PASS/FAIL. README. sbatch run by the controller.
Commit.

### Task 7: docs and PR
`docs/usage` / README long-read section (sheet columns, params, examples),
results note `docs/2026-12-xx-long-read-l6.md`, pointers, full suite,
lint, push over HTTPS, PR; merge when the maintainer says so.
