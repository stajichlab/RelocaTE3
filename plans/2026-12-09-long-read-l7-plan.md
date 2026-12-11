# Long-read L7: real whole genomes — implementation plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task.

**Goal:** `run-all --read-type` finishes on real whole-genome ONT data in
normal memory and time by skipping placement and genotyping work on calls
lr-call already filtered, with every `results/ALL.*` file unchanged.

**Architecture:** new `Placement.SKIPPED` and genotype class
`NOT_GENOTYPED`; lr-place / lr-genotype work and load inputs only for
passed calls; lr-absence stops genotyping unannotated deletions.

**Tech Stack:** Python 3.12 (pixi), pysam, pytest.

Design: `plans/2026-12-09-long-read-l7-design.md` (approved 2026-12-09).

## Fixed facts

| Name | Value |
|---|---|
| Worktree | `/bigdata/stajichlab/nmath020/github/github_tools/RelocaTE/RelocaTE3_jason/RelocaTE3-lr-l7`, branch `feat/long-read-l7` from `59b2eb8` (main `2dcbaac` + duplicate-signature fix) |
| Code | `src/RelocaTE3/longread/{model,tables,place,genotype,absence,export,cli,run}.py` |
| Filters | lr-call sets `no_te_hit`, `few_te_reads`, `family_discordant`, `low_support`, `low_te_fraction` (`call.py:341-361`); place adds `duplicate` (PASS sites only, `place.py:867`) and `ref_te_boundary` (`place.py:936-949`); nothing removes a filter |
| Export | PASS genotypes only (`export.py:325`); absence export keeps homozygous/heterozygous (`export.py:406`) |
| Pinned intermediate tests | `tests/longread_cli_test.py:519-525,676,688,696-697,715,768,870`; `tests/longread_export_cli_test.py:50,180`; `tests/longread_place_test.py:733,859-871,1023-1029,1180,1526` |
| Panels (env vars when not linked) | `RELOCATE3_LR_*_PANEL` -> `make_simulation_new/results/chr3_lr_{small,short,genotype,absence}`; tiny fixture `tests/data/longread_tiny` |
| Run tests | `pixi run --frozen python -m pytest -o addopts="" -q -p no:cacheprovider <files>` |
| Lint | `PRE_COMMIT_HOME=$HOME/.cache/pre-commit-l6 pixi exec --spec pre-commit --spec python=3.11 pre-commit run --files <files>` |

Rules: compute via sbatch or on compute nodes; never bare `git stash`; TDD;
commits end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`
and `Claude-Session: https://claude.ai/code/session_01CT7G8cegsRz9swmwiAErPL`.

### Task 1: lr-place skips filtered calls
`Placement.SKIPPED`; `place_calls` places only `call.passed` calls, others
get a skipped `Site` (breakpoint = call position, empty TSD/consensus,
filters kept, no FASTA record); stats gain `skipped`; `cmd_lr_place` streams
calls first and loads only the clusters/signatures named by passed calls.
Tables read/write `skipped`. TDD: filtered call -> skipped site, no
consensus attempted, missing signatures of filtered calls are fine, PASS
sites unchanged; update pinned tests. Commit.

### Task 2: lr-genotype skips them too
Genotype class `not_genotyped` (empty counts/AF) for sites whose call did not
pass lr-call; only needed clusters/signatures loaded. Export unaffected
(PASS only) but tested with `not_genotyped` rows present. TDD. Commit.

### Task 3: lr-absence
Unannotated deletion clusters get `not_genotyped` instead of a BAM fetch;
annotated copies unchanged. TDD (absence panel exact results unchanged).
Commit.

### Task 4: docs
Design-doc rule updates (L3/L5 notes), CHANGELOG Unreleased, module
docstrings, `docs/` results note skeleton. Commit.

### Task 5: gate scripts (controller runs via sbatch)
`validation/longread_l7/`: (a) panels before/after: run-all on the tiny
fixture and the small/genotype/absence panels with a `59b2eb8` checkout and
with L7, compare every `results/` file byte for byte; (b) real NB from FASTQ
on L7 (48 GB, epyc): per-stage time/peak RSS, PASS count. README. Commit.

### Task 6: results note, final review, PR
`docs/2026-12-xx-long-read-l7.md`; full suite; final whole-branch review;
ask the maintainer before push/PR/merge.
