# Long-read L8: precision — implementation plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task.

**Goal:** remove long-read "ghost" false calls and low-coverage clip-only
calls in lr-call without losing true calls.

**Architecture:** two lr-call filter rules (coverage filter extended to
clip-only; new `shared_reads` filter resolving reads shared by distant
calls), option plumbing through run-all and Nextflow, a before/after panel
gate scored against truth.

**Tech Stack:** Python 3.12 (pixi), pytest, Nextflow/nf-test (option sync).

Design: `plans/2026-12-13-long-read-l8-design.md` (approved 2026-12-13).

## Fixed facts

| Name | Value |
|---|---|
| Worktree | `/bigdata/stajichlab/nmath020/github/github_tools/RelocaTE/RelocaTE3_jason/RelocaTE3-lr-l8`, branch `feat/long-read-l8` from main `fad14a5` |
| lr-call | `src/RelocaTE3/longread/call.py` (rules in module docstring; filters ~341-361; `CallParams` ~200-225, `min_te_coverage` 0.80); `FilterReason` in `model.py` ~244; CLI `cmd_lr_call` in `longread/cli.py`; run-all stage args in `longread/run.py` |
| Read ids | from the signatures table's `read_id` column or by splitting a signature id on `:(INS|CLIP|SPLIT_INS):` — read names can contain `:` (simulated reads do) |
| Panels | `RELOCATE3_LR_{SMALL,SHORT,GENOTYPE,ABSENCE}_PANEL` -> `/rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new/results/chr3_lr_{small,short,genotype,absence}`; tiny fixture `tests/data/longread_tiny` |
| Option sync | `tests/nextflow_schema_test.py`, `tests/nextflow_modules_args_test.py`, `tests/run_all_read_type_test.py` (run-all option partition) |
| Previous gate scripts | `validation/longread_l7/` (before/after runner), `validation/longread_l4/score_placement.py` (scoring against truth) |
| Run tests | `pixi run --frozen python -m pytest -o addopts="" -q -p no:cacheprovider <files>` |
| Lint | `PRE_COMMIT_HOME=$HOME/.cache/pre-commit-l6 pixi exec --spec pre-commit --spec python=3.11 pre-commit run --files <files>` |

Rules: compute via sbatch or compute nodes; never bare `git stash`; TDD;
commits end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`
and `Claude-Session: https://claude.ai/code/session_01CT7G8cegsRz9swmwiAErPL`.

### Task 1: coverage filter on clip-only calls
`LOW_TE_FRACTION` for clip-only calls too (same threshold); docstring rule
8; tests (clip-only low coverage filtered, high kept; spanning unchanged);
update tests that pinned the old behaviour. Commit.

### Task 2: `shared_reads` filter
`FilterReason.SHARED_READS`; `CallParams.shared_read_window` (default
50,000; 0 disables); the ranking and claiming walk from the design; call
rows keep one row per group; deterministic. CLI `--shared-read-window` on
lr-call and run-all (long-read only option), Nextflow param
`shared_read_window` + module args + schema + docs (option-sync tests).
Tests: ghost on another chromosome loses its reads and is filtered; nearby
pair sharing a read both kept; ranking order; window edge; 0 disables;
read ids with colons. Commit.

*Note 2026-12-14:* the default became 500,000 bp after the first panel gate
(one true call lost at 50 kb; see the design's 2026-12-14 section).

### Task 3: gate scripts (controller runs via sbatch)
`validation/longread_l8/`: run-all before (`fad14a5` detached worktree) and
after on the tiny fixture and small/genotype/absence panels (HiFi + ONT-HQ),
score PASS calls against each panel's truth (reuse the L4 scorer or the
panel truth format), print per-sample TP/FP/FN, precision and recall before
vs after, list true calls lost, verdict `GATE: PASS` iff precision >= before
and recall drop <= 0.5 percentage points everywhere. README. Commit.

### Task 4: docs, results note, review, PR
L3 design amendment, CHANGELOG, `docs/source/output.rst` filter list,
`docs/2026-12-xx-long-read-l8.md`; full suite; final review; ask the
maintainer before push/PR/merge. Then relocate-benchmark rerun (separate,
new caller key).
