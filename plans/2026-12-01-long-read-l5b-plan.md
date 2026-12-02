# Long-read L5b: reference-TE absence and the reference-boundary filter — implementation plan

> **Implemented 2026-12-02.** Gate PASS (job 32649307, commit 3dfd9cc). Final details that differ from this text are listed in docs/2026-12-02-long-read-l5b.md ("Where the plan and the code differ").

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task.

**Goal:** Add `lr-absence` (annotated reference TE copies missing from the
sample, homozygous/heterozygous, from deletion evidence in long reads) and
the `ref_te_boundary` filter (plus RelocaTE2's tier rule), and pass the
L5b gate.

**Architecture:** A standalone stage reading the BAM once for deletions,
clustering them, matching them to the annotation and genotyping them with
L5's functions; a reference-annotation reader shared by `lr-absence`,
`lr-place` (flag) and `lr-export` (tier rule, absence export). New table
`lr-ref-absence`. Test data built outside RelocaTE3.

**Tech Stack:** Python 3.12 (pixi), pysam, pytest; simulate_data
(TEvarSim / PBSIM3) in make_simulation_new.

Design: `plans/2026-12-01-long-read-l5b-design.md` (approved 2026-12-01).

---

## Fixed facts

| Name | Value |
|---|---|
| Worktree | `/bigdata/stajichlab/nmath020/github/github_tools/RelocaTE/RelocaTE3_jason/RelocaTE3-lr-l5b`, branch `feat/long-read-l5b` from main `02ac8eb` |
| Toolkit | `/rhome/nmath020/bigdata/github/github_tools/data_sim/simulate_data`, local `feat/refactor-replan` (tip includes f3ed180, 44021b4, 3588795) |
| Workspace | `/rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new`; templates `pipeline/make_chr3_lr_genotype/` (most recent conventions: LF-only TSVs, append-only build_info read after the last `run_start`) |
| Fixture annotation | `results/chr3_lr_genotype/config/known_del.chr3_2M.gff3`: RepeatMasker GFF3 lifted from `input/ref_genome/MSU_r7.fa.RepeatMasker.out.gff` (Chr3:1,000,000–3,000,000, coordinate − 999,999), 1,133 records, `ID=TE…;Target=<name> <s> <e>;Class=…` |
| Short-read annotation code | `reference_te.py`: `ReferenceTE(chrom, start 1-based, end 1-based incl., name, family (=RM class), strand, intact)`, `parse_repeatmasker(.out)`; `ReferenceTEAnnotator.load_existing_te(path)` picks RM vs BED by the regex `repeatmasker|rm|\.out` on the PATH (hazard: any path containing "rm" is parsed as RepeatMasker); `insertions.write_insertion_tiers(table, sample, reference_ins)` uses it |
| L5 functions | `genotype.wilson_interval`, `genotype.classify` (fixed somatic AF 0.15), `genotype.check_params` |
| Panels | `tests/data/longread_small`, `longread_short`, `longread_genotype` (links in the worktree) |
| Run tests | `pixi run --frozen python -m pytest -o addopts="" -q -p no:cacheprovider <files>` |
| Lint | `PRE_COMMIT_HOME=/scratch/nmath020/$SLURM_JOB_ID/pre-commit pixi exec --spec pre-commit --spec python=3.11 pre-commit run --files <files>` |

Rules: compute only on compute nodes or via sbatch (SLURM logs on shared
storage); never bare `git stash`; short-read modules imported, never
edited; one implementer per worktree; no simulation code in RelocaTE3;
copy gate logs to `/rhome/nmath020/bigdata/relocate3_gate_archive/` before
removing a worktree; commits end with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and
`Claude-Session: https://claude.ai/code/session_01CT7G8cegsRz9swmwiAErPL`.

---

### Task 0: baseline
Links resolve and are untracked; full suite on a compute node (expected
~1510 passed). No commit.

### Task D1: absence panel (toolkit + workspace)
- Toolkit: a way to remove chosen annotated reference copies from a
  simulated sample genome, homozygous or heterozygous (two haplotypes,
  as `te_benchmark_panel` already builds), writing a truth table
  `copy_id family chrom start end length class` (1-based inclusive copy
  coordinates as in the annotation; class homozygous / heterozygous).
  Prefer reusing TEvarSim's known-deletion support if it can take an
  explicit copy list; else a small module. TDD, toolkit tests, branch +
  ff-merge into local `feat/refactor-replan`, never push.
- Workspace `pipeline/make_chr3_lr_absence/` + `config/chr3_lr_absence.toml`
  -> `results/chr3_lr_absence/`: Chr3 2 Mb fixture; the lifted annotation
  (copy it into the panel's `config/` as GFF3 and as a BED6 with
  name = Target name, and record checksums); select 40 copies of any
  family by length bins (8 < 500 bp, 8 at 500–1000, 8 at 1000–3000, 9 at
  3000–6000, 7 >= 6000), hom/het even within each bin (odd bins: one
  extra hom), deterministic seed; skip copies overlapping another selected
  copy or within 1 kb of one; ONT-HQ and HiFi 30x + reference-only
  controls; RelocaTE3-style `panel_manifest.tsv` and `truth_absence.tsv`
  (LF only); checks; README; docs note. sbatch (epyc).
- Report: selection table, toolkit SHA, job ids, read stats, checks.

### Task D2: link + shape test
`tests/data/longread_absence` (+ `.gitignore`),
`tests/longread_absence_panel_test.py` (env `RELOCATE3_LR_ABSENCE_PANEL`;
skip naming the path; use `tests/longread_panel_helpers._last_run` for
build_info): manifest rows, 40 truth rows, bins and hom/het split, the
annotation files exist and every truth copy is in them. Docs section.

---

### Task 1: annotation reader (`longread/refte.py`)
`RefCopy(copy_id, sequence_id, start (0-based), end (exclusive), name,
family, strand)`; `read_annotation(path, *, fmt=None, family_map=None,
families=None) -> list[RefCopy]` for RepeatMasker `.out` (via
`parse_repeatmasker`), RepeatMasker GFF3 (`Target=<name>`; id from `ID=`),
and BED (name column; BED6 strand); format from `fmt` or the extension
(`.out`, `.gff`/`.gff3`, `.bed`) — never the "rm" path hint; family =
first word of the name (split on whitespace and `#`), or `family_map`
(TSV name -> family); `families` filter. Also `write_bed(copies, path)`
for the tier rule. Tests with tiny hand-written files of each format.
Commit.

### Task 2: deletion evidence (pure + BAM)
`absence.py`: `DeletionEvidence(read_id, sequence_id, start, end, kind
"cigar"|"split", mapq)`; `deletions_from_alignment(aln, min_del=50)`
(CIGAR D, merging pieces within 20 bp); `split_deletions(alns_of_read,
min_del=50, max_query_gap=50)` (same strand, collinear on the read,
reference gap >= min_del; mirror L2's split-insert pairing in
`signatures.py` — read it); `collect_deletions(bam, *, min_mapq=20, ...)`
one pass, grouping a read's primary + supplementary alignments by query
name (as L2 does). Tests with pysam-built alignments. Commit.

### Task 3: cluster, match, genotype
- `cluster_deletions(evidence, window)`: same sequence; start and end each
  within `window` of the cluster's current lower medians; span = lower
  medians; deterministic.
- `match_copies(clusters, copies, min_overlap=0.8)`: reciprocal overlap;
  best overlap then smaller copy id; overlapping copies matched
  independently; unmatched -> `unannotated_deletion`.
- `count_copy_ref_reads(bam, copy, *, flank=100, min_mapq=20, min_del=50,
  alt_reads)`: reads aligned continuously across both boundaries with
  >= flank outside each and no deletion >= min_del inside.
- `genotype_absence(...)`: AF, Wilson, `classify` (map
  `somatic_insertion` -> `somatic_loss`).
- Model `RefAbsence` + table `lr-ref-absence` (meta read_type,
  reference_id, annotation, annotation_sha256).
- Tests by hand. Commit.

### Task 4: `lr-absence` CLI
`--sample -o --bam --annotation [--annotation-format] [--family-map]
[--families] [--genome (CRAM)] [--min-del 50] [--min-overlap 0.8]
[--cluster-window (default read type)] [--read-type] [--reference-id]`
(read type/reference id from the BAM sidecar when present, else options;
check consistency as other stages do); output
`<sample>.ref_absence.tsv.gz`; timing `lr-absence`; help "Long reads:
reference-TE absence (separate from the 8-stage insertion path)". End to
end on a synthetic genome with one deleted copy (build the reads by hand
in the test from a sample genome missing the copy; skip without
minimap2/samtools). Commit.

### Task 5: `ref_te_boundary` flag in `lr-place`
`--ref-te-annotation` (+ format / family-map options): after placement
and dedup, `CLIP_ONLY` or `ONE_SIDED` sites within the read type's cluster
window of a same-family copy start or end get
`FilterReason.REF_TE_BOUNDARY` (last in the enum, written last); spanning
sites never. Record the annotation name + sha256 in the sites metadata
when used. Tests. Commit.

### Task 6: `lr-export` annotation use
`--ref-te-annotation` (+ format / family-map): write the copies as a BED
into the staging dir with a name that cannot match the short-read "rm"
hint (e.g. `copies.bed` under a staging path checked not to contain
"rm"; if the staging path contains "rm", raise with a clear message) and
pass it to `write_insertion_tiers(..., reference_ins=bed)`; optional
`--ref-absence <sample>.ref_absence.tsv.gz` writes
`<target>.<te>.ref_absence.txt` (absent/het rows: copy id, family,
chrom, start..end 1-based, strand, class, AF, alt, ref). Tests (tier rule
drops a one-sided call within 3 bp of a copy boundary). Commit.

### Task 7: scorer `validation/longread_l5b/score_absence.py`
Truth `truth_absence.tsv`; scored calls = matched-copy rows with class
homozygous/heterozygous (and `--include-somatic` option); match: same
copy id, or >= 80% reciprocal overlap; recall, precision, class accuracy
(hom/het), per-length-bin table, control calls; plus `--flag-check`
mode for the L4 short panel: given an L4-style sites file with and
without the flag, report flagged FPs and lost TPs (reuse the L4 scorer).
Tests by hand. Commit.

### Task 8: gate script `validation/longread_l5b/run_gate.slurm` + README
Absence panel (2 rows) through `lr-align` + `lr-absence` (+ controls);
L4 short panel through `lr-place` with `--ref-te-annotation` (the short
panel needs the fixture annotation: use the absence panel's BED); L5
genotype panel rerun with the flag (reported). Verdict per the design.
CRLF-tolerant manifest reading. Commit.

### Task 9: run the gate (controller); Task 10: docs, PR (as L5).
