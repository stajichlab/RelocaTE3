# Long-read L7: real whole genomes (design)

**Date:** 2026-12-09 (America/Los_Angeles)
**Status:** approved by the maintainer 2026-12-09; plan next.
**Branch:** `feat/long-read-l7` (worktree `RelocaTE3-lr-l7`), built on
`59b2eb8` (duplicate-signature fix, branch `fix/lr-duplicate-signature`);
one PR for both.

## Why

The relocate-benchmark run of `run-all --read-type ont-hq` on a real
whole-genome rice ONT sample (NB, 45 GB FASTQ, mPing library) exposed two
problems the simulated panels never hit:

1. lr-cluster stopped on a duplicate `signature_id`: two overlapping
   supplementary alignments of one read placed the same 68 bp insertion at
   the same locus. Fixed in `59b2eb8` (each id yielded once; validated on NB:
   1 duplicate dropped).
2. Scale: 1.76M signatures -> 461,913 calls, of which 4 PASS (correct for
   NB, the reference line; nearly all others are `no_te_hit`). lr-place
   loaded every signature into one dict and peaked ~101 GB (OOM at 48 GB);
   lr-genotype took 22 h 40 min genotyping all 461,913 sites; lr-absence was
   still running at the 24 h job limit.

Filters set by lr-call are final (nothing later removes one; place adds only
`duplicate`/`ref_te_boundary`), and every `results/` file is built from PASS
rows only. So work on filtered calls can be skipped without changing any
`results/ALL.*` file.

## Decisions (2026-12-09, maintainer)

| Question | Decision |
|---|---|
| Approach | Fix RelocaTE3 scaling before benchmarking real ONT (rejected: benchmark current code as-is; pause real ONT) |
| Skipped rows | Keep one row per call in `sites` and `genotypes`, explicitly marked: placement `skipped`, genotype `not_genotyped` (rejected: drop filtered rows) |

## Changes

1. **lr-place:** only calls with `call.passed` (no lr-call filters) are
   placed (consensus / single read / one-sided / unplaced as today). Every
   other call gets a `Site` with new placement `skipped`: breakpoint = call
   position, no TSD, no consensus, its filters kept, no FASTA record.
   Clusters and signatures are loaded only for placed calls (streamed
   subset, as lr-genotype does). Site ids keep today's numbering scheme.
2. **lr-genotype:** only sites whose call passed lr-call are genotyped
   (placement not `skipped`); others get genotype class `not_genotyped`
   with empty read counts / allele fraction. Only the needed clusters and
   signatures are loaded.
3. **lr-absence:** unannotated deletion clusters are no longer genotyped
   (never exported); their rows get `not_genotyped`. The whole-BAM scan is
   unchanged and measured on NB; if still too slow, a follow-up.
4. **Readers/writers and export:** new enum values round-trip through the
   table readers; lr-export unchanged in behaviour (PASS only).
5. **Docs:** L3/L5 "nothing dropped / filtered sites are genotyped" becomes
   "every call keeps a row; filtered calls are marked `skipped` /
   `not_genotyped`".

## Invariants

- Every `results/ALL.*` file byte-identical before/after on the tiny
  fixture and the small, genotype and absence panels.
- `sites` and `genotypes` still have one row per call (counts unchanged);
  rows of passed calls identical except where a skipped neighbour changed a
  `site_id` suffix (documented; never written to `results/`).

## Gate

1. Existing exact-call tests (tiny fixture, small/genotype/absence panels,
   L6 tests, nf-test) green.
2. sbatch: run-all on the panels with `2dcbaac`+dupsig (`59b2eb8`) and with
   L7; `results/` byte-identical.
3. sbatch: full real NB run from FASTQ on L7 (48 GB request): completes;
   record per-stage time and peak RSS; 4 PASS calls as before.
