> **Implemented 2026-11-26.** Final details that differ from this text are listed in docs/2026-11-26-long-read-l4.md ("Where the plan and the code differ").

# Long-read L4: consensus, exact placement, TSDs, clip-only calls (design)

**Date:** 2026-11-25 (America/Los_Angeles)
**Status:** approved by the maintainer 2026-11-25; implementation plan next.
**Parent:** `plans/2026-11-09-long-read-algorithm-proposal.md`, milestone L4
(step 5). Builds on L3 (`docs/2026-11-19-long-read-l3.md`).

## Purpose

L3 calls carry the right family and strand but an approximate position
(3–12 bp left of truth), no TSD, and clip-only sites are not placed. L4
builds one consensus per call, realigns it to get the exact breakpoint and
observed TSD, writes the insert sequence, splits adjacent (composite)
insertions, and places clip-only calls.

## Decisions (2026-11-25)

| Question | Decision |
|---|---|
| Gate | Main panel, 20x ONT-HQ and HiFi: L3 recall and precision >= 0.95 still required; of matched calls, >= 90% exact breakpoint (call = truth position) and >= 90% exact TSD sequence. TSD-length distribution and 5x reported only |
| Clip-only test data | New ONT-HQ short-read set (mean ~4 kb, 20x, plus control) for the same Chr3 truth genome. Simulation code lives in `simulate_data`; the data is built in `make_simulation_new`; RelocaTE3 only symlinks it. Clip-only gate thresholds set after a baseline run (proposed: recall >= 0.80, precision >= 0.95) |
| Adjacent insertions | In scope: split a composite consensus insert into separate calls when genome sequence separates the TE pieces. Nested TEs (no genome between) are flagged with an ordered family list, not split |
| Structure | Approach A: new stage `lr-place` after `lr-call`. Rejected: folding placement into `lr-call` (filter changes would rerun consensus); consensus per cluster before calling (runs on filtered clusters; reworks L3's merge/vote) |
| Consensus engine (decided 2026-11-26) | `auto`: abPOA (`pyabpoa`) when it loads, else spoa (`pyspoa`) with a warning; `--consensus-engine auto\|abpoa\|spoa`; engine recorded in the output metadata. Reason: the bioconda abPOA build needs AVX2 and dies with SIGILL (uncatchable) on the cluster's Opteron 6376 nodes (`batch`/`preempt`); spoa runs everywhere. Measured 2026-11-25 on one EPYC node, 20x: same accuracy; abPOA 19–37 s and 1.3–1.6 GB vs spoa 132–155 s and 5.2 GB. abPOA is probed in a subprocess so a crash cannot kill the run |

## Data flow

```
L2/L3 stages (unchanged) ... lr-call -> <sample>.calls.tsv.gz
                                 |
           signatures (insert + 200 bp read flanks per read)
                                 v
lr-place:  per call -> read segments -> abPOA consensus
           -> junction pieces of every consensus -> one minimap2 run vs the genome
           -> exact breakpoint + observed TSD; consensus insert -> TE annotation (L3 code)
           -> composite split / nested flag; clip-only: one consensus per side
           -> <sample>.sites.tsv.gz + <sample>.te_insertions.fa
```

- New module `longread/place.py`; new table schema `lr-sites`: every call
  column plus `breakpoint`, `tsd`, `tsd_length`, `placement`
  (`consensus` / `single_read` / `unplaced` / `one_sided`),
  `consensus_length`, `insert_length`, `families` (ordered list),
  `split_from`.
- No BAM re-read: signatures already hold the insert or clipped bases and
  200 bp read flanks.
- Realignment uses minimap2 (one run per sample), as `lr-annotate` does.
- Deferred: genotyping and short-read format outputs (L5); Nextflow (L6).

## Placement rules

1. **Inputs (spanning):** segments `left_flank + insert + right_flank` from
   the call's INS/SPLIT_INS signatures (reference-forward). Only reads with
   full 200 bp flanks on both sides; at most 20, first by read id.
2. **Consensus:** >= 2 reads -> `consensus(seqs)` (abPOA, global); 1 read
   -> that segment (`single_read`); none -> `unplaced`, L3 position kept.
3. **Junctions and TSD:** left piece = left flank + first 100 bp of the
   insert; right piece = last 100 bp of the insert + right flank. All pieces
   of a sample in one minimap2 run vs the genome; each must align on the
   call's sequence within +-1 kb of its position. `breakpoint` = reference
   end of the left piece's alignment (truth convention: TSD =
   `reference[breakpoint - L : breakpoint]`). `tsd` = reference bases from
   the right piece's alignment start to `breakpoint` (empty if none).
   **TE ends win over chance matches (measured 2026-11-25):** the
   consensus is annotated against the TE library first; the left
   alignment is trimmed back to where the TE starts in the consensus and
   the right alignment forward to where it ends. Without this, a TE whose
   first/last bases happen to match the flanking genome shifts the call:
   20x exact breakpoint 72% / exact TSD 49% untrimmed vs 97% / 94% trimmed
   (HiFi and ONT-HQ alike). Junction pieces: `minimap2 -c -x map-ont
   --secondary=no` vs the genome.
4. **Insert annotation:** consensus insert (minus one TSD copy) vs the TE
   library with L3's annotation code. One family: keep it; `insert_length`
   and TE coordinates from the consensus. Composite (two TE pieces with a
   >= 10 bp stretch between that matches the genome next to the
   breakpoint): split into two calls, each with its own breakpoint and TSD
   from where that stretch aligns; `split_from` names the original call.
   Nested (two families, no genome between): keep one call,
   `families = "Retro1,mPing,Retro1"`.
5. **Clip-only calls:** one consensus per side (left: reads clipped at their
   alignment end, `inner_flank + clipped bases`; right: reads clipped at
   their alignment start). Junctions aligned as in rule 3; TSD = overlap of
   the two junctions. One side only -> `one_sided` (lower tier, never
   dropped). Family from both clip consensuses, which must agree.
6. **Filters:** L3 filters and PASS carry over unchanged; placement adds
   information, not rejections, except that a composite split makes two
   calls from one.

## Data: short-read set (outside RelocaTE3)

- Toolkit (`simulate_data`, branch from `feat/refactor-replan`):
  `simulate-data longread-panel-reads` gains `--length-mean` /
  `--length-sd`, overriding the platform defaults and recorded in build
  info; tests.
- Workspace (`make_simulation_new`): `pipeline/make_chr3_lr_short/` reuses
  the existing panel's truth genome; ONT-HQ, mean 4 kb, 20x, plus a
  reference-only control -> `results/chr3_lr_short/` with its own manifest
  (the existing panel is untouched).
- RelocaTE3: gitignored symlink `tests/data/longread_short`; a shape test
  that skips without it.
- Before gating: measure how many sites are clip-only at 4 kb; adjust the
  mean in the workspace config if too few.

## Testing

Unit (TDD, hand-built): consensus recovers a known sequence from noisy
copies, passes one read through, drops reads with truncated flanks;
junctions and TSD exact on synthetic consensuses (TSD 3/5/8 and none),
deterministic inside a repeat, `unplaced` when a piece aligns > 1 kb away;
composite (two TEs, 26 bp genome between) -> two calls with the right
breakpoints; nested `Retro1,mPing,Retro1` flagged not split; clip-only
two-sided TSD from junction overlap, `one_sided`, family disagreement
flagged; `lr-sites` round trip; `lr-place` refuses overwrite, writes
timing; FASTA one record per placed insert named by site id; end to end
on the synthetic 1 kb insert through six stages -> exact breakpoint and
TSD.

## Gate: `validation/longread_l4/`

- Main panel, 20x ONT-HQ and HiFi: L3 recall and precision >= 0.95; >= 90%
  of matched calls exact breakpoint; >= 90% exact TSD sequence.
- Short-read set, ONT-HQ 20x: all PASS calls (spanning + clip-only)
  scored; recall, precision, clip-only share; thresholds after a baseline
  (proposed recall >= 0.80, precision >= 0.95); TEs >= 4 kb reported
  separately.
- Reported: TSD-length distribution, 5x, `one_sided` counts, composite
  splits, control false positives.

## Execution

Data task first (toolkit, then workspace build), then RelocaTE3 tasks.
Worktree `RelocaTE3-lr-l4`, branch `feat/long-read-l4`; one subagent per
task with reviews between; one PR.
