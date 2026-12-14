# Long-read L8: precision (design)

**Date:** 2026-12-13 (America/Los_Angeles)
**Status:** approved by the maintainer 2026-12-13; plan next.
**Branch:** `feat/long-read-l8` (worktree `RelocaTE3-lr-l8`) from main `fad14a5`.

## Why

relocate-benchmark's simulated riceTElib long-read panel (18 samples: ONT-HQ
and HiFi, 5/15/30x x 3; 500-event truth) gives long-read precision
0.73-0.85, falling with coverage (short-read R3: 0.99). Investigation
(relocate-benchmark results `docs/2026-12-13-longread-benchmark.md`; evidence
scripts in the 2026-12-13 session):

- 92% of the 1,548 false calls are clip-only and one-sided (true calls:
  4.5%); their evidence covers a median 10% of the TE (true clip-only calls:
  ~100%, minimum 68%); they sit inside or next to reference TE copies and
  recur across replicates and platforms.
- Reference-only control reads (no insertions) give 0 (HiFi 15x) and 13-16
  (ONT-HQ 5x, 30x) calls, against 36-147 false calls per sample: the false
  calls are caused by the true insertions.
- 89% of false-call sites share reads with true calls (HiFi 95-97%, ONT-HQ
  58-88%): "ghosts". A read carrying a true insertion has a supplementary
  alignment onto another copy of the repeat elsewhere (83% on another
  chromosome, median 10 Mb away), and the caller counts that read again
  there. The ghost's evidence usually comes from a different stretch of
  the read than the true call's evidence.
- True calls that share reads (165 pairs) are a long read spanning two
  nearby real insertions: same chromosome, different families, 1.3-16 kb
  apart. Both are correct.

## Decisions (2026-12-13, maintainer)

| Question | Decision |
|---|---|
| Approach | Root cause first ("one read, one insertion"); then, with corrected numbers: ship the clip-only coverage filter now and a read-sharing rule only if it keeps recall |
| Read-sharing rule | Shared reads are resolved only between distant calls (other chromosome or > window), so a read spanning two nearby insertions still supports both |

## Changes (lr-call)

1. **Coverage filter on clip-only calls.** `LOW_TE_FRACTION` (median TE
   coverage < `min_te_coverage`, 0.80) now applies to `CLIP_ONLY` calls as
   well as `SPANNING` ones. Amends L3 rule 8.
2. **`SHARED_READS` filter (new FilterReason, value `shared_reads`).** After
   the other filters, among calls with no filter: calls are ranked by
   evidence strength (spanning, then two-sided clip-only, then one-sided
   clip-only; then higher median TE coverage; then more reads; then
   `call_id`). Walking that order, each call keeps the reads not already
   claimed by a stronger call that lies on another sequence or more than
   `--shared-read-window` bp away (default 500,000 since 2026-12-13; first
   50,000, see the note below); claims by stronger calls
   nearer than the window do not count. A call left with fewer than
   `min_support` own reads gets `shared_reads` (its row stays, as for every
   filter). Each call that keeps PASS claims its reads; a call filtered by
   `shared_reads` claims none (decided 2026-12-13: on the benchmark what-if
   this removes the same 1,442 false calls and loses 8 true calls instead of
   9, because a filtered ghost can no longer take reads from a weaker real
   call near the true one). Reads are identified by read id; a call's reads are those of its
   clusters' signatures.
3. **Option plumbing:** `lr-call --shared-read-window` (0 disables the rule),
   `run-all` long-read option, Nextflow param, schema/docs in step (the
   existing option-sync tests).
4. **Docs:** L3 design rule 8 amended; CHANGELOG; output docs list the new
   filter.

## What-if (relocate-benchmark ricetelib_lr, from existing outputs)

| | False calls removed (of 1,548) | True calls lost (of 6,041) | Precision |
|---|---|---|---|
| 1 only | 1,218 | 2 | ~0.95 |
| 1 + 2 (50 kb), filtered calls also claim | 1,442 | 9 | HiFi 0.987-0.991, ONT-HQ 0.974-0.981 |
| 1 + 2 (50 kb), only PASS calls claim (adopted) | 1,442 | 8 | not re-measured |

Most of the 9 (adopted rule: 8) lost true calls are low-support somatic
calls whose shared read went to a stronger ghost.

### 2026-12-13: default window raised to 500 kb after the panel gate

The L8 panel gate (`validation/longread_l8`, job 33015784) passed but lost
one true call at the 50 kb default: small panel ONT-HQ 5x, homozygous RIRE3
at Chr3:1887520 (clip-only, 2 reads, full TE coverage) got `shared_reads`.
One of its two ONT reads is >52 kb long and also supports a true spanning
call at Chr3:1835584, 51,931 bp away, just beyond 50 kb, so that legitimate
neighbour counted as a distant claim. On the relocate-benchmark what-if,
windows of 50, 100, 200 and 500 kb all remove the same 1,442 of 1,548 false
calls and lose the same 8 true calls (the ghosts are Mb away or on other
chromosomes). The default is now 500,000 bp, longer than nearly all ONT
reads (ultra-long runs can exceed it). Noted follow-up (not now): a window based on
read length.

## Gates

1. Full suite green (tests updated where filter sets change by design).
2. RelocaTE3 panels (tiny fixture; small, genotype, absence panels; HiFi and
   ONT-HQ), before (`fad14a5`) vs after, scored against panel truth:
   precision >= before; recall down by at most 0.5 percentage points; every
   lost true call listed and explained in the results note.
3. relocate-benchmark: rerun the 18 simulated samples and the 5 real ONT
   lines under a new caller key (current results kept for comparison);
   precision/recall reported against the what-if above.

## Out of scope / noted

- The ONT-specific false calls without shared reads (ONT reference-only
  controls: 13-16 calls) — measured after L8, separate follow-up.
- The benchmark's reference RepeatMasker annotation uses different family
  names from the TE library, so lr-place's `ref_te_boundary` flag cannot
  fire there (a family map would fix it) — benchmark config follow-up.
- make_simulation_new: the HiFi 30x reference-only control reads of
  riceTElib_lr_benchmark are empty files (never finished).
