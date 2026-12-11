# Long-read L5b: reference-TE absence and the reference-boundary filter (design)

> **Implemented 2026-12-02.** Gate PASS (job 32649307, commit 3dfd9cc). Final details that differ from this text are listed in docs/2026-12-02-long-read-l5b.md ("Where the plan and the code differ").

**Date:** 2026-12-01 (America/Los_Angeles)
**Status:** approved by the maintainer 2026-12-01; implementation plan next.
**Parent:** `plans/2026-11-09-long-read-algorithm-proposal.md` step 7
("Reference-TE absence"); split from L5 (`docs/2026-11-30-long-read-l5.md`).

## Purpose

Find annotated reference TE copies that are missing from a sample
(homozygous or heterozygous loss), from long reads that cross the empty
site; and use the reference TE annotation to flag false insertion calls at
reference copy boundaries.

Why explicit absence calling rather than "annotation minus copies found
present" (maintainer question, 2026-12-01): subtraction cannot tell
"absent" from "not detected" (low coverage, repeats, unplaceable reads),
cannot call heterozygous losses, and the long-read path has no
"reference copy present" step to subtract from. Reads that cross the empty
site are positive evidence, and long reads cross whole copies.

## Decisions (2026-12-01)

| Question | Decision |
|---|---|
| Scope | Report only annotated copies with deletion evidence, as homozygous / heterozygous absence (plus somatic_loss / other), with AF and read counts. Present copies are implied, not listed. A full per-copy table can be added later without changing this format |
| False-call filter | RelocaTE2's tier rule (one-sided calls within 3 bp of a reference TE boundary dropped from `.all`) via the unchanged short-read tier writer, AND a long-read filter reason `ref_te_boundary` in `lr-place` for clip-only / one-sided sites within the cluster window of a same-family annotated copy boundary |
| Structure | Approach A: a standalone `lr-absence` stage (one BAM pass for deletions). Rejected: a DEL kind in `lr-signatures` (ripples through every insertion stage and schema); annotation-first scan of every copy (the larger scope not chosen) |
| Copies considered | Every annotated copy by default (`--families` narrows); family = first word of the annotation name or `--family-map`. Reason: the Chr3 fixture annotation has only 68 library-family copies (43 Gaijin ~150 bp, 16 RIRE2 mostly fragments, 4 Truncator, 4 Bajie, 1 RIRE3; no mPing/karma/spmlike), while all 1,133 copies span 593 < 200 bp, 470 at 0.2–1 kb, 35 at 1–3 kb, 28 at 3–6 kb, 7 >= 6 kb. The `ref_te_boundary` flag stays library-family based |
| Non-TE repeat classes (added 2026-12-02, maintainer decision) | Annotated copies whose RepeatMasker class (`.out` class/family column, GFF3 `Class=`; compared case-insensitively before any `/`) is Simple_repeat, Low_complexity, Satellite, rRNA, tRNA, snRNA, scRNA or srpRNA are skipped by default; `--include-non-te` (lr-absence, lr-place) keeps them. lr-export is the exception (review fix 2026-12-02): its RelocaTE2 tier rule uses every annotated row by default, as RelocaTE2's existingTE comes from the whole RepeatMasker .out; `--te-only` skips the non-TE classes there. Class-based only: BED copies have no class and are taken as given. In `lr-absence` a deletion over a skipped copy is dropped (as for `--families`), not reported as unannotated. The Chr3 fixture annotation has 12 Simple_repeat and 1 Satellite copies; the absence panel's truth holds that Satellite copy (500–999 bp, het), so the default run can recover at most 39/40 |
| `ref_te_boundary` scope (added 2026-12-02, maintainer decision) | The boundary-only rule failed the gate (job 32648227; all absence checks passed): on the L4 short-read panel all 6 false clip-only calls sit INSIDE same-family reference copies, 113–363 bp from the copy ends (Chr3:731212, 731620, 731705, 732408 inside Truncator copies 729641–731439 / 731507–732669; Chr3:1648662, 1651158 inside RIRE3 copy 1648299–1651429): reads of non-reference copies align onto the reference copy and clip where the sequences differ, so a 0.5–1 kb window from the ends caught none. New rule 19: a site whose call tier is not SPANNING is flagged when its breakpoint is inside a same-family copy [start, end) or within the window of its start or end (inclusive); spanning-tier calls are never flagged (also for a one-sided placement). The filter keeps the name `ref_te_boundary`, now meaning "inside or at the boundary of a same-family reference copy". Lookup per (sequence, family): copies sorted by start, bisect plus a running max end, so overlapping copies work |
| Gate | New Chr3 panel deleting 40 annotated copies of any family across length bins (8 < 500 bp, 8 at 0.5–1 kb, 8 at 1–3 kb, 9 at 3–6 kb, 7 >= 6 kb; hom/het even per bin), ONT-HQ + HiFi 30x + controls. At 30x both: recall >= 0.90 (>= 80% reciprocal overlap), precision >= 0.95, >= 90% of matched calls correct hom/het, 0 absence calls on controls; and on the L4 short-read panel the 6 clip-only false calls are flagged with no true site lost. Reported: recall by length, the tier rule's effect, the L5 genotype panel rerun with the flag on |

## Data flow

```
<sample>.lr.bam -+- (L2-L5 insertion path, unchanged)
                 +-> lr-absence  + reference TE annotation (RepeatMasker .out / GFF3 / BED)
                       1 BAM pass: deletions >= 50 bp (CIGAR D; split reads with a ref gap)
                       cluster; match annotated copies (>= 80% reciprocal overlap)
                       genotype (L5 functions) -> <sample>.ref_absence.tsv.gz (lr-ref-absence)
lr-place  --ref-te-annotation: clip-only sites inside or near a same-family copy -> ref_te_boundary
lr-export --ref-te-annotation: short-read tier rule; <target>.<te>.ref_absence.txt (absent/het rows)
```

New `longread/absence.py`, `RefAbsence` model, `lr-ref-absence` table,
`FilterReason.REF_TE_BOUNDARY`. Annotation parsing reuses the short-read
`reference_te.py` helpers (imported, not edited) where they fit.

## Finding, matching, genotyping

1. **Deletion evidence** (MAPQ >= 20, primary + supplementary): CIGAR `D`
   >= 50 bp; two alignments of one read on the same strand, collinear on
   the read (query gap < 50 bp) with a reference gap >= 50 bp (as L2's
   split-insert pairing). One read's pieces within 20 bp merge.
   Deletions longer than `--max-del` (50 kb; the longest MSU7 copy is
   37.4 kb) are dropped (stats `too_long`).
2. **Clustering:** same sequence; starts within the read type's cluster
   window and ends within it; span = lower median of starts and of ends;
   alt reads = distinct reads. Several clusters stay open (a deletion joins
   the open cluster with the nearest median end), so interleaved noise or
   nested alleles do not split an event. One evidence kind per read
   (CIGAR before split).
3. **Matching:** annotated copies (all families by default); a cluster
   matches a copy at >= 80% reciprocal overlap (best overlap, then smaller
   id). Unmatched clusters are written as `unannotated_deletion`, never
   absences. *Amended 2026-12-09 (L7):* they are no longer genotyped (zero
   counts; schema line `unannotated_genotyped=no`). Overlapping copies are matched independently (one deletion
   removing both matches both). Several clusters matching one copy are
   merged into one row before genotyping (read union; span of the cluster
   with the most reads).
4. **Genotype** (L5's `wilson_interval` and `classify`): alt = cluster
   reads; ref = reads aligned continuously across both copy boundaries
   with >= 100 bp outside each and no deletion >= 50 bp inside the copy.
   Classes homozygous / heterozygous / `somatic_loss` (reported, not gated)
   / other. Very long copies get fewer ref reads (reads stopping inside),
   so only alt reads at least copy + 2 x flank long count for the AF
   (`alt_reads`); all alt reads are `alt_reads_raw`.
5. **Output** `<sample>.ref_absence.tsv.gz`: copy id, family, sequence,
   start, end, strand, cluster span, alt, alt raw, ref, AF, af_low, af_high, class,
   margin, evidence counts (CIGAR, split); metadata read_type,
   reference_id, annotation name and sha256.

## `ref_te_boundary` flag

After placement, a site of a `CLIP_ONLY` call whose breakpoint is inside
an annotated copy `[start, end)` or within the read type's cluster window
of its start or end (inclusive), with the same family (first of
families, else the call family), gets `FilterReason.REF_TE_BOUNDARY`
(written after existing reasons). Sites of spanning-tier calls are never
flagged, whatever their placement. (Before 2026-12-02 only sites within
the window of a copy end were flagged; see the decisions table.)

## Known limits

- **Long-copy AF bias (absence genotypes).** Alt eligibility uses read
  length only (read length >= copy + 2 x flank). An eligible alt read can
  sit anywhere across the junction, while a ref read of length L has only
  L - (copy + 2 x flank) + 1 start positions that span the copy, so for a
  copy near read length a heterozygous AF runs high. Modelled at 30x:
  expected het AF ~0.62 at 6 kb and 0.68–0.77 at 10–10.4 kb; het called
  homozygous ~2% at 6 kb and ~12–28% at 10.4 kb. A unit test
  (`test_genotype_absences_long_copy_af_bias_documented`) shows the effect
  with mixed read lengths. Follow-up: a per-copy expected het AF from the
  read lengths, used by the classifier.
- `lr-export --ref-absence` checks only the reference id against the
  genotypes, not the read type.

## Data (outside RelocaTE3)

- Toolkit (`simulate_data`): a way to remove chosen annotated reference
  copies from the simulated sample genome (homozygous / heterozygous),
  with a truth table (copy id, family, coordinates, length, class); reuse
  TEvarSim's deletion support or a small module, with tests.
- Workspace: `pipeline/make_chr3_lr_absence/` on the Chr3 2 Mb fixture and
  its lifted RepeatMasker annotation; 40 copies by the bins above; ONT-HQ +
  HiFi 30x + controls; LF-only TSVs; append-only build_info.
- RelocaTE3: gitignored link `tests/data/longread_absence` + shape test.

## Testing

pysam-built BAMs: CIGAR deletion; split pair; 40 bp ignored; MAPQ;
merging; clustering; 80% reciprocal overlap; unannotated; overlapping
copies; `--families` / `--family-map`; two-boundary ref-read test;
classes; flag (clip-only near boundary or inside a copy flagged; spanning
not; other family not; overlapping copies); table round trip; CLI; end to end on a synthetic genome with one
deleted copy.

## Gate: `validation/longread_l5b/`

As in the decisions table; sbatch on `epyc`.

## Execution

Data first (toolkit, then workspace), then RelocaTE3 tasks. Worktree
`RelocaTE3-lr-l5b`, branch `feat/long-read-l5b`; one subagent per task with
reviews; one PR.
