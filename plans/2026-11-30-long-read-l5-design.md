# Long-read L5: genotyping and short-read-format outputs (design)

> **Implemented 2026-11-30.** Final details that differ from this text are listed in docs/2026-11-30-long-read-l5.md ("Where the plan and the code differ").

**Date:** 2026-11-30 (America/Los_Angeles)
**Status:** approved by the maintainer 2026-11-30; implementation plan next.
**Parent:** `plans/2026-11-09-long-read-algorithm-proposal.md`, steps 7–8.
Builds on L4 (`docs/2026-11-26-long-read-l4.md`).

## Purpose

Give every long-read site an allele fraction and a genotype class, and
write the per-sample files the short-read path writes, so `cohort`,
MultiQC and the Nextflow pipeline work on long-read samples unchanged.

## Decisions (2026-11-30)

| Question | Decision |
|---|---|
| Scope | Split. L5 = genotyping + short-read-format outputs + cohort compatibility. L5b (next) = reference-TE absence (DEL signatures, a reference TE annotation input, a toolkit feature that deletes chosen reference TEs from a simulated sample) |
| Classification | Binomial genotype likelihood: homozygous (p = 1 - e), heterozygous (p = 0.5), somatic_insertion (fixed p = 0.15, option `--somatic-af`; see Decision 2026-11-30 below), absent (p = e -> `other`); best model wins (ties: homozygous, heterozygous, somatic, absent); depth < 5 -> `other`. New logic (long reads have no RelocaTE2 counterpart); class names match `characterize` |
| Gate | New mixed-class Chr3 panel (40 each: homozygous, heterozygous, somatic 10/20/40%), ONT-HQ and HiFi at 30x + controls. At 30x on both: >= 90% correct class for matched homozygous/heterozygous; median abs AF error <= 0.10 on matched heterozygous/somatic; `cohort` runs end to end on two exports with row counts equal to PASS sites. Somatic recall/class per fraction, AF calibration, control false calls, and the L4 panel rerun are reported only |
| Structure | Approach A: two stages, `lr-genotype` (counts from the BAM) and `lr-export` (pure format transform). Rejected: one stage doing both (format changes would recount); counting inside `lr-place` (needs the BAM; heavier) |
| Output header | `characTErized.txt` keeps the exact short-read header, so one cohort can mix short- and long-read samples. Long-read extras (AF, CI, placement) stay in `lr-genotypes` and the insert FASTA |

## Data flow

```
... lr-place -> <sample>.sites.tsv.gz      (+ <sample>.lr.bam)
                      v
lr-genotype: per site -> alt reads (the call's reads) + ref reads (BAM:
             reads crossing [bp-100, bp+100] with no insertion/clip there)
             -> AF, 95% Wilson CI, class -> <sample>.genotypes.tsv.gz
                      v
lr-export:   -> <target>.<te-name>.all_nonref_insert.txt (short-read row layout)
             -> .gff + tiers via the existing write_insertion_tiers (unchanged)
             -> <target>.<te-name>.all_nonref_insert.characTErized.txt/.gff (exact header)
```

Note 2026-11-30: file names follow the short-read path,
`<target>.<te-name>.all_nonref_insert.*` with the short-read defaults
`--target ALL`, `--te-name repeat`; the sample is the strain column, not
part of the names, so one sample per `--outdir` (the earlier
`<sample>.<TE>.*` was wrong).

New modules `longread/genotype.py`, `longread/export.py`; new table
`lr-genotypes` (site columns + `alt_reads`, `ref_reads`, `allele_fraction`,
`af_low`, `af_high`, `genotype`, `genotype_lr`). Short-read modules are
imported, not edited.

### Decision 2026-11-30: fixed somatic allele fraction

Maintainer decision. The free somatic fit (best p in [e, 0.35]) called true
heterozygotes somatic 18% of the time at 30x. The somatic model now uses a
fixed p = 0.15 (`--somatic-af`); the absent model and the tie order stay.
Exact binomial class rates with p = 0.15 at 30x:

| True state | Called correctly |
|---|---|
| heterozygous (AF 0.5) | 97.8% heterozygous |
| somatic AF 0.20 | 92.8% somatic |
| somatic AF 0.10 | 81.6% somatic |
| homozygous | 100% homozygous |

At n = 30 (e = 0.02): k <= 1 -> other, 2..9 -> somatic_insertion,
10..24 -> heterozygous, >= 25 -> homozygous.

## Counting and classification

1. **Alt reads:** distinct reads of the site's call (its INS, SPLIT_INS and
   CLIP signatures via the call's clusters). Split parts share their reads.
2. **Ref reads:** BAM, window `[breakpoint - 100, breakpoint + 100]` on the
   site's sequence: a primary or supplementary alignment with MAPQ >= 20
   that starts <= `bp - 100` and ends >= `bp + 100`, with no insertion or
   deletion >= 50 bp and no soft clip >= 100 bp inside the window, and whose
   read is not an alt read. One count per read; one fetch per site, sites
   in sorted order. One-sided clip sites use their reported breakpoint.
   The window is clamped to `[0, sequence length]`; near a sequence end
   ref reads are counted over the clamped part.
3. **AF** = alt / (alt + ref); 95% Wilson interval.
4. **Class:** n = alt + ref, k = alt, e = 0.02; log-likelihoods of the four
   models above; best wins; `genotype_lr` = margin over the runner-up;
   n < 5 -> `other`. The somatic model has a fixed p = 0.15 (it replaced a
   free fit clamped to [e, 0.35]). e, the somatic AF and the depth of 5 are
   options, checked up front (0 < e < somatic AF < 0.5, depth >= 1); the
   gate run checks them against the panel's 50% heterozygous and
   10/20/40% somatic sites. At 30x a 40% somatic site is hard to tell from
   heterozygous, which is why somatic class accuracy is reported only.
5. **Truth AF** in the scorer is the toolkit's `expected_vaf` per event.
   Checked 2026-11-30 in `te_benchmark_panel.py`: homozygous 1.0,
   heterozygous 0.5, somatic = cellular fraction / 2 (heterozygous in the
   clone), i.e. somatic 10/20/40% -> 0.05/0.10/0.20 of reads; at 30x about
   1.5/3/6 alt reads (10% mostly below min support 2).
6. **Filters** unchanged; filtered sites are genotyped; `lr-export` writes
   PASS sites only.
   *Amended 2026-12-09 (L7):* sites whose call `lr-call` filtered (placement
   `skipped`) are no longer genotyped; each keeps one row with class
   `not_genotyped` and zero counts. Sites placed and then filtered by
   `lr-place` (`duplicate`, `ref_te_boundary`) are still genotyped.
   `results/` is unchanged (`plans/2026-12-09-long-read-l7-design.md`).

## Export mapping (PASS sites)

- `all_nonref_insert.txt` row layout of the short-read path: `TE`, `TSD`
  (observed, `UNK` when empty), sample, chromosome, `start..end`, strand,
  `T:` alt reads, `R:`/`L:` reads supporting each junction (spanning reads
  + that side's clips), `ST:0 SR:0 SL:0`, family columns from the L3 vote.
- The `start..end` convention is taken from the short-read code and pinned
  by a test that runs one site through both paths.
- Tiers via `write_insertion_tiers`; GFF via the short-read GFF writer.
  No reference TE annotation is passed, so `.all` equals `.raw` (the
  boundary filter comes with L5b).
- `characTErized.txt/.gff`: exact header; `avg_flankers` = alt, `spanners`
  = ref, `status` = genotype; `TE_family_*` from the L3 vote.

Differences from the short-read files (noted 2026-11-30):

- One-sided sites are kept in `characTErized` (every PASS site is
  genotyped); short-read `characterize` drops them.
- `avg_flankers` = alt reads; the short-read writer writes `T/2`.
- Family support lists only the winning family (the L3 vote keeps only
  it); short-read support lists every family voted.

## Testing

Counting with pysam-built BAMs (crossing read counts; short, clipped,
inserted, alt and low-MAPQ reads do not); AF/Wilson for known k/n; class
at 30/0, 15/15, 3/27, 0/30; low depth -> `other`; boundaries pinned;
`lr-genotypes` round trip; export golden rows; `write_insertion_tiers` on
the output; `cohort` on two long-read samples and on one long + one short;
coordinate check against the short-read path; CLI refuse-overwrite and
timing; seven-stage end to end on the synthetic insert (AF 1.0).

## Data (outside RelocaTE3)

The toolkit's mixed germline/somatic panel builder
(`te_benchmark_panel`), run by a new `pipeline/make_chr3_lr_genotype/` in
make_simulation_new: Chr3 2 Mb, 200 events (40 each class), ONT-HQ and HiFi
30x + controls. Gitignored symlink `tests/data/longread_genotype` and a
shape test in RelocaTE3. Check in planning: long-read support at a chosen
size, and how the expected AF of a somatic event is defined.

## Gate: `validation/longread_l5/`

As in the decisions table; sbatch on `epyc`.

## Execution

Data first (toolkit change if needed, then the workspace build), then
RelocaTE3 tasks. Worktree `RelocaTE3-lr-l5`, branch `feat/long-read-l5`;
one subagent per task with reviews between; one PR.
