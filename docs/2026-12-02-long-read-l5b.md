# Long-read L5b: reference-TE absence and the reference-copy filter

**Recorded:** 2026-12-02 12:20 PST (final-review fixes added later the same day)
**Branch:** `feat/long-read-l5b` (worktree `RelocaTE3-lr-l5b`), gate run at `3dfd9cc`
**Design / plan:** `plans/2026-12-01-long-read-l5b-design.md`, `plans/2026-12-01-long-read-l5b-plan.md`

## Purpose

- `lr-absence` (new, separate from the eight insertion stages): annotated
  reference TE copies missing from the sample. One BAM pass collects
  deletions >= 50 bp (CIGAR `D`, and split reads with a reference gap),
  clusters them, matches clusters to annotated copies at >= 80% reciprocal
  overlap and genotypes each copy with L5's functions (alt = reads with the
  deletion, ref = reads crossing the copy intact). Output
  `<sample>.ref_absence.tsv.gz` (`lr-ref-absence`): homozygous /
  heterozygous / `somatic_loss` / other absences, plus
  `unannotated_deletion` rows. Evidence-only: present copies are not
  listed. Rules in the module docstring of
  `src/RelocaTE3/longread/absence.py`.
- `refte.py`: annotation reader (RepeatMasker `.out`, RepeatMasker GFF3,
  BED; format from `--*-format` or the extension, never the short-read
  "rm" path hint), family = first word of the name or `--family-map`,
  non-TE RepeatMasker classes skipped by default.
- `lr-place --ref-te-annotation`: filter `ref_te_boundary` (place.py rule
  19) on sites of clip-only calls inside a same-family reference copy or
  within the merge window of its start or end; spanning calls are never
  flagged.
- `lr-export --ref-te-annotation`: RelocaTE2's tier rule (one-sided calls
  within 3 bp of a copy boundary leave `.all`) through the unchanged
  short-read `write_insertion_tiers`; `--ref-absence` adds
  `<target>.<te-name>.ref_absence.txt` (homozygous and heterozygous rows).

## Status

**Gate: PASS** (SLURM job 32649307, 2026-12-02, partition `epyc`, node
r25, AMD EPYC 7713, AVX2 yes, 8 CPUs; commit `3dfd9cc`). The rerun took
1 min 08 s, peak RSS 5.9 GB (sacct MaxRSS of the batch step, 5869732K); it
reused the first run's outputs for every stage except the flagged
`lr-place` runs and `lr-genotype`. The first run (job 32648227, from
scratch) took 5 min 34 s, peak RSS 6.2 GB (6170708K). Thresholds and
classifier defaults were not changed to reach this.

**First run failed the flag check** (job 32648227, commit `8e66c75`). All
absence checks passed, but the rule then in place (clip-only / one-sided
sites within 50 bp of a same-family copy end) flagged none of the 6 false
clip-only calls on the L4 short panel. All 6 lie INSIDE same-family
reference copies, 113-363 bp from the copy ends:

| Site | Family | Reference copy |
|---|---|---|
| Chr3:731212, 731620, 731705, 732408 | Truncator | 729641-731439 and 731507-732669 |
| Chr3:1648662, 1651158 | RIRE3 | 1648299-1651429 |

Reads from non-reference copies align onto the reference copy and clip
where the two sequences differ. Maintainer decision 2026-12-02: flag
clip-only (non-spanning) sites inside a same-family copy or within the
window of its ends; never flag spanning calls (`1eaab53`). The first run's
flagged-stage outputs were moved to
`validation/longread_l5b/output/prev_flag_rule_32648227/` before the rerun.

**Reused absence outputs are valid for `3dfd9cc`.** The rerun skipped
`lr-align` and `lr-absence` (outputs from `8e66c75`). Between `8e66c75`
and `3dfd9cc`, `absence.py` and `model.py` changed only in docstrings, and
`cmd_lr_absence` only gained an index check before the evidence pass, so
the absence tables are what `3dfd9cc` writes. The unflagged short
`lr-place` run was also reused: its code path (no annotation) did not
change.

Gate logs are archived in
`/rhome/nmath020/bigdata/relocate3_gate_archive/longread_l5b/`.

## Commands

```bash
# Reference-TE absence, after lr-align (docs/2026-11-26-long-read-l4.md):
relocaTE3 lr-absence --sample S -o OUT --bam OUT/S.lr.bam \
    --annotation ANNOT.gff3        # .out / .gff3 / .bed; --family-map, --families,
                                   # --include-non-te, --min-del 50, --max-del 50000,
                                   # --min-overlap 0.8, --flank 100, --min-mapq 20,
                                   # --min-unannotated-support (read-type default)

# ref_te_boundary filter: lr-place as before plus
relocaTE3 lr-place ... --ref-te-annotation ANNOT.gff3 --family-map family_map.tsv

# Tier rule and absence export: lr-export as before plus
relocaTE3 lr-export ... --ref-te-annotation ANNOT.gff3 \
    --ref-absence OUT/S.ref_absence.tsv.gz   # --te-only skips non-TE classes

# Unit tests (long-read modules; panel tests run when the links exist):
pixi run --frozen python -m pytest -o addopts="" -q -p no:cacheprovider tests/longread_*_test.py

# The gate (repo root, three panel links present; partition epyc):
mkdir -p logs && sbatch validation/longread_l5b/run_gate.slurm
```

Panel links: `docs/long-read-test-panel.md` ("Absence panel").

## Absence panel

`make_simulation_new/results/chr3_lr_absence` (workspace pipeline
`pipeline/make_chr3_lr_absence/`; toolkit `simulate_data` commit `12e395b`
on local `feat/refactor-replan`, "ref-te-deletion: delete chosen reference
intervals from a diploid sample"). Chr3 2 Mb fixture with 40 annotated
RepeatMasker copies deleted: 21 homozygous, 19 heterozygous, five length
bins; families include Stowaway, MuDR, RIRE2, LINE and others (31 names).
ONT-HQ and HiFi, ~30x, each with a reference-only control.

One truth copy, TE111569 (OSTE26, 969 bp, heterozygous), has RepeatMasker
class Satellite. `lr-absence` skips non-TE classes by default, so 39
copies are scored (`n_truth_non_te` = 1).

## Gate results (`validation/longread_l5b/output/gate.tsv`)

A called absence is an `lr-absence` row with genotype homozygous or
heterozygous; it matches a truth copy by copy id or >= 80% reciprocal
overlap (greedy 1:1). Gated (30x, both platforms): recall >= 0.90,
precision >= 0.95, class accuracy >= 0.90, 0 calls on the control.

| set | tp / truth | **recall** | **precision** | class correct | **class accuracy** | unannotated | **control** |
|---|---|---|---|---|---|---|---|
| ONT-HQ 30x | 38/39 | **0.9744** | **1.00** | 38/38 | **1.000** | 0 | **0** |
| HiFi 30x | 39/39 | **1.000** | **1.00** | 38/39 | **0.9744** | 0 | **0** |

The misses:
- ONT-HQ: TE110660 (LINE-3, 540 bp, heterozygous) called `somatic_loss`
  (7 alt, 22 ref; AF 0.24), so not a called absence.
- HiFi: TE111140 (RIRE2_I-int, 10,424 bp, heterozygous) called homozygous
  (22 alt, 2 ref): the long-copy AF bias (Known limits).

### Per length bin (`output/absence/<set>.per_bin.tsv`)

HiFi; ONT-HQ in parentheses.

| bin (bp) | scored truth | tp | recall | class correct | median AF | median alt reads | median ref reads |
|---|---|---|---|---|---|---|---|
| < 500 | 8 | 8 (8) | 1.000 (1.000) | 8 (8) | 0.870 (0.809) | 19 (22) | 3 (6) |
| 500-999 | 7 | 7 (6) | 1.000 (0.857) | 7 (6) | 1.000 (1.000) | 24 (28) | 0 (0) |
| 1000-2999 | 8 | 8 (8) | 1.000 (1.000) | 8 (8) | 0.846 (0.763) | 20.5 (17.5) | 4 (4.5) |
| 3000-5999 | 9 | 9 (9) | 1.000 (1.000) | 9 (9) | 1.000 (1.000) | 27 (17) | 0 (0) |
| >= 6000 | 7 | 7 (7) | 1.000 (1.000) | 6 (7) | 1.000 (1.000) | 28 (24) | 0 (0) |

The 500-999 bin has 8 truth copies; the Satellite copy is not scored.

### Flag check (`output/flag_check.tsv`)

L4 short-read panel, ONT-HQ ~4 kb reads, 20x, tiers `spanning,clip_only`,
L4 scorer. Gated: tp not lower with the flag, and 0 false PASS sites.

| run | scored | tp | recall | precision | false PASS |
|---|---|---|---|---|---|
| unflagged | 202 | 196 | 0.980 | 0.9703 | 6 |
| flagged | 196 | 196 | 0.980 | **1.000** | **0** |

`ref_te_boundary` counts of the flagged `lr-place` runs:

| set | flagged | of which otherwise PASS |
|---|---|---|
| short ONT-HQ 20x | 10 | 6 (all clip_only) |
| genotype ONT-HQ 30x | 5 | 2 (clip_only) |
| genotype HiFi 30x | 6 | 2 (clip_only) |
| the three controls | 0 | 0 |

### L5 genotype panel with the flag (`output/l5_check.tsv`, reported)

| set | tp / truth | recall | precision (L5 -> L5b) | germline accuracy | AF median abs err |
|---|---|---|---|---|---|
| ONT-HQ 30x | 174/200 | 0.870 | 0.9886 -> **1.000** | 80/80 | 0.0536 |
| HiFi 30x | 179/200 | 0.895 | 0.9890 -> **1.000** | 80/80 | 0.0534 |

Recall, germline accuracy and AF error are unchanged from the L5 gate
(`docs/2026-11-30-long-read-l5.md`); the flag removes the 2 false PASS
sites per platform.

## Per-stage timing (8 threads, from each set's `timing.tsv`)

Absence sets, short `lr-align` ... unflagged `lr-place` and genotype
`lr-align` ... `lr-call` ran in job 32648227; the flagged `lr-place` runs
and `lr-genotype` in job 32649307. Wall times exclude pixi start-up.

| set | stage | wall | peak RSS | in -> out |
|---|---|---|---|---|
| absence ONT-HQ 30x | lr-align | 7.9 s | 622 MB | 4899 records |
| absence ONT-HQ 30x | **lr-absence** | **2.5 s** | **110 MB** | 852 deletions -> 39 rows |
| absence HiFi 30x | lr-align | 5.7 s | 503 MB | 3835 records |
| absence HiFi 30x | **lr-absence** | **0.77 s** | **108 MB** | 902 -> 39 |
| absence controls | lr-absence | 1.7 s / 0.62 s | 108 / 110 MB | 0 -> 0 |
| short ONT-HQ 20x | lr-place (unflagged) | 2.2 s | 594 MB | 236 -> 236 |
| short ONT-HQ 20x | **lr-place (flagged)** | **2.0 s** | **595 MB** | 236 -> 236 |
| genotype ONT-HQ 30x | lr-place (flagged) | 2.7 s | 1793 MB | 210 -> 210 |
| genotype ONT-HQ 30x | lr-genotype | 3.3 s | 112 MB | 210 -> 210 |
| genotype HiFi 30x | lr-place (flagged) | 1.5 s | 1298 MB | 209 -> 209 |
| genotype HiFi 30x | lr-genotype | 1.4 s | 110 MB | 209 -> 209 |

The full table (every stage and control) is at the end of
`logs/longread_l5b_gate.32649307.log`.

## Decisions

- **2026-12-01: explicit absence calling**, not "annotation minus copies
  found present": subtraction cannot tell absent from undetected, cannot
  call heterozygous losses, and the long-read path has no "present" step.
- **2026-12-01: evidence-only table.** Only copies with deletion evidence
  are listed; a full per-copy table can be added later without changing
  the format.
- **2026-12-01: all annotated families by default** (`--families`
  narrows): the fixture annotation has only 68 library-family copies.
- **2026-12-02: non-TE RepeatMasker classes skipped by default** in
  `lr-absence` and `lr-place` (`--include-non-te`); `lr-export`'s
  RelocaTE2 tier rule uses every row by default (`--te-only`), as
  RelocaTE2 reads the whole RepeatMasker `.out`.
- **2026-12-02: `ref_te_boundary` widened** to clip-only sites inside a
  same-family copy (Status above). The name is kept; it now means "inside
  or at the boundary of a same-family reference copy".
- **Family map for the gate**: `validation/longread_l5b/family_map.tsv`
  (`TRUNCATOR2_OS` -> Truncator, `RIRE3_LTR` -> RIRE3, `RIRE2_LTR` and
  `RIRE2_I-int` -> RIRE2, `BAJIE_LTR` -> Bajie). Without it only Gaijin
  matches a library family.
- **Review-driven changes**: clustering keeps several open clusters (an
  interleaved deletion used to split real events); clusters matching one
  copy are merged (union of alt reads); `--max-del` 50 kb; for long copies
  only alt reads long enough to span copy + flanks count (`alt_reads`; all
  reads in `alt_reads_raw`); `lr-absence` refuses an unindexed BAM/CRAM;
  `lr-export` writes the tier-rule BED (`ref_te_copies.bed`) in the
  staging directory, or in a temporary directory when the staging path
  would match the short-read loader's RepeatMasker path hint
  (`repeatmasker|rm|.out`), and refuses if both match.

- **Final-review fixes** (after the gate; see "Final-review fixes" below):
  `--min-unannotated-support`, family-map visibility in `lr-place` and
  the metadata of both tables.

## Final-review fixes (after the gate at `3dfd9cc`)

- `lr-absence --min-unannotated-support` (default: the read type's
  `default_min_support`, 2 for hifi/ont-hq, 3 for ont/clr): unannotated
  clusters with fewer distinct reads are dropped before genotyping (stats
  `unannotated_dropped`), so a 1-read deletion no longer costs a ref-read
  fetch and a row. Matched copies are never dropped. Gate effect: none
  expected (0 unannotated rows in both gated sets); not re-run.
- `lr-place --ref-te-annotation` logs how many distinct site families
  (first of `families`, else the call family) have a same-family copy
  and warns `no site family matches an annotation family; did you pass
  --family-map?` when none does while there are clip-only sites.
- Metadata: sites gain `ref_te_family_map_sha256` (`none` without a map)
  and `ref_te_include_non_te` (`yes`/`no`); `ref_absence` gains
  `families` (comma list or `all`), `family_map_sha256`, `include_non_te`.
  The gate's stale check (`schema_value`, `sed -n "s/^KEY=//p"`) matches
  the whole key, so the new keys do not affect it.
- Help/docstrings: the tier rule's "within 3 bp" is effectively ~5 bp;
  `lr-export --family-map` is accepted for symmetry but ignored by the
  tier rule.

## Where the plan and the code differ

- `ref_te_boundary` covers sites inside a same-family copy, not only near
  its ends, and checks the call tier (not spanning), not the placement
  (decision above). One-sided placements of spanning calls are not
  flagged (the plan flagged every `ONE_SIDED` site).
- The flag is applied before dedup (plan: after dedup), so a flagged site
  never wins dedup over a spanning site of the same insertion.
- Non-TE class filter (not in the plan): `lr-absence` / `lr-place`
  `--include-non-te`; `lr-export --te-only` (opposite default).
- The family map lives in `validation/longread_l5b/`, not in the panel.
- `ref_absence.txt` has a `name` column after `family` (plan: copy id,
  family, chrom, ...).
- The scorer leaves non-TE truth copies out (`n_truth_non_te`);
  `--include-non-te` scores them.
- The flag check is done in the gate script with the L4 scorer, not by a
  `--flag-check` mode of `score_absence.py`. Its verdict: tp not lower and
  0 false PASS sites (design: "the 6 clip-only false calls are flagged
  with no true site lost").
- The gate does not run `lr-export`, so the design's reported "tier rule's
  effect" is not in the gate output; the tier rule is covered by unit
  tests (`tests/longread_export_cli_test.py`).

## Known limits / follow-ups

- **Long-copy het AF bias.** Alt eligibility uses read length only; a ref
  read must also start in the few positions that span the copy. Modelled
  at 30x: expected het AF ~0.62 at 6 kb, 0.68-0.77 at 10-10.4 kb; het
  called homozygous ~2% at 6 kb, 12-28% at 10.4 kb (seen once in the gate:
  TE111140, HiFi). Follow-up: per-copy expected het AF from the read
  lengths, used by the classifier.
- The widened flag would also flag a genuine clip-only nested insertion
  into a same-family reference copy (spanning calls unaffected).
- **Copies longer than the reads** leave neither alt nor ref reads
  eligible (depth 0): class `other`, the deletion evidence only in
  `alt_reads_raw`.
- **Tier-rule cost**: the short-read tier rule (`lr-export
  --ref-te-annotation`) costs ~71 ms per one-sided row on a whole
  chromosome annotation (~70 s per 1,000 rows; measured by the reviewer).
- Whole-genome `lr-absence` cost is not yet measured (follow-up).
- Family names differ between annotation and TE library; a family map is
  needed for the flag on real data.
- Evidence-only absence table: no "present" rows.
- The short-read tier rule's effective distance is ~5 bp (+-2 bp marking
  plus distance 3) and ignores family (RelocaTE2 behaviour, kept);
  `lr-export --family-map` is accepted for symmetry only.
- `lr-export --ref-absence` checks only the reference id, not the read
  type.
- The gate log's `version` line reads `0.3.0rc1.post106+gfb2858c`
  (editable-install metadata not rebuilt); trust the `commit` line.
- L4 and L5 follow-ups are still open (their notes, "Known limits /
  follow-ups").

## Next steps

1. Review and merge this branch (PR).
2. Long-copy het AF: per-copy expected het AF (above).
3. Next milestone per the long-read roadmap.
