# Small long-read test panel (`chr3_lr_small`)

Recorded: 2026-11-16.

## What it is

A small, fast long-read test set for long-read development:

- the Chr3 2 Mb fixture with 200 homozygous TE insertions;
- ONT-HQ and HiFi reads at 5x and 20x (`cov5x_rep1`, `cov20x_rep1`);
- a reference-only control read set for each sample.

`tests/longread_small_panel_test.py` checks the panel's shape: the manifest,
200 homozygous truth events, and the truth copy in `config/`.

## Where it is built

The panel is not built in this repository.

- Toolkit: `simulate_data`, branch `feat/chr3-lr-small-panel`. Subcommands:
  `simulate-data te-panel-from-gff`, `simulate-data longread-panel-reads`,
  `simulate-data check-longread-panel`.
- Workspace pipeline: `make_simulation_new/pipeline/make_chr3_lr_small/`
  (see its `README.md`).
- Output: `make_simulation_new/results/chr3_lr_small/`. A finished build has
  `.complete` and `check_result PASS` in `build_info.tsv`.

Build, from the workspace root:

```bash
bash pipeline/make_chr3_lr_small/submit.sh
```

## Use from RelocaTE3

The path below is specific to the HPCC cluster. On another system, point
to your own build.

From the repository root:

```bash
ln -s /rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new/results/chr3_lr_small tests/data/longread_small
pixi run python -m pytest tests/longread_small_panel_test.py -o addopts="" -q
```

`tests/data/longread_small` is gitignored. Or skip the link and set the path:

```bash
RELOCATE3_LR_SMALL_PANEL=/path/to/chr3_lr_small \
  pixi run python -m pytest tests/longread_small_panel_test.py -o addopts="" -q
```

Without the link or the variable, the 4 panel tests skip and print where they
looked.

## Provenance

The panel was first built by code inside RelocaTE3 (PR #70, closed without
merging). That code moved to the `simulate_data` toolkit. The rebuilt panel
was verified identical to the RelocaTE3-built one. Design context:
`plans/2026-11-09-long-read-algorithm-proposal.md`; the old build plan
`plans/2026-11-13-long-read-l1-small-panel-plan.md` is superseded.

## Short-read panel (`chr3_lr_short`)

Recorded: 2026-11-26.

### What it is

The same Chr3 truth (200 insertions) with shorter ONT-HQ reads, to exercise
insertions that no read spans:

- one sample, `cov20x_rep1`: ONT-HQ, 20x, ~4 kb reads (median 3656 bp,
  N50 4618 bp);
- a reference-only control read set.

`truth_events.tsv`, `truth/` and `config/` are relative symlinks into the
sibling `chr3_lr_small` build, so both panels share one truth.

Expect about 31–37 sites with clip-only evidence (no spanning read), from the
long families (karma, spmlike).

### Where it is built

- Toolkit: `simulate_data`, reads simulated with
  `--length-mean 4000 --length-sd 2000`.
- Workspace pipeline: `make_simulation_new/pipeline/make_chr3_lr_short/`
  (see its `README.md`; run `bash pipeline/make_chr3_lr_short/submit.sh`).
- Output: `make_simulation_new/results/chr3_lr_short/`, with `.complete` and
  `check_result PASS` in `build_info.tsv`.

### Use from RelocaTE3

From the repository root (HPCC path; elsewhere, point to your own build):

```bash
ln -s /rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new/results/chr3_lr_short tests/data/longread_short
pixi run python -m pytest tests/longread_short_panel_test.py -o addopts="" -q
```

`tests/data/longread_short` is gitignored. Or set
`RELOCATE3_LR_SHORT_PANEL=/path/to/chr3_lr_short`. Without either, the 3 panel
tests skip and print where they looked.

## Genotype panel (`chr3_lr_genotype`)

Recorded: 2026-11-30.

### What it is

The Chr3 2 Mb fixture (`genomes/reference.fa` is byte-identical to
`tests/data/sim_genome/MSU7.Chr3_2M.fa`) with 200 insertions of the same 14
families, in mixed zygosity, for `lr-genotype`:

| Group | Events | `cellular_fraction` | `expected_vaf` |
|---|---|---|---|
| homozygous | 40 | 1.0 | 1.0 |
| heterozygous | 40 | 1.0 | 0.5 |
| somatic_insertion | 40 | 0.1 | 0.05 |
| somatic_insertion | 40 | 0.2 | 0.10 |
| somatic_insertion | 40 | 0.4 | 0.20 |

- Somatic insertions sit on one haplotype of a clone, so
  `expected_vaf = cellular_fraction / 2`.
- One sample, `cov30x_rep1`, on two platforms, each with a reference-only
  control read set:

  | Platform | Reads | Median length | N50 | Depth |
  |---|---|---|---|---|
  | ONT-HQ | 5414 | 9.9 kb | 16.6 kb | ~32x |
  | HiFi | 4305 | 15.0 kb | 15.2 kb | ~32x |

- TSD = `reference[position - tsd_length : position]` (checked by the shape
  test).
- TE library for RelocaTE3: `config/te_library.source.fa` (byte-identical to
  the small panel's `config/te_library.fa`; first header word = truth
  `te_family`). `config/te_library.tevarsim.fa` is the simulator's copy with
  rewritten ids (`<name>#Unknown/Unknown`); do not use it.
- Insertions may fall inside reference TEs.
- Observed VAF by read origin (`qc/observed_vaf.tsv`) runs above
  `expected_vaf`: heterozygous 0.52–0.54, somatic 0.4 0.23–0.25, somatic 0.2
  ~0.11, somatic 0.1 0.07. Score allele fractions against `expected_vaf`
  knowing this offset.

`tests/longread_genotype_panel_test.py` checks the shape: two manifest rows
with reads and controls, 200 truth rows, 40 per group, the `expected_vaf`
rule, the reference and TSD rule, the library names, and the build check.

### Where it is built

- Workspace pipeline: `make_simulation_new/pipeline/make_chr3_lr_genotype/`
  (see its `README.md`; run `bash pipeline/make_chr3_lr_genotype/submit.sh`).
- Output: `make_simulation_new/results/chr3_lr_genotype/`, with `.complete`
  and `check_result PASS` in `build_info.tsv`.

### Use from RelocaTE3

From the repository root (HPCC path; elsewhere, point to your own build):

```bash
ln -s /rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new/results/chr3_lr_genotype tests/data/longread_genotype
pixi run python -m pytest tests/longread_genotype_panel_test.py -o addopts="" -q
```

`tests/data/longread_genotype` is gitignored. Or set
`RELOCATE3_LR_GENOTYPE_PANEL=/path/to/chr3_lr_genotype`. Without either, the
panel tests skip and print where they looked.

## Absence panel (`chr3_lr_absence`)

Recorded: 2026-12-02.

### What it is

The Chr3 2 Mb fixture (reference sha256 in `genomes/inputs.tsv` equals
`tests/data/sim_genome/MSU7.Chr3_2M.fa`) with 40 annotated RepeatMasker
copies deleted from a diploid sample, for `lr-absence` (milestone L5b). No
insertions. Truth: `truth_absence.tsv` (`copy_id family name chrom start
end length class`; 1-based inclusive; exactly this interval is removed).

| Length bin (bp) | Homozygous | Heterozygous |
|---|---|---|
| < 500 | 4 | 4 |
| 500–999 | 4 | 4 |
| 1000–2999 | 4 | 4 |
| 3000–5999 | 5 | 4 |
| >= 6000 | 4 | 3 |

- Homozygous = deleted from both haplotypes; heterozygous = haplotype 1
  only (21 / 19).
- Selection (seed 916): bins filled rarest first; copies more than 50%
  inside another annotated copy are never chosen; chosen copies are at
  least 1 kb apart; genotypes alternate hom/het in coordinate order within
  a bin.
- Families: 31 names (RIRE2_I-int 4, SZ-31_LTR 3, others 1–2), by
  RepeatMasker class LTR/Gypsy 20, DNA/MuDR 7, DNA/TcMar-Stowaway 5,
  LTR/Copia 2, LINE/L1 2, DNA/En-Spm 2, DNA/hAT-Ac 1 and Satellite 1
  (TE111569, OSTE26, 969 bp, het). The Satellite copy is skipped by the
  default non-TE class filter; it is found only with `--include-non-te`.
- Deleting a copy also trims neighbouring annotated copies
  (`config/collateral.tsv`, 6 rows; the largest: TE111334 loses 60%). They
  are not in the truth.
- Annotation: `config/annotation.gff3` (the lifted RepeatMasker GFF3, 1,133
  copies, `ID=` = truth `copy_id`, `Class=` present) and
  `config/annotation.bed` (BED6, name = Target id, no class).
- One sample, `cov30x_rep1`, on two platforms, each with a reference-only
  control (`qc/read_stats.tsv`):

  | Platform | Set | Reads | Mean length | N50 | Depth |
  |---|---|---|---|---|---|
  | ONT-HQ | reads | 4823 | 11.9 kb | 16.4 kb | 28.7x |
  | ONT-HQ | control | 5059 | 11.9 kb | 16.3 kb | 30.0x |
  | HiFi | reads | 3801 | 15.0 kb | 15.1 kb | 28.5x |
  | HiFi | control | 3976 | 15.0 kb | 15.2 kb | 29.8x |

`tests/longread_absence_panel_test.py` checks the shape: two manifest rows
with reads and controls, 40 truth rows with the bin and hom/het split,
every truth copy in both annotation files, the reference checksum, LF-only
TSVs, and the build check.

### Where it is built

- Workspace pipeline: `make_simulation_new/pipeline/make_chr3_lr_absence/`
  (see its `README.md`; run `bash pipeline/make_chr3_lr_absence/submit.sh`).
- Output: `make_simulation_new/results/chr3_lr_absence/`, with `.complete`
  and `check_result PASS` in `build_info.tsv` (append-only; the last
  `run_start` block is the current build).

### Use from RelocaTE3

From the repository root (HPCC path; elsewhere, point to your own build):

```bash
ln -s /rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new/results/chr3_lr_absence tests/data/longread_absence
pixi run python -m pytest tests/longread_absence_panel_test.py -o addopts="" -q
```

`tests/data/longread_absence` is gitignored. Or set
`RELOCATE3_LR_ABSENCE_PANEL=/path/to/chr3_lr_absence`. Without either, the
panel tests skip and print where they looked.
