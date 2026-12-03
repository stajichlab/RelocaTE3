# chr3_lr_tiny fixture provenance

Tiny diploid long-read test fixture for the RelocaTE3 Nextflow
`test_longread` profile. Built in the make_simulation_new workspace by
`pipeline/make_chr3_lr_tiny/` from `config/chr3_lr_tiny.toml`.
Simulation code: the simulate_data toolkit only.

| Item | Value |
|---|---|
| Toolkit | simulate_data `12e395b9f174b41118354326e31d1642f4d915be` (0 uncommitted paths) |
| Toolkit subcommands | `ref-te-deletion`, `te-panel`, `longread-panel-reads --sample-ploidy 2` |
| Config sha256 | `65d574c55503d433541ec6d23c436d6f904e4303ff9bc44cf75b4689e7b52c8f` |
| Source reference | `input/chr3_lr_small/MSU7.Chr3_2M.fa` (sha256 `7803e1f12453ad2c307380566137a2d88183f9c096919dbc42f3b8320461bd9a`) |
| Slice | `Chr3:645001-745000` of the Chr3 2 Mb fixture (1-based inclusive), = MSU_r7 `Chr3:1645000-1744999`; named `Chr3`, 100000 bp |
| Annotation | `results/chr3_lr_genotype/config/known_del.chr3_2M.gff3` (sha256 `2628c8a102f5c25026f4932462787e2b7d958e5a78abecb8f75221c252ae7139`), 45 records wholly inside the slice, shifted by -645000 |
| TE library | `results/chr3_lr_small/config/te_library.fa` (sha256 `31089cbc7d761367e43709f3c9840f3a07671d21a7694d3eb89ecaa3cba57201`) |
| Design seed | 916 (insertion points: slot centre +/- 1000 bp, toolkit site rules, >= 100 bp from annotation, >= 10000 bp between events) |
| Read seed | 916 (hifi 916, ont-hq 918) |
| Reads | hifi, ont-hq; 12x total over the diploid sample (6x per haplotype); PBSIM3 length mean 6000 sd 2000; HiFi via ccs (min yield 0.8) |
| SLURM jobs | steps 01:02 `32658587:32658588`, step 03 `32658589` |

## Sample

Diploid (haplotypes `Chr3_hap1`, `Chr3_hap2`). The deleted copy is removed
from both haplotypes; homozygous insertions are on both, the
heterozygous one on haplotype 1 only. Insertion = left flank + TE
(strand) + TSD + right flank, TSD = reference[position - tsd_length :
position], no TE divergence.

| event | position (0-based) | family | strand | TSD | class |
|---|---|---|---|---|---|
| mPing.Chr3.14402 | 14402 | mPing | + | GAA | homozygous |
| Gaijin.Chr3.26197 | 26197 | Gaijin | - | AGG | homozygous |
| nDaiz.Chr3.38368 | 38368 | nDaiz | + | TGCTTTTC | heterozygous |
| Retro1.Chr3.63390 | 63390 | Retro1 | - | TGTTC | homozygous |
| Dasheng.Chr3.76632 | 76632 | Dasheng | + | CAAGT | homozygous |

| deleted copy | name | start-end (1-based) | length | class |
|---|---|---|---|---|
| TE110814 | CACTA-H | 50556-51625 | 1070 | homozygous |

## Files

- `reference.fa`: the slice.
- `te_library.fa`: 14-family library.
- `annotation.gff3`: RepeatMasker GFF3 (source GFF3 lines, coordinates shifted).
- `annotation.bed`: BED6 of the same records (chrom, start0, end, Target name, 0, strand).
- No RepeatMasker `.out`: the only MSU_r7 RepeatMasker annotation available
  is GFF3, which lacks the `.out` repeat-left column, so a faithful `.out`
  cannot be written. RelocaTE3 long-read reads GFF3 and BED.
- `truth_insertions.tsv`: event_id chrom position te_family strand tsd tsd_length biological_class expected_vaf.
- `truth_absence.tsv`: copy_id family name chrom start end length class (1-based inclusive).
- `reads/hifi.fastq.gz`, `reads/ont-hq.fastq.gz`: sample reads (no reference controls).
- `SHA256SUMS`: all files above and this one.

All text files are LF-only.
