# MSU7.Chr3_2M.RepeatMasker.gff3

Full RepeatMasker annotation (1,133 copies) of `MSU7.Chr3_2M.fa`, in GFF3:
the long-read annotation of the `test_longread` profile
(`long_read_ref_te_annotation`). Unlike `MSU7.Chr3_2M.fa.RepeatMasker.out`
(short-read, ~118 rows) it has TE110814 (CACTA-H), the reference copy deleted
in `tests/data/longread_tiny` (`truth_absence.tsv`).

Copied unchanged from
`make_simulation_new/results/chr3_lr_genotype/config/known_del.chr3_2M.gff3`,
written by make_simulation_new `pipeline/make_chr3_lr_genotype`
(`prepare_inputs.py`, `lift_annotation`): the records of
`input/ref_genome/MSU_r7.fa.RepeatMasker.out.gff` lying wholly inside
Chr3:1,000,000-3,000,000, shifted by -999,999 to fixture coordinates.
Rebuild there and copy again; do not edit here.

sha256 `2628c8a102f5c25026f4932462787e2b7d958e5a78abecb8f75221c252ae7139`
(checked by `tests/longread_tiny_fixture_test.py`).
