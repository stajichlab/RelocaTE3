# longread_tiny

Copied unchanged from `make_simulation_new/results/chr3_lr_tiny/` (files in
`SHA256SUMS`; the `build/` directory is not copied). See `PROVENANCE.md`.
Do not edit these files here; rebuild in make_simulation_new and copy again.
`tests/longread_tiny_fixture_test.py` checks them.

`reference.fa` is `Chr3:645001-745000` (1-based) of
`tests/data/sim_genome/MSU7.Chr3_2M.fa`. The reads therefore also align to
the full Chr3 2 Mb fixture genome: add 645000 to a slice coordinate (truth
positions, annotation) to get the full-genome coordinate. A pipeline test
profile can use the full fixture genome and its existing
`MSU7.Chr3_2M.fa.RepeatMasker.out` for short- and long-read samples together.
