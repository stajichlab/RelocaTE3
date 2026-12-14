# Changelog

## Unreleased

### Added

- **Long-read stage commands** (milestones L2–L5b): `relocaTE3 lr-align`,
  `lr-signatures`, `lr-cluster`, `lr-annotate`, `lr-call`, `lr-place`,
  `lr-genotype`, `lr-export` (short-read-format files) and `lr-absence`
  (annotated reference TE copies missing from the sample), for ONT, ONT-HQ,
  PacBio HiFi and CLR reads. Tested on simulated rice data; real-data
  validation is in the separate relocate-benchmark repository.
- **Long reads in one command**: `run-all --read-type {ont,ont-hq,hifi,clr}`
  (default `short`) runs those stages for one sample from one or more FASTQs
  (`-1`) or an existing BAM/CRAM (`--bam`), into `<outdir>/longread/` (stage
  tables) and `<outdir>/results/` (the short-read file names). New long-read
  options `--bam`, `--family-map`, `--consensus-engine`, `--min-depth`;
  `--repeatmasker` may be a RepeatMasker `.out`, GFF3 or BED for long reads.
  Options of the other read type are refused. A rerun skips the stages whose
  outputs exist and are not older than the previous stage's. `run-batch`
  takes a `read_type` sheet column (or `--read-type` for all rows); long-read
  samples always join the cohort.
- **Long reads in the Nextflow pipeline**: sample-sheet rows with
  `read_type` `ont`, `ont-hq`, `hifi` or `clr` give long reads (FASTQ rows, or
  one BAM/CRAM in the new `bam` column) and run the long-read stages, one task
  per `relocaTE3 lr-*` stage, beside short-read samples; all samples join one
  cohort. New parameters `long_read_ref_te_annotation`, `ref_te_family_map`,
  `consensus_engine` and `long_read_min_depth`; new `test_longread` profile.
- **Long-read `shared_reads` filter** (L8): `lr-call` filters a call whose
  reads are already held by stronger calls (spanning first, then two-sided
  and one-sided clip-only; then higher TE coverage, more reads) on another
  sequence or more than `--shared-read-window` bp away, leaving it fewer
  than the minimum support. These "ghost" calls come from reads with a
  supplementary alignment onto another copy of the same repeat. New option
  `--shared-read-window BP` on `lr-call` and as a long-read option of
  `run-all` / `run-batch`, Nextflow parameter `shared_read_window`; default
  500000, `0` turns the filter off. Reads near each other (within the
  window) still support both calls, so one read spanning two nearby
  insertions keeps both.

### Changed

- **Long-read precision** (L8): `lr-call`'s `low_te_fraction` filter (median
  TE coverage of the read evidence below 0.80) now also applies to
  clip-only calls, not only spanning ones. With the new `shared_reads`
  filter (Added) this changes long-read `results/` by design: fewer false
  calls. On relocate-benchmark's 18 simulated long-read samples (what-if on
  existing outputs) the two rules remove 1,442 of 1,548 false calls and 8 of
  6,041 true calls. `run-all` skips `lr-call` when its calls table exists,
  so to apply L8 to an old run, rerun into a fresh `--outdir` (or delete
  `longread/<sample>.calls.tsv.gz`; the later stages then rerun because
  their inputs are newer). The same skip ignores a changed
  `--shared-read-window` on a rerun into the same `--outdir`.
- **Long reads on whole genomes** (L7): `lr-place` and `lr-genotype` skip
  calls that `lr-call` filtered. Each call still has one row in
  `sites.tsv.gz` and `genotypes.tsv.gz`, marked placement `skipped` and
  genotype class `not_genotyped` (zero counts); only the clusters and
  signatures of passed calls are loaded. `lr-absence` no longer genotypes
  deletions that match no annotated copy: their `unannotated_deletion` rows
  have zero counts, and the table's schema line records
  `unannotated_genotyped=no` (tables without it predate this change). The
  `results/` files are unchanged (they hold PASS sites and annotated copies
  only). On a real rice ONT sample nearly all of 461,913 calls are filtered;
  placing and genotyping them all needed about 101 GB and over 22 h.
- Short-read `-resume` caches from runs before long-read support are not
  reused: every task's `meta` now carries `read_type`, so task hashes change
  and those tasks run again. Their outputs are unchanged.

### Fixed

- `lr-signatures` no longer writes the same `signature_id` twice when two
  overlapping alignments of one read (e.g. two supplementaries) place the
  same insertion or clip at the same locus; `lr-cluster` refused such files
  (`duplicate signature_id`) on real ONT data. The first copy is kept and
  the dropped ones are counted as `duplicate_signatures` in the stage log.

## 0.3.0rc1 — 2026-11-09

First release with the Nextflow pipeline. 0.2.0 stopped at its second
release candidate (`v0.2.0rc2`); this release candidate supersedes it.

- **Nextflow pipeline** (milestones 1–4): `nextflow run stajichlab/RelocaTE3`
  runs one task per `run-all` step, and every sample's files are identical to
  `relocaTE3 run-all --genotype` with the same settings (Chr3 parity gate).
  Needs Nextflow ≥ 26.04.
- **Containers and CI**: image `ghcr.io/stajichlab/relocate3` (tags: the
  version, `dev`, `pr-<n>`, `sha-<short>`); profiles `apptainer`,
  `singularity`, `docker`, `pixi`, `test`, and `hpcc` for UCR SLURM.
- **Cohort outputs**: `relocaTE3 cohort` (all calls, sites × samples genotype
  matrix) and a MultiQC report.
- **BLAT scatter**: the TE search runs as many small jobs. On the riceTElib
  30x sample it took 1 h 21 min instead of 13 h 13 min, with identical
  output.
- **Fixed**: boolean pipeline settings given as `false` on the command line
  were treated as true (see Fixed below).
- **Validated**: the 10 real-rice samples run through the pipeline
  (`-profile hpcc,apptainer`) give results identical to v0.2.0rc2.
- User guide for the pipeline: `docs/source/pipeline.rst`.

### Added

- Nextflow pipeline, milestone 1:
  - `main.nf` in nf-core layout, with parameter and sample-sheet checks
    (nf-schema) and `pixi` and `test` profiles.
  - One task per `run-all` step; the genome is indexed once; lanes are merged;
    genotyping runs in parallel.
  - Per-sample output is identical to `run-all` on the Chr3 test data
    (`tests/nextflow/parity_chr3.sh`).
  - Needs Nextflow ≥ 26.04 (nf-schema 3.0.0).
  - `--help` prints the parameters and exits 0; `--help <parameter>` describes
    one.
  - Sample names, `--te_name` and `--target` are limited to `[A-Za-z0-9._-]`.
  - A sample with a `genotype_bam` is genotyped even with `--genotype false`,
    as `run-all` does with `--genotype-bam`.
  - New `--bcftools` setting (as `run-all --bcftools`).
- Nextflow pipeline, milestone 2:
  - Container image `ghcr.io/stajichlab/relocate3`, built by GitHub Actions
    from `pixi.lock` (`containers/Dockerfile`). Tags:
    - the version on release tags;
    - `dev` for `main`;
    - `pr-<n>` and `sha-<commit>`.
  - Profiles `apptainer`, `singularity` and `docker` (`--container_tag`), and
    `hpcc` for UCR SLURM (`--slurm_partition`).
  - CI runs pytest, nf-test, `nextflow lint` and the Chr3 parity check inside
    the image on every pull request.
  - Validation:
    - Chr3 parity passes with pixi, Docker and Apptainer.
    - The 10 real-rice samples run through `-profile hpcc,apptainer` are
      identical to v0.2.0rc2.
- Nextflow pipeline, milestone 3:
  - New `relocaTE3 cohort` writes:
    - `cohort.characTErized.txt`: every sample's characterized rows, unchanged;
    - `cohort.genotype_matrix.tsv`: exact sites × samples, cell = status,
      `.` = no call;
    - `cohort.summary_mqc.tsv`.
  - `run-batch` and the pipeline write it to `<outdir>/cohort/`.
  - New `relocaTE3 sample-stats`: per-sample read and call counts for the
    report.
  - The pipeline ends with a MultiQC report, `multiqc/relocate3_report.html`.
    New settings `--skip_multiqc` and `--multiqc_title`.
  - MultiQC 1.35 joins the image through a new pixi environment, `pipeline`
    (`blat` + MultiQC, solved together, so every tool build is identical). The
    pixi profile and the image now use `pipeline`.
  - `run-batch` builds the cohort only when it genotypes (`--genotype` or
    `--genotype-bam`); otherwise it logs "cohort skipped: run without
    --genotype" and warns if an old `<outdir>/cohort/` is left in place.
    With genotyping, a sample counts as done only when its characterized
    table exists and is not older than its nonref table.
  - `run-batch` now exits non-zero if the cohort step fails (the error and
    any failed samples are logged).
  - `run-batch` rejects the sample name `cohort` and names containing `=`; the
    pipeline's sample sheet rejects `cohort`, `multiqc` and `pipeline_info`.
  - `relocaTE3 cohort` writes its three files together (a failed run leaves the
    previous outputs unchanged). The TSD is not part of the matrix site key.
  - The MultiQC report comment no longer holds the run name and start time, so
    an unchanged `-resume` caches the report.
  - Checked on the 10 real-rice samples: the cohort holds all 5,775 calls,
    identical to the per-sample tables. The matrix has 2,847 sites, 1,056 of
    them called in at least 2 samples (`validation/real_rice/cohort_report.sh`).
- Nextflow pipeline, milestone 4: the BLAT TE search spread over jobs.
  - New subcommands, which together give exactly `relocaTE3 run`'s outputs
    with BLAT:
    - `relocaTE3 te-split`: chunk FASTAs of `--chunk-reads` reads (default
      200,000, as `run`) and a `manifest.tsv`;
    - `relocaTE3 te-search-chunk`: BLAT any subset of the chunks (mates from
      the manifest);
    - `relocaTE3 te-merge-trim`: merge every chunk BAM in manifest order and
      trim. It refuses missing, extra or repeated chunk BAMs.
  - `relocaTE3 run` runs the same three steps in one process; its outputs are
    unchanged.
  - The pipeline uses them by default with `--te_aligner blat`:
    - `RELOCATE3_TE_SPLIT`;
    - `RELOCATE3_TE_SEARCH_CHUNK`, one task per `--blat_chunks_per_task`
      chunks (default 8);
    - `RELOCATE3_TE_MERGE_TRIM`, once per sample.
    The published files are identical. `--blat_scatter false` restores the
    single `RELOCATE3_TE_SEARCH` task.
  - `tests/nextflow/parity_chr3.sh` accepts extra pipeline params
    (`NXF_EXTRA_PARAMS`). CI runs the Chr3 parity gate in the image both with
    the defaults and with small chunks (forced scatter).
  - Measured on the riceTElib 30x simulated sample:
    - the TE search took **1 h 21 min** across 47 chunk jobs, against
      13 h 13 min as one job;
    - TE-search outputs are identical to the pre-M4 single-job `run`;
    - chunk jobs peaked at 0.36 GB of memory.
- Nextflow pipeline, milestone 5 (documentation and release):
  - User guide `docs/source/pipeline.rst` (parameter tables generated from
    `nextflow_schema.json`) and a README quick start.
  - `validation/real_rice/run_validation.sh --mode pipeline` and
    `validation/real_rice/run_pipeline.sh`: the real-rice harness on the
    pipeline (see Changed for the new default).
  - `scripts/post_release.sh <next>.devN` returns `nextflow.config`, the
    schema and the guide to a development version and the `dev` image after
    a release tag.
- `relocaTE3 align-reads`: the genotyping alignment as its own step. `run-all`
  uses it.
- New pixi environment `nf` (Nextflow ≥ 26.04, nf-test).

### Changed

- `index-genome --genome-aligner` (default `bwaaln`) also builds that aligner's
  genome index. `run-all` now always runs `index-genome`, which skips indexes
  already present.
- `bcftools` (needed by excision mode, `characterize -x` / `--excision`) is now
  in the pixi environments and the container image. Before, excision output
  was silently empty there.
- `biopython` and `pybedtools` are no longer dependencies (nothing used them).
  Build requirements are `setuptools>=61,<85` and `versioningit>=3,<4`.
- Pipeline `-profile test` now runs from any directory, also as
  `nextflow run stajichlab/RelocaTE3 -profile test,<engine>`.
- Pipeline `-profile pixi` stops at start if `--pixi_env` has no `relocaTE3`.
- Pipeline runs write `pipeline_info/software_environment.txt` (container
  image or pixi environment).
- Nextflow head-job scripts (`validation/real_rice/run_pipeline.sh`,
  `validation/blat_scatter/run_scatter_pipeline.sh`, the guide's sbatch
  template) ask for 1 day instead of 3: a head job only orchestrates, and a
  long limit kept job 31830681 pending behind a maintenance reservation.
  Override with `sbatch --time=...`.
- `pixi run validate-rice` (`validation/real_rice/run_validation.sh`) now runs
  the 10 real-rice samples through the Nextflow pipeline by default and so
  **requires `--container-tag <tag>`**; pass `--mode run-all` for the previous
  behaviour. Pipeline-mode reports go to `<report_dir>/<tag>/`. It refuses to
  start if `RELOCATE3_VALIDATION_OUTDIR` or `RELOCATE3_VALIDATION_REPORT_DIR`
  is set in the caller's environment. `validation/release/submit_real_rice.sh`
  likewise defaults to pipeline mode with a required `--container-tag`.
- `validation/real_rice/run_pipeline.sh` refuses the mutable image tags `dev`
  and `pr-<n>` unless `ALLOW_MUTABLE_TAG=1`, and records the image each run
  used in `OUTDIR/container_image.txt`.

### Fixed

- Pipeline: boolean pipeline settings given as `false` on the command line
  were treated as true. Nextflow >= 26.04 (the pipeline needs it) passes an
  untyped `--genotype false` as the text "false", which counts as true. So
  `--require_both_junctions false` still passed `--require-both-junctions`
  (different calls), `--excision false` turned excision on,
  `--skip_multiqc false` skipped MultiQC and the sample stats,
  `--help false` printed the help and exited, and `--genotype false` and
  `--blat_scatter false` had no effect. Affected every pipeline version so far
  (M1 onward); `relocaTE3` itself and settings given in a config file,
  `-params-file` or a profile were not affected. The five settings are now
  typed `Boolean` in `main.nf`'s `params {}` block; values other than
  true/false (any case) stop the run.

## 0.2.0 — not released as final (release candidates `v0.2.0rc1` 2026-10-21, `v0.2.0rc2` 2026-10-29; superseded by 0.3.0rc1)

First release aimed at replacing RelocaTE2 for paired-end short-read data.

### Validated

- RelocaTE2 parity on the simulated rice benchmark (mPing, riceTElib, and
  riceTElib at 0–20% sequence divergence; 72 samples, 5–30x). RelocaTE3
  keeps 99.8% or more of RelocaTE2's true detections and has slightly higher
  pooled recall in every panel, with a few more false positives in the
  multi-TE panels (+56 true positives, +33 false positives overall).
  Benchmark: `relocate-benchmark`, profile `checkpoint-213a0df`.
- Results are reproducible: a full rerun matched the previous calls in 72/72
  samples.

### Changed

- Default aligners now match RelocaTE2: `blat` for the TE-library search and
  `bwa aln` for genome placement. Each stage can be switched with
  `--te-aligner` / `--genome-aligner`.
- RelocaTE2's two-sided junction gate, TSD-length estimator and emission
  rules, read admission and `high_conf` filter are ported as in RelocaTE2.
- TE-family labels are resolved from all supporting reads at a locus.
- `--require-both-junctions` is on by default, as in RelocaTE2.
- The missing-BLAT error no longer suggests `bowtie2` as a near-equal
  substitute.
- BLAT TE search and trimming run one chunk at a time, as in RelocaTE2's
  `--split`: peak memory at 30x on riceTElib fell from 20.1 GB to 3.4 GB, and
  genome placement from 8.9 GB to 3.0 GB, with identical outputs (rc2).
- `--tsd` accepts only `UNK` (rc2) (also `UKN`/`unknown`); other values exit with an
  explanation. The motif (`TTA`) and wildcard (`...`) modes are removed: RelocaTE2
  always runs `UNK` (`relocaTE2.py:346`) and its fixed-TSD code cannot run, so
  they had no RelocaTE2 behavior to match. `UNK` still reports each TSD.

- README "RelocaTE2 defaults" notes corrected:
  - `-s/--size` is implemented (default 500).
  - `--min-mapq` defaults to 0.
  - `--require-both-junctions` is RelocaTE2's own `characterizer.pl:91` gate,
    not a divergence.
  - A test now checks the notes against the CLI defaults.

### Added

- `relocaTE3 run-all` (whole pipeline, including reference insertions and
  genotyping) and batch mode over a FASTQ directory or sample sheet.
- Selectable aligners: `minimap2`, `bwa`, `bwa-mem2`, `bwa aln`, `bowtie2`,
  `blat`.
- CRAM input for genotyping; TSD inference for unknown TSDs.

### Known limitations

- BLAT trimming needs about 6–7 GB of temporary disk per read side at 30x
  (under the output directory; deleted when the side finishes).
- Somatic insertions are detected but are rarely labelled somatic; genotype
  thresholds are RelocaTE2's count rules, not a calibrated model.
- Helitrons and elements more than ~5% diverged from the library are poorly
  detected, as in RelocaTE2.
- Validated only for paired-end short reads on rice. Single-end input,
  reference/absence calls and excision output (`characterize -x`) are not
  covered by the benchmark.
- Excision mode needs `bcftools`, which is not installed by the pixi
  environments.
- The default TE aligner, BLAT, is free for academic, nonprofit and personal
  use only, and its bioconda package is linux-64 only.

## 0.1.0 — 2026-06-12

Initial Python port of RelocaTE2.
