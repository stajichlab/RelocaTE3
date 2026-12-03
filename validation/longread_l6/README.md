# Long-read L6 parity check (pipeline vs run-all)

Checks that the Nextflow pipeline produces the same long-read outputs as
`relocaTE3 run-all --read-type <platform>` on the small simulated Chr3
long-read panel at 20x, for HiFi and ONT-HQ. This is gate 2 of
`plans/2026-12-02-long-read-l6-design.md` ("Gate").

Why: the pipeline runs each long-read stage as its own task
(`subworkflows/local/long_read_sample.nf`), with the arguments run-all
passes (`src/RelocaTE3/longread/run.py`). If the two paths disagree on any
table, a user gets different calls depending on how they ran RelocaTE3.

**Gate:** `PARITY: PASS` when, for every sample, every file under the
pipeline's `<outdir>/<sample>/` equals the file at the same relative path
under run-all's `-o <sample>` (`longread/` stage tables and `results/`
short-read-format files), with the exceptions below. Otherwise
`PARITY: FAIL`. The script exits 0 either way.

## Run

From the repo root, on a checkout with the pixi `pipeline` and `nf` envs
installed and `tests/data/longread_small` linked (see
`docs/long-read-test-panel.md`):

```bash
mkdir -p logs && sbatch validation/longread_l6/run_parity.slurm
```

The job requests partition `epyc` (abPOA needs AVX2), 8 CPUs, 32 GB, 4 h.
The pipeline runs its tasks locally inside the job, capped at the job's CPUs
and memory (`$OUT/resources.config`).

Print the commands without running anything:

```bash
DRY_RUN=1 bash validation/longread_l6/run_parity.slurm
```

Inside an interactive SLURM job, set `SLURM_SUBMIT_DIR=$PWD` (the script
`cd`s to it, as the other gates do).

What it runs, for each manifest row at `COVERAGE` whose platform is in
`PLATFORMS` (sample name `<platform>_<manifest sample>`, e.g.
`hifi_cov20x_rep1`):

1. `relocaTE3 run-all --read-type <platform> -1 <reads> -g <genome> -T <library>
   --repeatmasker <annotation> --consensus-engine <engine> --target ALL
   --te-name repeat -n <name> -o $OUT/cli/<name> --threads <cpus>`
2. One `nextflow run . -profile pixi` on `$OUT/samplesheet.csv` (all
   samples), `--genome --te_library --long_read_ref_te_annotation
   --consensus_engine --target --te_name --outdir $OUT/nf`.
3. `compare_outputs.py $OUT/cli/<name> $OUT/nf/<name>` ->
   `$OUT/compare/<name>.tsv`.

Both runs use the same copy of the genome (`$OUT/ref/`, so the tracked
fixture is never indexed in place), the same pixi env (`PIXI_ENV`, the env
of the pipeline's tasks under `-profile pixi`) and the same pinned
consensus engine: `auto` picks abPOA or spoa depending on the node, so it
is refused here.

| Variable | Default |
|---|---|
| `PANEL` | `tests/data/longread_small` (its `panel_manifest.tsv`; reads relative to it, or absolute) |
| `GENOME` | `tests/data/sim_genome/MSU7.Chr3_2M.fa` |
| `TE_LIBRARY` | `$PANEL/config/te_library.fa` |
| `ANNOTATION` | `tests/data/sim_genome/MSU7.Chr3_2M.RepeatMasker.gff3` (run-all `--repeatmasker`, pipeline `--long_read_ref_te_annotation`) |
| `OUT` | `validation/longread_l6/output` (gitignored) |
| `COVERAGE` | `20` |
| `PLATFORMS` | `hifi ont-hq` (space-separated; each needs a row) |
| `CONSENSUS_ENGINE` | `abpoa` (`abpoa` or `spoa`; abpoa stops on a node without AVX2) |
| `PIXI_ENV` | `pipeline` |
| `MEM_GB` | the job's memory (`SLURM_MEM_PER_NODE`), else 32 |
| `DRY_RUN` | `0` (`1`: print the commands only) |

## What is compared

`compare_outputs.py` pairs files by relative path (both trees walked,
symlinks followed):

- `*.gz`: unzipped, line by line. gzip headers carry a time stamp and file
  name, so the bytes of equal tables can differ.
- `*.bam` / `*.cram`: `samtools view` records, without the header (its
  `@PG` lines hold each run's command line and paths).
- Everything else: line by line.
- Not compared:
  - `timing.tsv` (wall time and memory; the pipeline does not publish it,
    `conf/modules.config`);
  - alignment indexes (`.bai`, `.csi`, `.crai`): presence only, as they
    follow the BAM bytes;
  - the `genome` row of `<name>.lr.meta.tsv` (lr-align's sidecar): the
    genome's resolved absolute path, which depends on where each run's
    genome sits, not on what was computed. In practice both runs resolve to
    `$OUT/ref/` and the row is equal anyway.
- A file on one side only is a difference.
- The pipeline's `cohort/`, `multiqc/` and `pipeline_info/` have no run-all
  counterpart and are not compared.

Standalone use: `python validation/longread_l6/compare_outputs.py CLI_DIR
NF_DIR [--ignore GLOB ...] [--samtools PATH]`; exit 0 identical, 1
different, 2 usage error (e.g. a missing directory). Tests:
`tests/longread_l6_compare_test.py`.

## Read the log

`logs/longread_l6_parity.<jobid>.log`:

- header: host, CPU model and AVX2, commit (and dirty-file count), inputs,
  engine, env, samples;
- `1. run-all` and `2. pipeline`: each command (prefixed `+`), or `skipped`;
- `3. compare`: per sample, the comparer's lines. `OK`, `SKIP`, `IGNORED`
  are fine; `DIFF` names the first differing line (or BAM record) with both
  sides (`cli=... | nf=...`); `ONLY_CLI` / `ONLY_NF` a file one side lacks.
  Each block ends `IDENTICAL (...)` or `DIFFERENT (...)` with counts;
- `Consensus engine used`: the engine each side's sites table records;
- `PARITY: PASS` or `PARITY: FAIL`.

## Rerun behaviour

- A run-all sample is skipped when its
  `results/ALL.repeat.all_nonref_insert.characTErized.txt` exists.
- The pipeline is skipped when every sample's characTErized table exists
  under `$OUT/nf`; otherwise it runs with `-resume` (work dir `$OUT/work`,
  launched from `$OUT/nf_launch`, so it resumes its own session).
- The comparison always reruns.
- To redo a side: remove `$OUT/cli/<name>`, or `$OUT/nf` and `$OUT/work`.

## Outputs

Under `$OUT`: `ref/` (genome copy), `cli/<name>/`, `nf/<name>/` (plus
`nf/cohort/`, `nf/multiqc/`, `nf/pipeline_info/`), `samplesheet.csv`,
`resources.config`, `nextflow.log`, `work/`, `nf_launch/`,
`compare/<name>.tsv`.

## Trial (2026-12-03, tiny fixture)

Run inside an interactive job on node c09 (AMD Opteron 6376, no AVX2, hence
spoa), commit `93c9017` plus these files, on `tests/data/longread_tiny`
(HiFi and ONT-HQ, a manifest written with coverage 10 and absolute reads),
`TE_LIBRARY=tests/data/longread_tiny/te_library.fa`, the Chr3 2 Mb genome
and GFF3: both samples `IDENTICAL (21 OK, 0 DIFF, 0 ONLY_CLI, 0 ONLY_NF,
1 SKIP, 2 IGNORED)`, `PARITY: PASS`, about 1 min. A rerun skipped both
run-all samples and the pipeline; a line changed by hand in the pipeline's
characTErized table gave `DIFF ... line 2` and `PARITY: FAIL`.
