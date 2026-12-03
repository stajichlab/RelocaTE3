"""``run-all --read-type {ont,ont-hq,hifi,clr}``: one long-read sample.

Runs the long-read commands in order, in-process, through the same
``cmd_lr_*`` handlers as the staged commands (each Namespace is parsed by
that command's own parser, so every stage option keeps its default):

``lr-align`` -> ``lr-signatures`` -> ``lr-cluster`` -> ``lr-annotate`` ->
``lr-call`` -> ``lr-place`` -> ``lr-genotype`` -> [``lr-absence``] ->
``lr-export``.

Layout under ``--outdir``: the stage tables in ``longread/``
(``<sample>.lr.bam``, ``<sample>.signatures.tsv.gz``, ... as the commands name
them, and their ``timing.tsv``); the short-read-format files in ``results/``
(``<target>.<te-name>.all_nonref_insert.*``, the tiers, ``characTErized``
and, with an annotation, ``ref_absence.txt``; lr-export's ``timing.tsv``).

Inputs: ``-1`` FASTQ(s) (``reads``) or ``--bam``; ``--genome-fasta``;
``--te-library`` (lr-annotate, lr-place); ``--repeatmasker`` (optional: the
reference TE annotation, passed to lr-place and lr-export as
``--ref-te-annotation`` and to lr-absence as ``--annotation``, whose table
goes to lr-export as ``--ref-absence``); ``--family-map`` (with
``--repeatmasker``); ``--consensus-engine`` (lr-place); ``--min-depth``
(lr-genotype and lr-absence; their default when not given); ``--threads``
(lr-align, lr-annotate, lr-place); ``--target``/``--te-name`` (lr-export).

Rerun: a stage whose output exists is skipped and logged as skipped (the
commands refuse to overwrite). Only the output's presence is checked, not
the options it was made with: delete a stage's output to redo it and the
later stages.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from RelocaTE3 import logger as log
from RelocaTE3.longread import cli as lr


def _run_stage(label: str, output: Path, menu, handler, argv: list[str],
               verbose: bool) -> None:  # fmt: skip
    """Run one long-read command unless ``output`` exists."""
    if output.is_file():
        log.info("run-all: %s skipped (output exists: %s)", label, output)
        return
    log.info("run-all: %s", label)
    parser = argparse.ArgumentParser(prog=f"run-all {label}")
    menu(parser)
    args = parser.parse_args(argv)
    args.verbose = verbose
    rc = handler(args)
    if rc != 0:
        raise RuntimeError(f"run-all: step '{label}' failed with exit code {rc}")
    if not output.is_file():
        raise RuntimeError(f"run-all: step '{label}' did not write {output}")


def run_long_read_sample(args: argparse.Namespace) -> int:
    """Run the long-read stages for one sample (``args`` from run-all)."""
    outdir = Path(args.outdir)
    lrdir = outdir / "longread"
    results = outdir / "results"
    sample = args.name
    genome = str(args.genome_fasta)
    threads = str(args.threads)
    annotation = args.repeatmasker
    family_map = getattr(args, "family_map", None)
    min_depth = getattr(args, "min_depth", None)
    verbose = getattr(args, "verbose", False)
    so = ["--sample", sample, "-o", str(lrdir)]

    def table(suffix: str) -> Path:
        return lrdir / f"{sample}.{suffix}"

    log.info("run-all: long reads (%s) for %s into %s", args.read_type, sample,
             outdir)  # fmt: skip

    bam = getattr(args, "bam", None)
    if bam:
        source = ["--bam", str(bam)]
        aln = table("lr.cram" if str(bam).lower().endswith(".cram") else "lr.bam")
    else:
        reads = getattr(args, "reads", None) or [args.left]
        source = ["--reads", *map(str, reads)]
        aln = table("lr.bam")
    sigs, clusters = table("signatures.tsv.gz"), table("clusters.tsv.gz")
    hits, calls = table("te_hits.tsv.gz"), table("calls.tsv.gz")
    sites, genotypes = table("sites.tsv.gz"), table("genotypes.tsv.gz")
    absence = table("ref_absence.tsv.gz")
    depth = [] if min_depth is None else ["--min-depth", str(min_depth)]
    fmap = ["--family-map", str(family_map)] if family_map else []
    ref_te = ["--ref-te-annotation", str(annotation), *fmap] if annotation else []
    stem = results / f"{args.target}.{args.te_name}"
    characterized = Path(f"{stem}.all_nonref_insert.characTErized.txt")

    stages = [
        ("lr-align", aln, lr._menu_lr_align, lr.cmd_lr_align,
         [*so, "--genome", genome, "--read-type", args.read_type,
          "--threads", threads, *source]),
        ("lr-signatures", sigs, lr._menu_lr_signatures, lr.cmd_lr_signatures,
         [*so, "--bam", str(aln), "--read-type", args.read_type,
          "--genome", genome]),
        ("lr-cluster", clusters, lr._menu_lr_cluster, lr.cmd_lr_cluster,
         [*so, "--signatures", str(sigs)]),
        ("lr-annotate", hits, lr._menu_lr_annotate, lr.cmd_lr_annotate,
         [*so, "--signatures", str(sigs), "--te-library", str(args.te_library),
          "--threads", threads]),
        ("lr-call", calls, lr._menu_lr_call, lr.cmd_lr_call,
         [*so, "--clusters", str(clusters), "--signatures", str(sigs),
          "--te-hits", str(hits)]),
        # sites.tsv.gz is written after te_insertions.fa: it marks completion
        ("lr-place", sites, lr._menu_lr_place, lr.cmd_lr_place,
         [*so, "--calls", str(calls), "--clusters", str(clusters),
          "--signatures", str(sigs), "--genome", genome, "--te-library",
          str(args.te_library), "--consensus-engine", args.consensus_engine,
          "--threads", threads, *ref_te]),
        ("lr-genotype", genotypes, lr._menu_lr_genotype, lr.cmd_lr_genotype,
         [*so, "--sites", str(sites), "--clusters", str(clusters),
          "--signatures", str(sigs), "--bam", str(aln), "--genome", genome,
          *depth]),
    ]  # fmt: skip
    if annotation:
        stages.append(
            (
                "lr-absence",
                absence,
                lr._menu_lr_absence,
                lr.cmd_lr_absence,
                [
                    *so,
                    "--bam",
                    str(aln),
                    "--annotation",
                    str(annotation),
                    *fmap,
                    "--genome",
                    genome,
                    *depth,
                ],
            )  # fmt: skip
        )
    # characTErized.txt is lr-export's last rename: it marks completion
    stages.append(
        (
            "lr-export",
            characterized,
            lr._menu_lr_export,
            lr.cmd_lr_export,
            [
                "--sample",
                sample,
                "-o",
                str(results),
                "--genotypes",
                str(genotypes),
                "--target",
                args.target,
                "--te-name",
                args.te_name,
                "--genome",
                genome,
                *ref_te,
                *(["--ref-absence", str(absence)] if annotation else []),
            ],
        )  # fmt: skip
    )

    for label, output, menu, handler, argv in stages:
        _run_stage(label, output, menu, handler, argv, verbose)

    log.info("run-all: complete; results under %s", results)
    return 0
