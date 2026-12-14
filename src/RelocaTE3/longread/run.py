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

Layout note: there are two ``timing.tsv`` files on purpose. Every stage
appends its row to ``timing.tsv`` in its own ``--outdir``; lr-export's
``--outdir`` is ``results/`` (its files carry the short-read names, beside
which the short-read path writes), so its row lands in
``results/timing.tsv`` and the other stages' rows in ``longread/timing.tsv``.
Merging them would mean a stage writing outside its ``--outdir``.

Rerun: each stage has a done marker, the output it writes last
(:func:`plan_stages`; lr-align's is the sidecar ``<sample>.lr.meta.tsv``,
for aligned reads and a linked ``--bam`` alike). A stage is done when its
marker exists and is not older than the previous stage's marker. Done
stages are skipped (logged) until the first stage that is not done; that
stage and every later one run. Before a stage runs, its own outputs (the
exact list in :func:`plan_stages`, with their ``.partial`` files and
lr-export's staging directory) are removed, each removal logged, so a
redone stage never meets the commands' refusal to overwrite and no later
stage keeps a result made from an older input. Only presence and
modification times are checked, not the options a file was made with:
delete a stage's marker to redo it and the later stages.
"""

from __future__ import annotations

import argparse
import os
import shutil
from collections.abc import Callable
from pathlib import Path
from typing import NamedTuple

from RelocaTE3 import logger as log
from RelocaTE3.longread import cli as lr


class Stage(NamedTuple):
    """One long-read command of a run-all plan."""

    label: str
    #: Written last by the command; its presence marks the stage done.
    marker: Path
    #: Every file (or directory) the command writes, removed before it runs.
    outputs: tuple[Path, ...]
    menu: Callable[[argparse.ArgumentParser], object]
    handler: Callable[[argparse.Namespace], int]
    argv: list[str]


def _with_partial(*paths: Path) -> tuple[Path, ...]:
    return tuple(q for p in paths for q in (p, Path(f"{p}.partial")))


def _mtime(path: Path) -> int:
    return path.stat().st_mtime_ns


def _remove_outputs(stage: Stage) -> None:
    """Remove the stage's own earlier outputs, logging each one."""
    for path in stage.outputs:
        if not os.path.lexists(path):
            continue
        log.info("run-all: %s: removing %s", stage.label, path)
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path)
        else:
            path.unlink()


def _run_stage(stage: Stage, verbose: bool) -> None:
    """Remove the stage's earlier outputs and run its command."""
    log.info("run-all: %s", stage.label)
    _remove_outputs(stage)
    parser = argparse.ArgumentParser(prog=f"run-all {stage.label}")
    stage.menu(parser)
    args = parser.parse_args(stage.argv)
    args.verbose = verbose
    rc = stage.handler(args)
    if rc != 0:
        raise RuntimeError(f"run-all: step '{stage.label}' failed with exit code {rc}")
    if not stage.marker.is_file():
        raise RuntimeError(
            f"run-all: step '{stage.label}' did not write {stage.marker}"
        )


def run_stages(stages: list[Stage], verbose: bool, force: bool = False) -> None:
    """Skip done stages until one is not done, then run it and every later one.

    With ``force`` (run-batch ``--force``) no stage counts as done: every
    stage removes its earlier outputs and runs again.
    """
    redo = force
    previous: Stage | None = None
    for stage in stages:
        if not redo and stage.marker.is_file():
            if previous is not None and _mtime(stage.marker) < _mtime(previous.marker):
                log.info("run-all: %s is not done: %s is older than %s",
                         stage.label, stage.marker, previous.marker)  # fmt: skip
            else:
                log.info("run-all: %s skipped (output exists: %s)", stage.label,
                         stage.marker)  # fmt: skip
                previous = stage
                continue
        redo = True
        _run_stage(stage, verbose)
        previous = stage


def stages_done(stages: list[Stage]) -> bool:
    """Return True when every stage is done (a rerun would skip them all).

    Every marker exists and none is older than the previous stage's marker.
    """
    previous: Stage | None = None
    for stage in stages:
        if not stage.marker.is_file():
            return False
        if previous is not None and _mtime(stage.marker) < _mtime(previous.marker):
            return False
        previous = stage
    return True


#: Directories only the short-read run-all writes under its ``--outdir``.
SHORT_READ_DIRS = ("te_containing", "flanking", "genome_aln")


def _refuse_short_read_outdir(args: argparse.Namespace, stages: list[Stage]) -> None:
    """Refuse an ``--outdir`` that holds short-read results and no long-read run.

    The rerun cascade removes lr-export's ``results/`` files, which carry the
    short-read names; without this check a long-read run into a short-read
    sample's ``--outdir`` would delete that sample's short-read calls.
    """
    outdir = Path(args.outdir)
    lrdir = outdir / "longread"
    ours = any(os.path.lexists(p) for st in stages for p in st.outputs
               if p.parent == lrdir)  # fmt: skip
    if ours:
        return
    results = outdir / "results"
    found = sorted(results.glob(f"{args.target}.{args.te_name}.*"))
    found += [outdir / d for d in SHORT_READ_DIRS if (outdir / d).exists()]
    if found:
        raise FileExistsError(
            f"run-all --read-type {args.read_type}: {outdir} holds short-read "
            f"results ({found[0]}) and no long-read run; the long-read stages "
            "write the same results/ file names and would remove them. Use one "
            "--outdir per read type"
        )


def plan_stages(args: argparse.Namespace) -> list[Stage]:
    """The long-read stages of one sample, in order (``args`` from run-all).

    Each stage lists every file its command writes (with the ``.partial``
    files it writes through), so a rerun can remove exactly those.
    """
    outdir = Path(args.outdir)
    lrdir = outdir / "longread"
    results = outdir / "results"
    sample = args.name
    genome = str(args.genome_fasta)
    threads = str(args.threads)
    annotation = args.repeatmasker
    family_map = getattr(args, "family_map", None)
    min_depth = getattr(args, "min_depth", None)
    so = ["--sample", sample, "-o", str(lrdir)]

    def table(suffix: str) -> Path:
        return lrdir / f"{sample}.{suffix}"

    bam = getattr(args, "bam", None)
    if bam:
        source = ["--bam", str(bam)]
        aln = table("lr.cram" if str(bam).lower().endswith(".cram") else "lr.bam")
    else:
        reads = getattr(args, "reads", None) or [args.left]
        source = ["--reads", *map(str, reads)]
        aln = table("lr.bam")
    meta = lr._meta_path(aln)
    sigs, clusters = table("signatures.tsv.gz"), table("clusters.tsv.gz")
    hits, calls = table("te_hits.tsv.gz"), table("calls.tsv.gz")
    sites, genotypes = table("sites.tsv.gz"), table("genotypes.tsv.gz")
    fasta = table("te_insertions.fa")
    absence = table("ref_absence.tsv.gz")
    depth = [] if min_depth is None else ["--min-depth", str(min_depth)]
    fmap = ["--family-map", str(family_map)] if family_map else []
    ref_te = ["--ref-te-annotation", str(annotation), *fmap] if annotation else []
    stem = results / f"{args.target}.{args.te_name}"
    characterized = Path(f"{stem}.all_nonref_insert.characTErized.txt")
    exports = [Path(f"{stem}.all_nonref_insert{suffix}")
               for suffix in lr.EXPORT_SUFFIXES]  # fmt: skip
    exports.insert(-1, Path(f"{stem}.ref_absence.txt"))  # written with an annotation

    # lr-align: the alignment (aligned: align.align_reads' partial BAM and
    # index first; linked: the --bam symlink and its index link), then the
    # sidecar, written last, as the marker. Both modes and names are listed,
    # so switching between -1 and --bam leaves nothing behind.
    align_outputs = (
        *(lrdir / f"{sample}.lr.{kind}{index}"
          for kind in ("bam", "cram") for index in ("", ".bai", ".csi", ".crai")),
        table("lr.partial.bam"), table("lr.partial.bam.bai"),
        *_with_partial(meta),
    )  # fmt: skip
    stages = [
        Stage("lr-align", meta, align_outputs, lr._menu_lr_align, lr.cmd_lr_align,
              [*so, "--genome", genome, "--read-type", args.read_type,
               "--threads", threads, *source]),
        Stage("lr-signatures", sigs, _with_partial(sigs), lr._menu_lr_signatures,
              lr.cmd_lr_signatures,
              [*so, "--bam", str(aln), "--read-type", args.read_type,
               "--genome", genome]),
        Stage("lr-cluster", clusters, _with_partial(clusters), lr._menu_lr_cluster,
              lr.cmd_lr_cluster, [*so, "--signatures", str(sigs)]),
        Stage("lr-annotate", hits, _with_partial(hits), lr._menu_lr_annotate,
              lr.cmd_lr_annotate,
              [*so, "--signatures", str(sigs), "--te-library", str(args.te_library),
               "--threads", threads]),
        Stage("lr-call", calls, _with_partial(calls), lr._menu_lr_call,
              lr.cmd_lr_call,
              [*so, "--clusters", str(clusters), "--signatures", str(sigs),
               "--te-hits", str(hits), "--shared-read-window",
               str(args.shared_read_window)]),
        # sites.tsv.gz is written after te_insertions.fa: it marks completion
        Stage("lr-place", sites, _with_partial(fasta, sites), lr._menu_lr_place,
              lr.cmd_lr_place,
              [*so, "--calls", str(calls), "--clusters", str(clusters),
               "--signatures", str(sigs), "--genome", genome, "--te-library",
               str(args.te_library), "--consensus-engine", args.consensus_engine,
               "--threads", threads, *ref_te]),
        Stage("lr-genotype", genotypes, _with_partial(genotypes),
              lr._menu_lr_genotype, lr.cmd_lr_genotype,
              [*so, "--sites", str(sites), "--clusters", str(clusters),
               "--signatures", str(sigs), "--bam", str(aln), "--genome", genome,
               *depth]),
    ]  # fmt: skip
    if annotation:
        stages.append(
            Stage("lr-absence", absence, _with_partial(absence), lr._menu_lr_absence,
                  lr.cmd_lr_absence,
                  [*so, "--bam", str(aln), "--annotation", str(annotation), *fmap,
                   "--genome", genome, *depth])
        )  # fmt: skip
    # characTErized.txt is lr-export's last rename: it marks completion.
    # ref_absence.txt is listed even without an annotation, so a rerun
    # without one does not keep an earlier run's table.
    stages.append(
        Stage("lr-export", characterized,
              (*_with_partial(*exports),
               results / f".{args.target}.{args.te_name}.lr-export.partial"),
              lr._menu_lr_export, lr.cmd_lr_export,
              ["--sample", sample, "-o", str(results), "--genotypes", str(genotypes),
               "--target", args.target, "--te-name", args.te_name,
               "--genome", genome, *ref_te,
               *(["--ref-absence", str(absence)] if annotation else [])])
    )  # fmt: skip
    return stages


def run_long_read_sample(args: argparse.Namespace) -> int:
    """Run the long-read stages for one sample (``args`` from run-all)."""
    stages = plan_stages(args)
    bam = getattr(args, "bam", None)
    if bam:
        own = {os.path.abspath(p) for p in stages[0].outputs}
        if os.path.abspath(bam) in own:
            raise ValueError(
                f"run-all: --bam {bam} is lr-align's own output; give the "
                "original BAM/CRAM (lr-align links it there)"
            )
    _refuse_short_read_outdir(args, stages)
    force = bool(getattr(args, "force", False))
    log.info("run-all: long reads (%s) for %s into %s%s", args.read_type, args.name,
             args.outdir, " (--force: every stage reruns)" if force else "")  # fmt: skip
    run_stages(stages, getattr(args, "verbose", False), force=force)
    log.info("run-all: complete; results under %s", Path(args.outdir) / "results")
    return 0
