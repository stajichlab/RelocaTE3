"""Long-read subcommands: lr-align through lr-export.

Each stage reads the previous stage's file and writes one file into
``--outdir``, named after ``--sample``, and appends one row to
``<outdir>/timing.tsv``:

- ``lr-align``: reads (minimap2 | samtools sort) or an existing BAM/CRAM
  (checked, then symlinked) -> ``<sample>.lr.bam`` (+ index), or
  ``<sample>.lr.cram`` (+ ``.crai``) for a CRAM, plus the sidecar
  ``<sample>.lr.meta.tsv`` (``reference_id``, ``read_type``, ``genome``).
- ``lr-signatures``: BAM/CRAM -> ``<sample>.signatures.tsv.gz``. If the
  sidecar sits beside the BAM/CRAM (same name, last suffix replaced by
  ``.meta.tsv``), its reference id and read type must match the options.
- ``lr-cluster``: signatures -> ``<sample>.clusters.tsv.gz``.
- ``lr-annotate``: signatures + TE library (one minimap2 run) ->
  ``<sample>.te_hits.tsv.gz``.
- ``lr-call``: clusters + signatures + TE hits -> ``<sample>.calls.tsv.gz``.
  The three inputs must share read type and reference id, and every
  signature must have at least one TE-hit row.
- ``lr-place``: calls + clusters + signatures + genome + TE library ->
  ``<sample>.sites.tsv.gz`` (exact breakpoint, TSD and placement per call;
  the resolved consensus engine in the schema line) and
  ``<sample>.te_insertions.fa`` (the TE sequence of every site that has
  one). The three tables must share read type and reference id; both
  outputs and their ``.partial`` files are checked for before any work.
  The FASTA is written first and the table last (it marks completion); a
  failed table write removes the FASTA. Calls lr-call filtered are not
  placed (placement ``skipped``, one row each); only the clusters and
  signatures of passed calls are loaded. With ``--ref-te-annotation``,
  sites of clip-only calls inside a same-family annotated copy or within
  the merge window of its start or end get the filter ``ref_te_boundary``
  (place.py rule 19, applied before dedup so a flagged site never wins
  it; spanning calls are never flagged; a genuine clip-only insertion
  nested in a same-family reference copy is flagged too), and the
  annotation's name and sha256, the family map's sha256 (``none``
  without one) and ``--include-non-te`` go into the sites metadata
  (``ref_te_annotation``, ``ref_te_annotation_sha256``,
  ``ref_te_family_map_sha256``, ``ref_te_include_non_te`` ``yes``/``no``).
  It logs how many site families have a same-family copy and warns when
  none does while there are clip-only sites (a missing ``--family-map``).
- ``lr-genotype``: sites + clusters + signatures + BAM/CRAM ->
  ``<sample>.genotypes.tsv.gz`` (alt and ref reads, allele fraction with a
  Wilson interval, genotype class; the sites' consensus engine in the
  schema line). The three tables must share read type and reference id,
  and the BAM/CRAM's sidecar, if any, must match them. No calls file is
  read: the sites table holds each call's cluster ids. Sites lr-place
  skipped are not genotyped (class ``not_genotyped``, zero counts, one row
  each; no BAM fetch); only the clusters and signatures of the other sites
  are loaded.
- ``lr-export``: genotypes -> the short-read per-sample files, named as
  the short-read path names them, ``<target>.<te-name>.all_nonref_insert``
  + ``.txt``, ``.gff``, the ``write_insertion_tiers`` tiers
  (``.raw``/``.all``/``.high_conf`` ``.txt``/``.gff``) and
  ``.characTErized.txt``/``.gff``, for PASS sites only (formats:
  :mod:`RelocaTE3.longread.export`). With ``--ref-te-annotation`` the
  copies are written as a BED (``ref_te_copies.bed`` in the staging
  directory, or in a ``tempfile.mkdtemp`` directory when that path would
  match the short-read RepeatMasker hint (``repeatmasker``, ``rm`` or
  ``.out`` anywhere in the path, case-insensitive);
  refused if both match; removed afterwards) and passed to
  ``write_insertion_tiers``, so ``.all`` drops one-sided rows within 3 bp
  (effectively ~5 bp: boundaries are marked ±2 bp, then compared with
  distance 3; RelocaTE2 behaviour) of a copy boundary, of any family
  (RelocaTE2's rule, over every annotated row as RelocaTE2 reads the
  whole RepeatMasker ``.out``; ``--te-only`` skips the non-TE classes;
  ``--family-map`` is accepted for symmetry but this rule ignores family);
  without it ``.all`` equals ``.raw``. ``.gff`` is the tiers' headline set and must equal
  ``.all.gff``. ``--ref-absence`` (an ``lr-absence`` table with the
  genotypes' reference id; the read type is not checked) adds ``<target>.<te-name>.ref_absence.txt``,
  its homozygous and heterozygous copies. ``--target`` defaults to ``ALL`` and
  ``--te-name`` to ``repeat``, the short-read defaults (find-insertions,
  run-all, Nextflow ``params.target``/``params.te_name``); ``--sample`` is
  the strain column, not part of the names, so one sample per
  ``--outdir``. Every output and its ``.partial`` are checked for, and two
  PASS sites on one ``cohort`` site key (chromosome, start, end, strand,
  TE) are refused, before anything is written. The files are written into
  a staging directory ``.<target>.<te-name>.lr-export.partial`` in
  ``--outdir`` and then renamed into place, ``characTErized.txt`` last; a
  failure removes every file this run wrote.

Separate from the eight insertion stages:

- ``lr-absence``: BAM/CRAM + reference TE annotation ->
  ``<sample>.ref_absence.tsv.gz`` (annotated copies missing from the sample:
  reference deletions clustered, matched to copies at reciprocal overlap
  and genotyped; unmatched deletions as ``unannotated_deletion`` rows).
  Read type and reference id come from the sidecar when present (options,
  if given, must agree), else from ``--read-type``/``--reference-id``.
  Deletions over copies of non-TE RepeatMasker classes (Simple_repeat,
  Satellite, RNA classes, ...) are dropped unless ``--include-non-te``.
  Deletions matching no copy with fewer distinct reads than
  ``--min-unannotated-support`` (default: the read type's
  ``default_min_support``) are dropped before genotyping. The metadata
  records ``families`` (comma list or ``all``), ``family_map_sha256``
  (``none`` without one), ``include_non_te`` (``yes``/``no``) and
  ``unannotated_genotyped=no`` (L7: unannotated deletion rows are not
  genotyped; their counts are zeros, not measurements).
  The BAM/CRAM must have an index (``.bai``/``.csi``/``.crai``, found by
  :func:`~RelocaTE3.longread.align.find_index`), checked before the
  evidence pass.

The table outputs keep their input's read type and reference id.

``run-all``/``run-batch --read-type {ont,ont-hq,hifi,clr}`` run these
stages in order for one sample (:mod:`RelocaTE3.longread.run`).
Errors are raised as exceptions; :func:`RelocaTE3.cli.main` logs them and
exits 1. No stage overwrites an existing output.
"""

from __future__ import annotations

import argparse
import gzip
import logging
import os
import shutil
import tempfile
from collections import Counter
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import TypeVar

import pysam

from RelocaTE3.longread.absence import (
    MAX_DEL, MIN_DEL, MIN_OVERLAP, cluster_deletions, collect_deletions,
    genotype_absences, match_copies, merge_per_copy,
)  # fmt: skip
from RelocaTE3.longread.align import align_reads, check_alignment_input, find_index
from RelocaTE3.longread.annotate import TE_MINIMAP2_ARGS, annotate_signatures
from RelocaTE3.longread.call import (
    CallParams, SignatureFacts, SignatureTe, call_clusters, summarize_signature,
)  # fmt: skip
from RelocaTE3.longread.cluster import ClusterParams, cluster_signatures
from RelocaTE3.longread.consensus import ENGINES, resolve_engine
from RelocaTE3.longread.export import (
    CHARACTERIZED_GFF_HEADER, CHARACTERIZED_HEADER, REF_ABSENCE_HEADER,
    characterized_gff_lines, cohort_site_key, export_rows, ref_absence_lines,
)  # fmt: skip
from RelocaTE3.longread.genotype import (
    ERROR_RATE, MIN_DEPTH, MIN_MAPQ, REF_FLANK, SOMATIC_AF, check_params,
    genotype_sites,
)  # fmt: skip
from RelocaTE3.longread.model import (
    ABSENCE_GENOTYPES, GENOTYPES, NO_COPY, CallTier, FilterReason, Placement,
    Reference, ReadType, TeHit,
)  # fmt: skip
from RelocaTE3.longread.place import (
    place_calls, write_insert_fasta,
)  # fmt: skip
from RelocaTE3.longread.placements import iter_placements
from RelocaTE3.longread.reference import LinearFastaReferenceSpace
from RelocaTE3.longread.refte import (
    FORMATS, annotation_sha256, is_non_te, read_annotation, read_family_map,
    write_bed,
)  # fmt: skip
from RelocaTE3.longread.signatures import SignatureParams, collect_signatures
from RelocaTE3.longread.tables import (
    UNANNOTATED_GENOTYPED_KEY, read_calls, read_clusters, read_genotypes,
    read_ref_absences,
    read_signatures, read_sites, read_te_hits,
    write_calls, write_clusters, write_genotypes, write_ref_absences,
    write_signatures, write_sites, write_te_hits,
)  # fmt: skip
from RelocaTE3.longread.timing import StageCounts, stage_timer

log = logging.getLogger(__name__)

T = TypeVar("T")

READ_TYPES = [rt.value for rt in ReadType]


# --- helpers ----------------------------------------------------------------


def _require_file(path: Path, what: str) -> Path:
    if path.is_symlink() and not path.exists():
        raise FileNotFoundError(
            f"{what}: dangling symlink (target missing): {path} -> {os.readlink(path)}"
        )
    if not path.is_file():
        raise FileNotFoundError(f"{what} not found: {path}")
    return path


def _require_genome_for_cram(aln: Path, genome: str | Path | None) -> None:
    if aln.suffix.lower() == ".cram" and genome is None:
        raise ValueError(f"CRAM input needs --genome (the reference FASTA): {aln}")


def _refuse_existing(*paths: Path) -> None:
    """Raise if any path exists; a dangling symlink counts as existing."""
    for path in paths:
        if os.path.lexists(path):
            raise FileExistsError(f"refusing to overwrite {path}")


def _counted(items: Iterable[T], counts: StageCounts) -> Iterator[T]:
    """Yield ``items``, adding one to ``counts.records_in`` per item."""
    for item in items:
        counts.records_in += 1
        yield item


def _read_type_of(meta: dict[str, str], path: Path) -> ReadType:
    """The read type recorded in a table's schema line."""
    try:
        return ReadType(meta["read_type"])
    except ValueError:
        raise ValueError(
            f"{path}: unknown read_type {meta['read_type']!r} "
            f"(expected one of {', '.join(READ_TYPES)})"
        ) from None


def _mapped_records(aln: Path, genome: Path) -> int:
    """Mapped-record count from the index, or 0 if the index has none."""
    try:
        with pysam.AlignmentFile(str(aln), reference_filename=str(genome)) as fh:
            return int(fh.mapped)
    except (ValueError, OSError) as err:  # e.g. a CRAM index holds no counts
        log.debug("no mapped-record count for %s: %s", aln, err)
        return 0


# --- reference-id sidecar ----------------------------------------------------

_META_KEYS = ("reference_id", "read_type", "genome")


def _meta_path(alignment: Path) -> Path:
    """Sidecar of an alignment: ``x.lr.bam`` / ``x.lr.cram`` -> ``x.lr.meta.tsv``."""
    return alignment.with_suffix(".meta.tsv")


def _meta_values(reference_id: str, read_type: ReadType,
                 genome: Path) -> dict[str, str]:  # fmt: skip
    """Sidecar values, checked to hold no tab or newline."""
    values = {"reference_id": reference_id, "read_type": read_type.value,
              "genome": str(genome.resolve())}  # fmt: skip
    for key, value in values.items():
        if any(c in value for c in "\t\n\r"):
            raise ValueError(f"sidecar {key} contains a tab or newline: {value!r}")
    return values


def _write_meta(path: Path, values: dict[str, str]) -> None:
    """Write checked sidecar values via ``<path>.partial`` and a rename."""
    partial = Path(f"{path}.partial")
    try:
        with partial.open("w") as fh:
            fh.write("key\tvalue\n")
            for key in _META_KEYS:
                fh.write(f"{key}\t{values[key]}\n")
        partial.replace(path)
    except BaseException:
        partial.unlink(missing_ok=True)
        raise
    log.info("wrote %s", path)


def _read_meta(path: Path) -> dict[str, str]:
    """Read a sidecar into a dict; the header must be ``key<TAB>value``."""
    with path.open() as fh:
        lines = fh.read().splitlines()
    if not lines or lines[0] != "key\tvalue":
        raise ValueError(f"{path}: not a long-read sidecar (header 'key\\tvalue')")
    meta: dict[str, str] = {}
    for n, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) != 2:
            raise ValueError(f"{path}:{n}: expected 2 fields, got {len(fields)}")
        if fields[0] in meta:
            raise ValueError(f"{path}:{n}: duplicate key {fields[0]!r}")
        meta[fields[0]] = fields[1]
    return meta


def _check_meta(alignment: Path, reference_id: str, read_type: ReadType,
                source: str = "--reference-id") -> None:  # fmt: skip
    """Compare the alignment's sidecar, if any, with the given values.

    ``source`` names where ``reference_id`` and ``read_type`` came from, for
    the messages: the default means the ``--reference-id`` and
    ``--read-type`` options; lr-genotype passes its sites file path.
    """

    def given(key: str, value: object) -> str:
        if source == "--reference-id":
            option = "--reference-id" if key == "reference_id" else "--read-type"
            return f"{option} {value!r}"
        return f"{key} {value!r} from {source}"

    path = _meta_path(alignment)
    if not os.path.lexists(path):  # a dangling link or directory fails in _read_meta
        log.info("no sidecar %s (a user BAM/CRAM); %s and %s are not checked",
                 path, given("reference_id", reference_id),
                 given("read_type", read_type.value))  # fmt: skip
        return
    meta = _read_meta(path)
    for key, value in (("reference_id", reference_id),
                       ("read_type", read_type.value)):  # fmt: skip
        if key not in meta:
            raise ValueError(f"{path}: sidecar has no {key}")
        if meta[key] != value:
            raise ValueError(f"{given(key, value)} differs from {key} "
                             f"{meta[key]!r} recorded by lr-align in {path}")  # fmt: skip
    log.info("sidecar %s matches (reference_id %s, read_type %s)", path,
             reference_id, read_type)  # fmt: skip


# --- lr-align ---------------------------------------------------------------


def _link_alignment(bam: Path, genome: Path, reference_id: str, outdir: Path,
                    sample: str) -> Path:  # fmt: skip
    """Check a user BAM/CRAM and symlink it and its index into ``outdir``."""
    is_cram = bam.suffix.lower() == ".cram"
    space = LinearFastaReferenceSpace(Reference(reference_id, str(genome)))
    check_alignment_input(bam, space, reference_fasta=genome if is_cram else None)
    index = find_index(bam)
    if index is None:  # check_alignment_input already requires one
        raise ValueError(f"{bam} has no index")
    suffix = index.suffix
    link = outdir / f"{sample}.lr.{'cram' if is_cram else 'bam'}"
    link_index = Path(str(link) + suffix)
    _refuse_existing(link, link_index, _meta_path(link))
    link.symlink_to(bam.resolve())
    try:
        link_index.symlink_to(index.resolve())
    except BaseException:
        link.unlink()
        raise
    log.info("linked %s -> %s (index %s)", link, bam.resolve(), link_index)
    return link


def cmd_lr_align(args: argparse.Namespace) -> int:
    """Align long reads, or check and link an existing alignment."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    genome = Path(args.genome)
    read_type = ReadType(args.read_type)
    with stage_timer(outdir, "lr-align", args.sample) as counts:
        meta_values = _meta_values(args.reference_id, read_type, genome)
        _require_file(genome, "genome FASTA")
        if args.bam is not None:
            bam = _require_file(Path(args.bam), "alignment file")
            _require_genome_for_cram(bam, genome)
            _check_meta(bam, args.reference_id, read_type)
            counts.records_in = _mapped_records(bam, genome)
            out = _link_alignment(bam, genome, args.reference_id, outdir, args.sample)
        else:
            reads = [_require_file(Path(r), "read file") for r in args.reads]
            out = outdir / f"{args.sample}.lr.bam"
            _refuse_existing(out, Path(f"{out}.bai"), _meta_path(out))
            log.info("aligning %d read file(s) as %s with %d thread(s)",
                     len(reads), read_type, args.threads)  # fmt: skip
            align_reads(genome, reads, read_type, out, args.threads)
        counts.records_out = _mapped_records(out, genome)
        _write_meta(_meta_path(out), meta_values)
    log.info("lr-align wrote %s (%d mapped records)", out, counts.records_out)
    return 0


# --- lr-signatures ----------------------------------------------------------


def cmd_lr_signatures(args: argparse.Namespace) -> int:
    """Extract insertion signatures from a long-read alignment."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{args.sample}.signatures.tsv.gz"
    read_type = ReadType(args.read_type)
    params = SignatureParams(
        min_ins_len=args.min_ins_len, ins_merge_dist=args.ins_merge_dist,
        min_clip_len=args.min_clip_len, split_max_ref_gap=args.split_max_ref_gap,
    )  # fmt: skip
    placement_stats: dict[str, int] = {}
    signature_stats: dict[str, int] = {}
    with stage_timer(outdir, "lr-signatures", args.sample) as counts:
        bam = _require_file(Path(args.bam), "alignment file")
        _require_genome_for_cram(bam, args.genome)
        if args.genome is not None:
            _require_file(Path(args.genome), "genome FASTA")
        _check_meta(bam, args.reference_id, read_type)
        _refuse_existing(out)
        log.info("signature parameters: min_mapq=%d %s", args.min_mapq, params)
        placements = iter_placements(
            bam, args.reference_id, min_mapq=args.min_mapq, stats=placement_stats,
            reference_fasta=args.genome,
        )  # fmt: skip
        signatures = collect_signatures(
            _counted(placements, counts), params, signature_stats
        )
        counts.records_out = write_signatures(
            out, signatures, read_type=read_type, reference_id=args.reference_id
        )
    log.info("placement stats: %s", placement_stats)
    log.info("signature stats: %s", signature_stats)
    if signature_stats.get("duplicate_signatures"):
        log.info("lr-signatures dropped %d duplicate signatures (same read, kind, "
                 "read interval and locus from overlapping alignments)",
                 signature_stats["duplicate_signatures"])  # fmt: skip
    log.info("lr-signatures wrote %s (%d signatures from %d placements)",
             out, counts.records_out, counts.records_in)  # fmt: skip
    return 0


# --- lr-cluster -------------------------------------------------------------


def cmd_lr_cluster(args: argparse.Namespace) -> int:
    """Cluster insertion signatures into candidate sites."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{args.sample}.clusters.tsv.gz"
    with stage_timer(outdir, "lr-cluster", args.sample) as counts:
        sig_path = _require_file(Path(args.signatures), "signatures file")
        _refuse_existing(out)
        meta, signatures = read_signatures(sig_path)
        read_type = _read_type_of(meta, sig_path)
        window = args.cluster_window
        if window is None:
            window = read_type.default_cluster_window
            log.info("cluster window %d bp (default for %s)", window, read_type)
        else:
            log.info("cluster window %d bp (--cluster-window)", window)
        if window < 1:
            raise ValueError(f"--cluster-window must be at least 1, got {window}")
        params = ClusterParams(window=window, length_tolerance=args.length_tolerance)
        clusters = cluster_signatures(_counted(signatures, counts), params)
        counts.records_out = write_clusters(
            out, clusters, read_type=read_type, reference_id=meta["reference_id"]
        )
    log.info("lr-cluster wrote %s (%d clusters from %d signatures)",
             out, counts.records_out, counts.records_in)  # fmt: skip
    return 0


# --- lr-annotate ------------------------------------------------------------


def _require_fasta(path: Path) -> None:
    """Raise unless the first non-blank line of ``path`` starts with ``>``."""
    with path.open(errors="replace") as fh:
        for line in fh:
            if line.strip():
                if line.startswith(">"):
                    return
                raise ValueError(f"TE library is not FASTA (first line does not "
                                 f"start with '>'): {path}")  # fmt: skip
    raise ValueError(f"TE library is empty (no FASTA record): {path}")


def cmd_lr_annotate(args: argparse.Namespace) -> int:
    """Align every signature's sequence to the TE library."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{args.sample}.te_hits.tsv.gz"
    stats: dict[str, int] = {}
    with stage_timer(outdir, "lr-annotate", args.sample) as counts:
        sig_path = _require_file(Path(args.signatures), "signatures file")
        library = _require_file(Path(args.te_library), "TE library FASTA")
        _require_fasta(library)
        _refuse_existing(out)
        meta, signatures = read_signatures(sig_path)
        read_type = _read_type_of(meta, sig_path)
        log.info("TE minimap2 flags: %s -t %d", " ".join(TE_MINIMAP2_ARGS),
                 args.threads)  # fmt: skip
        hits = annotate_signatures(
            _counted(signatures, counts), library, threads=args.threads,
            workdir=outdir, stats=stats,
        )  # fmt: skip
        counts.records_out = write_te_hits(
            out, hits, read_type=read_type, reference_id=meta["reference_id"]
        )
    log.info("annotation stats: %s", stats)
    if stats.get("queries", 0) > 0 and stats.get("with_hit", 0) == 0:
        log.warning("no signature hit the TE library %s (%d queries); check the "
                    "library", library, stats["queries"])  # fmt: skip
    log.info("lr-annotate wrote %s (%d hit rows for %d signatures)",
             out, counts.records_out, counts.records_in)  # fmt: skip
    return 0


# --- lr-call ----------------------------------------------------------------


def _check_same_origin(tables: list[tuple[Path, dict[str, str]]]) -> None:
    """Raise unless every table has the first one's read type and reference id."""
    first_path, first = tables[0]
    for path, meta in tables[1:]:
        for key in ("read_type", "reference_id"):
            if meta[key] != first[key]:
                raise ValueError(f"{key} differs between inputs: {first[key]!r} "
                                 f"in {first_path}, {meta[key]!r} in {path}")  # fmt: skip


def _summaries(hits: Iterable[TeHit], facts: dict[str, SignatureFacts],
               min_identity: float, path: Path) -> dict[str, SignatureTe]:  # fmt: skip
    """Group hits by signature id and summarize each signature."""
    by_sig: dict[str, list[TeHit]] = {}
    for hit in hits:
        if hit.signature_id not in facts:
            raise ValueError(f"{path}: hit for unknown signature "
                             f"{hit.signature_id!r}")  # fmt: skip
        by_sig.setdefault(hit.signature_id, []).append(hit)
    missing = [sid for sid in facts if sid not in by_sig]
    if missing:
        shown = ", ".join(repr(sid) for sid in missing[:5])
        raise ValueError(f"{len(missing)} signature(s) not annotated in {path} "
                         f"(no TE-hit row): {shown}")  # fmt: skip
    return {sid: summarize_signature(h, min_identity) for sid, h in by_sig.items()}


def cmd_lr_call(args: argparse.Namespace) -> int:
    """Call TE insertion sites from clusters, signatures and TE hits."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{args.sample}.calls.tsv.gz"
    with stage_timer(outdir, "lr-call", args.sample) as counts:
        clu_path = _require_file(Path(args.clusters), "clusters file")
        sig_path = _require_file(Path(args.signatures), "signatures file")
        hit_path = _require_file(Path(args.te_hits), "TE hits file")
        _refuse_existing(out)
        clu_meta, clusters = read_clusters(clu_path)
        sig_meta, signatures = read_signatures(sig_path)
        hit_meta, hits = read_te_hits(hit_path)
        _check_same_origin([(sig_path, sig_meta), (clu_path, clu_meta),
                            (hit_path, hit_meta)])  # fmt: skip
        read_type = _read_type_of(sig_meta, sig_path)
        params = CallParams(
            min_support=(read_type.default_min_support if args.min_support is None
                         else args.min_support),
            min_te_identity=(read_type.default_min_te_identity
                             if args.min_te_identity is None
                             else args.min_te_identity),
            merge_window=(read_type.default_cluster_window
                          if args.merge_window is None else args.merge_window),
            min_te_reads_fraction=args.min_te_reads_fraction,
            min_family_fraction=args.min_family_fraction,
            min_te_coverage=args.min_te_coverage,
            shared_read_window=args.shared_read_window,
        )  # fmt: skip
        log.info("call parameters (%s): %s", read_type, params)
        facts = {s.signature_id: SignatureFacts.of(s) for s in signatures}
        te = _summaries(hits, facts, params.min_te_identity, hit_path)
        calls = call_clusters(_counted(clusters, counts), facts, te, params)
        counts.records_out = write_calls(
            out, calls, read_type=read_type, reference_id=sig_meta["reference_id"]
        )
    n_shared = sum(FilterReason.SHARED_READS in c.filters for c in calls)
    log.info("shared_reads: %d calls filtered (window %d bp)", n_shared,
             params.shared_read_window)  # fmt: skip
    by_tier = Counter((str(c.tier), "PASS" if c.passed else "filtered") for c in calls)
    log.info("calls by tier: %s",
             ", ".join(f"{t} {p} {n}" for (t, p), n in sorted(by_tier.items())))  # fmt: skip
    log.info("lr-call wrote %s (%d calls from %d clusters, %d signatures)",
             out, counts.records_out, counts.records_in, len(facts))  # fmt: skip
    return 0


# --- lr-place ---------------------------------------------------------------


def _check_ref_te_options(args: argparse.Namespace) -> None:
    """Refuse annotation options given without ``--ref-te-annotation``."""
    if args.ref_te_annotation is not None:
        return
    given = [opt for opt, value in (
        ("--ref-te-annotation-format", args.ref_te_annotation_format),
        ("--family-map", args.family_map),
        ("--include-non-te", getattr(args, "include_non_te", False) or None),
        ("--te-only", getattr(args, "te_only", False) or None),
    ) if value is not None]  # fmt: skip
    if given:
        raise ValueError(f"{', '.join(given)} need --ref-te-annotation")


def _read_ref_te(annotation: Path, args: argparse.Namespace, *,
                 include_non_te: bool) -> tuple[list, dict[str, str]]:  # fmt: skip
    """Read the reference TE copies; return them and the sites metadata."""
    family_map = None
    map_sha = "none"
    if args.family_map is not None:
        map_path = _require_file(Path(args.family_map), "family map")
        family_map = read_family_map(map_path)
        map_sha = annotation_sha256(map_path)
    ann_stats: dict[str, int] = {}
    copies = read_annotation(annotation, fmt=args.ref_te_annotation_format,
                             family_map=family_map,
                             include_non_te=include_non_te,
                             stats=ann_stats)  # fmt: skip
    sha = annotation_sha256(annotation)
    log.info("%d annotated copies in %s (sha256 %s)", len(copies), annotation,
             sha)  # fmt: skip
    _log_non_te(ann_stats["non_te_skipped"], include_non_te)
    return copies, {"ref_te_annotation": annotation.name,
                    "ref_te_annotation_sha256": sha,
                    "ref_te_family_map_sha256": map_sha,
                    "ref_te_include_non_te": "yes" if include_non_te else "no"}  # fmt: skip


def _log_family_overlap(sites: Iterable, copies: Iterable) -> None:
    """Log how many site families have a same-family annotated copy.

    A site's family is the first of its ``families``, else its call
    family. Warns when none does while there are clip-only (non-spanning)
    sites, which ``ref_te_boundary`` could then never flag: the annotation
    and the TE library usually name families differently.
    """
    sites = list(sites)
    annotated = {c.family for c in copies}
    families = {s.families[0] if s.families else s.call.family for s in sites}
    matched = len(families & annotated)
    log.info("ref_te_annotation: %d of %d site families have a same-family "
             "annotated copy", matched, len(families))  # fmt: skip
    if matched == 0 and any(s.call.tier is not CallTier.SPANNING for s in sites):
        log.warning("no site family matches an annotation family; did you "
                    "pass --family-map?")  # fmt: skip


def cmd_lr_place(args: argparse.Namespace) -> int:
    """Place calls at exact breakpoints with TSDs; write sites and TE FASTA."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{args.sample}.sites.tsv.gz"
    fasta = outdir / f"{args.sample}.te_insertions.fa"
    stats: dict[str, int] = {}
    with stage_timer(outdir, "lr-place", args.sample) as counts:
        _check_ref_te_options(args)
        call_path = _require_file(Path(args.calls), "calls file")
        clu_path = _require_file(Path(args.clusters), "clusters file")
        sig_path = _require_file(Path(args.signatures), "signatures file")
        genome = _require_file(Path(args.genome), "genome FASTA")
        library = _require_file(Path(args.te_library), "TE library FASTA")
        annotation = None
        if args.ref_te_annotation is not None:
            annotation = _require_file(Path(args.ref_te_annotation),
                                       "reference TE annotation")  # fmt: skip
        _refuse_existing(out, fasta, Path(f"{out}.partial"),
                         Path(f"{fasta}.partial"))  # fmt: skip
        copies, ref_meta = None, {}
        if annotation is not None:
            copies, ref_meta = _read_ref_te(
                annotation, args, include_non_te=args.include_non_te)  # fmt: skip
        call_meta, call_iter = read_calls(call_path)
        clu_meta, cluster_iter = read_clusters(clu_path)
        sig_meta, signature_iter = read_signatures(sig_path)
        _check_same_origin([(call_path, call_meta), (clu_path, clu_meta),
                            (sig_path, sig_meta)])  # fmt: skip
        calls = list(_counted(call_iter, counts))
        # Only calls lr-call passed are placed (the rest are skipped): keep
        # only their clusters, and only those clusters' signatures.
        n_place = sum(c.passed for c in calls)
        log.info("lr-place: %d calls to place, %d skipped (filtered by lr-call)",
                 n_place, len(calls) - n_place)  # fmt: skip
        wanted = {cid for c in calls if c.passed for cid in c.cluster_ids}
        clusters = {c.cluster_id: c for c in cluster_iter if c.cluster_id in wanted}
        wanted_sigs = {sid for c in clusters.values() for sid in c.signature_ids}
        signatures = {s.signature_id: s for s in signature_iter
                      if s.signature_id in wanted_sigs}  # fmt: skip
        read_type = _read_type_of(call_meta, call_path)
        window = args.merge_window
        if window is None:
            window = read_type.default_cluster_window
            log.info("merge window %d bp (default for %s)", window, read_type)
        else:
            log.info("merge window %d bp (--merge-window)", window)
        engine = resolve_engine(args.consensus_engine)
        log.info("consensus engine: %s (requested %s)", engine,
                 args.consensus_engine)  # fmt: skip
        sites = place_calls(
            calls, clusters, signatures, genome, library,
            engine=engine, threads=args.threads, workdir=outdir,
            merge_window=window, stats=stats, ref_copies=copies,
        )  # fmt: skip
        if copies is not None:
            _log_family_overlap(sites, copies)
            n_flag = sum(FilterReason.REF_TE_BOUNDARY in s.call.filters for s in sites)
            log.info("ref_te_boundary: %d of %d sites flagged (%d annotated "
                     "copies, window %d bp)", n_flag, len(sites), len(copies),
                     window)  # fmt: skip
        # The FASTA first, the table last: the table marks completion.
        n_fasta = write_insert_fasta(fasta, sites)
        try:
            counts.records_out = write_sites(
                out, sites, read_type=read_type,
                reference_id=call_meta["reference_id"], consensus_engine=engine,
                extra_meta=ref_meta,
            )  # fmt: skip
        except BaseException:
            fasta.unlink(missing_ok=True)
            raise
    by_placement = Counter((str(s.placement), "PASS" if s.call.passed else "filtered")
                           for s in sites)  # fmt: skip
    log.info("placement stats: %s", stats)
    log.info("sites by placement: %s",
             ", ".join(f"{p} {f} {n}" for (p, f), n in sorted(by_placement.items())))  # fmt: skip
    log.info("lr-place wrote %s (%d sites from %d calls) and %s (%d sequences)",
             out, counts.records_out, counts.records_in, fasta, n_fasta)  # fmt: skip
    return 0


# --- lr-genotype ------------------------------------------------------------


def cmd_lr_genotype(args: argparse.Namespace) -> int:
    """Genotype sites: alt and ref reads, allele fraction and class."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{args.sample}.genotypes.tsv.gz"
    stats: dict[str, int] = {}
    with stage_timer(outdir, "lr-genotype", args.sample) as counts:
        check_params(error_rate=args.error_rate, somatic_af=args.somatic_af,
                     min_depth=args.min_depth, min_mapq=args.min_mapq)  # fmt: skip
        site_path = _require_file(Path(args.sites), "sites file")
        clu_path = _require_file(Path(args.clusters), "clusters file")
        sig_path = _require_file(Path(args.signatures), "signatures file")
        bam = _require_file(Path(args.bam), "alignment file")
        _require_genome_for_cram(bam, args.genome)
        if args.genome is not None:
            _require_file(Path(args.genome), "genome FASTA")
        _refuse_existing(out, Path(f"{out}.partial"))
        site_meta, site_iter = read_sites(site_path)
        clu_meta, cluster_iter = read_clusters(clu_path)
        sig_meta, signature_iter = read_signatures(sig_path)
        _check_same_origin([(site_path, site_meta), (clu_path, clu_meta),
                            (sig_path, sig_meta)])  # fmt: skip
        read_type = _read_type_of(site_meta, site_path)
        _check_meta(bam, site_meta["reference_id"], read_type, source=str(site_path))
        log.info("genotype parameters: min_mapq=%d error_rate=%g somatic_af=%g "
                 "min_depth=%d", args.min_mapq, args.error_rate,
                 args.somatic_af, args.min_depth)  # fmt: skip
        sites = list(_counted(site_iter, counts))
        # Sites lr-place skipped are not genotyped (class not_genotyped).
        # Keep only what the others need: their clusters, and a read id (not
        # the whole signature, with its sequences) per member signature.
        todo = [s for s in sites if s.placement != Placement.SKIPPED]
        log.info("lr-genotype: %d sites to genotype, %d skipped (not placed)",
                 len(todo), len(sites) - len(todo))  # fmt: skip
        wanted = {cid for s in todo for cid in s.call.cluster_ids}
        clusters = {c.cluster_id: c for c in cluster_iter if c.cluster_id in wanted}
        wanted_sigs = {sid for c in clusters.values() for sid in c.signature_ids}
        signature_reads = {s.signature_id: s.read_id for s in signature_iter
                           if s.signature_id in wanted_sigs}  # fmt: skip
        genotypes = genotype_sites(
            sites, clusters, signature_reads, bam, reference_fasta=args.genome,
            min_mapq=args.min_mapq, error_rate=args.error_rate,
            somatic_af=args.somatic_af, min_depth=args.min_depth, stats=stats,
        )  # fmt: skip
        counts.records_out = write_genotypes(
            out, genotypes, read_type=read_type,
            reference_id=site_meta["reference_id"],
            consensus_engine=site_meta["consensus_engine"],
        )  # fmt: skip
    log.info("genotype stats: %s", stats)
    log.info("genotypes by class: %s",
             ", ".join(f"{c} {stats[c]}" for c in GENOTYPES if stats.get(c)))  # fmt: skip
    log.info("lr-genotype wrote %s (%d genotypes from %d sites)",
             out, counts.records_out, counts.records_in)  # fmt: skip
    return 0


# --- lr-export --------------------------------------------------------------

#: The short-read ``--te-name`` default (cli.py find-insertions/run-all,
#: nextflow.config ``te_name``); it names the files, never a row's TE.
EXPORT_TE_NAME = "repeat"
#: The short-read ``--target`` default (cli.py find-insertions/run-all/
#: sample-stats, nextflow.config ``target``); it names the files only.
EXPORT_TARGET = "ALL"
#: Suffixes after ``<target>.<te>.all_nonref_insert``, in rename order: the
#: table and its tier files (names from insertions.write_insertion_tiers),
#: then characTErized, whose ``.txt`` (the cohort input) goes last.
EXPORT_SUFFIXES = (
    ".txt", ".gff", ".raw.txt", ".raw.gff", ".all.txt", ".all.gff",
    ".high_conf.txt", ".high_conf.gff",
    ".characTErized.gff", ".characTErized.txt",
)  # fmt: skip


def _sequence_order(path: Path) -> list[str]:
    """Sequence names in reference order from a FASTA (or its ``.fai``) or a FAI."""
    fai = path if path.name.endswith(".fai") else Path(f"{path}.fai")
    if fai.is_file():
        with fai.open() as fh:
            return [line.split("\t", 1)[0] for line in fh if line.strip()]
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        return [line[1:].split(maxsplit=1)[0] for line in fh
                if line.startswith(">") and line[1:].strip()]  # fmt: skip


def _check_site_keys(genotypes: list, te_name: str) -> None:
    """Refuse two PASS sites on one cohort site key (cohort would fail later)."""
    seen: dict[tuple, str] = {}
    for gt in genotypes:
        if not gt.site.call.passed:
            continue
        key = cohort_site_key(gt, te_name)
        if key in seen:
            chrom, start, end, strand, te = key
            raise ValueError(
                f"sites {seen[key]} and {gt.site.site_id} share the cohort site "
                f"key {chrom}:{start}..{end} strand {strand} TE {te}; cohort "
                "needs one row per site key and sample")  # fmt: skip
        seen[key] = gt.site.site_id


def _write_lines(path: Path, lines: list[str], header: str | None = None) -> None:
    with path.open("w") as fh:
        if header is not None:
            fh.write(header + "\n")
        fh.writelines(line + "\n" for line in lines)


#: Name of the reference TE BED lr-export writes for write_insertion_tiers;
#: it must not match the short-read RepeatMasker hint (see _tier_bed_path).
TIER_BED = "ref_te_copies.bed"


def _tier_bed_path(staging: Path) -> tuple[Path, Path | None]:
    """Where to write the BED for ``write_insertion_tiers``.

    The short-read loader (``reference_te.ReferenceTEAnnotator
    .load_existing_te``) reads any path containing ``repeatmasker``, ``rm``
    or ``.out`` (case-insensitive, anywhere in the path) as RepeatMasker, which finds no
    copy in a BED. The BED goes into ``staging`` unless that path matches;
    then into a fresh ``tempfile.mkdtemp(prefix="lrbed_")`` directory.

    Returns:
        The BED path and the temporary directory to remove (None when the
        BED is in ``staging``).

    Raises:
        ValueError: If the temporary path matches too (the temporary
            directory is removed first).
    """
    from RelocaTE3.reference_te import _RM_HINT

    bed = staging / TIER_BED
    if not _RM_HINT.search(str(bed)):
        return bed, None
    tmp = Path(tempfile.mkdtemp(prefix="lrbed_"))
    bed = tmp / TIER_BED
    if _RM_HINT.search(str(bed)):
        shutil.rmtree(tmp, ignore_errors=True)
        raise ValueError(
            f"the reference TE BED path {staging / TIER_BED} and the "
            f"temporary path {bed} both match {_RM_HINT.pattern!r}, so the "
            "short-read tier code would read the BED as RepeatMasker; use an "
            "--outdir (or TMPDIR) whose path has no 'rm' or '.out'")  # fmt: skip
    log.info("reference TE BED in %s (the output path matches %r)", tmp,
             _RM_HINT.pattern)  # fmt: skip
    return bed, tmp


def _ref_absence_report(path: Path, genotype_ref: str, gpath: Path,
                        order: list[str] | None) -> list[str]:  # fmt: skip
    """Report lines of an lr-absence table whose reference matches."""
    meta, rows = read_ref_absences(path)
    if meta["reference_id"] != genotype_ref:
        raise ValueError(
            f"reference_id differs between inputs: {path} has "
            f"{meta['reference_id']!r}, {gpath} has {genotype_ref!r}")  # fmt: skip
    return ref_absence_lines(rows, sequence_order=order)


def cmd_lr_export(args: argparse.Namespace) -> int:
    """Write the short-read per-sample files for the PASS genotyped sites."""
    # Function-local: insertions imports the short-read stack, needed only here.
    from RelocaTE3.insertions import write_insertion_tiers

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    # The short-read names (cli.py run-all/run-batch, insertions.py); the
    # sample is the strain column only.
    stem = f"{args.target}.{args.te_name}.all_nonref_insert"
    finals = [outdir / f"{stem}{suffix}" for suffix in EXPORT_SUFFIXES]
    absence_out = None
    if args.ref_absence is not None:
        # Before characTErized.txt, which goes last.
        absence_out = outdir / f"{args.target}.{args.te_name}.ref_absence.txt"
        finals.insert(-1, absence_out)
    staging = outdir / f".{args.target}.{args.te_name}.lr-export.partial"
    with stage_timer(outdir, "lr-export", args.sample) as counts:
        _check_ref_te_options(args)
        gpath = _require_file(Path(args.genotypes), "genotypes file")
        annotation = absence_in = None
        if args.ref_te_annotation is not None:
            annotation = _require_file(Path(args.ref_te_annotation),
                                       "reference TE annotation")  # fmt: skip
        if args.ref_absence is not None:
            absence_in = _require_file(Path(args.ref_absence),
                                       "reference absence file")  # fmt: skip
        order = None
        if args.genome is not None:
            order = _sequence_order(_require_file(Path(args.genome), "genome"))
        try:
            _refuse_existing(staging, *finals,
                             *(Path(f"{p}.partial") for p in finals))  # fmt: skip
        except FileExistsError as exc:
            raise FileExistsError(
                f"{exc}; lr-export file names do not include the sample; use "
                "one --outdir per sample") from exc  # fmt: skip
        copies = None
        if annotation is not None:
            # RelocaTE2 parity: its existingTE comes from the whole
            # RepeatMasker .out, so every annotated row counts unless
            # --te-only.
            copies, _ = _read_ref_te(annotation, args,
                                     include_non_te=not args.te_only)  # fmt: skip
        gmeta, genotype_iter = read_genotypes(gpath)
        genotypes = list(_counted(genotype_iter, counts))
        absence_lines = None
        if absence_in is not None:
            absence_lines = _ref_absence_report(absence_in, gmeta["reference_id"],
                                                gpath, order)  # fmt: skip
        _check_site_keys(genotypes, args.te_name)
        nonref, characterized = export_rows(genotypes, args.sample, args.te_name,
                                            sequence_order=order)  # fmt: skip
        renamed: list[Path] = []
        bed_tmp: Path | None = None
        staging.mkdir()
        try:
            table = staging / f"{stem}.txt"
            _write_lines(table, nonref)
            bed = None
            if copies is not None:
                bed, bed_tmp = _tier_bed_path(staging)
                write_bed(copies, bed)
            # The tiers write every GFF, <stem>.gff as the headline set. No
            # PASS row has a low-confidence class in its TSD column, so the
            # headline must be the .all set (.raw without an annotation).
            tiers = write_insertion_tiers(table, args.sample, reference_ins=bed)
            if bed is not None:
                bed.unlink()
                n_raw = len(_read_lines(staging / f"{stem}.raw.txt"))
                n_all = len(_read_lines(staging / f"{stem}.all.txt"))
                log.info(".all tier: %d of %d rows dropped by the reference TE "
                         "boundary rule (one-sided, within 3 bp of a copy "
                         "boundary, effectively ~5 bp; %d copies)", n_raw - n_all, n_raw,
                         len(copies))  # fmt: skip
            if tiers["final"].read_bytes() != tiers["all"].read_bytes():
                raise RuntimeError(f"headline GFF {stem}.gff differs from "
                                   f"{stem}.all.gff")  # fmt: skip
            _write_lines(staging / f"{stem}.characTErized.gff",
                         characterized_gff_lines(characterized),
                         CHARACTERIZED_GFF_HEADER)  # fmt: skip
            if absence_out is not None:
                assert absence_lines is not None
                _write_lines(staging / absence_out.name, absence_lines,
                             REF_ABSENCE_HEADER)  # fmt: skip
            _write_lines(staging / f"{stem}.characTErized.txt", characterized,
                         CHARACTERIZED_HEADER)  # fmt: skip
            unexpected = {p.name for p in staging.iterdir()} - {p.name for p in finals}
            if unexpected:
                raise RuntimeError(f"unexpected export files: {sorted(unexpected)}")
            for final in finals:
                os.replace(staging / final.name, final)
                renamed.append(final)
        except BaseException:
            for path in renamed:
                path.unlink(missing_ok=True)
            raise
        finally:
            shutil.rmtree(staging, ignore_errors=True)
            if bed_tmp is not None:
                shutil.rmtree(bed_tmp, ignore_errors=True)
        counts.records_out = len(characterized)
    by_class = Counter(g.genotype for g in genotypes if g.site.call.passed)
    log.info("exported by genotype: %s",
             ", ".join(f"{c} {by_class[c]}" for c in GENOTYPES if by_class.get(c)))  # fmt: skip
    if absence_out is not None:
        assert absence_lines is not None
        log.info("lr-export wrote %s (%d homozygous/heterozygous reference "
                 "absences)", absence_out, len(absence_lines))  # fmt: skip
    log.info("lr-export wrote %s.* in %s (%d PASS sites of %d genotypes)",
             stem, outdir, counts.records_out, counts.records_in)  # fmt: skip
    return 0


def _read_lines(path: Path) -> list[str]:
    return [line for line in path.read_text().splitlines() if line.strip()]


# --- lr-absence -------------------------------------------------------------


def _absence_params(args: argparse.Namespace) -> set[str] | None:
    """Check every lr-absence parameter; return the ``--families`` set."""
    check_params(error_rate=args.error_rate, somatic_af=args.somatic_af,
                 min_depth=args.min_depth, min_mapq=args.min_mapq)  # fmt: skip
    if args.min_del < 1:
        raise ValueError(f"--min-del must be at least 1, got {args.min_del}")
    if args.max_del < args.min_del:
        raise ValueError(f"--max-del ({args.max_del}) must be at least --min-del "
                         f"({args.min_del})")  # fmt: skip
    if not 0.0 < args.min_overlap <= 1.0:
        raise ValueError(f"--min-overlap must be in (0, 1], got {args.min_overlap}")
    if args.cluster_window is not None and args.cluster_window < 0:
        raise ValueError(f"--cluster-window must be at least 0, got "
                         f"{args.cluster_window}")  # fmt: skip
    if args.flank < 0:
        raise ValueError(f"--flank must be at least 0, got {args.flank}")
    if args.min_unannotated_support is not None and args.min_unannotated_support < 1:
        raise ValueError("--min-unannotated-support must be at least 1, got "
                         f"{args.min_unannotated_support}")  # fmt: skip
    if args.families is None:
        return None
    families = {f.strip() for f in args.families.split(",") if f.strip()}
    if not families:
        raise ValueError(f"--families names no family: {args.families!r}")
    return families


def _absence_origin(bam: Path, read_type: str | None,
                    reference_id: str | None) -> tuple[ReadType, str]:  # fmt: skip
    """Read type and reference id: the options, else the BAM/CRAM sidecar.

    Options given next to a sidecar must agree with it (:func:`_check_meta`
    names the option that differs).
    """
    path = _meta_path(bam)
    if os.path.lexists(path):
        meta = _read_meta(path)
        for key, value in (("read_type", read_type), ("reference_id", reference_id)):
            if value is None and key not in meta:
                raise ValueError(f"{path}: sidecar has no {key}; give "
                                 f"--{key.replace('_', '-')}")  # fmt: skip
        if read_type is None:
            read_type = meta["read_type"]
            log.info("read type %s from the sidecar %s", read_type, path)
        if reference_id is None:
            reference_id = meta["reference_id"]
            log.info("reference id %s from the sidecar %s", reference_id, path)
    else:
        missing = [opt for opt, value in (("--read-type", read_type),
                                          ("--reference-id", reference_id))
                   if value is None]  # fmt: skip
        if missing:
            raise ValueError(f"no sidecar {path} beside {bam} (not from "
                             f"lr-align); give {' and '.join(missing)}")  # fmt: skip
    assert read_type is not None and reference_id is not None
    try:
        rt = ReadType(read_type)
    except ValueError:
        raise ValueError(f"{path}: unknown read_type {read_type!r} (expected one "
                         f"of {', '.join(READ_TYPES)})") from None  # fmt: skip
    _check_meta(bam, reference_id, rt)
    return rt, reference_id


def _log_non_te(n: int, include: bool) -> None:
    """Log how many annotated copies are of a non-TE RepeatMasker class."""
    log.info("%d non-TE copies (Simple_repeat, Satellite, RNA classes ...) %s",
             n, "kept (--include-non-te)" if include else "skipped")  # fmt: skip


def cmd_lr_absence(args: argparse.Namespace) -> int:
    """Find annotated reference TE copies missing from the sample."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{args.sample}.ref_absence.tsv.gz"
    ev_stats: dict[str, int] = {}
    gt_stats: dict[str, int] = {}
    with stage_timer(outdir, "lr-absence", args.sample) as counts:
        families = _absence_params(args)
        bam = _require_file(Path(args.bam), "alignment file")
        if find_index(bam) is None:
            raise ValueError(
                f"{bam} has no index (.bai, .csi or .crai); run samtools "
                "index on it first")  # fmt: skip
        _require_genome_for_cram(bam, args.genome)
        if args.genome is not None:
            _require_file(Path(args.genome), "genome FASTA")
        annotation = _require_file(Path(args.annotation), "TE annotation")
        family_map = None
        map_sha = "none"
        if args.family_map is not None:
            map_path = _require_file(Path(args.family_map), "family map")
            family_map = read_family_map(map_path)
            map_sha = annotation_sha256(map_path)
        _refuse_existing(out, Path(f"{out}.partial"))
        read_type, reference_id = _absence_origin(bam, args.read_type,
                                                  args.reference_id)  # fmt: skip
        window = args.cluster_window
        if window is None:
            window = read_type.default_cluster_window
            log.info("cluster window %d bp (default for %s)", window, read_type)
        else:
            log.info("cluster window %d bp (--cluster-window)", window)
        min_unannotated = args.min_unannotated_support
        if min_unannotated is None:
            min_unannotated = read_type.default_min_support
            log.info("min unannotated support %d reads (default for %s)",
                     min_unannotated, read_type)  # fmt: skip
        else:
            log.info("min unannotated support %d reads "
                     "(--min-unannotated-support)", min_unannotated)  # fmt: skip
        log.info("absence parameters: min_mapq=%d min_del=%d max_del=%d "
                 "min_overlap=%g flank=%d error_rate=%g somatic_af=%g "
                 "min_depth=%d families=%s", args.min_mapq, args.min_del,
                 args.max_del, args.min_overlap, args.flank, args.error_rate,
                 args.somatic_af, args.min_depth,
                 ",".join(sorted(families)) if families else "all")  # fmt: skip
        # Every copy is matched, so a deletion over a copy of an unwanted
        # family or a non-TE class is dropped rather than reported as
        # unannotated.
        copies = read_annotation(annotation, fmt=args.annotation_format,
                                 family_map=family_map, include_non_te=True)  # fmt: skip
        sha = annotation_sha256(annotation)
        log.info("%d annotated copies in %s (sha256 %s)", len(copies),
                 annotation, sha)  # fmt: skip
        non_te = {c.copy_id for c in copies if is_non_te(c.rm_class)}
        _log_non_te(len(non_te), args.include_non_te)
        if args.include_non_te:
            non_te = set()
        evidence = collect_deletions(
            bam, reference_fasta=args.genome, min_mapq=args.min_mapq,
            min_del=args.min_del, max_del=args.max_del, stats=ev_stats,
        )  # fmt: skip
        counts.records_in = len(evidence)
        clusters = cluster_deletions(evidence, window)
        matches = match_copies(clusters, copies, min_overlap=args.min_overlap)
        matches = [(cl, cp) for cl, cp in matches
                   if cp is None or (cp.copy_id not in non_te and (
                       families is None or cp.family in families))]  # fmt: skip
        matches = merge_per_copy(matches)
        rows = genotype_absences(
            matches, bam, reference_fasta=args.genome, flank=args.flank,
            min_mapq=args.min_mapq, min_del=args.min_del,
            error_rate=args.error_rate, somatic_af=args.somatic_af,
            min_depth=args.min_depth, min_unannotated_support=min_unannotated,
            stats=gt_stats,
        )  # fmt: skip
        counts.records_out = write_ref_absences(
            out, rows, read_type=read_type, reference_id=reference_id,
            annotation=annotation.name, annotation_sha256=sha,
            extra_meta={
                "families": ",".join(sorted(families)) if families else "all",
                "family_map_sha256": map_sha,
                "include_non_te": "yes" if args.include_non_te else "no",
                # L7: unannotated deletions keep a row with zero counts but
                # are not genotyped (genotype_absences); say so in the file.
                UNANNOTATED_GENOTYPED_KEY: "no",
            },
        )  # fmt: skip
    by_class = Counter(r.genotype for r in rows)
    matched = sum(r.copy_id != NO_COPY for r in rows)
    log.info("deletion evidence: %d cigar, %d split (%d too long dropped); "
             "stats %s", ev_stats.get("cigar", 0), ev_stats.get("split", 0),
             ev_stats.get("too_long", 0), ev_stats)  # fmt: skip
    log.info("%d clusters; %d rows: %d matched copies, %d unannotated "
             "deletions; genotype stats %s", len(clusters), len(rows), matched,
             len(rows) - matched, gt_stats)  # fmt: skip
    log.info("absences by class: %s",
             ", ".join(f"{c} {by_class[c]}" for c in ABSENCE_GENOTYPES
                       if by_class.get(c)))  # fmt: skip
    log.info("lr-absence wrote %s (%d rows from %d deletion evidence records)",
             out, counts.records_out, counts.records_in)  # fmt: skip
    return 0


# --- parsers ----------------------------------------------------------------


def _add_sample_outdir(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--sample", required=True,
                        help="Sample name; prefixes every output file")  # fmt: skip
    parser.add_argument("-o", "--outdir", required=True,
                        help="Output directory (created if missing)")  # fmt: skip


def _add_read_type(parser: argparse.ArgumentParser, help_text: str) -> None:
    parser.add_argument("--read-type", required=True, choices=READ_TYPES,
                        help=help_text)  # fmt: skip


def _add_reference_id(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--reference-id", default="ref",
                        help="Identifier of the reference, recorded on every "
                        "position")  # fmt: skip


def _add_include_non_te(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--include-non-te", action="store_true",
                        help="Keep annotated copies of non-TE RepeatMasker "
                        "classes (Simple_repeat, Low_complexity, Satellite, "
                        "rRNA, tRNA, snRNA, scRNA, srpRNA); skipped by "
                        "default. BED copies have no class and are always "
                        "kept")  # fmt: skip


def _menu_lr_align(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    _add_sample_outdir(parser)
    parser.add_argument("--genome", required=True,
                        help="Reference genome FASTA (also the CRAM reference)")  # fmt: skip
    _add_read_type(parser, "Long-read technology; selects the minimap2 preset")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--reads", nargs="+", metavar="FASTQ",
                        help="Long-read FASTQ file(s) to align")  # fmt: skip
    source.add_argument("--bam", metavar="BAM",
                        help="Existing coordinate-sorted, indexed BAM/CRAM "
                        "against --genome; checked and symlinked, not copied")  # fmt: skip
    parser.add_argument("--threads", type=int, default=1,
                        help="Threads for minimap2 and samtools sort")  # fmt: skip
    _add_reference_id(parser)
    parser.set_defaults(func=cmd_lr_align)
    return parser


def _menu_lr_signatures(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    _add_sample_outdir(parser)
    parser.add_argument("--bam", required=True,
                        help="Long-read BAM/CRAM (e.g. from lr-align)")  # fmt: skip
    _add_read_type(parser, "Long-read technology, recorded in the output")
    _add_reference_id(parser)
    parser.add_argument("--genome", default=None,
                        help="Reference genome FASTA; needed only for a CRAM")  # fmt: skip
    parser.add_argument("--min-mapq", type=int, default=20,
                        help="Lowest MAPQ of an alignment used")  # fmt: skip
    parser.add_argument("--min-ins-len", type=int, default=50,
                        help="Shortest insertion (INS or split-read gap) kept")  # fmt: skip
    parser.add_argument("--ins-merge-dist", type=int, default=20,
                        help="Largest reference distance between CIGAR "
                        "insertion pieces merged into one")  # fmt: skip
    parser.add_argument("--min-clip-len", type=int, default=100,
                        help="Shortest soft clip reported")  # fmt: skip
    parser.add_argument("--split-max-ref-gap", type=int, default=50,
                        help="Largest reference gap between two alignments of "
                        "a read that still counts as a split-read insertion")  # fmt: skip
    parser.set_defaults(func=cmd_lr_signatures)
    return parser


def _menu_lr_cluster(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    _add_sample_outdir(parser)
    parser.add_argument("--signatures", required=True,
                        help="Signatures file from lr-signatures")  # fmt: skip
    parser.add_argument("--cluster-window", type=int, default=None,
                        help="Largest distance (bp) joining signatures (default: "
                        "50 for hifi/ont-hq, 100 for ont/clr, from the file's "
                        "read type)")  # fmt: skip
    parser.add_argument("--length-tolerance", type=float, default=0.30,
                        help="Relative insert-length step that starts a new "
                        "cluster")  # fmt: skip
    parser.set_defaults(func=cmd_lr_cluster)
    return parser


def _menu_lr_annotate(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    _add_sample_outdir(parser)
    parser.add_argument("--signatures", required=True,
                        help="Signatures file from lr-signatures")  # fmt: skip
    parser.add_argument("--te-library", required=True,
                        help="TE library FASTA; a hit's family is the first "
                        "word of the header")  # fmt: skip
    parser.add_argument("--threads", type=int, default=1,
                        help="Threads for minimap2")  # fmt: skip
    parser.set_defaults(func=cmd_lr_annotate)
    return parser


def _menu_lr_call(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    _add_sample_outdir(parser)
    parser.add_argument("--clusters", required=True,
                        help="Clusters file from lr-cluster")  # fmt: skip
    parser.add_argument("--signatures", required=True,
                        help="Signatures file the clusters were made from")  # fmt: skip
    parser.add_argument("--te-hits", required=True,
                        help="TE hits file from lr-annotate")  # fmt: skip
    parser.add_argument("--min-support", type=int, default=None,
                        help="Fewest distinct reads for a PASS call (default: 2 "
                        "for hifi/ont-hq, 3 for ont/clr)")  # fmt: skip
    parser.add_argument("--min-te-identity", type=float, default=None,
                        help="Lowest TE-hit identity used (default: 0.85 hifi, "
                        "0.80 ont-hq, 0.70 ont/clr)")  # fmt: skip
    parser.add_argument("--merge-window", type=int, default=None,
                        help="Largest distance (bp) merging same-family "
                        "clusters (default: the read type's cluster window)")  # fmt: skip
    parser.add_argument("--min-te-reads-fraction", type=float, default=0.80,
                        help="Lowest fraction of reads with a TE hit")  # fmt: skip
    parser.add_argument("--min-family-fraction", type=float, default=0.80,
                        help="Lowest fraction of hit reads of the top family")  # fmt: skip
    parser.add_argument("--min-te-coverage", type=float, default=0.80,
                        help="Lowest median TE coverage of a call (spanning "
                        "or clip-only)")  # fmt: skip
    parser.add_argument("--shared-read-window", type=int, default=500_000,
                        help="A PASS call whose reads are held by stronger calls "
                        "on another sequence or more than this many bp away, "
                        "leaving fewer than --min-support, is filtered "
                        "shared_reads (0: off)")  # fmt: skip
    parser.set_defaults(func=cmd_lr_call)
    return parser


def _menu_lr_place(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    _add_sample_outdir(parser)
    parser.add_argument("--calls", required=True,
                        help="Calls file from lr-call")  # fmt: skip
    parser.add_argument("--clusters", required=True,
                        help="Clusters file the calls were made from")  # fmt: skip
    parser.add_argument("--signatures", required=True,
                        help="Signatures file the clusters were made from")  # fmt: skip
    parser.add_argument("--genome", required=True,
                        help="Reference genome FASTA the reads were aligned to")  # fmt: skip
    parser.add_argument("--te-library", required=True,
                        help="TE library FASTA; a hit's family is the first "
                        "word of the header")  # fmt: skip
    parser.add_argument("--consensus-engine", choices=ENGINES, default="auto",
                        help="Consensus tool: abpoa, spoa, or auto (abpoa when "
                        "it runs on this CPU, else spoa). abpoa and spoa can "
                        "give different sites; pin the engine for "
                        "reproducible runs across machines")  # fmt: skip
    parser.add_argument("--merge-window", type=int, default=None,
                        help="Largest breakpoint distance (bp) between two "
                        "same-family sites of one insertion (default: the "
                        "read type's cluster window)")  # fmt: skip
    parser.add_argument("--threads", type=int, default=1,
                        help="Threads for minimap2 and consensus worker "
                        "processes; peak memory scales with --threads (each "
                        "spoa/abPOA worker holds its own matrices)")  # fmt: skip
    parser.add_argument("--ref-te-annotation", default=None, metavar="PATH",
                        help="Reference TE annotation (RepeatMasker .out, "
                        "RepeatMasker GFF3 or BED, plain or gzipped): "
                        "sites of clip-only calls inside a same-family copy "
                        "or within the merge window of its start or end get "
                        "the filter ref_te_boundary; this also flags a "
                        "genuine clip-only "
                        "insertion nested in a same-family reference copy "
                        "(spanning calls are never flagged)")  # fmt: skip
    parser.add_argument("--ref-te-annotation-format", choices=FORMATS,
                        default=None,
                        help="Annotation format (default: from the extension "
                        ".out, .gff/.gff3, .bed, optionally + .gz)")  # fmt: skip
    parser.add_argument("--family-map", default=None, metavar="TSV",
                        help="Two-column TSV of repeat name -> family for the "
                        "annotation; names it lacks use the first word of "
                        "the name")  # fmt: skip
    _add_include_non_te(parser)
    parser.set_defaults(func=cmd_lr_place)
    return parser


def _menu_lr_genotype(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    _add_sample_outdir(parser)
    parser.add_argument("--sites", required=True,
                        help="Sites file from lr-place")  # fmt: skip
    parser.add_argument("--clusters", required=True,
                        help="Clusters file the sites' calls were made from")  # fmt: skip
    parser.add_argument("--signatures", required=True,
                        help="Signatures file the clusters were made from")  # fmt: skip
    parser.add_argument("--bam", required=True,
                        help="Long-read BAM/CRAM the signatures came from")  # fmt: skip
    parser.add_argument("--genome", default=None,
                        help="Reference genome FASTA; needed only for a CRAM")  # fmt: skip
    parser.add_argument("--error-rate", type=float, default=ERROR_RATE,
                        help="Per-read error rate of the genotype likelihood")  # fmt: skip
    parser.add_argument("--somatic-af", type=float, default=SOMATIC_AF,
                        help="Fixed allele fraction of the somatic model; "
                        "needs error rate < it < 0.5")  # fmt: skip
    parser.add_argument("--min-depth", type=int, default=MIN_DEPTH,
                        help="Fewest alt + ref reads to classify; fewer gives "
                        "'other'")  # fmt: skip
    parser.add_argument("--min-mapq", type=int, default=MIN_MAPQ,
                        help="Lowest MAPQ of a reference read; keep it equal "
                        "to lr-signatures --min-mapq so alt and ref reads "
                        "pass the same filter")  # fmt: skip
    parser.set_defaults(func=cmd_lr_genotype)
    return parser


def _menu_lr_export(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    parser.add_argument("--sample", required=True,
                        help="Sample name; the strain column of every row "
                        "(not part of the file names)")  # fmt: skip
    parser.add_argument("-o", "--outdir", required=True,
                        help="Output directory (created if missing); one "
                        "sample per directory, as the short-read results/")  # fmt: skip
    parser.add_argument("--genotypes", required=True,
                        help="Genotypes file from lr-genotype")  # fmt: skip
    parser.add_argument("-c", "--target", default=EXPORT_TARGET,
                        help="Target label in the output file names, as the "
                        "short-read --target (default: %(default)s)")  # fmt: skip
    parser.add_argument("--te-name", dest="te_name", default=EXPORT_TE_NAME,
                        help="TE label in the output file names, as the "
                        "short-read --te-name (default: %(default)s); a row's "
                        "TE column is its family")  # fmt: skip
    parser.add_argument("--genome", default=None,
                        help="Reference FASTA or .fai, used only to order the "
                        "all_nonref_insert rows by sequence as the short-read "
                        "table is (and the ref_absence rows); without it, by "
                        "sequence name")  # fmt: skip
    parser.add_argument("--ref-te-annotation", default=None, metavar="PATH",
                        help="Reference TE annotation (RepeatMasker .out, "
                        "RepeatMasker GFF3 or BED, plain or gzipped): the "
                        ".all tier (and the headline .gff and .high_conf) "
                        "drops one-sided calls within 3 bp (effectively ~5 "
                        "bp: boundaries are marked ±2 bp, then compared with "
                        "distance 3; RelocaTE2 behaviour) of a copy start or "
                        "end of any family, RelocaTE2's boundary rule over all annotated "
                        "rows (non-TE classes included unless --te-only); "
                        "without it the .all tier equals .raw")  # fmt: skip
    parser.add_argument("--ref-te-annotation-format", choices=FORMATS,
                        default=None,
                        help="Annotation format (default: from the extension "
                        ".out, .gff/.gff3, .bed, optionally + .gz)")  # fmt: skip
    parser.add_argument("--family-map", default=None, metavar="TSV",
                        help="Two-column TSV of repeat name -> family for the "
                        "annotation; accepted for symmetry with lr-place and "
                        "lr-absence, but the RelocaTE2 tier rule ignores "
                        "family, so it does not change the output")  # fmt: skip
    parser.add_argument("--te-only", action="store_true",
                        help="Skip annotated copies of non-TE RepeatMasker "
                        "classes (Simple_repeat, Low_complexity, Satellite, "
                        "rRNA, tRNA, snRNA, scRNA, srpRNA) for the boundary "
                        "rule; by default every row counts, as RelocaTE2 "
                        "reads the whole RepeatMasker .out")  # fmt: skip
    parser.add_argument("--ref-absence", default=None, metavar="TSV.GZ",
                        help="<sample>.ref_absence.tsv.gz from lr-absence (same "
                        "reference id as --genotypes; only the reference id is "
                        "checked against the genotypes, not the read type): "
                        "writes <target>.<te-name>.ref_absence.txt with its "
                        "homozygous and heterozygous copies")  # fmt: skip
    parser.set_defaults(func=cmd_lr_export)
    return parser


def _menu_lr_absence(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    _add_sample_outdir(parser)
    parser.add_argument("--bam", required=True,
                        help="Long-read BAM/CRAM (e.g. from lr-align), "
                        "coordinate-sorted and indexed")  # fmt: skip
    parser.add_argument("--annotation", required=True,
                        help="Reference TE annotation: RepeatMasker .out, "
                        "RepeatMasker GFF3 or BED (plain or gzipped)")  # fmt: skip
    parser.add_argument("--annotation-format", choices=FORMATS, default=None,
                        help="Annotation format (default: from the extension "
                        ".out, .gff/.gff3, .bed, optionally + .gz)")  # fmt: skip
    parser.add_argument("--family-map", default=None, metavar="TSV",
                        help="Two-column TSV of repeat name -> family; names "
                        "it lacks use the first word of the name")  # fmt: skip
    parser.add_argument("--families", default=None,
                        help="Comma-separated families to report (default: "
                        "all); deletions over copies of other families are "
                        "dropped")  # fmt: skip
    _add_include_non_te(parser)
    parser.add_argument("--genome", default=None,
                        help="Reference genome FASTA; needed only for a CRAM")  # fmt: skip
    parser.add_argument("--read-type", choices=READ_TYPES, default=None,
                        help="Long-read technology (default: from the BAM's "
                        "lr-align sidecar; required without one)")  # fmt: skip
    parser.add_argument("--reference-id", default=None,
                        help="Identifier of the reference (default: from the "
                        "BAM's lr-align sidecar; required without one)")  # fmt: skip
    parser.add_argument("--min-mapq", type=int, default=MIN_MAPQ,
                        help="Lowest MAPQ of an alt or ref read")  # fmt: skip
    parser.add_argument("--min-del", type=int, default=MIN_DEL,
                        help="Shortest deletion (CIGAR or split read) used")  # fmt: skip
    parser.add_argument("--max-del", type=int, default=MAX_DEL,
                        help="Longest deletion used; longer ones are dropped")  # fmt: skip
    parser.add_argument("--min-overlap", type=float, default=MIN_OVERLAP,
                        help="Smallest reciprocal overlap of a deletion and "
                        "an annotated copy, in (0, 1]")  # fmt: skip
    parser.add_argument("--cluster-window", type=int, default=None,
                        help="Largest distance (bp) of a deletion's start and "
                        "end from its cluster's (default: 50 for hifi/ont-hq, "
                        "100 for ont/clr, from the read type)")  # fmt: skip
    parser.add_argument("--flank", type=int, default=REF_FLANK,
                        help="Bases a ref read must align beyond each copy end")  # fmt: skip
    parser.add_argument("--error-rate", type=float, default=ERROR_RATE,
                        help="Per-read error rate of the genotype likelihood")  # fmt: skip
    parser.add_argument("--somatic-af", type=float, default=SOMATIC_AF,
                        help="Fixed allele fraction of the somatic model; "
                        "needs error rate < it < 0.5")  # fmt: skip
    parser.add_argument("--min-depth", type=int, default=MIN_DEPTH,
                        help="Fewest alt + ref reads to classify; fewer gives "
                        "'other'")  # fmt: skip
    parser.add_argument("--min-unannotated-support", type=int, default=None,
                        help="Fewest distinct reads of a deletion matching no "
                        "copy for an unannotated_deletion row; fewer are "
                        "dropped (default: 2 for hifi/ont-hq, 3 for ont/clr, "
                        "from the read type)")  # fmt: skip
    parser.set_defaults(func=cmd_lr_absence)
    return parser


def register_longread_commands(subparsers: argparse._SubParsersAction) -> None:
    """Add the lr-align ... lr-export insertion commands and lr-absence."""
    # Function-local to avoid a circular import (RelocaTE3.cli imports this
    # module); _add_common_args stays private because RelocaTE3/cli.py is not
    # edited beyond registering these commands.
    from RelocaTE3.cli import CustomHelpFormatter, _add_common_args

    menus = [
        (_menu_lr_align, "lr-align",
         "Long reads, 1/8: align reads (or link a BAM/CRAM) to the genome",
         "Align long reads with minimap2 (preset from --read-type) into a "
         "sorted, indexed <outdir>/<sample>.lr.bam, or check an existing "
         "coordinate-sorted, indexed BAM/CRAM against --genome and symlink it "
         "(and its index) as <outdir>/<sample>.lr.bam or .lr.cram. Appends a "
         "row to <outdir>/timing.tsv."),
        (_menu_lr_signatures, "lr-signatures",
         "Long reads, 2/8: extract insertion signatures from the alignment",
         "Turn primary and supplementary alignments into insertion signatures "
         "(CIGAR insertions, split-read gaps, long soft clips) in "
         "<outdir>/<sample>.signatures.tsv.gz. Appends a row to "
         "<outdir>/timing.tsv."),
        (_menu_lr_cluster, "lr-cluster",
         "Long reads, 3/8: cluster signatures into candidate insertion sites",
         "Cluster the signatures of one sample into candidate insertion sites "
         "in <outdir>/<sample>.clusters.tsv.gz, keeping the input's read type "
         "and reference id. Appends a row to <outdir>/timing.tsv."),
        (_menu_lr_annotate, "lr-annotate",
         "Long reads, 4/8: annotate signatures against the TE library",
         "Align every signature's sequence to the TE library with one "
         "minimap2 run and write all hits (one no-hit row for a signature "
         "without a hit) to <outdir>/<sample>.te_hits.tsv.gz, keeping the "
         "input's read type and reference id. Appends a row to "
         "<outdir>/timing.tsv."),
        (_menu_lr_call, "lr-call",
         "Long reads, 5/8: call TE insertion sites from clusters",
         "Merge same-family clusters, vote the family and strand, and filter "
         "the calls into <outdir>/<sample>.calls.tsv.gz (PASS or the failed "
         "checks). The clusters, signatures and TE hits must share read "
         "type and reference id. Appends a row to <outdir>/timing.tsv."),
        (_menu_lr_place, "lr-place",
         "Long reads, 6/8: place calls exactly (consensus, breakpoint, TSD)",
         "Build a consensus of each call's reads, align its junctions to the "
         "genome and its sequence to the TE library, and write the exact "
         "breakpoint, TSD and placement of every call to "
         "<outdir>/<sample>.sites.tsv.gz and the TE sequences to "
         "<outdir>/<sample>.te_insertions.fa. The calls, clusters and "
         "signatures must share read type and reference id. Appends a row to "
         "<outdir>/timing.tsv."),
        (_menu_lr_genotype, "lr-genotype",
         "Long reads, 7/8: genotype sites (allele fraction, class)",
         "Count each site's alt reads (its call's reads) and ref reads "
         "(alignments crossing the empty site), and write the allele "
         "fraction, its 95% Wilson interval and the genotype class "
         "(homozygous, heterozygous, somatic_insertion, other; "
         "not_genotyped for sites lr-place skipped) to "
         "<outdir>/<sample>.genotypes.tsv.gz. The sites, clusters and "
         "signatures must share read type and reference id. Appends a row to "
         "<outdir>/timing.tsv."),
        (_menu_lr_export, "lr-export",
         "Long reads, 8/8: export short-read-format files (all_nonref_insert, "
         "tiers, characTErized)",
         "Write the PASS genotyped sites in the short-read per-sample formats "
         "into <outdir>/<target>.<te-name>.all_nonref_insert.txt and .gff "
         "(the short-read names; the sample is the strain column), "
         "the insertion tiers (.raw, .all, .high_conf; with "
         "--ref-te-annotation the .all tier drops one-sided calls within 3 "
         "bp (effectively ~5 bp: boundaries are marked ±2 bp, then compared "
         "with distance 3; RelocaTE2 behaviour) of an annotated copy "
         "boundary, RelocaTE2's rule; without it the "
         ".all tier equals .raw), and .characTErized.txt/.gff, which "
         "relocaTE3 cohort reads. With --ref-absence, also "
         "<target>.<te-name>.ref_absence.txt (homozygous and heterozygous "
         "reference absences from lr-absence). Refuses existing outputs and "
         "two sites on one cohort site key. Appends a row to "
         "<outdir>/timing.tsv."),
        (_menu_lr_absence, "lr-absence",
         "Long reads, reference-TE absence: annotated copies missing from the "
         "sample (separate from the 8 insertion stages)",
         "Collect reference deletions (CIGAR and split reads) from the "
         "BAM/CRAM, cluster them, match them to the annotated TE copies at "
         "reciprocal overlap and genotype each match (alt reads: the "
         "deletion's reads; ref reads: reads crossing the copy intact) into "
         "<outdir>/<sample>.ref_absence.tsv.gz; deletions matching no copy "
         "are unannotated_deletion rows. Read type and reference id come "
         "from the lr-align sidecar when present. Appends a row to "
         "<outdir>/timing.tsv."),
    ]  # fmt: skip
    for menu, name, help, description in menus:
        parser = subparsers.add_parser(
            name, formatter_class=CustomHelpFormatter, help=help,
            description=description,
        )  # fmt: skip
        menu(parser)
        _add_common_args(parser)
