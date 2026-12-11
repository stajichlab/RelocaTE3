"""Versioned TSV.gz tables that join the long-read stages.

Each file is gzip text. Line 1 is the schema line, tab-separated:
``#relocate3:<schema>``, ``v<version>``, then ``key=value`` metadata
(``read_type``, ``reference_id``, then any schema-specific keys). Line 2 is
the column header; rows follow.
A stage refuses a file of the wrong schema or version, or with a changed
header, so stages cannot silently read each other's output.

Schemas: ``lr-signatures`` (read evidence), ``lr-clusters`` (candidate
sites), ``lr-te-hits`` (TE-library alignments of signature sequences, with
a ``.`` row for a signature with no hit) and ``lr-calls`` (insertion calls;
``filter`` is ``PASS`` or the comma-joined failed checks) and ``lr-sites``
(placed insertions: the call columns, then breakpoint, TSD and placement;
metadata ``consensus_engine``) and ``lr-genotypes`` (the site columns, then
``alt_reads``, ``ref_reads``, ``allele_fraction``, ``af_low``, ``af_high``
(95% Wilson interval), ``genotype`` and ``genotype_lr``; metadata
``consensus_engine``) and ``lr-ref-absence`` (reference TE copies missing
from the reads, :class:`RefAbsence` fields in order; an unannotated
deletion has ``.`` copy fields and 0 copy coordinates; metadata
``annotation`` and ``annotation_sha256``, and from L7 on
``unannotated_genotyped=no``: unannotated deletions are not genotyped, so
their ``alt_reads``, ``ref_reads``, allele fraction, interval and
``genotype_lr`` are zeros meaning "not measured". A table without the key
was written before L7, when they were genotyped; the reader reports it as
``yes``).

``lr-sites`` columns after the call's: ``breakpoint`` (0-based insertion
point; TSD = reference[breakpoint - tsd_length : breakpoint]; for a
right-only ``one_sided`` site it is the start of the right flank, i.e. the
TSD start, not the insertion point; for ``unplaced`` and ``skipped`` (a
call lr-call filtered, not placed) the call position),
``tsd``, ``tsd_length``, ``placement``, ``consensus_length`` (length of
the consensus used; for a clip-only site the left side's, else the
right's), ``insert_length`` (length of the TE span in the consensus, 0
without one; for a split part its own span; 0 for clip-only,
``unplaced`` and ``skipped`` sites), ``families`` and ``split_from`` (the call a
composite insert was split from). The ``filter`` column is the call's
filters plus ``DUPLICATE`` and ``REF_TE_BOUNDARY`` from lr-place, so parts
of one split call may carry different filters.

Writes go to ``<path>.partial`` and are renamed on success; on any error the
partial file is removed. An existing ``<path>`` is never overwritten.
Fields are joined with tabs; a field must not be None or contain a tab or
newline, and an id in a comma-joined list must be non-empty and comma-free.
"""

from __future__ import annotations

import gzip
import os
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from pathlib import Path
from typing import TextIO, TypeVar

from RelocaTE3.longread.model import (
    Call, CallTier, ClipSide, Cluster, FilterReason, Genotype, Locus,
    Placement, ReadType, RefAbsence, Signature, SignatureKind, Site, TeHit,
)  # fmt: skip

T = TypeVar("T")

SIGNATURE_SCHEMA = "lr-signatures"
CLUSTER_SCHEMA = "lr-clusters"
TE_HIT_SCHEMA = "lr-te-hits"
CALL_SCHEMA = "lr-calls"
SITE_SCHEMA = "lr-sites"
GENOTYPE_SCHEMA = "lr-genotypes"
REF_ABSENCE_SCHEMA = "lr-ref-absence"
# lr-ref-absence metadata: whether unannotated deletion rows were genotyped
# ("no" from L7 on; absent, read as "yes", before).
UNANNOTATED_GENOTYPED_KEY = "unannotated_genotyped"
VERSION = 1
_MAGIC = "#relocate3:"
_META_KEYS = ("read_type", "reference_id")

SIGNATURE_COLUMNS = (
    "signature_id", "kind", "reference_id", "sequence_id", "start", "end",
    "strand", "insert_length", "clip_side", "read_id", "query_start",
    "query_end", "mapq", "sequence", "left_flank", "right_flank",
)  # fmt: skip
CLUSTER_COLUMNS = (
    "cluster_id", "reference_id", "sequence_id", "start", "end", "strand",
    "n_reads", "n_ins", "n_split_ins", "n_clip_left", "n_clip_right",
    "insert_lengths", "signature_ids",
)  # fmt: skip
TE_HIT_COLUMNS = (
    "signature_id", "read_id", "family", "te_strand", "te_start", "te_end",
    "te_length", "query_start", "query_end", "query_length", "identity",
)  # fmt: skip
CALL_COLUMNS = (
    "call_id", "reference_id", "sequence_id", "position", "tier", "filter",
    "family", "strand", "family_fraction", "strand_fraction",
    "te_read_fraction", "n_reads", "n_ins", "n_split_ins", "n_clip_left",
    "n_clip_right", "median_insert_length", "median_te_coverage",
    "median_identity", "nested", "cluster_ids",
)  # fmt: skip
SITE_COLUMNS = (
    "site_id", *CALL_COLUMNS, "breakpoint", "tsd", "tsd_length", "placement",
    "consensus_length", "insert_length", "families", "split_from",
)  # fmt: skip
GENOTYPE_COLUMNS = (
    *SITE_COLUMNS, "alt_reads", "ref_reads", "allele_fraction", "af_low",
    "af_high", "genotype", "genotype_lr",
)  # fmt: skip
REF_ABSENCE_COLUMNS = (
    "copy_id", "family", "name", "sequence_id", "copy_start", "copy_end",
    "strand", "del_start", "del_end", "alt_reads", "alt_reads_raw",
    "ref_reads", "allele_fraction", "af_low", "af_high", "genotype",
    "genotype_lr", "n_cigar", "n_split",
)  # fmt: skip
PASS = "PASS"
EMPTY = "."  # written for an empty tsd, families or split_from


def _join_line(fields: Sequence[object]) -> str:
    if any(f is None for f in fields):
        raise ValueError(f"field is None in row {list(fields)!r}")
    texts = [str(f) for f in fields]
    for text in texts:
        if "\t" in text or "\n" in text or "\r" in text:
            raise ValueError(f"field contains a tab or newline: {text!r}")
    return "\t".join(texts) + "\n"


def _write_table(
    path: str | os.PathLike[str],
    schema: str,
    columns: tuple[str, ...],
    items: Iterable[T],
    to_fields: Callable[[T], Sequence[object]],
    read_type: ReadType,
    reference_id: str,
    extra_meta: Mapping[str, str] | None = None,
) -> int:
    meta_fields = [f"read_type={read_type}", f"reference_id={reference_id}"]
    for key, value in (extra_meta or {}).items():
        if not key or any(c in key for c in "\t\n\r="):
            raise ValueError(f"bad metadata key {key!r}")
        if key in _META_KEYS or key in ("schema", "version"):
            raise ValueError(f"metadata key {key!r} is reserved")
        if not value or any(c in value for c in "\t\n\r"):
            raise ValueError(f"bad metadata value for {key}: {value!r}")
        meta_fields.append(f"{key}={value}")
    out = Path(path)
    if out.exists():
        raise FileExistsError(f"output exists, not overwriting: {out}")
    partial = Path(f"{out}.partial")
    n = 0
    try:
        with gzip.open(partial, "wt", encoding="utf-8", newline="") as fh:
            fh.write(_join_line((f"{_MAGIC}{schema}", f"v{VERSION}",
                                 *meta_fields)))  # fmt: skip
            fh.write(_join_line(columns))
            for item in items:
                fh.write(_join_line(to_fields(item)))
                n += 1
        if out.exists():
            raise FileExistsError(f"output appeared while writing: {out}")
        os.replace(partial, out)
    except BaseException:
        partial.unlink(missing_ok=True)
        raise
    return n


def _read_table(
    path: str | os.PathLike[str],
    schema: str,
    columns: tuple[str, ...],
    from_fields: Callable[[list[str]], T],
    required_meta: tuple[str, ...] = (),
) -> tuple[dict[str, str], Iterator[T]]:
    fh = gzip.open(path, "rt", encoding="utf-8")
    try:
        meta = _parse_schema_line(fh.readline(), schema, path, required_meta)
        header = tuple(fh.readline().rstrip("\n").split("\t"))
        if header != columns:
            raise ValueError(
                f"{path}: header differs from {schema} v{VERSION}: "
                f"expected {columns}, got {header}"
            )
    except BaseException:
        fh.close()
        raise
    return meta, _iter_rows(fh, path, len(columns), from_fields)


def _parse_schema_line(
    line: str, schema: str, path: object, required_meta: tuple[str, ...] = ()
) -> dict[str, str]:
    parts = line.rstrip("\n").split("\t")
    if not parts[0].startswith(_MAGIC):
        raise ValueError(f"{path}: not a relocate3 table (no schema line)")
    found = parts[0][len(_MAGIC) :]
    if found != schema:
        raise ValueError(f"{path}: wrong schema {found!r}, expected {schema!r}")
    version = parts[1] if len(parts) > 1 else ""
    if version != f"v{VERSION}":
        raise ValueError(
            f"{path}: unknown {schema} version {version!r}, expected 'v{VERSION}'"
        )
    meta = {"schema": found, "version": str(VERSION)}
    for item in parts[2:]:
        key, sep, value = item.partition("=")
        if not sep:
            raise ValueError(f"{path}: bad schema metadata {item!r}")
        meta[key] = value
    missing = [k for k in (*_META_KEYS, *required_meta) if k not in meta]
    if missing:
        raise ValueError(f"{path}: schema line lacks metadata {missing}")
    return meta


def _iter_rows(
    fh: TextIO,
    path: object,
    n_columns: int,
    from_fields: Callable[[list[str]], T],
) -> Iterator[T]:
    with fh:
        for lineno, line in enumerate(fh, start=3):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != n_columns:
                raise ValueError(
                    f"{path}:{lineno}: expected {n_columns} fields, got {len(fields)}"
                )
            try:
                row = from_fields(fields)
            except ValueError as err:
                raise ValueError(f"{path}:{lineno}: {err}") from err
            yield row


def _split_list(text: str) -> list[str]:
    return text.split(",") if text else []


def _check_list_item(item: str, what: str) -> None:
    # A comma-joined list cannot carry an empty item or one with a comma.
    if not item or "," in item:
        raise ValueError(f"{what} must be non-empty and comma-free: {item!r}")


def _fraction(x: float) -> str:
    return f"{x:.4f}"


def _signature_fields(s: Signature) -> tuple[object, ...]:
    _check_list_item(s.signature_id, "signature_id")
    loc = s.locus
    return (
        s.signature_id, s.kind, loc.reference_id, loc.sequence_id, loc.start,
        loc.end, loc.strand, s.insert_length, s.clip_side, s.read_id,
        s.query_start, s.query_end, s.mapq, s.sequence, s.left_flank,
        s.right_flank,
    )  # fmt: skip


def _signature_from(f: list[str]) -> Signature:
    return Signature(
        signature_id=f[0],
        kind=SignatureKind(f[1]),
        locus=Locus(f[2], f[3], int(f[4]), int(f[5]), f[6]),
        insert_length=int(f[7]),
        clip_side=ClipSide(f[8]),
        read_id=f[9],
        query_start=int(f[10]),
        query_end=int(f[11]),
        mapq=int(f[12]),
        sequence=f[13],
        left_flank=f[14],
        right_flank=f[15],
    )


def _cluster_fields(c: Cluster) -> tuple[object, ...]:
    for sig_id in c.signature_ids:
        _check_list_item(sig_id, f"cluster {c.cluster_id} signature_ids item")
    loc = c.locus
    return (
        c.cluster_id, loc.reference_id, loc.sequence_id, loc.start, loc.end,
        loc.strand, c.n_reads, c.n_ins, c.n_split_ins, c.n_clip_left,
        c.n_clip_right, ",".join(str(n) for n in c.insert_lengths),
        ",".join(c.signature_ids),
    )  # fmt: skip


def _cluster_from(f: list[str]) -> Cluster:
    return Cluster(
        cluster_id=f[0],
        locus=Locus(f[1], f[2], int(f[3]), int(f[4]), f[5]),
        n_reads=int(f[6]),
        n_ins=int(f[7]),
        n_split_ins=int(f[8]),
        n_clip_left=int(f[9]),
        n_clip_right=int(f[10]),
        insert_lengths=tuple(int(n) for n in _split_list(f[11])),
        signature_ids=tuple(_split_list(f[12])),
    )


def write_signatures(
    path: str | os.PathLike[str],
    signatures: Iterable[Signature],
    *,
    read_type: ReadType,
    reference_id: str,
) -> int:
    """Write signatures to a new ``lr-signatures`` v1 TSV.gz file.

    Args:
        path: Output path; must not exist.
        signatures: Signatures to write, consumed once.
        read_type: Read technology, recorded in the schema line.
        reference_id: Reference identifier, recorded in the schema line.

    Returns:
        Number of rows written.

    Raises:
        FileExistsError: If ``path`` already exists.
        ValueError: If a field is None or contains a tab or newline, or a
            ``signature_id`` is empty or contains a comma.
    """
    return _write_table(path, SIGNATURE_SCHEMA, SIGNATURE_COLUMNS, signatures,
                        _signature_fields, read_type, reference_id)  # fmt: skip


def read_signatures(
    path: str | os.PathLike[str],
) -> tuple[dict[str, str], Iterator[Signature]]:
    """Read an ``lr-signatures`` v1 TSV.gz file.

    The schema line and header are checked before returning; rows are
    streamed by the returned iterator.

    Args:
        path: Input path.

    Returns:
        The metadata (``schema``, ``version``, ``read_type``,
        ``reference_id``) and an iterator over the signatures.

    Raises:
        ValueError: On a wrong schema, unknown version or changed header;
            the iterator raises it, naming the line, on a row with the
            wrong field count or a bad value.
    """
    return _read_table(path, SIGNATURE_SCHEMA, SIGNATURE_COLUMNS,
                       _signature_from)  # fmt: skip


def write_clusters(
    path: str | os.PathLike[str],
    clusters: Iterable[Cluster],
    *,
    read_type: ReadType,
    reference_id: str,
) -> int:
    """Write clusters to a new ``lr-clusters`` v1 TSV.gz file.

    Args:
        path: Output path; must not exist.
        clusters: Clusters to write, consumed once.
        read_type: Read technology, recorded in the schema line.
        reference_id: Reference identifier, recorded in the schema line.

    Returns:
        Number of rows written.

    Raises:
        FileExistsError: If ``path`` already exists.
        ValueError: If a field is None or contains a tab or newline, or a
            ``signature_ids`` item is empty or contains a comma.
    """
    return _write_table(path, CLUSTER_SCHEMA, CLUSTER_COLUMNS, clusters,
                        _cluster_fields, read_type, reference_id)  # fmt: skip


def read_clusters(
    path: str | os.PathLike[str],
) -> tuple[dict[str, str], Iterator[Cluster]]:
    """Read an ``lr-clusters`` v1 TSV.gz file.

    The schema line and header are checked before returning; rows are
    streamed by the returned iterator.

    Args:
        path: Input path.

    Returns:
        The metadata (``schema``, ``version``, ``read_type``,
        ``reference_id``) and an iterator over the clusters.

    Raises:
        ValueError: On a wrong schema, unknown version or changed header;
            the iterator raises it, naming the line, on a row with the
            wrong field count or a bad value.
    """
    return _read_table(path, CLUSTER_SCHEMA, CLUSTER_COLUMNS, _cluster_from)


def _te_hit_fields(h: TeHit) -> tuple[object, ...]:
    return (
        h.signature_id, h.read_id, h.family, h.te_strand, h.te_start,
        h.te_end, h.te_length, h.query_start, h.query_end, h.query_length,
        _fraction(h.identity),
    )  # fmt: skip


def _te_hit_from(f: list[str]) -> TeHit:
    return TeHit(
        signature_id=f[0],
        read_id=f[1],
        family=f[2],
        te_strand=f[3],
        te_start=int(f[4]),
        te_end=int(f[5]),
        te_length=int(f[6]),
        query_start=int(f[7]),
        query_end=int(f[8]),
        query_length=int(f[9]),
        identity=float(f[10]),
    )


def _call_fields(c: Call) -> tuple[object, ...]:
    for cluster_id in c.cluster_ids:
        _check_list_item(cluster_id, f"call {c.call_id} cluster_ids item")
    loc = c.locus  # strand is always "+" for a call locus; not written
    filters = ",".join(str(r) for r in c.filters) if c.filters else PASS
    return (
        c.call_id, loc.reference_id, loc.sequence_id, loc.start, c.tier,
        filters, c.family, c.te_strand, _fraction(c.family_fraction),
        _fraction(c.strand_fraction), _fraction(c.te_read_fraction),
        c.n_reads, c.n_ins, c.n_split_ins, c.n_clip_left, c.n_clip_right,
        c.median_insert_length, _fraction(c.median_te_coverage),
        _fraction(c.median_identity), "yes" if c.nested else "no",
        ",".join(c.cluster_ids),
    )  # fmt: skip


def _parse_filters(text: str) -> tuple[FilterReason, ...]:
    if text == PASS:
        return ()
    return tuple(FilterReason(x) for x in text.split(","))


def _parse_yes_no(text: str, what: str) -> bool:
    if text == "yes":
        return True
    if text == "no":
        return False
    raise ValueError(f"{what} must be 'yes' or 'no': {text!r}")


def _call_from(f: list[str]) -> Call:
    position = int(f[3])
    return Call(
        call_id=f[0],
        locus=Locus(f[1], f[2], position, position, "+"),
        tier=CallTier(f[4]),
        filters=_parse_filters(f[5]),
        family=f[6],
        te_strand=f[7],
        family_fraction=float(f[8]),
        strand_fraction=float(f[9]),
        te_read_fraction=float(f[10]),
        n_reads=int(f[11]),
        n_ins=int(f[12]),
        n_split_ins=int(f[13]),
        n_clip_left=int(f[14]),
        n_clip_right=int(f[15]),
        median_insert_length=int(f[16]),
        median_te_coverage=float(f[17]),
        median_identity=float(f[18]),
        nested=_parse_yes_no(f[19], "nested"),
        cluster_ids=tuple(_split_list(f[20])),
    )


def write_te_hits(
    path: str | os.PathLike[str],
    hits: Iterable[TeHit],
    *,
    read_type: ReadType,
    reference_id: str,
) -> int:
    """Write TE hits to a new ``lr-te-hits`` v1 TSV.gz file.

    ``identity`` is written with 4 decimals.

    Args:
        path: Output path; must not exist.
        hits: TE hits to write, consumed once.
        read_type: Read technology, recorded in the schema line.
        reference_id: Reference identifier, recorded in the schema line.

    Returns:
        Number of rows written.

    Raises:
        FileExistsError: If ``path`` already exists.
        ValueError: If a field is None or contains a tab or newline.
    """
    return _write_table(path, TE_HIT_SCHEMA, TE_HIT_COLUMNS, hits,
                        _te_hit_fields, read_type, reference_id)  # fmt: skip


def read_te_hits(
    path: str | os.PathLike[str],
) -> tuple[dict[str, str], Iterator[TeHit]]:
    """Read an ``lr-te-hits`` v1 TSV.gz file.

    The schema line and header are checked before returning; rows are
    streamed by the returned iterator.

    Args:
        path: Input path.

    Returns:
        The metadata (``schema``, ``version``, ``read_type``,
        ``reference_id``) and an iterator over the TE hits.

    Raises:
        ValueError: On a wrong schema, unknown version or changed header;
            the iterator raises it, naming the line, on a row with the
            wrong field count or a bad value.
    """
    return _read_table(path, TE_HIT_SCHEMA, TE_HIT_COLUMNS, _te_hit_from)


def write_calls(
    path: str | os.PathLike[str],
    calls: Iterable[Call],
    *,
    read_type: ReadType,
    reference_id: str,
) -> int:
    """Write calls to a new ``lr-calls`` v1 TSV.gz file.

    ``filter`` is ``PASS`` or the comma-joined filter reasons; ``nested``
    is ``yes``/``no``; fractions, coverage and identity have 4 decimals.
    The locus strand (always ``"+"``) is not written; ``strand`` holds the
    TE orientation.

    Args:
        path: Output path; must not exist.
        calls: Calls to write, consumed once.
        read_type: Read technology, recorded in the schema line.
        reference_id: Reference identifier, recorded in the schema line.

    Returns:
        Number of rows written.

    Raises:
        FileExistsError: If ``path`` already exists.
        ValueError: If a field is None or contains a tab or newline, or a
            ``cluster_ids`` item is empty or contains a comma.
    """
    return _write_table(path, CALL_SCHEMA, CALL_COLUMNS, calls, _call_fields,
                        read_type, reference_id)  # fmt: skip


def read_calls(
    path: str | os.PathLike[str],
) -> tuple[dict[str, str], Iterator[Call]]:
    """Read an ``lr-calls`` v1 TSV.gz file.

    The schema line and header are checked before returning; rows are
    streamed by the returned iterator.

    Args:
        path: Input path.

    Returns:
        The metadata (``schema``, ``version``, ``read_type``,
        ``reference_id``) and an iterator over the calls.

    Raises:
        ValueError: On a wrong schema, unknown version or changed header;
            the iterator raises it, naming the line, on a row with the
            wrong field count or a bad value (including ``nested`` not
            ``yes``/``no`` or an unknown filter reason).
    """
    return _read_table(path, CALL_SCHEMA, CALL_COLUMNS, _call_from)


def _site_fields(s: Site) -> tuple[object, ...]:
    for family in s.families:
        _check_list_item(family, f"site {s.site_id} families item")
    if EMPTY in s.families or s.split_from == EMPTY:
        raise ValueError(f"site {s.site_id}: {EMPTY!r} is reserved for empty")
    return (
        s.site_id, *_call_fields(s.call), s.breakpoint, s.tsd or EMPTY,
        len(s.tsd), s.placement, s.consensus_length, s.insert_length,
        ",".join(s.families) or EMPTY, s.split_from or EMPTY,
    )  # fmt: skip


def _site_from(f: list[str]) -> Site:
    n = len(CALL_COLUMNS)
    rest = f[1 + n :]
    tsd = "" if rest[1] == EMPTY else rest[1]
    if int(rest[2]) != len(tsd):
        raise ValueError(f"tsd_length {rest[2]} does not match tsd {rest[1]!r}")
    return Site(
        site_id=f[0],
        call=_call_from(f[1 : 1 + n]),
        breakpoint=int(rest[0]),
        tsd=tsd,
        placement=Placement(rest[3]),
        consensus_length=int(rest[4]),
        insert_length=int(rest[5]),
        families=() if rest[6] == EMPTY else tuple(rest[6].split(",")),
        split_from="" if rest[7] == EMPTY else rest[7],
        te_sequence="",
    )


def write_sites(
    path: str | os.PathLike[str],
    sites: Iterable[Site],
    *,
    read_type: ReadType,
    reference_id: str,
    consensus_engine: str,
    extra_meta: Mapping[str, str] | None = None,
) -> int:
    """Write sites to a new ``lr-sites`` v1 TSV.gz file.

    Each row is ``site_id``, the site's call in ``lr-calls`` columns
    (``position`` is the call's position), then ``breakpoint``, ``tsd``,
    ``tsd_length``, ``placement``, ``consensus_length``, ``insert_length``,
    ``families`` (comma-joined) and ``split_from``. An empty ``tsd``,
    ``families`` or ``split_from`` is written as ``.``. ``te_sequence`` is
    not written.

    Args:
        path: Output path; must not exist.
        sites: Sites to write, consumed once.
        read_type: Read technology, recorded in the schema line.
        reference_id: Reference identifier, recorded in the schema line.
        consensus_engine: Consensus tool used, recorded in the schema line.
        extra_meta: Further ``key=value`` pairs for the schema line (e.g.
            ``ref_te_annotation`` and ``ref_te_annotation_sha256`` from
            ``lr-place --ref-te-annotation``); optional when reading.

    Returns:
        Number of rows written.

    Raises:
        FileExistsError: If ``path`` already exists.
        ValueError: If a field is None or contains a tab or newline, a list
            item is empty or contains a comma, a family or ``split_from`` is
            ``.``, ``consensus_engine`` is empty or has a tab or newline, or
            an ``extra_meta`` key is reserved or bad.
    """
    meta = {"consensus_engine": consensus_engine}
    for key, value in (extra_meta or {}).items():
        if key in meta:
            raise ValueError(f"metadata key {key!r} is reserved")
        meta[key] = value
    return _write_table(path, SITE_SCHEMA, SITE_COLUMNS, sites, _site_fields,
                        read_type, reference_id, meta)  # fmt: skip


def read_sites(
    path: str | os.PathLike[str],
) -> tuple[dict[str, str], Iterator[Site]]:
    """Read an ``lr-sites`` v1 TSV.gz file.

    The schema line and header are checked before returning; rows are
    streamed by the returned iterator. ``te_sequence`` is not stored, so it
    reads back as ``""``.

    Args:
        path: Input path.

    Returns:
        The metadata (``schema``, ``version``, ``read_type``,
        ``reference_id``, ``consensus_engine``) and an iterator over the
        sites.

    Raises:
        ValueError: On a wrong schema, unknown version, changed header or
            missing ``consensus_engine``; the iterator raises it, naming the
            line, on a row with the wrong field count or a bad value.
    """
    return _read_table(path, SITE_SCHEMA, SITE_COLUMNS, _site_from,
                       ("consensus_engine",))  # fmt: skip


def _genotype_fields(g: Genotype) -> tuple[object, ...]:
    return (
        *_site_fields(g.site), g.alt_reads, g.ref_reads,
        _fraction(g.allele_fraction), _fraction(g.af_low),
        _fraction(g.af_high), g.genotype, _fraction(g.genotype_lr),
    )  # fmt: skip


def _genotype_from(f: list[str]) -> Genotype:
    n = len(SITE_COLUMNS)
    rest = f[n:]
    return Genotype(
        site=_site_from(f[:n]),
        alt_reads=int(rest[0]),
        ref_reads=int(rest[1]),
        allele_fraction=float(rest[2]),
        af_low=float(rest[3]),
        af_high=float(rest[4]),
        genotype=rest[5],
        genotype_lr=float(rest[6]),
    )


def write_genotypes(
    path: str | os.PathLike[str],
    genotypes: Iterable[Genotype],
    *,
    read_type: ReadType,
    reference_id: str,
    consensus_engine: str,
) -> int:
    """Write genotypes to a new ``lr-genotypes`` v1 TSV.gz file.

    Each row is the site in ``lr-sites`` columns, then ``alt_reads``,
    ``ref_reads``, ``allele_fraction``, ``af_low``, ``af_high``,
    ``genotype`` and ``genotype_lr``; the four floats have 4 decimals.
    The site's ``te_sequence`` is not written.

    Args:
        path: Output path; must not exist.
        genotypes: Genotypes to write, consumed once.
        read_type: Read technology, recorded in the schema line.
        reference_id: Reference identifier, recorded in the schema line.
        consensus_engine: Consensus tool used for the sites, recorded in the
            schema line.

    Returns:
        Number of rows written.

    Raises:
        FileExistsError: If ``path`` already exists.
        ValueError: As :func:`write_sites` for the site fields, or if
            ``consensus_engine`` is empty or has a tab or newline.
    """
    return _write_table(path, GENOTYPE_SCHEMA, GENOTYPE_COLUMNS, genotypes,
                        _genotype_fields, read_type, reference_id,
                        {"consensus_engine": consensus_engine})  # fmt: skip


def read_genotypes(
    path: str | os.PathLike[str],
) -> tuple[dict[str, str], Iterator[Genotype]]:
    """Read an ``lr-genotypes`` v1 TSV.gz file.

    The schema line and header are checked before returning; rows are
    streamed by the returned iterator. The site's ``te_sequence`` reads
    back as ``""``.

    Args:
        path: Input path.

    Returns:
        The metadata (``schema``, ``version``, ``read_type``,
        ``reference_id``, ``consensus_engine``) and an iterator over the
        genotypes.

    Raises:
        ValueError: On a wrong schema, unknown version, changed header or
            missing ``consensus_engine``; the iterator raises it, naming the
            line, on a row with the wrong field count or a bad value
            (including one :class:`Genotype` rejects).
    """
    return _read_table(path, GENOTYPE_SCHEMA, GENOTYPE_COLUMNS,
                       _genotype_from, ("consensus_engine",))  # fmt: skip


def _ref_absence_fields(a: RefAbsence) -> tuple[object, ...]:
    return (
        a.copy_id, a.family, a.name, a.sequence_id, a.copy_start, a.copy_end,
        a.strand, a.del_start, a.del_end, a.alt_reads, a.alt_reads_raw,
        a.ref_reads,
        _fraction(a.allele_fraction), _fraction(a.af_low),
        _fraction(a.af_high), a.genotype, _fraction(a.genotype_lr),
        a.n_cigar, a.n_split,
    )  # fmt: skip


def _ref_absence_from(f: list[str]) -> RefAbsence:
    return RefAbsence(
        copy_id=f[0],
        family=f[1],
        name=f[2],
        sequence_id=f[3],
        copy_start=int(f[4]),
        copy_end=int(f[5]),
        strand=f[6],
        del_start=int(f[7]),
        del_end=int(f[8]),
        alt_reads=int(f[9]),
        alt_reads_raw=int(f[10]),
        ref_reads=int(f[11]),
        allele_fraction=float(f[12]),
        af_low=float(f[13]),
        af_high=float(f[14]),
        genotype=f[15],
        genotype_lr=float(f[16]),
        n_cigar=int(f[17]),
        n_split=int(f[18]),
    )


def write_ref_absences(
    path: str | os.PathLike[str],
    rows: Iterable[RefAbsence],
    *,
    read_type: ReadType,
    reference_id: str,
    annotation: str,
    annotation_sha256: str,
    extra_meta: Mapping[str, str] | None = None,
) -> int:
    """Write absences to a new ``lr-ref-absence`` v1 TSV.gz file.

    Columns are the :class:`RefAbsence` fields in order; the four floats
    have 4 decimals.

    Args:
        path: Output path; must not exist.
        rows: Absences to write, consumed once.
        read_type: Read technology, recorded in the schema line.
        reference_id: Reference identifier, recorded in the schema line.
        annotation: Name of the TE annotation file, recorded in the schema
            line.
        annotation_sha256: SHA-256 of the annotation file, recorded in the
            schema line.
        extra_meta: Further ``key=value`` pairs for the schema line (e.g.
            lr-absence's ``families``, ``family_map_sha256``,
            ``include_non_te``, ``unannotated_genotyped``).

    Returns:
        Number of rows written.

    Raises:
        FileExistsError: If ``path`` already exists.
        ValueError: If a field is None or contains a tab or newline, or
            ``annotation``/``annotation_sha256`` is empty or has a tab or
            newline.
    """
    return _write_table(path, REF_ABSENCE_SCHEMA, REF_ABSENCE_COLUMNS, rows,
                        _ref_absence_fields, read_type, reference_id,
                        {"annotation": annotation,
                         "annotation_sha256": annotation_sha256,
                         **(extra_meta or {})})  # fmt: skip


def read_ref_absences(
    path: str | os.PathLike[str],
) -> tuple[dict[str, str], Iterator[RefAbsence]]:
    """Read an ``lr-ref-absence`` v1 TSV.gz file.

    The schema line and header are checked before returning; rows are
    streamed by the returned iterator.

    Args:
        path: Input path.

    Returns:
        The metadata (``schema``, ``version``, ``read_type``,
        ``reference_id``, ``annotation``, ``annotation_sha256``,
        ``unannotated_genotyped`` and any other recorded keys) and an
        iterator over the absences. ``unannotated_genotyped`` is ``"no"``
        when the unannotated deletion rows were not genotyped (lr-absence
        from L7 on: their counts are zeros, not measurements) and ``"yes"``
        when the file does not record it (written before L7).

    Raises:
        ValueError: On a wrong schema, unknown version, changed header,
            missing ``annotation``/``annotation_sha256`` or an
            ``unannotated_genotyped`` other than ``yes``/``no``; the
            iterator raises it, naming the line, on a row with the wrong
            field count or a bad value (including one :class:`RefAbsence`
            rejects).
    """
    meta, rows = _read_table(path, REF_ABSENCE_SCHEMA, REF_ABSENCE_COLUMNS,
                             _ref_absence_from,
                             ("annotation", "annotation_sha256"))  # fmt: skip
    value = meta.setdefault(UNANNOTATED_GENOTYPED_KEY, "yes")
    if value not in ("yes", "no"):
        raise ValueError(f"{path}: {UNANNOTATED_GENOTYPED_KEY} must be yes or "
                         f"no, got {value!r}")  # fmt: skip
    return meta, rows
