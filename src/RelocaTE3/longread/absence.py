"""Reference-TE absence from long reads (milestone L5b).

A reference TE copy missing from the sample shows up as reads that cross
the empty site: a reference deletion over the copy. This module finds that
deletion evidence in one pass over a BAM/CRAM. Long reads have no RelocaTE2
counterpart, so this is new logic; the split-read pairing mirrors L2's
SPLIT_INS pairing in :mod:`RelocaTE3.longread.signatures`.

Two kinds of read evidence (:class:`DeletionEvidence`):

- ``cigar``: CIGAR ``D`` runs inside one alignment. ``D`` ops of at least
  ``min_piece`` bases are pieces; a piece joins the previous one when at
  most ``merge_dist`` reference bases separate them (whatever ops lie
  between). A merged deletion spans the first piece's start to the last
  piece's end, so the matched bases between pieces count toward its
  length, and it is kept when that span is at least ``min_del``. Shorter
  ``D`` ops (sequencing errors in noisy reads) are not pieces, so they
  neither count nor chain pieces together.
- ``split``: two alignments of one read on the same sequence and strand,
  collinear on the read (``abs(B.query_start - A.query_end) <=
  max_query_gap``, i.e. a small read gap or overlap) with a reference gap
  of at least ``min_del`` between them. On ``+`` B lies right of A and the
  deletion is ``[A.end, B.start)``; on ``-`` read order runs right to left
  on the reference, so B lies left of A and the deletion is ``[B.end,
  A.start)``. Pairing is L2's: each A takes its nearest collinear partner
  (the first later alignment in read order passing both tests, skipping
  any in between), and when several A pick one B only the A nearest in
  read order is kept.

Evidence is then clustered (:func:`cluster_deletions`), matched to
annotated copies at reciprocal overlap (:func:`match_copies`) and genotyped
with L5's :func:`~RelocaTE3.longread.genotype.wilson_interval` and
:func:`~RelocaTE3.longread.genotype.classify` (:func:`genotype_absences`):
alt reads are the cluster's reads, ref reads those aligned continuously
across the copy (:func:`count_copy_ref_reads`). Deletions longer than
``max_del`` (default 50 kb) are dropped as large SVs, and when several
clusters match one copy :func:`best_per_copy` keeps one row for it.

Coordinates are 0-based half-open on the reference; query coordinates are
in read orientation and count hard clips (as in
:class:`~RelocaTE3.longread.model.PlacementRecord`).
"""

from __future__ import annotations

import os
from bisect import bisect_left, bisect_right, insort
from collections.abc import Collection, Iterable, Sequence
from dataclasses import dataclass, replace

import pysam

from RelocaTE3.longread.genotype import (
    ERROR_RATE, MIN_DEPTH, REF_FLANK, SOMATIC_AF, check_params, classify,
    wilson_interval,
)  # fmt: skip
from RelocaTE3.longread.model import (
    ABSENCE_GENOTYPES, NO_COPY, UNANNOTATED, PlacementRecord, RefAbsence,
)  # fmt: skip
from RelocaTE3.longread.placements import placement_from_segment
from RelocaTE3.longread.refte import RefCopy

MIN_MAPQ = 20
MIN_DEL = 50
MAX_DEL = 50_000
MERGE_DIST = 20
MIN_PIECE = 10
MAX_QUERY_GAP = 50
MIN_OVERLAP = 0.8

STATS_KEYS = (
    "records", "unmapped", "secondary", "no_cigar", "skipped_mapq", "cigar",
    "split", "split_duplicate", "buffered_reads", "too_long",
)  # fmt: skip

_REF_OPS = frozenset(
    (pysam.CMATCH, pysam.CDEL, pysam.CREF_SKIP, pysam.CEQUAL, pysam.CDIFF)
)


@dataclass(frozen=True)
class DeletionEvidence:
    """One read's evidence of a reference deletion.

    Attributes:
        read_id: Query name.
        sequence_id: Reference sequence name.
        start: 0-based first deleted reference base.
        end: 0-based exclusive end of the deletion.
        kind: ``cigar`` (inside one alignment) or ``split`` (between two).
        mapq: MAPQ of the alignment; for ``split`` the lower of the two.
    """

    read_id: str
    sequence_id: str
    start: int
    end: int
    kind: str
    mapq: int

    def __post_init__(self) -> None:
        """Reject an empty interval or an unknown kind.

        Raises:
            ValueError: If ``end <= start``, ``start < 0`` or ``kind`` is
                not ``cigar``/``split``.
        """
        if self.start < 0 or self.end <= self.start:
            raise ValueError(f"read {self.read_id}: bad deletion "
                             f"[{self.start}, {self.end})")  # fmt: skip
        if self.kind not in ("cigar", "split"):
            raise ValueError(f"read {self.read_id}: kind {self.kind!r} not in "
                             "('cigar', 'split')")  # fmt: skip


def _keep(
    found: dict[tuple[str, str, int, int, str], DeletionEvidence],
    d: DeletionEvidence,
) -> None:
    key = (d.read_id, d.sequence_id, d.start, d.end, d.kind)
    if key not in found or d.mapq > found[key].mapq:
        found[key] = d


def _order(d: DeletionEvidence) -> tuple[str, int, int, str, str]:
    return (d.sequence_id, d.start, d.end, d.read_id, d.kind)


def deletion_spans(
    cigar: Iterable[tuple[int, int]],
    reference_start: int,
    *,
    min_del: int = MIN_DEL,
    merge_dist: int = MERGE_DIST,
    min_piece: int = MIN_PIECE,
) -> list[tuple[int, int]]:
    """Merged CIGAR deletions of one alignment, as reference intervals.

    See the module docstring for the merge rule.

    Args:
        cigar: pysam CIGAR tuples ``(op, length)``.
        reference_start: 0-based reference start of the alignment.
        min_del: Shortest merged span kept.
        merge_dist: Largest reference gap between two merged pieces.
        min_piece: Shortest ``D`` op that is a piece.

    Returns:
        ``(start, end)`` intervals in reference order.
    """
    pos = reference_start
    groups: list[list[int]] = []  # [start, end] of each merged group
    for op, length in cigar:
        if op == pysam.CDEL and length >= min_piece:
            if groups and pos - groups[-1][1] <= merge_dist:
                groups[-1][1] = pos + length
            else:
                groups.append([pos, pos + length])
        if op in _REF_OPS:
            pos += length
    return [(s, e) for s, e in groups if e - s >= min_del]


def _short_enough(spans: Iterable[tuple[int, int]],
                  max_del: int | None) -> list[tuple[int, int]]:  # fmt: skip
    return [(s, e) for s, e in spans if max_del is None or e - s <= max_del]


def deletions_from_alignment(
    aln: pysam.AlignedSegment,
    *,
    min_del: int = MIN_DEL,
    max_del: int | None = MAX_DEL,
    merge_dist: int = MERGE_DIST,
    min_piece: int = MIN_PIECE,
) -> list[DeletionEvidence]:
    """CIGAR deletions of one alignment (no flag or MAPQ checks here).

    Args:
        aln: A mapped alignment with a CIGAR.
        min_del: Shortest merged span kept.
        max_del: Longest merged span kept (None: no limit); applied after
            merging.
        merge_dist: Largest reference gap between two merged pieces.
        min_piece: Shortest ``D`` op that is a piece.

    Returns:
        ``cigar`` evidence in reference order.
    """
    spans = deletion_spans(aln.cigartuples or [], aln.reference_start,
                           min_del=min_del, merge_dist=merge_dist,
                           min_piece=min_piece)  # fmt: skip
    return [
        DeletionEvidence(
            aln.query_name, aln.reference_name, s, e, "cigar", aln.mapping_quality
        )
        for s, e in _short_enough(spans, max_del)
    ]


def _split_order(rec: PlacementRecord) -> tuple[int, int, int, int, int]:
    # Total order, so ties in query_start never depend on input order.
    return (rec.query_start, rec.query_end, rec.locus.start, rec.locus.end, rec.mapq)


def _partner(
    group: list[PlacementRecord],
    i: int,
    strand: str,
    min_del: int,
    max_query_gap: int,
) -> tuple[int, int, int] | None:
    """First record after ``group[i]`` passing both tests.

    Returns:
        ``(partner index, deletion start, deletion end)`` or None.
    """
    a = group[i]
    for j in range(i + 1, len(group)):
        b = group[j]
        if strand == "+":
            start, end = a.locus.end, b.locus.start
        else:
            start, end = b.locus.end, a.locus.start
        if end - start >= min_del and abs(b.query_start - a.query_end) <= max_query_gap:
            return j, start, end
    return None


def split_deletions(
    placements_of_one_read: Iterable[PlacementRecord],
    *,
    min_del: int = MIN_DEL,
    max_del: int | None = MAX_DEL,
    max_query_gap: int = MAX_QUERY_GAP,
) -> list[DeletionEvidence]:
    """Split-read deletions between the alignments of one read.

    Records are grouped by ``(sequence, strand)`` and ordered by
    read-orientation ``query_start``; pairs follow the module docstring.
    When several A pick the same B, the A with the largest ``query_end``
    wins (ties: larger ``locus.end`` on ``+``, smaller ``locus.start`` on
    ``-``, then sort order), as in L2's SPLIT_INS pairing.

    Args:
        placements_of_one_read: All kept records of one read.
        min_del: Shortest reference gap reported.
        max_del: Longest reference gap reported (None: no limit); applied
            after pairing, so it never changes which records pair.
        max_query_gap: Largest read gap or overlap between the pair.

    Returns:
        ``split`` evidence sorted by ``(sequence, start, end)``; MAPQ is the
        lower of the pair's.
    """
    groups: dict[tuple[str, str], list[PlacementRecord]] = {}
    for rec in placements_of_one_read:
        groups.setdefault((rec.locus.sequence_id, rec.locus.strand), []).append(rec)
    out = []
    for (_seq, strand), group in sorted(groups.items(), key=lambda kv: kv[0]):
        group.sort(key=_split_order)

        def rank(i: int, group=group, strand=strand) -> tuple[int, int, int]:
            a = group[i]
            near = a.locus.end if strand == "+" else -a.locus.start
            return (a.query_end, near, -i)

        best: dict[int, tuple[int, int, int]] = {}  # b -> (a, start, end)
        for i in range(len(group)):
            found = _partner(group, i, strand, min_del, max_query_gap)
            if found is None:
                continue
            j, start, end = found
            if j not in best or rank(i) > rank(best[j][0]):
                best[j] = (i, start, end)
        for j, (i, start, end) in best.items():
            if max_del is not None and end - start > max_del:
                continue
            a, b = group[i], group[j]
            out.append(DeletionEvidence(a.read_id, a.locus.sequence_id, start,
                                        end, "split", min(a.mapq, b.mapq)))  # fmt: skip
    out.sort(key=_order)
    return out


def collect_deletions(
    bam: str | os.PathLike[str],
    *,
    reference_fasta: str | os.PathLike[str] | None = None,
    min_mapq: int = MIN_MAPQ,
    min_del: int = MIN_DEL,
    max_del: int | None = MAX_DEL,
    merge_dist: int = MERGE_DIST,
    min_piece: int = MIN_PIECE,
    max_query_gap: int = MAX_QUERY_GAP,
    stats: dict[str, int] | None = None,
) -> list[DeletionEvidence]:
    """Collect deletion evidence from a BAM/CRAM in one pass.

    Unmapped and secondary records, records without a CIGAR and records
    with MAPQ below ``min_mapq`` are skipped (checked in that order).
    CIGAR deletions come from each kept record. As in L2, only records
    with an ``SA`` tag are buffered by query name (without sequence) for
    split pairing, done after the pass. When a read gives the same
    ``(sequence, start, end)`` as both ``cigar`` and ``split`` the
    ``cigar`` one is kept; identical evidence (e.g. a CIGAR deletion seen
    in two overlapping alignments of one read) is kept once. Deletions
    longer than ``max_del`` are then dropped (large SVs or mapping
    artefacts, not TE copies).

    Args:
        bam: BAM, or CRAM when the suffix is ``.cram``; read in file order,
            no index needed.
        reference_fasta: Reference FASTA; required to decode a CRAM.
        min_mapq: Lowest MAPQ kept.
        min_del: Shortest deletion kept (merged span or reference gap).
        max_del: Longest deletion kept (None: no limit).
        merge_dist: Largest reference gap between merged CIGAR pieces.
        min_piece: Shortest ``D`` op that is a CIGAR piece.
        max_query_gap: Largest read gap or overlap of a split pair.
        stats: If given, counts ``records``, ``unmapped``, ``secondary``,
            ``no_cigar``, ``skipped_mapq``, ``cigar``, ``split`` (kept),
            ``split_duplicate`` (split evidence dropped for a matching
            CIGAR deletion), ``buffered_reads`` and ``too_long`` (distinct
            evidence longer than ``max_del``, dropped) are added.

    Returns:
        Evidence sorted by ``(sequence, start, end, read_id, kind)``.

    Raises:
        ValueError: A CRAM was given without ``reference_fasta``, or a
            record has clips inside its CIGAR.
    """
    counts = dict.fromkeys(STATS_KEYS, 0)
    path = os.fspath(bam)
    if path.lower().endswith(".cram"):
        if reference_fasta is None:
            raise ValueError(f"reading CRAM {path} needs reference_fasta")
        fh = pysam.AlignmentFile(path, "rc",
                                 reference_filename=os.fspath(reference_fasta))  # fmt: skip
    else:
        fh = pysam.AlignmentFile(path, "rb")
    # (read_id, sequence, start, end, kind) -> evidence; the highest MAPQ
    # wins when one read shows the same deletion twice.
    found: dict[tuple[str, str, int, int, str], DeletionEvidence] = {}
    buffered: dict[str, list[PlacementRecord]] = {}
    try:
        with fh:
            for seg in fh.fetch(until_eof=True):
                counts["records"] += 1
                if seg.is_unmapped:
                    counts["unmapped"] += 1
                    continue
                if seg.is_secondary:
                    counts["secondary"] += 1
                    continue
                if not seg.cigartuples:
                    counts["no_cigar"] += 1
                    continue
                if seg.mapping_quality < min_mapq:
                    counts["skipped_mapq"] += 1
                    continue
                for d in deletions_from_alignment(seg, min_del=min_del,
                                                  max_del=None,
                                                  merge_dist=merge_dist,
                                                  min_piece=min_piece):  # fmt: skip
                    _keep(found, d)
                if seg.has_tag("SA"):
                    rec = placement_from_segment(seg, "", min_ins_piece=1 << 30)
                    buffered.setdefault(seg.query_name, []).append(
                        replace(rec, sequence=None)
                    )
        counts["buffered_reads"] = len(buffered)
        for recs in buffered.values():
            for d in split_deletions(recs, min_del=min_del, max_del=None,
                                     max_query_gap=max_query_gap):  # fmt: skip
                if (d.read_id, d.sequence_id, d.start, d.end, "cigar") in found:
                    counts["split_duplicate"] += 1
                    continue
                _keep(found, d)
        out = sorted(found.values(), key=_order)
        if max_del is not None:
            kept = [d for d in out if d.end - d.start <= max_del]
            counts["too_long"] = len(out) - len(kept)
            out = kept
        counts["cigar"] = sum(d.kind == "cigar" for d in out)
        counts["split"] = len(out) - counts["cigar"]
        return out
    finally:
        if stats is not None:
            for key, value in counts.items():
                stats[key] = stats.get(key, 0) + value


@dataclass(frozen=True)
class DeletionCluster:
    """Deletion evidence from several reads at one place.

    Attributes:
        sequence_id: Reference sequence name.
        start: Lower median of the members' starts.
        end: Lower median of the members' ends.
        read_ids: Distinct member read ids, sorted.
        n_cigar: Distinct reads with ``cigar`` evidence in the cluster.
        n_split: Distinct reads with ``split`` evidence in the cluster.
    """

    sequence_id: str
    start: int
    end: int
    read_ids: tuple[str, ...]
    n_cigar: int
    n_split: int


def _make_cluster(seq: str, members: list[DeletionEvidence], starts: list[int],
                  ends: list[int]) -> DeletionCluster:  # fmt: skip
    mid = (len(members) - 1) // 2
    return DeletionCluster(
        sequence_id=seq,
        start=starts[mid],
        end=ends[mid],
        read_ids=tuple(sorted({d.read_id for d in members})),
        n_cigar=len({d.read_id for d in members if d.kind == "cigar"}),
        n_split=len({d.read_id for d in members if d.kind == "split"}),
    )


def cluster_deletions(
    evidence: Iterable[DeletionEvidence], window: int
) -> list[DeletionCluster]:
    """Cluster deletion evidence by position.

    Per sequence, evidence is sorted by ``(start, end, read_id, kind)``. A
    deletion joins the current cluster when its start is within ``window``
    of the cluster's lower-median start and its end within ``window`` of
    its lower-median end; otherwise it opens a new cluster (the current
    one is closed). The cluster span is the lower medians of its members'
    starts and ends (taken separately).

    Args:
        evidence: Deletion evidence, any order.
        window: Largest distance from the running lower medians.

    Returns:
        Clusters sorted by ``(sequence_id, start, end, read_ids)``.

    Raises:
        ValueError: If ``window`` is negative.
    """
    if window < 0:
        raise ValueError(f"window must be at least 0, got {window}")
    by_seq: dict[str, list[DeletionEvidence]] = {}
    for d in evidence:
        by_seq.setdefault(d.sequence_id, []).append(d)
    out = []
    for seq, items in by_seq.items():
        items.sort(key=_order)
        members: list[DeletionEvidence] = []
        starts: list[int] = []
        ends: list[int] = []
        for d in items:
            if members:
                mid = (len(members) - 1) // 2
                if (abs(d.start - starts[mid]) <= window
                        and abs(d.end - ends[mid]) <= window):  # fmt: skip
                    members.append(d)
                    insort(starts, d.start)
                    insort(ends, d.end)
                    continue
                out.append(_make_cluster(seq, members, starts, ends))
            members, starts, ends = [d], [d.start], [d.end]
        if members:
            out.append(_make_cluster(seq, members, starts, ends))
    out.sort(key=lambda c: (c.sequence_id, c.start, c.end, c.read_ids))
    return out


def match_copies(
    clusters: Iterable[DeletionCluster],
    copies: Iterable[RefCopy],
    *,
    min_overlap: float = MIN_OVERLAP,
) -> list[tuple[DeletionCluster, RefCopy | None]]:
    """Match deletion clusters to annotated copies by reciprocal overlap.

    A cluster matches a copy on its sequence when the overlap is at least
    ``min_overlap`` of both the cluster's and the copy's length. Every
    passing copy is matched (overlapping copies independently, so one
    deletion removing two nested copies matches both), best first: larger
    ``min(overlap / cluster length, overlap / copy length)``, then smaller
    ``copy_id``. Candidates come from a per-sequence index sorted by copy
    start: a passing copy is at most ``cluster length / min_overlap`` long
    and starts in ``[start - length / min_overlap, end - min_overlap *
    length]``, so only copies starting there are tested. A copy can be
    matched by more than one cluster.

    Args:
        clusters: Deletion clusters.
        copies: Annotated reference copies.
        min_overlap: Smallest reciprocal overlap, in ``(0, 1]``.

    Returns:
        One ``(cluster, copy)`` row per match, clusters in input order;
        ``(cluster, None)`` for a cluster matching no copy.

    Raises:
        ValueError: If ``min_overlap`` is not in ``(0, 1]``.
    """
    if not 0.0 < min_overlap <= 1.0:
        raise ValueError(f"min_overlap must be in (0, 1], got {min_overlap}")
    index: dict[str, tuple[list[int], list[RefCopy]]] = {}
    for copy in sorted(
        copies, key=lambda c: (c.sequence_id, c.start, c.end, c.copy_id)
    ):
        starts, items = index.setdefault(copy.sequence_id, ([], []))
        starts.append(copy.start)
        items.append(copy)
    out: list[tuple[DeletionCluster, RefCopy | None]] = []
    for cl in clusters:
        length = cl.end - cl.start
        starts, items = index.get(cl.sequence_id, ([], []))
        lo = bisect_left(starts, cl.start - length / min_overlap)
        hi = bisect_right(starts, cl.end - min_overlap * length)
        scored = []
        for copy in items[lo:hi]:
            ov = min(cl.end, copy.end) - max(cl.start, copy.start)
            if ov <= 0:
                continue
            score = min(ov / length, ov / (copy.end - copy.start))
            if score >= min_overlap:
                scored.append((-score, copy.copy_id, copy))
        scored.sort(key=lambda t: (t[0], t[1]))
        if scored:
            out.extend((cl, copy) for _, _, copy in scored)
        else:
            out.append((cl, None))
    return out


def _open(
    bam: str | os.PathLike[str], reference_fasta: str | os.PathLike[str] | None
) -> pysam.AlignmentFile:
    ref = None if reference_fasta is None else os.fspath(reference_fasta)
    return pysam.AlignmentFile(os.fspath(bam), reference_filename=ref)


def _ref_read_names(
    fh: pysam.AlignmentFile,
    sequence_id: str,
    start: int,
    end: int,
    *,
    flank: int,
    min_mapq: int,
    min_del: int,
    merge_dist: int,
    min_piece: int,
    alt_reads: Collection[str],
) -> set[str]:
    """Names of reads crossing ``[start, end)`` intact; see the caller.

    Raises:
        ValueError: If ``sequence_id`` is not in the alignment file.
    """
    lengths = dict(zip(fh.references, fh.lengths))
    if sequence_id not in lengths:
        raise ValueError(f"sequence {sequence_id!r} is not in {fh.filename!r}")
    lo, hi = max(0, start - flank), min(lengths[sequence_id], end + flank)
    names = set()
    for aln in fh.fetch(sequence_id, lo, hi):
        if (aln.is_unmapped or aln.is_secondary or not aln.cigartuples
                or aln.mapping_quality < min_mapq
                or aln.query_name in alt_reads
                or aln.reference_start > lo or aln.reference_end < hi):  # fmt: skip
            continue
        spans = deletion_spans(aln.cigartuples, aln.reference_start,
                               min_del=min_del, merge_dist=merge_dist,
                               min_piece=min_piece)  # fmt: skip
        if any(s < end and e > start for s, e in spans):
            continue
        names.add(aln.query_name)
    return names


def count_copy_ref_reads(
    bam: str | os.PathLike[str],
    copy: RefCopy,
    *,
    alt_reads: Collection[str],
    flank: int = REF_FLANK,
    min_mapq: int = MIN_MAPQ,
    min_del: int = MIN_DEL,
    merge_dist: int = MERGE_DIST,
    min_piece: int = MIN_PIECE,
    reference_fasta: str | os.PathLike[str] | None = None,
) -> int:
    """Count reads aligned continuously across a copy.

    A read counts when one of its alignments (primary or supplementary,
    not secondary, MAPQ >= ``min_mapq``) starts at or before ``copy.start -
    flank`` and ends at or after ``copy.end + flank`` (the window clamped to
    the sequence) and has no CIGAR deletion of at least ``min_del`` (merged
    as in :func:`deletion_spans`) overlapping ``[copy.start, copy.end)``.
    Reads in ``alt_reads`` never count. Insertions and deletions outside
    the copy do not disqualify a read. A very long copy has fewer ref reads
    (reads stopping inside it do not count).

    Args:
        bam: Coordinate-sorted, indexed BAM/CRAM.
        copy: The annotated copy.
        alt_reads: Read ids excluded (the deletion's reads).
        flank: Bases a read must align outside each copy end.
        min_mapq: Lowest MAPQ accepted.
        min_del: Shortest merged deletion that disqualifies a read.
        merge_dist: Largest reference gap between merged deletion pieces.
        min_piece: Shortest ``D`` op that is a deletion piece.
        reference_fasta: Reference FASTA; needed to read a CRAM.

    Returns:
        Number of distinct reads.

    Raises:
        ValueError: If the copy's sequence is not in the alignment file.
    """
    with _open(bam, reference_fasta) as fh:
        return len(_ref_read_names(
            fh, copy.sequence_id, copy.start, copy.end, flank=flank,
            min_mapq=min_mapq, min_del=min_del, merge_dist=merge_dist,
            min_piece=min_piece, alt_reads=alt_reads))  # fmt: skip


def genotype_absences(
    matches: Sequence[tuple[DeletionCluster, RefCopy | None]],
    bam: str | os.PathLike[str],
    *,
    reference_fasta: str | os.PathLike[str] | None = None,
    flank: int = REF_FLANK,
    min_mapq: int = MIN_MAPQ,
    min_del: int = MIN_DEL,
    merge_dist: int = MERGE_DIST,
    min_piece: int = MIN_PIECE,
    error_rate: float = ERROR_RATE,
    somatic_af: float = SOMATIC_AF,
    min_depth: int = MIN_DEPTH,
    stats: dict[str, int] | None = None,
) -> list[RefAbsence]:
    """Genotype each matched (cluster, copy) row and each unmatched cluster.

    Alt reads are the cluster's distinct reads; ref reads are counted as in
    :func:`count_copy_ref_reads` over the copy, excluding alt reads. AF =
    alt / (alt + ref) (0.0 at depth 0) with :func:`wilson_interval`; the
    class is :func:`classify` of ``(alt, alt + ref)`` with
    ``somatic_insertion`` reported as ``somatic_loss``. An unmatched
    cluster (copy None) gets ref reads counted over the cluster span as if
    it were a copy, so its AF is still meaningful, but class
    ``unannotated_deletion``, ``genotype_lr`` 0.0 and ``.``/0 copy fields.
    Regions are read from one open file in ``(sequence, start)`` order.

    Args:
        matches: Rows from :func:`match_copies`.
        bam: Coordinate-sorted, indexed BAM/CRAM of the sample.
        reference_fasta: Reference FASTA; needed to read a CRAM.
        flank: Bases a ref read must align outside each copy end.
        min_mapq: Lowest MAPQ of a ref read.
        min_del: Shortest merged deletion that disqualifies a ref read.
        merge_dist: Largest reference gap between merged deletion pieces.
        min_piece: Shortest ``D`` op that is a deletion piece.
        error_rate: Per-read error rate for :func:`classify`.
        somatic_af: Somatic allele fraction for :func:`classify`.
        min_depth: Fewest reads to classify; below it the class is ``other``.
        stats: If given, filled with ``absences`` (rows), ``depth_zero``,
            ``low_depth`` (depth below ``min_depth``) and a count per class.

    Returns:
        One :class:`RefAbsence` per row, in the input order.

    Raises:
        ValueError: If a parameter fails :func:`check_params`, or a
            sequence is not in the alignment file.
    """
    check_params(error_rate=error_rate, somatic_af=somatic_af,
                 min_depth=min_depth, min_mapq=min_mapq)  # fmt: skip

    def region(i: int) -> tuple[str, int, int]:
        cl, copy = matches[i]
        if copy is None:
            return (cl.sequence_id, cl.start, cl.end)
        return (copy.sequence_id, copy.start, copy.end)

    refs = [0] * len(matches)
    with _open(bam, reference_fasta) as fh:
        for i in sorted(range(len(matches)), key=region):
            seq, start, end = region(i)
            refs[i] = len(_ref_read_names(
                fh, seq, start, end, flank=flank, min_mapq=min_mapq,
                min_del=min_del, merge_dist=merge_dist, min_piece=min_piece,
                alt_reads=set(matches[i][0].read_ids)))  # fmt: skip
    counts = dict.fromkeys(("absences", "depth_zero", "low_depth",
                            *ABSENCE_GENOTYPES), 0)  # fmt: skip
    out = []
    for (cl, copy), ref in zip(matches, refs):
        alt = len(cl.read_ids)
        depth = alt + ref
        low, high = wilson_interval(alt, depth)
        cls, margin = classify(alt, depth, error_rate=error_rate,
                               somatic_af=somatic_af, min_depth=min_depth)  # fmt: skip
        if cls == "somatic_insertion":
            cls = "somatic_loss"
        if copy is None:
            cls, margin = UNANNOTATED, 0.0
            cid = fam = name = strand = NO_COPY
            cstart = cend = 0
        else:
            cid, fam, name, strand = copy.copy_id, copy.family, copy.name, copy.strand
            cstart, cend = copy.start, copy.end
        out.append(RefAbsence(
            copy_id=cid, family=fam, name=name, sequence_id=cl.sequence_id,
            copy_start=cstart, copy_end=cend, strand=strand,
            del_start=cl.start, del_end=cl.end, alt_reads=alt, ref_reads=ref,
            allele_fraction=alt / depth if depth else 0.0, af_low=low,
            af_high=high, genotype=cls, genotype_lr=margin,
            n_cigar=cl.n_cigar, n_split=cl.n_split,
        ))  # fmt: skip
        counts["absences"] += 1
        counts["depth_zero"] += depth == 0
        counts["low_depth"] += depth < min_depth
        counts[cls] += 1
    if stats is not None:
        stats.update(counts)
    return out


def best_per_copy(rows: Iterable[RefAbsence]) -> list[RefAbsence]:
    """Keep one row per annotated copy when several clusters matched it.

    Among the rows of one ``copy_id`` the kept row has the most alt reads;
    ties go to the larger reciprocal overlap of the deletion and the copy
    (``min(overlap / deletion length, overlap / copy length)``), then the
    smaller ``del_start``. Unannotated rows (copy id ``.``) are all kept.

    Args:
        rows: Rows from :func:`genotype_absences`.

    Returns:
        The kept rows in their input order.
    """
    rows = list(rows)

    def rank(r: RefAbsence) -> tuple[int, float, int]:
        ov = min(r.del_end, r.copy_end) - max(r.del_start, r.copy_start)
        recip = max(0, ov) / max(r.del_end - r.del_start, r.copy_end - r.copy_start)
        return (r.alt_reads, recip, -r.del_start)

    best: dict[str, int] = {}
    for i, r in enumerate(rows):
        if r.copy_id == NO_COPY:
            continue
        if r.copy_id not in best or rank(r) > rank(rows[best[r.copy_id]]):
            best[r.copy_id] = i
    keep = set(best.values())
    return [r for i, r in enumerate(rows) if r.copy_id == NO_COPY or i in keep]
