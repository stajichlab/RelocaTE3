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

Coordinates are 0-based half-open on the reference; query coordinates are
in read orientation and count hard clips (as in
:class:`~RelocaTE3.longread.model.PlacementRecord`).
"""

from __future__ import annotations

import os
from collections.abc import Iterable
from dataclasses import dataclass, replace

import pysam

from RelocaTE3.longread.model import PlacementRecord
from RelocaTE3.longread.placements import placement_from_segment

MIN_MAPQ = 20
MIN_DEL = 50
MERGE_DIST = 20
MIN_PIECE = 10
MAX_QUERY_GAP = 50

STATS_KEYS = (
    "records", "unmapped", "secondary", "no_cigar", "skipped_mapq", "cigar",
    "split", "split_duplicate", "buffered_reads",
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


def deletions_from_alignment(
    aln: pysam.AlignedSegment,
    *,
    min_del: int = MIN_DEL,
    merge_dist: int = MERGE_DIST,
    min_piece: int = MIN_PIECE,
) -> list[DeletionEvidence]:
    """CIGAR deletions of one alignment (no flag or MAPQ checks here).

    Args:
        aln: A mapped alignment with a CIGAR.
        min_del: Shortest merged span kept.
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
        for s, e in spans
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
    in two overlapping alignments of one read) is kept once.

    Args:
        bam: BAM, or CRAM when the suffix is ``.cram``; read in file order,
            no index needed.
        reference_fasta: Reference FASTA; required to decode a CRAM.
        min_mapq: Lowest MAPQ kept.
        min_del: Shortest deletion kept (merged span or reference gap).
        merge_dist: Largest reference gap between merged CIGAR pieces.
        min_piece: Shortest ``D`` op that is a CIGAR piece.
        max_query_gap: Largest read gap or overlap of a split pair.
        stats: If given, counts ``records``, ``unmapped``, ``secondary``,
            ``no_cigar``, ``skipped_mapq``, ``cigar``, ``split`` (kept),
            ``split_duplicate`` (split evidence dropped for a matching
            CIGAR deletion) and ``buffered_reads`` are added.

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
            for d in split_deletions(recs, min_del=min_del,
                                     max_query_gap=max_query_gap):  # fmt: skip
                if (d.read_id, d.sequence_id, d.start, d.end, "cigar") in found:
                    counts["split_duplicate"] += 1
                    continue
                _keep(found, d)
        out = sorted(found.values(), key=_order)
        counts["cigar"] = sum(d.kind == "cigar" for d in out)
        counts["split"] = len(out) - counts["cigar"]
        return out
    finally:
        if stats is not None:
            for key, value in counts.items():
                stats[key] = stats.get(key, 0) + value
