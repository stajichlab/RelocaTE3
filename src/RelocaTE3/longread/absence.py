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
clusters match one copy :func:`merge_per_copy` merges them into one row.

Coordinates are 0-based half-open on the reference; query coordinates are
in read orientation and count hard clips (as in
:class:`~RelocaTE3.longread.model.PlacementRecord`).

L7 (2026-12-09): unannotated deletions (clusters matching no copy) are no
longer genotyped; lr-export never writes them. Their rows keep class
``unannotated_deletion`` with zero counts, and lr-absence records
``unannotated_genotyped=no`` in the table's schema line so they are not
mistaken for measured values (a table without the key predates L7, when
they were genotyped; see :func:`~RelocaTE3.longread.tables.read_ref_absences`).
"""

from __future__ import annotations

import logging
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

log = logging.getLogger(__name__)

MIN_MAPQ = 20
MIN_DEL = 50
MAX_DEL = 50_000
MERGE_DIST = 20
MIN_PIECE = 10
MAX_QUERY_GAP = 50
MIN_OVERLAP = 0.8
KINDS = ("cigar", "split")
#: Slack on the float bounds of the copy index in :func:`match_copies`.
_EPS = 1e-9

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
        read_length: Read length including hard and soft clips (0 when
            unknown); used to decide which alt reads could have been ref
            reads (:func:`genotype_absences`).
    """

    read_id: str
    sequence_id: str
    start: int
    end: int
    kind: str
    mapq: int
    read_length: int = 0

    def __post_init__(self) -> None:
        """Reject an empty interval or an unknown kind.

        Raises:
            ValueError: If ``end <= start``, ``start < 0``, ``kind`` is
                not ``cigar``/``split`` or ``read_length`` is negative.
        """
        if self.start < 0 or self.end <= self.start:
            raise ValueError(f"read {self.read_id}: bad deletion "
                             f"[{self.start}, {self.end})")  # fmt: skip
        if self.kind not in KINDS:
            raise ValueError(f"read {self.read_id}: kind {self.kind!r} not in "
                             f"{KINDS}")  # fmt: skip
        if self.read_length < 0:
            raise ValueError(f"read {self.read_id}: negative read_length "
                             f"{self.read_length}")  # fmt: skip


def _keep(
    found: dict[tuple[str, str, int, int, str], DeletionEvidence],
    d: DeletionEvidence,
) -> None:
    key = (d.read_id, d.sequence_id, d.start, d.end, d.kind)
    if key not in found or d.mapq > found[key].mapq:
        found[key] = d


def _order(d: DeletionEvidence) -> tuple[str, int, int, str, str]:
    return (d.sequence_id, d.start, d.end, d.read_id, d.kind)


def _open(
    bam: str | os.PathLike[str], reference_fasta: str | os.PathLike[str] | None
) -> pysam.AlignmentFile:
    """Open a BAM/CRAM (format detected by pysam).

    A ``.cram`` needs ``reference_fasta``: without it htslib would look the
    reference up by MD5, possibly over the network.

    Raises:
        ValueError: A ``.cram`` without ``reference_fasta``.
    """
    path = os.fspath(bam)
    if path.lower().endswith(".cram") and reference_fasta is None:
        raise ValueError(f"reading CRAM {path} needs reference_fasta")
    ref = None if reference_fasta is None else os.fspath(reference_fasta)
    return pysam.AlignmentFile(path, reference_filename=ref)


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
    length = aln.infer_read_length() or 0
    return [
        DeletionEvidence(
            aln.query_name,
            aln.reference_name,
            s,
            e,
            "cigar",
            aln.mapping_quality,
            length,
        )  # fmt: skip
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
        lower of the pair's, the read length the larger of the pair's.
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
                                        end, "split", min(a.mapq, b.mapq),
                                        max(a.read_length, b.read_length)))  # fmt: skip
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
        reference_fasta: Reference FASTA; required for a ``.cram``.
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
    fh = _open(bam, reference_fasta)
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

    One evidence kind per read: a read with both ``cigar`` and ``split``
    evidence in the cluster counts as ``cigar`` (the more precise one), so
    ``n_cigar + n_split`` is the number of reads.

    Attributes:
        sequence_id: Reference sequence name.
        start: Lower median of the members' starts.
        end: Lower median of the members' ends.
        read_ids: Distinct member read ids, sorted.
        kinds: Evidence kind of each read, parallel to ``read_ids``.
        read_lengths: Read length of each read (incl. clips), parallel to
            ``read_ids``.
    """

    sequence_id: str
    start: int
    end: int
    read_ids: tuple[str, ...]
    kinds: tuple[str, ...]
    read_lengths: tuple[int, ...]

    def __post_init__(self) -> None:
        """Reject parallel tuples of other lengths or an unknown kind.

        Raises:
            ValueError: If ``kinds`` or ``read_lengths`` does not have one
                entry per read, or a kind is not ``cigar``/``split``.
        """
        n = len(self.read_ids)
        if len(self.kinds) != n or len(self.read_lengths) != n:
            raise ValueError(f"cluster {self.sequence_id}:{self.start}: kinds "
                             f"and read_lengths need {n} entries, got "
                             f"{len(self.kinds)} and {len(self.read_lengths)}")  # fmt: skip
        bad = set(self.kinds) - set(KINDS)
        if bad:
            raise ValueError(f"cluster {self.sequence_id}:{self.start}: kind "
                             f"{sorted(bad)} not in {KINDS}")  # fmt: skip

    @property
    def n_cigar(self) -> int:
        """Reads whose evidence is ``cigar``."""
        return self.kinds.count("cigar")

    @property
    def n_split(self) -> int:
        """Reads whose evidence is ``split`` only."""
        return self.kinds.count("split")


def _cluster_of(seq: str, start: int, end: int,
                reads: dict[str, tuple[str, int]]) -> DeletionCluster:  # fmt: skip
    ids = tuple(sorted(reads))
    return DeletionCluster(seq, start, end, ids,
                           tuple(reads[r][0] for r in ids),
                           tuple(reads[r][1] for r in ids))  # fmt: skip


def _read_facts(members: Iterable[DeletionEvidence]) -> dict[str, tuple[str, int]]:
    """Read id -> (kind, length): ``cigar`` if any, the largest length."""
    facts: dict[str, tuple[str, int]] = {}
    for d in members:
        kind, length = facts.get(d.read_id, ("split", 0))
        if d.kind == "cigar":
            kind = "cigar"
        facts[d.read_id] = (kind, max(length, d.read_length))
    return facts


class _Open:
    """A cluster being built: members and their sorted starts and ends."""

    def __init__(self, d: DeletionEvidence) -> None:
        self.members = [d]
        self.starts = [d.start]
        self.ends = [d.end]

    def medians(self) -> tuple[int, int]:
        mid = (len(self.members) - 1) // 2
        return self.starts[mid], self.ends[mid]

    def add(self, d: DeletionEvidence) -> None:
        self.members.append(d)
        insort(self.starts, d.start)
        insort(self.ends, d.end)

    def close(self, seq: str) -> DeletionCluster:
        start, end = self.medians()
        return _cluster_of(seq, start, end, _read_facts(self.members))


def cluster_deletions(
    evidence: Iterable[DeletionEvidence], window: int
) -> list[DeletionCluster]:
    """Cluster deletion evidence by position.

    Per sequence, evidence is sorted by ``(start, end, read_id, kind)`` and
    several clusters stay open at once, so a deletion with a different end
    (noise, or a nested allele) sorting among an event's starts does not
    split the event. For each deletion: open clusters whose lower-median
    start is more than ``window`` below its start are closed (no later
    deletion can join them); it then joins the open cluster whose
    lower-median start is within ``window`` of its start and whose
    lower-median end is nearest its end, within ``window`` (ties: the
    earliest opened); otherwise it opens a new cluster. The cluster span
    is the lower medians of its members' starts and ends (taken
    separately); per read, one evidence kind is kept (see
    :class:`DeletionCluster`).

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
        live: list[_Open] = []
        for d in items:
            keep = []
            for c in live:
                if c.medians()[0] < d.start - window:
                    out.append(c.close(seq))
                else:
                    keep.append(c)
            live = keep
            best: _Open | None = None
            best_gap = 0
            for c in live:
                ms, me = c.medians()
                gap = abs(d.end - me)
                if (
                    abs(d.start - ms) <= window
                    and gap <= window
                    and (best is None or gap < best_gap)
                ):
                    best, best_gap = c, gap
            if best is None:
                live.append(_Open(d))
            else:
                best.add(d)
        out.extend(c.close(seq) for c in live)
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
    length]`` (with 1e-9 slack for float rounding, as on the score), so
    only copies starting there are tested. A copy can be matched by more
    than one cluster (see :func:`merge_per_copy`).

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
        lo = bisect_left(starts, cl.start - length / min_overlap - _EPS)
        hi = bisect_right(starts, cl.end - min_overlap * length + _EPS)
        scored = []
        for copy in items[lo:hi]:
            ov = min(cl.end, copy.end) - max(cl.start, copy.start)
            if ov <= 0:
                continue
            score = min(ov / length, ov / (copy.end - copy.start))
            if score >= min_overlap - _EPS:
                scored.append((-score, copy.copy_id, copy))
        scored.sort(key=lambda t: (t[0], t[1]))
        if scored:
            out.extend((cl, copy) for _, _, copy in scored)
        else:
            out.append((cl, None))
    return out


def _window(lengths: dict[str, int], sequence_id: str, start: int, end: int,
            flank: int, filename: object) -> tuple[int, int]:  # fmt: skip
    """``[start - flank, end + flank)`` clamped to the sequence.

    Raises:
        ValueError: If ``sequence_id`` is not in the alignment file.
    """
    if sequence_id not in lengths:
        raise ValueError(f"sequence {sequence_id!r} is not in {filename!r}")
    return max(0, start - flank), min(lengths[sequence_id], end + flank)


def _ref_read_names(
    fh: pysam.AlignmentFile,
    lengths: dict[str, int],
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
    lo, hi = _window(lengths, sequence_id, start, end, flank, fh.filename)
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
    (reads stopping inside it do not count); a copy longer than the reads
    has none, and in :func:`genotype_absences` no eligible alt reads
    either, so its row is ``other`` with the evidence only in
    ``alt_reads_raw``.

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
        lengths = dict(zip(fh.references, fh.lengths))
        return len(_ref_read_names(
            fh, lengths, copy.sequence_id, copy.start, copy.end, flank=flank,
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
    min_unannotated_support: int = 1,
    stats: dict[str, int] | None = None,
) -> list[RefAbsence]:
    """Genotype each matched (cluster, copy) row and each unmatched cluster.

    An unmatched cluster (copy None) with fewer than
    ``min_unannotated_support`` distinct reads is dropped before any ref
    reads are counted (``lr-absence`` passes the read type's
    ``default_min_support``); matched rows are never dropped.

    Ref reads are counted as in :func:`count_copy_ref_reads` over the copy,
    excluding all the cluster's reads. A ref read must span the copy plus
    ``flank`` on each side (the window clamped to the sequence), while an
    alt read only has to cross the junction, so for a long copy short reads
    would bias the AF towards the deletion: only alt reads at least as long
    as that window (read length incl. clips) are counted (``alt_reads``);
    ``alt_reads_raw`` is all the cluster's distinct reads. Known limit:
    eligibility uses read length only, but an eligible alt read can sit
    anywhere across the junction while a ref read of length ``L`` has only
    ``L - window + 1`` start positions, so for a copy near read length a
    heterozygous AF still runs high (modelled at 30x: expected het AF about
    0.62 at 6 kb, 0.68-0.77 at 10-10.4 kb; het called homozygous about 2%
    at 6 kb, 12-28% at 10.4 kb). Follow-up: a per-copy expected het AF
    from the read lengths. AF =
    alt / (alt + ref) (0.0 at depth 0) with :func:`wilson_interval`; the
    class is :func:`classify` of ``(alt, alt + ref)`` with
    ``somatic_insertion`` reported as ``somatic_loss``. An unmatched
    cluster (copy None) is not genotyped (L7: lr-export never writes it,
    and on a real genome they are most rows): no region of the BAM is read
    for it, and its row has class ``unannotated_deletion`` (the marker),
    0 ``alt_reads``/``ref_reads``, 0.0 AF, interval and ``genotype_lr``,
    and ``.``/0 copy fields; its evidence stays in ``alt_reads_raw``,
    ``n_cigar``, ``n_split`` and the deletion span. Matched rows' regions
    are read from one open file in ``(sequence, start)`` order.
    ``n_cigar``/``n_split`` count all the cluster's reads. A copy longer
    than every read leaves neither alt nor ref reads eligible (depth 0):
    class ``other``, the evidence only in ``alt_reads_raw``.

    Args:
        matches: Rows from :func:`match_copies` (after
            :func:`merge_per_copy`).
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
        min_unannotated_support: Fewest distinct reads of an unmatched
            cluster for it to get a row (default 1: every one).
        stats: If given, ``absences`` (rows), ``genotyped`` (matched rows)
            and ``not_genotyped`` (unannotated rows), then over genotyped
            rows ``depth_zero``, ``low_depth`` (depth below ``min_depth``)
            and ``alt_ineligible`` (alt reads too short to be ref reads),
            ``unannotated_dropped`` (unmatched clusters below
            ``min_unannotated_support``) and a count per class are added.

    Returns:
        One :class:`RefAbsence` per row not dropped, in the input order.

    Raises:
        ValueError: If a parameter fails :func:`check_params`,
            ``min_unannotated_support`` is below 1, or the sequence of a
            row matched to a copy is not in the alignment file (unmatched
            rows are not genotyped, so their sequence is never looked up).
    """
    check_params(error_rate=error_rate, somatic_af=somatic_af,
                 min_depth=min_depth, min_mapq=min_mapq)  # fmt: skip
    if min_unannotated_support < 1:
        raise ValueError("min_unannotated_support must be at least 1, got "
                         f"{min_unannotated_support}")  # fmt: skip
    n_in = len(matches)
    matches = [(cl, copy) for cl, copy in matches
               if copy is not None
               or len(set(cl.read_ids)) >= min_unannotated_support]  # fmt: skip
    dropped = n_in - len(matches)

    # Only matched copies are genotyped (one BAM region each).
    todo = {i: copy for i, (_, copy) in enumerate(matches) if copy is not None}

    def region(i: int) -> tuple[str, int, int]:
        copy = todo[i]
        return (copy.sequence_id, copy.start, copy.end)

    refs = [0] * len(matches)
    need = [0] * len(matches)
    log.info("lr-absence: genotyped %d copy rows, %d unannotated deletion "
             "rows not genotyped", len(todo), len(matches) - len(todo))  # fmt: skip
    with _open(bam, reference_fasta) as fh:
        lengths = dict(zip(fh.references, fh.lengths))
        for i in sorted(todo, key=region):
            seq, start, end = region(i)
            lo, hi = _window(lengths, seq, start, end, flank, fh.filename)
            need[i] = hi - lo
            refs[i] = len(_ref_read_names(
                fh, lengths, seq, start, end, flank=flank, min_mapq=min_mapq,
                min_del=min_del, merge_dist=merge_dist, min_piece=min_piece,
                alt_reads=set(matches[i][0].read_ids)))  # fmt: skip
    counts = dict.fromkeys(("absences", "genotyped", "not_genotyped",
                            "depth_zero", "low_depth", "alt_ineligible",
                            "unannotated_dropped", *ABSENCE_GENOTYPES), 0)  # fmt: skip
    counts["unannotated_dropped"] = dropped
    out = []
    for (cl, copy), ref, n in zip(matches, refs, need):
        raw = len(cl.read_ids)
        if copy is None:
            out.append(RefAbsence(
                copy_id=NO_COPY, family=NO_COPY, name=NO_COPY,
                sequence_id=cl.sequence_id, copy_start=0, copy_end=0,
                strand=NO_COPY, del_start=cl.start, del_end=cl.end,
                alt_reads=0, alt_reads_raw=raw, ref_reads=0,
                allele_fraction=0.0, af_low=0.0, af_high=0.0,
                genotype=UNANNOTATED, genotype_lr=0.0, n_cigar=cl.n_cigar,
                n_split=cl.n_split,
            ))  # fmt: skip
            counts["absences"] += 1
            counts["not_genotyped"] += 1
            counts[UNANNOTATED] += 1
            continue
        alt = sum(length >= n for length in cl.read_lengths)
        depth = alt + ref
        low, high = wilson_interval(alt, depth)
        cls, margin = classify(alt, depth, error_rate=error_rate,
                               somatic_af=somatic_af, min_depth=min_depth)  # fmt: skip
        if cls == "somatic_insertion":
            cls = "somatic_loss"
        out.append(RefAbsence(
            copy_id=copy.copy_id, family=copy.family, name=copy.name,
            sequence_id=cl.sequence_id, copy_start=copy.start,
            copy_end=copy.end, strand=copy.strand,
            del_start=cl.start, del_end=cl.end, alt_reads=alt,
            alt_reads_raw=raw, ref_reads=ref,
            allele_fraction=alt / depth if depth else 0.0, af_low=low,
            af_high=high, genotype=cls, genotype_lr=margin,
            n_cigar=cl.n_cigar, n_split=cl.n_split,
        ))  # fmt: skip
        counts["absences"] += 1
        counts["genotyped"] += 1
        counts["depth_zero"] += depth == 0
        counts["low_depth"] += depth < min_depth
        counts["alt_ineligible"] += raw - alt
        counts[cls] += 1
    if stats is not None:
        for key, value in counts.items():
            stats[key] = stats.get(key, 0) + value
    return out


def _overlap_score(cl: DeletionCluster, copy: RefCopy) -> float:
    ov = min(cl.end, copy.end) - max(cl.start, copy.start)
    return max(0, ov) / max(cl.end - cl.start, copy.end - copy.start)


def merge_per_copy(
    matches: Iterable[tuple[DeletionCluster, RefCopy | None]],
) -> list[tuple[DeletionCluster, RefCopy | None]]:
    """Merge the clusters matched to one copy into one row.

    Several clusters can match one copy (e.g. CIGAR and split evidence with
    breakpoints more than a window apart). Their rows become one: reads are
    the union (a read's kind is ``cigar`` if it is ``cigar`` in any of the
    clusters; its length the largest), and the span is that of the cluster
    with the most reads (ties: larger reciprocal overlap with the copy,
    then smaller start, then smaller end). Run it before
    :func:`genotype_absences`, so ref reads exclude every merged alt read.
    Rows of different copies stay apart, so one cluster matching two
    nested copies still gives two rows; unmatched rows are kept as they
    are.

    Args:
        matches: Rows from :func:`match_copies`.

    Returns:
        One row per copy (at its first row's position) and every unmatched
        row, in input order.
    """
    rows = list(matches)
    groups: dict[str, list[DeletionCluster]] = {}
    for cl, copy in rows:
        if copy is not None:
            groups.setdefault(copy.copy_id, []).append(cl)
    out: list[tuple[DeletionCluster, RefCopy | None]] = []
    done: set[str] = set()
    for cl, copy in rows:
        if copy is None:
            out.append((cl, None))
            continue
        if copy.copy_id in done:
            continue
        done.add(copy.copy_id)
        group = groups[copy.copy_id]
        if len(group) == 1:
            out.append((cl, copy))
            continue
        span = min(group, key=lambda c: (-len(c.read_ids),
                                         -_overlap_score(c, copy), c.start, c.end))  # fmt: skip
        facts: dict[str, tuple[str, int]] = {}
        for c in group:
            for rid, kind, length in zip(c.read_ids, c.kinds, c.read_lengths):
                old_kind, old_len = facts.get(rid, ("split", 0))
                facts[rid] = ("cigar" if "cigar" in (kind, old_kind) else "split",
                              max(length, old_len))  # fmt: skip
        out.append((_cluster_of(span.sequence_id, span.start, span.end, facts),
                    copy))  # fmt: skip
    return out
