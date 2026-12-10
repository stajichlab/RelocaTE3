"""Long-read placement: exact breakpoints and TSDs from a consensus (L4).

Rules (measured on the small Chr3 panel, 20x, 196 matched calls per
platform; plans/2026-11-26-long-read-l4-plan.md):

1. Segments (:func:`spanning_segments`): for every ``INS``/``SPLIT_INS``
   signature with at least ``flank`` bases of read flank on both sides, the
   segment is ``left_flank[-flank:] + sequence + right_flank[:flank]``
   (reference-forward). One segment per read: its longest insert (ties: the
   smallest ``signature_id``). The first ``max_reads`` reads by ``read_id``
   are kept, in ``read_id`` order. ``CLIP`` signatures never give segments.
2. Consensus of the segments (one segment is used as is).
3. Junction pieces (:func:`junction_pieces`): the first and last
   ``flank + j`` bases of the consensus, each a flank plus ``j`` bases of
   insert, with ``j = min(JUNCTION_INSERT, max(0, cons_len - 2 * flank))``
   so a piece never reaches the far flank (an insert under 100 bp would
   otherwise align the left piece through the right flank).
4. Junction choice (:func:`pick_junction`): ``+`` strand hits on the call's
   sequence whose junction end lies within ``WINDOW`` bp (inclusive) of the
   call position: ``t_end`` for the left piece, ``t_start`` for the right.
   Left: smallest ``q_start``, then largest ``q_end``; right: largest
   ``q_end``, then smallest ``q_start`` (remaining ties: first given).
   Hits with MAPQ > 0 are preferred; MAPQ 0 hits are used only when no
   qualifying hit has MAPQ > 0.
5. TE span (:func:`insert_hits`, :func:`te_span`): only TE-library hits of
   the consensus that overlap the insert ``[flank, cons_len - flank)``
   count (a library TE already in the reference next to the site lies in a
   flank and must not); the span is ``(min query_start, max query_end)``
   of those hits, not clipped: the read aligner may put the insertion a few
   bases off the true junction, so the TE can run past the nominal flank
   boundary, and clipping it there lost 1-2 bp of trimming (HiFi exact
   TSDs were 149 of 196 clipped, 187 unclipped, on the panel).
6. Geometry (:func:`breakpoint_and_tsd`): the breakpoint is the left hit's
   ``t_end``; the right side starts at the right hit's ``t_start``.
   Alignments overshoot into the TE when its end bases match the flanking
   reference, so both are trimmed to the TE span: if the TE start lies in
   the left hit's query range (``q_start <= tqs < q_end``), the breakpoint
   moves back by ``q_end - tqs``; if the TE end lies in the right hit's
   range in consensus coordinates (``rq0 < tqe <= rq1``, ``rq = cons_len -
   q_len + q``), the right start moves forward by ``tqe - rq0``. Without a
   TE span nothing is trimmed. The breakpoint is clamped at 0. If the
   right start is more than ``MAX_TSD`` bp before or after the breakpoint
   (an implausible TSD or a large target-site deletion) the junctions are
   inconsistent and there is no placement, unless the call is split
   (rule 13). TSD =
   reference[right_start:breakpoint], upper-cased with every non-ACGT base
   written as ``N``; "" when ``right_start >= breakpoint``. Trimming lifts
   exact breakpoints from 72 % to 97 % and exact TSDs from 49 % to 94 % on
   the panel.

Run (:func:`place_calls`):

7. A call's signatures are the union of its clusters' ``signature_ids``.
   ``CLIP_ONLY`` calls are placed from their clips (rules 15-18). Other
   calls: two or more segments give a ``CONSENSUS``, one a ``SINGLE_READ``
   (the segment itself), none ``UNPLACED``.
8. One minimap2 run aligns every junction piece (``<call_id>|L``,
   ``<call_id>|R``; clip pieces ``<call_id>|CL``, ``<call_id>|CR``) to the
   genome with :data:`JUNCTION_MINIMAP2_ARGS`; one run aligns every
   consensus (named by ``call_id``; clip consensuses ``<call_id>|SL``,
   ``<call_id>|SR``) to the TE library with the L3 flags
   (:func:`annotate.te_minimap2_command`).
9. A call whose left or right piece has no qualifying hit (rule 4) is
   ``UNPLACED`` like a call without segments: the call position, empty TSD
   and TE sequence, zero lengths; it is counted as ``junction_unaligned``.
   A call whose junctions are inconsistent (rule 6) is ``UNPLACED`` the
   same way and counted as ``junction_inconsistent``.
10. Placed sites: ``insert_length`` is the TE span's length (``end -
    start``, rule 5; 0 without a span) and ``te_sequence`` the consensus
    over that span; ``families`` are the
    families of the insert hits (rule 5) in query order with consecutive
    repeats merged (:func:`families_in_order`), more than one being a
    nested insert (counted as ``nested``). A consensus with no insert
    hit keeps the call family (none for ``NO_HIT``) and an empty
    ``te_sequence`` and is counted as ``te_unannotated``; a TSD with an
    ``N`` is counted as ``tsd_ambiguous``. Unplaced sites carry the call
    family (none for ``NO_HIT``).
11. Sites are ordered by ``(reference_id, sequence_id, breakpoint,
    call_id)``; ``site_id`` is ``{reference_id}:{sequence_id}:{breakpoint}``
    with ``.1``, ``.2`` ... on repeats in that order. ``split_from`` is ""
    except on the parts of a split call (rule 13).

Composite inserts (reads crossing two adjacent insertions carry one
insert ``A + reference[p1 - L1 : p2] + B``; the uncovered gap between the
TE pieces is a reference copy):

12. TE pieces (:func:`te_pieces`): the insert hits (rule 5) ordered by
    ``(query_start, query_end, family)``, grouped into maximal runs of one
    family; a hit joins the current piece when it has its family and
    starts at most ``PIECE_JOIN`` (10) bp after its end or overlaps it.
13. Split (:func:`split_composite`, before rule 6's ``MAX_TSD`` check, so
    pairs over 50 bp apart are not lost as inconsistent): for consecutive
    pieces with an uncovered gap ``g = cons[P1.end : P2.start]`` of at
    least ``MIN_GAP`` (10) bp, ``g`` is searched next to the breakpoint
    of the part it would end (``bp`` for the first found gap, then ``s +
    len(g)`` of the previous found gap): a match must start within
    ``MAX_TSD`` bp of it, i.e. lie in ``[prev - MAX_TSD, prev + MAX_TSD +
    len(g))`` (:func:`locate_gap`). The leftmost exact match
    (case-insensitive) wins; for gaps of at least ``GAP_HAMMING_MIN``
    (20) bp, else the match with the fewest mismatches at the same length,
    leftmost on ties, if at most ``GAP_MAX_MISMATCH`` (10 %) of
    ``len(g)``; shorter gaps need an exact match (a far or chance copy
    must not split). A gap found at ``s`` ends one part and starts the next:
    the pieces between found gaps form the parts. With ``bp`` and ``rs``
    the left breakpoint and right start trimmed as in rule 6
    (:func:`junction_ends`), the first part's breakpoint is ``bp`` and
    each later part's is ``s + len(g)`` of the gap before it; each part's
    right anchor is ``s`` of the gap after it, the last part's ``rs``.
    TSD = ``reference[anchor : breakpoint]`` ("" when ``anchor >=
    breakpoint``); if the part breakpoints do not strictly increase, or
    any anchor is more than ``MAX_TSD`` bp from its breakpoint, the call
    is not split. Each part keeps the call's
    placement, tier, filters and counts, takes the families of its
    pieces in order (runs merged), ``te_sequence = cons[first piece
    start : last piece end]``, ``insert_length`` that slice's length,
    ``consensus_length`` the full consensus and ``split_from`` the call
    id; the call is counted once as ``composite_split``. No found gap: one
    site by rules 6 and 10 (a nested insert when its families differ).
14. Duplicates (:func:`dedup_sites`, run last, after splitting and after
    rule 19 when copies are given, so a site flagged ``ref_te_boundary``
    is no longer PASS and cannot win): PASS
    sites on the same ``(reference_id, sequence_id)`` with the same family
    (the first of ``families``, else the call family) are visited in
    ``(breakpoint, site_id)`` order; a site within ``merge_window`` bp
    (inclusive) of the group's kept site is the same insertion. The one
    with more reads (``call.n_reads``) is kept; ties go to a placed site
    (``CONSENSUS`` or ``SINGLE_READ``) over ``UNPLACED``/``ONE_SIDED``,
    then to the smaller ``site_id`` (string order). A group keeps a list
    of kept sites; each site is compared with the nearest kept site
    within ``merge_window`` bp (inclusive; ties: smaller ``site_id``)
    that does not stand for its own split call. The loser gets
    ``FilterReason.DUPLICATE`` added to its call's filters; the winner
    takes the loser's place in the list. Parts of one split call (the
    same non-empty ``split_from``, rule 13) are separate insertions: a
    kept site stands for the split calls of every part it kept or beat,
    and a part is never compared with a kept site that stands for its own
    call, so a site that beats one part never removes that part's
    siblings. Parts of one call may therefore end with different
    filters. Sites that are not PASS are never touched. Order and
    ``site_id`` stay; marked sites are counted as ``duplicate``.

Clip-only calls (reads that end inside the TE; the insert is never seen
whole):

15. Sides (:func:`clip_segments`): the left side (the insertion's left
    junction) comes from ``CLIP`` signatures clipped ``RIGHT``, segment
    ``left_flank[-FLANK:] + sequence[:CLIP_TAKE]`` (300); the right side
    from ``LEFT`` clips, ``sequence[-CLIP_TAKE:] + right_flank[:FLANK]``.
    A clip needs at least ``MIN_CLIP`` (100) clipped bases and ``FLANK``
    inner-flank bases. One segment per read (its longest clip; ties: the
    smallest ``signature_id``), the first ``MAX_READS`` reads by
    ``read_id``. Each side with segments gets a consensus (rule 2).
16. Pieces (:func:`clip_piece`): the left consensus's first ``FLANK +
    JUNCTION_INSERT`` bases, the right consensus's last ``JUNCTION_INSERT
    + FLANK``, chosen by rule 4 (left by ``t_end``, right by ``t_start``).
17. Trimming (:func:`clip_te_hits`, :func:`clip_junction_end`), as in rule
    6 per side: only TE hits over the clipped part count (left ``[FLANK,
    len)``, right ``[0, len - FLANK)``); the left end is trimmed back to the
    smallest hit ``query_start`` (:func:`trim_left_end`), the right start
    forward to the largest ``query_end`` (:func:`trim_right_start`). A
    side's family is that of the TE next to its junction
    (:func:`clip_side_family`): the first family in query order on the
    left, the last on the right.
18. Sites: both sides aligned -> breakpoint = trimmed left end (clamped at
    0), TSD from the trimmed right start as in rule 6 (more than
    ``MAX_TSD`` apart: ``UNPLACED``, ``junction_inconsistent``); placement
    ``CONSENSUS``, ``te_sequence`` "" and ``insert_length`` 0 (the insert
    is never seen whole). ``consensus_length`` is the left consensus's
    length when the left side aligned, else the right's. One side
    aligned -> ``ONE_SIDED`` with an empty TSD; the breakpoint is that
    side's junction: the trimmed left end, or the trimmed right start (the
    first base of the right flank, i.e. the TSD start, not the insertion
    point). Families: the one
    family the aligned sides' hits give; if the two sides disagree, the
    call family (none for ``NO_HIT``), counted as ``clip_family_mismatch``;
    without hits, the call family, counted as ``te_unannotated``. No side
    aligned -> ``UNPLACED`` (``junction_unaligned`` when a side had a
    consensus).

Reference TE boundaries (``lr-place --ref-te-annotation``):

19. :func:`flag_ref_te_boundary`, run by :func:`place_calls` when given
    ``ref_copies`` (``lr-place --ref-te-annotation``) after the sites are
    numbered and before dedup (rule 14), so a clip-only site in a reference
    copy never removes a nearby spanning site of the same insertion as its
    duplicate: a site whose call tier is not ``SPANNING`` (``CLIP_ONLY``,
    whatever its placement, ``ONE_SIDED`` included) gets
    ``FilterReason.REF_TE_BOUNDARY`` appended to its call's filters (once;
    after any filter already there) when its breakpoint lies inside
    (0-based start, exclusive end) or within ``window`` bp (inclusive) of
    the start or the end of an annotated reference copy on the same
    ``sequence_id`` whose family equals the site's family (the first of
    ``families``, else the call family); i.e. in ``[start - window, end +
    window]`` of some such copy (overlapping copies allowed). ``window``
    is the merge window (the read type's cluster window unless
    ``--merge-window``). Sites of spanning-tier calls are never flagged;
    PASS and filtered sites alike are checked. The filter name
    ``ref_te_boundary`` covers "inside or at the boundary of a same-family
    reference copy": such calls are reads clipped at a reference copy's
    end, or reads of a non-reference copy aligned onto the reference copy
    and clipped where the two differ (a reference TE, not an insertion;
    L5b gate, 2026-12-02: all 6 false clip-only calls on the L4
    short-read panel were 113-363 bp inside a same-family copy).

Consensus runs in :func:`consensuses`: in this process for one thread,
else in a pool of ``threads`` worker processes; the sites do not depend on
``threads``, but peak memory grows with it (each spoa/abPOA worker holds its
own alignment matrices). The sites do depend on the engine: abPOA and spoa
can build different consensuses, so ``auto`` can give different results on
machines with and without AVX2; the engine used is recorded in the
``lr-sites`` metadata, and a fixed engine gives reproducible runs.

Filtered calls (L7, 2026-12-09): only calls lr-call passed are placed;
every other call keeps one row as a ``skipped`` site (rule 7 onwards do
not run for it). Their clusters and signatures are never read, so lr-place
no longer requires them to be present: the integrity check that every
call's clusters and every cluster's signatures exist now covers passed
calls only (intended; lr-genotype likewise checks only the sites it
genotypes). Known, pre-existing and unchanged: ties in rule 14 go to the
smaller ``site_id`` in string order, so with 10 or more sites at one
breakpoint ``...:bp.10`` sorts before ``...:bp.9``. It never mattered on
the panels and changing it would change ``results/``; it is documented,
not fixed.
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from bisect import bisect_right
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from itertools import repeat
from pathlib import Path

import pysam

from RelocaTE3.longread.annotate import (
    parse_paf_line, run_minimap2, te_minimap2_command,
)  # fmt: skip
from RelocaTE3.longread.consensus import consensus
from RelocaTE3.longread.model import (
    NO_HIT, Call, CallTier, ClipSide, Cluster, FilterReason, Placement,
    Signature, SignatureKind, Site, TeHit,
)  # fmt: skip
from RelocaTE3.longread.refte import RefCopy

FLANK = 200  # equals SignatureParams().flank
JUNCTION_INSERT = 100
MAX_READS = 20
WINDOW = 1000  # a junction must align within this of the call position
MAX_TSD = 50  # largest TSD, and largest target-site gap, accepted
REF_PAD = 500  # extra reference fetched beyond WINDOW for TSDs
PIECE_JOIN = 10  # same-family TE hits this close (or overlapping) are one piece
MIN_GAP = 10  # smallest uncovered gap between TE pieces that may split
GAP_MAX_MISMATCH = 0.10  # largest mismatch fraction of an inexact gap match
GAP_HAMMING_MIN = 20  # shorter gaps must match the reference exactly
CLIP_TAKE = 300  # clipped bases kept next to the junction in a clip segment
MIN_CLIP = 100  # fewest clipped bases for a clip segment
JUNCTION_MINIMAP2_ARGS = ("-c", "-x", "map-ont", "--secondary=no")

_SPANNING = (SignatureKind.INS, SignatureKind.SPLIT_INS)
_SIDES = ("left", "right")


def _check_side(side: str) -> None:
    if side not in _SIDES:
        raise ValueError(f"side must be 'left' or 'right', got {side!r}")


def spanning_segments(
    sigs: Iterable[Signature], flank: int = FLANK, max_reads: int = MAX_READS
) -> list[str]:
    """Build read segments (flank + insert + flank) for a consensus.

    Args:
        sigs: Signatures of one call, in any order.
        flank: Flank bases required, and kept, on each side.
        max_reads: Most reads used.

    Returns:
        One segment per read, for the first ``max_reads`` reads by
        ``read_id``, in ``read_id`` order (rule 1).
    """
    best: dict[str, Signature] = {}
    for s in sigs:
        if s.kind not in _SPANNING:
            continue
        if len(s.left_flank) < flank or len(s.right_flank) < flank:
            continue
        cur = best.get(s.read_id)
        if cur is None or (-s.insert_length, s.signature_id) < (
            -cur.insert_length,
            cur.signature_id,
        ):
            best[s.read_id] = s
    out = []
    for read_id in sorted(best)[:max_reads]:
        s = best[read_id]
        left = s.left_flank[len(s.left_flank) - flank :]
        out.append(left + s.sequence + s.right_flank[:flank])
    return out


def junction_pieces(
    cons: str, flank: int = FLANK, j: int = JUNCTION_INSERT
) -> tuple[str, str]:
    """Split off the two junction pieces of a consensus (rule 3).

    Args:
        cons: Consensus ``flank + insert + flank``.
        flank: Flank length.
        j: Most insert bases kept in each piece; capped at the insert
            length ``max(0, len(cons) - 2 * flank)``.

    Returns:
        ``(cons[:flank + j], cons[-(flank + j):])`` with the capped ``j``;
        they overlap when the insert is shorter than ``2 * j``.
    """
    n = flank + min(j, max(0, len(cons) - 2 * flank))
    return cons[:n], cons[-n:]


def clip_segments(
    sigs: Iterable[Signature],
    side: str,
    flank: int = FLANK,
    take: int = CLIP_TAKE,
    min_clip: int = MIN_CLIP,
    max_reads: int = MAX_READS,
) -> list[str]:
    """Build one side's clip segments for a clip-only call (rule 15).

    Args:
        sigs: Signatures of one call, in any order.
        side: ``"left"`` (the insertion's left junction: ``RIGHT`` clips,
            ``left_flank[-flank:] + sequence[:take]``) or ``"right"``
            (``LEFT`` clips, ``sequence[-take:] + right_flank[:flank]``).
        flank: Inner-flank bases required, and kept.
        take: Most clipped bases kept, next to the junction.
        min_clip: Fewest clipped bases.
        max_reads: Most reads used.

    Returns:
        One segment per read (its longest clip; ties: the smallest
        ``signature_id``), for the first ``max_reads`` reads by ``read_id``,
        in ``read_id`` order.

    Raises:
        ValueError: If ``side`` is not ``"left"`` or ``"right"``.
    """
    _check_side(side)
    left = side == "left"
    want = ClipSide.RIGHT if left else ClipSide.LEFT
    best: dict[str, Signature] = {}
    for s in sigs:
        if s.kind is not SignatureKind.CLIP or s.clip_side is not want:
            continue
        inner = s.left_flank if left else s.right_flank
        if len(s.sequence) < min_clip or len(inner) < flank:
            continue
        cur = best.get(s.read_id)
        if cur is None or (-len(s.sequence), s.signature_id) < (
            -len(cur.sequence),
            cur.signature_id,
        ):
            best[s.read_id] = s
    out = []
    for read_id in sorted(best)[:max_reads]:
        s = best[read_id]
        if left:
            out.append(s.left_flank[len(s.left_flank) - flank :] + s.sequence[:take])
        else:
            out.append(s.sequence[max(0, len(s.sequence) - take) :]
                       + s.right_flank[:flank])  # fmt: skip
    return out


def clip_piece(cons: str, side: str, flank: int = FLANK,
               j: int = JUNCTION_INSERT) -> str:  # fmt: skip
    """Junction piece of one side's clip consensus (rule 16).

    Args:
        cons: Left (``flank + clip``) or right (``clip + flank``) consensus.
        side: ``"left"`` or ``"right"``.
        flank: Flank length.
        j: Clipped bases kept in the piece.

    Returns:
        ``cons[:flank + j]`` for the left side, ``cons[-(flank + j):]`` for
        the right.

    Raises:
        ValueError: If ``side`` is not ``"left"`` or ``"right"``.
    """
    _check_side(side)
    n = flank + j
    return cons[:n] if side == "left" else cons[max(0, len(cons) - n) :]


@dataclass(frozen=True)
class JunctionHit:
    """One PAF alignment of a junction piece to the genome.

    Attributes:
        seq_id: Target (genome sequence) name.
        q_start: Aligned start on the piece.
        q_end: Aligned end on the piece.
        q_len: Piece length.
        t_start: Aligned start on the genome sequence.
        t_end: Aligned end on the genome sequence.
        strand: ``"+"`` or ``"-"``.
        mapq: Mapping quality.
    """

    seq_id: str
    q_start: int
    q_end: int
    q_len: int
    t_start: int
    t_end: int
    strand: str
    mapq: int


def insert_hits(
    hits: Sequence[TeHit], cons_len: int, flank: int = FLANK
) -> list[TeHit]:
    """TE hits of a consensus that overlap its insert (rule 5).

    Args:
        hits: TE-library hits of one consensus (``NO_HIT`` rows allowed).
        cons_len: Consensus length.
        flank: Flank length on each side.

    Returns:
        Real hits overlapping ``[flank, cons_len - flank)``, in input order.
    """
    lo, hi = flank, cons_len - flank
    return [
        h for h in hits
        if h.family != NO_HIT and h.query_start < hi and h.query_end > lo
    ]  # fmt: skip


def te_span(
    hits: Sequence[TeHit], cons_len: int, flank: int = FLANK
) -> tuple[int, int] | None:
    """TE span in a consensus, from hits overlapping the insert (rule 5).

    Args:
        hits: TE-library hits of one consensus (``NO_HIT`` rows allowed).
        cons_len: Consensus length.
        flank: Flank length on each side.

    Returns:
        ``(min query_start, max query_end)`` over :func:`insert_hits`
        (not clipped); None without such hits.
    """
    real = insert_hits(hits, cons_len, flank)
    if not real:
        return None
    return min(h.query_start for h in real), max(h.query_end for h in real)


def clip_te_hits(
    hits: Sequence[TeHit], cons_len: int, side: str, flank: int = FLANK
) -> list[TeHit]:
    """TE hits of one side's clip consensus over its clipped part (rule 17).

    Args:
        hits: TE-library hits of that consensus (``NO_HIT`` rows allowed).
        cons_len: Consensus length.
        side: ``"left"`` (clipped part ``[flank, cons_len)``) or
            ``"right"`` (``[0, cons_len - flank)``).
        flank: Flank length.

    Returns:
        Real hits overlapping the clipped part, in input order.

    Raises:
        ValueError: If ``side`` is not ``"left"`` or ``"right"``.
    """
    _check_side(side)
    lo, hi = (flank, cons_len) if side == "left" else (0, cons_len - flank)
    return [
        h for h in hits
        if h.family != NO_HIT and h.query_start < hi and h.query_end > lo
    ]  # fmt: skip


def clip_junction_end(
    hit: JunctionHit, cons_len: int, hits: Sequence[TeHit], side: str
) -> int:
    """Trimmed junction of one side of a clip-only call (rule 17).

    Args:
        hit: Chosen alignment of the side's piece (:func:`clip_piece`).
        cons_len: Length of the side's consensus.
        hits: TE-library hits of that consensus.
        side: ``"left"`` or ``"right"``.

    Returns:
        Left: the hit's ``t_end`` trimmed back to the TE start (the
        smallest ``query_start`` of :func:`clip_te_hits`), the breakpoint.
        Right: its ``t_start`` trimmed forward to the TE end (the largest
        ``query_end``), the start of the right flank. Not clamped.

    Raises:
        ValueError: If ``side`` is not ``"left"`` or ``"right"``.
    """
    real = clip_te_hits(hits, cons_len, side)
    if side == "left":
        return trim_left_end(hit, min((h.query_start for h in real), default=None))
    return trim_right_start(hit, cons_len,
                            max((h.query_end for h in real), default=None))  # fmt: skip


def junction_ends(
    left: JunctionHit,
    right: JunctionHit,
    cons_len: int,
    te: tuple[int, int] | None,
) -> tuple[int, int]:
    """Trimmed breakpoint and right start (rule 6, before the TSD check).

    Args:
        left: Chosen hit of the left piece.
        right: Chosen hit of the right piece.
        cons_len: Consensus length.
        te: TE span in the consensus (:func:`te_span`), or None.

    Returns:
        ``(breakpoint, right_start)``; the breakpoint is clamped at 0.
    """
    tqs, tqe = te if te is not None else (None, None)
    bp = trim_left_end(left, tqs)
    return max(0, bp), trim_right_start(right, cons_len, tqe)


def trim_left_end(hit: JunctionHit, te_start: int | None) -> int:
    """Left junction end, trimmed back to the TE start (rule 6).

    Args:
        hit: Alignment of a left piece, a prefix of its consensus (piece
            and consensus coordinates agree).
        te_start: Consensus position of the TE start, or None.

    Returns:
        ``hit.t_end``, less ``q_end - te_start`` when ``q_start <=
        te_start < q_end``; not clamped.
    """
    if te_start is not None and hit.q_start <= te_start < hit.q_end:
        return hit.t_end - (hit.q_end - te_start)
    return hit.t_end


def trim_right_start(hit: JunctionHit, cons_len: int, te_end: int | None) -> int:
    """Right junction start, trimmed forward to the TE end (rule 6).

    Args:
        hit: Alignment of a right piece, a suffix of its consensus.
        cons_len: Length of that consensus.
        te_end: Consensus position of the TE end (exclusive), or None.

    Returns:
        ``hit.t_start``, plus ``te_end - rq0`` when ``rq0 < te_end <= rq1``
        with ``rq = cons_len - q_len + q`` (the hit in consensus
        coordinates).
    """
    rq0 = cons_len - hit.q_len + hit.q_start
    rq1 = cons_len - hit.q_len + hit.q_end
    if te_end is not None and rq0 < te_end <= rq1:
        return hit.t_start + te_end - rq0
    return hit.t_start


def _tsd(ref: str, ref_offset: int, right_start: int, bp: int) -> str:
    """``ref[right_start:bp]`` upper-cased, non-ACGT as N; "" if empty."""
    if right_start >= bp:
        return ""
    lo, hi = right_start - ref_offset, bp - ref_offset
    if lo < 0 or hi > len(ref):
        raise ValueError(
            f"TSD {right_start}-{bp} is outside the reference window "
            f"{ref_offset}-{ref_offset + len(ref)}"
        )
    return re.sub("[^ACGT]", "N", ref[lo:hi].upper())


def breakpoint_and_tsd(
    left: JunctionHit,
    right: JunctionHit,
    cons_len: int,
    te: tuple[int, int] | None,
    ref: str,
    ref_offset: int,
) -> tuple[int, str] | None:
    """Breakpoint and TSD from the two junction alignments (rule 6).

    Args:
        left: Chosen hit of the left piece.
        right: Chosen hit of the right piece.
        cons_len: Consensus length.
        te: TE span in the consensus (:func:`te_span`), or None.
        ref: Reference sequence of the call's sequence from ``ref_offset``
            (``ref[i]`` is position ``ref_offset + i``).
        ref_offset: Reference position of ``ref[0]``.

    Returns:
        ``(breakpoint, tsd)`` with ``tsd`` upper-cased and non-ACGT bases
        as ``N``; None when the right start is more than ``MAX_TSD`` bp
        from the breakpoint.

    Raises:
        ValueError: If a non-empty TSD reaches outside ``ref``.
    """
    bp, right_start = junction_ends(left, right, cons_len, te)
    return bounded_tsd(bp, right_start, ref, ref_offset)


def bounded_tsd(
    bp: int, right_start: int, ref: str, ref_offset: int
) -> tuple[int, str] | None:
    """Breakpoint and TSD from trimmed junction ends (rule 6's bound).

    Args:
        bp: Trimmed breakpoint.
        right_start: Trimmed right start.
        ref: Reference sequence from ``ref_offset``.
        ref_offset: Reference position of ``ref[0]``.

    Returns:
        ``(bp, tsd)``; None when ``right_start`` is more than ``MAX_TSD``
        bp from ``bp``.
    """
    if abs(right_start - bp) > MAX_TSD:
        return None
    return bp, _tsd(ref, ref_offset, right_start, bp)


@dataclass(frozen=True)
class TePiece:
    """A run of one TE family along a consensus (rule 12).

    Attributes:
        family: TE family.
        start: First consensus base of the run.
        end: End (exclusive) of the run.
    """

    family: str
    start: int
    end: int


@dataclass(frozen=True)
class Part:
    """One insertion of a split composite insert (rule 13).

    Attributes:
        breakpoint: Insertion point.
        tsd: Target-site duplication, upper-cased, non-ACGT as ``N``.
        families: Families of the part's pieces in order, runs merged.
        start: First consensus base of the part's first piece.
        end: End (exclusive) of the part's last piece.
    """

    breakpoint: int
    tsd: str
    families: tuple[str, ...]
    start: int
    end: int


def te_pieces(hits: Sequence[TeHit]) -> list[TePiece]:
    """Group TE hits into maximal same-family runs (rule 12).

    Args:
        hits: Insert hits of one consensus (:func:`insert_hits`);
            ``NO_HIT`` rows are ignored.

    Returns:
        Pieces in query order. Hits ordered by ``(query_start, query_end,
        family)`` join the current piece when they have its family and
        start at most ``PIECE_JOIN`` bp after its end (or overlap it).
    """
    real = sorted((h for h in hits if h.family != NO_HIT),
                  key=lambda h: (h.query_start, h.query_end, h.family))  # fmt: skip
    out: list[TePiece] = []
    for h in real:
        cur = out[-1] if out else None
        if (cur is not None and cur.family == h.family
                and h.query_start <= cur.end + PIECE_JOIN):  # fmt: skip
            out[-1] = TePiece(cur.family, cur.start, max(cur.end, h.query_end))
        else:
            out.append(TePiece(h.family, h.query_start, h.query_end))
    return out


def locate_gap(gap: str, ref: str, ref_offset: int, anchor: int) -> int | None:
    """Find a consensus gap in the reference next to a breakpoint (rule 13).

    Args:
        gap: Consensus bases between two TE pieces.
        ref: Reference sequence from ``ref_offset``.
        ref_offset: Reference position of ``ref[0]``.
        anchor: Breakpoint of the part the gap ends; a match must start
            within ``MAX_TSD`` bp of it, i.e. lie in reference positions
            ``[anchor - MAX_TSD, anchor + MAX_TSD + len(gap))`` (within
            ``ref``).

    Returns:
        Reference start of the leftmost exact match (case-insensitive);
        else, for a gap of at least ``GAP_HAMMING_MIN`` bp, of the match
        with the fewest mismatches at the same length, leftmost on ties, if
        at most ``GAP_MAX_MISMATCH`` of ``len(gap)``; else None.
    """
    n = len(gap)
    lo = max(0, anchor - MAX_TSD - ref_offset)
    hi = min(len(ref), anchor + MAX_TSD + n - ref_offset)
    if n == 0 or hi - lo < n:
        return None
    win, g = ref[lo:hi].upper(), gap.upper()
    i = win.find(g)
    if i >= 0:
        return ref_offset + lo + i
    if n < GAP_HAMMING_MIN:
        return None
    limit = int(GAP_MAX_MISMATCH * n + 1e-9)
    best, best_i = limit + 1, -1
    for i in range(len(win) - n + 1):
        mm = 0
        for a, b in zip(win[i : i + n], g):
            if a != b:
                mm += 1
                if mm >= best:
                    break
        if mm < best:
            best, best_i = mm, i
    return ref_offset + lo + best_i if best_i >= 0 else None


def _runs(families: Iterable[str]) -> tuple[str, ...]:
    out: list[str] = []
    for f in families:
        if not out or out[-1] != f:
            out.append(f)
    return tuple(out)


def split_composite(
    pieces: Sequence[TePiece],
    cons: str,
    bp: int,
    right_start: int,
    ref: str,
    ref_offset: int,
) -> list[Part] | None:
    """Split a consensus holding adjacent insertions (rule 13).

    Args:
        pieces: TE pieces of the consensus (:func:`te_pieces`).
        cons: The consensus.
        bp: Trimmed breakpoint of the left junction (:func:`junction_ends`).
        right_start: Trimmed right start of the right junction.
        ref: Reference sequence from ``ref_offset``.
        ref_offset: Reference position of ``ref[0]``.

    Returns:
        One part per insertion, in order; None when no gap is found, the
        part breakpoints do not strictly increase, or a part's TSD bound
        fails.
    """
    anchors: list[tuple[int, int]] = []  # (gap reference start, gap length)
    groups: list[list[TePiece]] = [[pieces[0]]] if pieces else []
    prev = bp
    for p1, p2 in zip(pieces, pieces[1:]):
        gap = cons[p1.end : p2.start] if p2.start - p1.end >= MIN_GAP else ""
        s = locate_gap(gap, ref, ref_offset, prev) if gap else None
        if s is None:
            groups[-1].append(p2)
        else:
            anchors.append((s, len(gap)))
            groups.append([p2])
            prev = s + len(gap)
    if not anchors:
        return None
    lefts = [bp] + [s + n for s, n in anchors]
    rights = [s for s, _ in anchors] + [right_start]
    if any(b2 <= b1 for b1, b2 in zip(lefts, lefts[1:])):
        return None
    if any(abs(r - b) > MAX_TSD for b, r in zip(lefts, rights)):
        return None
    return [
        Part(b, _tsd(ref, ref_offset, r, b), _runs(p.family for p in g),
             g[0].start, g[-1].end)
        for b, r, g in zip(lefts, rights, groups)
    ]  # fmt: skip


def pick_junction(
    hits: Sequence[JunctionHit], seq_id: str, position: int, side: str
) -> JunctionHit | None:
    """Choose the alignment of one junction piece (rule 4; MAPQ > 0 first).

    Args:
        hits: Alignments of the piece, in a deterministic order.
        seq_id: Sequence of the call.
        position: Call position.
        side: ``"left"`` or ``"right"``.

    Returns:
        The chosen hit, or None when no hit qualifies.

    Raises:
        ValueError: If ``side`` is not ``"left"`` or ``"right"``.
    """
    _check_side(side)
    left = side == "left"
    ok = [
        h for h in hits
        if h.strand == "+" and h.seq_id == seq_id
        and abs((h.t_end if left else h.t_start) - position) <= WINDOW
    ]  # fmt: skip
    if not ok:
        return None
    ok = [h for h in ok if h.mapq > 0] or ok
    if left:
        return min(ok, key=lambda h: (h.q_start, -h.q_end))
    return min(ok, key=lambda h: (-h.q_end, h.q_start))


def families_in_order(hits: Sequence[TeHit]) -> tuple[str, ...]:
    """TE families along a consensus, consecutive repeats merged.

    Args:
        hits: TE-library hits of one consensus (``NO_HIT`` rows allowed).

    Returns:
        Families of real hits ordered by ``(query_start, query_end)``,
        with runs of one family given once.
    """
    real = sorted((h for h in hits if h.family != NO_HIT),
                  key=lambda h: (h.query_start, h.query_end, h.family))  # fmt: skip
    return _runs(h.family for h in real)


_PLACED = (Placement.CONSENSUS, Placement.SINGLE_READ)


def dedup_sites(sites: Sequence[Site], merge_window: int) -> list[Site]:
    """Mark PASS sites that repeat a nearby same-family site (rule 14).

    Args:
        sites: Sites with their ``site_id`` set, in any order.
        merge_window: Largest breakpoint distance (bp, inclusive) between
            two sites of one insertion.

    Returns:
        ``sites`` in the same order; each dropped site's call has
        ``FilterReason.DUPLICATE`` appended to its filters.

    Raises:
        ValueError: If ``merge_window`` is negative.
    """
    if merge_window < 0:
        raise ValueError(f"merge_window must be at least 0, got {merge_window}")

    def family(s: Site) -> str:
        return s.families[0] if s.families else s.call.family

    def rank(s: Site) -> tuple[int, int, str]:
        return (-s.call.n_reads, 0 if s.placement in _PLACED else 1, s.site_id)

    order = sorted((i for i, s in enumerate(sites) if s.call.passed),
                   key=lambda i: (sites[i].breakpoint, sites[i].site_id))  # fmt: skip
    # Per key, the kept sites: [site index, split calls it stands for].
    kept: dict[tuple[str, str, str], list[list]] = {}
    dropped: set[int] = set()
    for i in order:
        s = sites[i]
        group = kept.setdefault((*s.call.locus.key, family(s)), [])
        near = [e for e in group
                if s.breakpoint - sites[e[0]].breakpoint <= merge_window
                and not (s.split_from and s.split_from in e[1])]  # fmt: skip
        mine = {s.split_from} if s.split_from else set()
        if not near:
            group.append([i, mine])
            continue
        k = min(near, key=lambda e: (s.breakpoint - sites[e[0]].breakpoint,
                                     sites[e[0]].site_id))  # fmt: skip
        if rank(s) < rank(sites[k[0]]):
            dropped.add(k[0])
            k[0] = i
        else:
            dropped.add(i)
        k[1] |= mine
    out = list(sites)
    for i in dropped:
        call = out[i].call
        out[i] = replace(out[i], call=replace(
            call, filters=(*call.filters, FilterReason.DUPLICATE)))  # fmt: skip
    return out


def flag_ref_te_boundary(
    sites: Sequence[Site], copies: Iterable[RefCopy], window: int
) -> list[Site]:
    """Flag clip-only sites inside or at a same-family copy boundary (rule 19).

    A site of a non-spanning call is flagged when its breakpoint is inside
    a same-family copy ``[start, end)`` or within ``window`` bp (inclusive)
    of its start or end, i.e. in ``[start - window, end + window]``.

    Args:
        sites: Sites, in any order.
        copies: Annotated reference TE copies (may overlap).
        window: Largest distance (bp, inclusive) from a copy start or end.

    Returns:
        ``sites`` in the same order; each flagged site's call has
        ``FilterReason.REF_TE_BOUNDARY`` appended to its filters (once).

    Raises:
        ValueError: If ``window`` is negative.
    """
    if window < 0:
        raise ValueError(f"window must be at least 0, got {window}")
    spans: dict[tuple[str, str], list[tuple[int, int]]] = {}
    for c in copies:
        spans.setdefault((c.sequence_id, c.family), []).append((c.start, c.end))
    # Per key: copy starts in order and the running max end over them, so a
    # site is near or inside some copy iff, among the copies starting at or
    # before bp + window, the largest end is at least bp - window.
    index: dict[tuple[str, str], tuple[list[int], list[int]]] = {}
    for key, ivs in spans.items():
        ivs.sort()
        max_end: list[int] = []
        for _, end in ivs:
            max_end.append(max(end, max_end[-1]) if max_end else end)
        index[key] = ([start for start, _ in ivs], max_end)
    out = list(sites)
    for i, s in enumerate(out):
        if s.call.tier is CallTier.SPANNING:
            continue
        if FilterReason.REF_TE_BOUNDARY in s.call.filters:
            continue
        family = s.families[0] if s.families else s.call.family
        found = index.get((s.call.locus.sequence_id, family))
        if found is None:
            continue
        starts, max_end = found
        k = bisect_right(starts, s.breakpoint + window)
        if k and max_end[k - 1] >= s.breakpoint - window:
            call = s.call
            out[i] = replace(s, call=replace(
                call, filters=(*call.filters, FilterReason.REF_TE_BOUNDARY)))  # fmt: skip
    return out


def _junction_hits(paf: Path) -> dict[str, list[JunctionHit]]:
    by_name: dict[str, list[JunctionHit]] = {}
    with paf.open() as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                raise ValueError(f"malformed PAF line ({len(f)} fields): {line!r}")
            hit = JunctionHit(f[5], int(f[2]), int(f[3]), int(f[1]), int(f[7]),
                              int(f[8]), f[4], int(f[11]))  # fmt: skip
            by_name.setdefault(f[0], []).append(hit)
    for hits in by_name.values():
        hits.sort(key=lambda h: (h.seq_id, h.t_start, h.t_end, h.q_start, h.q_end,
                                 h.strand, h.mapq))  # fmt: skip
    return by_name


def _unplaced(call: Call, placement: Placement = Placement.UNPLACED) -> Site:
    families = (call.family,) if call.family != NO_HIT else ()
    return Site(site_id="", call=call, breakpoint=call.locus.start, tsd="",
                placement=placement, consensus_length=0, insert_length=0,
                families=families, split_from="", te_sequence="")  # fmt: skip


def _placed(call: Call, placement: Placement, seq: str, geo: tuple[int, str],
            hits: Sequence[TeHit], span: tuple[int, int] | None,
            counts: dict[str, int]) -> Site:  # fmt: skip
    bp, tsd = geo
    if hits:
        families = families_in_order(hits)
    else:
        counts["te_unannotated"] += 1
        families = (call.family,) if call.family != NO_HIT else ()
    if "N" in tsd:
        counts["tsd_ambiguous"] += 1
    if len(families) > 1:
        counts["nested"] += 1
    return Site(
        site_id="", call=call, breakpoint=bp, tsd=tsd, placement=placement,
        consensus_length=len(seq), insert_length=span[1] - span[0] if span else 0,
        families=families, split_from="",
        te_sequence=seq[span[0] : span[1]] if span else "",
    )  # fmt: skip


def _part_site(call: Call, placement: Placement, seq: str, part: Part,
               counts: dict[str, int]) -> Site:  # fmt: skip
    if "N" in part.tsd:
        counts["tsd_ambiguous"] += 1
    if len(part.families) > 1:
        counts["nested"] += 1
    return Site(
        site_id="", call=call, breakpoint=part.breakpoint, tsd=part.tsd,
        placement=placement, consensus_length=len(seq),
        insert_length=part.end - part.start, families=part.families,
        split_from=call.call_id, te_sequence=seq[part.start : part.end],
    )  # fmt: skip


def clip_side_family(hits: Sequence[TeHit], side: str) -> str | None:
    """Family of one clip side: the TE next to its junction (rule 17).

    Args:
        hits: Clip-part hits of the side's consensus (:func:`clip_te_hits`;
            ``NO_HIT`` rows are ignored).
        side: ``"left"`` (first family in query order) or ``"right"``
            (last).

    Returns:
        The family, or None without real hits.

    Raises:
        ValueError: If ``side`` is not ``"left"`` or ``"right"``.
    """
    _check_side(side)
    fams = families_in_order(hits)
    if not fams:
        return None
    return fams[0] if side == "left" else fams[-1]


def _clip_site(call: Call, sides: Mapping[str, str],
               junctions: Mapping[str, list[JunctionHit]],
               te_hits: Mapping[str, list[TeHit]], fasta: pysam.FastaFile | None,
               counts: dict[str, int]) -> Site:  # fmt: skip
    """Site of a clip-only call from its side consensuses (rules 15-18)."""
    pos, chrom, cid = call.locus.start, call.locus.sequence_id, call.call_id
    ends: dict[str, int] = {}
    fams: dict[str, str | None] = {}
    for side, cons in sides.items():
        tag = "L" if side == "left" else "R"
        hit = pick_junction(junctions.get(f"{cid}|C{tag}", []), chrom, pos, side)
        if hit is None:
            continue
        hits = clip_te_hits(te_hits.get(f"{cid}|S{tag}", []), len(cons), side)
        ends[side] = clip_junction_end(hit, len(cons), hits, side)
        fams[side] = clip_side_family(hits, side)
    if not ends:
        if sides:
            counts["junction_unaligned"] += 1
        return _unplaced(call)
    call_fams = (call.family,) if call.family != NO_HIT else ()
    found = list(dict.fromkeys(f for f in fams.values() if f is not None))
    if len(found) == 1:
        families: tuple[str, ...] = (found[0],)
    else:
        families = call_fams
        counts["te_unannotated" if not found else "clip_family_mismatch"] += 1
    cons_len = len(sides["left"] if "left" in ends else sides["right"])
    if len(ends) == 1:
        (side,) = ends
        return Site(site_id="", call=call, breakpoint=max(0, ends[side]), tsd="",
                    placement=Placement.ONE_SIDED, consensus_length=cons_len,
                    insert_length=0, families=families, split_from="",
                    te_sequence="")  # fmt: skip
    assert fasta is not None
    offset = max(0, pos - WINDOW - REF_PAD)
    ref = fasta.fetch(chrom, offset, pos + WINDOW + REF_PAD)
    geo = bounded_tsd(max(0, ends["left"]), ends["right"], ref, offset)
    if geo is None:
        counts["junction_inconsistent"] += 1
        return _unplaced(call)
    bp, tsd = geo
    if "N" in tsd:
        counts["tsd_ambiguous"] += 1
    return Site(site_id="", call=call, breakpoint=bp, tsd=tsd,
                placement=Placement.CONSENSUS, consensus_length=cons_len,
                insert_length=0, families=families, split_from="",
                te_sequence="")  # fmt: skip


def consensuses(
    groups: Sequence[Sequence[str]], engine: str, threads: int
) -> list[str]:
    """Build one consensus per group of segments, in input order.

    Args:
        groups: Segment lists (each non-empty).
        engine: Resolved consensus engine.
        threads: Worker processes; with 1, or at most one group, everything
            runs in this process. Each worker holds its own POA matrices,
            so peak memory grows with ``threads``.

    Returns:
        ``[consensus(g, engine) for g in groups]``; the result does not
        depend on ``threads``.
    """
    if threads <= 1 or len(groups) <= 1:
        return [consensus(g, engine) for g in groups]
    with ProcessPoolExecutor(max_workers=min(threads, len(groups))) as pool:
        return list(pool.map(consensus, groups, repeat(engine)))


def place_calls(
    calls: Iterable[Call],
    clusters: Mapping[str, Cluster],
    signatures: Mapping[str, Signature],
    genome: Path,
    te_library: Path,
    *,
    engine: str,
    threads: int,
    workdir: Path,
    merge_window: int,
    stats: dict[str, int] | None = None,
    ref_copies: Iterable[RefCopy] | None = None,
) -> list[Site]:
    """Place every passed call at an exact breakpoint with its TSD (rules 7-19).

    Only calls lr-call passed (no filters) are placed. Every other call
    gets a :attr:`Placement.SKIPPED` site at the call's position (no TSD,
    no consensus, no TE sequence, so no FASTA record; families from the
    call; filters kept): its clusters and signatures are never read. lr-call
    filters are final and only PASS rows reach ``results/``, so skipping
    them changes no exported file. Skipped sites still take part in
    ``site_id`` numbering, and rule 19 still checks them: it uses the
    site's breakpoint and first family, which for a skipped site are the
    call's position and family. Rule 14 ignores them as before.

    Temporary files live in a hidden directory under ``workdir`` that is
    removed on success and on failure. minimap2 runs only when at least one
    call has a consensus.

    Args:
        calls: Calls from ``call_clusters``, in any order.
        clusters: Every cluster named by a passed call, by ``cluster_id``
            (others may be absent).
        signatures: Every signature named by those clusters, by
            ``signature_id``.
        genome: Genome FASTA (indexed, or indexable by pysam).
        te_library: TE library FASTA.
        engine: Resolved consensus engine (``"abpoa"`` or ``"spoa"``).
        threads: minimap2 threads and consensus worker processes
            (:func:`consensuses`); at least 1.
        workdir: Existing directory for the temporary files.
        merge_window: Duplicate window (rule 14); the caller passes the
            read type's cluster window unless told otherwise.
        stats: If given, filled with ``calls``, ``consensus``,
            ``single_read``, ``one_sided``, ``unplaced``, ``skipped``
            (calls lr-call filtered; these five sum to ``calls``), ``junction_unaligned`` and
            ``junction_inconsistent`` (calls with a consensus left
            unplaced, rules 9 and 18), ``te_unannotated`` and
            ``tsd_ambiguous`` and ``nested`` (placed sites, rules 10, 13
            and 18), ``clip_family_mismatch`` (rule 18),
            ``composite_split`` (calls split, rule 13) and ``duplicate``
            (sites marked by rule 14).
        ref_copies: Annotated reference TE copies; if given, clip-only
            sites inside or at a same-family copy boundary are flagged
            (rule 19, window ``merge_window``) before dedup. None: no flag.

    Returns:
        One site per call (one per part for a split call), ordered by
        rule 11, boundary sites flagged (rule 19) and duplicates marked
        (rule 14).

    Raises:
        FileNotFoundError: If ``genome`` or ``te_library`` is not a file or
            ``workdir`` is not a directory.
        ValueError: If a passed call names a missing cluster or a cluster a
            missing signature, a ``call_id`` contains whitespace, ``threads`` is
            below 1 or ``merge_window`` is negative.
        RuntimeError: If minimap2 is not on PATH (checked only when needed)
            or exits non-zero (the message names the command and holds the
            last lines of its stderr).
    """
    genome, te_library, workdir = Path(genome), Path(te_library), Path(workdir)
    for path in (genome, te_library):
        if not path.is_file():
            raise FileNotFoundError(f"file not found: {path}")
    if not workdir.is_dir():
        raise FileNotFoundError(f"workdir is not a directory: {workdir}")
    if threads < 1:
        raise ValueError(f"threads must be at least 1, got {threads}")
    if merge_window < 0:
        raise ValueError(f"merge_window must be at least 0, got {merge_window}")

    calls = sorted(calls, key=lambda c: c.call_id)
    kinds: dict[str, Placement] = {}
    cons: dict[str, str] = {}
    clip_cons: dict[str, dict[str, str]] = {}
    tasks: list[tuple[tuple[str, str | None], list[str]]] = []
    for call in calls:
        if not call.call_id or any(ch.isspace() for ch in call.call_id):
            raise ValueError(
                f"call_id {call.call_id!r} is empty or contains whitespace"
            )
        if not call.passed:
            continue
        sig_ids: list[str] = []
        for cid in call.cluster_ids:
            if cid not in clusters:
                raise ValueError(f"call {call.call_id!r}: cluster {cid!r} missing")
            sig_ids.extend(clusters[cid].signature_ids)
        sigs = []
        for sid in dict.fromkeys(sig_ids):
            if sid not in signatures:
                raise ValueError(f"call {call.call_id!r}: signature {sid!r} missing")
            sigs.append(signatures[sid])
        if call.tier is CallTier.CLIP_ONLY:
            clip_cons[call.call_id] = {}
            for side in _SIDES:
                segs = clip_segments(sigs, side)
                if segs:
                    tasks.append(((call.call_id, side), segs))
            continue
        segs = spanning_segments(sigs)
        if segs:
            kinds[call.call_id] = (Placement.CONSENSUS if len(segs) >= 2
                                   else Placement.SINGLE_READ)  # fmt: skip
            tasks.append(((call.call_id, None), segs))
    for (cid, side), seq in zip((k for k, _ in tasks),
                                consensuses([t for _, t in tasks], engine, threads)):  # fmt: skip
        if side is None:
            cons[cid] = seq
        else:
            clip_cons[cid][side] = seq
    del tasks

    junctions: dict[str, list[JunctionHit]] = {}
    te_hits: dict[str, list[TeHit]] = {}
    needed = bool(cons) or any(clip_cons.values())
    if needed:
        if shutil.which("minimap2") is None:
            raise RuntimeError("minimap2 not found on PATH")
        with tempfile.TemporaryDirectory(dir=workdir, prefix=".lr-place.") as tmp:
            tmpdir = Path(tmp)
            jfa, cfa = tmpdir / "junctions.fa", tmpdir / "consensus.fa"
            names: list[str] = []
            with jfa.open("w") as jfh, cfa.open("w") as cfh:
                for cid, seq in cons.items():
                    left, right = junction_pieces(seq)
                    jfh.write(f">{cid}|L\n{left}\n>{cid}|R\n{right}\n")
                    cfh.write(f">{cid}\n{seq}\n")
                    names.append(cid)
                for cid, sides in clip_cons.items():
                    for side, seq in sides.items():
                        tag = "L" if side == "left" else "R"
                        jfh.write(f">{cid}|C{tag}\n{clip_piece(seq, side)}\n")
                        cfh.write(f">{cid}|S{tag}\n{seq}\n")
                        names.append(f"{cid}|S{tag}")
            err = tmpdir / "minimap2.err"
            jpaf = tmpdir / "junctions.paf"
            run_minimap2(["minimap2", *JUNCTION_MINIMAP2_ARGS, "-t", str(threads),
                           str(genome), str(jfa)], jpaf, err)  # fmt: skip
            junctions = _junction_hits(jpaf)
            tpaf = tmpdir / "te.paf"
            run_minimap2(te_minimap2_command(te_library, cfa, threads), tpaf, err)
            read_of = {name: name for name in names}
            with tpaf.open() as fh:
                for line in fh:
                    if line.strip():
                        hit = parse_paf_line(line, read_of)
                        if hit is not None:
                            te_hits.setdefault(hit.signature_id, []).append(hit)

    counts = {"calls": len(calls), "consensus": 0, "single_read": 0, "unplaced": 0,
              "junction_unaligned": 0, "junction_inconsistent": 0,
              "te_unannotated": 0, "tsd_ambiguous": 0, "composite_split": 0,
              "nested": 0, "duplicate": 0, "one_sided": 0,
              "clip_family_mismatch": 0, "skipped": 0}  # fmt: skip
    sites: list[Site] = []
    fasta = pysam.FastaFile(str(genome)) if needed else None
    try:
        for call in calls:
            placed: list[Site] = [_unplaced(call)]
            seq = cons.get(call.call_id)
            if not call.passed:
                placed = [_unplaced(call, Placement.SKIPPED)]
            elif call.call_id in clip_cons:
                placed = [_clip_site(call, clip_cons[call.call_id], junctions,
                                     te_hits, fasta, counts)]  # fmt: skip
            elif seq is not None:
                pos, chrom = call.locus.start, call.locus.sequence_id
                left = pick_junction(junctions.get(f"{call.call_id}|L", []), chrom,
                                     pos, "left")  # fmt: skip
                right = pick_junction(junctions.get(f"{call.call_id}|R", []), chrom,
                                      pos, "right")  # fmt: skip
                if left is None or right is None:
                    counts["junction_unaligned"] += 1
                else:
                    assert fasta is not None
                    offset = max(0, pos - WINDOW - REF_PAD)
                    ref = fasta.fetch(chrom, offset, pos + WINDOW + REF_PAD)
                    kind = kinds[call.call_id]
                    hits = insert_hits(te_hits.get(call.call_id, []), len(seq))
                    span = te_span(hits, len(seq))
                    bp, rs = junction_ends(left, right, len(seq), span)
                    parts = split_composite(te_pieces(hits), seq, bp, rs, ref,
                                            offset)  # fmt: skip
                    geo = bounded_tsd(bp, rs, ref, offset)
                    if parts is not None:
                        counts["composite_split"] += 1
                        placed = [_part_site(call, kind, seq, part, counts)
                                  for part in parts]  # fmt: skip
                    elif geo is None:
                        counts["junction_inconsistent"] += 1
                    else:
                        placed = [_placed(call, kind, seq, geo, hits, span, counts)]
            counts[str(placed[0].placement)] += 1
            sites.extend(placed)
    finally:
        if fasta is not None:
            fasta.close()

    sites.sort(key=lambda s: (*s.call.locus.key, s.breakpoint, s.call.call_id))
    out: list[Site] = []
    used: dict[str, int] = {}
    for site in sites:
        locus = site.call.locus
        base = f"{locus.reference_id}:{locus.sequence_id}:{site.breakpoint}"
        n = used.get(base, 0)
        used[base] = n + 1
        out.append(replace(site, site_id=base if n == 0 else f"{base}.{n}"))
    if ref_copies is not None:
        out = flag_ref_te_boundary(out, ref_copies, merge_window)
    out = dedup_sites(out, merge_window)
    counts["duplicate"] = sum(FilterReason.DUPLICATE in s.call.filters for s in out)
    if stats is not None:
        stats.update(counts)
    return out


FASTA_WIDTH = 60


def write_insert_fasta(path: str | os.PathLike[str], sites: Iterable[Site]) -> int:
    """Write the TE sequence of every site that has one to a new FASTA file.

    One record per site with a non-empty ``te_sequence``, in input order:
    header ``>{site_id} family={families or .} tsd={tsd or .}
    placement={placement} call={call_id}`` (families comma-joined), the
    sequence in lines of :data:`FASTA_WIDTH` (60). Written to
    ``<path>.partial`` and renamed; the partial file is removed on failure.

    Args:
        path: Output path; must not exist.
        sites: Sites, consumed once.

    Returns:
        Number of records written.

    Raises:
        FileExistsError: If ``path`` (or ``<path>.partial``) already exists.
    """
    path = Path(path)
    if os.path.lexists(path):
        raise FileExistsError(f"refusing to overwrite {path}")
    partial = Path(f"{path}.partial")
    n = 0
    with partial.open("x") as fh:
        try:
            for s in sites:
                if not s.te_sequence:
                    continue
                fh.write(f">{s.site_id} family={','.join(s.families) or '.'} "
                         f"tsd={s.tsd or '.'} placement={s.placement} "
                         f"call={s.call.call_id}\n")  # fmt: skip
                seq = s.te_sequence
                for i in range(0, len(seq), FASTA_WIDTH):
                    fh.write(f"{seq[i : i + FASTA_WIDTH]}\n")
                n += 1
        except BaseException:
            fh.close()
            partial.unlink(missing_ok=True)
            raise
    partial.replace(path)
    return n
