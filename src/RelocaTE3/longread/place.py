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
   ``flank + JUNCTION_INSERT`` bases of the consensus, each a flank plus
   100 bp of insert, aligned to the genome.
4. Junction choice (:func:`pick_junction`): ``+`` strand hits on the call's
   sequence whose junction end lies within ``WINDOW`` bp (inclusive) of the
   call position: ``t_end`` for the left piece, ``t_start`` for the right.
   Left: smallest ``q_start``, then largest ``q_end``; right: largest
   ``q_end``, then smallest ``q_start`` (remaining ties: first given).
5. Geometry (:func:`breakpoint_and_tsd`): the breakpoint is the left hit's
   ``t_end``; the right side starts at the right hit's ``t_start``.
   Alignments overshoot into the TE when its end bases match the flanking
   reference, so both are trimmed to the TE span in the consensus
   (:func:`te_span`, from TE-library hits of the consensus): if the left
   hit's ``q_end`` is past the TE start, the breakpoint moves back by the
   overshoot; if the right hit's start in consensus coordinates
   (``cons_len - q_len + q_start``) is before the TE end, the right start
   moves forward by the shortfall. Without a TE span nothing is trimmed.
   TSD = reference[right_start:breakpoint], upper-cased, "" when
   ``right_start >= breakpoint``. Trimming lifts exact breakpoints from 72 %
   to 97 % and exact TSDs from 49 % to 94 % on the panel.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass

from RelocaTE3.longread.model import NO_HIT, Signature, SignatureKind, TeHit

FLANK = 200  # equals SignatureParams().flank
JUNCTION_INSERT = 100
MAX_READS = 20
WINDOW = 1000  # a junction must align within this of the call position

_SPANNING = (SignatureKind.INS, SignatureKind.SPLIT_INS)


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
    """Split off the two junction pieces of a consensus.

    Args:
        cons: Consensus ``flank + insert + flank``.
        flank: Flank length.
        j: Insert bases kept in each piece.

    Returns:
        ``(cons[:flank + j], cons[-(flank + j):])``; they overlap when the
        consensus is shorter than ``2 * (flank + j)``.
    """
    n = flank + j
    return cons[:n], cons[-n:]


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
    """

    seq_id: str
    q_start: int
    q_end: int
    q_len: int
    t_start: int
    t_end: int
    strand: str


def te_span(hits: Sequence[TeHit]) -> tuple[int, int] | None:
    """TE span of a consensus.

    Args:
        hits: TE-library hits of one consensus (``NO_HIT`` rows allowed).

    Returns:
        ``(min query_start, max query_end)`` over real hits, or None.
    """
    real = [h for h in hits if h.family != NO_HIT]
    if not real:
        return None
    return min(h.query_start for h in real), max(h.query_end for h in real)


def breakpoint_and_tsd(
    left: JunctionHit,
    right: JunctionHit,
    cons_len: int,
    te: tuple[int, int] | None,
    ref: str,
    ref_offset: int,
) -> tuple[int, str]:
    """Breakpoint and TSD from the two junction alignments (rule 5).

    Args:
        left: Chosen hit of the left piece.
        right: Chosen hit of the right piece.
        cons_len: Consensus length.
        te: TE span in the consensus (:func:`te_span`), or None.
        ref: Reference sequence of the call's sequence from ``ref_offset``
            (``ref[i]`` is position ``ref_offset + i``).
        ref_offset: Reference position of ``ref[0]``.

    Returns:
        ``(breakpoint, tsd)``; ``tsd`` upper-cased.

    Raises:
        ValueError: If a non-empty TSD reaches outside ``ref``.
    """
    bp = left.t_end
    right_start = right.t_start
    if te is not None:
        tqs, tqe = te
        if left.q_end > tqs:
            bp -= left.q_end - tqs
        rq0 = cons_len - right.q_len + right.q_start
        if rq0 < tqe:
            right_start += tqe - rq0
    if right_start >= bp:
        return bp, ""
    lo, hi = right_start - ref_offset, bp - ref_offset
    if lo < 0 or hi > len(ref):
        raise ValueError(
            f"TSD {right_start}-{bp} is outside the reference window "
            f"{ref_offset}-{ref_offset + len(ref)}"
        )
    return bp, ref[lo:hi].upper()


def pick_junction(
    hits: Sequence[JunctionHit], seq_id: str, position: int, side: str
) -> JunctionHit | None:
    """Choose the alignment of one junction piece (rule 4).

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
    if side not in ("left", "right"):
        raise ValueError(f"side must be 'left' or 'right', got {side!r}")
    left = side == "left"
    ok = [
        h for h in hits
        if h.strand == "+" and h.seq_id == seq_id
        and abs((h.t_end if left else h.t_start) - position) <= WINDOW
    ]  # fmt: skip
    if not ok:
        return None
    if left:
        return min(ok, key=lambda h: (h.q_start, -h.q_end))
    return min(ok, key=lambda h: (-h.q_end, h.q_start))
