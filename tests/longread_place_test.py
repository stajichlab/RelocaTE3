"""Long-read placement: junction geometry, TE-end trimming, segments.

Geometry tests build a consensus ``ref[p-200:p] + TE + ref[p-L:p+200]`` (an
insertion at ``p`` with an ``L`` bp TSD) and hand-made junction alignments
whose coordinates follow from that construction, so every expected
breakpoint and TSD is worked out by hand, not taken from the code.
"""

from __future__ import annotations

import random

import pytest

from RelocaTE3.longread.model import (
    NO_HIT, ClipSide, Locus, Signature, SignatureKind, TeHit,
)  # fmt: skip
from RelocaTE3.longread.place import (
    FLANK, JUNCTION_INSERT, MAX_READS, WINDOW, JunctionHit, breakpoint_and_tsd,
    junction_pieces, pick_junction, spanning_segments, te_span,
)  # fmt: skip
from RelocaTE3.longread.signatures import SignatureParams

BASES = "ACGT"
P = 5000  # insertion point on the synthetic reference
OFF = 3000  # reference window offset: ref_window[i] is position OFF + i
T = 500  # TE length


def _rand(n: int, rng: random.Random) -> str:
    return "".join(rng.choice(BASES) for _ in range(n))


@pytest.fixture(scope="module")
def ref() -> str:
    return _rand(10_000, random.Random(11))


def _window(ref: str) -> str:
    return ref[OFF : OFF + 4000]


def _left(q_end: int, t_end: int) -> JunctionHit:
    """Left piece (300 bp) aligned from its start to ``q_end``."""
    return JunctionHit("c|L", 0, q_end, 300, t_end - q_end, t_end, "+")


def _right(q_start: int, t_start: int) -> JunctionHit:
    """Right piece (300 bp) aligned from ``q_start`` to its end."""
    return JunctionHit("c|R", q_start, 300, 300, t_start, t_start + 300 - q_start, "+")


def test_constants() -> None:
    assert FLANK == SignatureParams().flank == 200
    assert JUNCTION_INSERT == 100
    assert MAX_READS == 20
    assert WINDOW == 1000


def test_junction_pieces() -> None:
    cons = "A" * 300 + "C" * 50 + "G" * 300
    assert junction_pieces(cons) == ("A" * 300, "G" * 300)
    assert junction_pieces("ACGTACGT", flank=2, j=1) == ("ACG", "CGT")


# --- breakpoint_and_tsd ------------------------------------------------------


@pytest.mark.parametrize("tsd_len", [0, 3, 5, 8])
def test_exact_alignment_gives_breakpoint_and_tsd(ref: str, tsd_len: int) -> None:
    # Left piece = ref[P-200:P] + TE[:100]: aligns q 0-200 -> t P-200..P.
    # Right piece = TE[-(100-L):] + ref[P-L:P+200]: aligns q (100-L)-300
    # -> t P-L..P+200. TE in consensus: 200..200+T; cons_len = 400+T+L.
    cons_len = 400 + T + tsd_len
    left = _left(200, P)
    right = _right(100 - tsd_len, P - tsd_len)
    bp, tsd = breakpoint_and_tsd(left, right, cons_len, (200, 200 + T),
                                 _window(ref), OFF)  # fmt: skip
    assert bp == P
    assert tsd == ref[P - tsd_len : P]
    assert len(tsd) == tsd_len


def test_left_overshoot_is_trimmed_back(ref: str) -> None:
    # The TE's first base equals ref[P], so the left piece aligns one base
    # into the TE: q 0-201 -> t ..P+1. The TE starts at 200 -> trim 1.
    left = _left(201, P + 1)
    right = _right(95, P - 5)
    bp, tsd = breakpoint_and_tsd(left, right, 400 + T + 5, (200, 200 + T),
                                 _window(ref), OFF)  # fmt: skip
    assert bp == P
    assert tsd == ref[P - 5 : P]


@pytest.mark.parametrize("tsd_len", [3, 8])
def test_right_early_start_is_trimmed_forward(ref: str, tsd_len: int) -> None:
    # The TE's last 2 bases equal ref[P-L-2:P-L], so the right piece aligns
    # from q (100-L-2) at t P-L-2. In consensus coordinates it starts at
    # cons_len - 300 + 98 - L = 198 + T, 2 before the TE end 200 + T.
    cons_len = 400 + T + tsd_len
    right = _right(98 - tsd_len, P - tsd_len - 2)
    bp, tsd = breakpoint_and_tsd(_left(200, P), right, cons_len, (200, 200 + T),
                                 _window(ref), OFF)  # fmt: skip
    assert bp == P
    assert tsd == ref[P - tsd_len : P]


def test_no_te_span_leaves_alignments_untrimmed(ref: str) -> None:
    left = _left(201, P + 1)
    right = _right(93, P - 7)
    bp, tsd = breakpoint_and_tsd(left, right, 400 + T + 5, None, _window(ref), OFF)
    assert bp == P + 1
    assert tsd == ref[P - 7 : P + 1]


def test_right_start_at_or_after_breakpoint_gives_empty_tsd(ref: str) -> None:
    # A 4 bp target-site deletion: the right side resumes at P+4.
    bp, tsd = breakpoint_and_tsd(_left(200, P), _right(100, P + 4), 400 + T,
                                 (200, 200 + T), _window(ref), OFF)  # fmt: skip
    assert (bp, tsd) == (P, "")


def test_tsd_is_upper_cased() -> None:
    window = "acgt" * 1000
    bp, tsd = breakpoint_and_tsd(_left(200, OFF + 2000), _right(97, OFF + 1997),
                                 403 + T, (200, 200 + T), window, OFF)  # fmt: skip
    assert bp == OFF + 2000
    assert tsd == "CGT"  # window[1997:2000] = "cgt" (1997 % 4 == 1)


def test_tsd_outside_window_raises(ref: str) -> None:
    with pytest.raises(ValueError, match="window"):
        breakpoint_and_tsd(_left(200, P), _right(97, P - 3), 403 + T,
                           (200, 200 + T), _window(ref), P - 1)  # fmt: skip


# --- te_span -------------------------------------------------------------------


def _hit(family: str, qs: int, qe: int, qlen: int = 1000) -> TeHit:
    if family == NO_HIT:
        return TeHit("c", "c", NO_HIT, ".", 0, 0, 0, 0, 0, qlen, 0.0)
    return TeHit("c", "c", family, "+", 0, qe - qs, 2000, qs, qe, qlen, 0.95)


def test_te_span() -> None:
    assert te_span([_hit("A", 300, 500), _hit("B", 210, 260),
                    _hit("A", 480, 700)]) == (210, 700)  # fmt: skip
    assert te_span([_hit(NO_HIT, 0, 0)]) is None
    assert te_span([]) is None


# --- pick_junction --------------------------------------------------------------


def _jh(qs: int, qe: int, ts: int, te: int, strand: str = "+",
        seq: str = "Chr3") -> JunctionHit:  # fmt: skip
    return JunctionHit(seq, qs, qe, 300, ts, te, strand)


def test_pick_junction_left_prefers_smallest_q_start_then_largest_q_end() -> None:
    a = _jh(5, 200, 4805, 5000)
    b = _jh(0, 150, 4850, 5000)
    c = _jh(0, 190, 4810, 5000)
    assert pick_junction([a, b, c], "Chr3", 5000, "left") == c


def test_pick_junction_right_prefers_largest_q_end_then_smallest_q_start() -> None:
    a = _jh(100, 290, 5000, 5190)
    b = _jh(120, 300, 5000, 5180)
    c = _jh(100, 300, 5000, 5200)
    assert pick_junction([a, b, c], "Chr3", 5000, "right") == c


def test_pick_junction_window() -> None:
    # Left is judged by t_end, right by t_start; WINDOW bp away is kept,
    # WINDOW + 1 is not.
    near_l = _jh(0, 200, 3800, 4000)
    assert pick_junction([near_l], "Chr3", 5000, "left") == near_l
    assert pick_junction([_jh(0, 200, 3799, 3999)], "Chr3", 5000, "left") is None
    assert pick_junction([_jh(0, 200, 5801, 6001)], "Chr3", 5000, "left") is None
    near_r = _jh(100, 300, 6000, 6200)
    assert pick_junction([near_r], "Chr3", 5000, "right") == near_r
    assert pick_junction([_jh(100, 300, 6001, 6201)], "Chr3", 5000, "right") is None
    # The right piece's t_end is near, but its t_start is not.
    assert pick_junction([_jh(100, 300, 3999, 4199)], "Chr3", 5000, "right") is None


def test_pick_junction_rejects_minus_strand_and_other_sequence() -> None:
    assert pick_junction([_jh(0, 200, 4800, 5000, "-")], "Chr3", 5000, "left") is None
    assert pick_junction([_jh(0, 200, 4800, 5000, seq="Chr4")], "Chr3", 5000,
                         "left") is None  # fmt: skip
    assert pick_junction([], "Chr3", 5000, "left") is None
    with pytest.raises(ValueError, match="side"):
        pick_junction([], "Chr3", 5000, "middle")


# --- spanning_segments ----------------------------------------------------------


def _sig(sid: str, read: str, insert: str, kind: SignatureKind = SignatureKind.INS,
         lf: int = 200, rf: int = 200) -> Signature:  # fmt: skip
    clip = ClipSide.LEFT if kind is SignatureKind.CLIP else ClipSide.NONE
    return Signature(
        signature_id=sid, kind=kind, locus=Locus("ref", "Chr3", 5000, 5000, "+"),
        insert_length=len(insert), clip_side=clip, read_id=read, query_start=0,
        query_end=0, mapq=60, sequence=insert, left_flank="L" * lf,
        right_flank="R" * rf,
    )  # fmt: skip


def test_spanning_segments_joins_flanks_and_insert() -> None:
    segs = spanning_segments([_sig("s1", "r1", "TTT")])
    assert segs == ["L" * 200 + "TTT" + "R" * 200]


def test_spanning_segments_drops_short_flanks_and_clips() -> None:
    sigs = [
        _sig("s1", "r1", "AAA", lf=150),
        _sig("s2", "r2", "CCC", rf=150),
        _sig("s3", "r3", "GGG", kind=SignatureKind.CLIP),
        _sig("s4", "r4", "TTTT", kind=SignatureKind.SPLIT_INS),
    ]
    assert spanning_segments(sigs) == ["L" * 200 + "TTTT" + "R" * 200]


def test_spanning_segments_one_per_read() -> None:
    # r1: longest insert wins; r2: equal lengths -> smallest signature_id.
    sigs = [
        _sig("s1", "r1", "AA"), _sig("s2", "r1", "CCCC"), _sig("s3", "r1", "G"),
        _sig("s9", "r2", "TTT"), _sig("s5", "r2", "AAA"),
    ]  # fmt: skip
    assert spanning_segments(sigs) == ["L" * 200 + "CCCC" + "R" * 200,
                                       "L" * 200 + "AAA" + "R" * 200]  # fmt: skip


def test_spanning_segments_caps_by_read_id() -> None:
    # 25 reads given in reverse; the first 20 by read_id are r00..r19.
    sigs = [_sig(f"s{i:02d}", f"r{i:02d}", "A" * (i + 1)) for i in reversed(range(25))]
    segs = spanning_segments(sigs)
    assert len(segs) == 20
    assert [len(s) - 400 for s in segs] == list(range(1, 21))
    assert len(spanning_segments(sigs, max_reads=3)) == 3


def test_spanning_segments_smaller_flank_keeps_inner_bases() -> None:
    sig = Signature(
        signature_id="s1", kind=SignatureKind.INS,
        locus=Locus("ref", "Chr3", 5000, 5000, "+"), insert_length=2,
        clip_side=ClipSide.NONE, read_id="r1", query_start=0, query_end=0,
        mapq=60, sequence="GG", left_flank="AACC", right_flank="TTAA",
    )  # fmt: skip
    assert spanning_segments([sig], flank=2) == ["CCGGTT"]
    assert spanning_segments([sig], flank=5) == []
