"""Long-read placement: junction geometry, TE-end trimming, segments.

Geometry tests build a consensus ``ref[p-200:p] + TE + ref[p-L:p+200]`` (an
insertion at ``p`` with an ``L`` bp TSD) and hand-made junction alignments
whose coordinates follow from that construction, so every expected
breakpoint and TSD is worked out by hand, not taken from the code.
"""

from __future__ import annotations

import random
import shutil
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path

import pysam
import pytest

import RelocaTE3.longread.place as place_mod
from RelocaTE3.longread.model import (
    NO_HIT, Call, CallTier, ClipSide, Cluster, FilterReason, Locus, Placement,
    Signature, SignatureKind, Site, TeHit,
)  # fmt: skip
from RelocaTE3.longread.place import (
    CLIP_TAKE, FLANK, GAP_HAMMING_MIN, JUNCTION_INSERT, MAX_READS, MAX_TSD, MIN_CLIP,
    MIN_GAP, WINDOW,
    JunctionHit, Part, TePiece, breakpoint_and_tsd, clip_junction_end, clip_piece,
    clip_segments, clip_side_family, clip_te_hits, consensuses, dedup_sites, families_in_order, flag_ref_te_boundary, insert_hits,
    junction_pieces, locate_gap, pick_junction, place_calls, spanning_segments,
    split_composite, te_pieces, te_span, write_insert_fasta,
)  # fmt: skip
from RelocaTE3.longread.refte import RefCopy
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
    return JunctionHit("Chr3", 0, q_end, 300, t_end - q_end, t_end, "+", 60)


def _right(q_start: int, t_start: int) -> JunctionHit:
    """Right piece (300 bp) aligned from ``q_start`` to its end."""
    return JunctionHit("Chr3", q_start, 300, 300, t_start, t_start + 300 - q_start,
                       "+", 60)  # fmt: skip


def test_constants() -> None:
    assert FLANK == SignatureParams().flank == 200
    assert JUNCTION_INSERT == 100
    assert MAX_READS == 20
    assert WINDOW == 1000


def test_junction_pieces() -> None:
    cons = "A" * 300 + "C" * 50 + "G" * 300
    assert junction_pieces(cons) == ("A" * 300, "G" * 300)
    assert junction_pieces("ACGTACGT", flank=2, j=1) == ("ACG", "CGT")


def test_junction_pieces_cap_insert_part_at_insert_length() -> None:
    # A 40 bp insert: each piece is the flank plus the 40 insert bases, so
    # the left piece never reaches the right flank.
    cons = "A" * 200 + "C" * 40 + "G" * 200
    assert junction_pieces(cons) == ("A" * 200 + "C" * 40, "C" * 40 + "G" * 200)
    # Shorter than two flanks: no insert bases at all.
    assert junction_pieces("A" * 300) == ("A" * 200, "A" * 200)


def test_junction_pieces_overlap_when_insert_under_200() -> None:
    # A 150 bp insert (consensus 550 < 600): both pieces hold 100 insert
    # bases, so they share the middle 50.
    cons = "A" * 200 + "C" * 150 + "G" * 200
    left, right = junction_pieces(cons)
    assert left == "A" * 200 + "C" * 100
    assert right == "C" * 100 + "G" * 200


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


def test_te_start_outside_left_alignment_is_not_trimmed(ref: str) -> None:
    # The left piece aligns q 50-250 (to t P); a TE span starting at q 20,
    # before the alignment, must not move the breakpoint.
    left = JunctionHit("Chr3", 50, 250, 300, P - 200, P, "+", 60)
    bp, tsd = breakpoint_and_tsd(left, _right(95, P - 5), 400 + T + 5,
                                 (20, 200 + T), _window(ref), OFF)  # fmt: skip
    assert (bp, tsd) == (P, ref[P - 5 : P])


def test_te_end_outside_right_alignment_is_not_trimmed(ref: str) -> None:
    # The right piece aligns q 95-250, i.e. consensus 200+T .. 355+T of
    # 405+T; a TE end at 380+T, past the alignment, must not move it.
    right = JunctionHit("Chr3", 95, 250, 300, P - 5, P + 150, "+", 60)
    bp, tsd = breakpoint_and_tsd(_left(200, P), right, 400 + T + 5,
                                 (200, 380 + T), _window(ref), OFF)  # fmt: skip
    assert (bp, tsd) == (P, ref[P - 5 : P])


@pytest.mark.parametrize("right_start", [P - 50, P + 50])
def test_gap_of_max_tsd_is_accepted(ref: str, right_start: int) -> None:
    # Right q_start chosen so the right piece starts exactly at the TE end:
    # cons_len - 300 + q_start = 200 + T with cons_len = 400 + T + L.
    tsd_len = max(0, P - right_start)
    right = _right(100 - tsd_len, right_start)
    got = breakpoint_and_tsd(_left(200, P), right, 400 + T + tsd_len,
                             (200, 200 + T), _window(ref), OFF)  # fmt: skip
    assert got == (P, ref[right_start:P])
    assert MAX_TSD == 50


@pytest.mark.parametrize("right_start", [P - 51, P + 51])
def test_gap_beyond_max_tsd_is_inconsistent(ref: str, right_start: int) -> None:
    tsd_len = max(0, P - right_start)
    right = _right(100 - tsd_len, right_start)
    assert breakpoint_and_tsd(_left(200, P), right, 400 + T + tsd_len,
                              (200, 200 + T), _window(ref), OFF) is None  # fmt: skip


def test_iupac_reference_bases_become_n(ref: str) -> None:
    window = list(_window(ref))
    window[P - OFF - 3] = "R"
    window[P - OFF - 1] = "y"
    bp, tsd = breakpoint_and_tsd(_left(200, P), _right(95, P - 5), 405 + T,
                                 (200, 200 + T), "".join(window), OFF)  # fmt: skip
    assert bp == P
    assert tsd == ref[P - 5 : P - 3] + "N" + ref[P - 2] + "N"


def test_breakpoint_clamped_at_zero() -> None:
    # Left aligns q 0-205 to t 0-1 (a 1 bp toy); the TE starts at 200, so
    # trimming would give 1 - 5 = -4; clamped to 0.
    left = JunctionHit("Chr3", 0, 205, 300, 0, 1, "+", 60)
    right = _right(100, 0)
    assert breakpoint_and_tsd(left, right, 400 + T, (200, 200 + T), "A" * 100,
                              0) == (0, "")  # fmt: skip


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
    # cons_len 1000, flank 200: the insert is [200, 800).
    assert te_span([_hit("A", 300, 500), _hit("B", 210, 260),
                    _hit("A", 480, 700)], 1000) == (210, 700)  # fmt: skip
    assert te_span([_hit(NO_HIT, 0, 0)], 1000) is None
    assert te_span([], 1000) is None


def test_te_span_ignores_flank_only_hits_but_keeps_full_extent() -> None:
    # Hits only in a flank (0-180, 820-1000, and 100-200 which ends where
    # the insert starts) are ignored. Hits overlapping the insert keep
    # their full extent: the aligner may put the insertion a few bases off
    # the true junction, so the TE can run past the nominal flank boundary.
    flank_only = [_hit("old", 0, 180), _hit("old", 820, 1000), _hit("old", 100, 200)]
    assert te_span(flank_only, 1000) is None
    assert te_span([*flank_only, _hit("A", 150, 300), _hit("A", 700, 900)],
                   1000) == (150, 900)  # fmt: skip


def test_te_past_nominal_right_flank_still_trims(ref: str) -> None:
    # Real HiFi case (mPing, 3 bp TSD): consensus 834 bp, the TE hit is
    # 205-635, one base past cons_len - FLANK = 634. The right piece aligns
    # q 100-300, i.e. consensus 634-834, from t P-4; the TE ends at 635, so
    # the right start moves forward 1 to P-3 and the TSD is ref[P-3:P].
    span = te_span([_hit("mPing", 205, 635, qlen=834)], 834)
    assert span == (205, 635)
    left = JunctionHit("Chr3", 0, 205, 300, P - 205, P, "+", 60)
    right = _right(100, P - 4)
    assert breakpoint_and_tsd(left, right, 834, span, _window(ref), OFF) == (
        P,
        ref[P - 3 : P],
    )


def test_insert_hits_keeps_only_hits_overlapping_the_insert() -> None:
    hits = [_hit("old", 0, 180), _hit("A", 150, 300), _hit(NO_HIT, 0, 0),
            _hit("B", 799, 900), _hit("old", 800, 1000)]  # fmt: skip
    assert [h.family for h in insert_hits(hits, 1000)] == ["A", "B"]


# --- composite inserts: pieces, gap search, split -------------------------------


def test_min_gap() -> None:
    assert MIN_GAP == 10


def test_te_pieces_merge_same_family_runs_within_10_bp() -> None:
    hits = [_hit("A", 505, 700), _hit("A", 200, 500), _hit("B", 700, 900),
            _hit("A", 950, 1100, 2000), _hit("A", 1000, 1050, 2000), _hit(NO_HIT, 0, 0)]  # fmt: skip
    assert te_pieces(hits) == [TePiece("A", 200, 700), TePiece("B", 700, 900),
                               TePiece("A", 950, 1100)]  # fmt: skip
    # 11 bp apart: two pieces of one family.
    assert te_pieces([_hit("A", 200, 500), _hit("A", 511, 700)]) == [
        TePiece("A", 200, 500), TePiece("A", 511, 700)]  # fmt: skip
    assert te_pieces([]) == []


def test_locate_gap_exact_leftmost(ref: str) -> None:
    w = _window(ref)
    g = ref[P - 5 : P + 26]
    assert locate_gap(g, w, OFF, P) == P - 5
    # Two exact copies in the window: the leftmost wins.
    doubled = w[: P - OFF + 30] + g + w[P - OFF + 30 + len(g) :]
    assert locate_gap(g, doubled, OFF, P) == P - 5
    assert locate_gap(g, w.lower(), OFF, P) == P - 5


def test_locate_gap_hamming_up_to_ten_percent(ref: str) -> None:
    w = _window(ref)
    g = ref[P - 5 : P + 25]  # 30 bp: up to 3 mismatches

    def mutate(seq: str, at: Sequence[int]) -> str:
        out = list(seq)
        for i in at:
            out[i] = "A" if out[i] != "A" else "C"
        return "".join(out)

    assert locate_gap(mutate(g, [15]), w, OFF, P) == P - 5
    assert locate_gap(mutate(g, [2, 15, 28]), w, OFF, P) == P - 5
    assert locate_gap(mutate(g, [2, 9, 15, 28]), w, OFF, P) is None


def test_locate_gap_short_gap_needs_exact_match(ref: str) -> None:
    # Gaps under GAP_HAMMING_MIN (20) bp must match exactly.
    assert GAP_HAMMING_MIN == 20
    w = _window(ref)
    g = ref[P - 5 : P + 14]  # 19 bp
    assert locate_gap(g, w, OFF, P) == P - 5
    bad = g[:9] + ("A" if g[9] != "A" else "C") + g[10:]
    assert locate_gap(bad, w, OFF, P) is None
    g20 = ref[P - 5 : P + 15]
    bad20 = g20[:9] + ("A" if g20[9] != "A" else "C") + g20[10:]
    assert locate_gap(bad20, w, OFF, P) == P - 5


def test_locate_gap_hamming_ties_go_left() -> None:
    # Two 20 bp copies, each one mismatch from the gap, starting 15 bp
    # before and 35 bp after the anchor 115 -> the left one.
    a = "ACGT" + "A" * 15
    w = "C" * 100 + a + "T" + "C" * 30 + a + "G" + "C" * 100
    assert locate_gap(a + "A", w, 0, 115) == 100


def test_locate_gap_searches_only_within_max_tsd_of_anchor(ref: str) -> None:
    # A match must start within MAX_TSD (50) bp of the anchor.
    for start, found in ((P + 50, True), (P + 51, False), (P - 50, True),
                         (P - 51, False)):  # fmt: skip
        g = ref[start : start + 30]
        assert locate_gap(g, ref, 0, P) == (start if found else None)


P2 = P + 26  # second insertion of a composite pair


def _composite(ref: str, a: str, b: str, gap: str | None = None) -> str:
    """ref[P-200:P] + a + ref[P-5:P2] + b + ref[P2-3:P2+200]."""
    g = ref[P - 5 : P2] if gap is None else gap
    return ref[P - 200 : P] + a + g + b + ref[P2 - 3 : P2 + 200]


def test_split_composite_two_insertions(ref: str) -> None:
    a, b = "A" * 300, "C" * 200
    cons = _composite(ref, a, b)
    pieces = [TePiece("teA", 200, 500), TePiece("teB", 531, 731)]
    assert cons[500:531] == ref[P - 5 : P2]
    # bp from the left junction is P; the right start is P2 - 3.
    parts = split_composite(pieces, cons, P, P2 - 3, _window(ref), OFF)
    assert parts == [Part(P, ref[P - 5 : P], ("teA",), 200, 500),
                     Part(P2, ref[P2 - 3 : P2], ("teB",), 531, 731)]  # fmt: skip


def test_split_composite_right_start_after_breakpoint_gives_empty_tsd(
    ref: str,
) -> None:
    # Gap found at s = P + 2 > bp = P -> first TSD ""; right start P2 + 1
    # after bp2 = P2 -> second TSD "".
    cons = (
        ref[P - 200 : P] + "A" * 300 + ref[P + 2 : P2] + "C" * 200 + ref[P2 : P2 + 200]
    )
    pieces = [TePiece("teA", 200, 500), TePiece("teB", 524, 724)]
    parts = split_composite(pieces, cons, P, P2 + 1, _window(ref), OFF)
    assert parts == [Part(P, "", ("teA",), 200, 500),
                     Part(P2, "", ("teB",), 524, 724)]  # fmt: skip


def test_split_composite_three_parts_and_small_gaps(ref: str) -> None:
    # teA | 31 bp gap | teB + 3 bp + teC | 31 bp gap | teD: the 3 bp gap
    # does not split, so the middle part holds teB and teC.
    p3 = P2 + 40
    g1, g2 = ref[P - 5 : P2], ref[P2 - 3 : p3]  # 31 and 43 bp
    cons = (ref[P - 200 : P] + "A" * 100 + g1 + "C" * 100 + "GTA" + "G" * 100
            + g2 + "T" * 100 + ref[p3 - 4 : p3 + 200])  # fmt: skip
    pieces = [TePiece("teA", 200, 300), TePiece("teB", 331, 431),
              TePiece("teC", 434, 534), TePiece("teD", 577, 677)]  # fmt: skip
    parts = split_composite(pieces, cons, P, p3 - 4, _window(ref), OFF)
    assert parts == [
        Part(P, ref[P - 5 : P], ("teA",), 200, 300),
        Part(P2, ref[P2 - 3 : P2], ("teB", "teC"), 331, 534),
        Part(p3, ref[p3 - 4 : p3], ("teD",), 577, 677),
    ]  # fmt: skip


def test_split_composite_merges_repeated_family_in_a_part(ref: str) -> None:
    cons = _composite(ref, "A" * 300, "C" * 200)
    pieces = [TePiece("teA", 200, 300), TePiece("teA", 303, 500),
              TePiece("teB", 531, 731)]  # fmt: skip
    parts = split_composite(pieces, cons, P, P2 - 3, _window(ref), OFF)
    assert parts is not None
    assert [(p.families, p.start, p.end) for p in parts] == [
        (("teA",), 200, 500), (("teB",), 531, 731)]  # fmt: skip


def test_split_composite_none_without_qualifying_gap(ref: str) -> None:
    w = _window(ref)
    cons = _composite(ref, "A" * 300, "C" * 200)
    # One piece, or adjacent pieces (Retro1 + mPing + Retro1, no gap).
    assert split_composite([TePiece("teA", 200, 731)], cons, P, P2 - 3, w, OFF) is None  # fmt: skip
    nested = [TePiece("Retro1", 200, 400), TePiece("mPing", 400, 500),
              TePiece("Retro1", 505, 731)]  # fmt: skip
    assert split_composite(nested, cons, P, P2 - 3, w, OFF) is None
    # A 9 bp gap is too small; overlapping pieces have no gap.
    assert split_composite([TePiece("teA", 200, 522), TePiece("teB", 531, 731)],
                           cons, P, P2 - 3, w, OFF) is None  # fmt: skip
    assert split_composite([TePiece("teA", 200, 600), TePiece("teB", 531, 731)],
                           cons, P, P2 - 3, w, OFF) is None  # fmt: skip


def test_split_composite_needs_increasing_breakpoints(ref: str) -> None:
    # The gap ref[P-5:P2] ends at P2 = P + 26: the second part's breakpoint.
    # A first breakpoint at or after it gives no split.
    cons = _composite(ref, "A" * 300, "C" * 200)
    pieces = [TePiece("teA", 200, 500), TePiece("teB", 531, 731)]
    w = _window(ref)
    assert split_composite(pieces, cons, P2, P2 - 3, w, OFF) is None
    assert split_composite(pieces, cons, P2 - 1, P2 - 3, w, OFF) is not None


def test_split_composite_ignores_far_copy_of_the_gap(ref: str) -> None:
    # An exact copy of the gap 800 bp before the site, leftmost in the old
    # +-1000 bp search, is out of reach; the copy at the site splits.
    w = _window(ref)
    g = ref[P - 5 : P2]
    far = P - 805 - OFF
    w2 = w[:far] + g + w[far + len(g) :]
    cons = _composite(ref, "A" * 300, "C" * 200)
    pieces = [TePiece("teA", 200, 500), TePiece("teB", 531, 731)]
    parts = split_composite(pieces, cons, P, P2 - 3, w2, OFF)
    assert parts is not None
    assert [(p.breakpoint, p.tsd) for p in parts] == [(P, ref[P - 5 : P]),
                                                      (P2, ref[P2 - 3 : P2])]  # fmt: skip


def test_split_composite_same_family_gap_absent_is_one_site(ref: str) -> None:
    # Two teA pieces 31 bp apart whose gap is not near the site: no split.
    gap = _rand(31, random.Random(98))
    cons = _composite(ref, "A" * 300, "A" * 200, gap=gap)
    pieces = [TePiece("teA", 200, 500), TePiece("teA", 531, 731)]
    assert split_composite(pieces, cons, P, P2 - 3, _window(ref), OFF) is None


def test_split_composite_none_when_gap_not_in_reference(ref: str) -> None:
    gap = _rand(31, random.Random(99))
    assert locate_gap(gap, _window(ref), OFF, P) is None
    cons = _composite(ref, "A" * 300, "C" * 200, gap=gap)
    pieces = [TePiece("teA", 200, 500), TePiece("teB", 531, 731)]
    assert split_composite(pieces, cons, P, P2 - 3, _window(ref), OFF) is None


def test_split_composite_none_when_a_tsd_is_too_long(ref: str) -> None:
    cons = _composite(ref, "A" * 300, "C" * 200)
    pieces = [TePiece("teA", 200, 500), TePiece("teB", 531, 731)]
    w = _window(ref)
    # The gap starts at P - 5: from a breakpoint 46 bp after it, it is out
    # of reach (51 > 50)...
    assert split_composite(pieces, cons, P + 46, P2 - 3, w, OFF) is None
    # ... and so is a right start 51 bp before bp2 = P2.
    assert split_composite(pieces, cons, P, P2 - 51, w, OFF) is None
    assert split_composite(pieces, cons, P, P2 + 51, w, OFF) is None
    assert split_composite(pieces, cons, P, P2 - 50, w, OFF) is not None


# --- pick_junction --------------------------------------------------------------


def _jh(qs: int, qe: int, ts: int, te: int, strand: str = "+",
        seq: str = "Chr3", mapq: int = 60) -> JunctionHit:  # fmt: skip
    return JunctionHit(seq, qs, qe, 300, ts, te, strand, mapq)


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


def test_pick_junction_prefers_mapq_above_zero() -> None:
    # The mapq-0 hit has the smaller q_start but a mapq > 0 hit exists.
    a = _jh(0, 200, 4800, 5000, mapq=0)
    b = _jh(5, 200, 4805, 5000, mapq=12)
    assert pick_junction([a, b], "Chr3", 5000, "left") == b
    # Only mapq-0 hits: they are still used.
    c = _jh(3, 200, 4803, 5000, mapq=0)
    assert pick_junction([c, a], "Chr3", 5000, "left") == a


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


# --- place_calls (real minimap2) -------------------------------------------------

needs_minimap2 = pytest.mark.skipif(
    shutil.which("minimap2") is None, reason="minimap2 not on PATH"
)

GP = 10_000  # true insertion point on the synthetic genome
ZERO_STATS = {"calls": 0, "consensus": 0, "single_read": 0, "unplaced": 0,
              "junction_unaligned": 0, "junction_inconsistent": 0,
              "te_unannotated": 0, "tsd_ambiguous": 0, "composite_split": 0,
              "nested": 0, "duplicate": 0, "one_sided": 0,
              "clip_family_mismatch": 0, "skipped": 0}  # fmt: skip
TSD5 = 5
MERGE = 50  # merge window passed to place_calls (HiFi / ONT-HQ cluster window)


def _sub(seq: str, rate: float, rng: random.Random) -> str:
    """Substitute each base with probability ``rate``."""
    return "".join(
        rng.choice([b for b in BASES if b != c]) if rng.random() < rate else c
        for c in seq
    )


@pytest.fixture(scope="module")
def world(tmp_path_factory: pytest.TempPathFactory) -> dict:
    rng = random.Random(23)
    genome = _rand(20_000, rng)
    te = _rand(1000, rng)
    d = tmp_path_factory.mktemp("place")
    gfa = d / "genome.fa"
    gfa.write_text(">Chr3\n" + "\n".join(genome[i : i + 60]
                                        for i in range(0, len(genome), 60)) + "\n")  # fmt: skip
    pysam.faidx(str(gfa))
    lib = d / "te.fa"
    lib.write_text(f">synTE\n{te}\n")
    other = d / "other.fa"
    other.write_text(f">otherTE\n{_rand(1000, rng)}\n")
    return {"genome": genome, "te": te, "gfa": gfa, "lib": lib, "other": other,
            "dir": d}  # fmt: skip


def _read_sig(world: dict, sid: str, read: str, rng: random.Random,
              lf: int = 200) -> Signature:  # fmt: skip
    g = world["genome"]
    insert = _sub(world["te"] + g[GP - TSD5 : GP], 0.01, rng)
    return Signature(
        signature_id=sid, kind=SignatureKind.INS,
        locus=Locus("ref", "Chr3", GP - 7, GP - 7, "+"), insert_length=len(insert),
        clip_side=ClipSide.NONE, read_id=read, query_start=0, query_end=0,
        mapq=60, sequence=insert, left_flank=g[GP - lf : GP],
        right_flank=g[GP : GP + 200],
    )  # fmt: skip


def _clip_sig(world: dict, sid: str, read: str) -> Signature:
    """A RIGHT clip too short (90 bp) to place a clip-only call."""
    g = world["genome"]
    return Signature(
        signature_id=sid, kind=SignatureKind.CLIP,
        locus=Locus("ref", "Chr3", GP, GP, "+"), insert_length=90,
        clip_side=ClipSide.RIGHT, read_id=read, query_start=0, query_end=0,
        mapq=60, sequence=world["te"][:90], left_flank=g[GP - 200 : GP],
        right_flank="",
    )  # fmt: skip


def _cluster(cid: str, sigs: Sequence[Signature], pos: int) -> Cluster:
    return Cluster(cid, Locus("ref", "Chr3", pos, pos, "+"), len(sigs), 0, 0, 0, 0,
                   (), tuple(s.signature_id for s in sigs))  # fmt: skip


def _call(cid: str, cluster_ids: Sequence[str], pos: int,
          tier: CallTier = CallTier.SPANNING, family: str = "synTE") -> Call:  # fmt: skip
    return Call(
        call_id=cid, locus=Locus("ref", "Chr3", pos, pos, "+"), tier=tier,
        filters=(), family=family, te_strand="+" if family != NO_HIT else ".",
        family_fraction=1.0, strand_fraction=1.0, te_read_fraction=1.0,
        n_reads=4, n_ins=4, n_split_ins=0, n_clip_left=0, n_clip_right=0,
        median_insert_length=1005, median_te_coverage=0.99,
        median_identity=0.99, nested=False, cluster_ids=tuple(cluster_ids),
    )  # fmt: skip


def _run(world: dict, calls, clusters, sigs, stats=None, lib=None) -> list[Site]:
    return place_calls(
        calls, {c.cluster_id: c for c in clusters},
        {s.signature_id: s for s in sigs}, world["gfa"], lib or world["lib"],
        engine="spoa", threads=1, workdir=world["dir"], merge_window=MERGE,
        stats=stats,
    )  # fmt: skip


@needs_minimap2
def test_place_calls_consensus(world: dict) -> None:
    rng = random.Random(5)
    sigs = [_read_sig(world, f"s{i}", f"r{i}", rng) for i in range(4)]
    stats: dict[str, int] = {}
    sites = _run(world, [_call("ref:Chr3:9993", ["k1"], GP - 7)],
                 [_cluster("k1", sigs, GP - 7)], sigs, stats)  # fmt: skip
    assert len(sites) == 1
    s = sites[0]
    assert s.placement is Placement.CONSENSUS
    assert s.breakpoint == GP
    assert s.tsd == world["genome"][GP - TSD5 : GP].upper()
    assert s.families == ("synTE",)
    assert s.site_id == f"ref:Chr3:{GP}"
    assert s.split_from == ""
    assert s.call.call_id == "ref:Chr3:9993"
    # consensus = 200 + TE (1000) + TSD (5) + 200 when the reads agree.
    assert s.consensus_length == 1405
    # insert_length is the TE span, i.e. len(te_sequence).
    assert abs(len(s.te_sequence) - 1000) <= 5
    assert s.insert_length == len(s.te_sequence)
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1}
    assert not list(world["dir"].glob(".lr-place.*"))


@needs_minimap2
def test_place_calls_single_read(world: dict) -> None:
    sig = _read_sig(world, "s1", "r1", random.Random(9))
    sites = _run(world, [_call("c1", ["k1"], GP - 7)], [_cluster("k1", [sig], GP)],
                 [sig])  # fmt: skip
    assert [(s.placement, s.breakpoint) for s in sites] == [(Placement.SINGLE_READ, GP)]


@needs_minimap2
def test_place_calls_unplaced(world: dict) -> None:
    rng = random.Random(3)
    short = [_read_sig(world, f"s{i}", f"r{i}", rng, lf=150) for i in range(3)]
    clips = [_clip_sig(world, f"c{i}", f"q{i}") for i in range(3)]
    calls = [_call("a", ["k1"], GP - 7),
             _call("b", ["k2"], GP + 40, tier=CallTier.CLIP_ONLY, family=NO_HIT)]  # fmt: skip
    clusters = [_cluster("k1", short, GP - 7), _cluster("k2", clips, GP + 40)]
    stats: dict[str, int] = {}
    sites = _run(world, calls, clusters, short + clips, stats)
    by_call = {s.call.call_id: s for s in sites}
    a, b = by_call["a"], by_call["b"]
    assert (a.placement, a.breakpoint, a.tsd, a.te_sequence, a.consensus_length,
            a.insert_length, a.families) == (Placement.UNPLACED, GP - 7, "", "",
                                             0, 0, ("synTE",))  # fmt: skip
    assert (b.placement, b.breakpoint, b.families) == (Placement.UNPLACED, GP + 40, ())
    assert [s.call.call_id for s in sites] == ["a", "b"]
    assert stats == {**ZERO_STATS, "calls": 2, "unplaced": 2}


def test_place_calls_ids_order_and_missing(tmp_path: Path) -> None:
    # Only unplaced calls: no minimap2 and no genome reads are needed.
    gfa, lib = tmp_path / "g.fa", tmp_path / "te.fa"
    gfa.write_text(">Chr3\nACGT\n")
    lib.write_text(">synTE\nACGT\n")
    w = {"gfa": gfa, "lib": lib, "dir": tmp_path}
    calls = [_call("z", [], 500), _call("y", [], 100), _call("x", [], 500)]
    sites = _run(w, calls, [], [])
    assert [(s.site_id, s.call.call_id) for s in sites] == [
        ("ref:Chr3:100", "y"), ("ref:Chr3:500", "x"), ("ref:Chr3:500.1", "z"),
    ]  # fmt: skip
    with pytest.raises(ValueError, match="'k9'"):
        _run(w, [_call("a", ["k9"], 5)], [], [])
    with pytest.raises(ValueError, match="'s9'"):
        _run(w, [_call("a", ["k1"], 5)], [Cluster("k1", Locus("ref", "Chr3", 5, 5, "+"),
             1, 1, 0, 0, 0, (5,), ("s9",))], [])  # fmt: skip


def _filtered(call: Call, *filters: FilterReason) -> Call:
    return replace(call, filters=tuple(filters))


def test_place_calls_skips_filtered_calls(tmp_path: Path,
                                          monkeypatch: pytest.MonkeyPatch) -> None:  # fmt: skip
    # L7: a call lr-call filtered is not placed: no consensus, no minimap2,
    # and its clusters/signatures need not be given.
    def no_consensus(*a, **k):
        raise AssertionError("consensus built for a skipped call")

    monkeypatch.setattr(place_mod, "consensus", no_consensus)
    gfa, lib = tmp_path / "g.fa", tmp_path / "te.fa"
    gfa.write_text(">Chr3\nACGT\n")
    lib.write_text(">synTE\nACGT\n")
    calls = [
        _call("p", [], 500),
        _filtered(_call("f1", ["k_missing"], 500), FilterReason.LOW_SUPPORT),
        _filtered(_call("f2", ["k_missing2"], 2010, tier=CallTier.CLIP_ONLY,
                        family=NO_HIT),
                  FilterReason.NO_TE_HIT, FilterReason.LOW_SUPPORT),
        _filtered(_call("f3", ["k1"], 1990, tier=CallTier.CLIP_ONLY,
                        family="Gypsy1"), FilterReason.FEW_TE_READS),
    ]  # fmt: skip
    # k1 exists but names a missing signature: still fine for a skipped call.
    clusters = {"k1": Cluster("k1", Locus("ref", "Chr3", 1990, 1990, "+"), 1, 0, 0,
                              0, 1, (), ("s_missing",))}  # fmt: skip
    stats: dict[str, int] = {}
    sites = place_calls(calls, clusters, {}, gfa, lib, engine="spoa", threads=1,
                        workdir=tmp_path, merge_window=MERGE, stats=stats,
                        ref_copies=[COPY])  # fmt: skip
    by_call = {s.call.call_id: s for s in sites}
    assert by_call["p"].placement is Placement.UNPLACED
    for cid, call in (("f1", calls[1]), ("f2", calls[2])):
        s = by_call[cid]
        assert (s.placement, s.breakpoint, s.tsd, s.consensus_length,
                s.insert_length, s.split_from, s.te_sequence, s.call) == (
            Placement.SKIPPED, call.locus.start, "", 0, 0, "", "", call)  # fmt: skip
    assert by_call["f1"].families == ("synTE",)
    assert by_call["f2"].families == ()
    # Rule 19 still applies to a skipped clip-only site: it is placement-
    # independent (tier, call position, family); COPY is Gypsy1 [1000, 2000).
    assert by_call["f3"].placement is Placement.SKIPPED
    assert by_call["f3"].call.filters == (FilterReason.FEW_TE_READS,
                                          FilterReason.REF_TE_BOUNDARY)  # fmt: skip
    # Skipped sites take part in site_id numbering (by call_id at one position).
    assert [(s.site_id, s.call.call_id) for s in sites] == [
        ("ref:Chr3:500", "f1"), ("ref:Chr3:500.1", "p"),
        ("ref:Chr3:1990", "f3"), ("ref:Chr3:2010", "f2"),
    ]  # fmt: skip
    assert stats == {**ZERO_STATS, "calls": 4, "unplaced": 1, "skipped": 3}
    assert stats["calls"] == sum(stats[k] for k in (
        "consensus", "single_read", "one_sided", "unplaced", "skipped"))  # fmt: skip
    out = tmp_path / "ins.fa"
    assert write_insert_fasta(out, sites) == 0
    assert out.read_text() == ""


@needs_minimap2
def test_place_calls_skipped_call_leaves_pass_sites_unchanged(
    world: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    rng = random.Random(5)
    sigs = [_read_sig(world, f"s{i}", f"r{i}", rng) for i in range(4)]
    other = [_read_sig(world, f"t{i}", f"u{i}", rng) for i in range(4)]
    clusters = [_cluster("k1", sigs, GP - 7), _cluster("k2", other, GP - 7)]
    passed = _call("ref:Chr3:9993", ["k1"], GP - 7)
    # Before L7 this filtered call had its own consensus (it would place at GP).
    filt = _filtered(_call("ref:Chr3:9993.f", ["k2"], GP - 7),
                     FilterReason.LOW_TE_FRACTION)  # fmt: skip
    groups: list[int] = []
    real = place_mod.consensus

    def counting(segs, engine):
        groups.append(len(segs))
        return real(segs, engine)

    monkeypatch.setattr(place_mod, "consensus", counting)
    alone = _run(world, [passed], clusters, sigs + other)
    assert len(groups) == 1
    stats: dict[str, int] = {}
    both = _run(world, [passed, filt], clusters, sigs + other, stats)
    assert len(groups) == 2  # one more consensus: the passed call's only
    (p,) = [s for s in both if s.call.passed]
    (f,) = [s for s in both if not s.call.passed]
    assert p == alone[0]
    assert p.placement is Placement.CONSENSUS and p.breakpoint == GP
    assert (f.placement, f.breakpoint, f.te_sequence) == (Placement.SKIPPED, GP - 7, "")
    assert stats == {**ZERO_STATS, "calls": 2, "consensus": 1, "skipped": 1}


def test_families_in_order_merges_consecutive_runs() -> None:
    hits = [_hit("A", 0, 100), _hit("A", 90, 300), _hit("B", 300, 500),
            _hit("A", 500, 700)]  # fmt: skip
    assert families_in_order(list(reversed(hits))) == ("A", "B", "A")
    assert families_in_order([_hit(NO_HIT, 0, 0)]) == ()


def _write_genome(path: Path, seq: str) -> Path:
    path.write_text(">Chr3\n" + "\n".join(seq[i : i + 60]
                                          for i in range(0, len(seq), 60)) + "\n")  # fmt: skip
    pysam.faidx(str(path))
    return path


def _sigs_for(genome: str, insert: str, n: int, right_at: int = GP) -> list[Signature]:
    """``n`` identical reads: genome[:GP] + insert + genome[right_at:]."""
    return [
        Signature(
            signature_id=f"s{i}", kind=SignatureKind.INS,
            locus=Locus("ref", "Chr3", GP, GP, "+"), insert_length=len(insert),
            clip_side=ClipSide.NONE, read_id=f"r{i}", query_start=0, query_end=0,
            mapq=60, sequence=insert, left_flank=genome[GP - 200 : GP],
            right_flank=genome[right_at : right_at + 200],
        )
        for i in range(n)
    ]  # fmt: skip


def _place_one(d: Path, genome: str, lib_text: str, sigs: list[Signature],
               stats: dict | None = None, pos: int = GP) -> Site:  # fmt: skip
    gfa = _write_genome(d / "g.fa", genome)
    lib = d / "te.fa"
    lib.write_text(lib_text)
    cl = _cluster("k1", sigs, pos)
    sites = place_calls([_call("c1", ["k1"], pos)], {"k1": cl},
                        {s.signature_id: s for s in sigs}, gfa, lib, engine="spoa",
                        threads=1, workdir=d, merge_window=MERGE,
                        stats=stats)  # fmt: skip
    assert len(sites) == 1
    return sites[0]


@needs_minimap2
def test_library_te_in_flank_does_not_move_breakpoint(tmp_path: Path) -> None:
    # An old copy of a library TE ends 20 bp before the site; it sits in the
    # consensus left flank and must not count as the new insert.
    rng = random.Random(2)
    old = _rand(300, rng)
    genome = _rand(GP - 320, rng) + old + _rand(20, rng) + _rand(10_000, rng)
    new = _rand(800, rng)
    sigs = _sigs_for(genome, new + genome[GP - 5 : GP], 3)
    s = _place_one(tmp_path, genome, f">synTE\n{new}\n>oldTE\n{old}\n", sigs)
    assert (s.placement, s.breakpoint, s.tsd) == (Placement.CONSENSUS, GP,
                                                  genome[GP - 5 : GP])  # fmt: skip
    assert s.families == ("synTE",)
    assert len(s.te_sequence) <= 805


@needs_minimap2
@pytest.mark.parametrize("insert_len", [60, 90, 150])
def test_short_inserts_place_exactly(tmp_path: Path, insert_len: int) -> None:
    # insert = TE + 5 bp TSD copy; the junction pieces hold at most the
    # insert, so the left piece cannot align through the right flank.
    rng = random.Random(1)
    genome = _rand(20_000, rng)
    te = _rand(insert_len - 5, rng)
    sigs = _sigs_for(genome, te + genome[GP - 5 : GP], 3)
    stats: dict[str, int] = {}
    s = _place_one(tmp_path, genome, f">synTE\n{te}\n", sigs, stats)
    assert (s.placement, s.breakpoint, s.tsd) == (Placement.CONSENSUS, GP,
                                                  genome[GP - 5 : GP])  # fmt: skip
    assert stats["te_unannotated"] == 0


@needs_minimap2
def test_insert_below_annotation_limit_stays_near_site(tmp_path: Path) -> None:
    # A 40 bp insert (35 bp TE, below min_ins_len 50) gets no TE hit from
    # minimap2, so nothing is trimmed and a chance match of the TE ends to
    # the flanking reference may shift the junctions by a base or two; the
    # left piece must still stop at the site, not run 55 bp into the right
    # flank as when it held 100 insert bases.
    rng = random.Random(1)
    genome = _rand(20_000, rng)
    te = _rand(35, rng)
    sigs = _sigs_for(genome, te + genome[GP - 5 : GP], 3)
    stats: dict[str, int] = {}
    s = _place_one(tmp_path, genome, f">synTE\n{te}\n", sigs, stats)
    assert s.placement is Placement.CONSENSUS
    assert abs(s.breakpoint - GP) <= 3
    assert stats["te_unannotated"] == 1


@needs_minimap2
def test_large_target_gap_is_inconsistent(tmp_path: Path, world: dict) -> None:
    # A 100 bp target-site deletion: the right flank resumes at GP + 100.
    genome = world["genome"]
    sigs = _sigs_for(genome, world["te"], 3, right_at=GP + 100)
    stats: dict[str, int] = {}
    s = _place_one(tmp_path, genome, f">synTE\n{world['te']}\n", sigs, stats)
    assert (s.placement, s.breakpoint, s.tsd, s.consensus_length) == (
        Placement.UNPLACED,
        GP,
        "",
        0,
    )
    assert stats == {**ZERO_STATS, "calls": 1, "unplaced": 1,
                     "junction_inconsistent": 1}  # fmt: skip


@needs_minimap2
def test_junction_far_from_call_is_unaligned(world: dict) -> None:
    rng = random.Random(5)
    sigs = [_read_sig(world, f"s{i}", f"r{i}", rng) for i in range(3)]
    stats: dict[str, int] = {}
    (s,) = _run(world, [_call("c1", ["k1"], GP + 5000)],
                [_cluster("k1", sigs, GP + 5000)], sigs, stats)  # fmt: skip
    assert (s.placement, s.breakpoint) == (Placement.UNPLACED, GP + 5000)
    assert stats == {**ZERO_STATS, "calls": 1, "unplaced": 1,
                     "junction_unaligned": 1}  # fmt: skip


@needs_minimap2
def test_consensus_without_te_hit_keeps_call_family(world: dict) -> None:
    rng = random.Random(5)
    sigs = [_read_sig(world, f"s{i}", f"r{i}", rng) for i in range(3)]
    stats: dict[str, int] = {}
    (s,) = _run(world, [_call("c1", ["k1"], GP)], [_cluster("k1", sigs, GP)], sigs,
                stats, lib=world["other"])  # fmt: skip
    assert (s.placement, s.breakpoint) == (Placement.CONSENSUS, GP)
    assert s.families == ("synTE",)
    assert (s.te_sequence, s.insert_length) == ("", 0)
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1, "te_unannotated": 1}
    (s,) = _run(world, [_call("c1", ["k1"], GP, family=NO_HIT)],
                [_cluster("k1", sigs, GP)], sigs, lib=world["other"])  # fmt: skip
    assert s.families == ()


@needs_minimap2
def test_iupac_in_reference_tsd_counts_ambiguous(tmp_path: Path, world: dict) -> None:
    genome = world["genome"]
    sigs = _sigs_for(genome, world["te"] + genome[GP - 5 : GP], 3)
    marked = genome[: GP - 3] + "R" + genome[GP - 2 :]
    stats: dict[str, int] = {}
    s = _place_one(tmp_path, marked, f">synTE\n{world['te']}\n", sigs, stats)
    assert (s.placement, s.breakpoint) == (Placement.CONSENSUS, GP)
    assert s.tsd == genome[GP - 5 : GP - 3] + "N" + genome[GP - 2 : GP]
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1, "tsd_ambiguous": 1}


@needs_minimap2
def test_temp_dir_removed_after_minimap2_failure(
    tmp_path: Path, world: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    def boom(cmd, out, err):
        raise RuntimeError("minimap2 failed (exit 1): fake")

    monkeypatch.setattr(place_mod, "run_minimap2", boom)
    rng = random.Random(5)
    sigs = [_read_sig(world, f"s{i}", f"r{i}", rng) for i in range(2)]
    w = {**world, "dir": tmp_path}
    with pytest.raises(RuntimeError, match="fake"):
        _run(w, [_call("c1", ["k1"], GP)], [_cluster("k1", sigs, GP)], sigs)
    assert not list(tmp_path.glob(".lr-place.*"))


@needs_minimap2
def test_place_calls_marks_duplicate_sites(world: dict) -> None:
    # Two calls from the same reads place at the same breakpoint with the
    # same reads: the tie goes to the smaller site_id ("ref:Chr3:10000"
    # over "ref:Chr3:10000.1", i.e. call c1 over c2).
    rng = random.Random(5)
    sigs = [_read_sig(world, f"s{i}", f"r{i}", rng) for i in range(3)]
    stats: dict[str, int] = {}
    sites = _run(world, [_call("c2", ["k1"], GP), _call("c1", ["k1"], GP)],
                 [_cluster("k1", sigs, GP)], sigs, stats)  # fmt: skip
    assert [(s.site_id, s.call.call_id, s.call.filters) for s in sites] == [
        (f"ref:Chr3:{GP}", "c1", ()),
        (f"ref:Chr3:{GP}.1", "c2", (FilterReason.DUPLICATE,)),
    ]  # fmt: skip
    assert stats["duplicate"] == 1


# --- dedup_sites -----------------------------------------------------------------


def _dsite(sid: str, bp: int, family: str = "A", n_reads: int = 4,
           placement: Placement = Placement.CONSENSUS, seq: str = "Chr3",
           ref_id: str = "ref", filters: tuple = (),
           families: tuple | None = None) -> Site:  # fmt: skip
    call = Call(
        call_id=f"call_{sid}", locus=Locus(ref_id, seq, bp, bp, "+"),
        tier=CallTier.SPANNING, filters=filters, family=family, te_strand="+",
        family_fraction=1.0, strand_fraction=1.0, te_read_fraction=1.0,
        n_reads=n_reads, n_ins=n_reads, n_split_ins=0, n_clip_left=0,
        n_clip_right=0, median_insert_length=500, median_te_coverage=0.99,
        median_identity=0.99, nested=False, cluster_ids=("k",),
    )  # fmt: skip
    fams = (family,) if families is None else families
    return Site(sid, call, bp, "", placement, 0, 0, fams, "", "")


def _dups(sites: list[Site]) -> list[str]:
    return [s.site_id for s in sites if FilterReason.DUPLICATE in s.call.filters]


def test_dedup_keeps_site_with_more_reads() -> None:
    a, b = _dsite("a", 100, n_reads=3), _dsite("b", 130, n_reads=5)
    out = dedup_sites([a, b], 50)
    assert _dups(out) == ["a"]
    assert out[0].call.filters == (FilterReason.DUPLICATE,)
    assert out[0].call.call_id == "call_a"  # only filters change
    assert out[1] == b
    assert _dups(dedup_sites([_dsite("a", 100, n_reads=6), b], 50)) == ["b"]


def test_dedup_window_is_inclusive() -> None:
    assert _dups(dedup_sites([_dsite("a", 100), _dsite("b", 150)], 50)) == ["b"]
    assert _dups(dedup_sites([_dsite("a", 100), _dsite("b", 151)], 50)) == []


def test_dedup_tie_prefers_placed_then_smaller_site_id() -> None:
    unplaced = _dsite("a", 100, placement=Placement.UNPLACED)
    one_sided = _dsite("b", 110, placement=Placement.ONE_SIDED)
    placed = _dsite("c", 120, placement=Placement.SINGLE_READ)
    assert _dups(dedup_sites([unplaced, placed], 50)) == ["a"]
    assert _dups(dedup_sites([one_sided, placed], 50)) == ["b"]
    # Same reads, both placed (CONSENSUS and SINGLE_READ rank equal):
    # smaller site_id wins.
    cons = _dsite("d", 90, placement=Placement.CONSENSUS)
    assert _dups(dedup_sites([cons, placed], 50)) == ["d"]
    assert _dups(dedup_sites([_dsite("z", 90), _dsite("y", 120)], 50)) == ["z"]


def test_dedup_chains_compare_against_kept_site() -> None:
    # 140 loses to 100; 180 is 80 bp from the kept 100, so it stays.
    out = dedup_sites([_dsite("a", 100, n_reads=5), _dsite("b", 140, n_reads=3),
                       _dsite("c", 180, n_reads=2)], 50)  # fmt: skip
    assert _dups(out) == ["b"]
    # 140 beats 100 and becomes the kept site; 185 is 45 bp from it.
    out = dedup_sites([_dsite("a", 100, n_reads=2), _dsite("b", 140, n_reads=5),
                       _dsite("c", 185, n_reads=3)], 50)  # fmt: skip
    assert _dups(out) == ["a", "c"]


def test_dedup_processes_in_breakpoint_order_and_keeps_input_order() -> None:
    sites = [_dsite("c", 185, n_reads=3), _dsite("a", 100, n_reads=2),
             _dsite("b", 140, n_reads=5)]  # fmt: skip
    out = dedup_sites(sites, 50)
    assert [s.site_id for s in out] == ["c", "a", "b"]
    assert _dups(out) == ["c", "a"]


def test_dedup_family_key_is_first_family_else_call_family() -> None:
    assert _dups(dedup_sites([_dsite("a", 100, "A"), _dsite("b", 110, "B")],
                             50)) == []  # fmt: skip
    nested = _dsite("a", 100, "X", families=("A", "B"), n_reads=2)
    assert _dups(dedup_sites([nested, _dsite("b", 110, "A")], 50)) == ["a"]
    bare = _dsite("a", 100, "A", families=(), n_reads=2)
    assert _dups(dedup_sites([bare, _dsite("b", 110, "A")], 50)) == ["a"]


def test_dedup_keeps_sites_on_other_sequences() -> None:
    assert _dups(dedup_sites([_dsite("a", 100), _dsite("b", 110, seq="Chr4")],
                             50)) == []  # fmt: skip
    assert _dups(dedup_sites([_dsite("a", 100), _dsite("b", 110, ref_id="alt")],
                             50)) == []  # fmt: skip


def test_dedup_leaves_filtered_sites_alone() -> None:
    low = (FilterReason.LOW_SUPPORT,)
    big = _dsite("a", 100, n_reads=9, filters=low)
    small = _dsite("b", 110, n_reads=2)
    out = dedup_sites([big, small], 50)
    assert out == [big, small]
    assert _dups(dedup_sites([_dsite("a", 100, filters=low),
                              _dsite("b", 110, filters=low)], 50)) == []  # fmt: skip


def test_dedup_never_marks_parts_of_one_split_call() -> None:
    # Two same-family parts of one composite call 26 bp apart are two
    # insertions, not a duplicate; a third site of another call 30 bp after
    # the second part is compared with that part (the later kept one).
    a = replace(_dsite("a", 100), split_from="c1")
    b = replace(_dsite("b", 126), split_from="c1")
    assert _dups(dedup_sites([a, b], 50)) == []
    c = _dsite("c", 156, n_reads=2)
    assert _dups(dedup_sites([a, b, c], 50)) == ["c"]
    # Parts of different split calls are compared as usual.
    d = replace(_dsite("d", 126, n_reads=2), split_from="c2")
    assert _dups(dedup_sites([a, d], 50)) == ["d"]


def test_dedup_split_sibling_survives_when_its_part_loses() -> None:
    # d (9 reads) beats part a of split call c1; part b is a separate
    # insertion and is not compared with d, which stands for a.
    a = replace(_dsite("a", 100), split_from="c1")
    b = replace(_dsite("b", 126), split_from="c1")
    d = _dsite("d", 101, n_reads=9)
    assert _dups(dedup_sites([a, b, d], 50)) == ["a"]


def test_dedup_rejects_negative_window() -> None:
    with pytest.raises(ValueError, match="merge_window"):
        dedup_sites([], -1)


# --- ref_te_boundary (rule 19) ---------------------------------------------------

# One Gypsy1 copy on Chr3 at [1000, 2000) (0-based, end exclusive): its
# boundaries are 1000 and 2000. Window 50 (inclusive).
COPY = RefCopy("c1", "Chr3", 1000, 2000, "Gypsy1", "Gypsy1", "+")


def _bsite(sid: str, bp: int, *, tier: CallTier = CallTier.CLIP_ONLY,
           placement: Placement = Placement.CONSENSUS, family: str = "Gypsy1",
           families: tuple | None = None, filters: tuple = (),
           seq: str = "Chr3") -> Site:  # fmt: skip
    site = _dsite(sid, bp, family=family, placement=placement, seq=seq,
                  filters=filters, families=families)  # fmt: skip
    return replace(site, call=replace(site.call, tier=tier))


def _flagged(sites: list[Site]) -> list[str]:
    return [s.site_id for s in sites
            if FilterReason.REF_TE_BOUNDARY in s.call.filters]  # fmt: skip


def test_ref_te_boundary_clip_only_near_copy_end_is_flagged() -> None:
    # 2030 is 30 bp right of the copy end 2000 (<= 50).
    out = flag_ref_te_boundary([_bsite("a", 2030)], [COPY], 50)
    assert out[0].call.filters == (FilterReason.REF_TE_BOUNDARY,)
    assert out[0].call.call_id == "call_a"  # only filters change


def test_ref_te_boundary_near_copy_start_and_inside_is_flagged() -> None:
    # 970 is 30 bp before the start 1000; 1040 is 40 bp inside it.
    sites = [_bsite("a", 970), _bsite("b", 1040)]
    assert _flagged(flag_ref_te_boundary(sites, [COPY], 50)) == ["a", "b"]


def test_ref_te_boundary_spanning_site_never_flagged() -> None:
    site = _bsite("a", 2030, tier=CallTier.SPANNING)
    assert flag_ref_te_boundary([site], [COPY], 50) == [site]


def test_ref_te_boundary_other_family_not_flagged() -> None:
    site = _bsite("a", 2030, family="Copia1")
    assert flag_ref_te_boundary([site], [COPY], 50) == [site]


def test_ref_te_boundary_family_is_first_of_families() -> None:
    # The call family is Copia1, but the site's first family is Gypsy1.
    site = _bsite("a", 2030, family="Copia1", families=("Gypsy1", "Copia1"))
    assert _flagged(flag_ref_te_boundary([site], [COPY], 50)) == ["a"]
    # No families: the call family decides.
    other = _bsite("b", 2030, families=())
    assert _flagged(flag_ref_te_boundary([other], [COPY], 50)) == ["b"]


def test_ref_te_boundary_window_is_inclusive() -> None:
    # 2050 is 50 bp from 2000 (flagged); 2060 is 60 (not); 940 is 60 bp
    # before 1000 (not); 950 is 50 bp before 1000 (flagged); 2000, the
    # exclusive end itself, is 0 bp from it (flagged, also with window 0).
    sites = [_bsite("a", 2050), _bsite("b", 2060), _bsite("c", 940),
             _bsite("d", 950), _bsite("e", 2000)]  # fmt: skip
    assert _flagged(flag_ref_te_boundary(sites, [COPY], 50)) == ["a", "d", "e"]
    assert _flagged(flag_ref_te_boundary(sites, [COPY], 0)) == ["e"]


def test_ref_te_boundary_clip_only_inside_same_family_copy_is_flagged() -> None:
    # 1300 is 300 bp inside [1000, 2000), far beyond the window from either
    # end: reads of a non-reference copy clipped where it differs from the
    # reference copy (L5b gate, 2026-12-02).
    site = _bsite("a", 1300)
    assert _flagged(flag_ref_te_boundary([site], [COPY], 50)) == ["a"]
    assert _flagged(flag_ref_te_boundary([site], [COPY], 0)) == ["a"]
    # The copy start is inside; a ONE_SIDED placement of a clip-only call too.
    one = _bsite("b", 1000, placement=Placement.ONE_SIDED)
    assert _flagged(flag_ref_te_boundary([one], [COPY], 0)) == ["b"]


def test_ref_te_boundary_inside_other_family_copy_not_flagged() -> None:
    site = _bsite("a", 1300, family="Copia1")
    assert flag_ref_te_boundary([site], [COPY], 50) == [site]


def test_ref_te_boundary_spanning_tier_inside_copy_not_flagged() -> None:
    site = _bsite("a", 1300, tier=CallTier.SPANNING)
    assert flag_ref_te_boundary([site], [COPY], 50) == [site]


def test_ref_te_boundary_one_sided_spanning_tier_not_flagged() -> None:
    # Only the call tier decides: a spanning-tier call is never flagged,
    # whatever its placement (lr-place makes ONE_SIDED sites only from
    # clip-only calls).
    site = _bsite("a", 1010, tier=CallTier.SPANNING, placement=Placement.ONE_SIDED)
    assert flag_ref_te_boundary([site], [COPY], 50) == [site]


def test_ref_te_boundary_inside_overlapping_copies_flagged_once() -> None:
    # 1500 is inside COPY (Gypsy1) and inside an overlapping Copia1 copy.
    copies = [RefCopy("c2", "Chr3", 1200, 2500, "Copia1", "Copia1", "+"), COPY]
    (out,) = flag_ref_te_boundary([_bsite("a", 1500)], copies, 50)
    assert out.call.filters == (FilterReason.REF_TE_BOUNDARY,)
    # Two overlapping same-family copies: still one filter.
    twin = RefCopy("c3", "Chr3", 1400, 1600, "Gypsy1", "Gypsy1", "+")
    (out,) = flag_ref_te_boundary([_bsite("a", 1500)], [COPY, twin], 50)
    assert out.call.filters == (FilterReason.REF_TE_BOUNDARY,)


def test_ref_te_boundary_inside_long_copy_behind_short_one() -> None:
    # A long copy [0, 10000) and a short later one [100, 200): the copy
    # starting nearest before 5000 ends at 200, but 5000 is inside the long
    # copy (a running max end, not only the nearest start, decides).
    copies = [RefCopy("s", "Chr3", 100, 200, "Gypsy1", "Gypsy1", "+"),
              RefCopy("l", "Chr3", 0, 10000, "Gypsy1", "Gypsy1", "+")]  # fmt: skip
    sites = [_bsite("a", 5000), _bsite("b", 10051), _bsite("c", 10050)]
    assert _flagged(flag_ref_te_boundary(sites, copies, 50)) == ["a", "c"]


def test_ref_te_boundary_other_sequence_not_flagged() -> None:
    site = _bsite("a", 2030, seq="Chr1")
    assert flag_ref_te_boundary([site], [COPY], 50) == [site]


def test_ref_te_boundary_appends_after_duplicate() -> None:
    site = _bsite("a", 2030, filters=(FilterReason.LOW_SUPPORT,
                                      FilterReason.DUPLICATE))  # fmt: skip
    (out,) = flag_ref_te_boundary([site], [COPY], 50)
    assert ",".join(map(str, out.call.filters)) == (
        "low_support,duplicate,ref_te_boundary")  # fmt: skip


def test_ref_te_boundary_many_copies_and_order_kept() -> None:
    # Copies of two families on two sequences, given unsorted; sites keep
    # their order. b (Chr1, 5020) is 20 bp from the Gypsy1 copy end 5000.
    copies = [RefCopy("c3", "Chr1", 4000, 5000, "Gypsy1", "Gypsy1", "+"),
              RefCopy("c2", "Chr3", 3000, 3500, "Copia1", "Copia1", "-"),
              COPY]  # fmt: skip
    sites = [_bsite("a", 3480), _bsite("b", 5020, seq="Chr1"),
             _bsite("c", 3480, family="Copia1"), _bsite("d", 999)]  # fmt: skip
    out = flag_ref_te_boundary(sites, copies, 50)
    assert [s.site_id for s in out] == ["a", "b", "c", "d"]
    # a: Gypsy1 at 3480, outside [1000, 2000) and 1480 bp from 2000 -> not;
    # c: Copia1 3480 is inside [3000, 3500) -> flagged; d: 1 bp from 1000
    # -> flagged.
    assert _flagged(out) == ["b", "c", "d"]


def test_ref_te_boundary_rejects_negative_window() -> None:
    with pytest.raises(ValueError, match="window"):
        flag_ref_te_boundary([], [], -1)


def test_place_calls_flags_ref_te_boundary_before_dedup(world: dict) -> None:
    # Neither call has segments, so both are UNPLACED at their call position
    # and no minimap2 runs. The clip-only call (6 reads, at GP) is 20 bp from
    # the spanning call (4 reads, at GP + 20); a synTE copy ends at GP - 10.
    # Flagged first, the clip-only site is no longer PASS and cannot win
    # dedup: the spanning site stays PASS. (Dedup first would drop the
    # spanning site as a duplicate and then flag the clip-only one.)
    clip = replace(_call("clip", ["k1"], GP, tier=CallTier.CLIP_ONLY),
                   n_reads=6)  # fmt: skip
    span = _call("span", ["k2"], GP + 20)
    copy = RefCopy("rc1", "Chr3", GP - 500, GP - 10, "synTE", "synTE", "+")
    clusters = [_cluster("k1", [], GP), _cluster("k2", [], GP + 20)]
    sites = place_calls(
        [clip, span], {c.cluster_id: c for c in clusters}, {}, world["gfa"],
        world["lib"], engine="spoa", threads=1, workdir=world["dir"],
        merge_window=MERGE, ref_copies=[copy],
    )  # fmt: skip
    assert [(s.call.call_id, s.call.filters) for s in sites] == [
        ("clip", (FilterReason.REF_TE_BOUNDARY,)), ("span", ())]  # fmt: skip
    # Without copies, dedup is unchanged: the clip-only site (more reads)
    # wins and the spanning site is a duplicate.
    sites = place_calls(
        [clip, span], {c.cluster_id: c for c in clusters}, {}, world["gfa"],
        world["lib"], engine="spoa", threads=1, workdir=world["dir"],
        merge_window=MERGE,
    )  # fmt: skip
    assert [(s.call.call_id, s.call.filters) for s in sites] == [
        ("clip", ()), ("span", (FilterReason.DUPLICATE,))]  # fmt: skip


# --- composite inserts (real minimap2) -------------------------------------------


def _place_sites(d: Path, genome: str, lib_text: str, sigs: list[Signature],
                 stats: dict | None = None) -> list[Site]:  # fmt: skip
    gfa = _write_genome(d / "g.fa", genome)
    lib = d / "te.fa"
    lib.write_text(lib_text)
    return place_calls([_call("c1", ["k1"], GP)], {"k1": _cluster("k1", sigs, GP)},
                       {s.signature_id: s for s in sigs}, gfa, lib, engine="spoa",
                       threads=1, workdir=d, merge_window=MERGE,
                       stats=stats)  # fmt: skip


@needs_minimap2
@pytest.mark.parametrize(("spacing", "mismatch"), [(26, False), (26, True),
                                                   (200, False)])  # fmt: skip
def test_composite_insert_splits_into_two_sites(
    tmp_path: Path, spacing: int, mismatch: bool
) -> None:
    # Reads: genome[..p1] + A + genome[p1-5 : p2] + B + genome[p2-3 ..]
    # (insertion A at p1 with a 5 bp TSD, B at p2 with a 3 bp TSD). With a
    # 200 bp spacing the right start is 197 bp after the breakpoint, which
    # rule 6 alone would reject.
    rng = random.Random(4)
    genome = _rand(20_000, rng)
    a, b = _rand(800, rng), _rand(600, rng)
    p1, p2 = GP, GP + spacing
    gap = genome[p1 - 5 : p2]
    if mismatch:  # one consensus base differs from the reference
        gap = gap[:15] + ("A" if gap[15] != "A" else "C") + gap[16:]
    insert = a + gap + b + genome[p2 - 3 : p2]
    sigs = _sigs_for(genome, insert, 3, right_at=p2)
    stats: dict[str, int] = {}
    sites = _place_sites(tmp_path, genome, f">teA\n{a}\n>teB\n{b}\n", sigs, stats)
    cons_len = 200 + len(insert) + 200
    assert [(s.site_id, s.breakpoint, s.tsd, s.families, s.split_from,
             s.placement, s.consensus_length) for s in sites] == [
        (f"ref:Chr3:{p1}", p1, genome[p1 - 5 : p1], ("teA",), "c1",
         Placement.CONSENSUS, cons_len),
        (f"ref:Chr3:{p2}", p2, genome[p2 - 3 : p2], ("teB",), "c1",
         Placement.CONSENSUS, cons_len),
    ]  # fmt: skip
    assert [s.te_sequence for s in sites] == [a, b]
    assert [s.insert_length for s in sites] == [800, 600]
    assert all(s.call.call_id == "c1" for s in sites)
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1, "composite_split": 1}


@needs_minimap2
def test_nested_insert_stays_one_site(tmp_path: Path) -> None:
    # Retro1 + mPing + Retro1 with no gap between them.
    rng = random.Random(6)
    genome = _rand(20_000, rng)
    retro, mping = _rand(600, rng), _rand(430, rng)
    insert = retro + mping + retro + genome[GP - 5 : GP]
    sigs = _sigs_for(genome, insert, 3)
    stats: dict[str, int] = {}
    (s,) = _place_sites(tmp_path, genome, f">Retro1\n{retro}\n>mPing\n{mping}\n",
                        sigs, stats)  # fmt: skip
    assert (s.breakpoint, s.tsd, s.families, s.split_from) == (
        GP,
        genome[GP - 5 : GP],
        ("Retro1", "mPing", "Retro1"),
        "",
    )
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1, "nested": 1}


@needs_minimap2
def test_composite_gap_not_in_reference_stays_one_site(tmp_path: Path) -> None:
    rng = random.Random(4)
    genome = _rand(20_000, rng)
    a, b = _rand(800, rng), _rand(600, rng)
    gap = _rand(31, random.Random(77))
    p2 = GP + 26
    insert = a + gap + b + genome[p2 - 3 : p2]
    sigs = _sigs_for(genome, insert, 3, right_at=p2)
    stats: dict[str, int] = {}
    (s,) = _place_sites(tmp_path, genome, f">teA\n{a}\n>teB\n{b}\n", sigs, stats)
    # Not split: one site at the left junction; the right side starts at
    # p2 - 3 = GP + 23, after the breakpoint, so the TSD is empty.
    assert (s.placement, s.breakpoint, s.tsd, s.families, s.split_from) == (
        Placement.CONSENSUS,
        GP,
        "",
        ("teA", "teB"),
        "",
    )
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1, "nested": 1}


# --- clip-only placement -----------------------------------------------------------


def _csig(sid: str, read: str, side: ClipSide, clip: str, flank: str) -> Signature:
    """A CLIP signature: RIGHT has the inner flank on the left, LEFT on the right."""
    right = side is ClipSide.RIGHT
    return Signature(
        signature_id=sid, kind=SignatureKind.CLIP,
        locus=Locus("ref", "Chr3", GP, GP, "+"), insert_length=len(clip),
        clip_side=side, read_id=read, query_start=0, query_end=0, mapq=60,
        sequence=clip, left_flank=flank if right else "",
        right_flank="" if right else flank,
    )  # fmt: skip


def test_clip_constants() -> None:
    assert (CLIP_TAKE, MIN_CLIP) == (300, 100)


def test_clip_segments_left_side_from_right_clips() -> None:
    # Left side: flank[-200:] + clip[:300] of RIGHT clips with >= 100 bases.
    sigs = [
        _csig("s1", "r1", ClipSide.RIGHT, "A" * 50 + "C" * 400, "x" * 50 + "L" * 200),
        _csig("s2", "r2", ClipSide.RIGHT, "G" * 99, "L" * 200),  # clip < 100
        _csig("s3", "r3", ClipSide.RIGHT, "G" * 100, "L" * 199),  # flank < 200
        _csig("s4", "r4", ClipSide.LEFT, "T" * 400, "R" * 200),  # other side
        _sig("s5", "r5", "TTTT"),  # not a clip
        _csig("s6", "r6", ClipSide.RIGHT, "T" * 100, "L" * 200),
    ]
    assert clip_segments(sigs, "left") == ["L" * 200 + "A" * 50 + "C" * 250,
                                           "L" * 200 + "T" * 100]  # fmt: skip


def test_clip_segments_right_side_from_left_clips() -> None:
    # Right side: clip[-300:] + flank[:200] of LEFT clips.
    sigs = [
        _csig("s1", "r1", ClipSide.LEFT, "A" * 400 + "C" * 50, "R" * 200 + "y" * 9),
        _csig("s2", "r2", ClipSide.LEFT, "G" * 99, "R" * 200),
        _csig("s3", "r3", ClipSide.RIGHT, "T" * 400, "L" * 200),
    ]
    assert clip_segments(sigs, "right") == ["A" * 250 + "C" * 50 + "R" * 200]
    with pytest.raises(ValueError, match="side"):
        clip_segments(sigs, "middle")


def test_clip_segments_one_per_read_and_cap() -> None:
    # r1: the longest clip wins; r2: equal lengths -> smallest signature_id.
    sigs = [
        _csig("s1", "r1", ClipSide.RIGHT, "A" * 150, "L" * 200),
        _csig("s2", "r1", ClipSide.RIGHT, "C" * 120 + "G" * 40, "L" * 200),
        _csig("s9", "r2", ClipSide.RIGHT, "T" * 200, "L" * 200),
        _csig("s5", "r2", ClipSide.RIGHT, "A" * 200, "L" * 200),
    ]
    assert clip_segments(sigs, "left") == ["L" * 200 + "C" * 120 + "G" * 40,
                                           "L" * 200 + "A" * 200]  # fmt: skip
    many = [_csig(f"s{i:02d}", f"r{i:02d}", ClipSide.RIGHT, "A" * (100 + i),
                  "L" * 200) for i in reversed(range(25))]  # fmt: skip
    segs = clip_segments(many, "left")
    assert [len(x) - 200 for x in segs] == list(range(100, 120))


def test_clip_piece() -> None:
    cons = "L" * 200 + "A" * 150 + "C" * 150
    assert clip_piece(cons, "left") == "L" * 200 + "A" * 100
    cons = "A" * 150 + "C" * 150 + "R" * 200
    assert clip_piece(cons, "right") == "C" * 100 + "R" * 200


def test_clip_te_hits_overlap_the_clipped_part_only() -> None:
    # Left consensus 500: clipped part [200, 500); right: [0, 300).
    hits = [_hit("flankL", 0, 200, 500), _hit("A", 190, 500, 500),
            _hit(NO_HIT, 0, 0, 500), _hit("flankR", 300, 500, 500)]  # fmt: skip
    assert [h.family for h in clip_te_hits(hits, 500, "left")] == ["A", "flankR"]
    assert [h.family for h in clip_te_hits(hits, 500, "right")] == ["flankL", "A"]


def test_clip_junction_end_left_trims_back_to_te_start() -> None:
    # Left piece aligned one base into the TE (q 0-201 -> t ..GP+1); the TE
    # starts at consensus 200, so the end moves back 1 to GP.
    hit = JunctionHit("Chr3", 0, 201, 300, GP - 200, GP + 1, "+", 60)
    assert clip_junction_end(hit, 500, [_hit("A", 200, 500, 500)], "left") == GP
    # A hit only in the flank does not count: no trimming.
    assert clip_junction_end(hit, 500, [_hit("A", 0, 150, 500)], "left") == GP + 1
    assert clip_junction_end(hit, 500, [], "left") == GP + 1


def test_clip_junction_end_right_trims_forward_to_te_end() -> None:
    # Right consensus 500, piece = cons[200:500]; aligned q 98-300 ->
    # consensus 298-500 at t GP-7. The TE ends at consensus 300, so the
    # start moves forward 2 to GP-5.
    hit = JunctionHit("Chr3", 98, 300, 300, GP - 7, GP + 195, "+", 60)
    assert clip_junction_end(hit, 500, [_hit("A", 0, 300, 500)], "right") == GP - 5
    assert clip_junction_end(hit, 500, [_hit("A", 350, 500, 500)], "right") == GP - 7
    assert clip_junction_end(hit, 500, [], "right") == GP - 7


def test_clip_side_family_is_nearest_the_junction() -> None:
    # Left side: the first family in query order; right side: the last.
    hits = [_hit("B", 150, 300, 500), _hit("A", 0, 150, 500), _hit(NO_HIT, 0, 0)]
    assert clip_side_family(hits, "left") == "A"
    assert clip_side_family(hits, "right") == "B"
    assert clip_side_family([], "right") is None


CLIP_LENGTHS = (350, 800, 2000)


@pytest.fixture(scope="module")
def clip_world(tmp_path_factory: pytest.TempPathFactory) -> dict:
    # A 6 kb TE inserted at GP with a 5 bp TSD: the sample reads
    # genome[:GP] + te + genome[GP-5:]. Reads ending inside the TE give
    # RIGHT clips (aligned up to GP, clip = te[:k]); reads starting inside
    # it give LEFT clips (aligned from GP-5, clip = te[-k:]).
    rng = random.Random(31)
    genome = _rand(30_000, rng)
    te = _rand(6000, rng)
    d = tmp_path_factory.mktemp("clip")
    gfa = _write_genome(d / "g.fa", genome)
    lib = d / "te.fa"
    lib.write_text(f">synTE\n{te}\n")
    split = d / "split.fa"
    split.write_text(f">teA\n{te[:3000]}\n>teB\n{te[3000:]}\n")
    return {"genome": genome, "te": te, "gfa": gfa, "lib": lib, "split": split,
            "dir": d}  # fmt: skip


def _clip_sigs(cw: dict, side: ClipSide, lengths: Sequence[int] = CLIP_LENGTHS,
               seed: int = 7) -> list[Signature]:  # fmt: skip
    rng = random.Random(seed)
    g, te = cw["genome"], cw["te"]
    out = []
    for i, k in enumerate(lengths):
        if side is ClipSide.RIGHT:
            clip, flank = te[:k], g[GP - 200 : GP]
        else:
            clip, flank = te[-k:], g[GP - 5 : GP + 195]
        out.append(_csig(f"{side}{i}", f"{side}_r{i}", side, _sub(clip, 0.01, rng),
                         flank))  # fmt: skip
    return out


def _clip_run(cw: dict, sigs: list[Signature], family: str = "synTE",
              lib: Path | None = None, stats: dict | None = None) -> Site:  # fmt: skip
    call = _call("c1", ["k1"], GP - 3, tier=CallTier.CLIP_ONLY, family=family)
    (site,) = place_calls(
        [call], {"k1": _cluster("k1", sigs, GP - 3)},
        {s.signature_id: s for s in sigs}, cw["gfa"], lib or cw["lib"],
        engine="spoa", threads=1, workdir=cw["dir"], merge_window=MERGE,
        stats=stats,
    )  # fmt: skip
    return site


@needs_minimap2
def test_clip_only_both_sides_gives_breakpoint_and_tsd(clip_world: dict) -> None:
    sigs = _clip_sigs(clip_world, ClipSide.RIGHT) + _clip_sigs(clip_world,
                                                               ClipSide.LEFT)  # fmt: skip
    stats: dict[str, int] = {}
    s = _clip_run(clip_world, sigs, stats=stats)
    g = clip_world["genome"]
    assert (s.placement, s.breakpoint, s.tsd) == (Placement.CONSENSUS, GP,
                                                  g[GP - 5 : GP])  # fmt: skip
    assert s.families == ("synTE",)
    # consensus_length is the left consensus: 200 flank + 300 clip bases.
    assert (s.te_sequence, s.insert_length, s.consensus_length) == ("", 0, 500)
    assert s.site_id == f"ref:Chr3:{GP}"
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1}
    assert not list(clip_world["dir"].glob(".lr-place.*"))


@needs_minimap2
def test_clip_only_one_side(clip_world: dict) -> None:
    # Only RIGHT clips: the left junction alone; breakpoint = its end, GP.
    stats: dict[str, int] = {}
    s = _clip_run(clip_world, _clip_sigs(clip_world, ClipSide.RIGHT), stats=stats)
    assert (s.placement, s.breakpoint, s.tsd, s.families, s.consensus_length,
            s.insert_length, s.te_sequence) == (Placement.ONE_SIDED, GP, "",
                                                ("synTE",), 500, 0, "")  # fmt: skip
    assert stats == {**ZERO_STATS, "calls": 1, "one_sided": 1}
    # Only LEFT clips: the right junction alone; breakpoint = its start, the
    # TSD start GP - 5.
    s = _clip_run(clip_world, _clip_sigs(clip_world, ClipSide.LEFT))
    assert (s.placement, s.breakpoint, s.tsd) == (Placement.ONE_SIDED, GP - 5, "")


@needs_minimap2
def test_clip_only_short_clips_are_ignored(clip_world: dict) -> None:
    # RIGHT clips of 99 bp give no left side: one-sided from the LEFT clips.
    short = _clip_sigs(clip_world, ClipSide.RIGHT, lengths=(99, 99, 99))
    s = _clip_run(clip_world, short + _clip_sigs(clip_world, ClipSide.LEFT))
    assert (s.placement, s.breakpoint) == (Placement.ONE_SIDED, GP - 5)
    # Only short clips: unplaced at the call position.
    stats: dict[str, int] = {}
    s = _clip_run(clip_world, short, stats=stats)
    assert (s.placement, s.breakpoint, s.families) == (Placement.UNPLACED, GP - 3,
                                                       ("synTE",))  # fmt: skip
    assert stats == {**ZERO_STATS, "calls": 1, "unplaced": 1}


@needs_minimap2
def test_clip_only_family_mismatch_keeps_call_family(clip_world: dict) -> None:
    # Library teA = te[:3000], teB = te[3000:]: the left clips hit teA, the
    # right clips teB.
    sigs = _clip_sigs(clip_world, ClipSide.RIGHT) + _clip_sigs(clip_world,
                                                               ClipSide.LEFT)  # fmt: skip
    stats: dict[str, int] = {}
    s = _clip_run(clip_world, sigs, family="teA", lib=clip_world["split"],
                  stats=stats)  # fmt: skip
    assert (s.placement, s.breakpoint, s.families) == (Placement.CONSENSUS, GP,
                                                       ("teA",))  # fmt: skip
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1,
                     "clip_family_mismatch": 1}  # fmt: skip
    s = _clip_run(clip_world, sigs, family=NO_HIT, lib=clip_world["split"])
    assert s.families == ()
    # One side only takes that side's family, whatever the call says.
    s = _clip_run(clip_world, _clip_sigs(clip_world, ClipSide.LEFT), family="teA",
                  lib=clip_world["split"])  # fmt: skip
    assert (s.placement, s.families) == (Placement.ONE_SIDED, ("teB",))


@needs_minimap2
def test_clip_only_without_te_hit_keeps_call_family(clip_world: dict) -> None:
    other = clip_world["dir"] / "other.fa"
    other.write_text(f">otherTE\n{_rand(2000, random.Random(8))}\n")
    sigs = _clip_sigs(clip_world, ClipSide.RIGHT) + _clip_sigs(clip_world,
                                                               ClipSide.LEFT)  # fmt: skip
    stats: dict[str, int] = {}
    s = _clip_run(clip_world, sigs, lib=other, stats=stats)
    assert (s.placement, s.breakpoint, s.families) == (Placement.CONSENSUS, GP,
                                                       ("synTE",))  # fmt: skip
    assert stats == {**ZERO_STATS, "calls": 1, "consensus": 1, "te_unannotated": 1}


@needs_minimap2
def test_clip_only_large_target_gap_is_inconsistent(clip_world: dict) -> None:
    # The right side resumes 100 bp after the left junction (> MAX_TSD).
    g, te = clip_world["genome"], clip_world["te"]
    right = [_csig(f"x{i}", f"xr{i}", ClipSide.LEFT, te[-k:], g[GP + 100 : GP + 300])
             for i, k in enumerate(CLIP_LENGTHS)]  # fmt: skip
    stats: dict[str, int] = {}
    s = _clip_run(clip_world, _clip_sigs(clip_world, ClipSide.RIGHT) + right,
                  stats=stats)  # fmt: skip
    assert (s.placement, s.breakpoint, s.tsd) == (Placement.UNPLACED, GP - 3, "")
    assert stats == {**ZERO_STATS, "calls": 1, "unplaced": 1,
                     "junction_inconsistent": 1}  # fmt: skip


# --- insert FASTA ------------------------------------------------------------------


def test_write_insert_fasta(tmp_path: Path) -> None:
    seq = "ACGT" * 30 + "GG"  # 122 bases: lines of 60, 60, 2
    a = replace(_dsite("ref:Chr3:100", 100, families=("A", "B")), tsd="TTAAC",
                te_sequence=seq)  # fmt: skip
    b = replace(_dsite("ref:Chr3:200", 200, families=()), te_sequence="ACG",
                placement=Placement.SINGLE_READ, split_from="c9")  # fmt: skip
    empty = _dsite("ref:Chr3:300", 300)  # no te_sequence: no record
    out = tmp_path / "S.te_insertions.fa"
    assert write_insert_fasta(out, [a, empty, b]) == 2
    assert out.read_text() == (
        ">ref:Chr3:100 family=A,B tsd=TTAAC placement=consensus "
        "call=call_ref:Chr3:100\n"
        f"{seq[:60]}\n{seq[60:120]}\nGG\n"
        ">ref:Chr3:200 family=. tsd=. placement=single_read call=call_ref:Chr3:200\n"
        "ACG\n"
    )
    assert not (tmp_path / "S.te_insertions.fa.partial").exists()
    with pytest.raises(FileExistsError):
        write_insert_fasta(out, [a])
    assert out.read_text().count(">") == 2


def test_write_insert_fasta_removes_partial_on_failure(tmp_path: Path) -> None:
    def boom():
        yield replace(_dsite("x", 1), te_sequence="ACGT")
        raise RuntimeError("boom")

    out = tmp_path / "S.te_insertions.fa"
    with pytest.raises(RuntimeError, match="boom"):
        write_insert_fasta(out, boom())
    assert list(tmp_path.iterdir()) == []


@needs_minimap2
def test_place_calls_threads_give_identical_sites(world: dict,
                                                  clip_world: dict) -> None:  # fmt: skip
    # Spanning calls and a clip-only call (two side consensuses) give the
    # same sites with consensus in a 2-process pool as in-process.
    rng = random.Random(5)
    sigs = [_read_sig(world, f"s{i}", f"r{i}", rng) for i in range(3)]
    calls = [_call("c1", ["k1"], GP), _call("c2", ["k1"], GP + 2)]
    clusters = {"k1": _cluster("k1", sigs, GP)}

    def run(threads: int) -> list[Site]:
        return place_calls(calls, clusters, {s.signature_id: s for s in sigs},
                           world["gfa"], world["lib"], engine="spoa",
                           threads=threads, workdir=world["dir"],
                           merge_window=MERGE)  # fmt: skip

    assert run(2) == run(1)
    csigs = _clip_sigs(clip_world, ClipSide.RIGHT) + _clip_sigs(clip_world,
                                                                ClipSide.LEFT)  # fmt: skip
    call = _call("c1", ["k1"], GP - 3, tier=CallTier.CLIP_ONLY)

    def clip_run(threads: int) -> list[Site]:
        return place_calls([call], {"k1": _cluster("k1", csigs, GP - 3)},
                           {s.signature_id: s for s in csigs}, clip_world["gfa"],
                           clip_world["lib"], engine="spoa", threads=threads,
                           workdir=clip_world["dir"], merge_window=MERGE)  # fmt: skip

    assert clip_run(2) == clip_run(1)


def test_consensuses_pool_matches_in_process() -> None:
    rng = random.Random(4)
    base = [_rand(400, rng) for _ in range(3)]
    groups = [[_sub(b, 0.02, rng) for _ in range(4)] for b in base] + [["acgt"]]
    one = consensuses(groups, "spoa", 1)
    assert one[-1] == "ACGT"
    assert consensuses(groups, "spoa", 3) == one
    assert consensuses([], "spoa", 2) == []
