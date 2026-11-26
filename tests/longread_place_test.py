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
from pathlib import Path

import pysam
import pytest

from RelocaTE3.longread.model import (
    NO_HIT, Call, CallTier, ClipSide, Cluster, Locus, Placement, Signature,
    SignatureKind, Site, TeHit,
)  # fmt: skip
from RelocaTE3.longread.place import (
    FLANK, JUNCTION_INSERT, MAX_READS, WINDOW, JunctionHit, breakpoint_and_tsd,
    families_in_order, junction_pieces, pick_junction, place_calls,
    spanning_segments, te_span,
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


# --- place_calls (real minimap2) -------------------------------------------------

needs_minimap2 = pytest.mark.skipif(
    shutil.which("minimap2") is None, reason="minimap2 not on PATH"
)

GP = 10_000  # true insertion point on the synthetic genome
TSD5 = 5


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
    return {"genome": genome, "te": te, "gfa": gfa, "lib": lib, "dir": d}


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
    g = world["genome"]
    return Signature(
        signature_id=sid, kind=SignatureKind.CLIP,
        locus=Locus("ref", "Chr3", GP, GP, "+"), insert_length=500,
        clip_side=ClipSide.RIGHT, read_id=read, query_start=0, query_end=0,
        mapq=60, sequence=world["te"][:500], left_flank=g[GP - 200 : GP],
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


def _run(world: dict, calls, clusters, sigs, stats=None) -> list[Site]:
    return place_calls(
        calls, {c.cluster_id: c for c in clusters},
        {s.signature_id: s for s in sigs}, world["gfa"], world["lib"],
        engine="spoa", threads=1, workdir=world["dir"], stats=stats,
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
    assert s.insert_length == 1005
    assert abs(len(s.te_sequence) - 1000) <= 5
    assert stats == {"calls": 1, "consensus": 1, "single_read": 0, "unplaced": 0,
                     "junction_unaligned": 0}  # fmt: skip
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
    assert stats == {"calls": 2, "consensus": 0, "single_read": 0, "unplaced": 2,
                     "junction_unaligned": 0}  # fmt: skip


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


def test_families_in_order_merges_consecutive_runs() -> None:
    hits = [_hit("A", 0, 100), _hit("A", 90, 300), _hit("B", 300, 500),
            _hit("A", 500, 700)]  # fmt: skip
    assert families_in_order(list(reversed(hits))) == ("A", "B", "A")
    assert families_in_order([_hit(NO_HIT, 0, 0)]) == ()
