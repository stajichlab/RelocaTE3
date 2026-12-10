"""Long-read genotyping (L5): Wilson interval, binomial class, ref reads.

Expected values are worked by hand (natural logs, 4 dp) in the comments.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pysam
import pytest

import RelocaTE3.longread.genotype as genotype_mod
from RelocaTE3.longread.genotype import (
    classify, genotype_sites, is_ref_read, wilson_interval,
)  # fmt: skip
from RelocaTE3.longread.model import (
    Call, CallTier, Cluster, FilterReason, Locus, Placement, Site,
)  # fmt: skip

# --- wilson_interval -------------------------------------------------------
# z = 1.96, z^2 = 3.8416, n = 10: z^2/n = 0.38416, denominator d = 1.38416.
# centre = (p + z^2/(2n)) / d; half = z * sqrt(p(1-p)/n + z^2/(4n^2)) / d.
#   k=0:  centre = 0.19208/1.38416 = 0.13877; half = 1.96*sqrt(0.009604)/d
#         = 1.96*0.098/1.38416 = 0.13877 -> (0.0000, 0.2775)
#   k=5:  centre = (0.5 + 0.19208)/1.38416 = 0.5;
#         half = 1.96*sqrt(0.025 + 0.009604)/d = 1.96*0.186021/1.38416
#         = 0.26341 -> (0.2366, 0.7634)
#   k=10: mirror of k=0 -> (0.7225, 1.0000)


@pytest.mark.parametrize(
    ("k", "n", "low", "high"),
    [(0, 10, 0.0, 0.2775), (5, 10, 0.2366, 0.7634), (10, 10, 0.7225, 1.0)],
)
def test_wilson_interval_hand_values(k, n, low, high):
    lo, hi = wilson_interval(k, n)
    assert round(lo, 4) == low
    assert round(hi, 4) == high
    assert 0.0 <= lo <= k / n <= hi <= 1.0  # clamped, never -1e-17 or 1+1e-16


def test_wilson_interval_depth_zero():
    assert wilson_interval(0, 0) == (0.0, 0.0)


# --- classify --------------------------------------------------------------
# e = 0.02, somatic p fixed at 0.15. ln 0.98 = -0.020203, ln 0.02 = -3.912023,
# ln 0.5 = -0.693147, ln 0.15 = -1.897120, ln 0.85 = -0.162519. At n = 30:
#   het     = 30 * -0.693147                      = -20.7944 for every k
#   somatic = k*-1.897120 + (30-k)*-0.162519      = -4.8756 - 1.734601 k
#   absent  = k*-3.912023 + (30-k)*-0.020203      = -0.6061 - 3.891820 k
#   hom     = k*-0.020203 + (30-k)*-3.912023
#   somatic > absent when 2.157219 k > 4.2695, k > 1.98: smallest somatic k 2
#     (k=1: absent -4.4979, somatic -6.6102; k=2: somatic -8.3448 > absent
#     -8.3897).
#   somatic > het when 1.734601 k < 15.9188, k < 9.18: largest somatic k 9
#     (k=9: somatic -20.4870 > het -20.7944; k=10: somatic -22.2216 < het).
#   hom > het: k=24: -0.4849 - 23.4721 = -23.9570 < het; k=25: -0.5051 -
#     19.5601 = -20.0652 > het: largest het k 24, smallest hom k 25.


@pytest.mark.parametrize(
    ("k", "n", "expected"),
    [
        (30, 30, "homozygous"),  # hom -0.6061 vs het -20.7944
        (15, 15 + 15, "heterozygous"),  # het -20.7944 vs somatic -30.8946
        (3, 30, "somatic_insertion"),  # somatic -10.0794 vs absent -12.2815
        (6, 30, "somatic_insertion"),  # somatic -15.2832 vs het -20.7944
        (0, 30, "other"),  # absent -0.6061 vs somatic -4.8756
        (1, 30, "other"),  # boundary: largest k called absent
        (2, 30, "somatic_insertion"),  # boundary: smallest somatic k
        (9, 30, "somatic_insertion"),  # boundary: largest somatic k
        (10, 30, "heterozygous"),  # boundary: smallest heterozygous k
        (24, 30, "heterozygous"),  # boundary: largest heterozygous k
        (25, 30, "homozygous"),  # boundary: smallest homozygous k
    ],
)
def test_classify_classes_and_positive_margin(k, n, expected):
    genotype, margin = classify(k, n)
    assert genotype == expected
    assert margin > 0.0


@pytest.mark.parametrize(
    ("k", "n", "margin"),
    [
        (30, 30, 20.1883),  # hom -0.6061 - het -20.7944
        (3, 30, 2.2022),  # somatic -10.0794 - absent -12.2815
        (0, 30, 4.2695),  # absent -0.6061 - somatic -4.8756
        (1, 30, 2.1123),  # absent -4.4979 - somatic -6.6102
        (2, 30, 0.0450),  # somatic -8.3448 - absent -8.3897
        (9, 30, 0.3074),  # somatic -20.4870 - het -20.7944
        (10, 30, 1.4272),  # het -20.7944 - somatic -22.2216
        (25, 30, 0.7292),  # hom -20.0652 - het -20.7944
    ],
)
def test_classify_margin_is_log_likelihood_gap(k, n, margin):
    assert round(classify(k, n)[1], 4) == margin


def test_classify_somatic_af_option_moves_the_model():
    # somatic_af 0.3 (ln 0.3 = -1.203973, ln 0.7 = -0.356675) moves the
    # largest somatic k at n = 30 from 9 to 11:
    #   k=11: 11*-1.203973 + 19*-0.356675 = -13.2437 - 6.7768 = -20.0205 > het
    #   k=12: 12*-1.203973 + 18*-0.356675 = -14.4477 - 6.4202 = -20.8678 < het
    assert classify(10, 30)[0] == "heterozygous"  # at the default 0.15
    assert classify(11, 30, somatic_af=0.3)[0] == "somatic_insertion"
    assert classify(12, 30, somatic_af=0.3)[0] == "heterozygous"


def test_classify_low_depth_is_other():
    assert classify(2, 2) == ("other", 0.0)
    assert classify(0, 0) == ("other", 0.0)
    # 4 < min_depth 5 even when every read is alt.
    assert classify(4, 4) == ("other", 0.0)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"error_rate": 0.0},
        {"error_rate": -0.01},
        {"error_rate": 0.15},  # not below somatic_af 0.15
        {"error_rate": 0.2},
        {"somatic_af": 0.5},
        {"somatic_af": 0.6},
        {"somatic_af": 0.02},  # not above error_rate 0.02
        {"min_depth": 0},
    ],
)
def test_classify_rejects_bad_parameters(kwargs):
    with pytest.raises(ValueError):
        classify(5, 10, **kwargs)


# --- is_ref_read -----------------------------------------------------------
# One 20 kb reference; breakpoint 10000, flank 100 -> window [9900, 10100].
BP = 10000
HEADER = pysam.AlignmentHeader.from_dict(
    {"HD": {"VN": "1.6"}, "SQ": [{"SN": "Chr3", "LN": 20000}]}
)
M, I, D, S = 0, 1, 2, 4  # noqa: E741  (pysam CIGAR op codes)


def _aln(start, cigar, *, mapq=60, flag=0):
    a = pysam.AlignedSegment(HEADER)
    a.query_name = "r1"
    a.flag = flag
    a.reference_id = 0
    a.reference_start = start
    a.mapping_quality = mapq
    a.cigartuples = cigar
    qlen = sum(n for op, n in cigar if op in (M, I, S))
    a.query_sequence = "A" * qlen
    return a


def test_crossing_read_is_ref():
    assert is_ref_read(_aln(9000, [(M, 2000)]), BP)  # 9000..11000


def test_read_exactly_spanning_window_is_ref():
    assert is_ref_read(_aln(9900, [(M, 200)]), BP)  # 9900..10100


def test_read_ending_one_short_is_not_ref():
    assert not is_ref_read(_aln(9000, [(M, 1099)]), BP)  # ends 10099 < 10100


def test_read_starting_one_late_is_not_ref():
    assert not is_ref_read(_aln(9901, [(M, 1000)]), BP)  # starts 9901 > 9900


def test_large_deletion_in_window_is_not_ref():
    # 9000 + 1000 = deletion at 10000..10060, inside [9900, 10100].
    assert not is_ref_read(_aln(9000, [(M, 1000), (D, 60), (M, 1000)]), BP)


def test_same_deletion_far_away_is_ref():
    # 9000 + 700 = deletion at 9700..9760, 140 bp before the window.
    assert is_ref_read(_aln(9000, [(M, 700), (D, 60), (M, 1300)]), BP)


def test_deletion_ending_inside_window_is_not_ref():
    # 9000 + 880 = deletion at 9880..9940, overlapping the window start.
    assert not is_ref_read(_aln(9000, [(M, 880), (D, 60), (M, 1200)]), BP)


def test_small_insertion_in_window_is_ref():
    # 40 bp insertion at 10000: below min_indel 50.
    assert is_ref_read(_aln(9000, [(M, 1000), (I, 40), (M, 1000)]), BP)


def test_large_insertion_in_window_is_not_ref():
    assert not is_ref_read(_aln(9000, [(M, 1000), (I, 60), (M, 1000)]), BP)


def test_leading_clip_at_window_start_is_not_ref():
    # A leading clip sits at reference_start, which must be <= 9900 to cross;
    # only reference_start == 9900 puts it inside the window.
    assert not is_ref_read(_aln(9900, [(S, 150), (M, 1000)]), BP)


def test_leading_clip_before_window_is_ref():
    assert is_ref_read(_aln(9899, [(S, 150), (M, 1000)]), BP)  # clip at 9899


def test_short_leading_clip_in_window_is_ref():
    assert is_ref_read(_aln(9900, [(S, 50), (M, 1000)]), BP)  # 50 < min_clip


def test_trailing_clip_at_window_end_is_not_ref():
    # 9000 + 1100 = reference_end 10100, inside the window.
    assert not is_ref_read(_aln(9000, [(M, 1100), (S, 150)]), BP)


def test_trailing_clip_after_window_is_ref():
    assert is_ref_read(_aln(9000, [(M, 1101), (S, 150)]), BP)  # clip at 10101


def test_low_mapq_is_not_ref():
    assert not is_ref_read(_aln(9000, [(M, 2000)], mapq=10), BP)


def test_mapq_at_threshold_is_ref():
    assert is_ref_read(_aln(9000, [(M, 2000)], mapq=20), BP)


def test_secondary_is_not_ref():
    assert not is_ref_read(_aln(9000, [(M, 2000)], flag=256), BP)


def test_supplementary_is_ref():
    assert is_ref_read(_aln(9000, [(M, 2000)], flag=2048), BP)


def test_unmapped_is_not_ref():
    assert not is_ref_read(_aln(9000, [(M, 2000)], flag=4), BP)


# Window edges, BP 10000: the window's bases are [lo, hi) = [9900, 10100)
# (the read must cover them). A deletion breaks it when a deleted base is one
# of them; an insertion at reference position pos (between bases pos - 1 and
# pos) when either neighbouring base is, i.e. lo <= pos <= hi: 9900 (before
# the first window base) and 10100 (after the last) both break it, 9899 and
# 10101 do not.
@pytest.mark.parametrize(
    ("pos", "ref"),
    [(9899, True), (9900, False), (10099, False), (10100, False), (10101, True)],
)
def test_large_insertion_at_window_edges(pos, ref):
    # 9000 + (pos - 9000) puts the 60 bp insertion at pos; the read ends
    # 1200 bp later, past the window.
    aln = _aln(9000, [(M, pos - 9000), (I, 60), (M, 1200)])
    assert is_ref_read(aln, BP) is ref


def test_deletion_ending_just_before_window_is_ref():
    # 9000 + 840 = deletion over 9840..9899 (last deleted base lo - 1).
    assert is_ref_read(_aln(9000, [(M, 840), (D, 60), (M, 1200)]), BP)


@pytest.mark.parametrize(
    ("first", "ref"),
    [(10099, False), (10100, True)],
)
def test_deletion_at_window_end(first, ref):
    # Deletion of 60 bases from `first`: 10099 deletes the last window base
    # (hi - 1) and breaks it; 10100 starts just past the window. The read
    # still ends past hi either way.
    aln = _aln(9000, [(M, first - 9000), (D, 60), (M, 1200)])
    assert is_ref_read(aln, BP) is ref


def test_alignment_without_cigar_is_not_ref():
    a = pysam.AlignedSegment(HEADER)
    a.query_name, a.flag, a.reference_id = "r1", 0, 0
    a.reference_start, a.mapping_quality = 9000, 60
    assert not is_ref_read(a, BP)


def test_window_is_clamped_at_sequence_start():
    # bp 50, flank 100 -> window [0, 150]: a read from 0 to 1000 crosses it.
    assert is_ref_read(_aln(0, [(M, 1000)]), 50)
    assert not is_ref_read(_aln(0, [(M, 149)]), 50)  # ends before 150


def test_window_is_clamped_at_sequence_end():
    # bp 19950 on the 20 kb Chr3 -> window [19850, 20000] with ref_length.
    aln = _aln(19000, [(M, 1000)])  # 19000..20000
    assert is_ref_read(aln, 19950, ref_length=20000)
    assert not is_ref_read(aln, 19950)  # unclamped hi 20050 is never reached


# --- genotype_sites ----------------------------------------------------------
# A sorted, indexed BAM on the same 20 kb Chr3 with a site at bp 10000:
#   r1..r9  cross [9900, 10100] as reference (r1 also has a crossing
#           supplementary: one read, counted once)          -> 9 ref reads
#   s1      ends at 10050, s2 starts at 9950 (end short)    -> not ref
#   q1      crosses with MAPQ 5                             -> not ref
#   a1, a2  alt reads that also cross as reference          -> not ref (alt)
#   a3..a6  alt reads with a 500 bp insertion at 10000      -> not ref
# Alt reads: cluster k1 has signatures g1..g4 (reads a1..a4), k2 has g5..g7
# (reads a4, a5, a6): 6 distinct reads.
# AF = 6 / 15 = 0.4. Wilson, n = 15: z^2/n = 0.256107, d = 1.256107;
#   centre = (0.4 + 0.128053) / d = 0.420389;
#   half = 1.96 * sqrt(0.24/15 + 3.8416/900) / d
#        = 1.96 * sqrt(0.0202684) / d = 1.96 * 0.142367 / d = 0.222146
#   -> (0.1982, 0.6425).
# classify(6, 15), e = 0.02, somatic p 0.15: het 15*-0.693147 = -10.3972;
#   somatic 6*-1.897120 + 9*-0.162519 = -11.3827 - 1.4627 = -12.8454; hom
#   6*-0.020203 + 9*-3.912023 = -35.3294; absent 6*-3.912023 + 9*-0.020203
#   = -23.6540 -> heterozygous, margin -10.3972 - -12.8454 = 2.4482.
# A second site at bp 3000 has no reads and no signatures: depth 0 -> other.
# Near the start, e1 (0..500) and e2 (0..100) test the clamped window of a
# site at bp 50: [0, 150] -> e1 is ref, e2 is not.


def _write_bam(path: Path) -> Path:
    reads = [
        *[(f"r{i}", 9000, [(M, 2000)], 60, 0) for i in range(1, 10)],
        ("r1", 9500, [(M, 1000)], 60, 2048),
        ("e1", 0, [(M, 500)], 60, 0),  # crosses the clamped window [0, 150]
        ("e2", 0, [(M, 100)], 60, 0),  # ends at 100, short of 150
        ("s1", 9000, [(M, 1050)], 60, 0),
        ("s2", 9950, [(M, 1000)], 60, 0),
        ("q1", 9000, [(M, 2000)], 5, 0),
        ("a1", 9000, [(M, 2000)], 60, 0),
        ("a2", 9000, [(M, 2000)], 60, 0),
        *[(f"a{i}", 9000, [(M, 1000), (I, 500), (M, 1000)], 60, 0)
          for i in range(3, 7)],
    ]  # fmt: skip
    reads.sort(key=lambda r: r[1])  # coordinate order (stable)
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        for name, start, cigar, mapq, flag in reads:
            a = _aln(start, cigar, mapq=mapq, flag=flag)
            a.query_name = name
            fh.write(a)
    pysam.index(str(path))
    return path


def _site(site_id: str, bp: int, cluster_ids: tuple[str, ...]) -> Site:
    call = Call(
        call_id=site_id, locus=Locus("ref", "Chr3", bp, bp, "+"),
        tier=CallTier.SPANNING, filters=(), family="synTE", te_strand="+",
        family_fraction=1.0, strand_fraction=1.0, te_read_fraction=1.0,
        n_reads=6, n_ins=6, n_split_ins=0, n_clip_left=0, n_clip_right=0,
        median_insert_length=500, median_te_coverage=1.0,
        median_identity=0.95, nested=False, cluster_ids=cluster_ids,
    )  # fmt: skip
    return Site(
        site_id=site_id, call=call, breakpoint=bp, tsd="",
        placement=Placement.CONSENSUS, consensus_length=500,
        insert_length=500, families=("synTE",), split_from="", te_sequence="",
    )  # fmt: skip


def _cluster(cid: str, bp: int, sig_ids: tuple[str, ...]) -> Cluster:
    return Cluster(
        cluster_id=cid, locus=Locus("ref", "Chr3", bp, bp, "+"),
        n_reads=len(sig_ids), n_ins=len(sig_ids), n_split_ins=0,
        n_clip_left=0, n_clip_right=0, insert_lengths=(500,) * len(sig_ids),
        signature_ids=sig_ids,
    )  # fmt: skip


CLUSTERS = {
    "k1": _cluster("k1", BP, ("g1", "g2", "g3", "g4")),
    "k2": _cluster("k2", BP, ("g5", "g6", "g7")),
    "k0": _cluster("k0", 3000, ()),
}
SIGNATURE_READS = {"g1": "a1", "g2": "a2", "g3": "a3", "g4": "a4",
                   "g5": "a4", "g6": "a5", "g7": "a6"}  # fmt: skip


def test_genotype_sites_counts_alt_and_ref_reads(tmp_path: Path) -> None:
    bam = _write_bam(tmp_path / "x.bam")
    # Input order is kept: the bp-10000 site first, the bp-3000 site second.
    sites = [_site("ref:Chr3:10000", BP, ("k1", "k2")),
             _site("ref:Chr3:3000", 3000, ("k0",))]  # fmt: skip
    stats: dict[str, int] = {}
    g, empty = genotype_sites(sites, CLUSTERS, SIGNATURE_READS, bam, stats=stats)
    assert g.site is sites[0] and empty.site is sites[1]
    assert (g.alt_reads, g.ref_reads) == (6, 9)
    assert g.allele_fraction == pytest.approx(0.4)
    assert (round(g.af_low, 4), round(g.af_high, 4)) == (0.1982, 0.6425)
    assert g.genotype == "heterozygous"
    assert round(g.genotype_lr, 4) == 2.4482
    assert (empty.alt_reads, empty.ref_reads, empty.allele_fraction) == (0, 0, 0.0)
    assert (empty.af_low, empty.af_high) == (0.0, 0.0)
    assert (empty.genotype, empty.genotype_lr) == ("other", 0.0)
    assert stats == {"sites": 2, "depth_zero": 1, "low_depth": 1,
                     "homozygous": 0, "heterozygous": 1, "somatic_insertion": 0,
                     "other": 1, "not_genotyped": 0}  # fmt: skip


def test_genotype_sites_thresholds_are_passed_on(tmp_path: Path) -> None:
    bam = _write_bam(tmp_path / "x.bam")
    site = _site("ref:Chr3:10000", BP, ("k1", "k2"))
    # MAPQ 5 accepted: q1 becomes a ref read (10). min_depth 20 > 16 -> other.
    (g,) = genotype_sites([site], CLUSTERS, SIGNATURE_READS, bam, min_mapq=5,
                          min_depth=20)  # fmt: skip
    assert (g.alt_reads, g.ref_reads, g.genotype) == (6, 10, "other")


def test_genotype_sites_missing_signature_is_an_error(tmp_path: Path) -> None:
    bam = _write_bam(tmp_path / "x.bam")
    reads = {k: v for k, v in SIGNATURE_READS.items() if k != "g6"}
    with pytest.raises(ValueError, match="'g6'"):
        genotype_sites([_site("s", BP, ("k1", "k2"))], CLUSTERS, reads, bam)


def test_genotype_sites_missing_cluster_is_an_error(tmp_path: Path) -> None:
    bam = _write_bam(tmp_path / "x.bam")
    with pytest.raises(ValueError, match="'k9'"):
        genotype_sites([_site("s", BP, ("k9",))], CLUSTERS, SIGNATURE_READS, bam)


def test_genotype_sites_unknown_sequence_is_an_error(tmp_path: Path) -> None:
    bam = _write_bam(tmp_path / "x.bam")
    site = _site("s", BP, ("k0",))
    site = Site(
        **{
            **site.__dict__,
            "call": Call(
                **{**site.call.__dict__, "locus": Locus("ref", "chrX", BP, BP, "+")}
            ),
        }
    )
    with pytest.raises(ValueError, match="chrX"):
        genotype_sites([site], CLUSTERS, SIGNATURE_READS, bam)


def test_genotype_sites_split_parts_share_alt_reads(tmp_path: Path) -> None:
    # A composite insert split into two sites keeps one call (one set of
    # clusters), so both parts get the same 6 alt reads and 9 ref reads.
    bam = _write_bam(tmp_path / "x.bam")
    first = _site("ref:Chr3:10000", BP, ("k1", "k2"))
    second = Site(**{**first.__dict__, "site_id": "ref:Chr3:10000:2",
                     "split_from": "ref:Chr3:10000"})  # fmt: skip
    a, b = genotype_sites([first, second], CLUSTERS, SIGNATURE_READS, bam)
    assert (a.alt_reads, a.ref_reads) == (b.alt_reads, b.ref_reads) == (6, 9)


def test_genotype_sites_near_sequence_start(tmp_path: Path) -> None:
    bam = _write_bam(tmp_path / "x.bam")
    stats: dict[str, int] = {}
    (g,) = genotype_sites([_site("ref:Chr3:50", 50, ("k0",))], CLUSTERS,
                          SIGNATURE_READS, bam, stats=stats)  # fmt: skip
    assert (g.alt_reads, g.ref_reads, g.genotype) == (0, 1, "other")
    assert (stats["depth_zero"], stats["low_depth"]) == (0, 1)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"min_mapq": -1},
        {"min_depth": 0},
        {"error_rate": 0.0},
        {"somatic_af": 0.5},
    ],  # fmt: skip
)
def test_genotype_sites_rejects_bad_parameters(tmp_path: Path, kwargs) -> None:
    bam = _write_bam(tmp_path / "x.bam")
    with pytest.raises(ValueError):
        genotype_sites([], CLUSTERS, SIGNATURE_READS, bam, **kwargs)


# --- L7: sites lr-place skipped are not genotyped ---------------------------


def _skipped(site_id: str, bp: int, cluster_ids: tuple[str, ...],
             sequence: str = "Chr3") -> Site:  # fmt: skip
    site = _site(site_id, bp, cluster_ids)
    call = dataclasses.replace(
        site.call, filters=(FilterReason.LOW_SUPPORT,),
        locus=Locus("ref", sequence, bp, bp, "+"))  # fmt: skip
    return dataclasses.replace(site, call=call, placement=Placement.SKIPPED,
                               consensus_length=0, insert_length=0)  # fmt: skip


_ALIGNMENT_FILE = pysam.AlignmentFile


class _FetchSpy:
    """pysam.AlignmentFile wrapper recording every fetch region."""

    calls: list[tuple[str, int, int]] = []

    def __init__(self, *args, **kwargs) -> None:
        self._fh = _ALIGNMENT_FILE(*args, **kwargs)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self._fh.close()

    def __getattr__(self, name):
        return getattr(self._fh, name)

    def fetch(self, seq, lo, hi):
        _FetchSpy.calls.append((seq, lo, hi))
        return self._fh.fetch(seq, lo, hi)


def test_skipped_site_is_not_genotyped_without_touching_the_bam(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The skipped sites name a cluster that is not loaded (k9) and a
    # sequence missing from the BAM (chrX): genotyping either would raise.
    bam = _write_bam(tmp_path / "x.bam")
    _FetchSpy.calls = []
    monkeypatch.setattr(genotype_mod.pysam, "AlignmentFile", _FetchSpy)
    sites = [_skipped("ref:Chr3:3000", 3000, ("k9",)),
             _site("ref:Chr3:10000", BP, ("k1", "k2")),
             _skipped("ref:chrX:500", 500, ("k9",), sequence="chrX")]  # fmt: skip
    stats: dict[str, int] = {}
    skip1, g, skip2 = genotype_sites(sites, CLUSTERS, SIGNATURE_READS, bam,
                                     stats=stats)  # fmt: skip
    assert _FetchSpy.calls == [("Chr3", BP - 100, BP + 100)]
    for skipped, site in ((skip1, sites[0]), (skip2, sites[2])):
        assert skipped.site is site
        assert (skipped.alt_reads, skipped.ref_reads, skipped.allele_fraction,
                skipped.af_low, skipped.af_high, skipped.genotype,
                skipped.genotype_lr) == (0, 0, 0.0, 0.0, 0.0, "not_genotyped", 0.0)  # fmt: skip
    # The genotyped site is the same as without the skipped ones.
    (alone,) = genotype_sites([sites[1]], CLUSTERS, SIGNATURE_READS, bam)
    assert g == alone and (g.alt_reads, g.ref_reads, g.genotype) == (
        6,
        9,
        "heterozygous",
    )
    # Skipped sites count as sites and as not_genotyped, not as low depth.
    assert stats == {"sites": 3, "depth_zero": 0, "low_depth": 0,
                     "homozygous": 0, "heterozygous": 1, "somatic_insertion": 0,
                     "other": 0, "not_genotyped": 2}  # fmt: skip


def test_filtered_but_placed_site_is_still_genotyped(tmp_path: Path) -> None:
    # Keyed on placement, not on call.passed: lr-place's own filters
    # (DUPLICATE, REF_TE_BOUNDARY) leave the site placed and genotyped.
    bam = _write_bam(tmp_path / "x.bam")
    site = _site("ref:Chr3:10000", BP, ("k1", "k2"))
    dup = dataclasses.replace(site, call=dataclasses.replace(
        site.call, filters=(FilterReason.DUPLICATE,)))  # fmt: skip
    (g,) = genotype_sites([dup], CLUSTERS, SIGNATURE_READS, bam)
    assert (g.alt_reads, g.ref_reads, g.genotype) == (6, 9, "heterozygous")
