"""Long-read genotyping (L5): Wilson interval, binomial class, ref reads.

Expected values are worked by hand (natural logs, 4 dp) in the comments.
"""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from RelocaTE3.longread.genotype import (
    classify, genotype_sites, is_ref_read, wilson_interval,
)  # fmt: skip
from RelocaTE3.longread.model import (
    Call, CallTier, Cluster, Locus, Placement, Site,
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
# e = 0.02. ln 0.98 = -0.020203, ln 0.02 = -3.912023, ln 0.5 = -0.693147,
# ln 0.35 = -1.049822, ln 0.65 = -0.430783. At n = 30:
#   het (p=0.5) = 30 * -0.693147 = -20.7944 for every k.
#   somatic for k >= 11 has k/n > 0.35, so p = 0.35:
#     k=12: 12*-1.049822 + 18*-0.430783 = -12.5979 - 7.7541 = -20.3520 > het
#     k=13: 13*-1.049822 + 17*-0.430783 = -13.6477 - 7.3233 = -20.9710 < het
#   so the largest somatic k is 12 and the smallest heterozygous k is 13.
#   hom (p=0.98):
#     k=24: 24*-0.020203 + 6*-3.912023 = -0.4849 - 23.4721 = -23.9570 < het
#     k=25: 25*-0.020203 + 5*-3.912023 = -0.5051 - 19.5601 = -20.0652 > het
#   so the smallest homozygous k is 25.


@pytest.mark.parametrize(
    ("k", "n", "expected"),
    [
        (30, 30, "homozygous"),  # hom -0.6061 vs het -20.7944
        (15, 15 + 15, "heterozygous"),  # het -20.7944 vs somatic(0.35) -22.2091
        # 3/30: somatic p = 0.1: 3*-2.302585 + 27*-0.105361 = -6.9078 - 2.8447
        # = -9.7525; absent 3*-3.912023 + 27*-0.020203 = -12.2815.
        (3, 3 + 27, "somatic_insertion"),
        # 6/30: somatic p = 0.2: 6*-1.609438 + 24*-0.223144 = -9.6566 - 5.3554
        # = -15.0121; het -20.7944.
        (6, 6 + 24, "somatic_insertion"),
        # 0/30: absent 30*-0.020203 = -0.6061; het -20.7944 is the runner-up.
        (0, 30, "other"),
        (12, 30, "somatic_insertion"),  # boundary: largest somatic k
        (13, 30, "heterozygous"),  # boundary: smallest heterozygous k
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
        (3, 30, 2.5291),  # somatic -9.7525 - absent -12.2815
        (0, 30, 20.1883),  # absent -0.6061 - het -20.7944
        (12, 30, 0.4425),  # somatic -20.3520 - het -20.7944 (rounding: 0.44246)
        (13, 30, 0.1766),  # het -20.7944 - somatic -20.9710
        (25, 30, 0.7292),  # hom -20.0652 - het -20.7944
    ],
)
def test_classify_margin_is_log_likelihood_gap(k, n, margin):
    assert round(classify(k, n)[1], 4) == margin


def test_classify_low_depth_is_other():
    assert classify(2, 2) == ("other", 0.0)
    assert classify(0, 0) == ("other", 0.0)
    # 4 < min_depth 5 even when every read is alt.
    assert classify(4, 4) == ("other", 0.0)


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
# classify(6, 15), e = 0.02: het 15*-0.693147 = -10.3972; somatic p =
#   min(0.4, 0.35) = 0.35: 6*-1.049822 + 9*-0.430783 = -6.2989 - 3.8770
#   = -10.1760; hom 6*-0.020203 + 9*-3.912023 = -35.3294; absent
#   6*-3.912023 + 9*-0.020203 = -23.6539 -> somatic_insertion, margin
#   -10.1760 - -10.3972 = 0.2212.
# A second site at bp 3000 has no reads and no signatures: depth 0 -> other.


def _write_bam(path: Path) -> Path:
    reads = [
        *[(f"r{i}", 9000, [(M, 2000)], 60, 0) for i in range(1, 10)],
        ("r1", 9500, [(M, 1000)], 60, 2048),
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
    assert g.genotype == "somatic_insertion"
    assert round(g.genotype_lr, 4) == 0.2212
    assert (empty.alt_reads, empty.ref_reads, empty.allele_fraction) == (0, 0, 0.0)
    assert (empty.af_low, empty.af_high) == (0.0, 0.0)
    assert (empty.genotype, empty.genotype_lr) == ("other", 0.0)
    assert stats == {"sites": 2, "depth_zero": 1, "homozygous": 0,
                     "heterozygous": 0, "somatic_insertion": 1, "other": 1}  # fmt: skip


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
