"""Long-read genotyping (L5): Wilson interval, binomial class, ref reads.

Expected values are worked by hand (natural logs, 4 dp) in the comments.
"""

from __future__ import annotations

import pysam
import pytest

from RelocaTE3.longread.genotype import classify, is_ref_read, wilson_interval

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
