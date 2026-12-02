"""Long-read reference-TE absence (L5b): deletion evidence.

Alignments are built with pysam; expected deletions are worked by hand in
the comments (0-based, end exclusive).
"""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from RelocaTE3.longread.absence import (
    DeletionEvidence, collect_deletions, deletions_from_alignment,
    split_deletions,
)  # fmt: skip
from RelocaTE3.longread.placements import placement_from_segment

HEADER = pysam.AlignmentHeader.from_dict(
    {"HD": {"VN": "1.6", "SO": "coordinate"},
     "SQ": [{"SN": "Chr3", "LN": 20000}]}
)  # fmt: skip
M, I, D, S, H = 0, 1, 2, 4, 5  # noqa: E741  (pysam CIGAR op codes)
REVERSE, SECONDARY, SUPPLEMENTARY = 16, 256, 2048


def _aln(start, cigar, *, name="r1", mapq=60, flag=0, sa=False):
    a = pysam.AlignedSegment(HEADER)
    a.query_name = name
    a.flag = flag
    a.reference_id = 0
    a.reference_start = start
    a.mapping_quality = mapq
    a.cigartuples = cigar
    a.query_sequence = "A" * sum(n for op, n in cigar if op in (M, I, S))
    if sa:
        a.set_tag("SA", "Chr3,1,+,1M,60,0;")  # content unused; presence matters
    return a


def _rec(start, cigar, **kw):
    return placement_from_segment(_aln(start, cigar, sa=True, **kw), "ref")


# --- deletions_from_alignment ---------------------------------------------


def test_cigar_deletion_300bp():
    # 1000M at 1000 -> ref [1000, 2000); 300D -> [2000, 2300).
    aln = _aln(1000, [(M, 1000), (D, 300), (M, 1000)], mapq=42)
    assert deletions_from_alignment(aln) == [
        DeletionEvidence("r1", "Chr3", 2000, 2300, "cigar", 42)
    ]


def test_cigar_deletion_40bp_ignored():
    assert deletions_from_alignment(_aln(1000, [(M, 1000), (D, 40), (M, 1000)])) == []


def test_two_30bp_pieces_10bp_apart_merge():
    # D [2000, 2030), 10M [2030, 2040), D [2040, 2070): gap 10 <= 20 ->
    # one deletion [2000, 2070), span 70 >= 50 (the 10 matched bases count).
    aln = _aln(1000, [(M, 1000), (D, 30), (M, 10), (D, 30), (M, 1000)])
    assert deletions_from_alignment(aln) == [
        DeletionEvidence("r1", "Chr3", 2000, 2070, "cigar", 60)
    ]


def test_insertion_between_pieces_does_not_count_as_reference_gap():
    # D [2000, 2030), 100I (no reference), 5M [2030, 2035), D [2035, 2065):
    # reference gap 5 -> merged [2000, 2065).
    aln = _aln(1000, [(M, 1000), (D, 30), (I, 100), (M, 5), (D, 30), (M, 1000)])
    assert [(d.start, d.end) for d in deletions_from_alignment(aln)] == [(2000, 2065)]


def test_pieces_further_than_merge_dist_stay_apart():
    # D [2000, 2030), 30M, D [2060, 2090): gap 30 > 20 -> two 30 bp pieces,
    # both short of 50.
    aln = _aln(1000, [(M, 1000), (D, 30), (M, 30), (D, 30), (M, 1000)])
    assert deletions_from_alignment(aln) == []
    assert [(d.start, d.end) for d in deletions_from_alignment(aln, merge_dist=30)] == [
        (2000, 2090)
    ]


def test_small_pieces_do_not_chain():
    # D30 [2000,2030), 15M, D5 [2045,2050), 15M, D30 [2065,2095). The 5 bp
    # D is below min_piece (10): it is not a piece, so the 30 bp pieces are
    # 35 apart and stay separate -> nothing. With min_piece=1 the chain
    # merges to [2000, 2095).
    cigar = [(M, 1000), (D, 30), (M, 15), (D, 5), (M, 15), (D, 30), (M, 1000)]
    assert deletions_from_alignment(_aln(1000, cigar)) == []
    assert [(d.start, d.end)
            for d in deletions_from_alignment(_aln(1000, cigar), min_piece=1)] == [
        (2000, 2095)
    ]  # fmt: skip


# --- split_deletions --------------------------------------------------------
# Read of 3000 bp. A: read [0, 1500) at ref [1000, 2500); B: read [1500,
# 3000) at ref [4500, 6000). Deletion [2500, 4500), 2 kb.


def test_split_pair_forward():
    a = _rec(1000, [(M, 1500), (S, 1500)], mapq=50)
    b = _rec(4500, [(H, 1500), (M, 1500)], mapq=40, flag=SUPPLEMENTARY)
    assert split_deletions([b, a]) == [
        DeletionEvidence("r1", "Chr3", 2500, 4500, "split", 40)
    ]


def test_split_pair_reverse():
    # Reverse strand: read [0, 1500) is ref [4500, 6000) (stored 1500H1500M),
    # read [1500, 3000) is ref [1000, 2500) (stored 1500M1500S). The
    # deletion is [B.end, A.start) = [2500, 4500).
    a = _rec(4500, [(H, 1500), (M, 1500)], flag=REVERSE | SUPPLEMENTARY)
    b = _rec(1000, [(M, 1500), (S, 1500)], flag=REVERSE)
    assert (a.query_start, a.query_end, b.query_start) == (0, 1500, 1500)
    assert split_deletions([a, b]) == [
        DeletionEvidence("r1", "Chr3", 2500, 4500, "split", 60)
    ]


def test_split_opposite_strands_not_paired():
    a = _rec(1000, [(M, 1500), (S, 1500)])
    b = _rec(4500, [(M, 1500), (H, 1500)], flag=REVERSE | SUPPLEMENTARY)
    assert (b.query_start, b.query_end) == (1500, 3000)  # collinear on the read
    assert split_deletions([a, b]) == []


def test_split_query_gap_over_50_not_paired():
    # B starts at read 1600: query gap 100 > 50.
    a = _rec(1000, [(M, 1500), (S, 1500)])
    b = _rec(4500, [(H, 1600), (M, 1400)], flag=SUPPLEMENTARY)
    assert split_deletions([a, b]) == []


def test_split_query_overlap_within_allowance_paired():
    # B starts at read 1460: 40 bp of read in both pieces (gap -40) -> paired.
    a = _rec(1000, [(M, 1500), (S, 1500)])
    b = _rec(4500, [(H, 1460), (M, 1540)], flag=SUPPLEMENTARY)
    assert [(d.start, d.end) for d in split_deletions([a, b])] == [(2500, 4500)]


def test_split_reference_gap_below_min_del_not_paired():
    a = _rec(1000, [(M, 1500), (S, 1500)])
    b = _rec(2540, [(H, 1500), (M, 1500)], flag=SUPPLEMENTARY)  # gap 40
    assert split_deletions([a, b]) == []


def test_split_b_before_a_on_reference_not_paired():
    # Forward strand but B maps left of A: a duplication/translocation shape.
    a = _rec(4500, [(M, 1500), (S, 1500)])
    b = _rec(1000, [(H, 1500), (M, 1500)], flag=SUPPLEMENTARY)
    assert split_deletions([a, b]) == []


def test_split_nearest_collinear_partner_skips_failing_record():
    # Read 4500: A read [0,1500) ref [1000,2500); X read [1500,3000) ref
    # [500, 2000) (left of A on the reference: fails). X is skipped and
    # A pairs with the next passing B: read [1520, 4500) at ref [4500, 7480).
    a = _rec(1000, [(M, 1500), (S, 3000)])
    x = _rec(500, [(H, 1500), (M, 1500), (S, 1500)], flag=SUPPLEMENTARY)
    b = _rec(4500, [(H, 1520), (M, 2980)], flag=SUPPLEMENTARY)
    assert [(d.start, d.end) for d in split_deletions([x, b, a])] == [(2500, 4500)]


# --- collect_deletions ------------------------------------------------------


def _write_bam(path: Path) -> Path:
    cig_del = [(M, 1000), (D, 300), (M, 1000)]
    reads = [
        _aln(1000, cig_del, name="c2"),
        _aln(1000, cig_del, name="c1"),
        _aln(1000, cig_del, name="q1", mapq=10),  # MAPQ 10: skipped
        _aln(1000, cig_del, name="sec", flag=SECONDARY),  # skipped
        _aln(1000, [(M, 1000), (D, 40), (M, 1000)], name="small"),
        # Split pair (forward) -> [2500, 4500).
        _aln(1000, [(M, 1500), (S, 1500)], name="s1", sa=True),
        _aln(4500, [(H, 1500), (M, 1500)], name="s1", sa=True,
             flag=SUPPLEMENTARY),
        # Split pair with MAPQ 10 on B: B is dropped, no split deletion.
        _aln(1000, [(M, 1500), (S, 1500)], name="s2", sa=True),
        _aln(4500, [(H, 1500), (M, 1500)], name="s2", sa=True, mapq=10,
             flag=SUPPLEMENTARY),
        # x: the same [2000, 2300) as a CIGAR deletion and as a split pair
        # (y1 read [0,1000) ref [1000,2000), y2 read [1000,3000) ref
        # [2300,4300)); the CIGAR copy is kept.
        _aln(1000, [(M, 1000), (D, 300), (M, 1000), (S, 1000)], name="x",
             sa=True),
        _aln(1000, [(M, 1000), (S, 2000)], name="x", sa=True,
             flag=SUPPLEMENTARY),
        _aln(2300, [(H, 1000), (M, 2000)], name="x", sa=True,
             flag=SUPPLEMENTARY),
    ]  # fmt: skip
    reads.sort(key=lambda a: a.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        for a in reads:
            fh.write(a)
    return path


def test_collect_deletions_filters_merges_and_orders(tmp_path):
    bam = _write_bam(tmp_path / "s.bam")
    stats: dict[str, int] = {}
    got = collect_deletions(bam, stats=stats)
    assert got == [
        DeletionEvidence("c1", "Chr3", 2000, 2300, "cigar", 60),
        DeletionEvidence("c2", "Chr3", 2000, 2300, "cigar", 60),
        DeletionEvidence("x", "Chr3", 2000, 2300, "cigar", 60),
        DeletionEvidence("s1", "Chr3", 2500, 4500, "split", 60),
    ]
    assert stats["records"] == 12
    assert stats["secondary"] == 1
    assert stats["skipped_mapq"] == 2
    assert stats["cigar"] == 3
    assert stats["split"] == 1
    assert stats["split_duplicate"] == 1
    assert stats["buffered_reads"] == 3


def test_collect_deletions_min_mapq_option(tmp_path):
    bam = _write_bam(tmp_path / "s.bam")
    reads = {d.read_id for d in collect_deletions(bam, min_mapq=5)}
    assert {"q1", "s2"} <= reads
    assert "sec" not in reads


def test_collect_deletions_cram_needs_reference(tmp_path):
    with pytest.raises(ValueError, match="reference_fasta"):
        collect_deletions(tmp_path / "x.cram")
