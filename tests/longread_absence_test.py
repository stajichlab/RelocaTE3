"""Long-read reference-TE absence (L5b): evidence, clusters, genotypes.

Alignments are built with pysam; expected deletions are worked by hand in
the comments (0-based, end exclusive).
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pysam
import pytest

from RelocaTE3.longread.absence import (
    DeletionCluster, DeletionEvidence, cluster_deletions,
    collect_deletions,
    count_copy_ref_reads, deletions_from_alignment, genotype_absences,
    match_copies, merge_per_copy, split_deletions,
)  # fmt: skip
from RelocaTE3.longread.model import ReadType, RefAbsence
from RelocaTE3.longread.placements import placement_from_segment
from RelocaTE3.longread.refte import RefCopy
from RelocaTE3.longread.tables import (
    REF_ABSENCE_COLUMNS, read_ref_absences, write_ref_absences,
)  # fmt: skip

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
        DeletionEvidence("r1", "Chr3", 2000, 2300, "cigar", 42, 2000)
    ]


def test_cigar_deletion_40bp_ignored():
    assert deletions_from_alignment(_aln(1000, [(M, 1000), (D, 40), (M, 1000)])) == []


def test_two_30bp_pieces_10bp_apart_merge():
    # D [2000, 2030), 10M [2030, 2040), D [2040, 2070): gap 10 <= 20 ->
    # one deletion [2000, 2070), span 70 >= 50 (the 10 matched bases count).
    aln = _aln(1000, [(M, 1000), (D, 30), (M, 10), (D, 30), (M, 1000)])
    assert deletions_from_alignment(aln) == [
        DeletionEvidence("r1", "Chr3", 2000, 2070, "cigar", 60, 2010)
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


def test_cigar_deletion_longer_than_max_del_dropped():
    # 300D -> [2000, 2300), 300 bp: kept at max_del 300, dropped at 299.
    aln = _aln(1000, [(M, 1000), (D, 300), (M, 1000)])
    assert [(d.start, d.end) for d in deletions_from_alignment(aln, max_del=300)] == [
        (2000, 2300)
    ]
    assert deletions_from_alignment(aln, max_del=299) == []


def test_cigar_deletion_default_max_del_is_50kb():
    # 50_001D is one base over the default 50_000.
    aln = _aln(1000, [(M, 1000), (D, 50_001), (M, 1000)])
    assert deletions_from_alignment(aln) == []
    aln = _aln(1000, [(M, 1000), (D, 50_000), (M, 1000)])
    assert [(d.start, d.end) for d in deletions_from_alignment(aln)] == [(2000, 52_000)]


# --- split_deletions --------------------------------------------------------
# Read of 3000 bp. A: read [0, 1500) at ref [1000, 2500); B: read [1500,
# 3000) at ref [4500, 6000). Deletion [2500, 4500), 2 kb.


def test_split_pair_forward():
    a = _rec(1000, [(M, 1500), (S, 1500)], mapq=50)
    b = _rec(4500, [(H, 1500), (M, 1500)], mapq=40, flag=SUPPLEMENTARY)
    assert split_deletions([b, a]) == [
        DeletionEvidence("r1", "Chr3", 2500, 4500, "split", 40, 3000)
    ]


def test_split_pair_reverse():
    # Reverse strand: read [0, 1500) is ref [4500, 6000) (stored 1500H1500M),
    # read [1500, 3000) is ref [1000, 2500) (stored 1500M1500S). The
    # deletion is [B.end, A.start) = [2500, 4500).
    a = _rec(4500, [(H, 1500), (M, 1500)], flag=REVERSE | SUPPLEMENTARY)
    b = _rec(1000, [(M, 1500), (S, 1500)], flag=REVERSE)
    assert (a.query_start, a.query_end, b.query_start) == (0, 1500, 1500)
    assert split_deletions([a, b]) == [
        DeletionEvidence("r1", "Chr3", 2500, 4500, "split", 60, 3000)
    ]


def test_split_pair_longer_than_max_del_dropped():
    # Same pair as test_split_pair_forward: gap [2500, 4500) is 2000 bp.
    a = _rec(1000, [(M, 1500), (S, 1500)])
    b = _rec(4500, [(H, 1500), (M, 1500)], flag=SUPPLEMENTARY)
    assert len(split_deletions([a, b], max_del=2000)) == 1
    assert split_deletions([a, b], max_del=1999) == []


def test_split_several_a_pick_one_b_nearest_wins():
    # A1 read [0,1500) ref [1000,2500); A2 read [0,1480) ref [500,1980);
    # B read [1500,3000) ref [4500,6000). A2's first passing partner is B
    # (A1 lies left of A2's end on the reference), and so is A1's. Both
    # pick B: the A with the larger query_end (A1) wins -> [2500, 4500).
    a1 = _rec(1000, [(M, 1500), (S, 1500)])
    a2 = _rec(500, [(M, 1480), (S, 1520)], flag=SUPPLEMENTARY)
    b = _rec(4500, [(H, 1500), (M, 1500)], flag=SUPPLEMENTARY)
    assert [(d.start, d.end) for d in split_deletions([b, a2, a1])] == [(2500, 4500)]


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
        DeletionEvidence("c1", "Chr3", 2000, 2300, "cigar", 60, 2000),
        DeletionEvidence("c2", "Chr3", 2000, 2300, "cigar", 60, 2000),
        DeletionEvidence("x", "Chr3", 2000, 2300, "cigar", 60, 3000),
        DeletionEvidence("s1", "Chr3", 2500, 4500, "split", 60, 3000),
    ]
    assert stats["records"] == 12
    assert stats["secondary"] == 1
    assert stats["skipped_mapq"] == 2
    assert stats["cigar"] == 3
    assert stats["split"] == 1
    assert stats["split_duplicate"] == 1
    assert stats["buffered_reads"] == 3


def test_collect_deletions_reverse_split_with_hard_clips(tmp_path):
    # Reverse-strand read of 3000: primary 1500M1500S at 1000 (read
    # [1500, 3000)) and a hard-clipped supplementary 1500H1500M at 4500
    # (read [0, 1500)). Deletion [B.end, A.start) = [2500, 4500); the read
    # length counts the hard clip.
    reads = [
        _aln(1000, [(M, 1500), (S, 1500)], name="rv", flag=REVERSE, sa=True),
        _aln(4500, [(H, 1500), (M, 1500)], name="rv", sa=True,
             flag=REVERSE | SUPPLEMENTARY, mapq=50),
    ]  # fmt: skip
    path = tmp_path / "rv.bam"
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        for a in reads:
            fh.write(a)
    assert collect_deletions(path) == [
        DeletionEvidence("rv", "Chr3", 2500, 4500, "split", 50, 3000)
    ]


def test_collect_deletions_min_mapq_option(tmp_path):
    bam = _write_bam(tmp_path / "s.bam")
    reads = {d.read_id for d in collect_deletions(bam, min_mapq=5)}
    assert {"q1", "s2"} <= reads
    assert "sec" not in reads


def test_collect_deletions_cram_needs_reference(tmp_path):
    with pytest.raises(ValueError, match="reference_fasta"):
        collect_deletions(tmp_path / "x.cram")


def test_collect_deletions_max_del_counts_too_long(tmp_path):
    # max_del 1000: the three 300 bp CIGAR deletions stay; the 2000 bp split
    # deletion of s1 is dropped and counted.
    bam = _write_bam(tmp_path / "s.bam")
    stats: dict[str, int] = {}
    got = collect_deletions(bam, max_del=1000, stats=stats)
    assert [(d.read_id, d.kind) for d in got] == [
        ("c1", "cigar"), ("c2", "cigar"), ("x", "cigar")]  # fmt: skip
    assert (stats["too_long"], stats["cigar"], stats["split"]) == (1, 3, 0)


def test_collect_deletions_default_too_long_zero(tmp_path):
    stats: dict[str, int] = {}
    collect_deletions(_write_bam(tmp_path / "s.bam"), stats=stats)
    assert stats["too_long"] == 0


# --- cluster_deletions ------------------------------------------------------


def _ev(read, start, end, kind="cigar", seq="Chr3", length=0):
    return DeletionEvidence(read, seq, start, end, kind, 60, length)


def _dc(seq, start, end, reads, kinds, lengths=None):
    lengths = (0,) * len(reads) if lengths is None else lengths
    return DeletionCluster(seq, start, end, tuple(reads), tuple(kinds),
                           tuple(lengths))  # fmt: skip


def test_cluster_joins_within_window_and_splits_beyond():
    ev = [
        _ev("r2", 2010, 2290, "split"),
        _ev("r1", 2000, 2300),
        _ev("r1", 2000, 2300, "split"),  # same read twice: one read id
        _ev("r3", 2200, 2500),  # start 200 from 2000 -> new cluster
        _ev("r4", 2000, 2300, seq="Chr1"),  # other sequence
    ]
    got = cluster_deletions(ev, window=50)
    # Chr3 first cluster: starts [2000, 2000, 2010] -> lower median 2000;
    # ends [2290, 2300, 2300] -> 2300. One evidence per read: r1 keeps its
    # cigar evidence (cigar before split), r2 its split -> 1 cigar, 1 split.
    assert got == [
        _dc("Chr1", 2000, 2300, ("r4",), ("cigar",)),
        _dc("Chr3", 2000, 2300, ("r1", "r2"), ("cigar", "split")),
        _dc("Chr3", 2200, 2500, ("r3",), ("cigar",)),
    ]
    assert (got[1].n_cigar, got[1].n_split) == (1, 1)


def test_cluster_end_must_also_be_within_window():
    got = cluster_deletions([_ev("a", 2000, 2300), _ev("b", 2000, 2400)], window=50)
    assert [(c.start, c.end) for c in got] == [(2000, 2300), (2000, 2400)]


def test_cluster_interleaved_noise_does_not_split_event():
    # Five reads delete ~[1000, 6000); a noise read [1003, 1060) sorts among
    # their starts. Its end is far from 6000, so it opens its own cluster
    # while the event's cluster stays open. Event starts 1000,1001,1002,
    # 1004,1005 -> lower median 1002; ends 6000..6004 -> 6002.
    starts = (1000, 1001, 1002, 1004, 1005)
    ev = [_ev(f"r{i}", s, 6000 + i) for i, s in enumerate(starts)]
    ev.append(_ev("noise", 1003, 1060))
    assert cluster_deletions(ev, window=50) == [
        _dc("Chr3", 1002, 6002, ("r0", "r1", "r2", "r3", "r4"), ("cigar",) * 5),
        _dc("Chr3", 1003, 1060, ("noise",), ("cigar",)),
    ]


def test_cluster_nested_alleles_two_clusters():
    # Allele A [1000+i, 6000+i) and allele B [1000+i, 3000+i), i = 0..3:
    # sorted by (start, end) they alternate B, A, B, A, ... Each joins the
    # open cluster with the nearest median end. Lower medians: A starts
    # 1000..1003 -> 1001, ends -> 6001; B -> 1001, 3001.
    ev = [_ev(f"a{i}", 1000 + i, 6000 + i) for i in range(4)]
    ev += [_ev(f"b{i}", 1000 + i, 3000 + i) for i in range(4)]
    assert cluster_deletions(ev, window=50) == [
        _dc("Chr3", 1001, 3001, ("b0", "b1", "b2", "b3"), ("cigar",) * 4),
        _dc("Chr3", 1001, 6001, ("a0", "a1", "a2", "a3"), ("cigar",) * 4),
    ]


def test_cluster_retires_clusters_left_behind():
    # [1000, 2000) closes once a start passes 1000 + window; a later
    # deletion with the same end does not join it.
    ev = [_ev("a", 1000, 2000), _ev("b", 1100, 2000)]
    assert [(c.start, c.read_ids) for c in cluster_deletions(ev, window=50)] == [
        (1000, ("a",)), (1100, ("b",))]  # fmt: skip


def test_cluster_one_evidence_per_read_and_read_lengths():
    # r1 has split and cigar evidence: one read, kind cigar; its length is
    # the larger of its records'.
    ev = [_ev("r1", 2000, 2300, "split", length=5000),
          _ev("r1", 2001, 2300, "cigar", length=5000),
          _ev("r2", 2002, 2301, "split", length=4000)]  # fmt: skip
    (c,) = cluster_deletions(ev, window=50)
    assert (c.read_ids, c.kinds, c.read_lengths) == (
        ("r1", "r2"), ("cigar", "split"), (5000, 4000))  # fmt: skip
    assert (c.n_cigar, c.n_split) == (1, 1)


def test_cluster_rejects_mismatched_fields():
    with pytest.raises(ValueError, match="kinds"):
        DeletionCluster("Chr3", 0, 10, ("a", "b"), ("cigar",), (0, 0))
    with pytest.raises(ValueError, match="kind"):
        DeletionCluster("Chr3", 0, 10, ("a",), ("other",), (0,))


def test_cluster_span_is_lower_median():
    # Starts 2000, 2010, 2020, 2030 joined one by one against the running
    # lower median (2000, 2000, 2010); final lower median of four = 2010.
    ev = [_ev(f"r{i}", 2000 + 10 * i, 3000 + 10 * i) for i in range(4)]
    assert cluster_deletions(ev, window=40) == [
        _dc("Chr3", 2010, 3010, ("r0", "r1", "r2", "r3"), ("cigar",) * 4)
    ]


# --- match_copies -----------------------------------------------------------


def _copy(cid, start, end, seq="Chr3", name="Gypsy1"):
    return RefCopy(cid, seq, start, end, name, name, "+")


def _cl(start, end, seq="Chr3", reads=("a",), kinds=None, lengths=None):
    kinds = ("cigar",) * len(reads) if kinds is None else kinds
    lengths = (100_000,) * len(reads) if lengths is None else lengths
    return DeletionCluster(seq, start, end, tuple(reads), tuple(kinds),
                           tuple(lengths))  # fmt: skip


def test_match_exact_copy():
    c, cp = _cl(5000, 7000), _copy("c1", 5000, 7000)
    assert match_copies([c], [cp]) == [(c, cp)]


def test_match_reciprocal_overlap_threshold():
    # Cluster [5000,7000) (2000 bp).
    # p [5300,7000): overlap 1700 -> 0.85 of cluster, 1.0 of copy: match.
    # q [5500,7000): 1500 -> 0.75 of cluster: no.
    # r [4000,7000): 2000 -> 1.0 of cluster, 0.667 of copy: no.
    c = _cl(5000, 7000)
    p, q, r = _copy("p", 5300, 7000), _copy("q", 5500, 7000), _copy("r", 4000, 7000)
    assert match_copies([c], [q, r, p]) == [(c, p)]


def test_match_overlapping_copies_both_matched_best_first():
    # Cluster [1000,2050) (1050). a [1000,2000): min(1000/1050, 1) = 0.952;
    # b [1100,2050): min(950/1050, 1) = 0.905; z and y identical [1000,2050)
    # at 1.0, tie -> smaller id first.
    c = _cl(1000, 2050)
    a, b = _copy("a", 1000, 2000), _copy("b", 1100, 2050)
    z, y = _copy("z", 1000, 2050), _copy("y", 1000, 2050)
    assert match_copies([c], [b, z, a, y]) == [(c, y), (c, z), (c, a), (c, b)]


def test_match_unmatched_and_other_sequence():
    c1, c2 = _cl(5000, 7000, seq="Chr9"), _cl(12000, 12500)
    cp = _copy("c1", 5000, 7000)
    assert match_copies([c1, c2], [cp]) == [(c1, None), (c2, None)]


def test_match_index_bound_float_tolerance():
    # Cluster [0, 10), copy [3, 10), min_overlap 0.7: overlap 7 = 0.7 of the
    # cluster, so it matches, although 0.7 * 10 is 7.000000000000001.
    c, cp = _cl(0, 10), _copy("c", 3, 10)
    assert match_copies([c], [cp], min_overlap=0.7) == [(c, cp)]


def test_match_rejects_bad_min_overlap():
    with pytest.raises(ValueError, match="min_overlap"):
        match_copies([], [], min_overlap=0.0)


# --- count_copy_ref_reads ---------------------------------------------------
# Copy [5000, 7000), flank 100 -> reads must cover [4900, 7100).


def _write_ref_bam(path: Path, extra=()) -> Path:
    reads = [
        _aln(4000, [(M, 4000)], name="ref1"),  # [4000, 8000): counted
        _aln(4500, [(M, 3000)], name="ref1", flag=SUPPLEMENTARY),  # same read
        _aln(4900, [(M, 2200)], name="ref2"),  # exactly [4900, 7100): counted
        _aln(4000, [(M, 1000), (D, 2000), (M, 1000)], name="del1"),  # deletion
        _aln(4000, [(M, 2500)], name="short1"),  # ends 6500, inside the copy
        _aln(4000, [(M, 4000)], name="alt1"),  # an alt read: excluded
        _aln(4000, [(M, 4000)], name="low", mapq=10),
        _aln(4000, [(M, 4000)], name="sec", flag=SECONDARY),
        _aln(4000, [(M, 2000), (D, 30), (M, 2000)], name="smalldel"),  # 30 < 50
        # Deletion [4000, 4200) inside the flank but outside the copy.
        _aln(3000, [(M, 1000), (D, 200), (M, 3000)], name="outdel"),
        _aln(4901, [(M, 2300)], name="late"),  # starts after 4900
        _aln(19800, [(M, 200)], name="end1"),  # to the sequence end
        *extra,
    ]
    reads.sort(key=lambda a: a.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        for a in reads:
            fh.write(a)
    pysam.index(str(path))
    return path


def test_count_copy_ref_reads(tmp_path):
    bam = _write_ref_bam(tmp_path / "r.bam")
    copy = _copy("c1", 5000, 7000)
    # ref1 (once), ref2, smalldel, outdel.
    assert count_copy_ref_reads(bam, copy, alt_reads={"alt1"}) == 4
    assert count_copy_ref_reads(bam, copy, alt_reads=set()) == 5  # + alt1


def test_count_copy_ref_reads_clamps_to_sequence_end(tmp_path):
    bam = _write_ref_bam(tmp_path / "r.bam")
    # Copy [19950, 20000): window [19850, 20100) clamped to [19850, 20000).
    assert count_copy_ref_reads(bam, _copy("e", 19950, 20000), alt_reads=set()) == 1


# --- genotype_absences ------------------------------------------------------


def _crossing(prefix, n, start, length):
    return [_aln(start, [(M, length)], name=f"{prefix}{i}") for i in range(n)]


def test_genotype_absences_classes(tmp_path):
    # hom: copy [1000,2000), 30 alt, 0 ref. het: [4000,5000), 15 alt, 15
    # ref. somatic: [8000,9000), 3 alt, 27 ref -> somatic_insertion in L5's
    # classify, reported as somatic_loss. other: [11000,12000), 1 alt, 29
    # ref. unannotated: cluster [14000,14500), 2 alt, 5 ref crossing
    # [13900, 14600).
    extra = [
        *_crossing("h", 15, 3800, 1400),
        *_crossing("s", 27, 7800, 1400),
        *_crossing("o", 29, 10800, 1400),
        *_crossing("u", 5, 13800, 900),
    ]
    path = tmp_path / "g.bam"
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        for a in sorted(extra, key=lambda a: a.reference_start):
            fh.write(a)
    pysam.index(str(path))

    def cl(start, end, n):
        return _cl(start, end, reads=tuple(f"a{start}_{i}" for i in range(n)))

    copies = {
        "hom": _copy("hom", 1000, 2000), "het": _copy("het", 4000, 5000),
        "soma": _copy("soma", 8000, 9000), "oth": _copy("oth", 11000, 12000),
    }  # fmt: skip
    matches = [
        (cl(4000, 5000, 15), copies["het"]),  # out of position order
        (cl(1000, 2000, 30), copies["hom"]),
        (cl(8000, 9000, 3), copies["soma"]),
        (cl(11000, 12000, 1), copies["oth"]),
        (cl(14000, 14500, 2), None),
    ]
    stats: dict[str, int] = {}
    got = genotype_absences(matches, path, stats=stats)
    assert [(g.copy_id, g.alt_reads, g.ref_reads, g.genotype) for g in got] == [
        ("het", 15, 15, "heterozygous"),
        ("hom", 30, 0, "homozygous"),
        ("soma", 3, 27, "somatic_loss"),
        ("oth", 1, 29, "other"),
        (".", 0, 0, "unannotated_deletion"),  # L7: not genotyped
    ]
    het, hom, _, _, un = got
    assert (het.del_start, het.del_end, het.copy_start, het.copy_end) == (
        4000, 5000, 4000, 5000)  # fmt: skip
    assert het.allele_fraction == 0.5
    assert round(het.af_low, 4) == 0.3315 and round(het.af_high, 4) == 0.6685
    assert hom.allele_fraction == 1.0 and hom.genotype_lr > 0
    assert (un.family, un.name, un.strand, un.copy_start, un.copy_end) == (
        ".", ".", ".", 0, 0)  # fmt: skip
    assert (un.del_start, un.del_end, un.genotype_lr) == (14000, 14500, 0.0)
    assert (un.alt_reads_raw, un.n_cigar, un.n_split) == (2, 2, 0)
    assert (un.allele_fraction, un.af_low, un.af_high) == (0.0, 0.0, 0.0)
    assert stats["homozygous"] == 1 and stats["unannotated_deletion"] == 1
    assert stats["absences"] == 5
    assert (stats["genotyped"], stats["not_genotyped"]) == (4, 1)
    # A caller's stats dict is added to, not replaced.
    genotype_absences(matches, path, stats=stats)
    assert stats["absences"] == 10 and stats["homozygous"] == 2


def test_genotype_absences_counts_only_eligible_alt_reads(tmp_path):
    # Copy [1000, 6000) (5 kb), flank 100: a ref read must cover [900,
    # 6100), 5200 bp, so only alt reads of at least 5200 bp are counted.
    # Alt reads: 3 of 4000 bp, 2 of 6000 bp -> alt 2, alt_reads_raw 5.
    # Ref reads: 2 crossing [800, 6300). AF = 2 / 4.
    path = tmp_path / "e.bam"
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        for a in _crossing("r", 2, 800, 5500):
            fh.write(a)
    pysam.index(str(path))
    reads = ("s0", "s1", "s2", "l0", "l1")
    c = _cl(1000, 6000, reads=reads, kinds=("cigar",) * 4 + ("split",),
            lengths=(4000, 4000, 4000, 6000, 6000))  # fmt: skip
    (g,) = genotype_absences([(c, _copy("big", 1000, 6000))], path)
    assert (g.alt_reads, g.alt_reads_raw, g.ref_reads) == (2, 5, 2)
    assert (g.n_cigar, g.n_split) == (4, 1)
    # Depth 2 + 2 = 4 < min_depth 5 -> other (the raw count would give 7).
    assert g.allele_fraction == 0.5 and g.genotype == "other"
    # A read exactly 5200 bp long is eligible; 5199 is not.
    c = _cl(1000, 6000, reads=("x", "y"), lengths=(5200, 5199))
    (g,) = genotype_absences([(c, _copy("big", 1000, 6000))], path)
    assert (g.alt_reads, g.alt_reads_raw) == (1, 2)


def test_genotype_absences_long_copy_af_bias_documented(tmp_path):
    # Known limit (design doc, RefAbsence): eligibility uses read length
    # only, so for a copy near read length a heterozygous AF runs high. A
    # het sample, one read per 100 bp per haplotype for each of 4, 7 and
    # 10 kb, on a 60 kb sequence; flank 100.
    #
    # Alt haplotype (copy deleted): a read is deletion evidence when it
    # crosses the junction with >= 500 bp each side: (L - 1000) / 100 + 1
    # reads per length -> 31, 61, 91 (183 raw). Ref haplotype: a ref read
    # must cover the copy +- 100: (L - window) / 100 + 1 reads per length.
    #
    # 6 kb copy [20000, 26000), window 6200: ref 0 + 9 + 39 = 48; eligible
    # alt (>= 6200 bp) 61 + 91 = 152; AF 152 / 200 = 0.76 (expected 0.5).
    # 1 kb copy [40000, 41000), window 1200: ref 29 + 59 + 89 = 177; all
    # 183 alt eligible; AF 183 / 360 ~ 0.508. The bias is the long copy's.
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"},
         "SQ": [{"SN": "Chr3", "LN": 60000}]})  # fmt: skip
    lengths = (4000, 7000, 10000)
    reads = []
    for length in lengths:
        for start in range(10000, 41001, 100):
            a = pysam.AlignedSegment(header)
            a.query_name = f"ref{length}_{start}"
            a.reference_id = 0
            a.reference_start = start
            a.mapping_quality = 60
            a.cigartuples = [(M, length)]
            a.query_sequence = "A" * length
            reads.append(a)
    path = tmp_path / "bias.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as fh:
        for a in sorted(reads, key=lambda a: a.reference_start):
            fh.write(a)
    pysam.index(str(path))

    def alt_cluster(start, end, tag):
        names, lens = [], []
        for length in lengths:
            for k in range((length - 1000) // 100 + 1):
                names.append(f"{tag}{length}_{k}")
                lens.append(length)
        return _cl(start, end, reads=tuple(names), lengths=tuple(lens))

    long_copy, short_copy = _copy("long", 20000, 26000), _copy("short", 40000, 41000)
    got = genotype_absences(
        [(alt_cluster(20000, 26000, "a"), long_copy),
         (alt_cluster(40000, 41000, "b"), short_copy)], path)  # fmt: skip
    long_row, short_row = got
    assert (long_row.alt_reads, long_row.alt_reads_raw, long_row.ref_reads) == (
        152, 183, 48)  # fmt: skip
    assert long_row.allele_fraction == pytest.approx(0.76)
    assert (short_row.alt_reads, short_row.alt_reads_raw, short_row.ref_reads) == (
        183, 183, 177)  # fmt: skip
    assert short_row.allele_fraction == pytest.approx(183 / 360)
    assert short_row.genotype == "heterozygous"


def test_genotype_absences_min_unannotated_support(tmp_path):
    # Unannotated cluster [14000, 14500) with 1 read is dropped at
    # min_unannotated_support 2 (no row, counted unannotated_dropped); one
    # with 3 reads is kept, not genotyped (L7: 0 alt/ref reads, its 3 reads
    # in alt_reads_raw). A 1-read matched copy is never dropped.
    path = tmp_path / "u.bam"
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        for a in _crossing("u", 5, 13800, 900):
            fh.write(a)
    pysam.index(str(path))
    one = _cl(14000, 14500, reads=("x",))
    three = _cl(14000, 14500, reads=("y0", "y1", "y2"))
    copy_row = (_cl(1000, 2000, reads=("z",)), _copy("c", 1000, 2000))
    stats: dict[str, int] = {}
    got = genotype_absences([(one, None), copy_row, (three, None)], path,
                            min_unannotated_support=2, stats=stats)  # fmt: skip
    assert [(g.copy_id, g.alt_reads, g.ref_reads, g.genotype) for g in got] == [
        ("c", 1, 0, "other"), (".", 0, 0, "unannotated_deletion")]  # fmt: skip
    assert got[1].alt_reads_raw == 3
    assert stats["unannotated_dropped"] == 1
    assert stats["absences"] == 2 and stats["unannotated_deletion"] == 1
    # Default 1: nothing dropped.
    stats = {}
    assert len(genotype_absences([(one, None)], path, stats=stats)) == 1
    assert stats["unannotated_dropped"] == 0
    with pytest.raises(ValueError, match="min_unannotated_support"):
        genotype_absences([], path, min_unannotated_support=0)


def test_genotype_absences_does_not_genotype_unannotated_clusters(
    tmp_path, monkeypatch, caplog):  # fmt: skip
    # L7: an unannotated cluster (copy None) is never exported, so it is not
    # genotyped: no BAM region is read for it (spy), its row keeps the
    # cluster's evidence (alt_reads_raw, n_cigar, n_split, span) with 0
    # alt/ref reads, AF 0.0 and genotype_lr 0.0; class unannotated_deletion
    # is the marker. Matched copies are genotyped as before.
    from RelocaTE3.longread import absence

    path = tmp_path / "u.bam"
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        for a in _crossing("u", 5, 13800, 900):  # would be 5 ref reads
            fh.write(a)
    pysam.index(str(path))
    seen = []
    real = absence._ref_read_names

    def spy(fh, lengths, sequence_id, start, end, **kw):
        seen.append((sequence_id, start, end))
        return real(fh, lengths, sequence_id, start, end, **kw)

    monkeypatch.setattr(absence, "_ref_read_names", spy)
    un = _cl(14000, 14500, reads=("y0", "y1", "y2"),
             kinds=("cigar", "cigar", "split"))  # fmt: skip
    copy_row = (_cl(1000, 2000, reads=("z",)), _copy("c", 1000, 2000))
    stats: dict[str, int] = {}
    caplog.set_level("INFO")
    got = genotype_absences([(un, None), copy_row], path, stats=stats)
    assert seen == [("Chr3", 1000, 2000)]
    u, c = got
    assert (u.copy_id, u.del_start, u.del_end, u.alt_reads, u.alt_reads_raw,
            u.ref_reads, u.allele_fraction, u.af_low, u.af_high, u.genotype,
            u.genotype_lr, u.n_cigar, u.n_split) == (
        ".", 14000, 14500, 0, 3, 0, 0.0, 0.0, 0.0, "unannotated_deletion",
        0.0, 2, 1)  # fmt: skip
    assert (c.copy_id, c.alt_reads, c.ref_reads, c.genotype) == ("c", 1, 0, "other")
    # depth_zero / low_depth / alt_ineligible count genotyped rows only.
    assert (stats["genotyped"], stats["not_genotyped"], stats["absences"]) == (1, 1, 2)
    assert (stats["depth_zero"], stats["low_depth"], stats["alt_ineligible"]) == (
        0,
        1,
        0,
    )
    assert (
        "genotyped 1 copy rows, 1 unannotated deletion rows not genotyped"
        in caplog.text
    )
    # Only unannotated rows: the BAM is never read for a region.
    seen.clear()
    (u2,) = genotype_absences([(un, None)], path)
    assert seen == [] and u2 == u


def test_genotype_absences_cram_needs_reference(tmp_path):
    with pytest.raises(ValueError, match="reference_fasta"):
        genotype_absences([(_cl(1000, 2000), None)], tmp_path / "x.cram")


def test_ref_read_rejected_for_merged_deletion_inside_copy(tmp_path):
    # Copy [5000, 7000). "merged" crosses [4900, 7100) but has D [5500,
    # 5530), 10M, D [5540, 5570): pieces 30 bp each, 10 bp apart, merge to
    # [5500, 5570), 70 >= 50 -> not a ref read. "single" has only one 30D.
    merged = _aln(4000, [(M, 1500), (D, 30), (M, 10), (D, 30), (M, 2500)],
                  name="merged")  # fmt: skip
    single = _aln(4000, [(M, 1500), (D, 30), (M, 2510)], name="single")
    path = tmp_path / "m.bam"
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        fh.write(merged)
        fh.write(single)
    pysam.index(str(path))
    assert count_copy_ref_reads(path, _copy("c1", 5000, 7000), alt_reads=()) == 1


# --- RefAbsence and the lr-ref-absence table -------------------------------


def _absences() -> list[RefAbsence]:
    # Values with at most 4 decimals survive the 4 dp text round trip.
    return [
        RefAbsence("c1", "Gypsy1", "Gypsy1_LTR", "Chr3", 5000, 7000, "-",
                   5001, 6999, 15, 15, 15, 0.5, 0.3315, 0.6685, "heterozygous",
                   4.5, 10, 5),
        RefAbsence(".", ".", ".", "Chr3", 0, 0, ".", 14000, 14500, 2, 3, 5,
                   0.2857, 0.0822, 0.6411, "unannotated_deletion", 0.0, 3, 0),
    ]  # fmt: skip


def test_ref_absence_validation():
    good = _absences()[0]
    with pytest.raises(ValueError, match="genotype"):
        RefAbsence(**{**good.__dict__, "genotype": "somatic_insertion"})
    with pytest.raises(ValueError, match="copy"):
        RefAbsence(**{**good.__dict__, "copy_id": "."})
    with pytest.raises(ValueError, match="copy"):
        RefAbsence(**{**_absences()[1].__dict__, "copy_id": "c9"})
    with pytest.raises(ValueError, match="deletion"):
        RefAbsence(**{**good.__dict__, "del_end": 5001})
    with pytest.raises(ValueError, match="af_low"):
        RefAbsence(**{**good.__dict__, "af_low": 0.6})
    with pytest.raises(ValueError, match="alt_reads_raw"):
        RefAbsence(**{**good.__dict__, "alt_reads": 16})
    with pytest.raises(ValueError, match="n_cigar"):
        RefAbsence(**{**good.__dict__, "n_split": 4})


def test_ref_absence_table_round_trip(tmp_path):
    path = tmp_path / "s.ref_absence.tsv.gz"
    n = write_ref_absences(path, iter(_absences()), read_type=ReadType.HIFI,
                           reference_id="ref", annotation="rice.out",
                           annotation_sha256="ab" * 32)  # fmt: skip
    assert n == 2
    meta, rows = read_ref_absences(path)
    assert meta["schema"] == "lr-ref-absence"
    assert (meta["read_type"], meta["annotation"]) == ("hifi", "rice.out")
    assert meta["annotation_sha256"] == "ab" * 32
    assert list(rows) == _absences()
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    assert tuple(lines[1].split("\t")) == REF_ABSENCE_COLUMNS == (
        "copy_id", "family", "name", "sequence_id", "copy_start", "copy_end",
        "strand", "del_start", "del_end", "alt_reads", "alt_reads_raw",
        "ref_reads", "allele_fraction", "af_low", "af_high", "genotype", "genotype_lr",
        "n_cigar", "n_split",
    )  # fmt: skip
    assert lines[2].split("\t")[12:17] == [
        "0.5000", "0.3315", "0.6685", "heterozygous", "4.5000"]  # fmt: skip


def test_not_genotyped_unannotated_row_round_trips(tmp_path, monkeypatch):
    # L7: the row genotype_absences writes for an unannotated cluster (0
    # alt/ref reads and AF, evidence kept in alt_reads_raw/n_cigar/n_split)
    # survives the lr-ref-absence table unchanged.
    path = tmp_path / "u.bam"
    with pysam.AlignmentFile(str(path), "wb", header=HEADER) as fh:
        pass
    pysam.index(str(path))
    un = _cl(14000, 14500, reads=("y0", "y1", "y2"),
             kinds=("cigar", "cigar", "split"))  # fmt: skip
    rows = genotype_absences([(un, None)], path)
    out = tmp_path / "s.ref_absence.tsv.gz"
    write_ref_absences(out, rows, read_type=ReadType.HIFI, reference_id="ref",
                       annotation="rice.out", annotation_sha256="ab" * 32)  # fmt: skip
    _, back = read_ref_absences(out)
    assert list(back) == rows
    with gzip.open(out, "rt") as fh:
        line = fh.read().splitlines()[2].split("\t")
    assert line[9:] == ["0", "3", "0", "0.0000", "0.0000", "0.0000",
                        "unannotated_deletion", "0.0000", "2", "1"]  # fmt: skip


def test_unannotated_genotyped_metadata_written_and_read(tmp_path):
    # L7: lr-absence no longer genotypes unannotated deletions, so their
    # zero counts mean "not measured"; the schema line says so with
    # unannotated_genotyped=no. A table without the key (written before L7,
    # when they were genotyped) reads as "yes".
    old = tmp_path / "old.tsv.gz"
    write_ref_absences(old, iter(_absences()), read_type=ReadType.HIFI,
                       reference_id="ref", annotation="rice.out",
                       annotation_sha256="ab" * 32)  # fmt: skip
    meta, rows = read_ref_absences(old)
    assert meta["unannotated_genotyped"] == "yes"
    assert list(rows) == _absences()
    new = tmp_path / "new.tsv.gz"
    write_ref_absences(new, iter(_absences()), read_type=ReadType.HIFI,
                       reference_id="ref", annotation="rice.out",
                       annotation_sha256="ab" * 32,
                       extra_meta={"unannotated_genotyped": "no"})  # fmt: skip
    meta, _ = read_ref_absences(new)
    assert meta["unannotated_genotyped"] == "no"
    with gzip.open(new, "rt") as fh:
        assert "unannotated_genotyped=no" in fh.readline().rstrip("\n").split("\t")


def test_unannotated_genotyped_metadata_must_be_yes_or_no(tmp_path):
    path = tmp_path / "bad.tsv.gz"
    write_ref_absences(path, iter(_absences()), read_type=ReadType.HIFI,
                       reference_id="ref", annotation="rice.out",
                       annotation_sha256="ab" * 32,
                       extra_meta={"unannotated_genotyped": "false"})  # fmt: skip
    with pytest.raises(ValueError, match="unannotated_genotyped"):
        read_ref_absences(path)


def test_read_ref_absences_requires_annotation_metadata(tmp_path):
    from RelocaTE3.longread import tables

    path = tmp_path / "x.tsv.gz"
    tables._write_table(path, tables.REF_ABSENCE_SCHEMA, REF_ABSENCE_COLUMNS,
                        [], lambda r: r, ReadType.HIFI, "ref",
                        {"annotation": "a.out"})  # fmt: skip
    with pytest.raises(ValueError, match="annotation_sha256"):
        read_ref_absences(path)


# --- merge_per_copy ---------------------------------------------------------


def test_merge_per_copy_unions_reads_and_takes_largest_cluster_span():
    # Two clusters on copy c1 [5000, 7000): a (2 reads, a1 cigar, s split)
    # and b (3 reads, s cigar). Union: a1, b1, b2, s; s is cigar in b, so
    # 4 cigar, 0 split: s counts once, as cigar. Span from b (most reads).
    cp, other = _copy("c1", 5000, 7000), _copy("c2", 9000, 9500)
    a = _cl(5000, 7000, reads=("a1", "s"), kinds=("cigar", "split"),
            lengths=(6000, 7000))  # fmt: skip
    b = _cl(5010, 7010, reads=("b1", "b2", "s"), lengths=(6100, 6200, 7000))
    o = _cl(9000, 9500, reads=("o1",))
    u = _cl(100, 400, reads=("u1",))
    got = merge_per_copy([(a, cp), (o, other), (u, None), (b, cp)])
    assert got == [
        (_cl(5010, 7010, reads=("a1", "b1", "b2", "s"), lengths=(6000, 6100, 6200, 7000)), cp),
        (o, other),
        (u, None),
    ]  # fmt: skip


def test_merge_per_copy_tie_larger_reciprocal_overlap_then_start():
    # Copy [5000, 7000). a [4900, 7000): min(2000/2100, 1) = 0.952; b
    # [5000, 7000): 1.0 -> b's span. c [5050, 7000) and d [5000, 6950) tie
    # at 0.975 -> smaller start (d).
    cp = _copy("c1", 5000, 7000)
    a, b = _cl(4900, 7000, reads=("a",)), _cl(5000, 7000, reads=("b",))
    ((m, _),) = merge_per_copy([(a, cp), (b, cp)])
    assert (m.start, m.end, m.read_ids) == (5000, 7000, ("a", "b"))
    c, d = _cl(5050, 7000, reads=("c",)), _cl(5000, 6950, reads=("d",))
    ((m, _),) = merge_per_copy([(c, cp), (d, cp)])
    assert (m.start, m.end) == (5000, 6950)


def test_merge_per_copy_one_cluster_two_nested_copies_two_rows():
    c = _cl(1000, 2050, reads=("r",))
    a, b = _copy("a", 1000, 2000), _copy("b", 1000, 2050)
    assert merge_per_copy([(c, b), (c, a)]) == [(c, b), (c, a)]
