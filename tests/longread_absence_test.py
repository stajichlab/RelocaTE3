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
    DeletionCluster, DeletionEvidence, best_per_copy, cluster_deletions,
    collect_deletions,
    count_copy_ref_reads, deletions_from_alignment, genotype_absences,
    match_copies, split_deletions,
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


def test_split_pair_longer_than_max_del_dropped():
    # Same pair as test_split_pair_forward: gap [2500, 4500) is 2000 bp.
    a = _rec(1000, [(M, 1500), (S, 1500)])
    b = _rec(4500, [(H, 1500), (M, 1500)], flag=SUPPLEMENTARY)
    assert len(split_deletions([a, b], max_del=2000)) == 1
    assert split_deletions([a, b], max_del=1999) == []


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


def _ev(read, start, end, kind="cigar", seq="Chr3"):
    return DeletionEvidence(read, seq, start, end, kind, 60)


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
    # ends [2290, 2300, 2300] -> 2300. n_cigar = reads with cigar
    # evidence (r1), n_split = reads with split evidence (r1, r2).
    assert got == [
        DeletionCluster("Chr1", 2000, 2300, ("r4",), 1, 0),
        DeletionCluster("Chr3", 2000, 2300, ("r1", "r2"), 1, 2),
        DeletionCluster("Chr3", 2200, 2500, ("r3",), 1, 0),
    ]


def test_cluster_end_must_also_be_within_window():
    got = cluster_deletions([_ev("a", 2000, 2300), _ev("b", 2000, 2400)], window=50)
    assert [(c.start, c.end) for c in got] == [(2000, 2300), (2000, 2400)]


def test_cluster_span_is_lower_median():
    # Starts 2000, 2010, 2020, 2030 joined one by one against the running
    # lower median (2000, 2000, 2010); final lower median of four = 2010.
    ev = [_ev(f"r{i}", 2000 + 10 * i, 3000 + 10 * i) for i in range(4)]
    assert cluster_deletions(ev, window=40) == [
        DeletionCluster("Chr3", 2010, 3010, ("r0", "r1", "r2", "r3"), 4, 0)
    ]


# --- match_copies -----------------------------------------------------------


def _copy(cid, start, end, seq="Chr3", name="Gypsy1"):
    return RefCopy(cid, seq, start, end, name, name, "+")


def _cl(start, end, seq="Chr3", reads=("a",)):
    return DeletionCluster(seq, start, end, reads, len(reads), 0)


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
        return DeletionCluster("Chr3", start, end,
                               tuple(f"a{start}_{i}" for i in range(n)), n, 0)  # fmt: skip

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
        (".", 2, 5, "unannotated_deletion"),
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
    assert un.allele_fraction == pytest.approx(2 / 7)
    assert stats["homozygous"] == 1 and stats["unannotated_deletion"] == 1
    assert stats["absences"] == 5


# --- RefAbsence and the lr-ref-absence table -------------------------------


def _absences() -> list[RefAbsence]:
    # Values with at most 4 decimals survive the 4 dp text round trip.
    return [
        RefAbsence("c1", "Gypsy1", "Gypsy1_LTR", "Chr3", 5000, 7000, "-",
                   5001, 6999, 15, 15, 0.5, 0.3315, 0.6685, "heterozygous",
                   4.5, 10, 5),
        RefAbsence(".", ".", ".", "Chr3", 0, 0, ".", 14000, 14500, 2, 5,
                   0.2857, 0.0822, 0.6411, "unannotated_deletion", 0.0, 2, 0),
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
        "strand", "del_start", "del_end", "alt_reads", "ref_reads",
        "allele_fraction", "af_low", "af_high", "genotype", "genotype_lr",
        "n_cigar", "n_split",
    )  # fmt: skip
    assert lines[2].split("\t")[11:16] == [
        "0.5000", "0.3315", "0.6685", "heterozygous", "4.5000"]  # fmt: skip


def test_read_ref_absences_requires_annotation_metadata(tmp_path):
    from RelocaTE3.longread import tables

    path = tmp_path / "x.tsv.gz"
    tables._write_table(path, tables.REF_ABSENCE_SCHEMA, REF_ABSENCE_COLUMNS,
                        [], lambda r: r, ReadType.HIFI, "ref",
                        {"annotation": "a.out"})  # fmt: skip
    with pytest.raises(ValueError, match="annotation_sha256"):
        read_ref_absences(path)


# --- best_per_copy ----------------------------------------------------------


def _row(cid, del_start, del_end, alt, *, cstart=5000, cend=7000):
    if cid == ".":
        return RefAbsence(".", ".", ".", "Chr3", 0, 0, ".", del_start, del_end,
                          alt, 0, 1.0, 0.5, 1.0, "unannotated_deletion", 0.0,
                          alt, 0)  # fmt: skip
    return RefAbsence(cid, "Gypsy1", "Gypsy1", "Chr3", cstart, cend, "+",
                      del_start, del_end, alt, 0, 1.0, 0.5, 1.0, "homozygous",
                      3.0, alt, 0)  # fmt: skip


def test_best_per_copy_keeps_most_alt_reads():
    a, b = _row("c1", 5000, 7000, 4), _row("c1", 5010, 7010, 9)
    other = _row("c2", 9000, 9500, 3, cstart=9000, cend=9500)
    assert best_per_copy([a, other, b]) == [other, b]


def test_best_per_copy_tie_larger_reciprocal_overlap():
    # Copy [5000, 7000). a [5000, 7000): overlap 1.0. b [4900, 7000):
    # overlap 2000, min(2000/2100, 2000/2000) = 0.952.
    a, b = _row("c1", 4900, 7000, 5), _row("c1", 5000, 7000, 5)
    assert best_per_copy([a, b]) == [b]


def test_best_per_copy_tie_smaller_del_start():
    # Same alt and overlap (both 1950/2000 = 0.975): smaller del_start wins.
    a, b = _row("c1", 5050, 7000, 5), _row("c1", 5000, 6950, 5)
    assert best_per_copy([a, b]) == [b]


def test_best_per_copy_leaves_unannotated_rows():
    u1, u2 = _row(".", 100, 400, 3), _row(".", 100, 400, 2)
    c = _row("c1", 5000, 7000, 5)
    assert best_per_copy([u1, c, u2]) == [u1, c, u2]
