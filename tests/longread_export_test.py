"""Long-read export (L5): sites written in the short-read per-sample formats.

Every expected row below is written by hand from the short-read writers
(insertions.py:206-215 and _te_family_metadata_columns :854; characterize.py
_write_outputs :490-540), never by running the exporter. Two tests also
check the format against the short-read writers themselves.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pytest

from RelocaTE3.characterize import Characterizer
from RelocaTE3.insertions import _te_family_metadata_columns, write_insertion_tiers
from RelocaTE3.longread.export import (
    CHARACTERIZED_HEADER, characterized_gff_lines, export_rows, nonref_gff_lines,
    short_read_span,
)  # fmt: skip
from RelocaTE3.longread.model import (
    Call, CallTier, FilterReason, Genotype, Locus, Placement, Site,
)  # fmt: skip
from RelocaTE3.models import Insertion

SAMPLE = "S1"

# --- coordinates -------------------------------------------------------------
# Truth of the short-read acceptance fixture (tests/data/sim_genome/
# MSU7.Chr3_2M.ALL.gff), checked against MSU7.Chr3_2M.fa: for a truth start s
# with TSD length L, the TSD is the 1-based reference span s-L+1..s, i.e.
# 0-based reference[s-L : s], so the long-read breakpoint is s. A short-read
# two-sided call spans right-junction gstart .. left-junction gend
# (insertions.py:384,908-909), which is that same TSD span:
#   Retro1 12819 TTTGA (L=5):         ref 12815..12819 = TTTGA
#   nDaiz  29247 GAGATTCT (L=8):      ref 29240..29247 = GAGATTCT
#   karma 109868 AGTATACATGGT (L=12): ref 109857..109868 = AGTATACATGGT


@pytest.mark.parametrize(
    ("breakpoint", "tsd_length", "span"),
    [
        (12819, 5, (12815, 12819)),
        (29247, 8, (29240, 29247)),
        (109868, 12, (109857, 109868)),
    ],
)
def test_short_read_span_matches_acceptance_truth(breakpoint, tsd_length, span):
    assert short_read_span(breakpoint, tsd_length) == span


def test_short_read_span_without_tsd_is_base_before_insertion():
    # tsd_len 0 on a left junction: i_start = i_end = gend (insertions.py:964).
    assert short_read_span(94368, 0) == (94368, 94368)


def test_short_read_span_right_junction_only_is_tsd_start():
    # A right-only one-sided breakpoint is the 0-based first base of the
    # right flank; the short-read right junction with tsd_len 0 writes
    # i_start = i_end = gstart (insertions.py:959-964), the 1-based
    # reference_start + 1 (insertions.py:478) of that same base.
    assert short_read_span(94368, 0, right_only=True) == (94369, 94369)


def test_short_read_span_right_only_needs_no_tsd():
    with pytest.raises(ValueError, match="right"):
        short_read_span(94368, 3, right_only=True)


# --- builders ----------------------------------------------------------------


def _gt(
    bp: int,
    tsd: str,
    family: str,
    strand: str = "+",
    *,
    chrom: str = "Chr3",
    families: tuple[str, ...] | None = None,
    tier: CallTier = CallTier.SPANNING,
    placement: Placement = Placement.CONSENSUS,
    filters: tuple[FilterReason, ...] = (),
    n_reads: int = 10,
    n_ins: int = 10,
    n_split_ins: int = 0,
    n_clip_left: int = 0,
    n_clip_right: int = 0,
    te_read_fraction: float = 1.0,
    family_fraction: float = 1.0,
    alt: int = 10,
    ref: int = 0,
    genotype: str = "homozygous",
    split_from: str = "",
) -> Genotype:
    call = Call(
        call_id=f"ref:{chrom}:{bp}", locus=Locus("ref", chrom, bp, bp, "+"),
        tier=tier, filters=filters, family=family, te_strand=strand,
        family_fraction=family_fraction, strand_fraction=1.0,
        te_read_fraction=te_read_fraction, n_reads=n_reads, n_ins=n_ins,
        n_split_ins=n_split_ins, n_clip_left=n_clip_left,
        n_clip_right=n_clip_right, median_insert_length=0,
        median_te_coverage=0.9, median_identity=0.95, nested=False,
        cluster_ids=("c1",),
    )  # fmt: skip
    site = Site(
        site_id=f"ref:{chrom}:{bp}", call=call, breakpoint=bp, tsd=tsd,
        placement=placement, consensus_length=0, insert_length=0,
        families=(family,) if families is None else families,
        split_from=split_from, te_sequence="",
    )  # fmt: skip
    af = alt / (alt + ref) if alt + ref else 0.0
    return Genotype(site=site, alt_reads=alt, ref_reads=ref, allele_fraction=af,
                    af_low=0.0, af_high=1.0, genotype=genotype,
                    genotype_lr=1.0)  # fmt: skip


def _fam(support: str, conf: str, status: str) -> str:
    return (
        f"TE_family_support:{support}\tTE_family_confidence:{conf}\t"
        f"TE_family_status:{status}\tTE_supporting_family_support:\t"
        "TE_supporting_family_confidence:0.000000\t"
        "TE_supporting_family_status:unassigned\t"
        "TE_family_concordance:junction_only\tTE_family_candidate_support:\t"
        "TE_family_ambiguous_reads:0\tTE_family_resolution:selected_votes"
    )


def _char_fam(support: str, conf: str, status: str) -> str:
    return (
        f"{support}\t{conf}\t{status}\t\t0.000000\tunassigned\tjunction_only\t"
        "\t0\tselected_votes"
    )


# --- golden rows -------------------------------------------------------------

# Homozygous spanning site: 9 INS + 1 SPLIT_INS signatures, no clips, every
# read voted Retro1 (10 hit reads, all Retro1 -> unique, 1.000000).
# L = R = spanning (10) + 0 clips; T = alt_reads = 10.
HOM = _gt(12819, "TTTGA", "Retro1", "-", n_ins=9, n_split_ins=1)
HOM_NONREF = (
    "Retro1\tTTTGA\tS1\tChr3\t12815..12819\t-\tT:10\tR:10\tL:10\t"
    "ST:0\tSR:0\tSL:0\t" + _fam("Retro1=10", "1.000000", "unique")
)
HOM_CHAR = "S1\tRetro1\tTTTGA\tChr3:12815..12819\t-\t10\t0\thomozygous\t" + _char_fam(
    "Retro1=10", "1.000000", "unique"
)

# Heterozygous spanning site with clips: 12 reads, te_read_fraction 0.8333
# (4 dp, as lr tables store it) -> round(9.9996) = 10 hit reads;
# family_fraction 0.9 -> 9 nDaiz votes; 9/10 -> dominant, 0.900000.
# R = 5 INS + 3 LEFT clips = 8; L = 5 INS + 2 RIGHT clips = 7; T = alt 12.
HET = _gt(29247, "GAGATTCT", "nDaiz", "+", n_reads=12, n_ins=5,
          n_clip_left=3, n_clip_right=2, te_read_fraction=0.8333,
          family_fraction=0.9, alt=12, ref=11,
          genotype="heterozygous")  # fmt: skip
HET_NONREF = (
    "nDaiz\tGAGATTCT\tS1\tChr3\t29240..29247\t+\tT:12\tR:8\tL:7\t"
    "ST:0\tSR:0\tSL:0\t" + _fam("nDaiz=9", "0.900000", "dominant")
)
HET_CHAR = (
    "S1\tnDaiz\tGAGATTCT\tChr3:29240..29247\t+\t12\t11\theterozygous\t"
    + _char_fam("nDaiz=9", "0.900000", "dominant")
)

# Clip-only site placed from both sides: R = 0 + 4 LEFT clips, L = 0 + 2 RIGHT.
# All 6 reads hit a TE (round(1.0 * 6) = 6); family_fraction 4/6 is stored
# as 0.6667 -> round(4.0002) = 4 Truncator votes; 4/6 = 0.666667 (dominant).
CLIP = _gt(76636, "GTTCC", "Truncator", "+", tier=CallTier.CLIP_ONLY,
           n_reads=6, n_ins=0, n_clip_left=4, n_clip_right=2,
           family_fraction=0.6667, alt=6, ref=0)  # fmt: skip
CLIP_NONREF = (
    "Truncator\tGTTCC\tS1\tChr3\t76632..76636\t+\tT:6\tR:4\tL:2\t"
    "ST:0\tSR:0\tSL:0\t" + _fam("Truncator=4", "0.666667", "dominant")
)
CLIP_CHAR = (
    "S1\tTruncator\tGTTCC\tChr3:76632..76636\t+\t6\t0\thomozygous\t"
    + _char_fam("Truncator=4", "0.666667", "dominant")
)

# One-sided site, no TSD: written as the short-read unknown token UNK
# (insertions.py:766) on the single base before the insertion.
UNK = _gt(94368, "", "Bajie", "+", tier=CallTier.CLIP_ONLY,
          placement=Placement.ONE_SIDED, n_reads=3, n_ins=0, n_clip_right=3,
          alt=3, ref=2, genotype="heterozygous")  # fmt: skip
UNK_NONREF = (
    "Bajie\tUNK\tS1\tChr3\t94368..94368\t+\tT:3\tR:0\tL:3\t"
    "ST:0\tSR:0\tSL:0\t" + _fam("Bajie=3", "1.000000", "unique")
)
UNK_CHAR = "S1\tBajie\tUNK\tChr3:94368..94368\t+\t3\t2\theterozygous\t" + _char_fam(
    "Bajie=3", "1.000000", "unique"
)

# Split part: the TE column is the part's own family (families[0]); the
# family vote is the parent call's (Dasheng, 8 of 8 reads).
SPLIT = _gt(109868, "AGTATACATGGT", "Dasheng", "-", families=("karma",),
            n_reads=8, n_ins=0, n_split_ins=8, alt=8, ref=0,
            split_from="ref:Chr3:108605")  # fmt: skip
SPLIT_NONREF = (
    "karma\tAGTATACATGGT\tS1\tChr3\t109857..109868\t-\tT:8\tR:8\tL:8\t"
    "ST:0\tSR:0\tSL:0\t" + _fam("Dasheng=8", "1.000000", "unique")
)
SPLIT_CHAR = (
    "S1\tkarma\tAGTATACATGGT\tChr3:109857..109868\t-\t8\t0\thomozygous\t"
    + _char_fam("Dasheng=8", "1.000000", "unique")
)


# One-sided site placed from the right: no RIGHT clips (no left-junction
# segment), so the right junction placed it and its breakpoint is the TSD
# start (place.py rule 18). The span is that base 1-based, as the short-read
# right-junction-only call writes gstart (insertions.py:959-964).
UNK_R = _gt(94368, "", "Bajie", "+", tier=CallTier.CLIP_ONLY,
            placement=Placement.ONE_SIDED, n_reads=3, n_ins=0, n_clip_left=3,
            alt=3, ref=2, genotype="heterozygous")  # fmt: skip
UNK_R_NONREF = (
    "Bajie\tUNK\tS1\tChr3\t94369..94369\t+\tT:3\tR:3\tL:0\t"
    "ST:0\tSR:0\tSL:0\t" + _fam("Bajie=3", "1.000000", "unique")
)
UNK_R_CHAR = "S1\tBajie\tUNK\tChr3:94369..94369\t+\t3\t2\theterozygous\t" + _char_fam(
    "Bajie=3", "1.000000", "unique"
)


@pytest.mark.parametrize(
    ("gt", "nonref", "char"),
    [
        (HOM, HOM_NONREF, HOM_CHAR),
        (HET, HET_NONREF, HET_CHAR),
        (CLIP, CLIP_NONREF, CLIP_CHAR),
        (UNK, UNK_NONREF, UNK_CHAR),
        (UNK_R, UNK_R_NONREF, UNK_R_CHAR),
        (SPLIT, SPLIT_NONREF, SPLIT_CHAR),
    ],
    ids=["homozygous", "heterozygous", "clip_only", "unknown_tsd",
         "unknown_tsd_right_only", "split"],
)  # fmt: skip
def test_golden_rows(gt, nonref, char):
    assert export_rows([gt], SAMPLE, "ALL") == ([nonref], [char])


def test_split_part_te_column_and_strand():
    # A nested split part whose own families differ from the call family:
    # the TE column is families[0] (the TE at the left junction), the
    # family support is the call's vote (Retro1), and the strand is the
    # call's te_strand (a Site has no per-part strand).
    part = _gt(109868, "AGTATACATGGT", "Retro1", "-",
               families=("karma", "Dasheng"), n_reads=8, n_ins=0,
               n_split_ins=8, alt=8, ref=0, split_from="ref:Chr3:108605")  # fmt: skip
    (nonref,), (char,) = export_rows([part], SAMPLE, "ALL")
    f = nonref.split("\t")
    assert (f[0], f[5], f[12]) == ("karma", "-", "TE_family_support:Retro1=8")
    c = char.split("\t")
    assert (c[1], c[4], c[8]) == ("karma", "-", "Retro1=8")


@pytest.mark.parametrize("n_reads", [10_000, 12_345])
def test_family_vote_refuses_too_many_reads(n_reads):
    # Fractions are stored to 4 dp; from 10000 reads on they no longer round
    # back to a whole read count.
    big = _gt(12819, "TTTGA", "Retro1", n_reads=n_reads, n_ins=n_reads,
              alt=n_reads)  # fmt: skip
    with pytest.raises(ValueError, match="ref:Chr3:12819"):
        export_rows([big], SAMPLE, "ALL")


def test_family_vote_below_bound():
    ok = _gt(12819, "TTTGA", "Retro1", n_reads=9_999, n_ins=9_999,
             te_read_fraction=0.9999, family_fraction=1.0, alt=9_999)  # fmt: skip
    (nonref,), _ = export_rows([ok], SAMPLE, "ALL")
    assert nonref.split("\t")[12] == "TE_family_support:Retro1=9998"


def test_family_columns_match_short_read_formatter():
    ins = Insertion(chrom="Chr3", start=29240, end=29247, te_name="nDaiz",
                    strand="+", tsd="GAGATTCT", te_family_support={"nDaiz": 9},
                    te_family_confidence=0.9, te_family_status="dominant",
                    te_family_concordance="junction_only")  # fmt: skip
    nonref, _ = export_rows([HET], SAMPLE, "ALL")
    assert tuple(nonref[0].split("\t")[12:]) == _te_family_metadata_columns(ins)


def test_characterized_header_is_short_read_header():
    assert CHARACTERIZED_HEADER == (
        "strain\tTE\tTSD\tchromosome.pos\tstrand\tavg_flankers\tspanners\t"
        "status\tTE_family_support\tTE_family_confidence\tTE_family_status\t"
        "TE_supporting_family_support\tTE_supporting_family_confidence\t"
        "TE_supporting_family_status\tTE_family_concordance\t"
        "TE_family_candidate_support\tTE_family_ambiguous_reads\t"
        "TE_family_resolution"
    )


# --- filtering and order -----------------------------------------------------


def test_non_pass_sites_are_excluded():
    low = _gt(500, "ACGT", "mPing", filters=(FilterReason.LOW_SUPPORT,))
    dup = _gt(900, "ACGT", "mPing", filters=(FilterReason.DUPLICATE,))
    assert export_rows([low, HOM, dup], SAMPLE, "ALL") == ([HOM_NONREF], [HOM_CHAR])


def _not_genotyped(bp: int, filters: tuple[FilterReason, ...] = (
        FilterReason.LOW_SUPPORT,)) -> Genotype:  # fmt: skip
    """L7: a site lr-place skipped (call filtered by lr-call), not genotyped."""
    site = dataclasses.replace(_gt(bp, "", "mPing", filters=filters).site,
                               placement=Placement.SKIPPED)  # fmt: skip
    return Genotype(site=site, alt_reads=0, ref_reads=0, allele_fraction=0.0,
                    af_low=0.0, af_high=0.0, genotype="not_genotyped",
                    genotype_lr=0.0)  # fmt: skip


def test_not_genotyped_rows_change_nothing():
    # L7: not_genotyped rows belong to filtered calls, which are dropped
    # before any status mapping; the output is the same as without them.
    rows = [_not_genotyped(100), HOM, _not_genotyped(20000)]
    assert export_rows(rows, SAMPLE, "ALL") == export_rows([HOM], SAMPLE, "ALL")


def test_pass_not_genotyped_row_is_refused():
    # A PASS site is always genotyped; a not_genotyped PASS row is corrupt
    # input and must not reach the characTErized status column. Since L7
    # Task 3 the Site itself refuses it (a skipped site's call must have
    # failed lr-call), before export_rows' own check is reached.
    with pytest.raises(ValueError, match="skipped but call .* passed lr-call"):
        export_rows([_not_genotyped(100, filters=())], SAMPLE, "ALL")


def test_empty_input():
    assert export_rows([], SAMPLE, "ALL") == ([], [])


def _chrom_span(nonref_line: str) -> str:
    f = nonref_line.split("\t")
    return f"{f[3]}:{f[4]}"


ORDER = [
    _gt(50, "AAAA", "mPing", chrom="Chr10"),
    _gt(100, "CCCC", "mPing", chrom="Chr2"),
    _gt(9, "GGGG", "mPing", chrom="Chr2"),
    _gt(7, "TT", "mPing", chrom="Chr1"),
]


def test_characterized_sorted_like_short_read_writer():
    # _write_outputs: sorted(chrom) as text, then end as int, then TSD.
    _, char = export_rows(ORDER, SAMPLE, "ALL")
    assert [r.split("\t")[3] for r in char] == [
        "Chr1:6..7", "Chr10:47..50", "Chr2:6..9", "Chr2:97..100",
    ]  # fmt: skip


def test_nonref_sorted_by_reference_order():
    # The short-read table follows the coordinate-sorted BAM: reference
    # sequence order, then position.
    nonref, _ = export_rows(ORDER, SAMPLE, "ALL",
                            sequence_order=["Chr1", "Chr2", "Chr10"])  # fmt: skip
    assert [_chrom_span(r) for r in nonref] == [
        "Chr1:6..7", "Chr2:6..9", "Chr2:97..100", "Chr10:47..50",
    ]  # fmt: skip


def test_nonref_without_reference_order_sorts_by_name():
    nonref, _ = export_rows(ORDER, SAMPLE, "ALL")
    assert [_chrom_span(r) for r in nonref] == [
        "Chr1:6..7", "Chr10:47..50", "Chr2:6..9", "Chr2:97..100",
    ]  # fmt: skip


def test_nonref_unknown_sequence_in_order_is_an_error():
    with pytest.raises(ValueError, match="Chr10"):
        export_rows(ORDER, SAMPLE, "ALL", sequence_order=["Chr1", "Chr2"])


# --- GFF ---------------------------------------------------------------------


def test_nonref_gff_literal():
    (line,) = nonref_gff_lines([UNK_NONREF], SAMPLE)
    assert line == (
        "Chr3\tRelocaTE3\tS1\t94368\t94368\t.\t+\t.\t"
        "ID=Chr3.94368.spanners;Name=Bajie;TSD=UNK;"
        "Note=Non-reference, not found in reference;"
        "Right_junction_reads=0;Left_junction_reads=3;"
        "Right_support_reads=0;Left_support_reads=0;"
        "TE_family_support=Bajie=3;TE_family_confidence=1.000000;"
        "TE_family_status=unique;TE_supporting_family_support=;"
        "TE_supporting_family_confidence=0.000000;"
        "TE_supporting_family_status=unassigned;"
        "TE_family_concordance=junction_only;TE_family_candidate_support=;"
        "TE_family_ambiguous_reads=0;TE_family_resolution=selected_votes;"
    )


def test_nonref_gff_matches_short_read_tier_writer(tmp_path: Path):
    rows = [HOM_NONREF, HET_NONREF, UNK_NONREF]
    table = tmp_path / "ALL.ALL.all_nonref_insert.txt"
    table.write_text("".join(r + "\n" for r in rows))
    tiers = write_insertion_tiers(table, SAMPLE)
    assert tiers["raw"].read_text().splitlines() == nonref_gff_lines(rows, SAMPLE)


def test_characterized_gff_literal():
    (line,) = characterized_gff_lines([HET_CHAR])
    assert line == (
        "Chr3\tS1\ttransposable_element_attribute\t29240\t29247\t+\t.\t.\t"
        "ID=Chr3.29247.spanners;avg_flankers=12;spanners=11;type=heterozygous;"
        "TE=nDaiz;TSD=GAGATTCT;TE_family_support=nDaiz=9;"
        "TE_family_confidence=0.900000;TE_family_status=dominant;"
        "TE_supporting_family_support=;TE_supporting_family_confidence=0.000000;"
        "TE_supporting_family_status=unassigned;"
        "TE_family_concordance=junction_only;TE_family_candidate_support=;"
        "TE_family_ambiguous_reads=0;TE_family_resolution=selected_votes"
    )


def test_characterized_matches_short_read_writer(tmp_path: Path):
    # Feed the short-read writer the record its scorer would build for the
    # heterozygous site (characterize.py:224-238) and compare both files.
    rec = {
        "TE": "nDaiz", "flank": 12.0, "span": 11, "status": "heterozygous",
        "strain": SAMPLE, "coor": "29240..29247", "TE_orient": "+",
        "family_support": "nDaiz=9", "family_confidence": "0.900000",
        "family_status": "dominant", "supporting_family_support": "",
        "supporting_family_confidence": "0.000000",
        "supporting_family_status": "unassigned",
        "family_concordance": "junction_only", "family_ambiguous_reads": "0",
        "family_candidate_support": "", "family_resolution": "selected_votes",
    }  # fmt: skip
    txt, gff = tmp_path / "x.txt", tmp_path / "x.gff"
    Characterizer()._write_outputs(txt, gff, {"Chr3": {29247: {"GAGATTCT": rec}}})
    _, char = export_rows([HET], SAMPLE, "ALL")
    assert txt.read_text().splitlines() == [CHARACTERIZED_HEADER, *char]
    assert gff.read_text().splitlines() == [
        "##gff-version 3", *characterized_gff_lines(char),
    ]  # fmt: skip
