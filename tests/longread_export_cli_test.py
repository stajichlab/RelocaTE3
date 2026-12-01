"""``relocaTE3 lr-export`` and the cohort on its output (L5).

Expected file contents are written by hand from the short-read formats
(insertions.py:206-215 table row, :_row_to_gff tier GFF; characterize.py
_write_outputs :490-540), never by running the exporter. The hand-written
rows for the homozygous and heterozygous sites are those of
``tests/longread_export_test.py``.
"""

from __future__ import annotations

import csv
import dataclasses
from pathlib import Path

import pytest

from RelocaTE3.characterize import Characterizer
from RelocaTE3.cli import main
from RelocaTE3.longread import cli as lr_cli
from RelocaTE3.longread.model import (
    CallTier, FilterReason, Genotype, Placement, ReadType,
)  # fmt: skip
from RelocaTE3.longread.tables import write_genotypes
from tests.longread_export_test import (
    HET, HET_CHAR, HET_NONREF, HOM, HOM_CHAR, HOM_NONREF, _char_fam, _fam, _gt,
)  # fmt: skip

SAMPLE = "S1"
TE = "repeat"  # the short-read --te-name default (cli.py find-insertions/run-all)
TARGET = "ALL"  # the short-read --target default (cli.py run-all/find-insertions)
# The short-read file names (<target>.<te_name>.all_nonref_insert, cli.py
# run-all/run-batch/cohort lookups); the sample is the strain column only.
STEM = f"{TARGET}.{TE}.all_nonref_insert"

# Somatic site: 2 alt reads (2 INS signatures, both voted mPing -> unique,
# mPing=2, 1.000000), 28 ref reads. TSD TAA at bp 150000 -> 149998..150000.
SOMATIC = _gt(150000, "TAA", "mPing", "+", n_reads=2, n_ins=2, alt=2, ref=28,
          genotype="somatic_insertion")  # fmt: skip
SOMATIC_NONREF = (
    "mPing\tTAA\tS1\tChr3\t149998..150000\t+\tT:2\tR:2\tL:2\t"
    "ST:0\tSR:0\tSL:0\t" + _fam("mPing=2", "1.000000", "unique")
)
SOMATIC_CHAR = (
    "S1\tmPing\tTAA\tChr3:149998..150000\t+\t2\t28\tsomatic_insertion\t"
    + _char_fam("mPing=2", "1.000000", "unique")
)
# Filtered (LOW_SUPPORT): genotyped, never exported.
LOW = _gt(400000, "ACGT", "mPing", filters=(FilterReason.LOW_SUPPORT,), alt=1,
          ref=20, genotype="other")  # fmt: skip

_FAM_GFF_TAIL = (
    "TE_supporting_family_support=;TE_supporting_family_confidence=0.000000;"
    "TE_supporting_family_status=unassigned;"
    "TE_family_concordance=junction_only;TE_family_candidate_support=;"
    "TE_family_ambiguous_reads=0;TE_family_resolution=selected_votes"
)


def _tier_gff(chrom, start, end, strand, te, tsd, right, left, fam, conf, status):
    # insertions._row_to_gff layout, written out by hand.
    return (
        f"{chrom}\tRelocaTE3\t{SAMPLE}\t{start}\t{end}\t.\t{strand}\t.\t"
        f"ID={chrom}.{start}.spanners;Name={te};TSD={tsd};"
        "Note=Non-reference, not found in reference;"
        f"Right_junction_reads={right};Left_junction_reads={left};"
        "Right_support_reads=0;Left_support_reads=0;"
        f"TE_family_support={fam};TE_family_confidence={conf};"
        f"TE_family_status={status};{_FAM_GFF_TAIL};"
    )


def _char_gff(chrom, start, end, strand, flank, span, gtype, te, tsd, fam, conf,
              status):  # fmt: skip
    # characterize.py:522-540 layout, written out by hand.
    return (
        f"{chrom}\t{SAMPLE}\ttransposable_element_attribute\t{start}\t{end}\t"
        f"{strand}\t.\t.\tID={chrom}.{end}.spanners;avg_flankers={flank};"
        f"spanners={span};type={gtype};TE={te};TSD={tsd};"
        f"TE_family_support={fam};TE_family_confidence={conf};"
        f"TE_family_status={status};{_FAM_GFF_TAIL}"
    )


NONREF_TXT = [HOM_NONREF, HET_NONREF, SOMATIC_NONREF]
TIER_GFF = [
    _tier_gff("Chr3", 12815, 12819, "-", "Retro1", "TTTGA", 10, 10, "Retro1=10",
              "1.000000", "unique"),
    _tier_gff("Chr3", 29240, 29247, "+", "nDaiz", "GAGATTCT", 8, 7, "nDaiz=9",
              "0.900000", "dominant"),
    _tier_gff("Chr3", 149998, 150000, "+", "mPing", "TAA", 2, 2, "mPing=2",
              "1.000000", "unique"),
]  # fmt: skip
CHAR_TXT_ROWS = [HOM_CHAR, HET_CHAR, SOMATIC_CHAR]
CHAR_GFF = [
    _char_gff("Chr3", 12815, 12819, "-", 10, 0, "homozygous", "Retro1", "TTTGA",
              "Retro1=10", "1.000000", "unique"),
    _char_gff("Chr3", 29240, 29247, "+", 12, 11, "heterozygous", "nDaiz",
              "GAGATTCT", "nDaiz=9", "0.900000", "dominant"),
    _char_gff("Chr3", 149998, 150000, "+", 2, 28, "somatic_insertion", "mPing",
              "TAA", "mPing=2", "1.000000", "unique"),
]  # fmt: skip
CHAR_HEADER = (
    "strain\tTE\tTSD\tchromosome.pos\tstrand\tavg_flankers\tspanners\t"
    "status\tTE_family_support\tTE_family_confidence\tTE_family_status\t"
    "TE_supporting_family_support\tTE_supporting_family_confidence\t"
    "TE_supporting_family_status\tTE_family_concordance\t"
    "TE_family_candidate_support\tTE_family_ambiguous_reads\tTE_family_resolution"
)

# Every file lr-export writes; the tier names are write_insertion_tiers'
# (<stem>{.raw,.all,,.high_conf}.gff and the suffixed .txt companions).
OUTPUTS = [
    f"{STEM}.txt", f"{STEM}.gff",
    f"{STEM}.raw.txt", f"{STEM}.raw.gff", f"{STEM}.all.txt", f"{STEM}.all.gff",
    f"{STEM}.high_conf.txt", f"{STEM}.high_conf.gff",
    f"{STEM}.characTErized.txt", f"{STEM}.characTErized.gff",
]  # fmt: skip


def _genotypes(path: Path, genotypes: list[Genotype]) -> Path:
    write_genotypes(path, genotypes, read_type=ReadType.HIFI, reference_id="ref",
                    consensus_engine="spoa")  # fmt: skip
    return path


def _export(tmp_path: Path, genotypes: list[Genotype], *extra: str,
            sample: str = SAMPLE, outdir: Path | None = None) -> tuple[int, Path]:  # fmt: skip
    gpath = _genotypes(tmp_path / f"{sample}.genotypes.tsv.gz", genotypes)
    out = outdir or tmp_path / "out"
    rc = main(["lr-export", "--sample", sample, "-o", str(out), "--genotypes",
               str(gpath), *extra])  # fmt: skip
    return rc, out


def _timing(outdir: Path) -> list[dict[str, str]]:
    with (outdir / "timing.tsv").open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _lines(path: Path) -> list[str]:
    return path.read_text().splitlines()


# --- CLI ---------------------------------------------------------------------


def test_help(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["lr-export", "--help"]) == 0
    out = " ".join(capsys.readouterr().out.split())
    for opt in ("--sample", "--outdir", "--genotypes", "--te-name", "--genome"):
        assert opt in out
    assert "default: repeat" in out
    # No reference TE annotation is passed, so the .all tier is .raw.
    assert ".all tier equals .raw" in out


def test_golden_files(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    caplog.set_level("INFO")
    rc, out = _export(tmp_path, [SOMATIC, LOW, HET, HOM])
    assert rc == 0
    assert _lines(out / f"{STEM}.txt") == NONREF_TXT
    assert _lines(out / f"{STEM}.gff") == TIER_GFF
    assert _lines(out / f"{STEM}.characTErized.txt") == [CHAR_HEADER, *CHAR_TXT_ROWS]
    assert _lines(out / f"{STEM}.characTErized.gff") == ["##gff-version 3", *CHAR_GFF]
    # No row is low-confidence or a single read on one side: every tier is
    # the full set.
    for tier in ("raw", "all", "high_conf"):
        assert _lines(out / f"{STEM}.{tier}.txt") == NONREF_TXT
        assert _lines(out / f"{STEM}.{tier}.gff") == TIER_GFF
    assert sorted(p.name for p in out.iterdir()) == sorted([*OUTPUTS, "timing.tsv"])
    row = _timing(out)[0]
    assert (row["stage"], row["status"], row["records_in"], row["records_out"]) == (
        "lr-export", "ok", "4", "3")  # fmt: skip
    assert ("exported by genotype: homozygous 1, heterozygous 1, "
            "somatic_insertion 1") in caplog.text  # fmt: skip


def test_te_name_names_the_files(tmp_path: Path) -> None:
    rc, out = _export(tmp_path, [HOM], "--te-name", "mping")
    assert rc == 0
    assert (out / "ALL.mping.all_nonref_insert.characTErized.txt").is_file()
    assert not (out / f"{STEM}.txt").exists()


def test_target_names_the_files_sample_stays_the_strain(tmp_path: Path) -> None:
    rc, out = _export(tmp_path, [HOM], "--target", "Chr3")
    assert rc == 0
    stem = out / f"Chr3.{TE}.all_nonref_insert"
    assert not (out / f"{STEM}.txt").exists()
    assert [r.split("\t")[2] for r in _lines(Path(f"{stem}.txt"))] == [SAMPLE]
    char = _lines(Path(f"{stem}.characTErized.txt"))[1:]
    assert [r.split("\t")[0] for r in char] == [SAMPLE]


def test_default_names_match_the_short_read_run_all_names(tmp_path: Path) -> None:
    # run-all (cli.py) and run-batch's cohort lookup build
    # <target>.<te_name>.all_nonref_insert with --target ALL, --te-name repeat.
    rc, out = _export(tmp_path, [HOM])
    assert rc == 0
    assert (out / "ALL.repeat.all_nonref_insert.txt").is_file()
    assert (out / "ALL.repeat.all_nonref_insert.characTErized.txt").is_file()
    assert not list(out.glob(f"{SAMPLE}.*"))


def test_genome_sets_nonref_order(tmp_path: Path) -> None:
    order = [_gt(50, "AAAA", "mPing", chrom="Chr10"),
             _gt(9, "GGGG", "mPing", chrom="Chr2")]  # fmt: skip
    fa = tmp_path / "g.fa"
    fa.write_text(">Chr2 desc\nACGT\n>Chr10\nACGT\n")
    rc, out = _export(tmp_path, order, "--genome", str(fa))
    assert rc == 0
    assert [r.split("\t")[3] for r in _lines(out / f"{STEM}.txt")] == ["Chr2", "Chr10"]
    # characTErized keeps the short-read writer's text order.
    char = _lines(out / f"{STEM}.characTErized.txt")[1:]
    assert [r.split("\t")[3] for r in char] == ["Chr10:47..50", "Chr2:6..9"]


def test_genome_fai_sets_nonref_order(tmp_path: Path) -> None:
    order = [_gt(50, "AAAA", "mPing", chrom="Chr10"),
             _gt(9, "GGGG", "mPing", chrom="Chr2")]  # fmt: skip
    fai = tmp_path / "g.fa.fai"
    fai.write_text("Chr2\t4\t6\t4\t5\nChr10\t4\t17\t4\t5\n")
    rc, out = _export(tmp_path, order, "--genome", str(fai))
    assert rc == 0
    assert [r.split("\t")[3] for r in _lines(out / f"{STEM}.txt")] == ["Chr2", "Chr10"]


def test_without_genome_nonref_sorted_by_name(tmp_path: Path) -> None:
    order = [_gt(9, "GGGG", "mPing", chrom="Chr2"),
             _gt(50, "AAAA", "mPing", chrom="Chr10")]  # fmt: skip
    rc, out = _export(tmp_path, order)
    assert rc == 0
    assert [r.split("\t")[3] for r in _lines(out / f"{STEM}.txt")] == ["Chr10", "Chr2"]


def test_genome_missing_sequence_is_refused(tmp_path: Path) -> None:
    fa = tmp_path / "g.fa"
    fa.write_text(">Chr1\nACGT\n")
    rc, out = _export(tmp_path, [HOM], "--genome", str(fa))
    assert rc == 1
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]


@pytest.mark.parametrize("existing", [
    f"{STEM}.txt", f"{STEM}.high_conf.gff", f"{STEM}.characTErized.txt",
    f"{STEM}.characTErized.txt.partial", f"{STEM}.raw.txt.partial",
])  # fmt: skip
def test_refuses_existing_output(tmp_path: Path, existing: str) -> None:
    out = tmp_path / "out"
    out.mkdir()
    (out / existing).write_text("old")
    rc, _ = _export(tmp_path, [HOM], outdir=out)
    assert rc == 1
    assert (out / existing).read_text() == "old"
    assert sorted(p.name for p in out.iterdir()) == sorted([existing, "timing.tsv"])
    assert _timing(out)[0]["status"] == "FileExistsError"


def test_refusal_says_one_outdir_per_sample(
    tmp_path: Path,
    caplog: pytest.LogCaptureFixture,
) -> None:
    out = tmp_path / "out"
    out.mkdir()
    (out / f"{STEM}.txt").write_text("old")
    rc, _ = _export(tmp_path, [HOM], outdir=out)
    assert rc == 1
    assert "refusing to overwrite" in caplog.text
    assert ("lr-export file names do not include the sample; use one --outdir "
            "per sample") in caplog.text  # fmt: skip


def test_single_read_one_sided_site_leaves_high_conf(tmp_path: Path) -> None:
    # A PASS one-sided site with one RIGHT clip read (as with --min-support
    # 1): L = 1, R = 0. write_insertion_tiers drops exactly that 1-vs-0
    # pattern from high_conf (clean_false_positive.py:108) and keeps it in
    # raw, all and the headline GFF (its TSD UNK is not a low-confidence
    # class).
    one = _gt(94368, "", "Bajie", "+", tier=CallTier.CLIP_ONLY,
              placement=Placement.ONE_SIDED, n_reads=1, n_ins=0,
              n_clip_right=1, alt=1, ref=9, genotype="other")  # fmt: skip
    one_nonref = (
        "Bajie\tUNK\tS1\tChr3\t94368..94368\t+\tT:1\tR:0\tL:1\t"
        "ST:0\tSR:0\tSL:0\t" + _fam("Bajie=1", "1.000000", "unique")
    )
    one_gff = _tier_gff("Chr3", 94368, 94368, "+", "Bajie", "UNK", 0, 1,
                        "Bajie=1", "1.000000", "unique")  # fmt: skip
    rc, out = _export(tmp_path, [HOM, one])
    assert rc == 0
    assert _lines(out / f"{STEM}.txt") == [HOM_NONREF, one_nonref]
    for tier in ("raw", "all"):
        assert _lines(out / f"{STEM}.{tier}.txt") == [HOM_NONREF, one_nonref]
        assert _lines(out / f"{STEM}.{tier}.gff") == [TIER_GFF[0], one_gff]
    assert _lines(out / f"{STEM}.gff") == [TIER_GFF[0], one_gff]
    assert _lines(out / f"{STEM}.high_conf.txt") == [HOM_NONREF]
    assert _lines(out / f"{STEM}.high_conf.gff") == [TIER_GFF[0]]
    char = _lines(out / f"{STEM}.characTErized.txt")[1:]
    assert [r.split("\t")[3] for r in char] == ["Chr3:12815..12819",
                                                "Chr3:94368..94368"]  # fmt: skip


def test_headline_gff_must_equal_raw(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # lr-export writes no GFF of its own: it checks that the tiers' headline
    # <stem>.gff is the full (raw) set, and fails cleanly if not.
    from RelocaTE3 import insertions

    real = insertions.write_insertion_tiers

    def drop_headline(table, sample, *args, **kwargs):
        tiers = real(table, sample, *args, **kwargs)
        tiers["final"].write_text("")
        return tiers

    monkeypatch.setattr(insertions, "write_insertion_tiers", drop_headline)
    rc, out = _export(tmp_path, [HOM, HET])
    assert rc == 1
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]
    assert _timing(out)[0]["status"] == "RuntimeError"


def test_duplicate_cohort_site_key_refused_before_writing(
    tmp_path: Path,
    caplog: pytest.LogCaptureFixture,
) -> None:
    # Same breakpoint, TSD, strand and family: one cohort site key
    # (Chr3, 12815, 12819, -, Retro1) from two sites.
    other = dataclasses.replace(
        HOM, site=dataclasses.replace(
            HOM.site, site_id="ref:Chr3:12819:b",
            call=dataclasses.replace(HOM.site.call, call_id="ref:Chr3:12819:b")))  # fmt: skip
    rc, out = _export(tmp_path, [HOM, other])
    assert rc == 1
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]
    assert "ref:Chr3:12819" in caplog.text and "ref:Chr3:12819:b" in caplog.text
    assert _timing(out)[0]["status"] == "ValueError"


def test_filtered_duplicate_key_is_ignored(tmp_path: Path) -> None:
    other = dataclasses.replace(
        HOM, site=dataclasses.replace(
            HOM.site, site_id="ref:Chr3:12819:b",
            call=dataclasses.replace(HOM.site.call, call_id="ref:Chr3:12819:b",
                                     filters=(FilterReason.DUPLICATE,))))  # fmt: skip
    rc, out = _export(tmp_path, [HOM, other])
    assert rc == 0
    assert _lines(out / f"{STEM}.txt") == [HOM_NONREF]


def test_failure_removes_what_this_run_wrote(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def boom(*args, **kwargs):
        raise OSError("disk full")

    monkeypatch.setattr(lr_cli, "characterized_gff_lines", boom)
    rc, out = _export(tmp_path, [HOM, HET])
    assert rc == 1
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]


def test_failure_during_rename_removes_renamed_files(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    real = lr_cli.os.replace

    def replace(src, dst):
        if str(dst).endswith(".characTErized.txt"):
            raise OSError("disk full")
        real(src, dst)

    monkeypatch.setattr(lr_cli.os, "replace", replace)
    rc, out = _export(tmp_path, [HOM])
    assert rc == 1
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]


def test_missing_genotypes_is_an_error(tmp_path: Path) -> None:
    out = tmp_path / "out"
    assert main(["lr-export", "--sample", SAMPLE, "-o", str(out), "--genotypes",
                 str(tmp_path / "nope.tsv.gz")]) == 1  # fmt: skip
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]


# --- cohort ------------------------------------------------------------------


def _matrix(cohort: Path) -> list[list[str]]:
    return [line.split("\t") for line in _lines(cohort / "cohort.genotype_matrix.tsv")]


def _summary(cohort: Path) -> dict[str, dict[str, str]]:
    lines = [x for x in _lines(cohort / "cohort.summary_mqc.tsv")
             if not x.startswith("#")]  # fmt: skip
    rows = list(csv.DictReader(lines, delimiter="\t"))
    return {r["Sample"]: r for r in rows}


def test_cohort_on_two_long_read_exports(tmp_path: Path) -> None:
    rc, out1 = _export(tmp_path, [HOM, HET, SOMATIC, LOW], outdir=tmp_path / "s1")
    assert rc == 0
    # S2 shares the homozygous site (as heterozygous) and adds one of its own.
    s2_shared = dataclasses.replace(HOM, ref_reads=10, allele_fraction=0.5,
                                    genotype="heterozygous")  # fmt: skip
    s2_own = _gt(250000, "TTAA", "mPing", "+", alt=9, ref=0)
    rc, out2 = _export(tmp_path, [s2_shared, s2_own], sample="S2",
                       outdir=tmp_path / "s2")  # fmt: skip
    assert rc == 0
    cohort = tmp_path / "cohort"
    assert main(["cohort", "-i",
                 str(out1 / f"{STEM}.characTErized.txt"),
                 str(out2 / f"{STEM}.characTErized.txt"),
                 "-o", str(cohort)]) == 0  # fmt: skip
    assert _matrix(cohort) == [
        ["chromosome", "start", "end", "strand", "TE", "S1", "S2"],
        ["Chr3", "12815", "12819", "-", "Retro1", "homozygous", "heterozygous"],
        ["Chr3", "29240", "29247", "+", "nDaiz", "heterozygous", "."],
        ["Chr3", "149998", "150000", "+", "mPing", "somatic_insertion", "."],
        ["Chr3", "249997", "250000", "+", "mPing", ".", "homozygous"],
    ]
    summary = _summary(cohort)
    assert {k: summary["S1"][k] for k in ("total_calls", "homozygous", "heterozygous",
            "somatic_insertion", "other")} == {"total_calls": "3", "homozygous": "1",
            "heterozygous": "1", "somatic_insertion": "1", "other": "0"}  # fmt: skip
    assert {k: summary["S2"][k] for k in ("total_calls", "homozygous", "heterozygous",
            "somatic_insertion", "other")} == {"total_calls": "2", "homozygous": "1",
            "heterozygous": "1", "somatic_insertion": "0", "other": "0"}  # fmt: skip


def test_cohort_on_long_read_and_short_read_tables(tmp_path: Path) -> None:
    rc, out1 = _export(tmp_path, [HOM], outdir=tmp_path / "s1")
    assert rc == 0
    # A short-read characTErized table from the short-read writer itself
    # (characterize.Characterizer._write_outputs), sample SR, at the same
    # site as the long-read homozygous call.
    rec = {
        "TE": "Retro1", "flank": 4.5, "span": 0, "status": "homozygous",
        "strain": "SR", "coor": "12815..12819", "TE_orient": "-",
        "family_support": "Retro1=6", "family_confidence": "1.000000",
        "family_status": "unique", "supporting_family_support": "Retro1=2",
        "supporting_family_confidence": "1.000000",
        "supporting_family_status": "unique", "family_concordance": "concordant",
        "family_ambiguous_reads": "0", "family_candidate_support": "",
        "family_resolution": "selected_votes",
    }  # fmt: skip
    sr_dir = tmp_path / "sr" / "results"
    sr_dir.mkdir(parents=True)
    sr_txt = sr_dir / "ALL.repeat.all_nonref_insert.characTErized.txt"
    Characterizer()._write_outputs(sr_txt, sr_dir / "x.gff",
                                   {"Chr3": {12819: {"TTTGA": rec}}})  # fmt: skip
    cohort = tmp_path / "cohort"
    assert main(["cohort", "-i", str(out1 / f"{STEM}.characTErized.txt"),
                 str(sr_txt), "-o", str(cohort)]) == 0  # fmt: skip
    assert _matrix(cohort) == [
        ["chromosome", "start", "end", "strand", "TE", "S1", "SR"],
        ["Chr3", "12815", "12819", "-", "Retro1", "homozygous", "homozygous"],
    ]
