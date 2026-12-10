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
import tempfile
from pathlib import Path

import pytest

from RelocaTE3.characterize import Characterizer
from RelocaTE3.cli import main
from RelocaTE3.longread import cli as lr_cli
from RelocaTE3.longread.model import (
    CallTier, FilterReason, Genotype, Placement, ReadType, RefAbsence,
)  # fmt: skip
from RelocaTE3.longread.tables import write_genotypes, write_ref_absences
from tests.longread_export_test import (
    HET, HET_CHAR, HET_NONREF, HOM, HOM_CHAR, HOM_NONREF, _char_fam, _fam, _gt,
    _not_genotyped,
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
    for opt in ("--sample", "--outdir", "--genotypes", "--te-name", "--genome",
                "--ref-te-annotation", "--ref-te-annotation-format",
                "--family-map", "--te-only", "--ref-absence"):  # fmt: skip
        assert opt in out
    # lr-export keeps every annotated row unless --te-only (RelocaTE2 parity).
    assert "--include-non-te" not in out
    assert "RelocaTE2's boundary rule over all annotated rows" in out
    assert "only the reference id is checked" in out
    assert "default: repeat" in out
    # Without a reference TE annotation the .all tier is .raw.
    assert "without it the .all tier equals .raw" in out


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


def test_not_genotyped_rows_write_identical_files(tmp_path: Path) -> None:
    # L7: sites lr-place skipped are in the genotypes table as
    # not_genotyped; lr-export exports PASS sites only, so every file is
    # byte-identical to an export without those rows.
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    rc, plain = _export(tmp_path / "a", [SOMATIC, LOW, HET, HOM])
    assert rc == 0
    rows = [_not_genotyped(50), SOMATIC, LOW, _not_genotyped(300000), HET, HOM]
    rc, mixed = _export(tmp_path / "b", rows)
    assert rc == 0
    for name in OUTPUTS:
        assert (mixed / name).read_bytes() == (plain / name).read_bytes(), name
    row = _timing(mixed)[0]
    assert (row["records_in"], row["records_out"]) == ("6", "3")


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


def test_headline_gff_must_equal_all(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # lr-export writes no GFF of its own: it checks that the tiers' headline
    # <stem>.gff is the .all set (no PASS row has a low-confidence class),
    # and fails cleanly if not.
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


# --- --ref-te-annotation: the .all tier's reference boundary rule -------------

# A PASS one-sided site (two RIGHT clips: L = 2, R = 0) at 94368..94368; a
# Bajie copy [90000, 94366) ends (1-based) at 94366, 2 bp from it. The
# spanning HOM site (12815..12819) sits on the start (1-based 12818) of an
# Retro1 copy [12817, 13000) but has reads on both sides.
ONE = _gt(94368, "", "Bajie", "+", tier=CallTier.CLIP_ONLY,
          placement=Placement.ONE_SIDED, n_reads=2, n_ins=0, n_clip_right=2,
          alt=2, ref=9, genotype="heterozygous")  # fmt: skip
ONE_NONREF = (
    "Bajie\tUNK\tS1\tChr3\t94368..94368\t+\tT:2\tR:0\tL:2\t"
    "ST:0\tSR:0\tSL:0\t" + _fam("Bajie=2", "1.000000", "unique")
)
ONE_GFF = _tier_gff("Chr3", 94368, 94368, "+", "Bajie", "UNK", 0, 2, "Bajie=2",
                    "1.000000", "unique")  # fmt: skip
COPIES_BED = ("Chr3\t12817\t13000\tRetro1\t0\t+\n"
              "Chr3\t90000\t94366\tBajie\t0\t+\n")  # fmt: skip


def _bed(tmp_path: Path, text: str = COPIES_BED) -> Path:
    bed = tmp_path / "copies.bed"
    bed.write_text(text)
    return bed


def _assert_boundary_tiers(out: Path) -> None:
    # The table, raw and characTErized keep the one-sided site; .all, the
    # headline and high_conf drop it; the spanning site stays everywhere.
    assert _lines(out / f"{STEM}.txt") == [HOM_NONREF, ONE_NONREF]
    assert _lines(out / f"{STEM}.raw.txt") == [HOM_NONREF, ONE_NONREF]
    assert _lines(out / f"{STEM}.raw.gff") == [TIER_GFF[0], ONE_GFF]
    for tier in (".all", "", ".high_conf"):
        assert _lines(out / f"{STEM}{tier}.gff") == [TIER_GFF[0]]
    for tier in ("all", "high_conf"):
        assert _lines(out / f"{STEM}.{tier}.txt") == [HOM_NONREF]
    assert len(_lines(out / f"{STEM}.characTErized.txt")) == 3
    assert sorted(p.name for p in out.iterdir()) == sorted([*OUTPUTS, "timing.tsv"])


def test_ref_te_annotation_drops_one_sided_boundary_call_from_all(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    caplog.set_level("INFO")
    rc, out = _export(tmp_path, [HOM, ONE], "--ref-te-annotation",
                      str(_bed(tmp_path)))  # fmt: skip
    assert rc == 0
    _assert_boundary_tiers(out)
    assert ".all tier: 1 of 2 rows dropped" in caplog.text


def test_without_annotation_one_sided_boundary_call_stays_in_all(
    tmp_path: Path,
) -> None:
    rc, out = _export(tmp_path, [HOM, ONE])
    assert rc == 0
    for tier in ("raw", "all", "high_conf"):
        assert _lines(out / f"{STEM}.{tier}.txt") == [HOM_NONREF, ONE_NONREF]
    assert _lines(out / f"{STEM}.gff") == [TIER_GFF[0], ONE_GFF]


def test_ref_te_annotation_far_copy_keeps_call(tmp_path: Path) -> None:
    # The Bajie copy ends at 94360, 8 bp away: kept.
    bed = _bed(tmp_path, "Chr3\t90000\t94360\tBajie\t0\t+\n")
    rc, out = _export(tmp_path, [HOM, ONE], "--ref-te-annotation", str(bed))
    assert rc == 0
    assert _lines(out / f"{STEM}.all.txt") == [HOM_NONREF, ONE_NONREF]


def test_bed_hint_in_outdir_uses_a_temp_bed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The short-read loader reads any path matching repeatmasker|rm|.out as
    # RepeatMasker (it would find no copy in a BED). Test names stay free of
    # that hint: pytest puts them in tmp_path. An outdir under "farm"
    # makes the staging BED match, so the BED goes to a fresh temp dir,
    # which is removed afterwards.
    base = tmp_path / "tmpbase"
    base.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(base))
    bed = _bed(tmp_path)
    out = tmp_path / "farm" / "out"
    rc, out = _export(tmp_path, [HOM, ONE], "--ref-te-annotation", str(bed),
                      outdir=out)  # fmt: skip
    assert rc == 0
    _assert_boundary_tiers(out)
    assert list(base.iterdir()) == []


def test_bed_hint_in_outdir_and_temp_dir_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    base = tmp_path / "storm"
    base.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(base))
    out = tmp_path / "farm" / "out"
    rc, out = _export(tmp_path, [HOM, ONE], "--ref-te-annotation",
                      str(_bed(tmp_path)), outdir=out)  # fmt: skip
    assert rc == 1
    assert _timing(out)[0]["status"] == "ValueError"
    assert "would read the BED as RepeatMasker" in caplog.text
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]
    assert list(base.iterdir()) == []


def _satellite_gff(tmp_path: Path) -> Path:
    # A GFF3 named .txt (needs the format): one Satellite copy whose end
    # (1-based 94366) is 2 bp from the one-sided site.
    gff = tmp_path / "copies.txt"
    gff.write_text("Chr3\tRM\tr\t90001\t94366\t.\t+\t.\t"
                   "ID=c1;Name=X;Class=Satellite\n")  # fmt: skip
    return gff


def test_ref_te_annotation_family_map_format_and_non_te(tmp_path: Path) -> None:
    # RelocaTE2's existingTE comes from the whole RepeatMasker .out, so by
    # default every annotated row counts: the Satellite copy drops the
    # one-sided site from .all; with --te-only it is skipped and the site
    # stays. The family map is accepted.
    fmap = tmp_path / "map.tsv"
    fmap.write_text("X\tBajie\n")
    args = ["--ref-te-annotation", str(_satellite_gff(tmp_path)),
            "--ref-te-annotation-format", "gff3", "--family-map", str(fmap)]  # fmt: skip
    rc, out = _export(tmp_path, [HOM, ONE], *args)
    assert rc == 0
    assert _lines(out / f"{STEM}.all.txt") == [HOM_NONREF]
    second = tmp_path / "second"
    second.mkdir()
    rc, out = _export(second, [HOM, ONE], *args, "--te-only")
    assert rc == 0
    assert _lines(out / f"{STEM}.all.txt") == [HOM_NONREF, ONE_NONREF]


def test_include_non_te_is_not_an_lr_export_option(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    rc, _ = _export(tmp_path, [HOM], "--ref-te-annotation", str(_bed(tmp_path)),
                    "--include-non-te")  # fmt: skip
    assert rc == 1
    assert "unrecognized arguments: --include-non-te" in capsys.readouterr().err


def test_all_copies_filtered_all_equals_raw(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # --te-only skips the only copy: the BED is empty and .all equals .raw.
    caplog.set_level("INFO")
    rc, out = _export(tmp_path, [HOM, ONE], "--ref-te-annotation",
                      str(_satellite_gff(tmp_path)), "--ref-te-annotation-format",
                      "gff3", "--te-only")  # fmt: skip
    assert rc == 0
    for kind in ("txt", "gff"):
        assert (out / f"{STEM}.all.{kind}").read_bytes() == (
            out / f"{STEM}.raw.{kind}").read_bytes()  # fmt: skip
    assert _lines(out / f"{STEM}.all.txt") == [HOM_NONREF, ONE_NONREF]
    assert ".all tier: 0 of 2 rows dropped" in caplog.text
    assert sorted(p.name for p in out.iterdir()) == sorted([*OUTPUTS, "timing.tsv"])


@pytest.mark.parametrize("extra", [["--ref-te-annotation-format", "bed"],
                                   ["--family-map", "m.tsv"],
                                   ["--te-only"]])  # fmt: skip
def test_ref_te_options_need_annotation(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, extra: list[str]
) -> None:
    rc, out = _export(tmp_path, [HOM], *extra)
    assert rc == 1
    assert "need --ref-te-annotation" in caplog.text
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]


def test_missing_ref_te_annotation_is_an_error(tmp_path: Path) -> None:
    rc, out = _export(tmp_path, [HOM], "--ref-te-annotation",
                      str(tmp_path / "nope.bed"))  # fmt: skip
    assert rc == 1
    assert _timing(out)[0]["status"] == "FileNotFoundError"
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]


# --- --ref-absence -------------------------------------------------------------

ABSENCE_FILE = f"{TARGET}.{TE}.ref_absence.txt"
ABSENCE_HEADER = ("copy_id\tfamily\tname\tchromosome\tstart..end\tstrand\t"
                  "class\tallele_fraction\talt_reads\tref_reads")  # fmt: skip


def _absence(copy_id: str, chrom: str, start: int, end: int, genotype: str,
             alt: int = 10, ref: int = 0, af: float = 1.0) -> RefAbsence:  # fmt: skip
    if genotype == "unannotated_deletion":
        return RefAbsence(".", ".", ".", chrom, 0, 0, ".", start, end, alt, alt,
                          ref, af, 0.0, 1.0, genotype, 0.0, alt, 0)  # fmt: skip
    return RefAbsence(copy_id, "Gypsy1", f"{copy_id}_LTR", chrom, start, end, "-",
                      start + 1, end - 1, alt, alt, ref, af, 0.0, 1.0, genotype,
                      2.5, alt, 0)  # fmt: skip


ABSENCES = [
    _absence("c3", "Chr3", 9000, 9500, "homozygous"),
    _absence("c2", "Chr3", 5000, 7000, "heterozygous", alt=6, ref=6, af=0.5),
    _absence("c1", "Chr1", 100, 400, "homozygous", alt=8),
    _absence("c4", "Chr1", 50, 60, "somatic_loss", alt=1, ref=20, af=0.0476),
    _absence("c5", "Chr3", 20, 80, "other", alt=1, ref=1, af=0.5),
    _absence(".", "Chr3", 14000, 14500, "unannotated_deletion", alt=3),
]
# Copies 1-based inclusive (start + 1 .. end); AF to 4 decimals.
ABSENCE_CHR1 = ["c1\tGypsy1\tc1_LTR\tChr1\t101..400\t-\thomozygous\t1.0000\t8\t0"]
ABSENCE_CHR3 = [
    "c2\tGypsy1\tc2_LTR\tChr3\t5001..7000\t-\theterozygous\t0.5000\t6\t6",
    "c3\tGypsy1\tc3_LTR\tChr3\t9001..9500\t-\thomozygous\t1.0000\t10\t0",
]


def _absence_file(tmp_path: Path, reference_id: str = "ref") -> Path:
    path = tmp_path / f"{SAMPLE}.ref_absence.tsv.gz"
    write_ref_absences(path, ABSENCES, read_type=ReadType.HIFI,
                       reference_id=reference_id, annotation="rm.out",
                       annotation_sha256="0" * 64)  # fmt: skip
    return path


def test_ref_absence_golden_sorted_by_name(tmp_path: Path) -> None:
    rc, out = _export(tmp_path, [HOM], "--ref-absence", str(_absence_file(tmp_path)))
    assert rc == 0
    assert _lines(out / ABSENCE_FILE) == [ABSENCE_HEADER, *ABSENCE_CHR1, *ABSENCE_CHR3]
    assert sorted(p.name for p in out.iterdir()) == sorted(
        [*OUTPUTS, ABSENCE_FILE, "timing.tsv"])  # fmt: skip
    # The insertion files are unchanged.
    assert _lines(out / f"{STEM}.txt") == [HOM_NONREF]


def test_ref_absence_not_genotyped_unannotated_row_changes_nothing(
    tmp_path: Path) -> None:  # fmt: skip
    # L7: lr-absence writes unannotated rows with 0 alt/ref reads and AF
    # (not genotyped); export never writes unannotated rows, so the file is
    # the same as with the old genotyped row.
    rows = [*ABSENCES[:-1], dataclasses.replace(
        ABSENCES[-1], alt_reads=0, ref_reads=0, allele_fraction=0.0,
        af_low=0.0, af_high=0.0)]  # fmt: skip
    path = tmp_path / f"{SAMPLE}.ref_absence.tsv.gz"
    write_ref_absences(path, rows, read_type=ReadType.HIFI, reference_id="ref",
                       annotation="rm.out", annotation_sha256="0" * 64)  # fmt: skip
    rc, out = _export(tmp_path, [HOM], "--ref-absence", str(path))
    assert rc == 0
    assert _lines(out / ABSENCE_FILE) == [ABSENCE_HEADER, *ABSENCE_CHR1, *ABSENCE_CHR3]


def test_ref_absence_sorted_by_genome_order(tmp_path: Path) -> None:
    fa = tmp_path / "g.fa"
    fa.write_text(">Chr3\nACGT\n>Chr1\nACGT\n")
    rc, out = _export(tmp_path, [HOM], "--ref-absence", str(_absence_file(tmp_path)),
                      "--genome", str(fa))  # fmt: skip
    assert rc == 0
    assert _lines(out / ABSENCE_FILE) == [ABSENCE_HEADER, *ABSENCE_CHR3, *ABSENCE_CHR1]


def test_ref_absence_sequence_missing_from_genome_is_refused(tmp_path: Path) -> None:
    fa = tmp_path / "g.fa"
    fa.write_text(">Chr3\nACGT\n")
    rc, out = _export(tmp_path, [HOM], "--ref-absence", str(_absence_file(tmp_path)),
                      "--genome", str(fa))  # fmt: skip
    assert rc == 1
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]


def test_ref_absence_reference_id_mismatch_is_refused(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    path = _absence_file(tmp_path, reference_id="other")
    rc, out = _export(tmp_path, [HOM], "--ref-absence", str(path))
    assert rc == 1
    assert _timing(out)[0]["status"] == "ValueError"
    assert "'other'" in caplog.text and "'ref'" in caplog.text
    assert [p.name for p in out.iterdir()] == ["timing.tsv"]


def test_ref_absence_refuses_existing_output(tmp_path: Path) -> None:
    out = tmp_path / "out"
    out.mkdir()
    (out / ABSENCE_FILE).write_text("old")
    rc, _ = _export(tmp_path, [HOM], "--ref-absence", str(_absence_file(tmp_path)),
                    outdir=out)  # fmt: skip
    assert rc == 1
    assert (out / ABSENCE_FILE).read_text() == "old"
    assert sorted(p.name for p in out.iterdir()) == [ABSENCE_FILE, "timing.tsv"]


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
