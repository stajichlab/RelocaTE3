"""``run-all``/``run-batch --read-type``: long-read samples in one command (L6).

The option checks need no tools. The end-to-end runs align the synthetic
genome and reads of ``tests/longread_align_test.py`` (a 1 kb insert at
10 kb, three reads) with the real minimap2 and samtools and are skipped
without them.
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import pytest

from RelocaTE3 import cli
from RelocaTE3.cli import main
from RelocaTE3.longread.export import CHARACTERIZED_HEADER
from RelocaTE3.longread.model import ReadType
from RelocaTE3.samples import READ_TYPES, read_sample_sheet
from tests import longread_align_test
from tests.longread_align_test import HAVE_TOOLS, INS_AT

lr_synthetic = longread_align_test.synthetic
needs_tools = pytest.mark.skipif(not HAVE_TOOLS, reason="minimap2/samtools not on PATH")

LR_STAGES = ["lr-align", "lr-signatures", "lr-cluster", "lr-annotate", "lr-call",
             "lr-place", "lr-genotype", "lr-export"]  # fmt: skip


def _inputs(tmp_path: Path) -> dict[str, Path]:
    paths = {name: tmp_path / name for name in ("r.fq", "te.fa", "g.fa")}
    for p in paths.values():
        p.write_text("x\n")
    return paths


def _run_all(tmp_path: Path, *extra: str, reads: bool = True) -> int:
    p = _inputs(tmp_path)
    argv = ["run-all", "-T", str(p["te.fa"]), "-g", str(p["g.fa"]), "-n", "S",
            "-o", str(tmp_path / "out")]  # fmt: skip
    if reads:
        argv += ["-1", str(p["r.fq"])]
    return main([*argv, *extra])


# --- read types ----------------------------------------------------------------


def test_read_types_are_short_then_the_long_read_types() -> None:
    assert list(READ_TYPES) == ["short", *(rt.value for rt in ReadType)]


def test_read_type_defaults_to_short() -> None:
    args = cli.build_parser().parse_args(
        ["run-all", "-1", "r.fq", "-T", "te.fa", "-g", "g.fa", "-n", "S"]
    )
    assert args.read_type == "short"
    assert args.left == "r.fq"  # one FASTQ stays a string, as before
    batch = cli.build_parser().parse_args(
        ["run-batch", "--samples", "s.csv", "-T", "te.fa", "-g", "g.fa"]
    )
    assert batch.read_type == "short"


def test_bad_read_type_rejected(tmp_path: Path, capsys) -> None:
    assert _run_all(tmp_path, "--read-type", "illumina") == 1
    assert "invalid choice: 'illumina'" in capsys.readouterr().err


def test_every_run_all_option_is_classified() -> None:
    """Each run-all option is shared, short-read only or long-read only."""
    parser = argparse.ArgumentParser()
    cli._menu_run_all(parser)
    dests = {a.dest for a in parser._actions} - {"help", "version", "verbose"}
    shared, short, long_ = cli.SHARED_DESTS, cli.SHORT_ONLY_DESTS, cli.LONG_ONLY_DESTS
    assert not (shared & short) and not (shared & long_) and not (short & long_)
    assert dests == shared | short | long_


# --- options given with the wrong read type -----------------------------------


@pytest.mark.parametrize(("flags", "named"), [
    (["-2", "x.fq"], "-2/--right"),
    (["--te-aligner", "minimap2"], "--te-aligner"),
    (["--te-opts=-minIdentity=80"], "--te-opts"),
    (["--min-match", "12"], "--min-match"),
    (["--min-trimmed", "12"], "--min-trimmed"),
    (["--mismatch", "1"], "--mismatch"),
    (["--genome-aligner", "minimap2"], "--genome-aligner"),
    (["--genome-opts=-k 15"], "--genome-opts"),
    (["--tsd", "UKN"], "--tsd"),
    (["-s", "300"], "-s/--size"),
    (["--distance", "5"], "--distance"),
    (["--min-mapq", "1"], "--min-mapq"),
    (["--no-require-both-junctions"], "--require-both-junctions"),
    (["--genotype"], "--genotype"),
    (["--genotype-bam", "x.bam"], "--genotype-bam"),
    (["-x"], "-x/--excision"),
    (["--bcftools", "/opt/bcftools"], "--bcftools"),
])  # fmt: skip
def test_short_read_option_rejected_with_long_read_type(
    tmp_path: Path, caplog, flags: list[str], named: str
) -> None:
    assert _run_all(tmp_path, "--read-type", "hifi", *flags) == 1
    assert "short-read options" in caplog.text and named in caplog.text
    assert not (tmp_path / "out").exists()  # rejected before any work


def test_all_offending_short_read_options_are_listed(tmp_path: Path, caplog) -> None:
    assert _run_all(tmp_path, "--read-type", "ont", "--genotype", "--mismatch",
                    "1", "-2", "x.fq") == 1  # fmt: skip
    assert "-2/--right/--r2, --mismatch, --genotype" in caplog.text
    assert "--read-type ont" in caplog.text


@pytest.mark.parametrize(("flags", "named"), [
    (["--family-map", "f.tsv"], "--family-map"),
    (["--consensus-engine", "spoa"], "--consensus-engine"),
    (["--min-depth", "3"], "--min-depth"),
    (["--bam", "a.bam"], "--bam"),
])  # fmt: skip
def test_long_read_option_rejected_with_short(
    tmp_path: Path, caplog, flags: list[str], named: str
) -> None:
    assert _run_all(tmp_path, *flags) == 1
    assert "long-read options" in caplog.text and named in caplog.text
    assert "--read-type short" in caplog.text
    assert not (tmp_path / "out").exists()


def test_short_needs_left(tmp_path: Path, caplog) -> None:
    assert _run_all(tmp_path, reads=False) == 1
    assert "-1/--left is required" in caplog.text


def test_short_takes_one_left_fastq(tmp_path: Path, caplog) -> None:
    assert _run_all(tmp_path, "-1", "a.fq", "b.fq") == 1
    assert "one -1/--left FASTQ" in caplog.text


def test_long_needs_reads_or_bam(tmp_path: Path, caplog) -> None:
    assert _run_all(tmp_path, "--read-type", "hifi", reads=False) == 1
    assert "give -1/--left FASTQ(s) or --bam" in caplog.text


def test_long_refuses_reads_and_bam(tmp_path: Path, caplog) -> None:
    assert _run_all(tmp_path, "--read-type", "hifi", "--bam", "a.bam") == 1
    assert "not both" in caplog.text


def test_family_map_needs_repeatmasker(tmp_path: Path, caplog) -> None:
    assert _run_all(tmp_path, "--read-type", "hifi", "--family-map", "f.tsv") == 1
    assert "--family-map needs --repeatmasker" in caplog.text


def test_long_read_run_does_not_call_the_short_read_steps(
    tmp_path: Path, monkeypatch
) -> None:
    seen = []
    monkeypatch.setattr(cli, "cmd_index_genome", lambda a: seen.append("index") or 0)
    monkeypatch.setattr(
        "RelocaTE3.longread.run.run_long_read_sample",
        lambda a: seen.append(("lr", a.read_type, a.reads)) or 0,
    )
    assert _run_all(tmp_path, "--read-type", "clr", "-1", "a.fq", "b.fq") == 0
    assert seen == [("lr", "clr", ["a.fq", "b.fq"])]


# --- end to end (synthetic insert) --------------------------------------------


def _lib(fq: Path, tmp_path: Path) -> Path:
    reads = fq.read_text().split("\n")
    fwd = reads[reads.index("@fwd") + 1]
    lib = tmp_path / "lib.fa"
    lib.write_text(f">synTE test insert\n{fwd[3_500:4_500]}\n")
    return lib


def _char_rows(results: Path) -> list[list[str]]:
    text = (results / "ALL.repeat.all_nonref_insert.characTErized.txt").read_text()
    return [line.split("\t") for line in text.splitlines()[1:]]


@needs_tools
def test_run_all_hifi_end_to_end_then_rerun_skips(
    lr_synthetic: tuple[Path, Path], tmp_path: Path, caplog
) -> None:
    caplog.set_level("INFO")
    fa, fq = lr_synthetic
    lib = _lib(fq, tmp_path)
    out = tmp_path / "out"
    argv = ["run-all", "--read-type", "hifi", "-1", str(fq), "-T", str(lib),
            "-g", str(fa), "-n", "S", "-o", str(out), "--consensus-engine",
            "spoa", "--min-depth", "3"]  # fmt: skip
    assert main(argv) == 0
    lr = out / "longread"
    for name in ("S.lr.bam", "S.lr.meta.tsv", "S.signatures.tsv.gz",
                 "S.clusters.tsv.gz", "S.te_hits.tsv.gz", "S.calls.tsv.gz",
                 "S.sites.tsv.gz", "S.te_insertions.fa", "S.genotypes.tsv.gz"):  # fmt: skip
        assert (lr / name).is_file(), name
    assert not (lr / "S.ref_absence.tsv.gz").exists()  # no annotation given
    results = out / "results"
    rows = _char_rows(results)
    assert len(rows) == 1
    assert rows[0][:8] == ["S", "synTE", "UNK", f"chr1:{INS_AT}..{INS_AT}",
                           rows[0][4], "3", "0", "homozygous"]  # fmt: skip
    for name in ("all_nonref_insert.txt", "all_nonref_insert.gff",
                 "all_nonref_insert.high_conf.gff"):  # fmt: skip
        assert (results / f"ALL.repeat.{name}").is_file(), name
    for stage in LR_STAGES:
        assert f"run-all: {stage}" in caplog.text

    caplog.clear()
    stamps = {p: p.stat().st_mtime_ns for p in out.rglob("*") if p.is_file()}
    assert main(argv) == 0
    for stage in LR_STAGES:
        assert f"run-all: {stage} skipped (output exists:" in caplog.text, stage
    assert {p: p.stat().st_mtime_ns for p in out.rglob("*") if p.is_file()} == stamps


@needs_tools
def test_run_all_long_read_with_annotation_runs_absence(
    lr_synthetic: tuple[Path, Path], tmp_path: Path, caplog
) -> None:
    caplog.set_level("INFO")
    fa, fq = lr_synthetic
    lib = _lib(fq, tmp_path)
    bed = tmp_path / "copies.bed"
    bed.write_text("chr1\t2000\t2300\tsynTE\t0\t+\n")
    out = tmp_path / "out"
    assert main(["run-all", "--read-type", "ont-hq", "-1", str(fq), "-T", str(lib),
                 "-g", str(fa), "-n", "S", "-o", str(out), "--consensus-engine",
                 "spoa", "--repeatmasker", str(bed), "--te-name", "mPing"]) == 0  # fmt: skip
    absence = out / "longread" / "S.ref_absence.tsv.gz"
    assert absence.is_file()
    with gzip.open(out / "longread" / "S.sites.tsv.gz", "rt") as fh:
        assert any(line.startswith("#") and "ref_te_annotation" in line for line in fh)
    results = out / "results"
    assert (results / "ALL.mPing.ref_absence.txt").is_file()
    assert (results / "ALL.mPing.all_nonref_insert.characTErized.txt").is_file()
    assert "run-all: lr-absence" in caplog.text


# --- run-batch -------------------------------------------------------------------


def test_sheet_read_type_column(tmp_path: Path) -> None:
    fq = tmp_path / "a.fq"
    fq.write_text("@r\nA\n+\nI\n")
    sheet = tmp_path / "s.csv"
    sheet.write_text(f"sample_id,r1_fq,read_type\nA,{fq},hifi\nB,{fq},\n")
    a, b = read_sample_sheet(sheet)
    assert (a.read_type, b.read_type) == ("hifi", None)
    old = tmp_path / "old.csv"
    old.write_text(f"sample_id,r1_fq\nA,{fq}\n")
    assert read_sample_sheet(old)[0].read_type is None
    bad = tmp_path / "bad.csv"
    bad.write_text(f"sample_id,r1_fq,read_type\nA,{fq},illumina\n")
    with pytest.raises(ValueError, match="read_type 'illumina'"):
        read_sample_sheet(bad)


def _batch(tmp_path: Path, rows: list[tuple[str, str]], *extra: str) -> int:
    fq = tmp_path / "a.fq"
    fq.write_text("@r\nA\n+\nI\n")
    sheet = tmp_path / "s.csv"
    sheet.write_text("sample_id,r1_fq,read_type\n"
                     + "".join(f"{n},{fq},{rt}\n" for n, rt in rows))  # fmt: skip
    return main(["run-batch", "--samples", str(sheet), "-T", "te.fa", "-g", "g.fa",
                 "-o", str(tmp_path / "out"), *extra])  # fmt: skip


def test_run_batch_passes_each_rows_read_type(tmp_path: Path, monkeypatch) -> None:
    seen = []
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: seen.append(a) or 0)
    assert _batch(tmp_path, [("L", "ont"), ("S", ""), ("D", "")], "--read-type",
                  "short", "--genotype", "--mismatch", "1", "--min-depth", "3",
                  "--consensus-engine", "spoa") == 0  # fmt: skip
    by = {a.name: a for a in seen}
    assert by["L"].read_type == "ont" and by["S"].read_type == "short"
    # the global flags reach only the rows of their read type
    assert (by["L"].genotype, by["L"].mismatch_allowance) == (False, 2)
    assert (by["L"].min_depth, by["L"].consensus_engine) == (3, "spoa")
    assert by["L"].reads == [str(tmp_path / "a.fq")]
    assert (by["S"].genotype, by["S"].mismatch_allowance) == (True, 1)
    assert (by["S"].min_depth, by["S"].consensus_engine) == (None, "auto")


def test_run_batch_read_type_is_the_default_for_rows_without_one(
    tmp_path: Path, monkeypatch
) -> None:
    seen = []
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: seen.append(a) or 0)
    assert _batch(tmp_path, [("A", ""), ("B", "short")], "--read-type", "hifi") == 0
    assert [a.read_type for a in seen] == ["hifi", "short"]


def test_run_batch_rejects_options_no_row_can_use(tmp_path: Path, caplog,
                                                   monkeypatch) -> None:  # fmt: skip
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: pytest.fail("ran"))
    assert _batch(tmp_path, [("L", "hifi")], "--genotype") == 1
    assert "short-read options" in caplog.text and "--genotype" in caplog.text
    caplog.clear()
    assert _batch(tmp_path, [("S", "")], "--family-map", "f.tsv") == 1
    assert "long-read options" in caplog.text and "--family-map" in caplog.text


def test_run_batch_long_row_is_done_only_with_its_characterized_table(
    tmp_path: Path, monkeypatch
) -> None:
    seen = []
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: seen.append(a.name) or 0)
    results = tmp_path / "out" / "L" / "results"
    results.mkdir(parents=True)
    (results / "ALL.repeat.all_nonref_insert.txt").write_text("x\n")
    assert _batch(tmp_path, [("L", "hifi")]) == 0
    assert seen == ["L"]
    (results / "ALL.repeat.all_nonref_insert.characTErized.txt").write_text(
        CHARACTERIZED_HEADER + "\n"
    )
    seen.clear()
    assert _batch(tmp_path, [("L", "hifi")]) == 0
    assert seen == []


@needs_tools
def test_run_batch_one_long_read_row_end_to_end(
    lr_synthetic: tuple[Path, Path], tmp_path: Path
) -> None:
    fa, fq = lr_synthetic
    lib = _lib(fq, tmp_path)
    sheet = tmp_path / "s.csv"
    sheet.write_text(f"sample_id,r1_fq,read_type\nS,{fq},hifi\n")
    out = tmp_path / "out"
    assert main(["run-batch", "--samples", str(sheet), "-T", str(lib), "-g",
                 str(fa), "-o", str(out), "--consensus-engine", "spoa",
                 "--min-depth", "3"]) == 0  # fmt: skip
    rows = _char_rows(out / "S" / "results")
    assert len(rows) == 1 and rows[0][7] == "homozygous"
    assert (out / "S" / "longread" / "S.genotypes.tsv.gz").is_file()
    # long-read samples are always genotyped, so the batch writes the cohort
    assert (out / "cohort").is_dir() and any((out / "cohort").iterdir())
