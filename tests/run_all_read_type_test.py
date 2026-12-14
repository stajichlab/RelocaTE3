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


def test_repeatmasker_help_names_the_long_read_formats() -> None:
    """For long reads --repeatmasker also takes GFF3 or BED (lr-place/export/absence)."""
    for sub in ("run-all", "run-batch"):
        parser = cli.build_parser()
        action = next(
            a
            for a in parser._subparsers._group_actions[0].choices[sub]._actions
            if "--repeatmasker" in a.option_strings
        )
        assert "GFF3" in action.help and "BED" in action.help, sub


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
    (["--shared-read-window", "1000"], "--shared-read-window"),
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
    monkeypatch.setattr(cli, "_batch_cohort", lambda *a: None)
    markers = _all_markers(tmp_path)
    characterized = markers[-1]
    assert characterized.name == "ALL.repeat.all_nonref_insert.characTErized.txt"
    characterized.unlink()
    assert _batch(tmp_path, [("L", "hifi")]) == 0
    assert seen == ["L"]
    _all_markers(tmp_path)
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


# --- review fixes: up-front long-read checks -----------------------------------


@pytest.mark.parametrize("depth", ["0", "-2"])
def test_long_min_depth_below_one_rejected(tmp_path: Path, caplog, depth: str) -> None:
    assert _run_all(tmp_path, "--read-type", "hifi", f"--min-depth={depth}") == 1
    assert "--min-depth must be at least 1" in caplog.text
    assert not (tmp_path / "out").exists()


def test_long_shared_read_window_below_zero_rejected(tmp_path: Path, caplog) -> None:
    assert _run_all(tmp_path, "--read-type", "hifi", "--shared-read-window=-1") == 1
    assert "--shared-read-window must be at least 0" in caplog.text
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize(("extra", "value"), [
    ([], "500000"), (["--shared-read-window", "0"], "0"),
    (["--shared-read-window", "1000"], "1000"),
])  # fmt: skip
def test_run_all_passes_shared_read_window_to_lr_call(
    tmp_path: Path, extra: list[str], value: str
) -> None:
    from RelocaTE3.longread.run import plan_stages

    args = cli.build_parser().parse_args(
        ["run-all", "--read-type", "hifi", "-1", "r.fq", "-T", "te.fa", "-g",
         "g.fa", "-n", "S", "-o", str(tmp_path / "out"), *extra])  # fmt: skip
    (call,) = [s for s in plan_stages(args) if s.label == "lr-call"]
    i = call.argv.index("--shared-read-window")
    assert call.argv[i + 1] == value


def test_long_family_map_must_exist(tmp_path: Path, caplog) -> None:
    rm = tmp_path / "rm.bed"
    rm.write_text("chr1\t1\t2\tx\t0\t+\n")
    assert _run_all(tmp_path, "--read-type", "hifi", "--repeatmasker", str(rm),
                    "--family-map", str(tmp_path / "nope.tsv")) == 1  # fmt: skip
    assert "--family-map" in caplog.text and "nope.tsv" in caplog.text
    assert not (tmp_path / "out").exists()


def test_long_bam_must_exist(tmp_path: Path, caplog) -> None:
    assert _run_all(tmp_path, "--read-type", "hifi", "--bam",
                    str(tmp_path / "nope.bam"), reads=False) == 1  # fmt: skip
    assert "--bam" in caplog.text and "nope.bam" in caplog.text
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize(("name", "index"), [("a.bam", "a.bam.bai"),
                                             ("a.cram", "a.cram.crai")])  # fmt: skip
def test_long_bam_needs_an_index(tmp_path: Path, caplog, monkeypatch, name: str,
                                 index: str) -> None:  # fmt: skip
    bam = tmp_path / name
    bam.write_text("x")
    assert _run_all(tmp_path, "--read-type", "hifi", "--bam", str(bam),
                    reads=False) == 1  # fmt: skip
    assert "has no index" in caplog.text
    assert not (tmp_path / "out").exists()
    (tmp_path / index).write_text("x")
    caplog.clear()
    seen = []
    monkeypatch.setattr("RelocaTE3.longread.run.run_long_read_sample",
                        lambda a: seen.append(a.bam) or 0)  # fmt: skip
    assert _run_all(tmp_path, "--read-type", "hifi", "--bam", str(bam),
                    reads=False) == 0  # fmt: skip
    assert seen == [str(bam)]


def test_long_bam_that_is_the_stage_output_refused(tmp_path: Path, caplog) -> None:
    lrdir = tmp_path / "out" / "longread"
    lrdir.mkdir(parents=True)
    bam = lrdir / "S.lr.bam"
    bam.write_text("x")
    Path(f"{bam}.bai").write_text("x")
    assert _run_all(tmp_path, "--read-type", "hifi", "--bam", str(bam),
                    reads=False) == 1  # fmt: skip
    assert "is lr-align's own output" in caplog.text
    assert bam.read_text() == "x"


def _plan(tmp_path: Path, *extra: str):
    from RelocaTE3.longread import run as lr_run

    args = cli.build_parser().parse_args(
        [
            "run-all",
            "--read-type",
            "hifi",
            "-T",
            "te.fa",
            "-g",
            "g.fa",
            "-n",
            "S",
            "-o",
            str(tmp_path / "out"),
            *extra,
        ]  # fmt: skip
    )
    return {st.label: st for st in lr_run.plan_stages(args)}


@pytest.mark.parametrize(("bam", "aln"), [("x.bam", "S.lr.bam"),
                                          ("x.CRAM", "S.lr.cram")])  # fmt: skip
def test_lr_align_marker_is_the_sidecar(tmp_path: Path, bam: str, aln: str) -> None:
    stages = _plan(tmp_path, "--bam", bam)
    align = stages["lr-align"]
    lrdir = tmp_path / "out" / "longread"
    assert align.marker == lrdir / "S.lr.meta.tsv"
    assert lrdir / aln in align.outputs
    assert align.marker in align.outputs
    assert Path(f"{lrdir / aln}.crai") in align.outputs  # either index kind
    # the later stages read the alignment, not the sidecar
    assert str(lrdir / aln) in stages["lr-signatures"].argv


def test_every_stage_lists_its_outputs_and_partials(tmp_path: Path) -> None:
    rm = tmp_path / "rm.bed"
    stages = _plan(tmp_path, "-1", "r.fq", "--repeatmasker", str(rm))
    lrdir, res = tmp_path / "out" / "longread", tmp_path / "out" / "results"
    names = {label: {p.relative_to(tmp_path / "out").as_posix() for p in st.outputs}
             for label, st in stages.items()}  # fmt: skip
    assert names["lr-align"] >= {"longread/S.lr.bam", "longread/S.lr.bam.bai",
                                 "longread/S.lr.meta.tsv",
                                 "longread/S.lr.meta.tsv.partial",
                                 "longread/S.lr.partial.bam",
                                 "longread/S.lr.partial.bam.bai"}  # fmt: skip
    assert names["lr-place"] == {
        "longread/S.te_insertions.fa", "longread/S.te_insertions.fa.partial",
        "longread/S.sites.tsv.gz", "longread/S.sites.tsv.gz.partial"}  # fmt: skip
    for label, table in (("lr-signatures", "signatures"), ("lr-cluster", "clusters"),
                         ("lr-annotate", "te_hits"), ("lr-call", "calls"),
                         ("lr-genotype", "genotypes"),
                         ("lr-absence", "ref_absence")):  # fmt: skip
        assert names[label] == {f"longread/S.{table}.tsv.gz",
                                f"longread/S.{table}.tsv.gz.partial"}, label  # fmt: skip
    export = names["lr-export"]
    assert "results/ALL.repeat.ref_absence.txt" in export
    assert "results/.ALL.repeat.lr-export.partial" in export
    assert "results/ALL.repeat.all_nonref_insert.characTErized.txt.partial" in export
    assert stages["lr-export"].marker == (
        res / "ALL.repeat.all_nonref_insert.characTErized.txt"
    )
    assert all(st.marker in st.outputs for st in stages.values())
    assert stages["lr-place"].marker == lrdir / "S.sites.tsv.gz"


# --- review fixes: rerun cascade (synthetic insert) ---------------------------


def _first_run(lr_synthetic, tmp_path: Path, *extra: str) -> tuple[list[str], Path]:
    fa, fq = lr_synthetic
    lib = _lib(fq, tmp_path)
    out = tmp_path / "out"
    argv = ["run-all", "--read-type", "hifi", "-T", str(lib), "-g", str(fa), "-n",
            "S", "-o", str(out), "--consensus-engine", "spoa", "--min-depth", "3",
            *(extra or ("-1", str(fq)))]  # fmt: skip
    assert main(argv) == 0
    return argv, out


def _stage_lines(caplog) -> dict[str, str]:
    """``stage -> 'ran'|'skipped'`` from the run-all log records."""
    seen = {}
    for rec in caplog.records:
        msg = rec.getMessage()
        for s in [*LR_STAGES, "lr-absence"]:
            if msg == f"run-all: {s}":
                seen[s] = "ran"
            elif msg.startswith(f"run-all: {s} skipped"):
                seen[s] = "skipped"
    return seen


@needs_tools
def test_rerun_after_deleting_genotypes_redoes_genotype_and_export(
    lr_synthetic: tuple[Path, Path], tmp_path: Path, caplog
) -> None:
    caplog.set_level("INFO")
    argv, out = _first_run(lr_synthetic, tmp_path)
    char = out / "results" / "ALL.repeat.all_nonref_insert.characTErized.txt"
    old = char.stat().st_mtime_ns
    (out / "longread" / "S.genotypes.tsv.gz").unlink()
    caplog.clear()
    assert main(argv) == 0
    stages = _stage_lines(caplog)
    assert stages["lr-place"] == "skipped"
    assert stages["lr-genotype"] == "ran" and stages["lr-export"] == "ran"
    assert char.stat().st_mtime_ns > old  # fresh, not the stale export
    assert f"removing {char}" in caplog.text
    assert len(_char_rows(out / "results")) == 1


@needs_tools
def test_rerun_after_deleting_sites_does_not_refuse(
    lr_synthetic: tuple[Path, Path], tmp_path: Path, caplog
) -> None:
    caplog.set_level("INFO")
    argv, out = _first_run(lr_synthetic, tmp_path)
    lrdir = out / "longread"
    (lrdir / "S.sites.tsv.gz").unlink()
    leftover = lrdir / "S.sites.tsv.gz.partial"
    leftover.write_text("crashed run\n")  # a killed lr-place leaves this
    caplog.clear()
    assert main(argv) == 0
    assert "refusing to overwrite" not in caplog.text
    assert f"removing {lrdir / 'S.te_insertions.fa'}" in caplog.text
    assert f"removing {leftover}" in caplog.text and not leftover.exists()
    stages = _stage_lines(caplog)
    assert stages["lr-call"] == "skipped"
    assert all(stages[s] == "ran" for s in ("lr-place", "lr-genotype", "lr-export"))
    assert (lrdir / "S.sites.tsv.gz").is_file()


@needs_tools
def test_earlier_marker_newer_reruns_later_stages(
    lr_synthetic: tuple[Path, Path], tmp_path: Path, caplog
) -> None:
    import os
    import time

    caplog.set_level("INFO")
    argv, out = _first_run(lr_synthetic, tmp_path)
    past = time.time() - 1000
    for p in out.rglob("*"):
        os.utime(p, (past, past), follow_symlinks=False)
    calls = out / "longread" / "S.calls.tsv.gz"
    calls.touch()  # newer than lr-place's sites.tsv.gz
    caplog.clear()
    assert main(argv) == 0
    stages = _stage_lines(caplog)
    assert stages["lr-call"] == "skipped"
    assert all(stages[s] == "ran" for s in ("lr-place", "lr-genotype", "lr-export"))
    assert "older than" in caplog.text
    caplog.clear()
    assert main(argv) == 0
    assert set(_stage_lines(caplog).values()) == {"skipped"}


@needs_tools
def test_bam_without_sidecar_reruns_lr_align(
    lr_synthetic: tuple[Path, Path], tmp_path: Path, caplog
) -> None:
    caplog.set_level("INFO")
    argv, out = _first_run(lr_synthetic, tmp_path)
    lrdir = out / "longread"
    (lrdir / "S.lr.meta.tsv").unlink()  # an lr-align killed before the sidecar
    caplog.clear()
    assert main(argv) == 0
    stages = _stage_lines(caplog)
    assert all(v == "ran" for v in stages.values()) and len(stages) == len(LR_STAGES)
    assert f"removing {lrdir / 'S.lr.bam'}" in caplog.text
    assert (lrdir / "S.lr.meta.tsv").is_file()


@needs_tools
def test_run_all_bam_end_to_end(
    lr_synthetic: tuple[Path, Path], tmp_path: Path, caplog
) -> None:
    from RelocaTE3.longread.align import align_reads

    caplog.set_level("INFO")
    fa, fq = lr_synthetic
    user = tmp_path / "user"
    user.mkdir()
    bam = align_reads(fa, [fq], ReadType.HIFI, user / "reads.bam", 1)
    argv, out = _first_run(lr_synthetic, tmp_path, "--bam", str(bam))
    lrdir = out / "longread"
    assert (lrdir / "S.lr.bam").is_symlink()
    assert (lrdir / "S.lr.bam").resolve() == bam.resolve()
    assert (lrdir / "S.lr.meta.tsv").is_file()
    rows = _char_rows(out / "results")
    assert len(rows) == 1 and rows[0][7] == "homozygous"
    caplog.clear()
    assert main(argv) == 0
    assert set(_stage_lines(caplog).values()) == {"skipped"}
    # link without its sidecar: relinked, the user's BAM untouched
    (lrdir / "S.lr.meta.tsv").unlink()
    caplog.clear()
    assert main(argv) == 0
    assert _stage_lines(caplog)["lr-align"] == "ran"
    assert bam.is_file() and (lrdir / "S.lr.bam").resolve() == bam.resolve()


# --- review fixes: run-batch --------------------------------------------------


def test_run_batch_fq_dir_refused_with_long_read_type(tmp_path: Path, caplog,
                                                      monkeypatch) -> None:  # fmt: skip
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: pytest.fail("ran"))
    fq_dir = tmp_path / "fq"
    fq_dir.mkdir()
    (fq_dir / "A_R1.fq").write_text("@r\nA\n+\nI\n")
    (fq_dir / "A_R2.fq").write_text("@r\nA\n+\nI\n")
    assert main(["run-batch", "--fq-dir", str(fq_dir), "--read-type", "ont", "-T",
                 "te.fa", "-g", "g.fa", "-o", str(tmp_path / "out")]) == 1  # fmt: skip
    assert "--fq-dir finds paired short reads; use --samples" in caplog.text
    assert not (tmp_path / "out").exists()


def test_sheet_long_read_row_with_r2_rejected(tmp_path: Path) -> None:
    fq = tmp_path / "a.fq"
    fq.write_text("@r\nA\n+\nI\n")
    sheet = tmp_path / "s.csv"
    sheet.write_text(f"sample_id,r1_fq,r2_fq,read_type\nA,{fq},,ont\n"
                     f"B,{fq},{fq},hifi\n")  # fmt: skip
    with pytest.raises(ValueError, match=r"sample 'B'.*r2_fq.*hifi"):
        read_sample_sheet(sheet)


def test_run_batch_default_long_read_row_with_r2_rejected(
    tmp_path: Path, caplog, monkeypatch
) -> None:
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: pytest.fail("ran"))
    fq = tmp_path / "a.fq"
    fq.write_text("@r\nA\n+\nI\n")
    sheet = tmp_path / "s.csv"
    sheet.write_text(f"sample_id,r1_fq,r2_fq,read_type\nA,{fq},{fq},\n")
    assert main(["run-batch", "--samples", str(sheet), "--read-type", "clr", "-T",
                 "te.fa", "-g", "g.fa", "-o", str(tmp_path / "out")]) == 1  # fmt: skip
    assert "sample 'A'" in caplog.text and "r2_fq" in caplog.text
    assert not (tmp_path / "out").exists()


def test_run_batch_error_names_the_rows_read_types(tmp_path: Path, caplog,
                                                   monkeypatch) -> None:  # fmt: skip
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: pytest.fail("ran"))
    assert _batch(tmp_path, [("L", "hifi"), ("M", "ont")], "--genotype") == 1
    assert "short-read options are not used with read types hifi, ont" in caplog.text
    assert "long-read" not in caplog.text


def test_run_batch_long_min_depth_checked_before_any_sample(
    tmp_path: Path, caplog, monkeypatch
) -> None:
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: pytest.fail("ran"))
    assert _batch(tmp_path, [("S", ""), ("L", "hifi")], "--min-depth", "0") == 1
    assert "--min-depth must be at least 1" in caplog.text


def _fake_run_all(seen: list):
    def run(a):
        seen.append((a.name, a.read_type, a.genotype))
        results = Path(a.outdir) / "results"
        results.mkdir(parents=True, exist_ok=True)
        (results / "ALL.repeat.all_nonref_insert.txt").write_text("x\n")
        (results / "ALL.repeat.all_nonref_insert.characTErized.txt").write_text(
            CHARACTERIZED_HEADER + "\n"
        )
        return 0

    return run


def test_mixed_batch_with_genotype_cohort_has_every_sample(
    tmp_path: Path, monkeypatch
) -> None:
    seen, cohort = [], []
    monkeypatch.setattr(cli, "cmd_run_all", _fake_run_all(seen))
    monkeypatch.setattr(cli, "_batch_cohort",
                        lambda a, r, names, g: cohort.append((names, g)))  # fmt: skip
    assert _batch(tmp_path, [("L", "hifi"), ("S", "")], "--genotype") == 0
    assert sorted(seen) == [("L", "hifi", False), ("S", "short", True)]
    assert cohort == [(["L", "S"], True)]


def test_mixed_batch_without_genotype_logs_short_rows_left_out(
    tmp_path: Path, caplog, monkeypatch
) -> None:
    caplog.set_level("INFO")
    seen, cohort = [], []
    monkeypatch.setattr(cli, "cmd_run_all", _fake_run_all(seen))
    monkeypatch.setattr(cli, "_batch_cohort",
                        lambda a, r, names, g: cohort.append((names, g)))  # fmt: skip
    assert _batch(tmp_path, [("L", "hifi"), ("S", ""), ("T", "")]) == 0
    assert cohort == [(["L"], True)]
    assert "cohort: 2 short-read samples not genotyped, left out" in caplog.text


def test_run_batch_jobs_2_with_long_rows(tmp_path: Path, monkeypatch) -> None:
    seen = []
    monkeypatch.setattr(cli, "cmd_run_all", _fake_run_all(seen))
    monkeypatch.setattr(cli, "_batch_cohort", lambda *a: None)
    assert _batch(tmp_path, [("A", "hifi"), ("B", "ont"), ("C", "")],
                  "--jobs", "2") == 0  # fmt: skip
    assert sorted(seen) == [("A", "hifi", False), ("B", "ont", False),
                            ("C", "short", False)]  # fmt: skip


# --- final-review fixes: mixed outdir, --force, done check ----------------------


@pytest.mark.parametrize("short_file", ["results/ALL.repeat.all_nonref_insert.txt",
                                        "flanking/S.te_repeat.flankingReads.fq"])  # fmt: skip
def test_long_read_run_refuses_an_outdir_with_short_read_results(
    tmp_path: Path, caplog, monkeypatch, short_file: str
) -> None:
    monkeypatch.setattr("RelocaTE3.longread.run.run_stages",
                        lambda *a: pytest.fail("ran"))  # fmt: skip
    path = tmp_path / "out" / short_file
    path.parent.mkdir(parents=True)
    path.write_text("short-read call\n")
    assert _run_all(tmp_path, "--read-type", "hifi") == 1
    assert "short-read results" in caplog.text
    assert "one --outdir per read type" in caplog.text
    assert path.read_text() == "short-read call\n"


def test_long_read_rerun_with_its_own_stage_outputs_is_not_refused(
    tmp_path: Path, monkeypatch
) -> None:
    ran = []
    monkeypatch.setattr("RelocaTE3.longread.run.run_stages",
                        lambda stages, verbose, force=False: ran.append(len(stages)))  # fmt: skip
    out = tmp_path / "out"
    (out / "results").mkdir(parents=True)
    (out / "results" / "ALL.repeat.all_nonref_insert.txt").write_text("x\n")
    (out / "longread").mkdir()
    (out / "longread" / "S.signatures.tsv.gz").write_text("x")  # sidecar lost
    assert _run_all(tmp_path, "--read-type", "hifi") == 0
    assert ran


def _stub_stages(tmp_path: Path, log: list[str]) -> list:
    from RelocaTE3.longread import run as lr_run

    def handler(label: str, marker: Path):
        def run(_args):
            log.append(label)
            marker.parent.mkdir(parents=True, exist_ok=True)
            marker.write_text(label)
            return 0

        return run

    stages = []
    for label in ("lr-align", "lr-signatures", "lr-export"):
        marker = tmp_path / f"{label}.done"
        stages.append(lr_run.Stage(label, marker, (marker,), lambda p: p,
                                   handler(label, marker), []))  # fmt: skip
    return stages


def test_run_stages_force_reruns_every_stage(tmp_path: Path, caplog) -> None:
    from RelocaTE3.longread import run as lr_run

    caplog.set_level("INFO")
    log: list[str] = []
    stages = _stub_stages(tmp_path, log)
    lr_run.run_stages(stages, False)
    assert log == ["lr-align", "lr-signatures", "lr-export"]
    log.clear()
    lr_run.run_stages(stages, False)
    assert log == []  # all done
    lr_run.run_stages(stages, False, force=True)
    assert log == ["lr-align", "lr-signatures", "lr-export"]
    assert f"removing {stages[0].marker}" in caplog.text


def test_run_batch_force_reaches_long_read_rows(tmp_path: Path, monkeypatch) -> None:
    forced = []
    monkeypatch.setattr("RelocaTE3.longread.run.run_stages",
                        lambda stages, verbose, force=False: forced.append(force))  # fmt: skip
    monkeypatch.setattr(cli, "_batch_cohort", lambda *a: None)
    assert _batch(tmp_path, [("L", "hifi")], "--force") == 0
    assert _batch(tmp_path, [("L", "hifi")]) == 0
    assert forced == [True, False]


def _all_markers(tmp_path: Path, name: str = "L") -> list[Path]:
    """Write every long-read stage marker of a run-batch row, oldest first."""
    import os

    from RelocaTE3.longread import run as lr_run

    args = cli.build_parser().parse_args(
        ["run-all", "--read-type", "hifi", "-1", str(tmp_path / "a.fq"), "-T",
         "te.fa", "-g", "g.fa", "-n", name, "-o", str(tmp_path / "out" / name)]
    )  # fmt: skip
    markers = [st.marker for st in lr_run.plan_stages(args)]
    for i, m in enumerate(markers):
        m.parent.mkdir(parents=True, exist_ok=True)
        m.write_text("")  # zero calls: lr-export's tables may be empty
        os.utime(m, ns=(10**18 + i * 10**9, 10**18 + i * 10**9))
    return markers


def test_run_batch_long_row_done_needs_the_long_read_marker(
    tmp_path: Path, monkeypatch
) -> None:
    seen = []
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: seen.append(a.name) or 0)
    monkeypatch.setattr(cli, "_batch_cohort", lambda *a: None)
    # stale short-read results from an earlier short run of the same sample
    results = tmp_path / "out" / "L" / "results"
    results.mkdir(parents=True)
    (results / "ALL.repeat.all_nonref_insert.txt").write_text("x\n")
    (results / "ALL.repeat.all_nonref_insert.characTErized.txt").write_text(
        CHARACTERIZED_HEADER + "\n"
    )
    assert _batch(tmp_path, [("L", "hifi")]) == 0
    assert seen == ["L"]


def test_run_batch_long_row_with_zero_calls_is_done(
    tmp_path: Path, monkeypatch
) -> None:
    seen = []
    monkeypatch.setattr(cli, "cmd_run_all", lambda a: seen.append(a.name) or 0)
    monkeypatch.setattr(cli, "_batch_cohort", lambda *a: None)
    markers = _all_markers(tmp_path)
    results = tmp_path / "out" / "L" / "results"
    (results / "ALL.repeat.all_nonref_insert.txt").write_text("")  # no calls
    assert _batch(tmp_path, [("L", "hifi")]) == 0
    assert seen == []
    markers[3].touch()  # lr-annotate newer than lr-call: not done
    assert _batch(tmp_path, [("L", "hifi")]) == 0
    assert seen == ["L"]
