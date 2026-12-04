"""L6 parity comparer: a run-all sample directory against the pipeline's.

``validation/longread_l6/compare_outputs.py`` walks two directories, pairs
files by relative path and compares contents: ``.gz`` unzipped, BAM/CRAM as
``samtools view`` records, other files line by line. ``timing.tsv`` is
ignored, and so is the ``genome`` row of a ``*.lr.meta.tsv`` sidecar. Exit 0
when everything compared is identical, 1 otherwise, 2 on a usage error.
"""

from __future__ import annotations

import gzip
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "validation" / "longread_l6" / "compare_outputs.py"
sys.path.insert(0, str(SCRIPT.parent))
import compare_outputs  # noqa: E402


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _write_gz(path: Path, text: str, *, mtime: int, name: str = "") -> Path:
    """A gzip file with a chosen header (mtime, original file name)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw:
        with gzip.GzipFile(filename=name, mode="wb", fileobj=raw, mtime=mtime) as fh:
            fh.write(text.encode())
    return path


def _tree(root: Path, *, sites: str = "a\t1\nb\t2\n", genome: str = "/x/g.fa") -> Path:
    """A small sample directory in the run-all layout."""
    _write(root / "longread" / "s.calls.txt", "h\nrow1\nrow2\n")
    _write_gz(root / "longread" / "s.sites.tsv.gz", sites, mtime=1, name="one")
    _write(root / "longread" / "s.lr.meta.tsv",
           f"key\tvalue\nreference_id\tabc\nread_type\thifi\ngenome\t{genome}\n")  # fmt: skip
    _write(root / "results" / "ALL.repeat.all_nonref_insert.characTErized.txt", "c\n")
    return root


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args],
                          capture_output=True, text=True)  # fmt: skip


def test_identical_trees_exit_0_and_list_each_file_ok(tmp_path):
    cli, nf = _tree(tmp_path / "cli"), _tree(tmp_path / "nf")
    proc = _run(str(cli), str(nf))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    for rel in ("longread/s.calls.txt", "longread/s.sites.tsv.gz",
                "longread/s.lr.meta.tsv",
                "results/ALL.repeat.all_nonref_insert.characTErized.txt"):  # fmt: skip
        assert f"OK\t{rel}" in proc.stdout.splitlines()
    assert "IDENTICAL" in proc.stdout


def test_a_differing_line_exits_1_and_names_the_first_one(tmp_path):
    cli, nf = _tree(tmp_path / "cli"), _tree(tmp_path / "nf")
    _write(nf / "longread" / "s.calls.txt", "h\nrow1\nROW2\n")
    proc = _run(str(cli), str(nf))
    assert proc.returncode == 1
    diff = [line for line in proc.stdout.splitlines() if line.startswith("DIFF\t")]
    assert len(diff) == 1
    assert "longread/s.calls.txt" in diff[0]
    assert "line 3" in diff[0]
    assert "row2" in diff[0] and "ROW2" in diff[0]
    assert "DIFFERENT" in proc.stdout


def test_a_shorter_file_differs_at_the_first_missing_line(tmp_path):
    cli, nf = _tree(tmp_path / "cli"), _tree(tmp_path / "nf")
    _write(nf / "longread" / "s.calls.txt", "h\nrow1\n")
    result = compare_outputs.compare_files(cli / "longread" / "s.calls.txt",
                                           nf / "longread" / "s.calls.txt")  # fmt: skip
    assert result.status == "DIFF"
    assert "line 3" in result.detail and "<EOF>" in result.detail


def test_gz_files_compare_unzipped_contents_not_headers(tmp_path):
    a = _write_gz(tmp_path / "a.tsv.gz", "x\ny\n", mtime=1, name="cli")
    b = _write_gz(tmp_path / "b.tsv.gz", "x\ny\n", mtime=999, name="pipeline")
    assert a.read_bytes() != b.read_bytes()
    assert compare_outputs.compare_files(a, b).status == "OK"
    c = _write_gz(tmp_path / "c.tsv.gz", "x\nz\n", mtime=1, name="cli")
    result = compare_outputs.compare_files(a, c)
    assert result.status == "DIFF" and "line 2" in result.detail


def test_gz_trees_with_different_headers_are_identical(tmp_path):
    cli = _tree(tmp_path / "cli")
    nf = _tree(tmp_path / "nf")
    _write_gz(
        nf / "longread" / "s.sites.tsv.gz", "a\t1\nb\t2\n", mtime=77, name="other"
    )
    assert _run(str(cli), str(nf)).returncode == 0
    _write_gz(
        nf / "longread" / "s.sites.tsv.gz", "a\t1\nb\t3\n", mtime=77, name="other"
    )
    proc = _run(str(cli), str(nf))
    assert proc.returncode == 1
    assert "DIFF\tlongread/s.sites.tsv.gz" in proc.stdout


def test_timing_files_are_ignored_even_on_one_side_only(tmp_path):
    cli, nf = _tree(tmp_path / "cli"), _tree(tmp_path / "nf")
    _write(cli / "longread" / "timing.tsv", "stage\twall_s\nlr-align\t1.0\n")
    _write(cli / "results" / "timing.tsv", "stage\twall_s\nlr-export\t1.0\n")
    _write(nf / "results" / "timing.tsv", "stage\twall_s\nlr-export\t9.9\n")
    proc = _run(str(cli), str(nf))
    assert proc.returncode == 0, proc.stdout
    assert "IGNORED\tlongread/timing.tsv" in proc.stdout
    assert "IGNORED\tresults/timing.tsv" in proc.stdout


def test_sidecar_genome_row_is_ignored_but_other_rows_are_not(tmp_path):
    cli = _tree(tmp_path / "cli", genome="/a/genome.fa")
    nf = _tree(tmp_path / "nf", genome="/work/ab/cd/genome.fa")
    assert _run(str(cli), str(nf)).returncode == 0
    _write(nf / "longread" / "s.lr.meta.tsv",
           "key\tvalue\nreference_id\tabc\nread_type\tont\ngenome\t/a/genome.fa\n")  # fmt: skip
    proc = _run(str(cli), str(nf))
    assert proc.returncode == 1
    assert "DIFF\tlongread/s.lr.meta.tsv" in proc.stdout


def test_extra_ignore_globs_match_relative_paths_and_names(tmp_path):
    cli, nf = _tree(tmp_path / "cli"), _tree(tmp_path / "nf")
    _write(nf / "longread" / "s.calls.txt", "different\n")
    assert _run(str(cli), str(nf), "--ignore", "*.calls.txt").returncode == 0
    assert _run(str(cli), str(nf), "--ignore", "longread/s.calls.txt").returncode == 0


def test_a_file_on_one_side_only_is_a_difference(tmp_path):
    cli, nf = _tree(tmp_path / "cli"), _tree(tmp_path / "nf")
    _write(cli / "results" / "extra.txt", "x\n")
    _write(nf / "longread" / "nf_only.txt", "y\n")
    proc = _run(str(cli), str(nf))
    assert proc.returncode == 1
    assert "ONLY_CLI\tresults/extra.txt" in proc.stdout
    assert "ONLY_NF\tlongread/nf_only.txt" in proc.stdout


def test_alignment_indexes_are_checked_for_presence_not_bytes(tmp_path):
    cli, nf = _tree(tmp_path / "cli"), _tree(tmp_path / "nf")
    (cli / "longread" / "s.lr.bam.bai").write_bytes(b"\x00\x01")
    (nf / "longread" / "s.lr.bam.bai").write_bytes(b"\x00\x02")
    proc = _run(str(cli), str(nf))
    assert proc.returncode == 0, proc.stdout
    assert "SKIP\tlongread/s.lr.bam.bai" in proc.stdout


def test_missing_directory_is_a_usage_error(tmp_path):
    cli = _tree(tmp_path / "cli")
    proc = _run(str(cli), str(tmp_path / "absent"))
    assert proc.returncode == 2
    assert "not a directory" in proc.stderr


SAM_HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:100\n"
SAM_RECORD = "r1\t0\tc\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n"


def _bam(path: Path, sam: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    sam_path = path.with_suffix(".sam")
    sam_path.write_text(sam)
    subprocess.run(["samtools", "view", "-b", "-o", str(path), str(sam_path)],
                   check=True)  # fmt: skip
    sam_path.unlink()
    return path


@pytest.mark.skipif(shutil.which("samtools") is None, reason="needs samtools")
def test_bams_compare_records_not_headers(tmp_path):
    a = _bam(
        tmp_path / "a" / "s.lr.bam",
        SAM_HEADER + "@PG\tID:x\tCL:/cli/path\n" + SAM_RECORD,
    )
    b = _bam(
        tmp_path / "b" / "s.lr.bam",
        SAM_HEADER + "@PG\tID:x\tCL:/work/path\n" + SAM_RECORD,
    )
    assert compare_outputs.compare_files(a, b).status == "OK"
    c = _bam(
        tmp_path / "c" / "s.lr.bam", SAM_HEADER + SAM_RECORD.replace("\t5\t", "\t6\t")
    )
    result = compare_outputs.compare_files(a, c)
    assert result.status == "DIFF" and "record 1" in result.detail
