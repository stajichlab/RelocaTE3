"""The tiny long-read fixture copied from make_simulation_new is intact."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TINY = ROOT / "tests" / "data" / "longread_tiny"
CHR3_2M = ROOT / "tests" / "data" / "sim_genome" / "MSU7.Chr3_2M.fa"
# reference.fa is Chr3:645001-745000 (1-based) of the Chr3 2 Mb fixture.
SLICE_START = 645000
SLICE_END = 745000

EXPECTED_FILES = {
    "PROVENANCE.md",
    "annotation.bed",
    "annotation.gff3",
    "reads/hifi.fastq.gz",
    "reads/ont-hq.fastq.gz",
    "reference.fa",
    "te_library.fa",
    "truth_absence.tsv",
    "truth_insertions.tsv",
}


def _read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = None
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name is not None:
                records[name].append(line)
    return {k: "".join(v) for k, v in records.items()}


def _sums() -> dict[str, str]:
    sums = {}
    for line in (TINY / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        sums[name] = digest
    return sums


def test_sha256sums_lists_expected_files():
    assert set(_sums()) == EXPECTED_FILES


def test_files_present_and_checksums_match():
    for name, digest in _sums().items():
        path = TINY / name
        assert path.is_file(), path
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, name


def test_reference_is_chr3_2m_slice():
    tiny = _read_fasta(TINY / "reference.fa")
    full = _read_fasta(CHR3_2M)
    assert list(tiny) == ["Chr3"]
    assert len(tiny["Chr3"]) == SLICE_END - SLICE_START
    assert tiny["Chr3"] == full["Chr3"][SLICE_START:SLICE_END]


def test_truth_tsd_matches_reference():
    seq = _read_fasta(TINY / "reference.fa")["Chr3"]
    with open(TINY / "truth_insertions.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 5
    for row in rows:
        pos = int(row["position"])
        length = int(row["tsd_length"])
        assert len(row["tsd"]) == length
        assert seq[pos - length : pos].upper() == row["tsd"].upper(), row["event_id"]
