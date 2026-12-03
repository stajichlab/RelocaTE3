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


# The full RepeatMasker annotation of the Chr3 2 Mb fixture, as GFF3: the
# long-read annotation of the test_longread profile. The short-read
# MSU7.Chr3_2M.fa.RepeatMasker.out lacks the deleted copy of truth_absence.tsv.
FULL_GFF3 = ROOT / "tests" / "data" / "sim_genome" / "MSU7.Chr3_2M.RepeatMasker.gff3"
FULL_GFF3_NOTE = FULL_GFF3.with_name(FULL_GFF3.name + ".md")


def test_full_gff3_matches_its_provenance_note():
    note = FULL_GFF3_NOTE.read_text()
    digest = hashlib.sha256(FULL_GFF3.read_bytes()).hexdigest()
    assert f"sha256 `{digest}`" in note
    assert "make_chr3_lr_genotype" in note


def test_full_gff3_has_the_deleted_copies_at_full_genome_coordinates():
    copies = {}
    for line in FULL_GFF3.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        ident = dict(kv.split("=", 1) for kv in f[8].strip(";").split(";"))["ID"]
        copies[ident] = (f[0], int(f[3]), int(f[4]))
    assert len(copies) > 1000
    with open(TINY / "truth_absence.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows
    for row in rows:
        start = int(row["start"]) + SLICE_START
        end = int(row["end"]) + SLICE_START
        assert copies[row["copy_id"]] == (row["chrom"], start, end), row["copy_id"]
