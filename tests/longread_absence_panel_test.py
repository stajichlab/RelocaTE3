"""Shape of the built long-read absence panel (skipped when it is absent).

The panel (``chr3_lr_absence``, built outside RelocaTE3 by
``make_simulation_new/pipeline/make_chr3_lr_absence/``) deletes 40 annotated
RepeatMasker copies from the Chr3 2 Mb fixture, homozygous or heterozygous,
across five length bins, with ONT-HQ and HiFi reads at 30x and
reference-only controls. See docs/long-read-test-panel.md.
"""

from __future__ import annotations

import csv
import hashlib
import os
from collections import Counter
from pathlib import Path

import pytest

from RelocaTE3.longread.refte import read_annotation
from tests.longread_panel_helpers import _last_run

ROOT = Path(__file__).resolve().parents[1]
# An empty RELOCATE3_LR_ABSENCE_PANEL falls back to the default, not to ".".
PANEL = Path(
    os.environ.get("RELOCATE3_LR_ABSENCE_PANEL")
    or ROOT / "tests" / "data" / "longread_absence"
)
GENOME = ROOT / "tests" / "data" / "sim_genome" / "MSU7.Chr3_2M.fa"

pytestmark = pytest.mark.skipif(
    not (PANEL / ".complete").is_file(),
    reason=(
        f"long-read absence panel not found at {PANEL}"
        " (ln -s <make_simulation_new>/results/chr3_lr_absence"
        " tests/data/longread_absence, or set RELOCATE3_LR_ABSENCE_PANEL)"
    ),
)

#: (bin, class) -> truth rows. Bins by length = end - start + 1.
EXPECTED_SPLIT = {
    ("0-499", "homozygous"): 4,
    ("0-499", "heterozygous"): 4,
    ("500-999", "homozygous"): 4,
    ("500-999", "heterozygous"): 4,
    ("1000-2999", "homozygous"): 4,
    ("1000-2999", "heterozygous"): 4,
    ("3000-5999", "homozygous"): 5,
    ("3000-5999", "heterozygous"): 4,
    ("6000+", "homozygous"): 4,
    ("6000+", "heterozygous"): 3,
}


def _rows(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _bin(length: int) -> str:
    for upper, name in ((500, "0-499"), (1000, "500-999"), (3000, "1000-2999"),
                        (6000, "3000-5999")):  # fmt: skip
        if length < upper:
            return name
    return "6000+"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_manifest_has_ont_hq_and_hifi_30x_with_reads_and_controls():
    rows = _rows(PANEL / "panel_manifest.tsv")
    assert sorted((r["sample"], r["platform"], r["coverage"]) for r in rows) == [
        ("cov30x_rep1", "hifi", "30"),
        ("cov30x_rep1", "ont-hq", "30"),
    ]
    for row in rows:
        for column in ("reads", "control_reads"):
            path = PANEL / row[column]
            assert path.is_file() and path.stat().st_size > 0, path


def test_truth_has_40_copies_split_by_bin_and_class():
    rows = _rows(PANEL / "truth_absence.tsv")
    assert list(rows[0]) == ["copy_id", "family", "name", "chrom", "start",
                             "end", "length", "class"]  # fmt: skip
    assert len(rows) == 40
    assert len({r["copy_id"] for r in rows}) == 40
    for r in rows:
        assert int(r["length"]) == int(r["end"]) - int(r["start"]) + 1, r["copy_id"]
    split = Counter((_bin(int(r["length"])), r["class"]) for r in rows)
    assert split == EXPECTED_SPLIT
    assert Counter(r["class"] for r in rows) == {"homozygous": 21, "heterozygous": 19}


def test_every_truth_copy_is_in_both_annotations():
    # GFF3 copy ids are the ID= attribute; truth start/end are 1-based
    # inclusive, RefCopy 0-based half-open. BED ids are coordinate-based, so
    # BED copies are matched on chrom, start, end and name.
    truth = _rows(PANEL / "truth_absence.tsv")
    gff = {c.copy_id: c for c in read_annotation(
        PANEL / "config" / "annotation.gff3", include_non_te=True)}  # fmt: skip
    bed = {(c.sequence_id, c.start, c.end, c.name) for c in read_annotation(
        PANEL / "config" / "annotation.bed", include_non_te=True)}  # fmt: skip
    assert len(gff) == 1133
    for t in truth:
        key = (t["chrom"], int(t["start"]) - 1, int(t["end"]), t["name"])
        copy = gff[t["copy_id"]]
        assert (copy.sequence_id, copy.start, copy.end, copy.name) == key
        assert copy.family == t["family"], t["copy_id"]
        assert key in bed, t["copy_id"]


def test_reference_is_the_chr3_fixture():
    inputs = {r["input"]: r["sha256"] for r in _rows(PANEL / "genomes" / "inputs.tsv")}
    assert inputs["reference"] == _sha256(GENOME)


def test_tsvs_are_lf_only():
    paths = [PANEL / "panel_manifest.tsv", PANEL / "truth_absence.tsv",
             PANEL / "build_info.tsv", *sorted((PANEL / "config").glob("*.tsv"))]  # fmt: skip
    for path in paths:
        assert b"\r" not in path.read_bytes(), path


def test_build_is_complete_and_checked():
    assert (PANEL / ".complete").is_file()
    rows = _last_run(_rows(PANEL / "build_info.tsv"))
    assert [r["value"] for r in rows if r["key"] == "check_result"] == ["PASS"]
