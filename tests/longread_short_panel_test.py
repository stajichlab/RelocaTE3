"""Shape of the built short-read long-read panel (skipped when it is absent)."""

from __future__ import annotations

import csv
import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
# An empty RELOCATE3_LR_SHORT_PANEL falls back to the default, not to ".".
PANEL = Path(
    os.environ.get("RELOCATE3_LR_SHORT_PANEL")
    or ROOT / "tests" / "data" / "longread_short"
)

pytestmark = pytest.mark.skipif(
    not (PANEL / ".complete").is_file(),
    reason=(
        f"short-read long-read panel not found at {PANEL}"
        " (ln -s <make_simulation_new>/results/chr3_lr_short tests/data/longread_short,"
        " or set RELOCATE3_LR_SHORT_PANEL)"
    ),
)


def _manifest_rows():
    with open(PANEL / "panel_manifest.tsv", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_manifest_has_one_ont_hq_20x_sample_with_reads():
    rows = _manifest_rows()
    assert len(rows) == 1
    (row,) = rows
    assert (row["platform"], row["coverage"]) == ("ont-hq", "20")
    for column in ("reads", "control_reads"):
        path = PANEL / row[column]
        assert path.is_file() and path.stat().st_size > 0, path


def test_truth_has_200_events():
    with open(PANEL / "truth_events.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 200


def test_build_is_complete_and_checked():
    assert (PANEL / ".complete").is_file()
    with open(PANEL / "build_info.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    # build_info.tsv is append-only: only rows after the last run_start
    # describe the current build (the workspace pipeline reads it this way).
    starts = [i for i, r in enumerate(rows) if r["key"] == "run_start"]
    if starts:
        rows = rows[starts[-1] + 1 :]
    results = [r["value"] for r in rows if r["key"] == "check_result"]
    assert results == ["PASS"]
