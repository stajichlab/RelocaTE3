"""Unit tests for the long-read panel helpers (no panel needed)."""

from __future__ import annotations

from tests.longread_export_test import _gt
from tests.longread_panel_helpers import _last_run, match


def test_last_run_keeps_rows_after_the_last_run_start():
    rows = [{"key": k, "value": v} for k, v in (
        ("run_start", "t1"), ("check_result", "FAIL"),
        ("run_start", "t2"), ("check_result", "PASS"),
    )]  # fmt: skip
    assert _last_run(rows) == [{"key": "check_result", "value": "PASS"}]
    assert _last_run(rows[1:2]) == rows[1:2]


def test_match_is_greedy_one_to_one_by_distance():
    a = _gt(1000, "TAA", "mPing")  # breakpoint 1000
    b = _gt(1010, "TAA", "mPing")
    truth = [
        {"chrom": "Chr3", "position": "1012", "te_family": "mPing"},
        {"chrom": "Chr3", "position": "1003", "te_family": "mPing"},
        {"chrom": "Chr3", "position": "1001", "te_family": "Retro1"},
    ]
    got = {(g.site.breakpoint, t["position"]) for g, t in match([a, b], truth)}
    assert got == {(1000, "1003"), (1010, "1012")}
