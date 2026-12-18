"""Tests for scripts/l8_concordance.py (L8 vs pre-L8 call-set comparison)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "l8_concordance.py"


def _load():
    spec = importlib.util.spec_from_file_location("l8_concordance", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def call(chrom, pos, fam="mPing#DNA/Harbinger"):
    return {"chrom": chrom, "position": str(pos), "te_family": fam, "status": "homozygous"}


def test_match_sets_is_one_to_one_and_nearest_first():
    m = _load()
    a = [call("Chr1", 100), call("Chr1", 105)]
    b = [call("Chr1", 104)]
    shared, pairs = m.match_sets(a, b, window=10)
    assert shared == 1
    assert pairs == [(1, 0)]  # 105 is nearer to 104 than 100 is


def test_match_sets_respects_window_chrom_and_family():
    m = _load()
    a = [call("Chr1", 100), call("Chr2", 100), call("Chr1", 500, "Os1#LTR/Gypsy")]
    b = [call("Chr1", 150), call("Chr1", 100), call("Chr1", 500)]
    shared, _ = m.match_sets(a, b, window=10)
    assert shared == 1  # only Chr1:100 matches; Chr2 and the family mismatch do not


def test_score_truth_counts_tp_fn_fp_with_tsd_interval():
    m = _load()
    truth = [
        {"chrom": "Chr1", "position": "1000", "te_family": "mPing", "tsd_length": "3"},
        {"chrom": "Chr1", "position": "5000", "te_family": "mPing", "tsd_length": "0"},
    ]
    # truth interval for the first event is 998..1000, so 990 is 8 bp away (hit)
    calls = [call("Chr1", 990), call("Chr1", 9000)]
    tp, fn, fp = m.score_truth(truth, calls, window=10)
    assert (tp, fn, fp) == (1, 1, 1)


def test_prf_handles_zero_denominators():
    m = _load()
    assert m.prf(0, 0, 0) == (0.0, 0.0, 0.0)
    p, r, f = m.prf(8, 2, 2)
    assert (p, r) == (0.8, 0.8) and abs(f - 0.8) < 1e-12
