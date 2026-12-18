#!/usr/bin/env python
"""Compare RelocaTE3 long-read calls: L8 (1fa4314) vs pre-L8 (2dcbaac).

Read-only on the benchmark run tree. Writes TSVs only under --outdir.

Per sample: call counts, 1:1 greedy-nearest concordance (same rule as
relocate-benchmark scoring/concordance.py) at each window, and, for simulated
samples, truth precision/recall/F1 for both versions (rule of score_calls.py:
tsd-interval truth span, family-name match, truth-ordered greedy matching).
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

DEFAULT_RUNS = "../../relocate_benchmark/relocate-benchmark/runs/longread"
DEFAULT_TRUTH = "../../relocate_benchmark/relocate-benchmark/truth/longread/ricetelib_lr/per_sample"
NEW, OLD = "relocate3-longread-l8", "relocate3-longread"
EXCLUDE_PREFIX = ("hifi_cov30x",)  # provisional: reference-control rebuilds still running
REAL_LINES = ("A119", "A123", "EG4", "HEG4", "NB")


def fam_key(name: str) -> str:
    return name.split("#", 1)[0].lower().replace("_", "")


def load_tsv(path: Path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def match_sets(a: list[dict], b: list[dict], window: int):
    """1:1 greedy nearest matching on (chrom, family); returns (n_shared, pairs)."""
    by_key = defaultdict(list)
    for j, c in enumerate(b):
        by_key[(c["chrom"], fam_key(c["te_family"]))].append(j)
    cands = []
    for i, ca in enumerate(a):
        pa = int(ca["position"])
        for j in by_key.get((ca["chrom"], fam_key(ca["te_family"])), ()):
            d = abs(pa - int(b[j]["position"]))
            if d <= window:
                cands.append((d, pa, int(b[j]["position"]), i, j))
    cands.sort()
    used_a, used_b, pairs = set(), set(), []
    for _d, _pa, _pb, i, j in cands:
        if i in used_a or j in used_b:
            continue
        used_a.add(i)
        used_b.add(j)
        pairs.append((i, j))
    return len(pairs), pairs


def _bounds(ev: dict) -> tuple[int, int]:
    anchor = int(ev["position"])
    length = int(ev.get("tsd_length") or 0)
    return (anchor - length + 1, anchor) if length else (anchor, anchor)


def score_truth(truth: list[dict], calls: list[dict], window: int):
    """Return (tp, fn, fp) using the benchmark's tsd-interval matching."""
    by_chrom = defaultdict(list)
    for i, c in enumerate(calls):
        by_chrom[c["chrom"]].append((i, c))
    used, tp = set(), 0
    for ev in sorted(truth, key=lambda r: (r["chrom"], int(r["position"]))):
        lo, hi = _bounds(ev)
        cands = []
        for i, c in by_chrom[ev["chrom"]]:
            if i in used or fam_key(ev["te_family"]) != fam_key(c["te_family"]):
                continue
            p = int(c["position"])
            dist = max(lo - p, p - hi, 0)
            if dist <= window:
                cands.append((dist, abs(int(ev["position"]) - p), i))
        if cands:
            used.add(min(cands)[2])
            tp += 1
    return tp, len(truth) - tp, len(calls) - len(used)


def prf(tp: int, fn: int, fp: int):
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f = 2 * p * r / (p + r) if p + r else 0.0
    return p, r, f


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", default=DEFAULT_RUNS, help="runs/longread directory (read-only)")
    ap.add_argument("--truth", default=DEFAULT_TRUTH, help="per-sample truth dir (read-only)")
    ap.add_argument("--outdir", default="results/l8_concordance")
    ap.add_argument("--windows", type=int, nargs="+", default=[10, 100])
    ap.add_argument("--truth-window", type=int, default=10)
    args = ap.parse_args(argv)

    runs, truth_dir, out = Path(args.runs), Path(args.truth), Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    jobs = []  # (panel, sample)
    sim_dir = runs / "ricetelib_lr" / NEW
    for d in sorted(p for p in sim_dir.iterdir() if p.is_dir()):
        if d.name.startswith(EXCLUDE_PREFIX):
            continue
        jobs.append(("ricetelib_lr", d.name))
    jobs += [("real_ont", s) for s in REAL_LINES]

    conc_rows, truth_rows = [], []
    for panel, sample in jobs:
        paths = {v: runs / panel / v / sample for v in (NEW, OLD)}
        for v, p in paths.items():
            if not (p / ".run_complete").is_file():
                print(f"ERROR: missing .run_complete: {p}", file=sys.stderr)
                return 1
        calls = {v: load_tsv(p / "calls.normalized.tsv") for v, p in paths.items()}
        for w in args.windows:
            shared, _ = match_sets(calls[OLD], calls[NEW], w)
            n_old, n_new = len(calls[OLD]), len(calls[NEW])
            union = n_old + n_new - shared
            conc_rows.append({
                "panel": panel, "sample": sample, "window": w, "n_pre_l8": n_old,
                "n_l8": n_new, "shared": shared, "only_pre_l8": n_old - shared,
                "only_l8": n_new - shared,
                "jaccard": f"{shared / union:.4f}" if union else "NA"})
        if panel == "ricetelib_lr":
            truth = load_tsv(truth_dir / f"{sample}.tsv")
            for v in (OLD, NEW):
                tp, fn, fp = score_truth(truth, calls[v], args.truth_window)
                p, r, f = prf(tp, fn, fp)
                truth_rows.append({
                    "sample": sample, "version": "L8" if v == NEW else "pre_L8",
                    "n_truth": len(truth), "n_calls": len(calls[v]), "tp": tp, "fn": fn,
                    "fp": fp, "precision": f"{p:.4f}", "recall": f"{r:.4f}", "f1": f"{f:.4f}"})

    def write(name, rows):
        with open(out / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write("concordance_by_sample.tsv", conc_rows)
    write("truth_scores_by_sample.tsv", truth_rows)

    # Pooled summaries
    print(f"samples: {len(jobs)} ({len(jobs) - len(REAL_LINES)} simulated, {len(REAL_LINES)} real); "
          f"excluded prefixes: {EXCLUDE_PREFIX}")
    for panel in ("ricetelib_lr", "real_ont"):
        for w in args.windows:
            rows = [r for r in conc_rows if r["panel"] == panel and r["window"] == w]
            s = {k: sum(r[k] for r in rows) for k in ("n_pre_l8", "n_l8", "shared")}
            print(f"{panel} window={w}: pre_L8={s['n_pre_l8']} L8={s['n_l8']} shared={s['shared']} "
                  f"only_pre={s['n_pre_l8'] - s['shared']} only_L8={s['n_l8'] - s['shared']}")
    for ver in ("pre_L8", "L8"):
        rows = [r for r in truth_rows if r["version"] == ver]
        tp, fn, fp = (sum(r[k] for r in rows) for k in ("tp", "fn", "fp"))
        p, r_, f = prf(tp, fn, fp)
        print(f"truth pooled {ver}: tp={tp} fn={fn} fp={fp} P={p:.4f} R={r_:.4f} F1={f:.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
