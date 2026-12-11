"""Score long-read genotypes against a truth table of insertions (L5 gate).

**Scored sites** are the genotyped sites whose call PASSes (no filter failed)
and whose call tier is in ``tiers`` (default ``spanning,clip_only``). A
site's position is its ``breakpoint`` and its family is the first of
``families``, or the call's family when ``families`` is empty (the L4 rule,
``validation/longread_l4/score_placement.py``).

**Matching** is the L3 rule (``validation/longread_l3/score_calls.py``
``greedy_match``): greedy one-to-one, same ``sequence_id``,
``abs(breakpoint - truth position) <= max_dist``, same family, nearest pairs
first; ``tp`` is the number of pairs taken.

Each truth row falls in a **group**: ``homozygous``, ``heterozygous``, or
``somatic_<N>`` for a ``somatic_insertion`` with ``cellular_fraction`` N/100
(``somatic_10``, ``somatic_20``, ``somatic_40`` on the genotype panel). Any
other ``biological_class`` raises ``ValueError``.

- ``recall = tp / n_truth``, ``precision = tp / n_scored``.
- ``germline_matched``: matched truth sites that are ``homozygous`` or
  ``heterozygous``; ``germline_correct``: those whose called ``genotype``
  equals the truth ``biological_class``;
  ``germline_accuracy = germline_correct / germline_matched``.
- ``af_n``: matched truth sites that are ``heterozygous`` or somatic;
  ``af_median_abs_err``: median of ``abs(allele_fraction - expected_vaf)``
  over them.
- With ``--control``: ``control_scored``, the scored sites (same rule) in the
  reference-only control's genotypes; empty without it.

Ratios and medians are 4-decimal strings, empty when there is nothing to
divide by or take the median of.

Every site row must carry its file's metadata ``reference_id``, and a control
must name the sample's ``reference_id``; otherwise ``ValueError``.

``--per-group PATH`` writes one row per group present in the truth
(``homozygous``, ``heterozygous``, then ``somatic_<N>`` by N): ``n_truth``,
``tp``, ``recall``, the called-class counts of the matched sites
(``called_homozygous`` ... ``called_other``), and over the matched sites the
median called AF, median ``expected_vaf`` and median absolute AF error (the
homozygous group included). The panel's ``qc/observed_vaf.tsv`` holds one
mean observed VAF per group and platform, not per event, so no
observed-vs-called column is written.

``--af-calibration PATH`` writes, for each distinct truth ``expected_vaf``
(descending), the called AF of the matched sites: ``n``, mean, median and the
10th/90th percentiles (linear interpolation between order statistics,
``q * (n - 1)``, as numpy's default).

An existing ``PATH`` is refused (``FileExistsError``).

Inputs:
    --truth      truth_events.tsv (``chrom``, ``position`` (0-based insertion
                 point), ``te_family``, ``strand``, ``biological_class``,
                 ``cellular_fraction``, ``expected_vaf``)
    --genotypes  <sample>.genotypes.tsv.gz from ``relocaTE3 lr-genotype``
    --control    optional genotypes file from the reference-only control reads

Output: one TSV row on stdout (columns in ``COLUMNS``), preceded by the header
line with ``--header``.

Usage:
    score_genotypes.py --truth T --genotypes G --label L [--control K] \
        [--tiers spanning,clip_only] [--max-dist 50] [--header] \
        [--per-group P] [--af-calibration P]
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import statistics
import sys
from collections import Counter
from collections.abc import Sequence
from pathlib import Path
from typing import NamedTuple

from RelocaTE3.longread.model import GENOTYPES, NOT_GENOTYPED, CallTier, Genotype
from RelocaTE3.longread.tables import read_genotypes

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "longread_l4"))
# score_placement puts validation/longread_l3 on sys.path for score_calls.
from score_placement import _as_call, _parse_tiers, _ratio, _write_lines  # noqa: E402
from score_calls import greedy_match, read_truth  # noqa: E402

COLUMNS = (
    "label", "n_truth", "n_scored", "tp", "recall", "precision",
    "germline_matched", "germline_correct", "germline_accuracy", "af_n",
    "af_median_abs_err", "control_scored",
)  # fmt: skip

# Classes a scored (PASS) genotype can have: not_genotyped marks sites
# lr-place skipped (filtered calls, L7), which are never scored.
CALLED = tuple(g for g in GENOTYPES if g != NOT_GENOTYPED)
PER_GROUP_COLUMNS = (
    "group", "n_truth", "tp", "recall",
    *(f"called_{g}" for g in CALLED),
    "median_called_af", "median_expected_vaf", "median_abs_af_err",
)  # fmt: skip
CALIBRATION_COLUMNS = ("expected_vaf", "n", "mean_af", "median_af", "p10_af",
                       "p90_af")  # fmt: skip

GERMLINE = ("homozygous", "heterozygous")


class TruthClass(NamedTuple):
    """The genotype fields of one truth row."""

    biological_class: str
    group: str
    expected_vaf: float


def read_truth_classes(path: str | Path) -> list[TruthClass]:
    """Return each truth row's class, group and ``expected_vaf``, in row order.

    Raises:
        ValueError: On a missing column, an unknown ``biological_class`` or a
            non-numeric fraction.
    """
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        need = {"biological_class", "cellular_fraction", "expected_vaf"}
        missing = need - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: truth table lacks columns {sorted(missing)}")
        out: list[TruthClass] = []
        for row in reader:
            cls = row["biological_class"]
            vaf = float(row["expected_vaf"])
            if cls in GERMLINE:
                group = cls
            elif cls == "somatic_insertion":
                group = f"somatic_{round(float(row['cellular_fraction']) * 100)}"
            else:
                raise ValueError(
                    f"{path}: line {reader.line_num}: biological_class {cls!r} "
                    "is not homozygous, heterozygous or somatic_insertion"
                )
            out.append(TruthClass(cls, group, vaf))
        return out


def read_checked_genotypes(path: str | Path) -> tuple[str, list[Genotype]]:
    """Return the metadata ``reference_id`` and all genotypes in ``path``.

    Raises:
        ValueError: If a site's call ``reference_id`` differs from the file's.
    """
    meta, genotypes = read_genotypes(path)
    reference_id = meta["reference_id"]
    out: list[Genotype] = []
    for g in genotypes:
        if g.site.call.locus.reference_id != reference_id:
            raise ValueError(
                f"{path}: site {g.site.site_id} has reference_id "
                f"{g.site.call.locus.reference_id!r}, file metadata says "
                f"{reference_id!r}"
            )
        out.append(g)
    return reference_id, out


def scored_of(
    genotypes: Sequence[Genotype], tiers: Sequence[CallTier]
) -> list[Genotype]:
    """Genotypes whose call PASSes and whose tier is in ``tiers``."""
    return [g for g in genotypes if g.site.call.passed and g.site.call.tier in tiers]


def _median(values: Sequence[float]) -> str:
    return f"{statistics.median(values):.4f}" if values else ""


def _percentile(values: Sequence[float], q: float) -> float:
    """Linear interpolation between order statistics at ``q * (n - 1)``."""
    xs = sorted(values)
    pos = q * (len(xs) - 1)
    lo = math.floor(pos)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (pos - lo) * (xs[hi] - xs[lo])


def _group_key(group: str) -> tuple[int, int]:
    if group in GERMLINE:
        return (GERMLINE.index(group), 0)
    return (len(GERMLINE), int(group.removeprefix("somatic_")))


def score(
    truth_path: str | Path,
    genotypes_path: str | Path,
    *,
    control_path: str | Path | None = None,
    max_dist: int = 50,
    label: str = "",
    tiers: Sequence[str | CallTier] = ("spanning", "clip_only"),
    per_group: str | Path | None = None,
    af_calibration: str | Path | None = None,
) -> dict[str, object]:
    """Score one sample's genotypes (and optional control) against the truth.

    Returns:
        A dict keyed by ``COLUMNS`` (in that order).

    Raises:
        FileExistsError: If ``per_group`` or ``af_calibration`` exists.
        ValueError: On a bad truth row, a site or control whose
            ``reference_id`` disagrees, an unknown tier or a negative
            ``max_dist``.
    """
    if max_dist < 0:
        raise ValueError(f"max_dist must be >= 0, got {max_dist}")
    tier_set = _parse_tiers(tiers)
    for extra in (per_group, af_calibration):
        if extra is not None and os.path.lexists(extra):
            raise FileExistsError(f"output exists: {extra}")
    truth = read_truth(truth_path)
    classes = read_truth_classes(truth_path)
    sample_ref, genotypes = read_checked_genotypes(genotypes_path)
    scored = scored_of(genotypes, tier_set)
    control: list[Genotype] | None = None
    if control_path is not None:
        control_ref, control = read_checked_genotypes(control_path)
        if control_ref != sample_ref:
            raise ValueError(
                f"{control_path}: control reference_id {control_ref!r} differs "
                f"from the sample's {sample_ref!r} ({genotypes_path})"
            )

    matched = greedy_match(truth, [_as_call(g.site) for g in scored], max_dist)
    tp = len(matched)
    germline = [(i, j) for i, j in matched if classes[i].biological_class in GERMLINE]
    germline_ok = sum(scored[j].genotype == classes[i].biological_class
                      for i, j in germline)  # fmt: skip
    af_errs = [abs(scored[j].allele_fraction - classes[i].expected_vaf)
               for i, j in matched if classes[i].group != "homozygous"]  # fmt: skip
    n_truth, n_scored = len(truth), len(scored)
    row: dict[str, object] = {
        "label": label,
        "n_truth": n_truth,
        "n_scored": n_scored,
        "tp": tp,
        "recall": _ratio(tp, n_truth),
        "precision": _ratio(tp, n_scored),
        "germline_matched": len(germline),
        "germline_correct": germline_ok,
        "germline_accuracy": _ratio(germline_ok, len(germline)),
        "af_n": len(af_errs),
        "af_median_abs_err": _median(af_errs),
        "control_scored": "",
    }
    if control is not None:
        row["control_scored"] = len(scored_of(control, tier_set))

    if per_group is not None:
        n_group = Counter(c.group for c in classes)
        rows = []
        for grp in sorted(n_group, key=_group_key):
            pairs = [(i, j) for i, j in matched if classes[i].group == grp]
            called = Counter(scored[j].genotype for _, j in pairs)
            afs = [scored[j].allele_fraction for _, j in pairs]
            vafs = [classes[i].expected_vaf for i, _ in pairs]
            rows.append((
                grp, n_group[grp], len(pairs), _ratio(len(pairs), n_group[grp]),
                *(called[g] for g in CALLED), _median(afs), _median(vafs),
                _median([abs(a - v) for a, v in zip(afs, vafs)]),
            ))  # fmt: skip
        _write_lines(per_group, PER_GROUP_COLUMNS, rows)
    if af_calibration is not None:
        rows = []
        for vaf in sorted({c.expected_vaf for c in classes}, reverse=True):
            afs = [scored[j].allele_fraction for i, j in matched
                   if classes[i].expected_vaf == vaf]  # fmt: skip
            stats = ((f"{statistics.fmean(afs):.4f}", _median(afs),
                      f"{_percentile(afs, 0.1):.4f}",
                      f"{_percentile(afs, 0.9):.4f}")
                     if afs else ("", "", "", ""))  # fmt: skip
            rows.append((vaf, len(afs), *stats))
        _write_lines(af_calibration, CALIBRATION_COLUMNS, rows)
    return row


def main(argv: Sequence[str] | None = None) -> int:
    """Print one TSV row (and optionally the header) to stdout."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--truth", required=True, help="truth_events.tsv")
    parser.add_argument("--genotypes", required=True,
                        help="sample genotypes.tsv.gz")  # fmt: skip
    parser.add_argument("--control", default=None,
                        help="reference-only control genotypes.tsv.gz")  # fmt: skip
    parser.add_argument("--tiers", default="spanning,clip_only",
                        help="comma-separated call tiers to score")  # fmt: skip
    parser.add_argument("--max-dist", type=int, default=50,
                        help="largest |breakpoint - truth position| (bp)")  # fmt: skip
    parser.add_argument("--label", required=True, help="row label")
    parser.add_argument("--header", action="store_true", help="print the header")
    parser.add_argument("--per-group", default=None,
                        help="write the per-group TSV here")  # fmt: skip
    parser.add_argument("--af-calibration", default=None,
                        help="write the expected-VAF calibration TSV here")  # fmt: skip
    args = parser.parse_args(argv)
    row = score(
        args.truth, args.genotypes, control_path=args.control,
        max_dist=args.max_dist, label=args.label,
        tiers=[t for t in args.tiers.split(",") if t],
        per_group=args.per_group, af_calibration=args.af_calibration,
    )  # fmt: skip
    if args.header:
        sys.stdout.write("\t".join(COLUMNS) + "\n")
    sys.stdout.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
