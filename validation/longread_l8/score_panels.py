"""Score PASS insertions before and after L8 against panel truth (L8 gate 2).

**Calls** are the rows of a run-all ``results/<target>.<te>.all_nonref_insert
.characTErized.txt``. lr-export writes only PASS sites there
(``longread/export.py``), so every row is a PASS call. A call's position is
the ``end`` of its ``chromosome.pos`` (``chrom:start..end``): for a site
with a breakpoint ``bp`` (0-based insertion point) and TSD length ``L`` the
row reads ``bp-L+1..bp``, so ``end == bp``, the truth's coordinate (a
one-sided site placed from its right junction reads ``bp+1..bp+1``, one base
off, well inside the window). Its family is the ``TE`` column.

**Truth** is a panel table with ``chrom``, ``position`` (0-based insertion
point) and ``te_family`` (``truth_events.tsv``; the tiny fixture's
``truth_insertions.tsv``), or ``none`` for a panel with no non-reference
insertion (the absence panel: every call is false). Each truth row falls in
a **group** (the L5 rule, ``validation/longread_l5/score_genotypes.py``):
``homozygous``, ``heterozygous``, ``somatic_<N>`` for a ``somatic_insertion``
with ``cellular_fraction`` N/100; any other class as written; ``all`` when
the table has no ``biological_class``. ``event_id`` names a row
(``chrom:position`` when the column is missing).

**Families** are compared after :func:`normalize_family`: the text before
the first ``#``, stripped and case-folded (the L3/L4 scorers compare names
exactly; the genotype panel's ``te_id`` carries ``#class`` suffixes and a
library header may too).

**Matching** is the L3 rule (``validation/longread_l3/score_calls.py``
``greedy_match``, reused): greedy one-to-one, same chromosome,
``abs(call position - truth position) <= 10``, same (normalized) family,
nearest pairs first. ``tp`` is the number of pairs, ``fp = calls - tp``,
``fn = truth - tp``, ``precision = tp / calls`` (empty with no calls),
``recall = tp / truth`` (empty with no truth). The same matching at 100 bp is
reported (``tp_100bp`` ...) but does not decide the verdict.

Per sample, before vs after:

- ``lost``: truth events matched before but not after (each printed as a
  ``LOST`` line: sample, event, group, truth family, position, and the call
  that matched it before); ``gained``: the reverse (``GAINED`` lines).
- ``fp_removed`` / ``fp_new``: false calls before that have no identical
  false call after (same chromosome, position and normalized family), and
  the reverse; counted as multisets.
- recall by group: ``n``, ``tp`` before and after.

**Verdict** for a sample with truth: PASS iff ``precision_after >=
precision_before`` (no calls counts as precision 1: no false call) and
``recall_after >= recall_before - 0.005`` (0.5 percentage points), both
compared as exact fractions. With no truth (``none``) precision is 0 or
undefined on both sides, so the rule is ``fp_after <= fp_before``. A sample
whose truth or either calls file is missing FAILs. ``GATE: PASS`` iff every
sample passes, else ``GATE: FAIL``; the exit status is 0 either way (2 on a
usage error, e.g. a malformed samples table).

Inputs:
    --samples  TSV with header ``sample dataset truth before after``
               (``truth``: a truth table or ``none``; ``before`` / ``after``:
               the two characTErized.txt files)
    --summary  optional TSV, one row per sample (``SUMMARY_COLUMNS``)
    --lost     optional TSV, one row per lost true event (``LOST_COLUMNS``)
Both outputs are written to ``PATH.tmp`` and renamed (rewritten each run).

Usage:
    score_panels.py --samples S [--summary P] [--lost P]
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "longread_l3"))
from score_calls import TruthSite, greedy_match  # noqa: E402

MAX_DIST = 10
WIDE_DIST = 100
RECALL_TOLERANCE = Fraction(1, 200)  # 0.5 percentage points
CHARACTERIZED_HEADER_START = (
    "strain\tTE\tTSD\tchromosome.pos\tstrand\tavg_flankers\tspanners\tstatus"
)
NO_TRUTH = "none"

SIDE_FIELDS = ("calls", "tp", "fp", "fn", "precision", "recall", "tp_100bp",
               "precision_100bp", "recall_100bp")  # fmt: skip
SUMMARY_COLUMNS = (
    ("sample", "dataset", "n_truth")
    + tuple(f"{f}_before" for f in SIDE_FIELDS)
    + tuple(f"{f}_after" for f in SIDE_FIELDS)
    + ("lost", "gained", "fp_removed", "fp_new", "verdict", "reasons")
)
LOST_COLUMNS = ("sample", "event_id", "group", "te_family", "chrom", "position",
                "before_call_chrom", "before_call_position", "before_call_te")  # fmt: skip


def normalize_family(name: str) -> str:
    """Family name before the first ``#``, stripped and case-folded."""
    return name.split("#", 1)[0].strip().casefold()


class TruthEvent(NamedTuple):
    """One true insertion; ``family`` is normalized, ``raw_family`` as given."""

    event_id: str
    chrom: str
    position: int
    family: str
    raw_family: str
    group: str


class CalledInsertion(NamedTuple):
    """One PASS call; ``family`` is normalized, ``raw_family`` the TE column."""

    chrom: str
    position: int
    family: str
    raw_family: str


def _group(row: dict[str, str]) -> str:
    cls = row.get("biological_class")
    if cls is None:
        return "all"
    if cls == "somatic_insertion" and row.get("cellular_fraction"):
        return f"somatic_{round(float(row['cellular_fraction']) * 100)}"
    return cls


def read_truth(path: str | Path) -> list[TruthEvent]:
    """Read a truth table (see the module docstring).

    Raises:
        ValueError: If ``chrom``, ``position`` or ``te_family`` is missing.
    """
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = {"chrom", "position", "te_family"} - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: truth table lacks columns {sorted(missing)}")
        out: list[TruthEvent] = []
        for row in reader:
            pos = int(row["position"])
            event_id = row.get("event_id") or f"{row['chrom']}:{pos}"
            out.append(TruthEvent(event_id, row["chrom"], pos,
                                  normalize_family(row["te_family"]),
                                  row["te_family"], _group(row)))  # fmt: skip
        return out


def read_calls(path: str | Path) -> list[CalledInsertion]:
    """Read a characTErized.txt (header required; every row is a PASS call).

    Raises:
        ValueError: On a missing header or a malformed ``chromosome.pos``.
    """
    with open(path) as fh:
        lines = fh.read().splitlines()
    if not lines or not lines[0].startswith(CHARACTERIZED_HEADER_START):
        raise ValueError(f"{path}: not a characTErized.txt (header missing)")
    out: list[CalledInsertion] = []
    for n, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        fields = line.split("\t")
        try:
            chrom, span = fields[3].rsplit(":", 1)
            _, end = span.split("..")
            out.append(CalledInsertion(chrom, int(end), normalize_family(fields[1]),
                                       fields[1]))  # fmt: skip
        except (IndexError, ValueError):
            raise ValueError(f"{path}: line {n}: bad row {line!r}") from None
    return out


class _Locus(NamedTuple):
    sequence_id: str
    start: int


class _Point(NamedTuple):
    locus: _Locus
    family: str


def match(
    truth: Sequence[TruthEvent], calls: Sequence[CalledInsertion], max_dist: int
) -> dict[int, int]:
    """``{truth index: call index}`` by the L3 ``greedy_match``."""
    sites = [TruthSite(t.chrom, t.position, t.family, "+") for t in truth]
    points = [_Point(_Locus(c.chrom, c.position), c.family) for c in calls]
    return dict(greedy_match(sites, points, max_dist))  # type: ignore[arg-type]


def _text(value: Fraction | None) -> str:
    return "" if value is None else f"{float(value):.4f}"


def _frac(num: int, den: int) -> Fraction | None:
    return Fraction(num, den) if den else None


@dataclass
class SideScore:
    """One side's score against the truth (see the module docstring)."""

    n_truth: int
    n_calls: int
    matched: dict[int, int]
    tp_wide: int

    @property
    def tp(self) -> int:
        return len(self.matched)

    @property
    def fp(self) -> int:
        return self.n_calls - self.tp

    @property
    def fn(self) -> int:
        return self.n_truth - self.tp

    @property
    def precision(self) -> Fraction | None:
        return _frac(self.tp, self.n_calls)

    @property
    def recall(self) -> Fraction | None:
        return _frac(self.tp, self.n_truth)

    @property
    def precision_text(self) -> str:
        return _text(self.precision)

    @property
    def recall_text(self) -> str:
        return _text(self.recall)

    def fields(self) -> tuple[object, ...]:
        """Values in ``SIDE_FIELDS`` order."""
        return (self.n_calls, self.tp, self.fp, self.fn, self.precision_text,
                self.recall_text, self.tp_wide,
                _text(_frac(self.tp_wide, self.n_calls)),
                _text(_frac(self.tp_wide, self.n_truth)))  # fmt: skip


def score_side(
    truth: Sequence[TruthEvent], calls: Sequence[CalledInsertion]
) -> SideScore:
    """Score ``calls`` at ``MAX_DIST`` (and ``WIDE_DIST`` for ``tp_wide``)."""
    return SideScore(len(truth), len(calls), match(truth, calls, MAX_DIST),
                     len(match(truth, calls, WIDE_DIST)))  # fmt: skip


@dataclass
class SampleResult:
    """Before vs after for one sample."""

    name: str
    dataset: str
    n_truth: int
    before: SideScore | None = None
    after: SideScore | None = None
    lost: list[tuple[TruthEvent, CalledInsertion]] = field(default_factory=list)
    gained: list[tuple[TruthEvent, CalledInsertion]] = field(default_factory=list)
    fp_removed: int = 0
    fp_new: int = 0
    by_group: dict[str, tuple[int, int, int]] = field(default_factory=dict)
    reasons: list[str] = field(default_factory=list)

    @property
    def passed(self) -> bool:
        return not self.reasons


def _fp_keys(side: SideScore, calls: Sequence[CalledInsertion]) -> Counter:
    used = set(side.matched.values())
    return Counter((c.chrom, c.position, c.family) for j, c in enumerate(calls)
                   if j not in used)  # fmt: skip


def verdict_reasons(before: SideScore, after: SideScore) -> list[str]:
    """Why ``after`` fails against ``before`` (empty: it passes)."""
    reasons: list[str] = []
    if before.n_truth == 0:
        if after.fp > before.fp:
            reasons.append(f"false calls {before.fp} -> {after.fp} (no truth insertions)")
        return reasons
    p_before = before.precision if before.precision is not None else Fraction(1)
    p_after = after.precision if after.precision is not None else Fraction(1)
    if p_after < p_before:
        reasons.append(f"precision {before.precision_text or 'n/a'} -> "
                       f"{after.precision_text or 'n/a'}")  # fmt: skip
    r_before, r_after = before.recall or Fraction(0), after.recall or Fraction(0)
    if r_after < r_before - RECALL_TOLERANCE:
        reasons.append(f"recall {before.recall_text} -> {after.recall_text} "
                       f"(drop > 0.5 points)")  # fmt: skip
    return reasons


def compare_sample(
    name: str,
    dataset: str,
    truth: Sequence[TruthEvent],
    before_calls: Sequence[CalledInsertion],
    after_calls: Sequence[CalledInsertion],
) -> SampleResult:
    """Score both sides, list lost/gained events and give the verdict."""
    before = score_side(truth, before_calls)
    after = score_side(truth, after_calls)
    res = SampleResult(name, dataset, len(truth), before, after)
    for i, t in enumerate(truth):
        if i in before.matched and i not in after.matched:
            res.lost.append((t, before_calls[before.matched[i]]))
        elif i in after.matched and i not in before.matched:
            res.gained.append((t, after_calls[after.matched[i]]))
    fp_b, fp_a = _fp_keys(before, before_calls), _fp_keys(after, after_calls)
    res.fp_removed = sum((fp_b - fp_a).values())
    res.fp_new = sum((fp_a - fp_b).values())
    groups: dict[str, list[int]] = {}
    for i, t in enumerate(truth):
        g = groups.setdefault(t.group, [0, 0, 0])
        g[0] += 1
        g[1] += i in before.matched
        g[2] += i in after.matched
    res.by_group = {k: (v[0], v[1], v[2]) for k, v in groups.items()}
    res.reasons = verdict_reasons(before, after)
    return res


def _write_tsv(path: str | Path, header: Sequence[str], rows: list[Sequence]) -> None:
    tmp = f"{path}.tmp"
    with open(tmp, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(f) for f in row) + "\n")
    os.replace(tmp, path)


def _load(row: dict[str, str]) -> SampleResult:
    name, dataset = row["sample"], row["dataset"]
    paths = [row["before"], row["after"]]
    if row["truth"] != NO_TRUTH:
        paths.append(row["truth"])
    missing = [p for p in paths if not os.path.isfile(p)]
    if missing:
        res = SampleResult(name, dataset, 0)
        res.reasons = [f"missing {p}" for p in missing]
        return res
    truth = [] if row["truth"] == NO_TRUTH else read_truth(row["truth"])
    return compare_sample(name, dataset, truth, read_calls(row["before"]),
                          read_calls(row["after"]))  # fmt: skip


def _print_sample(res: SampleResult) -> None:
    print(f"== {res.name} ({res.dataset}; truth insertions: {res.n_truth})")
    if res.before is None or res.after is None:
        print(f"  {res.name}: FAIL ({'; '.join(res.reasons)})")
        return
    print("  " + "\t".join(("side",) + SIDE_FIELDS))
    for side, score in (("before", res.before), ("after", res.after)):
        print("  " + "\t".join(str(f) for f in (side,) + score.fields()))
    for group, (n, tb, ta) in sorted(res.by_group.items()):
        print(f"  group {group}: n={n} tp_before={tb} tp_after={ta} "
              f"recall {_text(_frac(tb, n))} -> {_text(_frac(ta, n))}")  # fmt: skip
    print(f"  false calls removed={res.fp_removed} new={res.fp_new}; "
          f"true events lost={len(res.lost)} gained={len(res.gained)}")  # fmt: skip
    for tag, pairs in (("LOST", res.lost), ("GAINED", res.gained)):
        for t, c in pairs:
            side = "before" if tag == "LOST" else "after"
            print(f"{tag}\t{res.name}\t{t.event_id}\t{t.group}\t{t.raw_family}\t"
                  f"{t.chrom}:{t.position}\t{side} call {c.chrom}:{c.position} "
                  f"{c.raw_family}")  # fmt: skip
    status = "PASS" if res.passed else f"FAIL ({'; '.join(res.reasons)})"
    print(f"  {res.name}: {status}")


def _summary_row(res: SampleResult) -> list[object]:
    empty = ("",) * len(SIDE_FIELDS)
    return [res.name, res.dataset, res.n_truth,
            *(res.before.fields() if res.before else empty),
            *(res.after.fields() if res.after else empty),
            len(res.lost), len(res.gained), res.fp_removed, res.fp_new,
            "PASS" if res.passed else "FAIL", "; ".join(res.reasons)]  # fmt: skip


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--samples", required=True)
    parser.add_argument("--summary")
    parser.add_argument("--lost")
    args = parser.parse_args(argv)
    with open(args.samples, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        need = {"sample", "dataset", "truth", "before", "after"}
        if not need <= set(reader.fieldnames or ()):
            print(f"ERROR: {args.samples}: columns must include {sorted(need)}",
                  file=sys.stderr)  # fmt: skip
            return 2
        rows = list(reader)
    if not rows:
        print(f"ERROR: {args.samples}: no samples", file=sys.stderr)
        return 2
    results = [_load(row) for row in rows]
    for res in results:
        _print_sample(res)
        print()
    print("Summary (10 bp window):")
    print("  " + "\t".join(("sample", "calls_b", "calls_a", "tp_b", "tp_a",
                            "precision_b", "precision_a", "recall_b", "recall_a",
                            "lost", "verdict")))  # fmt: skip
    for res in results:
        b, a = res.before, res.after
        cols = ((b.n_calls, a.n_calls, b.tp, a.tp, b.precision_text, a.precision_text,
                 b.recall_text, a.recall_text) if b and a else ("",) * 8)  # fmt: skip
        print("  " + "\t".join(str(f) for f in (res.name, *cols, len(res.lost),
                                                 "PASS" if res.passed else "FAIL")))  # fmt: skip
    if args.summary:
        _write_tsv(args.summary, SUMMARY_COLUMNS, [_summary_row(r) for r in results])
    if args.lost:
        lost_rows = [(r.name, t.event_id, t.group, t.raw_family, t.chrom, t.position,
                      c.chrom, c.position, c.raw_family)
                     for r in results for t, c in r.lost]  # fmt: skip
        _write_tsv(args.lost, LOST_COLUMNS, lost_rows)
    print()
    print(f"GATE: {'PASS' if all(r.passed for r in results) else 'FAIL'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
