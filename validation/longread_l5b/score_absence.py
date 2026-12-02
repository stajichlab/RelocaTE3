"""Score reference-TE absences against a truth table of deleted copies (L5b gate).

**Truth copies** are the rows of ``truth_absence.tsv`` (``copy_id family name
chrom start end length class``; ``start``/``end`` 1-based inclusive, taken as
0-based half-open ``[start - 1, end)``; ``length = end - start + 1``;
``class`` homozygous or heterozygous). Each truth copy must be in the
annotation (``--annotation``, read with
:func:`RelocaTE3.longread.refte.read_annotation` and ``include_non_te=True``)
with the same sequence and interval. Copies whose RepeatMasker class is not a
TE class (:func:`RelocaTE3.longread.refte.is_non_te`: Simple_repeat,
Satellite, ...) are counted in ``n_truth_non_te`` and left out of the scored
truth, as ``lr-absence`` skips them by default; ``--include-non-te`` keeps
them (``n_truth_non_te`` is reported either way).

**Called absences** are the ``lr-absence`` rows with genotype ``homozygous``
or ``heterozygous`` (``--include-somatic`` adds ``somatic_loss``); ``other``
and ``unannotated_deletion`` rows are never called. ``unannotated`` counts
the ``unannotated_deletion`` rows.

**Matching**: a (truth, call) pair is a candidate when the call's
``copy_id`` equals the truth ``copy_id``, or when, on the same sequence, the
deletion span ``[del_start, del_end)`` and the truth copy overlap by at least
``min_overlap`` (0.8) of each one's length (reciprocal overlap). Candidates
are taken greedily one-to-one, largest reciprocal overlap first (ties: same
copy id first, then truth row order, then call order); ``tp`` is the number
of pairs taken.

- ``recall = tp / n_truth``, ``precision = tp / n_called``.
- ``class_matched``: matched pairs (every truth class is hom or het, so this
  equals ``tp``); ``class_correct``: those whose called genotype equals the
  truth class; ``class_accuracy = class_correct / class_matched``.
- With ``--control``: ``control_called``, the called rows (same rule) of the
  reference-only control's table; empty without it. The control must name
  the sample's ``reference_id``, else ``ValueError``.

Ratios are 4-decimal strings, empty when there is nothing to divide by.

``--per-bin PATH`` writes one row per truth length bin (``<500``,
``500-999``, ``1000-2999``, ``3000-5999``, ``>=6000``; bins by the truth
``length``): ``n_truth``, ``tp``, ``recall``, ``class_correct`` and, over the
matched calls, the median ``allele_fraction``, ``alt_reads`` and
``ref_reads`` (4-decimal strings, empty without a match). An existing
``PATH`` is refused (``FileExistsError``).

Inputs:
    --truth       truth_absence.tsv of the absence panel
    --absences    <sample>.ref_absence.tsv.gz from ``relocaTE3 lr-absence``
    --annotation  the panel's annotation (GFF3 with RepeatMasker ``Class=``;
                  a BED has no class, so every copy counts as a TE)
    --control     optional ref_absence table from the reference-only control

Output: one TSV row on stdout (columns in ``COLUMNS``), preceded by the header
line with ``--header``.

Usage:
    score_absence.py --truth T --absences A --annotation G --label L \
        [--control K] [--include-somatic] [--include-non-te] \
        [--min-overlap 0.8] [--header] [--per-bin P]
"""

from __future__ import annotations

import argparse
import csv
import os
import statistics
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import NamedTuple

from RelocaTE3.longread.model import UNANNOTATED, RefAbsence
from RelocaTE3.longread.refte import is_non_te, read_annotation
from RelocaTE3.longread.tables import read_ref_absences

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "longread_l4"))
from score_placement import _ratio, _write_lines  # noqa: E402

COLUMNS = (
    "label", "n_truth", "n_truth_non_te", "n_called", "tp", "recall",
    "precision", "class_matched", "class_correct", "class_accuracy",
    "unannotated", "control_called",
)  # fmt: skip
PER_BIN_COLUMNS = (
    "bin", "n_truth", "tp", "recall", "class_correct", "median_af",
    "median_alt_reads", "median_ref_reads",
)  # fmt: skip

TRUTH_CLASSES = ("homozygous", "heterozygous")
CALLED = ("homozygous", "heterozygous")
SOMATIC = "somatic_loss"
# (label, lowest length, highest length or None), lengths in bp.
BINS = (
    ("<500", 0, 499),
    ("500-999", 500, 999),
    ("1000-2999", 1000, 2999),
    ("3000-5999", 3000, 5999),
    (">=6000", 6000, None),
)


class TruthCopy(NamedTuple):
    """One deleted truth copy (0-based half-open interval)."""

    copy_id: str
    chrom: str
    start: int
    end: int
    length: int
    cls: str


def read_truth_absence(path: str | Path) -> list[TruthCopy]:
    """Return the truth copies in row order.

    Raises:
        ValueError: On a missing column, a class other than homozygous /
            heterozygous, a bad interval or a ``length`` that is not
            ``end - start + 1``.
    """
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        need = {"copy_id", "chrom", "start", "end", "length", "class"}
        missing = need - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: truth table lacks columns {sorted(missing)}")
        out: list[TruthCopy] = []
        for row in reader:
            where = f"{path}: line {reader.line_num} ({row['copy_id']})"
            cls = row["class"].rstrip("\r")
            if cls not in TRUTH_CLASSES:
                raise ValueError(f"{where}: class {cls!r} is not homozygous or "
                                 "heterozygous")  # fmt: skip
            start1, end1, length = (
                int(row["start"]),
                int(row["end"]),
                int(row["length"]),
            )
            if not 1 <= start1 <= end1:
                raise ValueError(f"{where}: bad interval {start1}-{end1}")
            if length != end1 - start1 + 1:
                raise ValueError(f"{where}: length {length} != end - start + 1 "
                                 f"({end1 - start1 + 1})")  # fmt: skip
            out.append(TruthCopy(row["copy_id"], row["chrom"], start1 - 1, end1,
                                 length, cls))  # fmt: skip
        return out


def non_te_ids(truth: Sequence[TruthCopy], annotation: str | Path) -> set[str]:
    """Return the ids of the truth copies whose annotated class is not a TE.

    Raises:
        ValueError: If a truth copy is not in the annotation, or is there on
            another sequence or interval.
    """
    copies = {c.copy_id: c for c in read_annotation(annotation, include_non_te=True)}
    out: set[str] = set()
    for t in truth:
        c = copies.get(t.copy_id)
        if c is None:
            raise ValueError(f"truth copy {t.copy_id} is not in {annotation}")
        if (c.sequence_id, c.start, c.end) != (t.chrom, t.start, t.end):
            raise ValueError(
                f"truth copy {t.copy_id} is {t.chrom}:[{t.start}, {t.end}) but "
                f"{annotation} has {c.sequence_id}:[{c.start}, {c.end})"
            )
        if is_non_te(c.rm_class):
            out.add(t.copy_id)
    return out


def _read(path: str | Path) -> tuple[str, list[RefAbsence]]:
    meta, rows = read_ref_absences(path)
    return meta["reference_id"], list(rows)


def called_of(rows: Sequence[RefAbsence], include_somatic: bool) -> list[RefAbsence]:
    """Rows whose genotype counts as a called absence."""
    keep = (*CALLED, SOMATIC) if include_somatic else CALLED
    return [r for r in rows if r.genotype in keep]


def reciprocal_overlap(a: tuple[int, int], b: tuple[int, int]) -> float:
    """Overlap of two half-open intervals as the smaller fraction of each."""
    ov = min(a[1], b[1]) - max(a[0], b[0])
    if ov <= 0:
        return 0.0
    return min(ov / (a[1] - a[0]), ov / (b[1] - b[0]))


def match(
    truth: Sequence[TruthCopy], calls: Sequence[RefAbsence], min_overlap: float
) -> list[tuple[int, int]]:
    """Greedy one-to-one (truth index, call index) pairs; see the module doc."""
    cands: list[tuple[float, bool, int, int]] = []
    for i, t in enumerate(truth):
        for j, c in enumerate(calls):
            same_id = c.copy_id == t.copy_id
            ov = (reciprocal_overlap((t.start, t.end), (c.del_start, c.del_end))
                  if c.sequence_id == t.chrom else 0.0)  # fmt: skip
            if same_id or ov >= min_overlap:
                cands.append((ov, same_id, i, j))
    cands.sort(key=lambda x: (-x[0], not x[1], x[2], x[3]))
    used_t: set[int] = set()
    used_c: set[int] = set()
    pairs: list[tuple[int, int]] = []
    for _, _, i, j in cands:
        if i in used_t or j in used_c:
            continue
        used_t.add(i)
        used_c.add(j)
        pairs.append((i, j))
    return sorted(pairs)


def _median(values: Sequence[float]) -> str:
    return f"{statistics.median(values):.4f}" if values else ""


def _bin_of(length: int) -> str:
    for label, lo, hi in BINS:
        if length >= lo and (hi is None or length <= hi):
            return label
    raise ValueError(f"length {length} in no bin")


def score(
    truth_path: str | Path,
    absences_path: str | Path,
    annotation_path: str | Path,
    *,
    control_path: str | Path | None = None,
    label: str = "",
    include_somatic: bool = False,
    include_non_te: bool = False,
    min_overlap: float = 0.8,
    per_bin: str | Path | None = None,
) -> dict[str, object]:
    """Score one sample's absences (and optional control) against the truth.

    Returns:
        A dict keyed by ``COLUMNS`` (in that order).

    Raises:
        FileExistsError: If ``per_bin`` exists.
        ValueError: On a bad truth row, a truth copy missing from or
            disagreeing with the annotation, a control whose
            ``reference_id`` differs, or ``min_overlap`` outside (0, 1].
    """
    if not 0.0 < min_overlap <= 1.0:
        raise ValueError(f"min_overlap must be in (0, 1], got {min_overlap}")
    if per_bin is not None and os.path.lexists(per_bin):
        raise FileExistsError(f"output exists: {per_bin}")
    all_truth = read_truth_absence(truth_path)
    non_te = non_te_ids(all_truth, annotation_path)
    truth = [t for t in all_truth if include_non_te or t.copy_id not in non_te]
    sample_ref, rows = _read(absences_path)
    calls = called_of(rows, include_somatic)
    control_called: object = ""
    if control_path is not None:
        control_ref, control = _read(control_path)
        if control_ref != sample_ref:
            raise ValueError(
                f"{control_path}: control reference_id {control_ref!r} differs "
                f"from the sample's {sample_ref!r} ({absences_path})"
            )
        control_called = len(called_of(control, include_somatic))

    pairs = match(truth, calls, min_overlap)
    tp = len(pairs)
    correct = sum(calls[j].genotype == truth[i].cls for i, j in pairs)
    row: dict[str, object] = {
        "label": label,
        "n_truth": len(truth),
        "n_truth_non_te": len(non_te),
        "n_called": len(calls),
        "tp": tp,
        "recall": _ratio(tp, len(truth)),
        "precision": _ratio(tp, len(calls)),
        "class_matched": tp,
        "class_correct": correct,
        "class_accuracy": _ratio(correct, tp),
        "unannotated": sum(r.genotype == UNANNOTATED for r in rows),
        "control_called": control_called,
    }

    if per_bin is not None:
        out = []
        for label_bin, _, _ in BINS:
            idx = [i for i, t in enumerate(truth) if _bin_of(t.length) == label_bin]
            got = [(i, j) for i, j in pairs if i in set(idx)]
            hits = [calls[j] for _, j in got]
            out.append((
                label_bin, len(idx), len(got), _ratio(len(got), len(idx)),
                sum(calls[j].genotype == truth[i].cls for i, j in got),
                _median([c.allele_fraction for c in hits]),
                _median([c.alt_reads for c in hits]),
                _median([c.ref_reads for c in hits]),
            ))  # fmt: skip
        _write_lines(per_bin, PER_BIN_COLUMNS, out)
    return row


def main(argv: Sequence[str] | None = None) -> int:
    """Print one TSV row (and optionally the header) to stdout."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--truth", required=True, help="truth_absence.tsv")
    parser.add_argument("--absences", required=True,
                        help="sample ref_absence.tsv.gz")  # fmt: skip
    parser.add_argument("--annotation", required=True,
                        help="panel annotation (GFF3 with Class=)")  # fmt: skip
    parser.add_argument("--control", default=None,
                        help="reference-only control ref_absence.tsv.gz")  # fmt: skip
    parser.add_argument("--label", required=True, help="row label")
    parser.add_argument("--include-somatic", action="store_true",
                        help="count somatic_loss rows as called")  # fmt: skip
    parser.add_argument("--include-non-te", action="store_true",
                        help="keep truth copies of non-TE classes")  # fmt: skip
    parser.add_argument("--min-overlap", type=float, default=0.8,
                        help="smallest reciprocal overlap of a match")  # fmt: skip
    parser.add_argument("--header", action="store_true", help="print the header")
    parser.add_argument("--per-bin", default=None,
                        help="write the per-length-bin TSV here")  # fmt: skip
    args = parser.parse_args(argv)
    row = score(
        args.truth, args.absences, args.annotation, control_path=args.control,
        label=args.label, include_somatic=args.include_somatic,
        include_non_te=args.include_non_te, min_overlap=args.min_overlap,
        per_bin=args.per_bin,
    )  # fmt: skip
    if args.header:
        sys.stdout.write("\t".join(COLUMNS) + "\n")
    sys.stdout.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
