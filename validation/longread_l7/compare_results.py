"""Compare two run-all sample directories, before and after L7 (L7 gate).

Usage::

    compare_results.py BEFORE_DIR AFTER_DIR

Each directory is one sample's ``run-all -o``. Every file under
``results/`` (symlinks followed) is paired by relative path and compared
byte for byte; one tab-separated line per file:

- ``OK``          bytes equal
- ``DIFF``        bytes differ; the first differing line, 1-based, with both
                  sides' text (cut to 200 characters)
- ``ONLY_BEFORE`` / ``ONLY_AFTER``  the file exists on one side only
- ``IGNORED``     ``timing.tsv`` (lr-export's wall time and memory)

Then ``RESULTS: IDENTICAL`` or ``RESULTS: DIFFERENT`` with the counts
(``DIFFERENT`` also when nothing was compared).

Then the ``longread/`` row counts (not part of the verdict; L7 keeps one row
per call, so they should be equal), one line per table found on either side:

- ``ROWS  sites        before=N  after=M  skipped_after=K``  (placement)
- ``ROWS  genotypes    before=N  after=M  not_genotyped_after=K``  (genotype)
- ``ROWS  ref_absence  before=N  after=M  unannotated_after=K``  (genotype
  ``unannotated_deletion``; L7 no longer genotypes these rows)

``-`` stands for a missing table. The last line is ``COUNTS: EQUAL`` or
``COUNTS: DIFFERENT``.

Exit status: 0 when ``results/`` is identical (OK and IGNORED only, at least
one OK), 1 otherwise, 2 on a usage error (a missing ``results/``).
"""

from __future__ import annotations

import argparse
import filecmp
import gzip
import sys
from collections import Counter
from itertools import zip_longest
from pathlib import Path

IGNORED_NAMES = ("timing.tsv",)
MAX_SHOWN = 200
FAILING = ("DIFF", "ONLY_BEFORE", "ONLY_AFTER")
STATUSES = ("OK", "DIFF", "ONLY_BEFORE", "ONLY_AFTER", "IGNORED")
# (label, file suffix under longread/, column, value counted on the after side)
TABLES = (
    ("sites", ".sites.tsv.gz", "placement", "skipped"),
    ("genotypes", ".genotypes.tsv.gz", "genotype", "not_genotyped"),
    ("ref_absence", ".ref_absence.tsv.gz", "genotype", "unannotated_deletion"),
)
MARKER_NAMES = {"skipped": "skipped", "not_genotyped": "not_genotyped",
                "unannotated_deletion": "unannotated"}  # fmt: skip


def _show(line: bytes | None) -> str:
    if line is None:
        return "<EOF>"
    text = line.rstrip(b"\r\n").decode("utf-8", errors="replace")
    return text if len(text) <= MAX_SHOWN else text[:MAX_SHOWN] + "..."


def first_difference(before: Path, after: Path) -> str:
    """Where two files differ: the first unequal line, both sides shown."""
    with before.open("rb") as a, after.open("rb") as b:
        for number, (x, y) in enumerate(zip_longest(a, b), start=1):
            if x != y:
                return f"line {number}: before={_show(x)} | after={_show(y)}"
    return "bytes differ"  # not reached for files filecmp found unequal


def _files(root: Path) -> set[str]:
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}


def compare_results(before: Path, after: Path) -> dict[str, tuple[str, str]]:
    """``results/<rel>`` -> (status, detail) for every file on either side."""
    b_files, a_files = _files(before), _files(after)
    out: dict[str, tuple[str, str]] = {}
    for rel in sorted(b_files | a_files):
        key = f"results/{rel}"
        if rel.rsplit("/", 1)[-1] in IGNORED_NAMES:
            out[key] = ("IGNORED", "")
        elif rel not in a_files:
            out[key] = ("ONLY_BEFORE", "")
        elif rel not in b_files:
            out[key] = ("ONLY_AFTER", "")
        elif filecmp.cmp(before / rel, after / rel, shallow=False):
            out[key] = ("OK", "")
        else:
            out[key] = ("DIFF", first_difference(before / rel, after / rel))
    return out


def table_counts(path: Path, column: str, value: str) -> tuple[int, int]:
    """(rows, rows whose ``column`` equals ``value``) of a stage TSV.gz table.

    Line 1 is the ``#relocate3:`` schema line, line 2 the column header.
    """
    with gzip.open(path, "rt") as fh:
        fh.readline()
        header = fh.readline().rstrip("\n").split("\t")
        idx = header.index(column)
        rows = marked = 0
        for line in fh:
            if not line.strip():
                continue
            rows += 1
            marked += line.rstrip("\n").split("\t")[idx] == value
    return rows, marked


def _find(sample: Path, suffix: str) -> Path | None:
    found = sorted((sample / "longread").glob(f"*{suffix}"))
    return found[0] if found else None


def row_lines(before: Path, after: Path) -> tuple[list[str], bool]:
    """The ``ROWS`` lines and whether every table's row count is equal."""
    lines, equal = [], True
    for label, suffix, column, value in TABLES:
        b, a = _find(before, suffix), _find(after, suffix)
        if b is None and a is None:
            continue
        nb = table_counts(b, column, value)[0] if b else None
        na, marked = table_counts(a, column, value) if a else (None, None)
        equal &= nb == na
        lines.append("\t".join((
            "ROWS", label, f"before={'-' if nb is None else nb}",
            f"after={'-' if na is None else na}",
            f"{MARKER_NAMES[value]}_after={'-' if marked is None else marked}",
        )))  # fmt: skip
    return lines, equal


def main(argv: list[str] | None = None) -> int:
    """Command line; return the exit status."""
    parser = argparse.ArgumentParser(
        description="Compare two run-all sample directories' results/ byte for "
        "byte (exit 0 identical, 1 different) and report longread/ row counts"
    )
    parser.add_argument("before_dir", type=Path, help="run-all -o of the before run")
    parser.add_argument("after_dir", type=Path, help="run-all -o of the after run")
    args = parser.parse_args(argv)
    for d in (args.before_dir, args.after_dir):
        if not (d / "results").is_dir():
            print(f"ERROR: {d / 'results'} is not a directory", file=sys.stderr)
            return 2

    results = compare_results(args.before_dir / "results", args.after_dir / "results")
    for rel, (status, detail) in results.items():
        print("\t".join(filter(None, (status, rel, detail))))
    counts = Counter(status for status, _ in results.values())
    summary = ", ".join(f"{counts[s]} {s}" for s in STATUSES)
    failed = any(counts[s] for s in FAILING)
    if counts["OK"] == 0:
        print(f"RESULTS: DIFFERENT (nothing compared: {summary})")
        failed = True
    else:
        print(f"RESULTS: {'DIFFERENT' if failed else 'IDENTICAL'} ({summary})")

    lines, equal = row_lines(args.before_dir, args.after_dir)
    for line in lines:
        print(line)
    print(f"COUNTS: {'EQUAL' if equal else 'DIFFERENT'}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
