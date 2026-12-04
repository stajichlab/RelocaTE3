"""Compare a run-all sample directory with the pipeline's (L6 parity check).

Usage::

    compare_outputs.py CLI_DIR NF_DIR [--ignore GLOB ...] [--samtools PATH]

Both directories are walked (symlinks followed) and files are paired by
relative path. Each file is reported on one tab-separated line:

- ``OK``        contents equal
- ``DIFF``      contents differ; the first differing line (or BAM record),
                1-based, with both sides' text (cut to 200 characters)
- ``ONLY_CLI`` / ``ONLY_NF``  the file exists on one side only
- ``SKIP``      an alignment index (``.bai``, ``.csi``, ``.crai``): present on
                both sides, bytes not compared (the BAM is compared by records)
- ``IGNORED``   matched an ignore rule, on either or both sides

How contents are compared:

- ``*.gz``: unzipped, line by line (gzip headers, which carry a time stamp
  and file name, are not compared);
- ``*.bam`` / ``*.cram``: ``samtools view`` records without the header (the
  ``@PG`` lines hold each run's command line and paths), line by line;
- anything else: line by line, as bytes;
- ``*.lr.meta.tsv`` (lr-align's sidecar): the ``genome`` row is dropped
  first. It holds the genome's resolved absolute path, which depends on
  where each run's genome lives, not on what was computed.

Ignored by default: every file named ``timing.tsv`` (wall time and memory;
the pipeline does not publish it). ``--ignore GLOB`` adds rules, matched
against the relative path and against the file name (``fnmatch``).

Exit status: 0 when nothing differs (OK, SKIP and IGNORED only), 1 when any
file is DIFF, ONLY_CLI or ONLY_NF, 2 on a usage error. The last line is
``IDENTICAL`` or ``DIFFERENT`` with the counts.
"""

from __future__ import annotations

import argparse
import fnmatch
import gzip
import subprocess
import sys
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass
from itertools import zip_longest
from pathlib import Path

DEFAULT_IGNORE = ("timing.tsv",)
INDEX_SUFFIXES = (".bai", ".csi", ".crai")
ALIGNMENT_SUFFIXES = (".bam", ".cram")
SIDECAR_SUFFIX = ".lr.meta.tsv"
SIDECAR_IGNORED_KEYS = (b"genome",)
MAX_SHOWN = 200
FAILING = ("DIFF", "ONLY_CLI", "ONLY_NF")


@dataclass(frozen=True)
class Result:
    """Outcome for one relative path."""

    status: str
    detail: str = ""


def _text_lines(path: Path) -> Iterator[bytes]:
    with path.open("rb") as fh:
        yield from fh


def _gz_lines(path: Path) -> Iterator[bytes]:
    with gzip.open(path, "rb") as fh:
        yield from fh


def _sidecar_lines(path: Path) -> Iterator[bytes]:
    for line in _text_lines(path):
        if line.split(b"\t", 1)[0] not in SIDECAR_IGNORED_KEYS:
            yield line


def _alignment_lines(path: Path, samtools: str) -> Iterator[bytes]:
    proc = subprocess.Popen([samtools, "view", str(path)], stdout=subprocess.PIPE)
    assert proc.stdout is not None
    try:
        yield from proc.stdout
    finally:
        proc.stdout.close()
        status = proc.wait()
    if status != 0:
        raise RuntimeError(f"samtools view {path} failed (exit {status})")


def _lines(path: Path, samtools: str) -> tuple[Iterator[bytes], str]:
    """The comparable lines of ``path`` and what one line is called."""
    name = path.name
    if name.endswith(".gz"):
        return _gz_lines(path), "line"
    if name.endswith(ALIGNMENT_SUFFIXES):
        return _alignment_lines(path, samtools), "record"
    if name.endswith(SIDECAR_SUFFIX):
        return _sidecar_lines(path), "line"
    return _text_lines(path), "line"


def _show(line: bytes | None) -> str:
    if line is None:
        return "<EOF>"
    text = line.rstrip(b"\r\n").decode("utf-8", errors="replace")
    return text if len(text) <= MAX_SHOWN else text[:MAX_SHOWN] + "..."


def compare_files(cli: Path, nf: Path, samtools: str = "samtools") -> Result:
    """Compare one pair of files (see the module docstring for how)."""
    if cli.name.endswith(INDEX_SUFFIXES):
        return Result("SKIP", "alignment index; the alignment is compared by records")
    cli_lines, unit = _lines(cli, samtools)
    nf_lines, _ = _lines(nf, samtools)
    for number, (a, b) in enumerate(zip_longest(cli_lines, nf_lines), start=1):
        if a != b:
            return Result("DIFF", f"{unit} {number}: cli={_show(a)} | nf={_show(b)}")
    return Result("OK")


def _files(root: Path) -> set[str]:
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}


def _ignored(rel: str, rules: tuple[str, ...]) -> bool:
    name = rel.rsplit("/", 1)[-1]
    return any(fnmatch.fnmatch(rel, g) or fnmatch.fnmatch(name, g) for g in rules)


def compare_dirs(cli: Path, nf: Path, ignore: tuple[str, ...] = DEFAULT_IGNORE,
                 samtools: str = "samtools") -> dict[str, Result]:  # fmt: skip
    """Every relative path under either directory and its result, sorted."""
    cli_files, nf_files = _files(cli), _files(nf)
    results: dict[str, Result] = {}
    for rel in sorted(cli_files | nf_files):
        if _ignored(rel, ignore):
            results[rel] = Result("IGNORED")
        elif rel not in nf_files:
            results[rel] = Result("ONLY_CLI")
        elif rel not in cli_files:
            results[rel] = Result("ONLY_NF")
        else:
            results[rel] = compare_files(cli / rel, nf / rel, samtools)
    return results


def main(argv: list[str] | None = None) -> int:
    """Command line: compare two sample directories; return the exit status."""
    parser = argparse.ArgumentParser(
        description="Compare a run-all sample directory with the pipeline's "
        "(contents, unzipped; exit 0 identical, 1 different)"
    )
    parser.add_argument("cli_dir", type=Path, help="run-all -o directory of the sample")
    parser.add_argument(
        "nf_dir", type=Path, help="pipeline <outdir>/<sample> directory"
    )
    parser.add_argument("--ignore", action="append", default=[], metavar="GLOB",
                        help="also ignore files matching GLOB (relative path or "
                        "file name); timing.tsv is always ignored")  # fmt: skip
    parser.add_argument("--samtools", default="samtools",
                        help="samtools executable (BAM/CRAM records)")  # fmt: skip
    args = parser.parse_args(argv)
    for d in (args.cli_dir, args.nf_dir):
        if not d.is_dir():
            print(f"ERROR: {d} is not a directory", file=sys.stderr)
            return 2

    results = compare_dirs(args.cli_dir, args.nf_dir,
                           DEFAULT_IGNORE + tuple(args.ignore), args.samtools)  # fmt: skip
    for rel, result in results.items():
        print("\t".join(filter(None, (result.status, rel, result.detail))))
    counts = Counter(r.status for r in results.values())
    summary = ", ".join(f"{counts[s]} {s}" for s in
                        ("OK", "DIFF", "ONLY_CLI", "ONLY_NF", "SKIP", "IGNORED"))  # fmt: skip
    failed = any(counts[s] for s in FAILING)
    if not results or counts["OK"] == 0:
        print(f"DIFFERENT (nothing compared: {summary})")
        return 1
    print(f"{'DIFFERENT' if failed else 'IDENTICAL'} ({summary})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
