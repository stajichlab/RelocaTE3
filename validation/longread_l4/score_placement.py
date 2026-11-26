"""Score placed long-read sites against a truth table of insertions (L4 gate).

**Scored sites** are the sites whose call PASSes (no filter failed) and whose
call tier is in ``tiers`` (default ``spanning``; the short-read-length panel
uses ``spanning,clip_only``). A site's position is its ``breakpoint`` and its
family is the first of ``families``, or the call's family when ``families``
is empty.

**Matching** is the L3 rule (``validation/longread_l3/score_calls.py``
``greedy_match``): greedy one-to-one, same ``sequence_id``,
``abs(breakpoint - truth position) <= max_dist``, same family, nearest pairs
first; ``tp`` is the number of pairs taken.

- ``recall = tp / n_truth``, ``precision = tp / n_scored``,
  ``f1 = 2 * tp / (n_truth + n_scored)``.
- ``bp_exact``: matched pairs with ``breakpoint == truth position``;
  ``tsd_exact``: matched pairs whose ``tsd`` equals the truth ``tsd``
  (case-insensitive). Their rates are over ``tp``.
- ``placed`` (``consensus`` + ``single_read``), ``unplaced``, ``one_sided``:
  scored sites by placement. ``split_sites``: scored sites with a
  ``split_from``.
- With ``--te-library``: ``n_long`` truth sites whose family's TE length (from
  the library FASTA) is ``>= long_te_min``, ``tp_long`` of them matched and
  ``recall_long``; a truth family absent from the library raises
  ``ValueError``. Empty without a library.
- With ``--control``: ``control_scored``, the scored sites (same rule) on the
  reference-only control; empty without it.

Ratios are 4-decimal strings, empty when the denominator is 0.

Every site row must carry its file's metadata ``reference_id``, and a control
must name the sample's ``reference_id``; otherwise ``ValueError``.

``--per-family PATH`` writes ``family n_truth tp recall n_scored precision
bp_exact tsd_exact`` per family in the truth or the scored sites, sorted by
name. ``--tsd-lengths PATH`` writes ``truth_tsd_length called_tsd_length n``
over matched pairs, sorted. An existing ``PATH`` is refused
(``FileExistsError``).

Inputs:
    --truth       truth_events.tsv (``chrom``, ``position`` (0-based
                  insertion point), ``te_family``, ``strand``, ``tsd``)
    --sites       <sample>.sites.tsv.gz from ``relocaTE3 lr-place``
    --control     optional sites file from the reference-only control reads
    --te-library  optional TE library FASTA, for the long-TE subset

Output: one TSV row on stdout (columns in ``COLUMNS``), preceded by the header
line with ``--header``.

Usage:
    score_placement.py --truth T --sites S --label L [--control K] \
        [--tiers spanning,clip_only] [--max-dist 50] [--te-library F] \
        [--long-te-min 4000] [--header] [--per-family P] [--tsd-lengths P]
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import os
import sys
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

from RelocaTE3.longread.model import Call, CallTier, Placement, Site
from RelocaTE3.longread.tables import read_sites

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "longread_l3"))
from score_calls import greedy_match, read_truth  # noqa: E402

COLUMNS = (
    "label", "n_truth", "n_scored", "tp", "recall", "precision", "f1",
    "bp_exact", "bp_exact_rate", "tsd_exact", "tsd_exact_rate", "placed",
    "unplaced", "one_sided", "split_sites", "n_long", "tp_long",
    "recall_long", "control_scored",
)  # fmt: skip

PER_FAMILY_COLUMNS = ("family", "n_truth", "tp", "recall", "n_scored",
                      "precision", "bp_exact", "tsd_exact")  # fmt: skip
TSD_LENGTH_COLUMNS = ("truth_tsd_length", "called_tsd_length", "n")


def read_truth_tsds(path: str | Path) -> list[str]:
    """Return the ``tsd`` column of a truth table, in row order (upper case)."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if "tsd" not in (reader.fieldnames or ()):
            raise ValueError(f"{path}: truth table lacks column 'tsd'")
        return [row["tsd"].upper() for row in reader]


def read_te_lengths(path: str | Path) -> dict[str, int]:
    """Return ``{name: sequence length}`` for a FASTA (name = first word)."""
    lengths: dict[str, int] = {}
    name: str | None = None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def site_family(site: Site) -> str:
    """First family of the insert, else the call's family."""
    return site.families[0] if site.families else site.call.family


def read_checked_sites(path: str | Path) -> tuple[str, list[Site]]:
    """Return the metadata ``reference_id`` and all sites in ``path``.

    Raises:
        ValueError: If a site's call ``reference_id`` differs from the file's.
    """
    meta, sites = read_sites(path)
    reference_id = meta["reference_id"]
    out: list[Site] = []
    for s in sites:
        if s.call.locus.reference_id != reference_id:
            raise ValueError(
                f"{path}: site {s.site_id} has reference_id "
                f"{s.call.locus.reference_id!r}, file metadata says {reference_id!r}"
            )
        out.append(s)
    return reference_id, out


def scored_of(sites: Sequence[Site], tiers: Sequence[CallTier]) -> list[Site]:
    """PASS sites whose call tier is in ``tiers``."""
    return [s for s in sites if s.call.passed and s.call.tier in tiers]


def _as_call(site: Site) -> Call:
    """The site's call moved to its breakpoint and named by its first family."""
    locus = dataclasses.replace(site.call.locus, start=site.breakpoint,
                                end=site.breakpoint)  # fmt: skip
    return dataclasses.replace(site.call, locus=locus, family=site_family(site))


def _ratio(num: int, den: int) -> str:
    return f"{num / den:.4f}" if den else ""


def _parse_tiers(tiers: Sequence[str | CallTier]) -> tuple[CallTier, ...]:
    out: list[CallTier] = []
    for t in tiers:
        try:
            out.append(CallTier(t))
        except ValueError:
            known = ", ".join(x.value for x in CallTier)
            raise ValueError(f"unknown tier {t!r} (known: {known})") from None
    if not out:
        raise ValueError("no tier to score")
    return tuple(out)


def _write_lines(path: str | Path, header: Sequence[str], rows: list[tuple]) -> None:
    lines = ["\t".join(header)] + ["\t".join(str(f) for f in r) for r in rows]
    with open(path, "x") as fh:
        fh.write("\n".join(lines) + "\n")


def score(
    truth_path: str | Path,
    sites_path: str | Path,
    *,
    control_path: str | Path | None = None,
    max_dist: int = 50,
    label: str = "",
    tiers: Sequence[str | CallTier] = ("spanning",),
    te_library: str | Path | None = None,
    long_te_min: int = 4000,
    per_family: str | Path | None = None,
    tsd_lengths: str | Path | None = None,
) -> dict[str, object]:
    """Score one sample's sites (and optional control) against the truth.

    Returns:
        A dict keyed by ``COLUMNS`` (in that order).

    Raises:
        FileExistsError: If ``per_family`` or ``tsd_lengths`` exists.
        ValueError: On a bad truth row, a site or control whose
            ``reference_id`` disagrees, an unknown tier, a negative
            ``max_dist`` or a truth family missing from ``te_library``.
    """
    if max_dist < 0:
        raise ValueError(f"max_dist must be >= 0, got {max_dist}")
    tier_set = _parse_tiers(tiers)
    for extra in (per_family, tsd_lengths):
        if extra is not None and os.path.lexists(extra):
            raise FileExistsError(f"output exists: {extra}")
    truth = read_truth(truth_path)
    truth_tsds = read_truth_tsds(truth_path)
    sample_ref, sites = read_checked_sites(sites_path)
    scored = scored_of(sites, tier_set)
    control: list[Site] | None = None
    if control_path is not None:
        control_ref, control = read_checked_sites(control_path)
        if control_ref != sample_ref:
            raise ValueError(
                f"{control_path}: control reference_id {control_ref!r} differs "
                f"from the sample's {sample_ref!r} ({sites_path})"
            )
    te_lengths = read_te_lengths(te_library) if te_library is not None else None

    matched = greedy_match(truth, [_as_call(s) for s in scored], max_dist)
    tp = len(matched)
    bp_ok = [scored[j].breakpoint == truth[i].position for i, j in matched]
    tsd_ok = [scored[j].tsd.upper() == truth_tsds[i] for i, j in matched]
    placements = Counter(s.placement for s in scored)
    n_truth, n_scored = len(truth), len(scored)
    row: dict[str, object] = {
        "label": label,
        "n_truth": n_truth,
        "n_scored": n_scored,
        "tp": tp,
        "recall": _ratio(tp, n_truth),
        "precision": _ratio(tp, n_scored),
        "f1": _ratio(2 * tp, n_truth + n_scored),
        "bp_exact": sum(bp_ok),
        "bp_exact_rate": _ratio(sum(bp_ok), tp),
        "tsd_exact": sum(tsd_ok),
        "tsd_exact_rate": _ratio(sum(tsd_ok), tp),
        "placed": placements[Placement.CONSENSUS] + placements[Placement.SINGLE_READ],
        "unplaced": placements[Placement.UNPLACED],
        "one_sided": placements[Placement.ONE_SIDED],
        "split_sites": sum(bool(s.split_from) for s in scored),
        "n_long": "",
        "tp_long": "",
        "recall_long": "",
        "control_scored": "",
    }
    if te_lengths is not None:
        missing = sorted({t.family for t in truth} - set(te_lengths))
        if missing:
            raise ValueError(f"{te_library}: no TE length for truth families {missing}")
        long_idx = {
            i for i, t in enumerate(truth) if te_lengths[t.family] >= long_te_min
        }
        tp_long = sum(i in long_idx for i, _ in matched)
        row["n_long"] = len(long_idx)
        row["tp_long"] = tp_long
        row["recall_long"] = _ratio(tp_long, len(long_idx))
    if control is not None:
        row["control_scored"] = len(scored_of(control, tier_set))

    if per_family is not None:
        n_t = Counter(t.family for t in truth)
        n_s = Counter(site_family(s) for s in scored)
        tp_f = Counter(truth[i].family for i, _ in matched)
        bp_f = Counter(truth[i].family for (i, _), ok in zip(matched, bp_ok) if ok)
        tsd_f = Counter(truth[i].family for (i, _), ok in zip(matched, tsd_ok) if ok)
        rows = [(f, n_t[f], tp_f[f], _ratio(tp_f[f], n_t[f]), n_s[f],
                 _ratio(tp_f[f], n_s[f]), bp_f[f], tsd_f[f])
                for f in sorted(set(n_t) | set(n_s))]  # fmt: skip
        _write_lines(per_family, PER_FAMILY_COLUMNS, rows)
    if tsd_lengths is not None:
        pairs = Counter((len(truth_tsds[i]), len(scored[j].tsd)) for i, j in matched)
        _write_lines(tsd_lengths, TSD_LENGTH_COLUMNS,
                     [(t, c, n) for (t, c), n in sorted(pairs.items())])  # fmt: skip
    return row


def main(argv: Sequence[str] | None = None) -> int:
    """Print one TSV row (and optionally the header) to stdout."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--truth", required=True, help="truth_events.tsv")
    parser.add_argument("--sites", required=True, help="sample sites.tsv.gz")
    parser.add_argument("--control", default=None,
                        help="reference-only control sites.tsv.gz")  # fmt: skip
    parser.add_argument("--tiers", default="spanning",
                        help="comma-separated call tiers to score")  # fmt: skip
    parser.add_argument("--max-dist", type=int, default=50,
                        help="largest |breakpoint - truth position| (bp)")  # fmt: skip
    parser.add_argument("--te-library", default=None,
                        help="TE library FASTA, for TE lengths (long-TE subset)")  # fmt: skip
    parser.add_argument("--long-te-min", type=int, default=4000,
                        help="smallest TE length counted as long (bp)")  # fmt: skip
    parser.add_argument("--label", required=True, help="row label")
    parser.add_argument("--header", action="store_true", help="print the header")
    parser.add_argument("--per-family", default=None,
                        help="write per-family TSV here")  # fmt: skip
    parser.add_argument("--tsd-lengths", default=None,
                        help="write (truth, called) TSD length counts here")  # fmt: skip
    args = parser.parse_args(argv)
    row = score(
        args.truth, args.sites, control_path=args.control,
        max_dist=args.max_dist, label=args.label,
        tiers=[t for t in args.tiers.split(",") if t],
        te_library=args.te_library, long_te_min=args.long_te_min,
        per_family=args.per_family, tsd_lengths=args.tsd_lengths,
    )  # fmt: skip
    if args.header:
        sys.stdout.write("\t".join(COLUMNS) + "\n")
    sys.stdout.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
