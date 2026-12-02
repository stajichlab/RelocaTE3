"""Pure helpers shared by the long-read panel tests.

They live outside the panel test modules, whose module-level skips (panel
absent) would otherwise also skip the helpers' own unit tests
(``tests/longread_panel_helpers_test.py`` runs them unconditionally).
"""

from __future__ import annotations

from RelocaTE3.longread.model import Genotype

#: Largest |breakpoint - truth position| for a call to match a truth event.
MAX_DIST = 50


def _last_run(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Rows after the last ``run_start`` row (all rows if there is none).

    The workspace pipeline appends to ``build_info.tsv``: each rebuild adds
    a ``run_start`` block, and only the rows after the last one describe the
    current build (``pipeline/make_chr3_lr_genotype/lib.sh``
    ``exit_if_complete`` reads it the same way).
    """
    starts = [i for i, r in enumerate(rows) if r["key"] == "run_start"]
    return rows[starts[-1] + 1 :] if starts else rows


def _family(g: Genotype) -> str:
    return g.site.families[0] if g.site.families else g.site.call.family


def match(
    genotypes: list[Genotype], truth: list[dict[str, str]]
) -> list[tuple[Genotype, dict[str, str]]]:
    """Greedy 1:1 by distance: same chromosome and family, |bp - pos| <= 50."""
    pairs = []
    for gi, g in enumerate(genotypes):
        for ti, t in enumerate(truth):
            d = abs(int(t["position"]) - g.site.breakpoint)
            if (t["chrom"] == g.site.call.locus.sequence_id and d <= MAX_DIST
                    and t["te_family"] == _family(g)):  # fmt: skip
                pairs.append((d, gi, ti))
    used_g: set[int] = set()
    used_t: set[int] = set()
    matched = []
    for _, gi, ti in sorted(pairs):
        if gi in used_g or ti in used_t:
            continue
        used_g.add(gi)
        used_t.add(ti)
        matched.append((genotypes[gi], truth[ti]))
    return matched
