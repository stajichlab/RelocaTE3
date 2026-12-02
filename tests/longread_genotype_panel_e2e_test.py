"""The eight long-read stages end to end on the genotype panel's HiFi 30x set.

Runs lr-align through lr-export on the ``hifi`` ``cov30x_rep1`` reads of the
long-read genotype panel (200 insertions: 40 homozygous, 40 heterozygous,
120 somatic at cellular fraction 0.1/0.2/0.4; docs/long-read-test-panel.md)
and scores the PASS sites against the truth: germline (homozygous +
heterozygous) recall and class accuracy, and the allele-fraction error
against ``expected_vaf``. Skipped when the panel is absent or
minimap2/samtools are not on PATH.
"""

from __future__ import annotations

import csv
import statistics
import time
from collections import Counter
from pathlib import Path

import pytest

from RelocaTE3.cli import main
from RelocaTE3.longread.tables import read_genotypes
from tests.longread_align_test import HAVE_TOOLS
from tests.longread_genotype_panel_test import GENOME, LIBRARY, PANEL
from tests.longread_panel_helpers import match

STAGES = ["lr-align", "lr-signatures", "lr-cluster", "lr-annotate", "lr-call",
          "lr-place", "lr-genotype", "lr-export"]  # fmt: skip
GERMLINE = ("homozygous", "heterozygous")

pytestmark = [
    pytest.mark.skipif(
        not (PANEL / ".complete").is_file(),
        reason=(
            f"long-read genotype panel not found at {PANEL}"
            " (ln -s <make_simulation_new>/results/chr3_lr_genotype"
            " tests/data/longread_genotype, or set RELOCATE3_LR_GENOTYPE_PANEL)"
        ),
    ),
    pytest.mark.skipif(not HAVE_TOOLS, reason="minimap2/samtools not on PATH"),
]


def _rows(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _reads(platform: str, sample: str) -> Path:
    (row,) = [r for r in _rows(PANEL / "panel_manifest.tsv")
              if r["platform"] == platform and r["sample"] == sample]  # fmt: skip
    return PANEL / row["reads"]


def _group(t: dict[str, str]) -> str:
    if t["biological_class"] == "somatic_insertion":
        return f"somatic_{float(t['cellular_fraction']):g}"
    return t["biological_class"]


def test_hifi_cov30x_eight_stages_genotype_the_panel(tmp_path: Path) -> None:
    out = tmp_path / "out"
    so = ["--sample", "S", "-o", str(out)]
    sigs = out / "S.signatures.tsv.gz"
    clusters = out / "S.clusters.tsv.gz"
    start = time.monotonic()
    assert main(["lr-align", *so, "--genome", str(GENOME), "--read-type", "hifi",
                 "--reads", str(_reads("hifi", "cov30x_rep1")),
                 "--threads", "2"]) == 0  # fmt: skip
    assert main(["lr-signatures", *so, "--bam", str(out / "S.lr.bam"),
                 "--read-type", "hifi"]) == 0  # fmt: skip
    assert main(["lr-cluster", *so, "--signatures", str(sigs)]) == 0
    assert main(["lr-annotate", *so, "--signatures", str(sigs),
                 "--te-library", str(LIBRARY), "--threads", "2"]) == 0  # fmt: skip
    assert main(["lr-call", *so, "--clusters", str(clusters),
                 "--signatures", str(sigs),
                 "--te-hits", str(out / "S.te_hits.tsv.gz")]) == 0  # fmt: skip
    assert main(["lr-place", *so, "--calls", str(out / "S.calls.tsv.gz"),
                 "--clusters", str(clusters), "--signatures", str(sigs),
                 "--genome", str(GENOME), "--te-library", str(LIBRARY),
                 "--consensus-engine", "auto", "--threads", "2"]) == 0  # fmt: skip
    assert main(["lr-genotype", *so, "--sites", str(out / "S.sites.tsv.gz"),
                 "--clusters", str(clusters), "--signatures", str(sigs),
                 "--bam", str(out / "S.lr.bam")]) == 0  # fmt: skip
    assert main(["lr-export", *so, "--genotypes", str(out / "S.genotypes.tsv.gz"),
                 "--genome", str(GENOME)]) == 0  # fmt: skip
    elapsed = time.monotonic() - start

    _, genotypes = read_genotypes(out / "S.genotypes.tsv.gz")
    passed = [g for g in genotypes if g.site.call.passed]
    truth = _rows(PANEL / "truth_events.tsv")
    matched = match(passed, truth)

    groups = Counter(_group(t) for t in truth)
    by_group: dict[str, Counter] = {k: Counter() for k in groups}
    for g, t in matched:
        by_group[_group(t)][g.genotype] += 1
    germline = [(g, t) for g, t in matched if t["biological_class"] in GERMLINE]
    correct = sum(g.genotype == t["biological_class"] for g, t in germline)
    af_err = [abs(g.allele_fraction - float(t["expected_vaf"]))
              for g, t in matched
              if t["biological_class"] != "homozygous"]  # fmt: skip
    median_af_err = statistics.median(af_err) if af_err else float("nan")

    lines = [f"runtime_s={elapsed:.0f} pass_sites={len(passed)} "
             f"matched={len(matched)} germline_matched={len(germline)} "
             f"germline_correct={correct} af_n={len(af_err)} "
             f"median_af_err={median_af_err:.3f}"]  # fmt: skip
    for k in sorted(groups):
        n = sum(by_group[k].values())
        lines.append(f"  {k}: truth={groups[k]} matched={n} "
                     f"recall={n / groups[k]:.2f} classes={dict(by_group[k])}")  # fmt: skip
    print("\n" + "\n".join(lines))

    char = out / "ALL.repeat.all_nonref_insert.characTErized.txt"
    assert char.is_file()
    assert len(char.read_text().splitlines()) - 1 == len(passed)
    rows = _rows(out / "timing.tsv")
    assert [r["stage"] for r in rows] == STAGES
    assert all(r["status"] == "ok" for r in rows)

    assert len(germline) >= 70
    assert correct >= 0.9 * len(germline)
    assert median_af_err <= 0.10
