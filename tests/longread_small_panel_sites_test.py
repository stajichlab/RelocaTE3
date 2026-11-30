"""The six long-read stages end to end on the small panel's hifi 5x sample.

Runs lr-align, lr-signatures, lr-cluster, lr-annotate, lr-call and lr-place
on the ``hifi`` ``cov5x_rep1`` reads of the small long-read panel (200
homozygous insertions on the 2 Mb Chr3 genome) and checks the placed sites
against the panel truth: most PASS spanning sites near a same-family truth
site sit on its exact breakpoint. Skipped when the panel is absent or
minimap2/samtools are not on PATH.
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

import pytest

from RelocaTE3.cli import main
from RelocaTE3.longread.model import CallTier, Site
from RelocaTE3.longread.tables import read_sites
from tests.longread_align_test import HAVE_TOOLS

ROOT = Path(__file__).resolve().parents[1]
# An empty RELOCATE3_LR_SMALL_PANEL falls back to the default, not to ".".
PANEL = Path(
    os.environ.get("RELOCATE3_LR_SMALL_PANEL")
    or ROOT / "tests" / "data" / "longread_small"
)
GENOME = ROOT / "tests" / "data" / "sim_genome" / "MSU7.Chr3_2M.fa"
STAGES = ["lr-align", "lr-signatures", "lr-cluster", "lr-annotate", "lr-call",
          "lr-place"]  # fmt: skip
MAX_DIST = 50

pytestmark = [
    pytest.mark.skipif(
        not (PANEL / ".complete").is_file(),
        reason=(
            f"small long-read panel not found at {PANEL}"
            " (ln -s <make_simulation_new>/results/chr3_lr_small"
            " tests/data/longread_small, or set RELOCATE3_LR_SMALL_PANEL)"
        ),
    ),
    pytest.mark.skipif(not HAVE_TOOLS, reason="minimap2/samtools not on PATH"),
]


def _reads(platform: str, sample: str) -> Path:
    with open(PANEL / "panel_manifest.tsv", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    (row,) = [r for r in rows if r["platform"] == platform and r["sample"] == sample]
    return PANEL / row["reads"]


def _truth() -> list[dict[str, str]]:
    with open(PANEL / "truth_events.tsv", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _family(site: Site) -> str:
    return site.families[0] if site.families else site.call.family


def _near_truth(site: Site, truth: list[dict[str, str]]) -> list[dict[str, str]]:
    """Same-family truth rows within MAX_DIST of the site, nearest first."""
    near = [t for t in truth
            if t["chrom"] == site.call.locus.sequence_id
            and t["te_family"] == _family(site)
            and abs(int(t["position"]) - site.breakpoint) <= MAX_DIST]  # fmt: skip
    return sorted(near, key=lambda t: abs(int(t["position"]) - site.breakpoint))


def _fasta_records(path: Path) -> int:
    with path.open() as handle:
        return sum(line.startswith(">") for line in handle)


def test_hifi_cov5x_six_stages_place_the_panel(tmp_path: Path) -> None:
    library = PANEL / "config" / "te_library.fa"
    out = tmp_path / "out"
    so = ["--sample", "S", "-o", str(out)]
    sigs = out / "S.signatures.tsv.gz"
    clusters = out / "S.clusters.tsv.gz"
    assert main(["lr-align", *so, "--genome", str(GENOME), "--read-type", "hifi",
                 "--reads", str(_reads("hifi", "cov5x_rep1")),
                 "--threads", "2"]) == 0  # fmt: skip
    assert main(["lr-signatures", *so, "--bam", str(out / "S.lr.bam"),
                 "--read-type", "hifi"]) == 0  # fmt: skip
    assert main(["lr-cluster", *so, "--signatures", str(sigs)]) == 0
    assert main(["lr-annotate", *so, "--signatures", str(sigs),
                 "--te-library", str(library), "--threads", "2"]) == 0  # fmt: skip
    assert main(["lr-call", *so, "--clusters", str(clusters),
                 "--signatures", str(sigs),
                 "--te-hits", str(out / "S.te_hits.tsv.gz")]) == 0  # fmt: skip
    assert main(["lr-place", *so, "--calls", str(out / "S.calls.tsv.gz"),
                 "--clusters", str(clusters), "--signatures", str(sigs),
                 "--genome", str(GENOME), "--te-library", str(library),
                 "--consensus-engine", "auto", "--threads", "2"]) == 0  # fmt: skip

    sites_path = out / "S.sites.tsv.gz"
    assert sites_path.is_file()
    meta, sites = read_sites(sites_path)
    assert meta["consensus_engine"]
    spanning = [s for s in sites
                if s.call.passed and s.call.tier is CallTier.SPANNING]  # fmt: skip
    assert len(spanning) >= 150

    truth = _truth()
    near = [(s, _near_truth(s, truth)) for s in spanning]
    near = [(s, ts) for s, ts in near if ts]
    exact_bp = [(s, ts[0]) for s, ts in near if int(ts[0]["position"]) == s.breakpoint]
    exact_tsd = sum(s.tsd.upper() == t["tsd"].upper() for s, t in exact_bp)
    print(f"\nengine={meta['consensus_engine']} pass_spanning={len(spanning)} "
          f"near_truth={len(near)} exact_bp={len(exact_bp)} "
          f"exact_tsd={exact_tsd}")  # fmt: skip
    assert near
    assert len(exact_bp) >= 0.8 * len(near)

    assert _fasta_records(out / "S.te_insertions.fa") >= 150

    with (out / "timing.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [r["stage"] for r in rows] == STAGES
    assert all(r["status"] == "ok" for r in rows)
