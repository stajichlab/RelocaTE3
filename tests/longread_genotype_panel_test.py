"""Shape of the built long-read genotype panel (skipped when it is absent).

The panel (``chr3_lr_genotype``, built outside RelocaTE3 by
``make_simulation_new/pipeline/make_chr3_lr_genotype/``) holds 200 insertions
on the Chr3 2 Mb fixture: 40 homozygous, 40 heterozygous and 120 somatic
(cellular fraction 0.1, 0.2, 0.4; 40 each), with ONT-HQ and HiFi reads at
30x. See docs/long-read-test-panel.md.
"""

from __future__ import annotations

import csv
import os
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
# An empty RELOCATE3_LR_GENOTYPE_PANEL falls back to the default, not to ".".
PANEL = Path(
    os.environ.get("RELOCATE3_LR_GENOTYPE_PANEL")
    or ROOT / "tests" / "data" / "longread_genotype"
)
GENOME = ROOT / "tests" / "data" / "sim_genome" / "MSU7.Chr3_2M.fa"
#: The panel's 14-family library; its first header words are the truth
#: ``te_family`` names (``te_library.tevarsim.fa`` is the simulator's
#: rewritten copy).
LIBRARY = PANEL / "config" / "te_library.source.fa"

pytestmark = pytest.mark.skipif(
    not (PANEL / ".complete").is_file(),
    reason=(
        f"long-read genotype panel not found at {PANEL}"
        " (ln -s <make_simulation_new>/results/chr3_lr_genotype"
        " tests/data/longread_genotype, or set RELOCATE3_LR_GENOTYPE_PANEL)"
    ),
)


def _rows(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _group(row: dict[str, str]) -> str:
    """homozygous, heterozygous, or somatic_<CCF> (somatic_0.1 ...)."""
    if row["biological_class"] == "somatic_insertion":
        return f"somatic_{float(row['cellular_fraction']):g}"
    return row["biological_class"]


def _fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split(maxsplit=1)[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def test_manifest_has_ont_hq_and_hifi_30x_with_reads_and_controls():
    rows = _rows(PANEL / "panel_manifest.tsv")
    assert sorted((r["sample"], r["platform"], r["coverage"]) for r in rows) == [
        ("cov30x_rep1", "hifi", "30"),
        ("cov30x_rep1", "ont-hq", "30"),
    ]
    for row in rows:
        for column in ("reads", "control_reads"):
            path = PANEL / row[column]
            assert path.is_file() and path.stat().st_size > 0, path


def test_truth_has_200_events_40_per_group():
    rows = _rows(PANEL / "truth_events.tsv")
    assert len(rows) == 200
    assert Counter(_group(r) for r in rows) == {
        "homozygous": 40,
        "heterozygous": 40,
        "somatic_0.1": 40,
        "somatic_0.2": 40,
        "somatic_0.4": 40,
    }


def test_expected_vaf_rule():
    # homozygous 1.0, heterozygous 0.5, somatic CCF / 2 (one haplotype).
    for row in _rows(PANEL / "truth_events.tsv"):
        vaf = float(row["expected_vaf"])
        cls = row["biological_class"]
        if cls == "homozygous":
            assert vaf == 1.0, row["event_id"]
        elif cls == "heterozygous":
            assert vaf == 0.5, row["event_id"]
        else:
            assert cls == "somatic_insertion", row["event_id"]
            assert vaf == pytest.approx(float(row["cellular_fraction"]) / 2), row[
                "event_id"
            ]


def test_reference_is_the_chr3_fixture_and_tsd_rule_holds():
    ref = _fasta(PANEL / "genomes" / "reference.fa")
    assert ref == _fasta(GENOME)
    for row in _rows(PANEL / "truth_events.tsv"):
        pos, n = int(row["position"]), int(row["tsd_length"])
        assert ref[row["chrom"]][pos - n : pos] == row["tsd"], row["event_id"]


def test_library_names_are_the_truth_families():
    families = {r["te_family"] for r in _rows(PANEL / "truth_events.tsv")}
    names = set(_fasta(LIBRARY))
    assert len(names) == 14
    assert families <= names


def _last_run(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Rows after the last ``run_start`` row (all rows if there is none).

    The workspace pipeline appends to ``build_info.tsv``: each rebuild adds
    a ``run_start`` block, and only the rows after the last one describe the
    current build (``pipeline/make_chr3_lr_genotype/lib.sh``
    ``exit_if_complete`` reads it the same way).
    """
    starts = [i for i, r in enumerate(rows) if r["key"] == "run_start"]
    return rows[starts[-1] + 1 :] if starts else rows


def test_last_run_keeps_rows_after_the_last_run_start():
    rows = [{"key": k, "value": v} for k, v in (
        ("run_start", "t1"), ("check_result", "FAIL"),
        ("run_start", "t2"), ("check_result", "PASS"),
    )]  # fmt: skip
    assert _last_run(rows) == [{"key": "check_result", "value": "PASS"}]
    assert _last_run(rows[1:2]) == rows[1:2]


def test_build_is_complete_and_checked():
    assert (PANEL / ".complete").is_file()
    rows = _last_run(_rows(PANEL / "build_info.tsv"))
    assert [r["value"] for r in rows if r["key"] == "check_result"] == ["PASS"]
