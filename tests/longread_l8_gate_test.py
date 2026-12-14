"""L8 panel gate (``validation/longread_l8/``): scorer and dry run.

``score_panels.py`` scores each sample's PASS insertions (the run-all
``results/*.characTErized.txt``) before and after L8 against the panel truth
and gives the verdict. ``run_panels.slurm`` is run with ``DRY_RUN=1``, which
checks inputs and prints each command, so its command lines are pinned
without running anything.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
GATE = REPO / "validation" / "longread_l8"
sys.path.insert(0, str(GATE))
import score_panels  # noqa: E402

HEADER = score_panels.CHARACTERIZED_HEADER_START + "\tTE_family_support\n"
TRUTH_HEADER = "event_id\tchrom\tposition\tte_family\tstrand\tbiological_class\t" \
    "cellular_fraction\n"  # fmt: skip


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _calls(path: Path, rows: list[tuple[str, str, int]]) -> Path:
    """A characTErized.txt with rows (family, chrom, end); start = end - 2."""
    lines = [HEADER.rstrip("\n")]
    for fam, chrom, end in rows:
        lines.append(f"S\t{fam}\tTTA\t{chrom}:{end - 2}..{end}\t+\t5\t0\t"
                     f"homozygous\t{fam}:5")  # fmt: skip
    return _write(path, "\n".join(lines) + "\n")


def _truth(path: Path, rows: list[tuple]) -> Path:
    """Truth rows (event_id, chrom, position, family, class, fraction)."""
    lines = [TRUTH_HEADER.rstrip("\n")]
    for ev, chrom, pos, fam, cls, frac in rows:
        lines.append(f"{ev}\t{chrom}\t{pos}\t{fam}\t+\t{cls}\t{frac}")
    return _write(path, "\n".join(lines) + "\n")


# --- reading ----------------------------------------------------------------


def test_normalize_family_strips_hash_suffix_and_case():
    assert score_panels.normalize_family("nDaiz#Unknown/Unknown_") == "ndaiz"
    assert score_panels.normalize_family("MPING") == "mping"
    assert score_panels.normalize_family(" mPing ") == "mping"


def test_read_calls_uses_end_as_position_and_keeps_colons_in_chrom(tmp_path):
    path = _calls(tmp_path / "c.txt", [("mPing", "scaf:1", 100)])
    (call,) = score_panels.read_calls(path)
    assert (call.chrom, call.position, call.family) == ("scaf:1", 100, "mping")


def test_read_calls_refuses_a_file_without_the_header(tmp_path):
    path = _write(tmp_path / "c.txt", "S\tmPing\tTTA\tChr3:1..3\n")
    with pytest.raises(ValueError, match="header"):
        score_panels.read_calls(path)


def test_read_truth_groups_somatic_by_fraction(tmp_path):
    path = _truth(tmp_path / "t.tsv", [
        ("e1", "Chr3", 10, "mPing", "homozygous", "1.0"),
        ("e2", "Chr3", 20, "nDaiz#DNA", "somatic_insertion", "0.1"),
        ("e3", "Chr3", 30, "Gaijin", "heterozygous", "1.0"),
    ])  # fmt: skip
    truth = score_panels.read_truth(path)
    assert [t.group for t in truth] == ["homozygous", "somatic_10", "heterozygous"]
    assert truth[1].family == "ndaiz"
    assert truth[1].raw_family == "nDaiz#DNA"


def test_read_truth_without_class_column_is_one_group(tmp_path):
    path = _write(tmp_path / "t.tsv", "chrom\tposition\tte_family\nChr3\t5\tmPing\n")
    (t,) = score_panels.read_truth(path)
    assert t.group == "all"
    assert t.event_id == "Chr3:5"


# --- matching ---------------------------------------------------------------


def _truth_sites(*rows):
    return [score_panels.TruthEvent(f"e{i}", c, p, f, f, "homozygous")
            for i, (c, p, f) in enumerate(rows)]  # fmt: skip


def _called(*rows):
    return [score_panels.CalledInsertion(c, p, f, f) for c, p, f in rows]


def test_window_edge_is_inclusive_at_10_bp():
    truth = _truth_sites(("Chr3", 1000, "mping"), ("Chr3", 5000, "mping"))
    calls = _called(("Chr3", 1010, "mping"), ("Chr3", 5011, "mping"))
    side = score_panels.score_side(truth, calls)
    assert (side.tp, side.fp, side.fn) == (1, 1, 1)
    # The 100 bp window takes both.
    assert side.tp_wide == 2


def test_family_mismatch_or_other_chrom_does_not_match():
    truth = _truth_sites(("Chr3", 1000, "mping"))
    calls = _called(("Chr3", 1000, "ndaiz"), ("Chr1", 1000, "mping"))
    side = score_panels.score_side(truth, calls)
    assert side.tp == 0 and side.fp == 2


def test_matching_is_one_to_one_nearest_first():
    truth = _truth_sites(("Chr3", 1000, "mping"))
    calls = _called(("Chr3", 1005, "mping"), ("Chr3", 1001, "mping"))
    side = score_panels.score_side(truth, calls)
    assert (side.tp, side.fp) == (1, 1)
    assert side.matched == {0: 1}


def test_precision_and_recall_strings():
    truth = _truth_sites(("Chr3", 1000, "mping"), ("Chr3", 3000, "mping"))
    side = score_panels.score_side(truth, _called(("Chr3", 1000, "mping"),
                                                  ("Chr3", 9000, "mping")))  # fmt: skip
    assert (side.precision_text, side.recall_text) == ("0.5000", "0.5000")
    empty = score_panels.score_side(truth, [])
    assert (empty.precision_text, empty.recall_text) == ("", "0.0000")


# --- comparison and verdict -------------------------------------------------


def test_lost_events_and_fp_counts():
    truth = _truth_sites(("Chr3", 1000, "mping"), ("Chr3", 3000, "ndaiz"))
    before = _called(("Chr3", 1000, "mping"), ("Chr3", 3002, "ndaiz"),
                     ("Chr3", 7000, "mping"), ("Chr3", 8000, "mping"))  # fmt: skip
    after = _called(("Chr3", 1000, "mping"), ("Chr3", 8000, "mping"),
                    ("Chr3", 9000, "mping"))  # fmt: skip
    res = score_panels.compare_sample("s", "small", truth, before, after)
    assert [t.event_id for t, _ in res.lost] == ["e1"]
    assert res.lost[0][1].position == 3002
    assert res.gained == []
    assert (res.fp_removed, res.fp_new) == (1, 1)
    assert not res.passed  # recall 1.0 -> 0.5


def test_verdict_precision_must_not_drop():
    truth = _truth_sites(("Chr3", 1000, "mping"))
    before = _called(("Chr3", 1000, "mping"))
    after = _called(("Chr3", 1000, "mping"), ("Chr3", 5000, "mping"))
    res = score_panels.compare_sample("s", "small", truth, before, after)
    assert not res.passed
    assert any("precision" in r for r in res.reasons)


def test_verdict_recall_tolerance_is_half_a_point():
    # 200 truth events: one lost is exactly 0.5 points (passes), two is 1.0.
    truth = _truth_sites(*[("Chr3", 1000 * (i + 1), "mping") for i in range(200)])
    all_calls = _called(*[("Chr3", 1000 * (i + 1), "mping") for i in range(200)])
    one_lost = score_panels.compare_sample("s", "g", truth, all_calls, all_calls[1:])
    assert one_lost.passed, one_lost.reasons
    two_lost = score_panels.compare_sample("s", "g", truth, all_calls, all_calls[2:])
    assert not two_lost.passed
    assert any("recall" in r for r in two_lost.reasons)


def test_verdict_after_without_calls_is_judged_by_recall_only():
    truth = _truth_sites(("Chr3", 1000, "mping"))
    res = score_panels.compare_sample("s", "g", truth, [], [])
    assert res.passed


def test_verdict_without_truth_insertions_compares_false_calls():
    before = _called(("Chr3", 1000, "mping"), ("Chr3", 2000, "mping"))
    fewer = score_panels.compare_sample("s", "absence", [], before, before[:1])
    assert fewer.passed
    more = score_panels.compare_sample("s", "absence", [], before[:1], before)
    assert not more.passed
    assert any("false calls" in r for r in more.reasons)


def test_recall_by_group():
    truth = [score_panels.TruthEvent("a", "Chr3", 100, "mping", "mPing", "homozygous"),
             score_panels.TruthEvent("b", "Chr3", 900, "mping", "mPing", "somatic_10")]
    res = score_panels.compare_sample("s", "g", truth,
                                      _called(("Chr3", 100, "mping"), ("Chr3", 900, "mping")),
                                      _called(("Chr3", 100, "mping")))  # fmt: skip
    assert res.by_group == {"homozygous": (1, 1, 1), "somatic_10": (1, 1, 0)}


# --- main -------------------------------------------------------------------


def _samples(tmp_path: Path, *, after_extra: bool) -> Path:
    truth = _truth(tmp_path / "truth.tsv", [
        ("e0", "Chr3", 1000, "mPing", "homozygous", "1.0"),
        ("e1", "Chr3", 3000, "nDaiz#DNA", "somatic_insertion", "0.2"),
    ])  # fmt: skip
    rows = [("mPing", "Chr3", 1000), ("NDAIZ", "Chr3", 3004)]
    b = _calls(tmp_path / "before" / "c.txt", rows)
    a = _calls(tmp_path / "after" / "c.txt",
               rows[:1] + ([("mPing", "Chr3", 9000)] if after_extra else []))  # fmt: skip
    nb = _calls(tmp_path / "before" / "n.txt", [("mPing", "Chr3", 50)])
    na = _calls(tmp_path / "after" / "n.txt", [])
    return _write(tmp_path / "samples.tsv",
                  "sample\tdataset\ttruth\tbefore\tafter\n"
                  f"small_hifi\tsmall\t{truth}\t{b}\t{a}\n"
                  f"absence_hifi\tabsence\tnone\t{nb}\t{na}\n")  # fmt: skip


def test_main_reports_lost_events_and_fails(tmp_path, capsys):
    samples = _samples(tmp_path, after_extra=True)
    summary, lost = tmp_path / "summary.tsv", tmp_path / "lost.tsv"
    status = score_panels.main(["--samples", str(samples), "--summary", str(summary),
                                "--lost", str(lost)])  # fmt: skip
    out = capsys.readouterr().out
    assert status == 0
    assert "LOST\tsmall_hifi\te1\tsomatic_20\tnDaiz#DNA\tChr3:3000" in out
    assert "absence_hifi: PASS" in out
    assert "small_hifi: FAIL" in out
    assert out.rstrip().endswith("GATE: FAIL")
    header, *rows = summary.read_text().splitlines()
    assert header.split("\t")[:3] == ["sample", "dataset", "n_truth"]
    assert len(rows) == 2
    assert lost.read_text().splitlines()[1].startswith("small_hifi\te1\tsomatic_20")


def test_main_missing_side_fails_the_gate(tmp_path, capsys):
    samples = _samples(tmp_path, after_extra=False)
    (tmp_path / "after" / "n.txt").unlink()
    status = score_panels.main(["--samples", str(samples)])
    out = capsys.readouterr().out
    assert status == 0
    assert "absence_hifi: FAIL" in out and "missing" in out
    assert out.rstrip().endswith("GATE: FAIL")


def test_main_all_pass(tmp_path, capsys):
    truth = _truth(tmp_path / "truth.tsv",
                   [("e0", "Chr3", 1000, "mPing", "homozygous", "1.0")])  # fmt: skip
    b = _calls(tmp_path / "b.txt", [("mPing", "Chr3", 1000), ("mPing", "Chr3", 5000)])
    a = _calls(tmp_path / "a.txt", [("mPing", "Chr3", 1000)])
    samples = _write(tmp_path / "s.tsv", "sample\tdataset\ttruth\tbefore\tafter\n"
                     f"tiny_hifi\ttiny\t{truth}\t{b}\t{a}\n")  # fmt: skip
    assert score_panels.main(["--samples", str(samples)]) == 0
    out = capsys.readouterr().out
    assert out.rstrip().endswith("GATE: PASS")


# --- run_panels.slurm (DRY_RUN=1) --------------------------------------------


def _manifest(panel: Path, coverages: tuple[int, ...]) -> None:
    rows = ["sample\tplatform\tcoverage\treplicate\treads\tcontrol_reads"]
    for platform in ("ont-hq", "hifi"):
        for cov in coverages:
            reads = _write(
                panel / "reads" / platform / f"cov{cov}x" / "reads.fastq.gz", ""
            )
            rows.append(f"cov{cov}x_rep1\t{platform}\t{cov}\t1\t"
                        f"{reads.relative_to(panel)}\tcontrol.fq.gz")  # fmt: skip
    _write(panel / "panel_manifest.tsv", "\n".join(rows) + "\n")


def _panels(tmp_path: Path) -> dict[str, str]:
    small, genotype, absence = (tmp_path / n for n in ("small", "genotype", "absence"))
    _manifest(small, (5, 20))
    _write(small / "config" / "te_library.fa", ">a\nA\n")
    _write(small / "truth_events.tsv", TRUTH_HEADER)
    _manifest(genotype, (30,))
    _write(genotype / "config" / "te_library.source.fa", ">a\nA\n")
    _write(genotype / "truth_events.tsv", TRUTH_HEADER)
    _manifest(absence, (30,))
    _write(absence / "config" / "annotation.gff3", "##gff-version 3\n")
    return {
        "SMALL_PANEL": str(small), "GENOTYPE_PANEL": str(genotype),
        "ABSENCE_PANEL": str(absence), "OUT": str(tmp_path / "out"),
        "BEFORE_DIR": str(tmp_path / "before_checkout"),
    }  # fmt: skip


def _run_script(env_extra: dict[str, str]) -> subprocess.CompletedProcess:
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("SLURM_", "RELOCATE3_LR_")) and k != "DRY_RUN"}  # fmt: skip
    env.update(DRY_RUN="1", SLURM_SUBMIT_DIR=str(REPO), **env_extra)
    return subprocess.run(["bash", str(GATE / "run_panels.slurm")], cwd=REPO, env=env,
                          capture_output=True, text=True)  # fmt: skip


def _plus(proc: subprocess.CompletedProcess) -> list[str]:
    return [line for line in proc.stdout.splitlines() if line.startswith("  + ")]


NAMES = ["tiny_hifi", "tiny_ont-hq", "small_hifi_cov5x_rep1", "small_ont-hq_cov5x_rep1",
         "small_hifi_cov20x_rep1", "small_ont-hq_cov20x_rep1",
         "genotype_hifi_cov30x_rep1", "genotype_ont-hq_cov30x_rep1",
         "absence_hifi_cov30x_rep1", "absence_ont-hq_cov30x_rep1"]  # fmt: skip


def test_panels_dry_run_prints_both_sides_and_the_scorer(tmp_path):
    env = _panels(tmp_path)
    proc = _run_script(env)
    assert proc.returncode == 0, proc.stderr
    cmds = _plus(proc)
    before = Path(env["BEFORE_DIR"])
    assert any(f"git worktree add --detach {before} fad14a5" in c for c in cmds), cmds
    assert any(f"pixi install --manifest-path {before}/pixi.toml --frozen" in c
               for c in cmds), cmds  # fmt: skip
    runs = [c for c in cmds if " run-all " in c]
    for side, manifest in (("before", f"{before}/pixi.toml"),
                           ("after", f"{REPO}/pixi.toml")):  # fmt: skip
        mine = [c for c in runs if f"/{side}/" in c]
        assert len(mine) == len(NAMES), (side, mine)
        for name in NAMES:
            (cmd,) = [c for c in mine if f" -n {name} " in c]
            platform = "ont-hq" if "_ont-hq" in name else "hifi"
            assert f"--manifest-path {manifest}" in cmd
            assert f"--read-type {platform} " in cmd
            assert "--consensus-engine abpoa" in cmd
            assert "--repeatmasker" in cmd
            assert "--shared-read-window" not in cmd  # same args both sides
            assert f"-o {env['OUT']}/{side}/{name}" in cmd
    absence = [c for c in runs if " -n absence_" in c]
    assert all("--family-map" in c for c in absence)
    assert not any("--family-map" in c for c in runs if " -n absence_" not in c)
    (score,) = [c for c in cmds if "score_panels.py" in c]
    assert f"--samples {env['OUT']}/samples.tsv" in score
    # The samples table names each sample's truth (none for absence).
    table = [line for line in proc.stdout.splitlines() if line.startswith("  | ")]
    assert len(table) == len(NAMES) + 1
    assert any(line.startswith("  | absence_hifi_cov30x_rep1\tabsence\tnone\t")
               for line in table)  # fmt: skip
    assert any("tiny_hifi\ttiny\t" in line and "truth_insertions.tsv" in line
               for line in table)  # fmt: skip
    assert "GATE: DRY RUN" in proc.stdout
    assert not Path(env["OUT"]).exists()
    assert not before.exists()


def test_panels_refuses_auto_engine(tmp_path):
    proc = _run_script({**_panels(tmp_path), "CONSENSUS_ENGINE": "auto"})
    assert proc.returncode != 0
    assert "CONSENSUS_ENGINE" in proc.stderr


def test_panels_missing_row_is_refused(tmp_path):
    proc = _run_script({**_panels(tmp_path), "SMALL_COVERAGES": "5 40"})
    assert proc.returncode != 0
    assert "no 40x" in proc.stderr


def test_script_requests_epyc_and_logs_to_logs():
    text = (GATE / "run_panels.slurm").read_text()
    assert text.startswith("#!/usr/bin/bash -l\n")
    for line in ("#SBATCH -p epyc", "#SBATCH --cpus-per-task=8", "#SBATCH --mem=32gb",
                 "#SBATCH --time=08:00:00", "set -euo pipefail",
                 "#SBATCH -o logs/longread_l8_panels.%j.log"):  # fmt: skip
        assert line in text
