"""L7 gate scripts (``validation/longread_l7/``): comparer and dry runs.

``compare_results.py`` compares two run-all sample directories' ``results/``
byte for byte (``timing.tsv`` ignored) and reports the ``longread/`` sites,
genotypes and absence row counts. The SLURM scripts are run with
``DRY_RUN=1``, which checks inputs and prints each command, so their command
lines are pinned without running anything.
"""

from __future__ import annotations

import gzip
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
GATE = REPO / "validation" / "longread_l7"
sys.path.insert(0, str(GATE))
import compare_results  # noqa: E402

# --- compare_results.py ------------------------------------------------------


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _table(path: Path, schema: str, columns: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(f"#relocate3:{schema}\tv1\tread_type=hifi\treference_id=ref\n")
        fh.write("\t".join(columns) + "\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")


def _sample(root: Path, *, skipped: int = 0, extra_result: str = "") -> Path:
    """A toy run-all sample dir: results/ files and longread/ tables."""
    _write(
        root / "results" / "ALL.repeat.all_nonref_insert.txt", "a\tb\n" + extra_result
    )
    _write(
        root / "results" / "ALL.repeat.all_nonref_insert.characTErized.txt", "h\nr\n"
    )
    _write(
        root / "results" / "timing.tsv", f"stage\twall_s\nlr-export\t{skipped + 1}\n"
    )
    placements = ["consensus"] * 2 + ["skipped" if i < skipped else "unplaced"
                                      for i in range(3)]  # fmt: skip
    _table(root / "longread" / "S.sites.tsv.gz", "lr-sites", ["site_id", "placement"],
           [[f"s{i}", p] for i, p in enumerate(placements)])  # fmt: skip
    classes = ["homozygous"] * 2 + ["not_genotyped" if i < skipped else "other"
                                    for i in range(3)]  # fmt: skip
    _table(root / "longread" / "S.genotypes.tsv.gz", "lr-genotypes",
           ["site_id", "placement", "genotype"],
           [[f"s{i}", p, g] for i, (p, g) in enumerate(zip(placements, classes))])  # fmt: skip
    _table(root / "longread" / "S.ref_absence.tsv.gz", "lr-ref-absence",
           ["copy_id", "genotype"],
           [["c1", "homozygous"], [".", "unannotated_deletion"]])  # fmt: skip
    return root


def _main(before: Path, after: Path, capsys) -> tuple[int, str]:
    status = compare_results.main([str(before), str(after)])
    return status, capsys.readouterr().out


def test_identical_results_pass_and_report_counts(tmp_path, capsys):
    before = _sample(tmp_path / "before")
    after = _sample(tmp_path / "after", skipped=3)  # timing.tsv differs too
    status, out = _main(before, after, capsys)
    assert status == 0, out
    assert "OK\tresults/ALL.repeat.all_nonref_insert.txt" in out
    assert "IGNORED\tresults/timing.tsv" in out
    assert (
        "RESULTS: IDENTICAL (2 OK, 0 DIFF, 0 ONLY_BEFORE, 0 ONLY_AFTER, 1 IGNORED)"
        in out
    )
    assert "ROWS\tsites\tbefore=5\tafter=5\tskipped_after=3" in out
    assert "ROWS\tgenotypes\tbefore=5\tafter=5\tnot_genotyped_after=3" in out
    assert "ROWS\tref_absence\tbefore=2\tafter=2\tunannotated_after=1" in out
    assert "COUNTS: EQUAL" in out


def test_one_byte_difference_fails_with_first_line(tmp_path, capsys):
    before = _sample(tmp_path / "before")
    after = _sample(tmp_path / "after")
    _write(
        after / "results" / "ALL.repeat.all_nonref_insert.characTErized.txt", "h\nR\n"
    )
    status, out = _main(before, after, capsys)
    assert status == 1
    assert ("DIFF\tresults/ALL.repeat.all_nonref_insert.characTErized.txt\t"
            "line 2: before=r | after=R") in out  # fmt: skip
    assert "RESULTS: DIFFERENT" in out


def test_trailing_newline_difference_is_a_difference(tmp_path, capsys):
    # Byte for byte: equal lines but a missing final newline still differ.
    before = _sample(tmp_path / "before")
    after = _sample(tmp_path / "after")
    _write(after / "results" / "ALL.repeat.all_nonref_insert.characTErized.txt", "h\nr")
    status, out = _main(before, after, capsys)
    assert status == 1
    assert "DIFF\tresults/ALL.repeat.all_nonref_insert.characTErized.txt" in out


def test_file_on_one_side_fails(tmp_path, capsys):
    before = _sample(tmp_path / "before")
    after = _sample(tmp_path / "after")
    _write(after / "results" / "ALL.repeat.ref_absence.txt", "x\n")
    status, out = _main(before, after, capsys)
    assert status == 1
    assert "ONLY_AFTER\tresults/ALL.repeat.ref_absence.txt" in out


def test_longread_differences_do_not_fail_but_counts_are_reported(tmp_path, capsys):
    before = _sample(tmp_path / "before")
    after = _sample(tmp_path / "after")
    (after / "longread" / "S.sites.tsv.gz").unlink()
    _table(after / "longread" / "S.sites.tsv.gz", "lr-sites", ["site_id", "placement"],
           [["s0", "consensus"]])  # fmt: skip
    status, out = _main(before, after, capsys)
    assert status == 0  # only results/ decides
    assert "ROWS\tsites\tbefore=5\tafter=1\tskipped_after=0" in out
    assert "COUNTS: DIFFERENT" in out


def test_missing_results_dir_is_a_usage_error(tmp_path, capsys):
    before = _sample(tmp_path / "before")
    (tmp_path / "after").mkdir()
    status, _ = _main(before, tmp_path / "after", capsys)
    assert status == 2


def test_empty_results_are_not_identical(tmp_path, capsys):
    (tmp_path / "before" / "results").mkdir(parents=True)
    (tmp_path / "after" / "results").mkdir(parents=True)
    status, out = _main(tmp_path / "before", tmp_path / "after", capsys)
    assert status == 1
    assert "nothing compared" in out


# --- run_panels.slurm (DRY_RUN=1) --------------------------------------------


def _manifest(panel: Path, coverage: int) -> None:
    rows = ["sample\tplatform\tcoverage\treplicate\treads\tcontrol_reads"]
    for platform in ("ont-hq", "hifi"):
        for cov in (5, coverage):
            reads = _write(
                panel / "reads" / platform / f"cov{cov}x" / "reads.fastq.gz", ""
            )
            rows.append(f"cov{cov}x_rep1\t{platform}\t{cov}\t1\t"
                        f"{reads.relative_to(panel)}\tcontrol.fq.gz")  # fmt: skip
    _write(panel / "panel_manifest.tsv", "\n".join(rows) + "\n")


def _panels(tmp_path: Path) -> dict[str, str]:
    small, genotype, absence = (tmp_path / n for n in ("small", "genotype", "absence"))
    _manifest(small, 20)
    _write(small / "config" / "te_library.fa", ">a\nA\n")
    _manifest(genotype, 30)
    _write(genotype / "config" / "te_library.source.fa", ">a\nA\n")
    _manifest(absence, 30)
    _write(absence / "config" / "annotation.gff3", "##gff-version 3\n")
    return {
        "SMALL_PANEL": str(small), "GENOTYPE_PANEL": str(genotype),
        "ABSENCE_PANEL": str(absence), "OUT": str(tmp_path / "out"),
        "BEFORE_DIR": str(tmp_path / "before_checkout"),
    }  # fmt: skip


def _run_script(name: str, env_extra: dict[str, str]) -> subprocess.CompletedProcess:
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("SLURM_", "RELOCATE3_LR_")) and k != "DRY_RUN"}  # fmt: skip
    env.update(DRY_RUN="1", SLURM_SUBMIT_DIR=str(REPO), **env_extra)
    return subprocess.run(["bash", str(GATE / name)], cwd=REPO, env=env,
                          capture_output=True, text=True)  # fmt: skip


def _plus(proc: subprocess.CompletedProcess) -> list[str]:
    return [line for line in proc.stdout.splitlines() if line.startswith("  + ")]


def test_panels_dry_run_prints_both_sides_for_every_sample(tmp_path):
    env = _panels(tmp_path)
    proc = _run_script("run_panels.slurm", env)
    assert proc.returncode == 0, proc.stderr
    cmds = _plus(proc)
    before = Path(env["BEFORE_DIR"])
    # The before checkout is made from 59b2eb8 and installed.
    assert any(f"git worktree add --detach {before} 59b2eb8" in c for c in cmds), cmds
    assert any(f"pixi install --manifest-path {before}/pixi.toml --frozen" in c
               for c in cmds), cmds  # fmt: skip
    runs = [c for c in cmds if " run-all " in c]
    names = ["tiny_hifi", "tiny_ont-hq", "small_hifi_cov20x_rep1",
             "small_ont-hq_cov20x_rep1", "genotype_hifi_cov30x_rep1",
             "genotype_ont-hq_cov30x_rep1", "absence_hifi_cov30x_rep1",
             "absence_ont-hq_cov30x_rep1"]  # fmt: skip
    for side, manifest in (("before", f"{before}/pixi.toml"),
                           ("after", f"{REPO}/pixi.toml")):  # fmt: skip
        mine = [c for c in runs if f"/{side}/" in c]
        assert len(mine) == len(names), (side, mine)
        for name in names:
            (cmd,) = [c for c in mine if f" -n {name} " in c]
            assert f"--manifest-path {manifest}" in cmd
            assert "--consensus-engine abpoa" in cmd
            assert "--repeatmasker" in cmd
            assert f"-o {env['OUT']}/{side}/{name}" in cmd
    absence = [c for c in runs if " -n absence_" in c]
    assert all("--family-map" in c for c in absence)
    assert not any("--family-map" in c for c in runs if " -n absence_" not in c)
    # No 5x rows; the comparer runs once per sample.
    assert not any("cov5x" in c for c in cmds)
    compares = [c for c in cmds if "compare_results.py" in c]
    assert len(compares) == len(names)
    assert "GATE: DRY RUN" in proc.stdout
    assert not Path(env["OUT"]).exists()
    assert not before.exists()


def test_panels_refuses_auto_engine(tmp_path):
    env = {**_panels(tmp_path), "CONSENSUS_ENGINE": "auto"}
    proc = _run_script("run_panels.slurm", env)
    assert proc.returncode != 0
    assert "CONSENSUS_ENGINE" in proc.stderr


def test_panels_missing_row_is_refused(tmp_path):
    env = {**_panels(tmp_path), "SMALL_COVERAGE": "40"}
    proc = _run_script("run_panels.slurm", env)
    assert proc.returncode != 0
    assert "no 40x" in proc.stderr


# --- run_nb.slurm (DRY_RUN=1) ------------------------------------------------


def _nb_inputs(tmp_path: Path) -> dict[str, str]:
    return {
        "READS": str(_write(tmp_path / "NB.ont.fq.gz", "")),
        "GENOME": str(_write(tmp_path / "MSU_r7.fa", ">c\nA\n")),
        "TE_LIBRARY": str(_write(tmp_path / "mping.fa", ">mPing\nA\n")),
        "ANNOTATION": str(_write(tmp_path / "MSU_r7.fa.out", "")),
        "OUT": str(tmp_path / "nb"),
    }


def test_nb_dry_run_prints_the_run_all_command(tmp_path):
    env = _nb_inputs(tmp_path)
    proc = _run_script("run_nb.slurm", env)
    assert proc.returncode == 0, proc.stderr
    (cmd,) = [c for c in _plus(proc) if " run-all " in c]
    assert cmd.startswith(
        f"  + /usr/bin/time -v -o {env['OUT']}/run_all.time.txt pixi run --frozen"
    )
    for part in (f"-1 {env['READS']}", f"-g {env['GENOME']}", f"-T {env['TE_LIBRARY']}",
                 f"--repeatmasker {env['ANNOTATION']}", "--read-type ont-hq",
                 "--te-name mPing", "--consensus-engine abpoa", "--threads 8",
                 f"-n NB -o {env['OUT']}/NB "):  # fmt: skip
        assert part in cmd, (part, cmd)
    assert "DRY RUN" in proc.stdout
    assert not Path(env["OUT"]).exists()


def test_nb_refuses_a_non_empty_out(tmp_path):
    env = _nb_inputs(tmp_path)
    _write(Path(env["OUT"]) / "old.txt", "x")
    proc = _run_script("run_nb.slurm", env)
    assert proc.returncode != 0
    assert "not empty" in proc.stderr


def test_nb_missing_input_is_refused(tmp_path):
    env = {**_nb_inputs(tmp_path), "READS": str(tmp_path / "missing.fq.gz")}
    proc = _run_script("run_nb.slurm", env)
    assert proc.returncode != 0
    assert "missing input" in proc.stderr


@pytest.mark.parametrize("name", ["run_panels.slurm", "run_nb.slurm"])
def test_scripts_request_epyc_and_log_to_logs(name):
    text = (GATE / name).read_text()
    assert text.startswith("#!/usr/bin/bash -l\n")
    assert "#SBATCH -p epyc" in text
    assert "#SBATCH --cpus-per-task=8" in text
    assert "set -euo pipefail" in text
    stem = name.removeprefix("run_").removesuffix(".slurm")
    assert f"#SBATCH -o logs/longread_l7_{stem}.%j.log" in text
