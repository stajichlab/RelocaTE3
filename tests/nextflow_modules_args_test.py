"""Each Nextflow module passes every argument ``run-all`` passes to its step.

The pipeline's per-sample output must equal ``relocaTE3 run-all``'s, so each
process (``modules/local/relocate3_<step>/main.nf``) runs one subcommand with
the arguments ``cmd_run_all`` gives that step's handler. Nothing here is a
hand-kept list of flags: the expected flags are derived from the source.

1. ``cmd_run_all``'s ``_step("<subcommand>", handler, key=value, ...)`` calls
   are read with ``ast``: the step label is the subcommand, the keywords are
   argparse ``dest`` names.
2. Each ``dest`` is resolved to its option strings through ``build_parser()``'s
   subparser for that subcommand.
3. One of those option strings must appear in the module's ``script:`` block.

So adding an argument to a ``run-all`` step (or a new step) fails this test
until the matching module passes it too.
"""

from __future__ import annotations

import argparse
import ast
import inspect
import re
from pathlib import Path

import pytest

from RelocaTE3 import cli

ROOT = Path(__file__).resolve().parent.parent
MODULES = ROOT / "modules" / "local"

# run-all step (subcommand) -> module folder.
STEP_MODULE = {
    "index-genome": "relocate3_index_genome",
    "run": "relocate3_te_search",
    "align-genome": "relocate3_align_genome",
    "find-insertions": "relocate3_find_insertions",
    "find-reference": "relocate3_find_reference",
    "align-reads": "relocate3_align_reads",
    "characterize": "relocate3_characterize",
}


def _run_all_steps() -> dict[str, dict[str, ast.expr]]:
    """``{subcommand: {dest: value expression}}`` from cmd_run_all's _step calls."""
    tree = ast.parse(inspect.getsource(cli.cmd_run_all))
    steps: dict[str, dict[str, ast.expr]] = {}
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "_step"
        ):
            label = node.args[0]
            assert isinstance(label, ast.Constant), ast.dump(label)
            assert label.value not in steps, f"duplicate step {label.value}"
            steps[label.value] = {kw.arg: kw.value for kw in node.keywords}
    return steps


def _subparser(name: str) -> argparse.ArgumentParser:
    parser = cli.build_parser()
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            return action.choices[name]
    raise AssertionError("build_parser() has no subcommands")


def _passed_as_false(action: argparse.Action, value: ast.expr) -> bool:
    """A store_true flag given the constant False is simply not on the command line."""
    return (
        isinstance(action, argparse._StoreTrueAction)
        and isinstance(value, ast.Constant)
        and value.value is False
    )


def _script_block(module: str) -> str:
    text = (MODULES / module / "main.nf").read_text()
    m = re.search(r"^\s*script:\s*$(.*?)^\s*stub:\s*$", text, re.S | re.M)
    assert m, f"{module}/main.nf: no script: block followed by a stub: block"
    return m.group(1)


def _has_option(script: str, option: str) -> bool:
    return re.search(rf"(?<![\w-]){re.escape(option)}(?![\w-])", script) is not None


def _expected(step: str) -> list[tuple[str, tuple[str, ...]]]:
    """``[(dest, option strings)]`` that must appear in the step's module."""
    sub = _subparser(step)
    by_dest = {a.dest: a for a in sub._actions}
    out = []
    for dest, value in _run_all_steps()[step].items():
        assert (
            dest in by_dest
        ), f"run-all passes {dest}= to {step}, which has no such option"
        action = by_dest[dest]
        if _passed_as_false(action, value):
            continue
        assert action.option_strings, f"{step} {dest} is positional"
        out.append((dest, tuple(action.option_strings)))
    return out


def test_every_run_all_step_has_a_module():
    assert set(_run_all_steps()) == set(STEP_MODULE)


def test_the_introspection_sees_known_arguments():
    """Guard against the ast walk silently finding nothing."""
    expected = dict(_expected("find-insertions"))
    for dest in ("fullreads_bam", "insert_size", "distance", "require_both_junctions"):
        assert dest in expected
    assert "paired" not in dict(_expected("align-genome"))  # paired=False
    assert "force" not in dict(_expected("index-genome"))  # force=False


@pytest.mark.parametrize("step", sorted(STEP_MODULE))
def test_module_runs_its_subcommand(step):
    script = _script_block(STEP_MODULE[step])
    assert re.search(rf"\brelocaTE3\s+{re.escape(step)}(?![\w-])", script), step


@pytest.mark.parametrize("step", sorted(STEP_MODULE))
def test_module_passes_every_run_all_argument(step):
    script = _script_block(STEP_MODULE[step])
    missing = [
        f"{dest} ({'/'.join(opts)})"
        for dest, opts in _expected(step)
        if not any(_has_option(script, o) for o in opts)
    ]
    assert not missing, f"{STEP_MODULE[step]} does not pass: {', '.join(missing)}"


@pytest.mark.parametrize("step", sorted(STEP_MODULE))
def test_module_keeps_temporary_files_in_the_task_directory(step):
    """relocaTE3 writes temp files (e.g. align-reads' whole-genome SAM) via
    Python's tempfile, which honours TMPDIR. Pointing TMPDIR at the task
    directory keeps them off a small node-local /tmp and cleans up with the
    work directory; the Python code is unchanged."""
    script = _script_block(STEP_MODULE[step])
    lines = [ln.strip() for ln in script.splitlines()]
    assert 'export TMPDIR="\\${PWD}"' in lines, STEP_MODULE[step]
    assert lines.index('export TMPDIR="\\${PWD}"') < next(
        i for i, ln in enumerate(lines) if ln.startswith("relocaTE3 ")
    )


# Value-level checks (each flag carries its own param, quoting survives the
# shell) need the rendered .command.sh of a real run: see the nf-test
# "every setting reaches its flag in the right task" in tests/main.nf.test.


# ------------------------------------------------------------ BLAT scatter
#
# With te_aligner blat and blat_scatter (the default), run-all's "run" step
# runs as three modules, one subcommand each. Every argument run-all gives
# "run" must reach each scatter subcommand that accepts it (same dest), and
# together they must take all of them except --te-aligner (scatter is the
# BLAT path only).

SCATTER_MODULE = {
    "te-split": "relocate3_te_split",
    "te-search-chunk": "relocate3_te_search_chunk",
    "te-merge-trim": "relocate3_te_merge_trim",
}

#: run's arguments no scatter subcommand takes, and why.
SCATTER_SKIPS = {"te_aligner"}  # always blat on this path


def _scatter_expected(sub: str) -> list[tuple[str, tuple[str, ...]]]:
    """``[(dest, option strings)]`` of the run-all "run" step that ``sub`` accepts."""
    by_dest = {a.dest: a for a in _subparser(sub)._actions}
    out = []
    for dest, value in _run_all_steps()["run"].items():
        action = by_dest.get(dest)
        if action is None or _passed_as_false(action, value):
            continue
        assert action.option_strings, f"{sub} {dest} is positional"
        out.append((dest, tuple(action.option_strings)))
    return out


def test_scatter_subcommands_take_every_run_argument():
    taken = {dest for sub in SCATTER_MODULE for dest, _ in _scatter_expected(sub)}
    assert set(_run_all_steps()["run"]) - taken == SCATTER_SKIPS


@pytest.mark.parametrize("sub", sorted(SCATTER_MODULE))
def test_scatter_module_runs_its_subcommand(sub):
    script = _script_block(SCATTER_MODULE[sub])
    assert re.search(rf"\brelocaTE3\s+{re.escape(sub)}(?![\w-])", script), sub


@pytest.mark.parametrize("sub", sorted(SCATTER_MODULE))
def test_scatter_module_passes_every_run_all_argument(sub):
    script = _script_block(SCATTER_MODULE[sub])
    missing = [
        f"{dest} ({'/'.join(opts)})"
        for dest, opts in _scatter_expected(sub)
        if not any(_has_option(script, o) for o in opts)
    ]
    assert not missing, f"{SCATTER_MODULE[sub]} does not pass: {', '.join(missing)}"


def test_te_split_passes_the_chunk_size():
    assert _has_option(_script_block("relocate3_te_split"), "--chunk-reads")
    assert "params.blat_chunk_reads" in _script_block("relocate3_te_split")


@pytest.mark.parametrize("sub", ["te-search-chunk", "te-merge-trim"])
def test_scatter_module_passes_the_manifest(sub):
    assert _has_option(_script_block(SCATTER_MODULE[sub]), "--manifest")


@pytest.mark.parametrize("sub", sorted(SCATTER_MODULE))
def test_scatter_module_keeps_temporary_files_in_the_task_directory(sub):
    script = _script_block(SCATTER_MODULE[sub])
    lines = [ln.strip() for ln in script.splitlines()]
    assert 'export TMPDIR="\\${PWD}"' in lines, SCATTER_MODULE[sub]
    assert lines.index('export TMPDIR="\\${PWD}"') < next(
        i for i, ln in enumerate(lines) if ln.startswith("relocaTE3 ")
    )


# ------------------------------------------------------------ long reads
#
# A long-read sample (sheet read_type ont, ont-hq, hifi, clr) runs the stages
# of `relocaTE3 run-all --read-type`, one module each. The expected options
# come from run-all's own plan (RelocaTE3.longread.run.plan_stages), built
# with every optional input given (annotation, family map, min depth) and
# for both lr-align sources (FASTQs and a given BAM), so a stage option
# added to run-all fails here until its module passes it too.

LR_STAGE_MODULE = {
    "lr-align": "relocate3_lr_align",
    "lr-signatures": "relocate3_lr_signatures",
    "lr-cluster": "relocate3_lr_cluster",
    "lr-annotate": "relocate3_lr_annotate",
    "lr-call": "relocate3_lr_call",
    "lr-place": "relocate3_lr_place",
    "lr-genotype": "relocate3_lr_genotype",
    "lr-absence": "relocate3_lr_absence",
    "lr-export": "relocate3_lr_export",
}

#: conf/base.config label of each long-read module.
LR_LABEL = {
    "lr-align": "process_high",
    "lr-place": "process_high",
    "lr-annotate": "process_medium",
    "lr-absence": "process_medium",
    "lr-signatures": "process_single",
    "lr-cluster": "process_single",
    "lr-call": "process_single",
    "lr-genotype": "process_single",
    "lr-export": "process_single",
}


def _lr_plans():
    from RelocaTE3.longread import run as lr_run

    def plan(**source):
        values = dict(
            outdir="out", name="s", genome_fasta="g.fa", threads=4,
            repeatmasker="rm.out", family_map="map.tsv", min_depth=5,
            read_type="hifi", te_library="te.fa", consensus_engine="auto",
            target="ALL", te_name="repeat", left=None, reads=None, bam=None,
            shared_read_window=500000,
        )  # fmt: skip
        values.update(source)
        return lr_run.plan_stages(argparse.Namespace(**values))

    return [plan(reads=["r.fq"]), plan(bam="given.bam")]


def _lr_expected(step: str) -> set[tuple[str, ...]]:
    """Option-string groups (one per option) run-all passes to ``step``."""
    out = set()
    for stages in _lr_plans():
        for stage in stages:
            if stage.label != step:
                continue
            parser = argparse.ArgumentParser()
            stage.menu(parser)
            for token in stage.argv:
                if token.startswith("-") and token in parser._option_string_actions:
                    out.add(tuple(parser._option_string_actions[token].option_strings))
    assert out, f"run-all plans no {step}"
    return out


def test_every_long_read_stage_has_a_module():
    labels = {s.label for stages in _lr_plans() for s in stages}
    assert labels == set(LR_STAGE_MODULE)


@pytest.mark.parametrize("step", sorted(LR_STAGE_MODULE))
def test_long_read_module_runs_its_subcommand(step):
    script = _script_block(LR_STAGE_MODULE[step])
    assert re.search(rf"\brelocaTE3\s+{re.escape(step)}(?![\w-])", script), step


@pytest.mark.parametrize("step", sorted(LR_STAGE_MODULE))
def test_long_read_module_passes_every_run_all_argument(step):
    script = _script_block(LR_STAGE_MODULE[step])
    missing = [
        "/".join(opts)
        for opts in sorted(_lr_expected(step))
        if not any(_has_option(script, o) for o in opts)
    ]
    assert not missing, f"{LR_STAGE_MODULE[step]} does not pass: {', '.join(missing)}"


@pytest.mark.parametrize(
    ("step", "value"),
    [
        ("lr-align", "meta.read_type"),
        ("lr-signatures", "meta.read_type"),
        ("lr-align", "task.cpus"),
        ("lr-annotate", "task.cpus"),
        ("lr-place", "task.cpus"),
        ("lr-place", "params.consensus_engine"),
        ("lr-call", "params.shared_read_window"),
        ("lr-genotype", "params.long_read_min_depth"),
        ("lr-absence", "params.long_read_min_depth"),
        ("lr-export", "params.target"),
        ("lr-export", "params.te_name"),
    ],
)
def test_long_read_module_takes_its_setting(step, value):
    assert value in _script_block(LR_STAGE_MODULE[step])


@pytest.mark.parametrize("step", sorted(LR_STAGE_MODULE))
def test_long_read_module_label(step):
    text = (MODULES / LR_STAGE_MODULE[step] / "main.nf").read_text()
    assert re.findall(r"^\s*label\s+'(\w+)'", text, re.M) == [LR_LABEL[step]]
    assert re.search(rf"withLabel:\s*{LR_LABEL[step]}\b",
                     (ROOT / "conf" / "base.config").read_text())  # fmt: skip


@pytest.mark.parametrize("step", sorted(LR_STAGE_MODULE))
def test_long_read_module_writes_versions(step):
    script = _script_block(LR_STAGE_MODULE[step])
    assert "versions.yml" in script and "relocaTE3 --version" in script


#: Tools (besides relocate3) each long-read module's versions.yml records:
#: the external programs and libraries its stage calls.
LR_VERSIONS = {
    "lr-align": ("minimap2", "samtools"),
    "lr-annotate": ("minimap2",),
    "lr-place": ("minimap2", "pysam", "pyabpoa", "pyspoa"),
    "lr-genotype": ("pysam",),
    "lr-absence": ("pysam",),
}


@pytest.mark.parametrize("step", sorted(LR_VERSIONS))
def test_long_read_module_records_its_tool_versions(step):
    script = _script_block(LR_STAGE_MODULE[step])
    versions = script[script.index("END_VERSIONS") :]
    for tool in LR_VERSIONS[step]:
        assert re.search(rf"(?m)^\s*{tool}: ", versions), (step, tool)


@pytest.mark.parametrize("step", sorted(set(LR_STAGE_MODULE) - {"lr-export"}))
def test_long_read_module_keeps_temporary_files_in_the_task_directory(step):
    # lr-export is the exception: its only temporary file is the reference TE
    # BED, checked against the RepeatMasker name hint at the relative path
    # results/.<target>.<te_name>.lr-export.partial/ref_te_copies.bed (the
    # work directory is not part of it). Only when target or te_name contain
    # the hint does it fall back to a tempfile directory, and it raises a
    # ValueError if that path matches too; a TMPDIR in the work directory
    # would fail whenever the work path contains "rm" or ".out", so TMPDIR
    # is left to the executor.
    script = _script_block(LR_STAGE_MODULE[step])
    lines = [ln.strip() for ln in script.splitlines()]
    assert 'export TMPDIR="\\${PWD}"' in lines, LR_STAGE_MODULE[step]
    assert lines.index('export TMPDIR="\\${PWD}"') < next(
        i for i, ln in enumerate(lines) if ln.startswith("relocaTE3 ")
    )


def test_long_read_modules_are_published_per_sample():
    """conf/modules.config: every long-read module in the per-sample rule."""
    text = (ROOT / "conf" / "modules.config").read_text()
    selectors = re.findall(r"withName:\s*'([^']+)'", text)
    for step, module in LR_STAGE_MODULE.items():
        name = module.upper()
        assert any(name in sel.split("|") for sel in selectors), (step, name)
