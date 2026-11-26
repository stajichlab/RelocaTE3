"""Long-read consensus wrapper: abPOA with a spoa fallback.

The noisy-copy cases build their inputs from a fixed seed; the expected
consensus is the sequence the copies were mutated from, not the output of the
code under test. abPOA cases are skipped on CPUs without AVX2, where the
bioconda pyabpoa build cannot run.
"""

from __future__ import annotations

import logging
import random
import subprocess

import pytest

from RelocaTE3.longread import consensus as consensus_mod
from RelocaTE3.longread.consensus import (
    ENGINES, abpoa_available, abpoa_unavailable_reason, consensus, resolve_engine,
)  # fmt: skip

ABPOA_OK = abpoa_available()
needs_abpoa = pytest.mark.skipif(
    not ABPOA_OK, reason="pyabpoa cannot run on this CPU (bioconda build needs AVX2)"
)


@pytest.fixture(autouse=True)
def _fresh_probe_cache():
    abpoa_unavailable_reason.cache_clear()
    yield
    abpoa_unavailable_reason.cache_clear()


AVX2_REASON = "it died with SIGILL (the bioconda build needs a CPU with AVX2)"


def _noisy_copies(n: int = 3, length: int = 300, rate: float = 0.02, seed: int = 9):
    """Return (original, copies): ``n`` copies with ``rate`` substitutions each."""
    rng = random.Random(seed)
    original = "".join(rng.choice("ACGT") for _ in range(length))
    n_subs = round(length * rate)
    copies = []
    for _ in range(n):
        seq = list(original)
        for pos in rng.sample(range(length), n_subs):
            seq[pos] = rng.choice([b for b in "ACGT" if b != seq[pos]])
        copies.append("".join(seq))
    # Majority vote recovers the original only if no position is mutated in
    # two copies; the fixed seed is chosen so that holds.
    hits = [sum(c[i] != original[i] for c in copies) for i in range(length)]
    assert max(hits) == 1 and all(c != original for c in copies)
    return original, copies


def test_engines_constant():
    assert ENGINES == ("auto", "abpoa", "spoa")


@pytest.mark.parametrize("engine", ["spoa", pytest.param("abpoa", marks=needs_abpoa)])
def test_one_sequence_passes_through_upper_cased(engine):
    assert consensus(["acgtTTGA"], engine) == "ACGTTTGA"


@pytest.mark.parametrize("engine", ["spoa", pytest.param("abpoa", marks=needs_abpoa)])
def test_three_noisy_copies_give_back_the_original(engine):
    original, copies = _noisy_copies()
    assert consensus(copies, engine) == original


@pytest.mark.parametrize("engine", ["spoa", pytest.param("abpoa", marks=needs_abpoa)])
def test_output_is_upper_case(engine):
    original, copies = _noisy_copies()
    assert consensus([c.lower() for c in copies], engine) == original


def test_empty_input_is_an_error():
    with pytest.raises(ValueError):
        consensus([], "spoa")


@pytest.mark.parametrize("engine", ["auto", "poa", ""])
def test_consensus_rejects_unresolved_or_unknown_engine(engine):
    with pytest.raises(ValueError):
        consensus(["ACGT", "ACGT"], engine)


def test_resolve_unknown_engine_is_an_error():
    with pytest.raises(ValueError):
        resolve_engine("racon")


def test_resolve_spoa_is_spoa(monkeypatch):
    monkeypatch.setattr(
        consensus_mod, "abpoa_unavailable_reason", lambda: pytest.fail("must not probe")
    )
    assert resolve_engine("spoa") == "spoa"


def test_resolve_auto_falls_back_to_spoa_with_warning(monkeypatch, caplog):
    monkeypatch.setattr(consensus_mod, "abpoa_unavailable_reason", lambda: AVX2_REASON)
    with caplog.at_level(logging.WARNING, logger=consensus_mod.__name__):
        assert resolve_engine("auto") == "spoa"
    warnings = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert warnings and "AVX2" in warnings[0].getMessage()


def test_resolve_auto_prefers_abpoa(monkeypatch):
    monkeypatch.setattr(consensus_mod, "abpoa_unavailable_reason", lambda: None)
    assert resolve_engine("auto") == "abpoa"


def test_resolve_abpoa_unavailable_is_an_error(monkeypatch):
    monkeypatch.setattr(consensus_mod, "abpoa_unavailable_reason", lambda: AVX2_REASON)
    with pytest.raises(RuntimeError) as err:
        resolve_engine("abpoa")
    assert "AVX2" in str(err.value)
    assert "--consensus-engine spoa" in str(err.value)


def test_probe_false_on_nonzero_exit_and_cached(monkeypatch):
    calls = []

    def fake_run(cmd, **kwargs):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, -4, b"", b"Illegal instruction")

    monkeypatch.setattr(consensus_mod.subprocess, "run", fake_run)
    assert abpoa_available() is False
    assert abpoa_available() is False
    assert len(calls) == 1


def test_probe_true_on_zero_exit(monkeypatch):
    monkeypatch.setattr(
        consensus_mod.subprocess,
        "run",
        lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0, b"", b""),
    )
    assert abpoa_available() is True


@pytest.mark.parametrize(
    "exc", [subprocess.TimeoutExpired("python", 60), OSError("no python")]
)
def test_probe_false_on_timeout_or_oserror(monkeypatch, exc):
    def boom(cmd, **kwargs):
        raise exc

    monkeypatch.setattr(consensus_mod.subprocess, "run", boom)
    assert abpoa_available() is False


def test_probe_does_not_import_pyabpoa_in_process(monkeypatch):
    import sys

    monkeypatch.setattr(
        consensus_mod.subprocess,
        "run",
        lambda cmd, **kw: subprocess.CompletedProcess(cmd, 1, b"", b""),
    )
    monkeypatch.delitem(sys.modules, "pyabpoa", raising=False)
    abpoa_available()
    assert "pyabpoa" not in sys.modules


def _fake_run(code: int, stderr: bytes):
    return lambda cmd, **kw: subprocess.CompletedProcess(cmd, code, b"", stderr)


def test_probe_reason_sigill_names_avx2(monkeypatch):
    monkeypatch.setattr(consensus_mod.subprocess, "run",
                        _fake_run(-4, b"Illegal instruction"))  # fmt: skip
    reason = abpoa_unavailable_reason()
    assert "SIGILL" in reason and "AVX2" in reason
    assert abpoa_available() is False


def test_probe_reason_other_failure_is_last_stderr_line(monkeypatch):
    err = (b"Traceback (most recent call last):\n  ...\n"
           b"ModuleNotFoundError: No module named 'pyabpoa'\n")  # fmt: skip
    monkeypatch.setattr(consensus_mod.subprocess, "run", _fake_run(1, err))
    assert (
        abpoa_unavailable_reason() == "ModuleNotFoundError: No module named 'pyabpoa'"
    )
    with pytest.raises(RuntimeError) as exc:
        resolve_engine("abpoa")
    assert "No module named 'pyabpoa'" in str(exc.value)
    assert "AVX2" not in str(exc.value)
    assert "--consensus-engine spoa" in str(exc.value)


def test_probe_reason_none_when_ok(monkeypatch):
    monkeypatch.setattr(consensus_mod.subprocess, "run", _fake_run(0, b""))
    assert abpoa_unavailable_reason() is None


def test_spoa_runs_global_without_msa(monkeypatch):
    import spoa

    seen = {}

    def fake_poa(seqs, **kwargs):
        seen.update(kwargs, seqs=list(seqs))
        return ("acgt", [])

    monkeypatch.setattr(spoa, "poa", fake_poa)
    assert consensus(["ACGT", "ACGA"], "spoa") == "ACGT"
    assert seen == {"seqs": ["ACGT", "ACGA"], "algorithm": 1, "genmsa": False}
