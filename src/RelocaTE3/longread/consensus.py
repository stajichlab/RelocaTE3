"""Long-read consensus: partial-order alignment of the reads at one call.

Two engines are wrapped. abPOA (``pyabpoa``) is preferred; spoa (``pyspoa``,
imported as ``spoa``) is the fallback. The bioconda pyabpoa build is compiled
for AVX2 and kills the process with SIGILL ("Illegal instruction"), which
Python cannot catch, on CPUs without it. So pyabpoa is first imported in a
child process (:func:`abpoa_unavailable_reason`) and only imported here once that
child succeeds. ``auto`` picks abPOA when it runs and spoa otherwise; the
probe's reason (SIGILL -> AVX2, else the last stderr line) is logged or
raised. spoa runs global alignment (``algorithm=1``, Needleman-Wunsch) without
building an MSA: segments share both flanks, so they align end to end.
"""

from __future__ import annotations

import functools
import logging
import subprocess
import sys
from collections.abc import Sequence

logger = logging.getLogger(__name__)

ENGINES = ("auto", "abpoa", "spoa")

_PROBE = "import pyabpoa as p; p.msa_aligner()"
_PROBE_TIMEOUT = 60


_SIGILL = -4


@functools.cache
def abpoa_unavailable_reason() -> str | None:
    """Probe pyabpoa in a child process and say why it cannot run, if so.

    The bioconda build needs AVX2 and kills the process with SIGILL on older
    CPUs, so it is never imported in this process before this check passes.
    The result is cached for the process
    (``abpoa_unavailable_reason.cache_clear()`` resets it).

    Returns:
        None when the child exits 0. Otherwise a short reason: SIGILL names
        AVX2; another failure gives the child's last stderr line (or its
        exit status); a timeout or failure to start says so.
    """
    try:
        result = subprocess.run(
            [sys.executable, "-c", _PROBE],
            capture_output=True,
            timeout=_PROBE_TIMEOUT,
        )
    except subprocess.TimeoutExpired:
        return f"the pyabpoa probe timed out after {_PROBE_TIMEOUT} s"
    except OSError as exc:
        return f"the pyabpoa probe failed to start: {exc}"
    if result.returncode == 0:
        return None
    stderr = result.stderr.decode(errors="replace").strip()
    logger.debug("pyabpoa probe exited %d: %s", result.returncode, stderr)
    if result.returncode == _SIGILL:
        return "it died with SIGILL (the bioconda build needs a CPU with AVX2)"
    lines = stderr.splitlines()
    return lines[-1].strip() if lines else f"the probe exited {result.returncode}"


def abpoa_available() -> bool:
    """Report whether pyabpoa runs here (see :func:`abpoa_unavailable_reason`).

    Returns:
        True when the cached probe found no reason against it.
    """
    return abpoa_unavailable_reason() is None


def resolve_engine(name: str) -> str:
    """Resolve a requested consensus engine to one that runs here.

    Args:
        name: One of :data:`ENGINES`.

    Returns:
        ``"abpoa"`` or ``"spoa"``. ``auto`` gives ``abpoa`` when
        :func:`abpoa_unavailable_reason` finds none, else ``spoa`` with a
        warning naming the reason.

    Raises:
        ValueError: ``name`` is not in :data:`ENGINES`.
        RuntimeError: ``abpoa`` was requested but cannot run on this CPU.
    """
    if name not in ENGINES:
        raise ValueError(
            f"unknown consensus engine {name!r}; expected one of {ENGINES}"
        )
    if name == "spoa":
        return "spoa"
    reason = abpoa_unavailable_reason()
    if reason is None:
        return "abpoa"
    if name == "auto":
        logger.warning("abPOA (pyabpoa) cannot run here (%s); using spoa for "
                       "consensus", reason)  # fmt: skip
        return "spoa"
    raise RuntimeError(f"abPOA (pyabpoa) cannot run here: {reason}. "
                       "Use --consensus-engine spoa (or auto).")  # fmt: skip


def consensus(seqs: Sequence[str], engine: str) -> str:
    """Build the consensus of one or more sequences.

    Args:
        seqs: Sequences to combine (any case).
        engine: A resolved engine, ``"abpoa"`` or ``"spoa"`` (see
            :func:`resolve_engine`).

    Returns:
        The upper-cased consensus. A single sequence is returned unchanged
        apart from upper-casing.

    Raises:
        ValueError: ``seqs`` is empty or ``engine`` is not a resolved engine.
    """
    if engine not in ("abpoa", "spoa"):
        raise ValueError(f"consensus engine must be 'abpoa' or 'spoa', got {engine!r}")
    seqs = [s.upper() for s in seqs]
    if not seqs:
        raise ValueError("consensus needs at least one sequence")
    if len(seqs) == 1:
        return seqs[0]
    if engine == "abpoa":
        import pyabpoa

        result = pyabpoa.msa_aligner().msa(seqs, out_cons=True, out_msa=False)
        return result.cons_seq[0].upper()
    import spoa

    return spoa.poa(list(seqs), algorithm=1, genmsa=False)[0].upper()
