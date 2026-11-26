"""Long-read consensus: partial-order alignment of the reads at one call.

Two engines are wrapped. abPOA (``pyabpoa``) is preferred; spoa (``pyspoa``,
imported as ``spoa``) is the fallback. The bioconda pyabpoa build is compiled
for AVX2 and kills the process with SIGILL ("Illegal instruction"), which
Python cannot catch, on CPUs without it. So pyabpoa is first imported in a
child process (:func:`abpoa_available`) and only imported here once that
child succeeds. ``auto`` picks abPOA when it runs and spoa otherwise.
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


@functools.cache
def abpoa_available() -> bool:
    """Report whether pyabpoa imports and builds an aligner in a child process.

    The bioconda build needs AVX2 and kills the process with SIGILL on older
    CPUs, so it is never imported in this process before this check passes.
    The result is cached for the process (``abpoa_available.cache_clear()``
    resets it).

    Returns:
        True when the child exits 0; False on a non-zero exit (including
        death by signal), a timeout, or failure to start the child.
    """
    try:
        result = subprocess.run(
            [sys.executable, "-c", _PROBE],
            capture_output=True,
            timeout=_PROBE_TIMEOUT,
        )
    except (subprocess.TimeoutExpired, OSError) as exc:
        logger.debug("pyabpoa probe failed to run: %s", exc)
        return False
    if result.returncode != 0:
        logger.debug(
            "pyabpoa probe exited %d: %s",
            result.returncode,
            result.stderr.decode(errors="replace").strip(),
        )
        return False
    return True


def resolve_engine(name: str) -> str:
    """Resolve a requested consensus engine to one that runs here.

    Args:
        name: One of :data:`ENGINES`.

    Returns:
        ``"abpoa"`` or ``"spoa"``. ``auto`` gives ``abpoa`` when
        :func:`abpoa_available`, else ``spoa`` with a warning.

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
    if abpoa_available():
        return "abpoa"
    if name == "auto":
        logger.warning(
            "abPOA (pyabpoa) cannot run here (the bioconda build needs a CPU "
            "with AVX2); using spoa for consensus"
        )
        return "spoa"
    raise RuntimeError(
        "abPOA (pyabpoa) cannot run here: the bioconda build needs a CPU with "
        "AVX2. Use --consensus-engine spoa (or auto)."
    )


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

    return spoa.poa(seqs)[0].upper()
