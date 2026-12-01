"""Long-read genotyping (milestone L5): allele fraction and genotype class.

Per site, alt reads (the call's reads) are weighed against ref reads
(alignments crossing the empty site, see :func:`is_ref_read`). The allele
fraction gets a 95% Wilson interval (:func:`wilson_interval`) and the class
comes from a binomial likelihood (:func:`classify`). Long reads have no
RelocaTE2 counterpart, so this is new logic; class names match the
short-read ``characterize`` step.
"""

from __future__ import annotations

import math

import pysam

REF_FLANK = 100
MIN_MAPQ = 20
MIN_INDEL = 50
MIN_CLIP = 100
ERROR_RATE = 0.02
SOMATIC_MAX = 0.35
MIN_DEPTH = 5

_REF_OPS = frozenset(
    (
        pysam.CMATCH, pysam.CDEL, pysam.CREF_SKIP, pysam.CEQUAL, pysam.CDIFF,
    )
)  # fmt: skip


def wilson_interval(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """95% Wilson score interval for k successes in n.

    Args:
        k: Successes (alt reads), ``0 <= k <= n``.
        n: Trials (alt + ref reads).
        z: Normal quantile; 1.96 gives a 95% interval.

    Returns:
        ``(low, high)`` clamped to ``[0, 1]``; ``(0.0, 0.0)`` when ``n == 0``.

    Raises:
        ValueError: If ``k`` is outside ``[0, n]``.
    """
    if not 0 <= k <= n:
        raise ValueError(f"need 0 <= k <= n, got k={k}, n={n}")
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    centre = (p + z2 / (2 * n)) / denom
    half = z * math.sqrt(p * (1.0 - p) / n + z2 / (4 * n * n)) / denom
    # Clamp, and keep p inside: rounding can give -1e-17 at k=0 or 1+1e-16.
    return (max(0.0, min(p, centre - half)), min(1.0, max(p, centre + half)))


def _log_likelihood(k: int, n: int, p: float) -> float:
    # The binomial coefficient is common to every model and dropped.
    return k * math.log(p) + (n - k) * math.log(1.0 - p)


def classify(
    k: int,
    n: int,
    *,
    error_rate: float = ERROR_RATE,
    somatic_max: float = SOMATIC_MAX,
    min_depth: int = MIN_DEPTH,
) -> tuple[str, float]:
    """Genotype class from the binomial likelihood of k alt reads in n.

    Models: homozygous p = 1 - e; heterozygous p = 0.5; somatic_insertion
    p = clamp(k/n, e, somatic_max); absent p = e (reported as ``other``).
    The highest log-likelihood wins; ties go to the first of homozygous,
    heterozygous, somatic_insertion, absent. When k/n <= e the somatic p is
    clamped to e and the model is the absent model, so it is left out (else
    0 alt reads would tie and be called somatic with margin 0).

    Args:
        k: Alt reads.
        n: Alt + ref reads.
        error_rate: Per-read error e.
        somatic_max: Highest allele fraction the somatic model may take.
        min_depth: Fewest reads to classify; below it the class is ``other``.

    Returns:
        ``(class, margin)``: margin is the best log-likelihood minus the
        runner-up's (natural log, >= 0); ``("other", 0.0)`` when
        ``n < min_depth``.

    Raises:
        ValueError: If ``k`` is outside ``[0, n]``.
    """
    if not 0 <= k <= n:
        raise ValueError(f"need 0 <= k <= n, got k={k}, n={n}")
    if n < min_depth:
        return ("other", 0.0)
    models = [("homozygous", 1.0 - error_rate), ("heterozygous", 0.5)]
    if k / n > error_rate:
        models.append(("somatic_insertion", min(k / n, somatic_max)))
    models.append(("other", error_rate))
    scored = [(_log_likelihood(k, n, p), -i, name)
              for i, (name, p) in enumerate(models)]  # fmt: skip
    scored.sort(reverse=True)  # highest log L first; ties to the earlier model
    best, second = scored[0], scored[1]
    return (best[2], best[0] - second[0])


def is_ref_read(
    aln: pysam.AlignedSegment,
    bp: int,
    *,
    flank: int = REF_FLANK,
    min_mapq: int = MIN_MAPQ,
    min_indel: int = MIN_INDEL,
    min_clip: int = MIN_CLIP,
) -> bool:
    """Whether an alignment crosses ``[bp - flank, bp + flank]`` as reference.

    The alignment must be mapped, not secondary (supplementary is fine),
    have MAPQ >= ``min_mapq``, start at or before ``bp - flank`` and end at
    or after ``bp + flank``. Walking the CIGAR, no insertion of length >=
    ``min_indel`` may sit at a reference position in the window, and no
    deletion of that length may overlap it (its span ``[pos, pos + len]``
    meets the window). A soft clip of length >= ``min_clip`` disqualifies
    only if its reference position (``reference_start`` for a leading clip,
    ``reference_end`` for a trailing one) is in the window.

    Args:
        aln: The alignment.
        bp: Breakpoint (0-based) on the alignment's reference sequence.
        flank: Half-width of the window.
        min_mapq: Lowest mapping quality accepted.
        min_indel: Shortest insertion or deletion that breaks the window.
        min_clip: Shortest soft clip that breaks the window.

    Returns:
        True when the alignment is reference sequence across the window.
    """
    if aln.is_unmapped or aln.is_secondary or aln.mapping_quality < min_mapq:
        return False
    lo, hi = bp - flank, bp + flank
    start, end = aln.reference_start, aln.reference_end
    if end is None or start > lo or end < hi:
        return False
    pos = start
    seen_ref = False  # a clip before any reference op is a leading clip
    for op, length in aln.cigartuples or []:
        if op == pysam.CINS:
            if length >= min_indel and lo <= pos <= hi:
                return False
        elif op == pysam.CDEL:
            if length >= min_indel and pos <= hi and pos + length >= lo:
                return False
        elif op == pysam.CSOFT_CLIP and length >= min_clip:
            clip_pos = end if seen_ref else start
            if lo <= clip_pos <= hi:
                return False
        if op in _REF_OPS:
            pos += length
            seen_ref = True
    return True
