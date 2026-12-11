"""Long-read genotyping (milestone L5): allele fraction and genotype class.

Per site, alt reads (the call's reads) are weighed against ref reads
(alignments crossing the empty site, see :func:`is_ref_read`). The allele
fraction gets a 95% Wilson interval (:func:`wilson_interval`) and the class
comes from a binomial likelihood (:func:`classify`). Long reads have no
RelocaTE2 counterpart, so this is new logic; class names match the
short-read ``characterize`` step. :func:`genotype_sites` runs both over a
BAM/CRAM for a list of sites. Sites lr-place skipped (calls lr-call
filtered, placement ``skipped``) are not genotyped (L7): they get class
``not_genotyped`` with zero counts, and neither their clusters nor the BAM
are read for them. So their clusters and signatures no longer need to be
present: the check that every site's clusters and signatures exist covers
genotyped sites only (intended, as in lr-place).
"""

from __future__ import annotations

import math
import os
from collections.abc import Mapping, Sequence

import pysam

from RelocaTE3.longread.model import (
    GENOTYPES, NOT_GENOTYPED, Cluster, Genotype, Placement, Site,
)  # fmt: skip

REF_FLANK = 100
MIN_MAPQ = 20
MIN_INDEL = 50
MIN_CLIP = 100
ERROR_RATE = 0.02
SOMATIC_AF = 0.15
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


def check_params(
    *,
    error_rate: float = ERROR_RATE,
    somatic_af: float = SOMATIC_AF,
    min_depth: int = MIN_DEPTH,
    min_mapq: int = MIN_MAPQ,
) -> None:
    """Check genotyping parameters.

    Args:
        error_rate: Per-read error e; needs ``0 < e < somatic_af``.
        somatic_af: Somatic allele fraction; needs ``e < somatic_af < 0.5``.
        min_depth: Fewest reads to classify; needs ``>= 1``.
        min_mapq: Lowest MAPQ of a ref read; needs ``>= 0``.

    Raises:
        ValueError: Naming the first parameter out of range.
    """
    if not 0.0 < error_rate < somatic_af < 0.5:
        raise ValueError(f"need 0 < error_rate < somatic_af < 0.5, got "
                         f"error_rate={error_rate}, somatic_af={somatic_af}")  # fmt: skip
    if min_depth < 1:
        raise ValueError(f"min_depth must be at least 1, got {min_depth}")
    if min_mapq < 0:
        raise ValueError(f"min_mapq must be at least 0, got {min_mapq}")


def classify(
    k: int,
    n: int,
    *,
    error_rate: float = ERROR_RATE,
    somatic_af: float = SOMATIC_AF,
    min_depth: int = MIN_DEPTH,
) -> tuple[str, float]:
    """Genotype class from the binomial likelihood of k alt reads in n.

    Models: homozygous p = 1 - e; heterozygous p = 0.5; somatic_insertion
    p = ``somatic_af`` (fixed, not fitted); absent p = e (reported as
    ``other``). The highest log-likelihood wins; ties go to the first of
    homozygous, heterozygous, somatic_insertion, absent. The fixed somatic
    fraction replaced a free fit in [e, 0.35], which called true
    heterozygotes somatic 18% of the time at 30x (decision 2026-11-30 in
    the L5 design).

    Args:
        k: Alt reads.
        n: Alt + ref reads.
        error_rate: Per-read error e.
        somatic_af: Allele fraction of the somatic model.
        min_depth: Fewest reads to classify; below it the class is ``other``.

    Returns:
        ``(class, margin)``: margin is the best log-likelihood minus the
        runner-up's (natural log, >= 0); ``("other", 0.0)`` when
        ``n < min_depth``.

    Raises:
        ValueError: If ``k`` is outside ``[0, n]`` or a parameter fails
            :func:`check_params`.
    """
    check_params(error_rate=error_rate, somatic_af=somatic_af,
                 min_depth=min_depth)  # fmt: skip
    if not 0 <= k <= n:
        raise ValueError(f"need 0 <= k <= n, got k={k}, n={n}")
    if n < min_depth:
        return ("other", 0.0)
    models = [("homozygous", 1.0 - error_rate), ("heterozygous", 0.5),
              ("somatic_insertion", somatic_af), ("other", error_rate)]  # fmt: skip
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
    ref_length: int | None = None,
) -> bool:
    """Whether an alignment crosses the window ``[lo, hi]`` as reference.

    The window is ``[bp - flank, bp + flank]`` clamped to ``[0,
    ref_length]`` (``lo`` to 0 always, ``hi`` only when ``ref_length`` is
    given): near a sequence end a read can only cross the clamped part. The
    alignment must be mapped, not secondary (supplementary is fine), have a
    CIGAR and MAPQ >= ``min_mapq``, start at or before ``lo`` and end at or
    after ``hi``, i.e. cover the window's bases ``[lo, hi)``. Walking the
    CIGAR, an indel of length >= ``min_indel`` breaks the window when it
    touches one of those bases: a deletion when it deletes one, an insertion
    at reference position ``pos`` (between bases ``pos - 1`` and ``pos``)
    when either neighbouring base is one, i.e. ``lo <= pos <= hi``; the
    rule is symmetric, so an insertion right at either window edge counts.
    A soft clip of length >=
    ``min_clip`` disqualifies only if its reference position
    (``reference_start`` for a leading clip, ``reference_end`` for a
    trailing one) is in ``[lo, hi]``; as the read must cross the window,
    that happens only at the edges (start == lo or end == hi).

    Args:
        aln: The alignment.
        bp: Breakpoint (0-based) on the alignment's reference sequence.
        flank: Half-width of the window.
        min_mapq: Lowest mapping quality accepted.
        min_indel: Shortest insertion or deletion that breaks the window.
        min_clip: Shortest soft clip that breaks the window.
        ref_length: Length of the sequence; clamps the window end.

    Returns:
        True when the alignment is reference sequence across the window.
    """
    if aln.is_unmapped or aln.is_secondary or aln.mapping_quality < min_mapq:
        return False
    lo, hi = max(0, bp - flank), bp + flank
    if ref_length is not None:
        hi = min(hi, ref_length)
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
            if length >= min_indel and pos < hi and pos + length > lo:
                return False
        elif op == pysam.CSOFT_CLIP and length >= min_clip:
            clip_pos = end if seen_ref else start
            if lo <= clip_pos <= hi:
                return False
        if op in _REF_OPS:
            pos += length
            seen_ref = True
    return True


def _alt_reads(site: Site, clusters: Mapping[str, Cluster],
               signature_reads: Mapping[str, str]) -> set[str]:  # fmt: skip
    """Distinct read ids of the signatures of the site's call clusters."""
    reads: set[str] = set()
    for cid in site.call.cluster_ids:
        if cid not in clusters:
            raise ValueError(f"site {site.site_id}: unknown cluster {cid!r}")
        for sid in clusters[cid].signature_ids:
            if sid not in signature_reads:
                raise ValueError(f"site {site.site_id}: cluster {cid!r} has "
                                 f"unknown signature {sid!r}")  # fmt: skip
            reads.add(signature_reads[sid])
    return reads


def genotype_sites(
    sites: Sequence[Site],
    clusters: Mapping[str, Cluster],
    signature_reads: Mapping[str, str],
    bam: str | os.PathLike[str],
    *,
    reference_fasta: str | os.PathLike[str] | None = None,
    flank: int = REF_FLANK,
    min_mapq: int = MIN_MAPQ,
    min_indel: int = MIN_INDEL,
    min_clip: int = MIN_CLIP,
    error_rate: float = ERROR_RATE,
    somatic_af: float = SOMATIC_AF,
    min_depth: int = MIN_DEPTH,
    stats: dict[str, int] | None = None,
) -> list[Genotype]:
    """Genotype every placed site from its alt reads and the BAM/CRAM's ref reads.

    A site with placement :attr:`~Placement.SKIPPED` (its call failed
    lr-call) is not genotyped: its row has class ``not_genotyped``, 0 alt
    and ref reads, AF and interval 0.0 and margin 0.0; its clusters need
    not be in ``clusters`` and no alignment is fetched for it. The key is
    the placement (what lr-place decided), not ``call.passed``: lr-place
    adds ``DUPLICATE``/``REF_TE_BOUNDARY`` to placed sites, which are still
    genotyped as before.

    Alt reads are the distinct read ids of the signatures of the site's call
    clusters; the parts of a split site share one call and so one alt set
    (this assumes the parts sit on one haplotype). Ref reads are the
    distinct query names of alignments fetched from ``[bp - flank, bp +
    flank]`` clamped to the sequence, that pass :func:`is_ref_read` (with
    the same clamped window) and are not alt reads. Near a sequence end the
    window cannot be fully crossed, so ref reads are counted over the
    clamped part. Sites are fetched in
    ``(reference_id, sequence_id, breakpoint)`` order from one open file;
    the result keeps the input order. AF = alt / (alt + ref), 0.0 at depth
    0, with :func:`wilson_interval`; the class is :func:`classify` of
    ``(alt, alt + ref)``.

    Args:
        sites: Sites to genotype (skipped ones get ``not_genotyped``).
        clusters: Cluster id -> cluster, for at least the clusters of the
            sites that are not skipped.
        signature_reads: Signature id -> read id, for at least the clusters'
            signatures (a map of read ids, not whole signatures, keeps the
            sequences out of memory).
        bam: Coordinate-sorted, indexed BAM/CRAM of the sample.
        reference_fasta: Reference FASTA; needed to read a CRAM.
        flank: Half-width of the ref-read window.
        min_mapq: Lowest MAPQ of a ref read.
        min_indel: Shortest indel that disqualifies a ref read.
        min_clip: Shortest soft clip that disqualifies a ref read.
        error_rate: Per-read error rate for :func:`classify`.
        somatic_af: Somatic allele fraction for :func:`classify`.
        min_depth: Fewest reads to classify; below it the class is ``other``.
        stats: If given, filled with ``sites`` (all, skipped included),
            ``depth_zero``, ``low_depth`` (depth below ``min_depth``, depth
            0 included; genotyped sites only) and a count per genotype
            class (``not_genotyped`` = skipped sites).

    Returns:
        One genotype per site, in the input order.

    Raises:
        ValueError: If a genotyped site names a cluster missing from ``clusters``, a
            cluster names a signature missing from ``signature_reads``, a
            site's sequence is not in the alignment file, or a parameter
            fails :func:`check_params`.
    """
    check_params(error_rate=error_rate, somatic_af=somatic_af,
                 min_depth=min_depth, min_mapq=min_mapq)  # fmt: skip
    todo = [s.placement != Placement.SKIPPED for s in sites]
    alts = [_alt_reads(s, clusters, signature_reads) if t else set()
            for s, t in zip(sites, todo)]  # fmt: skip
    order = sorted((i for i in range(len(sites)) if todo[i]), key=lambda i: (
        sites[i].call.locus.reference_id, sites[i].call.locus.sequence_id,
        sites[i].breakpoint))  # fmt: skip
    refs = [0] * len(sites)
    ref_fasta = None if reference_fasta is None else str(reference_fasta)
    with pysam.AlignmentFile(str(bam), reference_filename=ref_fasta) as fh:
        lengths = dict(zip(fh.references, fh.lengths))
        for i in order:
            site = sites[i]
            seq, bp = site.call.locus.sequence_id, site.breakpoint
            if seq not in lengths:
                raise ValueError(f"site {site.site_id}: sequence {seq!r} is not "
                                 f"in {bam}")  # fmt: skip
            length = lengths[seq]
            lo, hi = max(0, bp - flank), min(length, bp + flank)
            names = {
                aln.query_name
                for aln in fh.fetch(seq, lo, hi)
                if aln.query_name not in alts[i]
                and is_ref_read(aln, bp, flank=flank, min_mapq=min_mapq,
                                min_indel=min_indel, min_clip=min_clip,
                                ref_length=length)
            }  # fmt: skip
            refs[i] = len(names)
    counts = dict.fromkeys(("sites", "depth_zero", "low_depth", *GENOTYPES), 0)
    genotypes = []
    for site, alt_set, ref, t in zip(sites, alts, refs, todo):
        counts["sites"] += 1
        if not t:
            genotypes.append(Genotype(
                site=site, alt_reads=0, ref_reads=0, allele_fraction=0.0,
                af_low=0.0, af_high=0.0, genotype=NOT_GENOTYPED, genotype_lr=0.0,
            ))  # fmt: skip
            counts[NOT_GENOTYPED] += 1
            continue
        alt = len(alt_set)
        depth = alt + ref
        low, high = wilson_interval(alt, depth)
        cls, margin = classify(alt, depth, error_rate=error_rate,
                               somatic_af=somatic_af, min_depth=min_depth)  # fmt: skip
        genotypes.append(Genotype(
            site=site, alt_reads=alt, ref_reads=ref,
            allele_fraction=alt / depth if depth else 0.0, af_low=low,
            af_high=high, genotype=cls, genotype_lr=margin,
        ))  # fmt: skip
        counts["depth_zero"] += depth == 0
        counts["low_depth"] += depth < min_depth
        counts[cls] += 1
    if stats is not None:
        stats.update(counts)
    return genotypes
