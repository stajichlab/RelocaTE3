"""Long-read export (L5): genotyped sites in the short-read per-sample formats.

Pure functions only; nothing here opens a file. They turn PASS
:class:`~RelocaTE3.longread.model.Genotype` records into the lines of the
short-read ``<target>.<te_name>.all_nonref_insert.txt``, its tier GFF, and
``*.characTErized.{txt,gff}``, so ``cohort`` (and its MultiQC summary
table) and the Nextflow cohort process read long-read exports unchanged;
per-sample ``sample-stats`` does not (it needs short-read intermediates).
The short-read modules are imported, never
edited; where a short-read writer is a pure function (the tier GFF row, the
family metadata columns, number formatting) it is called, not copied.
Returned lines carry no trailing newline and no header; the writer adds
``CHARACTERIZED_HEADER`` / ``CHARACTERIZED_GFF_HEADER`` (the tier GFF has
no header, insertions.py:2074-2079).

Conventions, with the short-read source they follow:

Coordinates (``start..end``)
    A short-read call spans its TSD, 1-based inclusive (models.py:137-140):
    ``start`` is the right-junction read's genomic start (left edge of the
    TSD) and ``end`` the left-junction read's genomic end (right edge)
    (insertions.py:380-385, 476-479, 908-909). A long-read site's breakpoint
    is the 0-based insertion point with TSD = reference[bp - L : bp]
    (longread/model.py Site), i.e. 1-based ``bp - L + 1 .. bp``; so
    ``start = bp - L + 1``, ``end = bp`` (:func:`short_read_span`). Checked
    on the short-read acceptance truth (tests/data/sim_genome
    MSU7.Chr3_2M.ALL.gff), where a truth start ``s`` has its TSD at 1-based
    ``s-L+1..s``: Retro1 12819 TTTGA -> 12815..12819, nDaiz 29247 GAGATTCT
    -> 29240..29247, karma 109868 AGTATACATGGT -> 109857..109868.
    With no TSD (``L = 0``) the span is the single base before the
    insertion, ``bp..bp``, as a short-read one-sided call with
    ``tsd_len 0`` on a left junction writes ``i_start = i_end = gend``
    (insertions.py:964). A ``ONE_SIDED`` site whose call has no ``RIGHT``
    clip (``n_clip_right == 0``) had no left-junction segment, so it was
    placed from the right junction (longread/place.py rules 15 and 18):
    its ``bp`` is the 0-based first base of the right flank, the TSD
    start. It is written as the short-read right-junction-only call with
    ``tsd_len 0``, ``i_start = i_end = gstart`` (insertions.py:959-964),
    where ``gstart`` is the 1-based ``reference_start + 1``
    (insertions.py:478) of that base: ``bp + 1 .. bp + 1``. A one-sided
    site with clips on both sides is taken as placed from the left (the
    Site record does not say which side aligned; the left side is tried
    first).

TSD
    The observed TSD; an empty one is written ``UNK``, the short-read
    token for an unresolved TSD (insertions.py:766, 783, 785).

TE
    ``families[0]`` (the TE next to the left junction), else
    ``call.family``, else the run's ``te_name``. Short-read rows carry the
    family primary, never the run label (insertions.py:974-978); the label
    only names the file (:155).

Junction counts (``T``/``R``/``L``)
    Short-read ``L`` counts left-junction reads (flank upstream of the TE,
    ending at the TSD's right edge) and ``R`` right-junction reads
    (insertions.py:206-211, 380-385). A spanning signature (``INS`` or
    ``SPLIT_INS``) shows both junctions; a ``RIGHT`` clip (clipped at the
    alignment end) is the upstream flank, so it supports the LEFT junction,
    and a ``LEFT`` clip the right one (longread/place.py rule 15,
    place.py:143-146, :316). So ``L = n_ins + n_split_ins + n_clip_right``
    and ``R = n_ins + n_split_ins + n_clip_left``; these are signature
    counts (longread/call.py:61), not distinct reads. ``T`` is
    ``alt_reads`` (distinct supporting reads), so unlike the short-read
    table ``T`` need not equal ``L + R``. ``ST``/``SR``/``SL`` (mate
    support) are 0: long reads have no mates.

Family columns
    Built by the short-read formatter :func:`insertions._te_family_metadata_columns`
    (insertions.py:854-868) from an :class:`~RelocaTE3.models.Insertion`
    holding the call's family vote (longread/call.py rule 4). The vote
    keeps only the winning family, so support lists that family alone,
    ``{call.family: k}`` (short-read support lists every family voted),
    with ``hits = round(te_read_fraction * n_reads)`` hit reads and ``k =
    round(family_fraction * hits)`` votes (the tables store fractions to 4
    dp, which round back exactly for n_reads < 10000; a call with more
    reads is refused, ValueError); confidence ``k /
    hits``; status as resolve_family (family.py:57-63): ``unique`` when
    ``k == hits``, ``dominant`` when ``2k > hits``, else ``ambiguous``; no
    hit reads -> no support, 0.0, ``unassigned``. Supporting-mate columns
    are the Insertion defaults (models.py:162-164); concordance is
    :func:`insertions._te_family_concordance` with no mate family
    (``junction_only``, insertions.py:841-851); candidate support empty,
    ambiguous reads 0, resolution ``selected_votes`` (models.py:169-171).
    The support family is the vote's, so for a split part or a nested
    insert it can differ from the TE column.

Strand
    ``call.te_strand``. Short-read always writes ``+``/``-``
    (insertions.py:969-970); a PASS long-read call always has a family and
    so a strand, and a ``.`` would be passed through.

characTErized
    Header and row layout of ``Characterizer._write_outputs``
    (characterize.py:490-540), the writer behind ``relocaTE3 characterize``
    (cli.py:1221): ``strain`` = sample, ``chromosome.pos`` =
    ``chrom:start..end``, ``avg_flankers`` = ``alt_reads`` rendered with
    ``_format_number`` (``%g``, characterize.py:28-30), ``spanners`` =
    ``ref_reads``, ``status`` = ``genotype`` (one of the classes cohort
    expects, cohort.py:75). Unlike the short-read writer, whose
    ``avg_flankers`` is ``T / 2`` (junction reads averaged over the two
    sides), it is the alt read count. The short-read writer keeps only
    two-sided or ``supporting_junction`` rows (characterize.py:216-217);
    every PASS long-read site is genotyped, so every one is written,
    one-sided sites included. Rows sort as
    there: chromosome as text, then ``end`` as an integer, then TSD
    (characterize.py:506-508). Its GFF line repeats the writer's layout,
    including the strand in column 6 and ``.`` in column 7
    (characterize.py:522-540).

all_nonref_insert order and tier GFF
    The short-read table is written in coordinate-sorted BAM order:
    reference sequence order, then position (insertions.py:163-165, 464-523).
    :func:`export_rows` sorts by ``sequence_order`` when given (the FASTA
    order), else by sequence name, then ``start``, ``end``. The tier GFF
    line is the short-read :func:`insertions._row_to_gff` of each row
    (insertions.py:1955-1998), the same call ``write_insertion_tiers``
    makes. With ``lr-export --ref-te-annotation`` the copies are passed to
    ``write_insertion_tiers`` as a BED, so its ``.all`` tier (and the
    headline and ``high_conf`` built from it) drops one-sided rows within
    3 bp (effectively ~5 bp: boundaries are marked ±2 bp, then compared
    with distance 3; RelocaTE2 behaviour) of a copy boundary of any family,
    RelocaTE2's rule (clean_false_positive.py: 82-91); ``--family-map`` is
    accepted for symmetry but the rule ignores family. Without one,
    ``.all`` equals ``.raw``.

Reference absences (``lr-export --ref-absence``)
    :func:`ref_absence_lines`: the ``homozygous`` and ``heterozygous``
    rows of an ``lr-absence`` table (annotated copies missing from the
    sample), one per copy: ``copy_id family name chromosome start..end
    strand class allele_fraction alt_reads ref_reads`` with the copy
    1-based inclusive (``copy_start + 1 .. copy_end``) and the allele
    fraction to 4 decimals (as the table stores it), sorted by sequence
    (``sequence_order`` when given, else name), then copy start, end and
    id. No short-read file has this content; RelocaTE2 reports reference
    copies only through its separate reference-insertion step.

Only PASS sites are exported (``call.passed``; lr-place adds
``DUPLICATE``, and with ``--ref-te-annotation`` ``REF_TE_BOUNDARY``, to the
call filters). Sites lr-place skipped (class ``not_genotyped``, L7) belong
to filtered calls and are dropped with the other non-PASS rows, so the
status column never holds ``not_genotyped``; a PASS ``not_genotyped`` row
is corrupt input and is refused.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence

from RelocaTE3.characterize import _format_family_support, _format_number
from RelocaTE3.insertions import (
    _row_to_gff, _te_family_concordance, _te_family_metadata_columns,
)  # fmt: skip
from RelocaTE3.longread.model import (
    NO_HIT, NOT_GENOTYPED, Genotype, Placement, RefAbsence,
)  # fmt: skip
from RelocaTE3.models import Insertion

UNKNOWN_TSD = "UNK"
CHARACTERIZED_HEADER = (
    "strain\tTE\tTSD\tchromosome.pos\tstrand\tavg_flankers\tspanners\t"
    "status\tTE_family_support\tTE_family_confidence\tTE_family_status\t"
    "TE_supporting_family_support\tTE_supporting_family_confidence\t"
    "TE_supporting_family_status\tTE_family_concordance\t"
    "TE_family_candidate_support\tTE_family_ambiguous_reads\tTE_family_resolution"
)
CHARACTERIZED_GFF_HEADER = "##gff-version 3"
REF_ABSENCE_HEADER = "\t".join((
    "copy_id", "family", "name", "chromosome", "start..end", "strand", "class",
    "allele_fraction", "alt_reads", "ref_reads",
))  # fmt: skip
#: Absence classes written by :func:`ref_absence_lines`.
REF_ABSENCE_CLASSES = ("homozygous", "heterozygous")


def short_read_span(
    breakpoint: int, tsd_length: int, *, right_only: bool = False
) -> tuple[int, int]:
    """1-based inclusive short-read ``(start, end)`` of a long-read site.

    Args:
        breakpoint: 0-based insertion point (TSD = reference[bp - L : bp]);
            for ``right_only``, the 0-based first base of the right flank.
        tsd_length: TSD length ``L``; 0 for no TSD.
        right_only: The site was placed from its right junction only
            (one-sided, so no TSD).

    Returns:
        ``(bp - L + 1, bp)``, ``(bp, bp)`` when ``L`` is 0, or ``(bp + 1,
        bp + 1)`` when ``right_only`` (insertions.py:959-964 with
        ``gstart``, insertions.py:478).

    Raises:
        ValueError: If ``tsd_length`` is negative or exceeds ``breakpoint``,
            or is not 0 with ``right_only``.
    """
    if tsd_length < 0 or tsd_length > breakpoint:
        raise ValueError(f"bad TSD length {tsd_length} at breakpoint {breakpoint}")
    if right_only:
        if tsd_length:
            raise ValueError(f"a right-only site has no TSD, got length "
                             f"{tsd_length} at breakpoint {breakpoint}")  # fmt: skip
        return breakpoint + 1, breakpoint + 1
    if tsd_length == 0:
        return breakpoint, breakpoint
    return breakpoint - tsd_length + 1, breakpoint


#: Fractions are stored to 4 dp; below this many reads they round back to
#: whole read counts exactly (error < 0.5 read).
MAX_VOTE_READS = 10_000


def _family_vote(gt: Genotype) -> tuple[dict[str, int], float, str]:
    call = gt.site.call
    if call.n_reads >= MAX_VOTE_READS:
        raise ValueError(
            f"site {gt.site.site_id}: {call.n_reads} reads; the family vote "
            f"can be rebuilt from the stored fractions only below "
            f"{MAX_VOTE_READS} reads")  # fmt: skip
    hits = round(call.te_read_fraction * call.n_reads)
    votes = round(call.family_fraction * hits)
    if hits == 0 or votes == 0 or call.family == NO_HIT:
        return {}, 0.0, "unassigned"
    status = (
        "unique" if votes == hits else "dominant" if 2 * votes > hits else "ambiguous"
    )
    return {call.family: votes}, votes / hits, status


def _te_name(gt: Genotype, te_name: str) -> str:
    site = gt.site
    if site.families:
        return site.families[0]
    return site.call.family if site.call.family != NO_HIT else te_name


def _insertion(gt: Genotype, te_name: str) -> Insertion:
    site, call = gt.site, gt.site.call
    right_only = site.placement == Placement.ONE_SIDED and call.n_clip_right == 0
    start, end = short_read_span(site.breakpoint, len(site.tsd),
                                 right_only=right_only)  # fmt: skip
    spanning = call.n_ins + call.n_split_ins
    support, confidence, status = _family_vote(gt)
    primary = next(iter(support), "NA")
    return Insertion(
        chrom=call.locus.sequence_id,
        start=start,
        end=end,
        te_name=_te_name(gt, te_name),
        strand=call.te_strand,
        tsd=site.tsd or UNKNOWN_TSD,
        left_junction_reads=spanning + call.n_clip_right,
        right_junction_reads=spanning + call.n_clip_left,
        te_family_support=support,
        te_family_confidence=confidence,
        te_family_status=status,
        te_family_concordance=_te_family_concordance(primary, "NA"),
        status=gt.genotype,
        spanners=gt.ref_reads,
    )


def cohort_site_key(gt: Genotype, te_name: str) -> tuple[str, int, int, str, str]:
    """The ``cohort`` site key ``(chrom, start, end, strand, TE)`` of a site.

    The key ``cohort`` builds from the characTErized row (cohort.py site
    key); one sample with two rows on one key is a cohort error.
    """
    ins = _insertion(gt, te_name)
    return ins.chrom, ins.start, ins.end, ins.strand, ins.te_name


def _nonref_line(ins: Insertion, total: int, sample: str) -> str:
    # insertions.py:206-215, with T = alt_reads (see module docstring).
    return (
        f"{ins.te_name}\t{ins.tsd}\t{sample}\t{ins.chrom}\t"
        f"{ins.start}..{ins.end}\t{ins.strand}\t"
        f"T:{total}\t"
        f"R:{ins.right_junction_reads}\tL:{ins.left_junction_reads}\t"
        f"ST:{ins.left_support_reads + ins.right_support_reads}\t"
        f"SR:{ins.right_support_reads}\tSL:{ins.left_support_reads}\t"
        + "\t".join(_te_family_metadata_columns(ins))
    )


def _characterized_line(ins: Insertion, flankers: int, sample: str) -> str:
    # characterize.py:511-520; the family fields are the strings
    # _extract_family_metadata (:247-274) reads back from the nonref row.
    return (
        f"{sample}\t{ins.te_name}\t{ins.tsd}\t{ins.chrom}:{ins.start}..{ins.end}\t"
        f"{ins.strand}\t{_format_number(flankers)}\t{ins.spanners}\t{ins.status}\t"
        f"{_format_family_support(ins.te_family_support)}\t"
        f"{ins.te_family_confidence:.6f}\t{ins.te_family_status}\t"
        f"{_format_family_support(ins.te_supporting_family_support)}\t"
        f"{ins.te_supporting_family_confidence:.6f}\t"
        f"{ins.te_supporting_family_status}\t{ins.te_family_concordance}\t"
        f"{_format_family_support(ins.te_family_candidate_support)}\t"
        f"{ins.te_family_ambiguous_reads}\t{ins.te_family_resolution}"
    )


def export_rows(
    genotypes: Iterable[Genotype],
    sample: str,
    te_name: str,
    *,
    sequence_order: Sequence[str] | None = None,
) -> tuple[list[str], list[str]]:
    """Short-read table rows for the PASS sites (see the module docstring).

    Args:
        genotypes: Genotyped sites (``tables.read_genotypes``).
        sample: Sample name (the ``Exper``/``strain`` column).
        te_name: The run's ``--te-name``; the TE column only for a site
            with no family.
        sequence_order: Reference sequence names in FASTA order, to order
            the all_nonref rows as the short-read BAM stream does; by name
            when omitted.

    Returns:
        ``(all_nonref_insert lines, characTErized lines)``, without
        newlines or header.

    Raises:
        ValueError: If a site's sequence is missing from ``sequence_order``,
            a PASS call has ``MAX_VOTE_READS`` reads or more, or a PASS
            site is ``not_genotyped``.
    """
    passed = [gt for gt in genotypes if gt.site.call.passed]
    for gt in passed:
        if gt.genotype == NOT_GENOTYPED:
            raise ValueError(f"site {gt.site.site_id}: PASS but {NOT_GENOTYPED} "
                             f"(lr-place skips only filtered calls)")  # fmt: skip
    rows = [(gt, _insertion(gt, te_name)) for gt in passed]
    if sequence_order is None:
        rank = {name: name for name in {ins.chrom for _, ins in rows}}
    else:
        rank = {name: i for i, name in enumerate(sequence_order)}
        missing = sorted({ins.chrom for _, ins in rows} - rank.keys())
        if missing:
            raise ValueError(f"sequences not in sequence_order: {', '.join(missing)}")
    nonref = [
        _nonref_line(ins, gt.alt_reads, sample)
        for gt, ins in sorted(
            rows, key=lambda r: (rank[r[1].chrom], r[1].start, r[1].end)
        )
    ]
    characterized = [
        _characterized_line(ins, gt.alt_reads, sample)
        for gt, ins in sorted(rows, key=lambda r: (r[1].chrom, r[1].end, r[1].tsd))
    ]
    return nonref, characterized


def nonref_gff_lines(nonref_lines: Iterable[str], sample: str) -> list[str]:
    """Tier GFF lines of all_nonref rows, via the short-read ``_row_to_gff``."""
    out = []
    for line in nonref_lines:
        gff = _row_to_gff(line.split("\t"), sample)
        if gff is None:
            raise ValueError(f"not an all_nonref_insert row: {line!r}")
        out.append(gff)
    return out


def characterized_gff_lines(characterized_lines: Iterable[str]) -> list[str]:
    """GFF lines of characTErized rows, laid out as characterize.py:522-540."""
    out = []
    for line in characterized_lines:
        f = line.split("\t")
        if len(f) != 18:
            raise ValueError(f"not a characTErized row: {line!r}")
        (strain, te, tsd, chrom_pos, orient, flankers, spanners, status,
         fam, conf, fstatus, sfam, sconf, sstatus, concord, cand, amb,
         resolution) = f  # fmt: skip
        chrom, _, coor = chrom_pos.rpartition(":")
        start, _, pos = coor.partition("..")
        out.append(
            f"{chrom}\t{strain}\ttransposable_element_attribute\t"
            f"{start}\t{pos}\t{orient}\t.\t.\t"
            f"ID={chrom}.{pos}.spanners;avg_flankers={flankers};"
            f"spanners={spanners};type={status};TE={te};"
            f"TSD={tsd};TE_family_support={fam};"
            f"TE_family_confidence={conf};"
            f"TE_family_status={fstatus};"
            f"TE_supporting_family_support={sfam};"
            f"TE_supporting_family_confidence={sconf};"
            f"TE_supporting_family_status={sstatus};"
            f"TE_family_concordance={concord};"
            f"TE_family_candidate_support={cand};"
            f"TE_family_ambiguous_reads={amb};"
            f"TE_family_resolution={resolution}"
        )
    return out


def ref_absence_lines(
    rows: Iterable[RefAbsence], *, sequence_order: Sequence[str] | None = None
) -> list[str]:
    """Lines of the reference-absence report (see the module docstring).

    Args:
        rows: Absences from an ``lr-absence`` table, in any order.
        sequence_order: Reference sequence names in FASTA order; by name
            when omitted.

    Returns:
        One line per ``homozygous``/``heterozygous`` row, without newline
        or header (:data:`REF_ABSENCE_HEADER`).

    Raises:
        ValueError: If a kept row's sequence is missing from
            ``sequence_order``.
    """
    kept = [r for r in rows if r.genotype in REF_ABSENCE_CLASSES]
    if sequence_order is None:
        rank = {r.sequence_id: r.sequence_id for r in kept}
    else:
        rank = {name: i for i, name in enumerate(sequence_order)}
        missing = sorted({r.sequence_id for r in kept} - rank.keys())
        if missing:
            raise ValueError(f"sequences not in sequence_order: {', '.join(missing)}")
    kept.sort(key=lambda r: (rank[r.sequence_id], r.copy_start, r.copy_end,
                             r.copy_id))  # fmt: skip
    return [
        f"{r.copy_id}\t{r.family}\t{r.name}\t{r.sequence_id}\t"
        f"{r.copy_start + 1}..{r.copy_end}\t{r.strand}\t{r.genotype}\t"
        f"{r.allele_fraction:.4f}\t{r.alt_reads}\t{r.ref_reads}"
        for r in kept
    ]
