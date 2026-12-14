"""Long-read data model (milestones L2 to L5).

Rules from the long-read proposal ("Designing for multiple references"):
every position names its reference (:class:`Locus`); evidence is separated
from the alignment format (:class:`PlacementRecord` holds no pysam objects);
signatures keep read-side evidence (sequence, flanks, query coordinates).
Coordinates are 0-based half-open; an insertion at ``pos`` has
``start == end == pos``.

L2 types (:class:`PlacementRecord`, :class:`Signature`, :class:`Cluster`)
describe read evidence; L3 types (:class:`TeHit`, :class:`Call`, with
:class:`CallTier` and :class:`FilterReason`) describe TE annotation of that
evidence and the insertion calls made from it; the L4 type :class:`Site`
(with :class:`Placement`) is a call placed at an exact breakpoint with its
TSD; the L5 type :class:`Genotype` is a site with its alt/ref read counts,
allele fraction and genotype class. The L5b type :class:`RefAbsence` is an
annotated reference TE copy (or an unannotated deletion) missing from reads,
with its alt/ref read counts and class.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class ReadType(str, Enum):
    """Long-read technology, selecting the minimap2 preset."""

    ONT = "ont"
    ONT_HQ = "ont-hq"
    HIFI = "hifi"
    CLR = "clr"

    def __str__(self) -> str:
        """Return the value, so text output is the same on every Python."""
        return self.value

    def __format__(self, spec: str) -> str:
        """Format the value, so f-strings write it on every Python."""
        return format(self.value, spec)

    @property
    def minimap2_preset(self) -> str:
        """The minimap2 ``-x`` preset for this read type."""
        return {"ont": "map-ont", "ont-hq": "lr:hq", "hifi": "map-hifi",
                "clr": "map-pb"}[self.value]  # fmt: skip

    @property
    def default_cluster_window(self) -> int:
        """Breakpoint join distance; noisier reads shift breakpoints more."""
        return 50 if self in (ReadType.HIFI, ReadType.ONT_HQ) else 100

    @property
    def default_min_support(self) -> int:
        """Fewest supporting reads for a PASS call (noisier reads need more)."""
        return 2 if self in (ReadType.HIFI, ReadType.ONT_HQ) else 3

    @property
    def default_min_te_identity(self) -> float:
        """Lowest TE-hit identity used (provisional; see the L3 results note)."""
        return {"hifi": 0.85, "ont-hq": 0.80, "ont": 0.70, "clr": 0.70}[self.value]


class SignatureKind(str, Enum):
    """Kind of read evidence for an insertion.

    ``INS`` is a CIGAR insertion inside one alignment, ``SPLIT_INS`` an
    insertion implied by the read gap between consecutive alignments of one
    read, ``CLIP`` a long soft-clipped end (with its side).
    """

    INS = "INS"
    SPLIT_INS = "SPLIT_INS"
    CLIP = "CLIP"

    def __str__(self) -> str:
        """Return the value, so text output is the same on every Python."""
        return self.value

    def __format__(self, spec: str) -> str:
        """Format the value, so f-strings write it on every Python."""
        return format(self.value, spec)


class ClipSide(str, Enum):
    """Which end of an alignment a clip signature comes from."""

    LEFT = "left"  # clip before the aligned part (alignment start)
    RIGHT = "right"  # clip after the aligned part (alignment end)
    NONE = ""

    def __str__(self) -> str:
        """Return the value, so text output is the same on every Python."""
        return self.value

    def __format__(self, spec: str) -> str:
        """Format the value, so f-strings write it on every Python."""
        return format(self.value, spec)


@dataclass(frozen=True)
class Locus:
    """A 0-based half-open interval on one sequence of one reference.

    Attributes:
        reference_id: Identifier of the reference (genome) the position is on.
        sequence_id: Sequence (chromosome/contig) name within that reference.
        start: 0-based start, inclusive.
        end: 0-based end, exclusive; equals ``start`` for an insertion point.
        strand: ``"+"`` or ``"-"``.
    """

    reference_id: str
    sequence_id: str
    start: int
    end: int
    strand: str  # "+" or "-"

    def __post_init__(self) -> None:
        """Reject negative or inverted intervals and unknown strands."""
        if self.start < 0 or self.end < self.start:
            raise ValueError(f"bad locus: start={self.start} end={self.end}")
        if self.strand not in ("+", "-"):
            raise ValueError(f"bad locus strand {self.strand!r}")

    @property
    def key(self) -> tuple[str, str]:
        """Grouping key: never the sequence name alone."""
        return (self.reference_id, self.sequence_id)


@dataclass(frozen=True)
class Reference:
    """A reference genome: its identifier, FASTA path and optional index.

    Attributes:
        id: Identifier used as ``Locus.reference_id``.
        fasta: Path to the reference FASTA.
        index: Path to an aligner index (e.g. minimap2 ``.mmi``), if any.
    """

    id: str
    fasta: str
    index: str | None = None


@dataclass(frozen=True)
class PlacementRecord:
    """One primary or supplementary alignment, format-independent.

    ``query_start``/``query_end`` are in read orientation and count hard
    clips. ``insertions`` holds ``(reference_pos, stored_qstart, stored_qend)``
    for CIGAR insertions, with query offsets into ``sequence``.

    ``sequence`` is the stored query sequence exactly as in the BAM:
    reference-forward, soft-clipped bases included, hard-clipped bases
    absent. It is ``None`` only when the BAM has no SEQ (``*``), never just
    because of hard clips. ``left_clip``/``right_clip`` are soft-clip
    lengths at the stored left/right ends; ``left_hard_clip``/
    ``right_hard_clip`` say how many read bases are missing from
    ``sequence`` at each stored end. ``sequence`` is the full read only
    when both hard clips are 0.
    """

    read_id: str
    read_length: int
    query_start: int
    query_end: int
    locus: Locus
    is_supplementary: bool
    mapq: int
    insertions: tuple[tuple[int, int, int], ...]
    left_clip: int
    right_clip: int
    sequence: str | None
    has_supplementary: bool
    left_hard_clip: int = 0
    right_hard_clip: int = 0


@dataclass(frozen=True)
class Signature:
    """One piece of read evidence for an insertion at ``locus``.

    ``sequence``, ``left_flank`` and ``right_flank`` are in
    reference-forward orientation; ``query_start``/``query_end`` are in
    read orientation. ``clip_side`` is ``ClipSide.NONE`` unless ``kind`` is
    ``SignatureKind.CLIP``.
    """

    signature_id: str
    kind: SignatureKind
    locus: Locus
    insert_length: int
    clip_side: ClipSide
    read_id: str
    query_start: int
    query_end: int
    mapq: int
    sequence: str
    left_flank: str
    right_flank: str


@dataclass(frozen=True)
class Cluster:
    """Signatures joined into one candidate insertion site.

    Counts are per signature kind (and clip side); ``n_reads`` counts
    distinct reads. ``signature_ids`` links back to the member signatures.
    """

    cluster_id: str
    locus: Locus
    n_reads: int
    n_ins: int
    n_split_ins: int
    n_clip_left: int
    n_clip_right: int
    insert_lengths: tuple[int, ...]
    signature_ids: tuple[str, ...]


class CallTier(str, Enum):
    """How a call is supported.

    ``SPANNING`` calls have at least one read that spans the insertion
    (``INS`` or ``SPLIT_INS``); ``CLIP_ONLY`` calls rest on clips alone.
    """

    SPANNING = "spanning"
    CLIP_ONLY = "clip_only"

    def __str__(self) -> str:
        """Return the value, so text output is the same on every Python."""
        return self.value

    def __format__(self, spec: str) -> str:
        """Format the value, so f-strings write it on every Python."""
        return format(self.value, spec)


class FilterReason(str, Enum):
    """A check a call failed. Member order is the order reasons are written."""

    NO_TE_HIT = "no_te_hit"
    FEW_TE_READS = "few_te_reads"
    FAMILY_DISCORDANT = "family_discordant"
    LOW_SUPPORT = "low_support"
    LOW_TE_FRACTION = "low_te_fraction"
    DUPLICATE = "duplicate"  # set at placement (lr-sites), never by lr-call
    # Set by lr-place --ref-te-annotation before dedup (a flagged site is
    # not PASS, so never also DUPLICATE), never by lr-call: a clip-only
    # call inside or at the boundary of a same-family reference copy
    # (place.py rule 19).
    REF_TE_BOUNDARY = "ref_te_boundary"
    # Set by lr-call after every other filter, only on calls with no other
    # filter (so always alone): a call whose reads are claimed by stronger
    # calls on another sequence or beyond --shared-read-window (call.py
    # rule 10, L8). Such calls are never placed, so lr-place adds nothing.
    SHARED_READS = "shared_reads"

    def __str__(self) -> str:
        """Return the value, so text output is the same on every Python."""
        return self.value

    def __format__(self, spec: str) -> str:
        """Format the value, so f-strings write it on every Python."""
        return format(self.value, spec)


NO_HIT = "."


@dataclass(frozen=True)
class TeHit:
    """One alignment of a signature's sequence to the TE library.

    A signature with no alignment gets one row with ``family == NO_HIT``,
    ``te_strand == "."`` and zero coordinates, so "looked, nothing found"
    differs from "not looked". ``te_strand`` is the TE's orientation on the
    reference-forward signature sequence. ``query_*`` are on that sequence;
    ``query_length`` is its length. ``identity`` is PAF matches / block length.
    """

    signature_id: str
    read_id: str
    family: str
    te_strand: str
    te_start: int
    te_end: int
    te_length: int
    query_start: int
    query_end: int
    query_length: int
    identity: float

    def __post_init__(self) -> None:
        """Reject a strand that does not fit the hit, or inverted spans."""
        allowed = (".",) if self.family == NO_HIT else ("+", "-")
        if self.te_strand not in allowed:
            raise ValueError(
                f"bad te_strand {self.te_strand!r} for family {self.family!r}"
            )
        if not 0 <= self.query_start <= self.query_end <= self.query_length:
            raise ValueError(f"bad query span {self.query_start}-{self.query_end} "
                             f"of {self.query_length}")  # fmt: skip
        if not 0 <= self.te_start <= self.te_end <= self.te_length:
            raise ValueError(
                f"bad TE span {self.te_start}-{self.te_end} of {self.te_length}"
            )

    @property
    def aligned(self) -> int:
        """Query bases covered by this hit."""
        return self.query_end - self.query_start


@dataclass(frozen=True)
class Call:
    """A TE insertion call made from one or more same-family clusters.

    ``locus`` is the insertion point (``start == end``; strand ``"+"``, as
    for clusters); the TE orientation is ``te_strand`` (``"."`` when no
    family). ``filters`` is empty for a PASS call, else the failed checks in
    :class:`FilterReason` order.
    """

    call_id: str
    locus: Locus
    tier: CallTier
    filters: tuple[FilterReason, ...]
    family: str
    te_strand: str
    family_fraction: float
    strand_fraction: float
    te_read_fraction: float
    n_reads: int
    n_ins: int
    n_split_ins: int
    n_clip_left: int
    n_clip_right: int
    median_insert_length: int
    median_te_coverage: float
    median_identity: float
    nested: bool
    cluster_ids: tuple[str, ...]

    def __post_init__(self) -> None:
        """Reject a locus that is not an insertion point."""
        if self.locus.start != self.locus.end:
            raise ValueError(f"call locus must be an insertion point: {self.locus}")

    @property
    def passed(self) -> bool:
        """True when no filter failed."""
        return not self.filters


class Placement(str, Enum):
    """How a site's breakpoint was found.

    ``CONSENSUS`` from a multi-read consensus, ``SINGLE_READ`` from one read,
    ``ONE_SIDED`` from one junction only; ``UNPLACED`` keeps the call's
    position. ``SKIPPED`` marks a call lr-call filtered: it is not placed
    (no consensus) and keeps the call's position.
    """

    CONSENSUS = "consensus"
    SINGLE_READ = "single_read"
    UNPLACED = "unplaced"
    ONE_SIDED = "one_sided"
    SKIPPED = "skipped"

    def __str__(self) -> str:
        """Return the value, so text output is the same on every Python."""
        return self.value

    def __format__(self, spec: str) -> str:
        """Format the value, so f-strings write it on every Python."""
        return format(self.value, spec)


_DNA = frozenset("ACGTN")
#: Filters lr-place sets (never lr-call); see :class:`Site`.
_PLACE_FILTERS = frozenset((FilterReason.DUPLICATE, FilterReason.REF_TE_BOUNDARY))


@dataclass(frozen=True)
class Site:
    """A placed TE insertion: an L3 call refined by its consensus.

    ``breakpoint`` is the 0-based insertion point (TSD =
    reference[breakpoint - len(tsd) : breakpoint]); for an unplaced or
    skipped site it is the call's position, and for a one-sided site placed from its right
    junction only it is the start of the right flank (the TSD start, not
    the insertion point). ``families`` is the ordered list of TE families in
    the insert (one item unless nested). ``split_from`` names the original
    call when a composite insert was split, else "". ``te_sequence`` is the
    consensus TE sequence (written to FASTA, not to the table).

    lr-place skips exactly the calls lr-call filtered, so a skipped site's
    call must carry at least one lr-call filter (lr-place's ``duplicate`` /
    ``ref_te_boundary`` alone do not count). The converse is not enforced:
    placed sites can carry lr-place's filters, and pre-L7 tables placed
    filtered calls.
    """

    site_id: str
    call: Call
    breakpoint: int
    tsd: str
    placement: Placement
    consensus_length: int
    insert_length: int
    families: tuple[str, ...]
    split_from: str
    te_sequence: str

    def __post_init__(self) -> None:
        """Reject negative positions or lengths, non-ACGTN bases, bad families.

        Also a skipped site whose call passed lr-call (see the class).
        """
        if self.placement == Placement.SKIPPED and not (
            set(self.call.filters) - _PLACE_FILTERS
        ):
            raise ValueError(
                f"site {self.site_id}: placement skipped but call "
                f"{self.call.call_id} passed lr-call (filters "
                f"{','.join(map(str, self.call.filters)) or 'PASS'}); only "
                "calls lr-call filtered are skipped")  # fmt: skip
        if self.breakpoint < 0:
            raise ValueError(f"site {self.site_id}: negative breakpoint "
                             f"{self.breakpoint}")  # fmt: skip
        if self.consensus_length < 0 or self.insert_length < 0:
            raise ValueError(
                f"site {self.site_id}: negative length (consensus "
                f"{self.consensus_length}, insert {self.insert_length})"
            )
        for name in ("tsd", "te_sequence"):
            bad = set(getattr(self, name)) - _DNA
            if bad:
                raise ValueError(f"site {self.site_id}: {name} has non-ACGTN "
                                 f"bases {sorted(bad)}")  # fmt: skip
        for family in self.families:
            if not family or "," in family:
                raise ValueError(f"site {self.site_id}: family must be "
                                 f"non-empty and comma-free: {family!r}")  # fmt: skip


NOT_GENOTYPED = "not_genotyped"
"""Class of a site lr-place skipped (its call failed lr-call): never genotyped."""

GENOTYPES = ("homozygous", "heterozygous", "somatic_insertion", "other",
             NOT_GENOTYPED)  # fmt: skip
"""Genotype classes: :func:`~RelocaTE3.longread.genotype.classify`'s four in
tie-break order (``other`` covers absent and low depth), then
:data:`NOT_GENOTYPED`."""


@dataclass(frozen=True)
class Genotype:
    """A site's genotype: read counts, allele fraction and class.

    ``alt_reads`` are the call's reads, ``ref_reads`` reads crossing the
    empty site. ``allele_fraction`` = alt / (alt + ref) with the 95% Wilson
    interval ``[af_low, af_high]``; all three are 0.0 when depth is 0.
    ``genotype`` is one of :data:`GENOTYPES`; ``genotype_lr`` is the
    natural-log likelihood margin of the class over the runner-up.

    A site lr-place skipped (:attr:`Placement.SKIPPED`) is not genotyped:
    its class is :data:`NOT_GENOTYPED` and every count, fraction and the
    margin are 0 (no NA in the table; the class says the zeros mean "not
    measured"). The two go together: a skipped site must be
    ``not_genotyped`` and a ``not_genotyped`` row must be a skipped site.
    """

    site: Site
    alt_reads: int
    ref_reads: int
    allele_fraction: float
    af_low: float
    af_high: float
    genotype: str
    genotype_lr: float

    def __post_init__(self) -> None:
        """Reject negative counts, unordered fractions, unknown classes."""
        sid = self.site.site_id
        if self.alt_reads < 0 or self.ref_reads < 0:
            raise ValueError(f"genotype {sid}: negative read count (alt "
                             f"{self.alt_reads}, ref {self.ref_reads})")  # fmt: skip
        if not (0.0 <= self.af_low <= self.allele_fraction <= self.af_high <= 1.0):
            raise ValueError(
                f"genotype {sid}: need 0 <= af_low <= allele_fraction <= "
                f"af_high <= 1, got {self.af_low}, {self.allele_fraction}, "
                f"{self.af_high}"
            )
        if self.genotype not in GENOTYPES:
            raise ValueError(f"genotype {sid}: class {self.genotype!r} not in "
                             f"{GENOTYPES}")  # fmt: skip
        if not self.genotype_lr >= 0.0:  # also rejects NaN
            raise ValueError(f"genotype {sid}: negative genotype_lr "
                             f"{self.genotype_lr}")  # fmt: skip
        skipped = self.site.placement == Placement.SKIPPED
        if skipped != (self.genotype == NOT_GENOTYPED):
            raise ValueError(f"genotype {sid}: placement {self.site.placement} "
                             f"with class {self.genotype!r} (a skipped site is "
                             f"{NOT_GENOTYPED!r}, and only a skipped site)")  # fmt: skip
        if self.genotype == NOT_GENOTYPED and (
            self.alt_reads or self.ref_reads or self.af_high or self.genotype_lr
        ):
            raise ValueError(f"genotype {sid}: a {NOT_GENOTYPED!r} row has 0 "
                             f"counts, fractions and genotype_lr")  # fmt: skip


# Classes of a RefAbsence: genotype.classify's order (somatic_insertion
# renamed somatic_loss), then unannotated_deletion for unmatched clusters.
ABSENCE_GENOTYPES = (
    "homozygous", "heterozygous", "somatic_loss", "other",
    "unannotated_deletion",
)  # fmt: skip
UNANNOTATED = "unannotated_deletion"
NO_COPY = "."


@dataclass(frozen=True)
class RefAbsence:
    """A reference TE copy missing from the reads, or an unmatched deletion.

    ``alt_reads_raw`` are the deletion cluster's reads; ``alt_reads`` those
    of them long enough to have been ref reads (read length incl. clips at
    least the copy plus the flank on each side, see
    :func:`RelocaTE3.longread.absence.genotype_absences`); ``ref_reads``
    are reads aligned continuously across the copy and its flanks.
    ``allele_fraction`` = alt / (alt + ref) with the 95% Wilson interval
    ``[af_low, af_high]``. Known limit: eligibility uses read length only,
    while a ref read must also sit in the few positions that span the copy,
    so for a copy near read length a heterozygous AF runs high (modelled at
    30x: expected het AF about 0.62 at 6 kb, 0.68-0.77 at 10-10.4 kb; het
    called homozygous about 2% at 6 kb, 12-28% at 10.4 kb). ``genotype`` is
    one of :data:`ABSENCE_GENOTYPES` and ``genotype_lr`` its natural-log
    margin over the runner-up. A deletion cluster that matches no annotated
    copy has ``genotype`` ``unannotated_deletion``, the copy fields
    ``copy_id``, ``family``, ``name`` and ``strand`` set to ``.`` and
    ``copy_start``/``copy_end`` set to 0, and ``genotype_lr`` 0.0. Since L7
    lr-absence does not genotype such a row (never exported): its
    ``alt_reads``, ``ref_reads``, AF and interval are 0 (the class says the
    zeros mean "not measured"), its reads in ``alt_reads_raw``. Tables
    written before L7 have measured values there; both are accepted.

    Attributes:
        copy_id: Annotated copy id, or ``.``.
        family: Copy family, or ``.``.
        name: Copy repeat name, or ``.``.
        sequence_id: Reference sequence of the copy and the deletion.
        copy_start: 0-based copy start, or 0.
        copy_end: 0-based exclusive copy end, or 0.
        strand: Copy strand (``+``, ``-``, ``.``), or ``.``.
        del_start: Deletion cluster span start (lower median of starts).
        del_end: Deletion cluster span end (lower median of ends).
        alt_reads: Distinct reads supporting the deletion, long enough to
            have been ref reads (used for the AF and class).
        alt_reads_raw: All distinct reads supporting the deletion.
        ref_reads: Distinct reads crossing the copy intact.
        allele_fraction: alt / (alt + ref), 0.0 at depth 0.
        af_low: Wilson interval low bound.
        af_high: Wilson interval high bound.
        genotype: Class, one of :data:`ABSENCE_GENOTYPES`.
        genotype_lr: Likelihood margin of the class (>= 0).
        n_cigar: Raw alt reads with CIGAR deletion evidence.
        n_split: Raw alt reads with split-read evidence only
            (``n_cigar + n_split == alt_reads_raw``).
    """

    copy_id: str
    family: str
    name: str
    sequence_id: str
    copy_start: int
    copy_end: int
    strand: str
    del_start: int
    del_end: int
    alt_reads: int
    alt_reads_raw: int
    ref_reads: int
    allele_fraction: float
    af_low: float
    af_high: float
    genotype: str
    genotype_lr: float
    n_cigar: int
    n_split: int

    def __post_init__(self) -> None:
        """Reject inconsistent copy fields, intervals, counts and fractions.

        Raises:
            ValueError: On an unknown class; copy fields that are not all
                ``.``/0 for ``unannotated_deletion`` or that are ``.`` /
                empty for a matched copy; an empty deletion interval;
                negative counts; ``alt_reads > alt_reads_raw`` or
                ``n_cigar + n_split != alt_reads_raw``; unordered fractions; a negative margin.
        """
        what = f"absence {self.copy_id} at {self.sequence_id}:{self.del_start}"
        if self.genotype not in ABSENCE_GENOTYPES:
            raise ValueError(f"{what}: genotype {self.genotype!r} not in "
                             f"{ABSENCE_GENOTYPES}")  # fmt: skip
        if self.genotype == UNANNOTATED:
            fields = (self.copy_id, self.family, self.name, self.strand,
                      self.copy_start, self.copy_end)  # fmt: skip
            if fields != (NO_COPY, NO_COPY, NO_COPY, NO_COPY, 0, 0):
                raise ValueError(f"{what}: an unannotated deletion needs copy "
                                 f"fields . and 0, got {fields}")  # fmt: skip
        else:
            if NO_COPY in (self.copy_id, self.family, self.name) or not all(
                (self.copy_id, self.family, self.name)
            ):
                raise ValueError(f"{what}: a matched copy needs copy_id, family "
                                 "and name (not '.' or empty)")  # fmt: skip
            if not 0 <= self.copy_start < self.copy_end:
                raise ValueError(f"{what}: bad copy interval "
                                 f"[{self.copy_start}, {self.copy_end})")  # fmt: skip
            if self.strand not in ("+", "-", "."):
                raise ValueError(f"{what}: copy strand {self.strand!r} not in '+-.'")
        if not 0 <= self.del_start < self.del_end:
            raise ValueError(f"{what}: bad deletion interval "
                             f"[{self.del_start}, {self.del_end})")  # fmt: skip
        if min(self.alt_reads, self.ref_reads, self.n_cigar, self.n_split) < 0:
            raise ValueError(f"{what}: negative read count")
        if self.alt_reads > self.alt_reads_raw:
            raise ValueError(f"{what}: alt_reads {self.alt_reads} exceeds "
                             f"alt_reads_raw {self.alt_reads_raw}")  # fmt: skip
        if self.n_cigar + self.n_split != self.alt_reads_raw:
            raise ValueError(f"{what}: n_cigar + n_split ({self.n_cigar} + "
                             f"{self.n_split}) != alt_reads_raw "
                             f"{self.alt_reads_raw}")  # fmt: skip
        if not (0.0 <= self.af_low <= self.allele_fraction <= self.af_high <= 1.0):
            raise ValueError(
                f"{what}: need 0 <= af_low <= allele_fraction <= af_high <= 1, "
                f"got {self.af_low}, {self.allele_fraction}, {self.af_high}"
            )
        if not self.genotype_lr >= 0.0:  # also rejects NaN
            raise ValueError(f"{what}: negative genotype_lr {self.genotype_lr}")
