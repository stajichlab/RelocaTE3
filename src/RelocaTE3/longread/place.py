"""Long-read placement: exact breakpoints and TSDs from a consensus (L4).

Rules (measured on the small Chr3 panel, 20x, 196 matched calls per
platform; plans/2026-11-26-long-read-l4-plan.md):

1. Segments (:func:`spanning_segments`): for every ``INS``/``SPLIT_INS``
   signature with at least ``flank`` bases of read flank on both sides, the
   segment is ``left_flank[-flank:] + sequence + right_flank[:flank]``
   (reference-forward). One segment per read: its longest insert (ties: the
   smallest ``signature_id``). The first ``max_reads`` reads by ``read_id``
   are kept, in ``read_id`` order. ``CLIP`` signatures never give segments.
2. Consensus of the segments (one segment is used as is).
3. Junction pieces (:func:`junction_pieces`): the first and last
   ``flank + JUNCTION_INSERT`` bases of the consensus, each a flank plus
   100 bp of insert, aligned to the genome.
4. Junction choice (:func:`pick_junction`): ``+`` strand hits on the call's
   sequence whose junction end lies within ``WINDOW`` bp (inclusive) of the
   call position: ``t_end`` for the left piece, ``t_start`` for the right.
   Left: smallest ``q_start``, then largest ``q_end``; right: largest
   ``q_end``, then smallest ``q_start`` (remaining ties: first given).
5. Geometry (:func:`breakpoint_and_tsd`): the breakpoint is the left hit's
   ``t_end``; the right side starts at the right hit's ``t_start``.
   Alignments overshoot into the TE when its end bases match the flanking
   reference, so both are trimmed to the TE span in the consensus
   (:func:`te_span`, from TE-library hits of the consensus): if the left
   hit's ``q_end`` is past the TE start, the breakpoint moves back by the
   overshoot; if the right hit's start in consensus coordinates
   (``cons_len - q_len + q_start``) is before the TE end, the right start
   moves forward by the shortfall. Without a TE span nothing is trimmed.
   TSD = reference[right_start:breakpoint], upper-cased, "" when
   ``right_start >= breakpoint``. Trimming lifts exact breakpoints from 72 %
   to 97 % and exact TSDs from 49 % to 94 % on the panel.

Run (:func:`place_calls`):

6. A call's signatures are the union of its clusters' ``signature_ids``.
   ``CLIP_ONLY`` calls are ``UNPLACED`` (clip placement comes later). Other
   calls: two or more segments give a ``CONSENSUS``, one a ``SINGLE_READ``
   (the segment itself), none ``UNPLACED``.
7. One minimap2 run aligns every junction piece (``<call_id>|L``,
   ``<call_id>|R``) to the genome with :data:`JUNCTION_MINIMAP2_ARGS`; one
   run aligns every consensus (named by ``call_id``) to the TE library with
   the L3 flags (:func:`annotate.te_minimap2_command`).
8. A call whose left or right piece has no qualifying hit (rule 4) is
   ``UNPLACED`` like a call without segments: the call position, empty TSD
   and TE sequence, zero lengths. It is also counted as
   ``junction_unaligned``.
9. Placed sites: ``insert_length = max(0, cons_len - 2 * FLANK)``;
   ``te_sequence`` is the consensus over the TE span ("" without one);
   ``families`` are the TE-hit families in query order with consecutive
   repeats merged (:func:`families_in_order`). Unplaced sites carry the
   call family (none for ``NO_HIT``).
10. Sites are ordered by ``(reference_id, sequence_id, breakpoint,
    call_id)``; ``site_id`` is ``{reference_id}:{sequence_id}:{breakpoint}``
    with ``.1``, ``.2`` ... on repeats in that order. ``split_from`` is "".
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

import pysam

from RelocaTE3.longread.annotate import _tail, parse_paf_line, te_minimap2_command
from RelocaTE3.longread.consensus import consensus
from RelocaTE3.longread.model import (
    NO_HIT, Call, CallTier, Cluster, Placement, Signature, SignatureKind, Site,
    TeHit,
)  # fmt: skip

FLANK = 200  # equals SignatureParams().flank
JUNCTION_INSERT = 100
MAX_READS = 20
WINDOW = 1000  # a junction must align within this of the call position
REF_PAD = 500  # extra reference fetched beyond WINDOW for TSDs
JUNCTION_MINIMAP2_ARGS = ("-c", "-x", "map-ont", "--secondary=no")

_SPANNING = (SignatureKind.INS, SignatureKind.SPLIT_INS)


def spanning_segments(
    sigs: Iterable[Signature], flank: int = FLANK, max_reads: int = MAX_READS
) -> list[str]:
    """Build read segments (flank + insert + flank) for a consensus.

    Args:
        sigs: Signatures of one call, in any order.
        flank: Flank bases required, and kept, on each side.
        max_reads: Most reads used.

    Returns:
        One segment per read, for the first ``max_reads`` reads by
        ``read_id``, in ``read_id`` order (rule 1).
    """
    best: dict[str, Signature] = {}
    for s in sigs:
        if s.kind not in _SPANNING:
            continue
        if len(s.left_flank) < flank or len(s.right_flank) < flank:
            continue
        cur = best.get(s.read_id)
        if cur is None or (-s.insert_length, s.signature_id) < (
            -cur.insert_length,
            cur.signature_id,
        ):
            best[s.read_id] = s
    out = []
    for read_id in sorted(best)[:max_reads]:
        s = best[read_id]
        left = s.left_flank[len(s.left_flank) - flank :]
        out.append(left + s.sequence + s.right_flank[:flank])
    return out


def junction_pieces(
    cons: str, flank: int = FLANK, j: int = JUNCTION_INSERT
) -> tuple[str, str]:
    """Split off the two junction pieces of a consensus.

    Args:
        cons: Consensus ``flank + insert + flank``.
        flank: Flank length.
        j: Insert bases kept in each piece.

    Returns:
        ``(cons[:flank + j], cons[-(flank + j):])``; they overlap when the
        consensus is shorter than ``2 * (flank + j)``.
    """
    n = flank + j
    return cons[:n], cons[-n:]


@dataclass(frozen=True)
class JunctionHit:
    """One PAF alignment of a junction piece to the genome.

    Attributes:
        seq_id: Target (genome sequence) name.
        q_start: Aligned start on the piece.
        q_end: Aligned end on the piece.
        q_len: Piece length.
        t_start: Aligned start on the genome sequence.
        t_end: Aligned end on the genome sequence.
        strand: ``"+"`` or ``"-"``.
    """

    seq_id: str
    q_start: int
    q_end: int
    q_len: int
    t_start: int
    t_end: int
    strand: str


def te_span(hits: Sequence[TeHit]) -> tuple[int, int] | None:
    """TE span of a consensus.

    Args:
        hits: TE-library hits of one consensus (``NO_HIT`` rows allowed).

    Returns:
        ``(min query_start, max query_end)`` over real hits, or None.
    """
    real = [h for h in hits if h.family != NO_HIT]
    if not real:
        return None
    return min(h.query_start for h in real), max(h.query_end for h in real)


def breakpoint_and_tsd(
    left: JunctionHit,
    right: JunctionHit,
    cons_len: int,
    te: tuple[int, int] | None,
    ref: str,
    ref_offset: int,
) -> tuple[int, str]:
    """Breakpoint and TSD from the two junction alignments (rule 5).

    Args:
        left: Chosen hit of the left piece.
        right: Chosen hit of the right piece.
        cons_len: Consensus length.
        te: TE span in the consensus (:func:`te_span`), or None.
        ref: Reference sequence of the call's sequence from ``ref_offset``
            (``ref[i]`` is position ``ref_offset + i``).
        ref_offset: Reference position of ``ref[0]``.

    Returns:
        ``(breakpoint, tsd)``; ``tsd`` upper-cased.

    Raises:
        ValueError: If a non-empty TSD reaches outside ``ref``.
    """
    bp = left.t_end
    right_start = right.t_start
    if te is not None:
        tqs, tqe = te
        if left.q_end > tqs:
            bp -= left.q_end - tqs
        rq0 = cons_len - right.q_len + right.q_start
        if rq0 < tqe:
            right_start += tqe - rq0
    if right_start >= bp:
        return bp, ""
    lo, hi = right_start - ref_offset, bp - ref_offset
    if lo < 0 or hi > len(ref):
        raise ValueError(
            f"TSD {right_start}-{bp} is outside the reference window "
            f"{ref_offset}-{ref_offset + len(ref)}"
        )
    return bp, ref[lo:hi].upper()


def pick_junction(
    hits: Sequence[JunctionHit], seq_id: str, position: int, side: str
) -> JunctionHit | None:
    """Choose the alignment of one junction piece (rule 4).

    Args:
        hits: Alignments of the piece, in a deterministic order.
        seq_id: Sequence of the call.
        position: Call position.
        side: ``"left"`` or ``"right"``.

    Returns:
        The chosen hit, or None when no hit qualifies.

    Raises:
        ValueError: If ``side`` is not ``"left"`` or ``"right"``.
    """
    if side not in ("left", "right"):
        raise ValueError(f"side must be 'left' or 'right', got {side!r}")
    left = side == "left"
    ok = [
        h for h in hits
        if h.strand == "+" and h.seq_id == seq_id
        and abs((h.t_end if left else h.t_start) - position) <= WINDOW
    ]  # fmt: skip
    if not ok:
        return None
    if left:
        return min(ok, key=lambda h: (h.q_start, -h.q_end))
    return min(ok, key=lambda h: (-h.q_end, h.q_start))


def families_in_order(hits: Sequence[TeHit]) -> tuple[str, ...]:
    """TE families along a consensus, consecutive repeats merged.

    Args:
        hits: TE-library hits of one consensus (``NO_HIT`` rows allowed).

    Returns:
        Families of real hits ordered by ``(query_start, query_end)``,
        with runs of one family given once.
    """
    real = sorted((h for h in hits if h.family != NO_HIT),
                  key=lambda h: (h.query_start, h.query_end, h.family))  # fmt: skip
    out: list[str] = []
    for h in real:
        if not out or out[-1] != h.family:
            out.append(h.family)
    return tuple(out)


def _run_minimap2(cmd: list[str], out: Path, err: Path) -> None:
    with out.open("wb") as fh, err.open("wb") as errfh:
        rc = subprocess.run(cmd, stdout=fh, stderr=errfh).returncode
    if rc != 0:
        raise RuntimeError(
            f"minimap2 failed (exit {rc}): {' '.join(cmd)}\n{_tail(err)}"
        )


def _junction_hits(paf: Path) -> dict[str, list[JunctionHit]]:
    by_name: dict[str, list[JunctionHit]] = {}
    with paf.open() as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                raise ValueError(f"malformed PAF line ({len(f)} fields): {line!r}")
            hit = JunctionHit(f[5], int(f[2]), int(f[3]), int(f[1]), int(f[7]),
                              int(f[8]), f[4])  # fmt: skip
            by_name.setdefault(f[0], []).append(hit)
    for hits in by_name.values():
        hits.sort(key=lambda h: (h.seq_id, h.t_start, h.t_end, h.q_start, h.q_end,
                                 h.strand))  # fmt: skip
    return by_name


def _unplaced(call: Call) -> Site:
    families = (call.family,) if call.family != NO_HIT else ()
    return Site(site_id="", call=call, breakpoint=call.locus.start, tsd="",
                placement=Placement.UNPLACED, consensus_length=0, insert_length=0,
                families=families, split_from="", te_sequence="")  # fmt: skip


def place_calls(
    calls: Iterable[Call],
    clusters: Mapping[str, Cluster],
    signatures: Mapping[str, Signature],
    genome: Path,
    te_library: Path,
    *,
    engine: str,
    threads: int,
    workdir: Path,
    stats: dict[str, int] | None = None,
) -> list[Site]:
    """Place every call at an exact breakpoint with its TSD (rules 6-10).

    Temporary files live in a hidden directory under ``workdir`` that is
    removed on success and on failure. minimap2 runs only when at least one
    call has a consensus.

    Args:
        calls: Calls from ``call_clusters``, in any order.
        clusters: Every cluster named by a call, by ``cluster_id``.
        signatures: Every signature named by those clusters, by
            ``signature_id``.
        genome: Genome FASTA (indexed, or indexable by pysam).
        te_library: TE library FASTA.
        engine: Resolved consensus engine (``"abpoa"`` or ``"spoa"``).
        threads: minimap2 threads; at least 1.
        workdir: Existing directory for the temporary files.
        stats: If given, filled with ``calls``, ``consensus``,
            ``single_read``, ``unplaced`` (these three sum to ``calls``) and
            ``junction_unaligned`` (unplaced because a junction piece had no
            qualifying hit).

    Returns:
        One site per call, ordered by rule 10.

    Raises:
        FileNotFoundError: If ``genome`` or ``te_library`` is not a file or
            ``workdir`` is not a directory.
        ValueError: If a call names a missing cluster or a cluster a missing
            signature, a ``call_id`` contains whitespace, or ``threads`` is
            below 1.
        RuntimeError: If minimap2 is not on PATH (checked only when needed)
            or exits non-zero (the message names the command and holds the
            last lines of its stderr).
    """
    genome, te_library, workdir = Path(genome), Path(te_library), Path(workdir)
    for path in (genome, te_library):
        if not path.is_file():
            raise FileNotFoundError(f"file not found: {path}")
    if not workdir.is_dir():
        raise FileNotFoundError(f"workdir is not a directory: {workdir}")
    if threads < 1:
        raise ValueError(f"threads must be at least 1, got {threads}")

    calls = sorted(calls, key=lambda c: c.call_id)
    kinds: dict[str, Placement] = {}
    cons: dict[str, str] = {}
    for call in calls:
        if not call.call_id or any(ch.isspace() for ch in call.call_id):
            raise ValueError(
                f"call_id {call.call_id!r} is empty or contains whitespace"
            )
        sig_ids: list[str] = []
        for cid in call.cluster_ids:
            if cid not in clusters:
                raise ValueError(f"call {call.call_id!r}: cluster {cid!r} missing")
            sig_ids.extend(clusters[cid].signature_ids)
        sigs = []
        for sid in dict.fromkeys(sig_ids):
            if sid not in signatures:
                raise ValueError(f"call {call.call_id!r}: signature {sid!r} missing")
            sigs.append(signatures[sid])
        if call.tier is CallTier.CLIP_ONLY:
            continue
        segs = spanning_segments(sigs)
        if len(segs) >= 2:
            kinds[call.call_id] = Placement.CONSENSUS
            cons[call.call_id] = consensus(segs, engine)
        elif segs:
            kinds[call.call_id] = Placement.SINGLE_READ
            cons[call.call_id] = consensus(segs, engine)

    junctions: dict[str, list[JunctionHit]] = {}
    te_hits: dict[str, list[TeHit]] = {}
    if cons:
        if shutil.which("minimap2") is None:
            raise RuntimeError("minimap2 not found on PATH")
        with tempfile.TemporaryDirectory(dir=workdir, prefix=".lr-place.") as tmp:
            tmpdir = Path(tmp)
            jfa, cfa = tmpdir / "junctions.fa", tmpdir / "consensus.fa"
            with jfa.open("w") as jfh, cfa.open("w") as cfh:
                for cid, seq in cons.items():
                    left, right = junction_pieces(seq)
                    jfh.write(f">{cid}|L\n{left}\n>{cid}|R\n{right}\n")
                    cfh.write(f">{cid}\n{seq}\n")
            err = tmpdir / "minimap2.err"
            jpaf = tmpdir / "junctions.paf"
            _run_minimap2(["minimap2", *JUNCTION_MINIMAP2_ARGS, "-t", str(threads),
                           str(genome), str(jfa)], jpaf, err)  # fmt: skip
            junctions = _junction_hits(jpaf)
            tpaf = tmpdir / "te.paf"
            _run_minimap2(te_minimap2_command(te_library, cfa, threads), tpaf, err)
            read_of = {cid: cid for cid in cons}
            with tpaf.open() as fh:
                for line in fh:
                    if line.strip():
                        hit = parse_paf_line(line, read_of)
                        if hit is not None:
                            te_hits.setdefault(hit.signature_id, []).append(hit)

    counts = {"calls": len(calls), "consensus": 0, "single_read": 0, "unplaced": 0,
              "junction_unaligned": 0}  # fmt: skip
    sites: list[Site] = []
    fasta = pysam.FastaFile(str(genome)) if cons else None
    try:
        for call in calls:
            site = _unplaced(call)
            seq = cons.get(call.call_id)
            if seq is not None:
                pos, chrom = call.locus.start, call.locus.sequence_id
                left = pick_junction(junctions.get(f"{call.call_id}|L", []), chrom,
                                     pos, "left")  # fmt: skip
                right = pick_junction(junctions.get(f"{call.call_id}|R", []), chrom,
                                      pos, "right")  # fmt: skip
                if left is None or right is None:
                    counts["junction_unaligned"] += 1
                else:
                    assert fasta is not None
                    offset = max(0, pos - WINDOW - REF_PAD)
                    ref = fasta.fetch(chrom, offset, pos + WINDOW + REF_PAD)
                    hits = te_hits.get(call.call_id, [])
                    span = te_span(hits)
                    bp, tsd = breakpoint_and_tsd(left, right, len(seq), span, ref,
                                                 offset)  # fmt: skip
                    site = Site(
                        site_id="", call=call, breakpoint=bp, tsd=tsd,
                        placement=kinds[call.call_id], consensus_length=len(seq),
                        insert_length=max(0, len(seq) - 2 * FLANK),
                        families=families_in_order(hits), split_from="",
                        te_sequence=seq[span[0] : span[1]] if span else "",
                    )  # fmt: skip
            counts[str(site.placement)] += 1
            sites.append(site)
    finally:
        if fasta is not None:
            fasta.close()

    sites.sort(key=lambda s: (*s.call.locus.key, s.breakpoint, s.call.call_id))
    out: list[Site] = []
    used: dict[str, int] = {}
    for site in sites:
        locus = site.call.locus
        base = f"{locus.reference_id}:{locus.sequence_id}:{site.breakpoint}"
        n = used.get(base, 0)
        used[base] = n + 1
        out.append(replace(site, site_id=base if n == 0 else f"{base}.{n}"))
    if stats is not None:
        stats.update(counts)
    return out
