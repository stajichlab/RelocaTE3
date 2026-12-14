"""The long-read subcommands (lr-align through lr-export).

Parser tests need no tools; the end-to-end tests align the synthetic genome
and reads of ``tests/longread_align_test.py`` (a 1 kb insert at 10 kb) with
the real minimap2 and samtools and are skipped without them.
"""

from __future__ import annotations

import csv
import os
from dataclasses import replace
from pathlib import Path

import pysam
import pytest

from RelocaTE3.cli import main
from RelocaTE3.longread import cli as lr_cli
from RelocaTE3.longread.model import (
    NO_HIT, Call, CallTier, ClipSide, Cluster, FilterReason, Locus, Placement,
    ReadType, Signature, SignatureKind, Site, TeHit,
)  # fmt: skip
from RelocaTE3.longread.refte import annotation_sha256
from RelocaTE3.longread.tables import (
    read_calls, read_clusters, read_genotypes, read_signatures, read_sites,
    read_te_hits, write_calls, write_clusters, write_signatures, write_sites,
    write_te_hits,
)  # fmt: skip
from tests import longread_align_test
from tests.longread_align_test import HAVE_TOOLS, INS_AT, _bam

# The synthetic genome (1 kb insert at INS_AT) and three reads over it.
lr_synthetic = longread_align_test.synthetic

needs_tools = pytest.mark.skipif(not HAVE_TOOLS, reason="minimap2/samtools not on PATH")


def _timing(outdir: Path) -> list[dict[str, str]]:
    with (outdir / "timing.tsv").open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _read_meta_file(path: Path) -> dict[str, str]:
    with path.open() as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["key", "value"]
    return dict(rows[1:])


# --- parser -----------------------------------------------------------------


LR_COMMANDS = [
    "lr-align",
    "lr-signatures",
    "lr-cluster",
    "lr-annotate",
    "lr-call",
    "lr-place",
    "lr-genotype",
    "lr-export",
]


@pytest.mark.parametrize("command", LR_COMMANDS)
def test_help_exits_zero(command: str, capsys: pytest.CaptureFixture[str]) -> None:
    assert main([command, "--help"]) == 0
    out = capsys.readouterr().out
    assert f"usage: relocaTE3 {command}" in out
    assert "--sample" in out and "--outdir" in out


def test_top_level_help_lists_long_read_commands(
    capsys: pytest.CaptureFixture[str],
) -> None:
    assert main(["--help"]) == 0
    out = capsys.readouterr().out
    for command in (*LR_COMMANDS, "run-all"):
        assert command in out
    flat = " ".join(out.split())  # help text is wrapped
    for n, _ in enumerate(LR_COMMANDS, start=1):
        assert f"Long reads, {n}/8" in flat
    assert "Long reads, 6/8: place calls exactly (consensus, breakpoint, TSD)" in flat
    assert "Long reads, 7/8: genotype sites (allele fraction, class)" in flat
    assert ("Long reads, 8/8: export short-read-format files (all_nonref_insert, "
            "tiers, characTErized)") in flat  # fmt: skip


def test_lr_align_rejects_reads_and_bam_together(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    rc = main(["lr-align", "--sample", "S", "-o", str(tmp_path / "o"),
               "--genome", "g.fa", "--read-type", "hifi",
               "--reads", "r.fq", "--bam", "a.bam"])  # fmt: skip
    assert rc != 0
    assert "not allowed with argument" in capsys.readouterr().err
    assert not (tmp_path / "o").exists()


def test_lr_align_requires_reads_or_bam(tmp_path: Path) -> None:
    rc = main(["lr-align", "--sample", "S", "-o", str(tmp_path),
               "--genome", "g.fa", "--read-type", "hifi"])  # fmt: skip
    assert rc != 0


@pytest.mark.parametrize("command", ["lr-align", "lr-signatures"])
def test_bad_read_type_rejected(
    command: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    extra = (["--genome", "g.fa", "--reads", "r.fq"] if command == "lr-align"
             else ["--bam", "a.bam"])  # fmt: skip
    rc = main([command, "--sample", "S", "-o", str(tmp_path),
               "--read-type", "illumina", *extra])  # fmt: skip
    assert rc != 0
    assert "invalid choice: 'illumina'" in capsys.readouterr().err


def test_lr_signatures_missing_bam_is_an_error(tmp_path: Path) -> None:
    rc = main(["lr-signatures", "--sample", "S", "-o", str(tmp_path),
               "--bam", str(tmp_path / "nope.bam"), "--read-type", "hifi"])  # fmt: skip
    assert rc == 1
    assert not (tmp_path / "S.signatures.tsv.gz").exists()


def test_lr_cluster_missing_signatures_is_an_error(tmp_path: Path) -> None:
    rc = main(["lr-cluster", "--sample", "S", "-o", str(tmp_path),
               "--signatures", str(tmp_path / "nope.tsv.gz")])  # fmt: skip
    assert rc == 1


# --- lr-cluster window default ------------------------------------------------


def _ins(sig_id: str, read_id: str, pos: int) -> Signature:
    return Signature(
        signature_id=sig_id, kind=SignatureKind.INS,
        locus=Locus("ref", "chr1", pos, pos, "+"), insert_length=500,
        clip_side=ClipSide.NONE, read_id=read_id, query_start=1000,
        query_end=1500, mapq=60, sequence="A" * 500, left_flank="C",
        right_flank="G",
    )  # fmt: skip


def _two_signatures_60bp_apart(path: Path, read_type: ReadType) -> Path:
    sigs = [_ins("s1", "r1", 5000), _ins("s2", "r2", 5060)]
    write_signatures(path, sigs, read_type=read_type, reference_id="ref")
    return path


def _n_clusters(outdir: Path, sample: str) -> int:
    _, clusters = read_clusters(outdir / f"{sample}.clusters.tsv.gz")
    return len(list(clusters))


def test_lr_cluster_window_defaults_from_read_type(tmp_path: Path) -> None:
    sigs = _two_signatures_60bp_apart(tmp_path / "hifi.sigs.tsv.gz", ReadType.HIFI)
    assert main(["lr-cluster", "--sample", "A", "-o", str(tmp_path / "a"),
                 "--signatures", str(sigs)]) == 0  # fmt: skip
    assert _n_clusters(tmp_path / "a", "A") == 2  # hifi window 50 < 60

    assert main(["lr-cluster", "--sample", "B", "-o", str(tmp_path / "b"),
                 "--signatures", str(sigs), "--cluster-window", "100"]) == 0  # fmt: skip
    assert _n_clusters(tmp_path / "b", "B") == 1

    ont = _two_signatures_60bp_apart(tmp_path / "ont.sigs.tsv.gz", ReadType.ONT)
    assert main(["lr-cluster", "--sample", "C", "-o", str(tmp_path / "c"),
                 "--signatures", str(ont)]) == 0  # fmt: skip
    assert _n_clusters(tmp_path / "c", "C") == 1  # ont window 100 > 60
    meta, _ = read_clusters(tmp_path / "c" / "C.clusters.tsv.gz")
    assert meta["read_type"] == "ont" and meta["reference_id"] == "ref"


def test_lr_cluster_refuses_existing_output(tmp_path: Path) -> None:
    sigs = _two_signatures_60bp_apart(tmp_path / "s.tsv.gz", ReadType.HIFI)
    args = ["lr-cluster", "--sample", "A", "-o", str(tmp_path / "a"),
            "--signatures", str(sigs)]  # fmt: skip
    assert main(args) == 0
    assert main(args) == 1
    rows = _timing(tmp_path / "a")
    assert [r["status"] for r in rows] == ["ok", "FileExistsError"]


# --- end to end ---------------------------------------------------------------


@needs_tools
def test_end_to_end_align_signatures_cluster(
    lr_synthetic: tuple[Path, Path],
    tmp_path: Path,
) -> None:
    fa, fq = lr_synthetic
    out = tmp_path / "out"
    assert main(["lr-align", "--sample", "S", "-o", str(out), "--genome", str(fa),
                 "--read-type", "hifi", "--reads", str(fq),
                 "--threads", "2"]) == 0  # fmt: skip
    bam = out / "S.lr.bam"
    assert bam.is_file() and Path(str(bam) + ".bai").is_file()

    assert main(["lr-signatures", "--sample", "S", "-o", str(out), "--bam", str(bam),
                 "--read-type", "hifi"]) == 0  # fmt: skip
    sig_path = out / "S.signatures.tsv.gz"
    meta, sigs = read_signatures(sig_path)
    n_sigs = len(list(sigs))
    assert meta["read_type"] == "hifi" and meta["reference_id"] == "ref"

    assert main(["lr-cluster", "--sample", "S", "-o", str(out),
                 "--signatures", str(sig_path)]) == 0  # fmt: skip
    meta, clusters = read_clusters(out / "S.clusters.tsv.gz")
    clusters = list(clusters)
    assert meta["read_type"] == "hifi" and meta["reference_id"] == "ref"
    near = [c for c in clusters if abs(c.locus.start - INS_AT) <= 20]
    assert len(near) == 1, clusters
    assert near[0].n_reads == 3

    rows = _timing(out)
    assert [r["stage"] for r in rows] == ["lr-align", "lr-signatures", "lr-cluster"]
    assert all(r["status"] == "ok" and r["sample"] == "S" for r in rows)
    with pysam.AlignmentFile(str(bam)) as fh:
        mapped = fh.mapped
    assert int(rows[0]["records_out"]) == mapped > 0
    assert int(rows[1]["records_out"]) == n_sigs
    assert int(rows[1]["records_in"]) > 0
    assert int(rows[2]["records_in"]) == n_sigs
    assert int(rows[2]["records_out"]) == len(clusters)

    # lr-align --bam: links the BAM and its index after checking them.
    linked = tmp_path / "linked"
    args = ["lr-align", "--sample", "L", "-o", str(linked), "--genome", str(fa),
            "--read-type", "hifi", "--bam", str(bam)]  # fmt: skip
    assert main(args) == 0
    link = linked / "L.lr.bam"
    link_bai = linked / "L.lr.bam.bai"
    assert link.is_symlink() and link_bai.is_symlink()
    assert Path(link.readlink()).is_absolute()
    assert link.resolve() == bam.resolve()
    assert link_bai.resolve() == Path(str(bam) + ".bai").resolve()
    assert _timing(linked)[0]["records_out"] == str(mapped)

    assert main(args) == 1  # the links exist now
    assert [r["status"] for r in _timing(linked)] == ["ok", "FileExistsError"]


@needs_tools
def test_lr_align_bam_rejects_wrong_reference(
    lr_synthetic: tuple[Path, Path],
    tmp_path: Path,
) -> None:
    fa, fq = lr_synthetic
    out = tmp_path / "out"
    assert main(["lr-align", "--sample", "S", "-o", str(out), "--genome", str(fa),
                 "--read-type", "hifi", "--reads", str(fq)]) == 0  # fmt: skip
    other = tmp_path / "other.fa"
    other.write_text(">chrX\n" + "A" * 1000 + "\n")
    rc = main(["lr-align", "--sample", "L", "-o", str(tmp_path / "l"),
               "--genome", str(other), "--read-type", "hifi",
               "--bam", str(out / "S.lr.bam")])  # fmt: skip
    assert rc == 1
    assert not (tmp_path / "l" / "L.lr.bam").exists()


# --- dangling links, missing files, CRAM without --genome -----------------------


def test_lr_align_reads_refuses_dangling_output_links(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "A" * 100 + "\n")
    fq = tmp_path / "r.fq"
    fq.write_text("@r\nACGT\n+\nIIII\n")
    out = tmp_path / "out"
    out.mkdir()
    link = out / "S.lr.bam"
    link.symlink_to(tmp_path / "gone.bam")
    rc = main(["lr-align", "--sample", "S", "-o", str(out), "--genome", str(fa),
               "--read-type", "hifi", "--reads", str(fq)])  # fmt: skip
    assert rc == 1
    assert link.is_symlink() and link.readlink() == tmp_path / "gone.bam"
    assert _timing(out)[0]["status"] == "FileExistsError"

    link.unlink()
    index_link = out / "S.lr.bam.bai"
    index_link.symlink_to(tmp_path / "gone.bam.bai")
    rc = main(["lr-align", "--sample", "S", "-o", str(out), "--genome", str(fa),
               "--read-type", "hifi", "--reads", str(fq)])  # fmt: skip
    assert rc == 1
    assert index_link.is_symlink() and not link.exists()


def test_missing_input_dangling_symlink_is_named(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    sigs = tmp_path / "s.tsv.gz"
    sigs.symlink_to(tmp_path / "gone.tsv.gz")
    rc = main(["lr-cluster", "--sample", "S", "-o", str(tmp_path / "o"),
               "--signatures", str(sigs)])  # fmt: skip
    assert rc == 1
    assert (
        f"dangling symlink (target missing): {sigs} -> {tmp_path / 'gone.tsv.gz'}"
        in caplog.text
    )


def test_cram_without_genome_fails_early(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    cram = tmp_path / "a.cram"
    cram.write_bytes(b"not read")
    rc = main(["lr-signatures", "--sample", "S", "-o", str(tmp_path / "o"),
               "--bam", str(cram), "--read-type", "hifi"])  # fmt: skip
    assert rc == 1
    assert "CRAM input needs --genome (the reference FASTA)" in caplog.text
    assert not (tmp_path / "o" / "S.signatures.tsv.gz").exists()


# --- reference-id sidecar between lr-align and lr-signatures --------------------


def _user_bam(tmp_path: Path, name: str = "x.lr.bam") -> Path:
    return _bam(tmp_path / name, [("chr1", 1000)])


def _write_sidecar(bam: Path, reference_id: str, read_type: str) -> Path:
    meta = bam.with_suffix(".meta.tsv")
    meta.write_text(f"key\tvalue\nreference_id\t{reference_id}\n"
                    f"read_type\t{read_type}\ngenome\t/g.fa\n")  # fmt: skip
    return meta


def test_lr_signatures_rejects_sidecar_reference_mismatch(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    bam = _user_bam(tmp_path)
    meta = _write_sidecar(bam, "other", "hifi")
    assert meta.name == "x.lr.meta.tsv"
    rc = main(["lr-signatures", "--sample", "S", "-o", str(tmp_path / "o"),
               "--bam", str(bam), "--read-type", "hifi",
               "--reference-id", "ref"])  # fmt: skip
    assert rc == 1
    assert "'other'" in caplog.text and "'ref'" in caplog.text
    assert str(meta) in caplog.text
    assert not (tmp_path / "o" / "S.signatures.tsv.gz").exists()


def test_lr_signatures_rejects_sidecar_read_type_mismatch(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    bam = _user_bam(tmp_path)
    _write_sidecar(bam, "ref", "ont")
    rc = main(["lr-signatures", "--sample", "S", "-o", str(tmp_path / "o"),
               "--bam", str(bam), "--read-type", "hifi"])  # fmt: skip
    assert rc == 1
    assert "'ont'" in caplog.text and "'hifi'" in caplog.text


def test_lr_signatures_matching_sidecar_runs(tmp_path: Path) -> None:
    bam = _user_bam(tmp_path)
    _write_sidecar(bam, "ref", "hifi")
    assert main(["lr-signatures", "--sample", "S", "-o", str(tmp_path / "o"),
                 "--bam", str(bam), "--read-type", "hifi"]) == 0  # fmt: skip


def test_lr_signatures_without_sidecar_runs(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    caplog.set_level("INFO")
    bam = _user_bam(tmp_path)
    assert main(["lr-signatures", "--sample", "S", "-o", str(tmp_path / "o"),
                 "--bam", str(bam), "--read-type", "hifi"]) == 0  # fmt: skip
    assert (tmp_path / "o" / "S.signatures.tsv.gz").is_file()
    assert "no sidecar" in caplog.text


@needs_tools
def test_lr_align_writes_sidecar_and_refuses_second_run(
    lr_synthetic: tuple[Path, Path], tmp_path: Path
) -> None:
    fa, fq = lr_synthetic
    out = tmp_path / "out"
    args = ["lr-align", "--sample", "S", "-o", str(out), "--genome", str(fa),
            "--read-type", "ont", "--reads", str(fq),
            "--reference-id", "IRGSP"]  # fmt: skip
    assert main(args) == 0
    meta_path = out / "S.lr.meta.tsv"
    assert _read_meta_file(meta_path) == {
        "reference_id": "IRGSP", "read_type": "ont", "genome": str(fa.resolve()),
    }  # fmt: skip
    assert not (out / "S.lr.meta.tsv.partial").exists()
    before = meta_path.read_bytes()
    stat = meta_path.stat()

    # Only the sidecar is left: the BAM is moved away, the sidecar still blocks.
    (out / "S.lr.bam").rename(tmp_path / "moved.bam")
    (out / "S.lr.bam.bai").rename(tmp_path / "moved.bam.bai")
    assert main(args) == 1
    assert not (out / "S.lr.bam").exists()
    assert meta_path.read_bytes() == before
    assert meta_path.stat().st_mtime_ns == stat.st_mtime_ns

    # --bam branch writes the sidecar too, and checks it before linking.
    linked = tmp_path / "linked"
    largs = ["lr-align", "--sample", "L", "-o", str(linked), "--genome", str(fa),
             "--read-type", "ont", "--bam", str(tmp_path / "moved.bam"),
             "--reference-id", "IRGSP"]  # fmt: skip
    assert main(largs) == 0
    assert _read_meta_file(linked / "L.lr.meta.tsv")["reference_id"] == "IRGSP"
    # lr-signatures reads the sidecar beside the linked BAM.
    sig_args = ["lr-signatures", "--sample", "L", "-o", str(linked),
                "--bam", str(linked / "L.lr.bam"), "--read-type", "ont"]  # fmt: skip
    assert main([*sig_args, "--reference-id", "ref"]) == 1
    assert main([*sig_args, "--reference-id", "IRGSP"]) == 0

    (linked / "L.lr.bam").unlink()
    (linked / "L.lr.bam.bai").unlink()
    assert main(largs) == 1
    assert not os.path.lexists(linked / "L.lr.bam")


# --- lr-annotate and lr-call ----------------------------------------------------


def test_lr_annotate_missing_inputs_are_errors(tmp_path: Path) -> None:
    lib = tmp_path / "lib.fa"
    lib.write_text(">synTE\nACGT\n")
    sigs = _two_signatures_60bp_apart(tmp_path / "s.tsv.gz", ReadType.HIFI)
    base = ["lr-annotate", "--sample", "S", "-o", str(tmp_path / "o")]
    assert main([*base, "--signatures", str(tmp_path / "nope.tsv.gz"),
                 "--te-library", str(lib)]) == 1  # fmt: skip
    assert main([*base, "--signatures", str(sigs),
                 "--te-library", str(tmp_path / "nope.fa")]) == 1  # fmt: skip
    assert not (tmp_path / "o" / "S.te_hits.tsv.gz").exists()
    assert [r["stage"] for r in _timing(tmp_path / "o")] == ["lr-annotate"] * 2


def test_lr_annotate_refuses_existing_output(tmp_path: Path) -> None:
    lib = tmp_path / "lib.fa"
    lib.write_text(">synTE\nACGT\n")
    sigs = _two_signatures_60bp_apart(tmp_path / "s.tsv.gz", ReadType.HIFI)
    out = tmp_path / "o"
    out.mkdir()
    (out / "S.te_hits.tsv.gz").write_bytes(b"old")
    assert main(["lr-annotate", "--sample", "S", "-o", str(out),
                 "--signatures", str(sigs), "--te-library", str(lib)]) == 1  # fmt: skip
    assert (out / "S.te_hits.tsv.gz").read_bytes() == b"old"
    assert _timing(out)[0]["status"] == "FileExistsError"


def _clip(sig_id: str, read_id: str, pos: int) -> Signature:
    return Signature(
        signature_id=sig_id, kind=SignatureKind.CLIP,
        locus=Locus("ref", "chr1", pos, pos, "+"), insert_length=300,
        clip_side=ClipSide.RIGHT, read_id=read_id, query_start=0,
        query_end=300, mapq=60, sequence="T" * 300, left_flank="C",
        right_flank="",
    )  # fmt: skip


def _hit(sig: Signature, family: str = "synTE", identity: float = 0.95) -> TeHit:
    n = sig.insert_length
    if family == NO_HIT:
        return TeHit(sig.signature_id, sig.read_id, NO_HIT, ".", 0, 0, 0, 0, 0, n, 0.0)
    return TeHit(sig.signature_id, sig.read_id, family, "+", 0, n, n, 0, n, n,
                 identity)  # fmt: skip


def _cluster(cid: str, pos: int, sigs: list[Signature]) -> Cluster:
    kinds = [s.kind for s in sigs]
    return Cluster(
        cluster_id=cid, locus=Locus("ref", "chr1", pos, pos, "+"),
        n_reads=len({s.read_id for s in sigs}),
        n_ins=kinds.count(SignatureKind.INS),
        n_split_ins=kinds.count(SignatureKind.SPLIT_INS),
        n_clip_left=sum(s.clip_side is ClipSide.LEFT for s in sigs),
        n_clip_right=sum(s.clip_side is ClipSide.RIGHT for s in sigs),
        insert_lengths=tuple(sorted(s.insert_length for s in sigs
                                    if s.kind is not SignatureKind.CLIP)),
        signature_ids=tuple(s.signature_id for s in sigs),
    )  # fmt: skip


def _call_tables(tmp_path: Path, *, cluster_ref: str = "ref",
                 hits_read_type: ReadType = ReadType.HIFI,
                 drop_hit: str | None = None,
                 extra_hit: TeHit | None = None) -> list[str]:  # fmt: skip
    """Two clusters: 3 reads with a synTE INS at 5000; 1 unhit clip at 20000."""
    spanning = [_ins(f"s{i}", f"r{i}", 5000 + i) for i in range(3)]
    clip = _clip("c1", "r9", 20_000)
    sigs = [*spanning, clip]
    hits = [*(_hit(s) for s in spanning), _hit(clip, NO_HIT)]
    hits = [h for h in hits if h.signature_id != drop_hit]
    if extra_hit is not None:
        hits.append(extra_hit)
    paths = {k: tmp_path / f"in.{k}.tsv.gz" for k in ("clusters", "sigs", "hits")}
    write_signatures(paths["sigs"], sigs, read_type=ReadType.HIFI,
                     reference_id="ref")  # fmt: skip
    write_te_hits(paths["hits"], hits, read_type=hits_read_type,
                  reference_id="ref")  # fmt: skip
    write_clusters(paths["clusters"],
                   [_cluster("k1", 5000, spanning), _cluster("k2", 20_000, [clip])],
                   read_type=ReadType.HIFI, reference_id=cluster_ref)  # fmt: skip
    return ["--clusters", str(paths["clusters"]), "--signatures", str(paths["sigs"]),
            "--te-hits", str(paths["hits"])]  # fmt: skip


def test_lr_call_on_hand_written_tables(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    caplog.set_level("INFO")
    out = tmp_path / "o"
    assert main(["lr-call", "--sample", "S", "-o", str(out),
                 *_call_tables(tmp_path)]) == 0  # fmt: skip
    meta, calls = read_calls(out / "S.calls.tsv.gz")
    calls = list(calls)
    assert meta["read_type"] == "hifi" and meta["reference_id"] == "ref"
    assert [(c.locus.start, c.tier, c.family, c.filters) for c in calls] == [
        (5001, CallTier.SPANNING, "synTE", ()),
        # L8: clip-only coverage 0.0 < 0.80 now also gives LOW_TE_FRACTION
        (20_000, CallTier.CLIP_ONLY, NO_HIT,
         (FilterReason.NO_TE_HIT, FilterReason.LOW_SUPPORT,
          FilterReason.LOW_TE_FRACTION)),
    ]  # fmt: skip
    assert calls[0].n_reads == 3 and calls[0].median_identity == 0.95
    row = _timing(out)[0]
    assert row["stage"] == "lr-call" and row["status"] == "ok"
    assert row["records_in"] == "2" and row["records_out"] == "2"
    assert "calls by tier: clip_only filtered 1, spanning PASS 1" in caplog.text


def test_lr_call_thresholds_from_options(tmp_path: Path) -> None:
    out = tmp_path / "o"
    assert main(["lr-call", "--sample", "S", "-o", str(out), *_call_tables(tmp_path),
                 "--min-support", "4", "--min-te-identity", "0.96"]) == 0  # fmt: skip
    _, calls = read_calls(out / "S.calls.tsv.gz")
    first = next(iter(calls))
    assert first.family == NO_HIT  # every hit is below 0.96 identity
    assert FilterReason.LOW_SUPPORT in first.filters


def _ghost_tables(tmp_path: Path) -> list[str]:
    """3 reads with a synTE INS at chr1:5000; the same reads clip at 620000."""
    spanning = [_ins(f"s{i}", f"m54:1/ccs:{i}", 5000) for i in range(3)]
    ghost = [_clip(f"c{i}", f"m54:1/ccs:{i}", 620_000) for i in range(3)]
    paths = {k: tmp_path / f"in.{k}.tsv.gz" for k in ("clusters", "sigs", "hits")}
    write_signatures(paths["sigs"], [*spanning, *ghost], read_type=ReadType.HIFI,
                     reference_id="ref")  # fmt: skip
    write_te_hits(paths["hits"], [_hit(s) for s in (*spanning, *ghost)],
                  read_type=ReadType.HIFI, reference_id="ref")  # fmt: skip
    write_clusters(paths["clusters"], [_cluster("k1", 5000, spanning),
                                       _cluster("k2", 620_000, ghost)],
                   read_type=ReadType.HIFI, reference_id="ref")  # fmt: skip
    return ["--clusters", str(paths["clusters"]), "--signatures", str(paths["sigs"]),
            "--te-hits", str(paths["hits"])]  # fmt: skip


@pytest.mark.parametrize(("window", "ghost_filters"), [
    (None, (FilterReason.SHARED_READS,)),  # default 500000: 615 kb is beyond it
    ("1000000", ()),
    ("0", ()),
])  # fmt: skip
def test_lr_call_shared_read_window(tmp_path: Path, caplog, window: str | None,
                                    ghost_filters: tuple) -> None:  # fmt: skip
    caplog.set_level("INFO")
    out = tmp_path / "o"
    extra = [] if window is None else ["--shared-read-window", window]
    assert main(["lr-call", "--sample", "S", "-o", str(out),
                 *_ghost_tables(tmp_path), *extra]) == 0  # fmt: skip
    _, calls = read_calls(out / "S.calls.tsv.gz")
    calls = list(calls)
    assert [(c.locus.start, c.filters) for c in calls] == [
        (5000, ()), (620_000, ghost_filters)]  # fmt: skip
    assert calls[1].n_reads == 3
    n = len(ghost_filters)
    assert f"shared_reads: {n} calls filtered (window {window or 500000} bp)" in (
        caplog.text)  # fmt: skip


def test_lr_call_refuses_existing_output(tmp_path: Path) -> None:
    args = ["lr-call", "--sample", "S", "-o", str(tmp_path / "o"),
            *_call_tables(tmp_path)]  # fmt: skip
    assert main(args) == 0
    assert main(args) == 1
    assert [r["status"] for r in _timing(tmp_path / "o")] == ["ok", "FileExistsError"]


def test_lr_call_rejects_mismatched_reference_id(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    args = _call_tables(tmp_path, cluster_ref="other")
    rc = main(["lr-call", "--sample", "S", "-o", str(tmp_path / "o"), *args])
    assert rc == 1
    assert args[1] in caplog.text and args[3] in caplog.text
    assert not (tmp_path / "o" / "S.calls.tsv.gz").exists()


def test_lr_call_rejects_mismatched_read_type(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    args = _call_tables(tmp_path, hits_read_type=ReadType.ONT)
    rc = main(["lr-call", "--sample", "S", "-o", str(tmp_path / "o"), *args])
    assert rc == 1
    assert args[5] in caplog.text


def test_lr_call_rejects_unannotated_signature(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    args = _call_tables(tmp_path, drop_hit="s1")
    rc = main(["lr-call", "--sample", "S", "-o", str(tmp_path / "o"), *args])
    assert rc == 1
    assert "not annotated" in caplog.text and "'s1'" in caplog.text


def test_lr_call_missing_input_is_an_error(tmp_path: Path) -> None:
    args = _call_tables(tmp_path)
    args[5] = str(tmp_path / "nope.tsv.gz")
    assert main(["lr-call", "--sample", "S", "-o", str(tmp_path / "o"), *args]) == 1


@needs_tools
def test_end_to_end_five_stages(
    lr_synthetic: tuple[Path, Path], tmp_path: Path
) -> None:
    fa, fq = lr_synthetic
    # The insert itself is the TE: bases 3500-4500 of the "fwd" read
    # (sample[6_500:14_500], insert at sample[10_000:11_000]).
    reads = fq.read_text().split("\n")
    fwd = reads[reads.index("@fwd") + 1]
    lib = tmp_path / "lib.fa"
    lib.write_text(f">synTE test insert\n{fwd[3_500:4_500]}\n")
    out = tmp_path / "out"
    so = ["--sample", "S", "-o", str(out)]
    assert main(["lr-align", *so, "--genome", str(fa), "--read-type", "hifi",
                 "--reads", str(fq)]) == 0  # fmt: skip
    assert main(["lr-signatures", *so, "--bam", str(out / "S.lr.bam"),
                 "--read-type", "hifi"]) == 0  # fmt: skip
    sigs = out / "S.signatures.tsv.gz"
    assert main(["lr-cluster", *so, "--signatures", str(sigs)]) == 0
    assert main(["lr-annotate", *so, "--signatures", str(sigs),
                 "--te-library", str(lib), "--threads", "2"]) == 0  # fmt: skip
    hits_path = out / "S.te_hits.tsv.gz"
    meta, hits = read_te_hits(hits_path)
    hits = list(hits)
    assert meta["read_type"] == "hifi" and meta["reference_id"] == "ref"
    assert any(h.family == "synTE" for h in hits)
    # hifi default min support is 2; the synthetic set has 3 reads.
    assert main(["lr-call", *so, "--clusters", str(out / "S.clusters.tsv.gz"),
                 "--signatures", str(sigs), "--te-hits", str(hits_path)]) == 0  # fmt: skip
    _, calls = read_calls(out / "S.calls.tsv.gz")
    passed = [c for c in calls if c.passed]
    assert len(passed) == 1, passed
    call = passed[0]
    assert call.tier is CallTier.SPANNING and call.family == "synTE"
    assert abs(call.locus.start - INS_AT) <= 50
    assert call.n_reads == 3

    rows = _timing(out)
    assert [r["stage"] for r in rows] == ["lr-align", "lr-signatures", "lr-cluster",
                                          "lr-annotate", "lr-call"]  # fmt: skip
    assert all(r["status"] == "ok" for r in rows)
    n_sigs = len(list(read_signatures(sigs)[1]))
    assert int(rows[3]["records_in"]) == n_sigs
    assert int(rows[3]["records_out"]) == len(hits)
    assert int(rows[4]["records_in"]) == int(rows[2]["records_out"])


@needs_tools
def test_end_to_end_eight_stages(
    lr_synthetic: tuple[Path, Path], tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    caplog.set_level("INFO")
    fa, fq = lr_synthetic
    reads = fq.read_text().split("\n")
    fwd = reads[reads.index("@fwd") + 1]
    insert = fwd[3_500:4_500]  # sample[10_000:11_000], the TE
    lib = tmp_path / "lib.fa"
    lib.write_text(f">synTE test insert\n{insert}\n")
    out = tmp_path / "out"
    so = ["--sample", "S", "-o", str(out)]
    assert main(["lr-align", *so, "--genome", str(fa), "--read-type", "hifi",
                 "--reads", str(fq)]) == 0  # fmt: skip
    assert main(["lr-signatures", *so, "--bam", str(out / "S.lr.bam"),
                 "--read-type", "hifi"]) == 0  # fmt: skip
    sigs, clusters = out / "S.signatures.tsv.gz", out / "S.clusters.tsv.gz"
    calls = out / "S.calls.tsv.gz"
    assert main(["lr-cluster", *so, "--signatures", str(sigs)]) == 0
    assert main(["lr-annotate", *so, "--signatures", str(sigs),
                 "--te-library", str(lib)]) == 0  # fmt: skip
    assert main(["lr-call", *so, "--clusters", str(clusters), "--signatures",
                 str(sigs), "--te-hits", str(out / "S.te_hits.tsv.gz")]) == 0  # fmt: skip
    assert main(["lr-place", *so, "--calls", str(calls), "--clusters", str(clusters),
                 "--signatures", str(sigs), "--genome", str(fa), "--te-library",
                 str(lib), "--consensus-engine", "spoa"]) == 0  # fmt: skip
    meta, sites = read_sites(out / "S.sites.tsv.gz")
    sites = list(sites)
    assert meta["consensus_engine"] == "spoa" and meta["read_type"] == "hifi"
    passed = [s for s in sites if s.call.passed]
    assert len(passed) == 1, passed
    site = passed[0]
    # The synthetic sample is genome[:INS_AT] + insert + genome[INS_AT:]:
    # no target-site duplication.
    assert (site.placement, site.breakpoint, site.tsd) == (Placement.CONSENSUS,
                                                           INS_AT, "")  # fmt: skip
    assert site.families == ("synTE",)
    assert site.site_id == f"ref:chr1:{INS_AT}"
    fasta = (out / "S.te_insertions.fa").read_text()
    assert fasta.count(">") == 1
    header, *lines = fasta.splitlines()
    assert header == (f">ref:chr1:{INS_AT} family=synTE tsd=. placement=consensus "
                      f"call={site.call.call_id}")  # fmt: skip
    assert all(len(x) <= 60 for x in lines)
    assert abs(len("".join(lines)) - len(insert)) <= 5
    rows = _timing(out)
    assert rows[-1]["stage"] == "lr-place" and rows[-1]["status"] == "ok"
    assert int(rows[-1]["records_in"]) == int(rows[-2]["records_out"])
    assert int(rows[-1]["records_out"]) == len(sites)
    assert "consensus engine: spoa" in caplog.text
    assert "sites by placement:" in caplog.text
    # Stage 7: every synthetic read carries the insert, none crosses as ref.
    # 3 reads are below the default --min-depth 5 (class other), so 3 here:
    # hom 3*ln 0.98 = -0.0606 beats het 3*ln 0.5 = -2.0794.
    assert main(["lr-genotype", *so, "--sites", str(out / "S.sites.tsv.gz"),
                 "--clusters", str(clusters), "--signatures", str(sigs),
                 "--bam", str(out / "S.lr.bam"), "--min-depth", "3"]) == 0  # fmt: skip
    gmeta, genotypes = read_genotypes(out / "S.genotypes.tsv.gz")
    genotypes = list(genotypes)
    assert gmeta["consensus_engine"] == "spoa" and gmeta["read_type"] == "hifi"
    assert len(genotypes) == len(sites)
    (g,) = [g for g in genotypes if g.site.call.passed]
    assert g.site.site_id == site.site_id
    # The synthetic set has 3 reads, all carrying the insert.
    assert (g.alt_reads, g.ref_reads, g.allele_fraction) == (3, 0, 1.0)
    assert g.genotype == "homozygous"
    rows = _timing(out)
    assert rows[-1]["stage"] == "lr-genotype" and rows[-1]["status"] == "ok"
    assert int(rows[-1]["records_in"]) == len(sites)
    assert int(rows[-1]["records_out"]) == len(genotypes)
    assert "genotypes by class:" in caplog.text
    # Stage 8: the short-read files; the one PASS site, no TSD (UNK) on the
    # base before the insertion (1-based INS_AT), TE the library family.
    assert main(["lr-export", *so, "--genotypes", str(out / "S.genotypes.tsv.gz"),
                 "--genome", str(fa)]) == 0  # fmt: skip
    char = (out / "ALL.repeat.all_nonref_insert.characTErized.txt").read_text()
    header, *char_rows = char.splitlines()
    assert header.startswith("strain\tTE\tTSD\tchromosome.pos\t")
    assert len(char_rows) == 1
    f = char_rows[0].split("\t")
    assert f[:8] == ["S", "synTE", "UNK", f"chr1:{INS_AT}..{INS_AT}", f[4], "3", "0",
                     "homozygous"]  # fmt: skip
    nonref = (out / "ALL.repeat.all_nonref_insert.txt").read_text().splitlines()
    assert len(nonref) == 1 and nonref[0].startswith("synTE\tUNK\tS\tchr1\t")
    assert (out / "ALL.repeat.all_nonref_insert.high_conf.gff").is_file()
    rows = _timing(out)
    assert (rows[-1]["stage"], rows[-1]["status"], rows[-1]["records_in"],
            rows[-1]["records_out"]) == ("lr-export", "ok", str(len(genotypes)), "1")  # fmt: skip


# --- lr-place on hand-written tables ---------------------------------------------


def _lr_call(call_id: str, pos: int, cluster_ids: tuple[str, ...]) -> Call:
    return Call(
        call_id=call_id, locus=Locus("ref", "chr1", pos, pos, "+"),
        tier=CallTier.CLIP_ONLY, filters=(), family="synTE", te_strand="+",
        family_fraction=1.0, strand_fraction=1.0, te_read_fraction=1.0,
        n_reads=1, n_ins=0, n_split_ins=0, n_clip_left=0, n_clip_right=1,
        median_insert_length=0, median_te_coverage=0.0, median_identity=0.95,
        nested=False, cluster_ids=cluster_ids,
    )  # fmt: skip


def _place_tables(tmp_path: Path, *, calls_ref: str = "ref",
                  calls_read_type: ReadType = ReadType.HIFI) -> list[str]:  # fmt: skip
    """One clip-only call whose clip has a 1 bp flank: unplaced, no minimap2."""
    clip = _clip("c1", "r9", 20_000)
    paths = {k: tmp_path / f"in.{k}.tsv.gz" for k in ("calls", "clusters", "sigs")}
    write_signatures(paths["sigs"], [clip], read_type=ReadType.HIFI,
                     reference_id="ref")  # fmt: skip
    write_clusters(paths["clusters"], [_cluster("k2", 20_000, [clip])],
                   read_type=ReadType.HIFI, reference_id="ref")  # fmt: skip
    write_calls(paths["calls"], [_lr_call("ref:chr1:20000", 20_000, ("k2",))],
                read_type=calls_read_type, reference_id=calls_ref)  # fmt: skip
    genome, lib = tmp_path / "g.fa", tmp_path / "te.fa"
    genome.write_text(">chr1\n" + "ACGT" * 6000 + "\n")
    lib.write_text(">synTE\nACGTACGT\n")
    return ["--calls", str(paths["calls"]), "--clusters", str(paths["clusters"]),
            "--signatures", str(paths["sigs"]), "--genome", str(genome),
            "--te-library", str(lib), "--consensus-engine", "spoa"]  # fmt: skip


def test_lr_place_on_hand_written_tables(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    caplog.set_level("INFO")
    out = tmp_path / "o"
    assert main(["lr-place", "--sample", "S", "-o", str(out),
                 *_place_tables(tmp_path)]) == 0  # fmt: skip
    meta, sites = read_sites(out / "S.sites.tsv.gz")
    sites = list(sites)
    assert meta["consensus_engine"] == "spoa" and meta["reference_id"] == "ref"
    assert [(s.site_id, s.placement, s.breakpoint) for s in sites] == [
        ("ref:chr1:20000", Placement.UNPLACED, 20_000)]  # fmt: skip
    assert (out / "S.te_insertions.fa").read_text() == ""
    row = _timing(out)[0]
    assert (row["stage"], row["status"], row["records_in"], row["records_out"]) == (
        "lr-place", "ok", "1", "1")  # fmt: skip
    assert "merge window 50 bp (default for hifi)" in caplog.text
    assert "sites by placement: unplaced PASS 1" in caplog.text


def test_lr_place_loads_only_inputs_of_passed_calls(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, monkeypatch: pytest.MonkeyPatch
) -> None:
    # L7: a call filtered by lr-call is skipped; only the clusters and
    # signatures of passed calls are loaded and handed to place_calls.
    caplog.set_level("INFO")
    keep, drop = _clip("c1", "r9", 20_000), _clip("c2", "r8", 30_000)
    paths = {k: tmp_path / f"in.{k}.tsv.gz" for k in ("calls", "clusters", "sigs")}
    write_signatures(paths["sigs"], [keep, drop], read_type=ReadType.HIFI,
                     reference_id="ref")  # fmt: skip
    write_clusters(paths["clusters"], [_cluster("k2", 20_000, [keep]),
                                       _cluster("k3", 30_000, [drop])],
                   read_type=ReadType.HIFI, reference_id="ref")  # fmt: skip
    filtered = replace(_lr_call("ref:chr1:30000", 30_000, ("k3",)),
                       filters=(FilterReason.LOW_SUPPORT,))  # fmt: skip
    write_calls(paths["calls"], [_lr_call("ref:chr1:20000", 20_000, ("k2",)),
                                 filtered],
                read_type=ReadType.HIFI, reference_id="ref")  # fmt: skip
    genome, lib = tmp_path / "g.fa", tmp_path / "te.fa"
    genome.write_text(">chr1\n" + "ACGT" * 9000 + "\n")
    lib.write_text(">synTE\nACGTACGT\n")
    seen: dict[str, set] = {}
    real = lr_cli.place_calls

    def spy(calls, clusters, signatures, *a, **kw):
        seen["clusters"], seen["signatures"] = set(clusters), set(signatures)
        return real(calls, clusters, signatures, *a, **kw)

    monkeypatch.setattr(lr_cli, "place_calls", spy)
    out = tmp_path / "o"
    assert main(["lr-place", "--sample", "S", "-o", str(out),
                 "--calls", str(paths["calls"]), "--clusters", str(paths["clusters"]),
                 "--signatures", str(paths["sigs"]), "--genome", str(genome),
                 "--te-library", str(lib), "--consensus-engine", "spoa"]) == 0  # fmt: skip
    assert seen == {"clusters": {"k2"}, "signatures": {"c1"}}
    _, sites = read_sites(out / "S.sites.tsv.gz")
    assert [(s.site_id, s.placement, s.call.filters) for s in sites] == [
        ("ref:chr1:20000", Placement.UNPLACED, ()),
        ("ref:chr1:30000", Placement.SKIPPED, (FilterReason.LOW_SUPPORT,)),
    ]  # fmt: skip
    row = _timing(out)[0]
    assert (row["records_in"], row["records_out"]) == ("2", "2")
    assert "lr-place: 1 calls to place, 1 skipped (filtered by lr-call)" in caplog.text
    assert "sites by placement: skipped filtered 1, unplaced PASS 1" in caplog.text


@pytest.mark.parametrize(
    "existing",
    [
        "S.sites.tsv.gz",
        "S.te_insertions.fa",
        "S.sites.tsv.gz.partial",
        "S.te_insertions.fa.partial",
    ],
)
def test_lr_place_refuses_existing_output(tmp_path: Path, existing: str) -> None:
    out = tmp_path / "o"
    out.mkdir()
    (out / existing).write_bytes(b"old")
    args = ["lr-place", "--sample", "S", "-o", str(out), *_place_tables(tmp_path)]
    assert main(args) == 1
    assert (out / existing).read_bytes() == b"old"
    assert sorted(p.name for p in out.iterdir()) == sorted([existing, "timing.tsv"])
    assert _timing(out)[0]["status"] == "FileExistsError"


def test_lr_place_table_failure_removes_fasta(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The FASTA is written first, the table last (it marks completion); a
    # failed table write leaves neither.
    seen: list[bool] = []

    def boom(path, sites, **kw):
        seen.append((out / "S.te_insertions.fa").exists())
        raise RuntimeError("table boom")

    out = tmp_path / "o"
    monkeypatch.setattr(lr_cli, "write_sites", boom)
    assert main(["lr-place", "--sample", "S", "-o", str(out),
                 *_place_tables(tmp_path)]) == 1  # fmt: skip
    assert seen == [True]
    assert sorted(p.name for p in out.iterdir()) == ["timing.tsv"]


def test_lr_place_threads_help_mentions_memory(
    capsys: pytest.CaptureFixture[str],
) -> None:
    assert main(["lr-place", "--help"]) == 0
    flat = " ".join(capsys.readouterr().out.split())
    assert "memory scales with --threads" in flat


@pytest.mark.parametrize("bad", [{"calls_ref": "other"},
                                 {"calls_read_type": ReadType.ONT}])  # fmt: skip
def test_lr_place_rejects_mismatched_inputs(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, bad: dict
) -> None:
    args = _place_tables(tmp_path, **bad)
    rc = main(["lr-place", "--sample", "S", "-o", str(tmp_path / "o"), *args])
    assert rc == 1
    assert "differs between inputs" in caplog.text
    assert not (tmp_path / "o" / "S.sites.tsv.gz").exists()


@pytest.mark.parametrize("which", [1, 3, 5, 7, 9])
def test_lr_place_missing_input_is_an_error(tmp_path: Path, which: int) -> None:
    args = _place_tables(tmp_path)
    args[which] = str(tmp_path / "nope")
    out = tmp_path / "o"
    assert main(["lr-place", "--sample", "S", "-o", str(out), *args]) == 1
    assert _timing(out)[0]["status"] == "FileNotFoundError"


# --- lr-place --ref-te-annotation ------------------------------------------------
# _place_tables gives one clip-only (unplaced) synTE site at chr1:20000; the
# hifi merge window is 50 bp.


def _ref_bed(tmp_path: Path, *rows: str) -> Path:
    bed = tmp_path / "copies.bed"
    bed.write_text("".join(r + "\n" for r in rows))
    return bed


def _place_with_bed(tmp_path: Path, bed: Path, *extra: str) -> tuple[dict, list]:
    out = tmp_path / "o"
    assert main(["lr-place", "--sample", "S", "-o", str(out),
                 *_place_tables(tmp_path), "--ref-te-annotation", str(bed),
                 *extra]) == 0  # fmt: skip
    meta, sites = read_sites(out / "S.sites.tsv.gz")
    return meta, list(sites)


def test_lr_place_ref_te_annotation_flags_clip_only_site(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # synTE copy [19900, 19970): its end is 30 bp before the site (<= 50).
    caplog.set_level("INFO")
    bed = _ref_bed(tmp_path, "chr1\t19900\t19970\tsynTE\t0\t+")
    meta, sites = _place_with_bed(tmp_path, bed)
    assert [s.call.filters for s in sites] == [(FilterReason.REF_TE_BOUNDARY,)]
    assert meta["ref_te_annotation"] == "copies.bed"
    assert meta["ref_te_annotation_sha256"] == annotation_sha256(bed)
    assert "ref_te_boundary: 1 of 1 sites flagged (1 annotated copies" in caplog.text
    assert "sites by placement: unplaced filtered 1" in caplog.text


@pytest.mark.parametrize("row", [
    "chr1\t19900\t19940\tsynTE\t0\t+",   # end 60 bp away (> 50)
    "chr1\t19900\t19970\tOther\t0\t+",   # other family
    "chr2\t19900\t19970\tsynTE\t0\t+",   # other sequence
])  # fmt: skip
def test_lr_place_ref_te_annotation_leaves_far_or_other_copies(
    tmp_path: Path, row: str
) -> None:
    meta, sites = _place_with_bed(tmp_path, _ref_bed(tmp_path, row))
    assert [s.call.filters for s in sites] == [()]
    assert meta["ref_te_annotation"] == "copies.bed"


def test_lr_place_flags_ref_te_boundary_before_dedup(tmp_path: Path) -> None:
    # A spanning call (1 read, unplaced: no segments) 20 bp right of the
    # clip-only call with 3 reads; the synTE copy ends 30 bp before the
    # clip-only site. The clip-only site is flagged before dedup, so it
    # cannot beat the spanning site, which stays PASS.
    args = _place_tables(tmp_path)
    calls_path = Path(args[1])
    calls_path.unlink()
    clip = replace(_lr_call("ref:chr1:20000", 20_000, ("k2",)), n_reads=3)
    span = replace(_lr_call("ref:chr1:20020", 20_020, ("k2",)),
                   tier=CallTier.SPANNING)  # fmt: skip
    write_calls(calls_path, [clip, span], read_type=ReadType.HIFI,
                reference_id="ref")  # fmt: skip
    bed = _ref_bed(tmp_path, "chr1\t19900\t19970\tsynTE\t0\t+")
    out = tmp_path / "o"
    assert main(["lr-place", "--sample", "S", "-o", str(out), *args,
                 "--ref-te-annotation", str(bed)]) == 0  # fmt: skip
    _, sites = read_sites(out / "S.sites.tsv.gz")
    assert [(s.call.call_id, s.call.filters) for s in sites] == [
        ("ref:chr1:20000", (FilterReason.REF_TE_BOUNDARY,)),
        ("ref:chr1:20020", ()),
    ]  # fmt: skip


def test_lr_place_ref_te_window_follows_merge_window(tmp_path: Path) -> None:
    bed = _ref_bed(tmp_path, "chr1\t19900\t19940\tsynTE\t0\t+")  # 60 bp
    _, sites = _place_with_bed(tmp_path, bed, "--merge-window", "60")
    assert [s.call.filters for s in sites] == [(FilterReason.REF_TE_BOUNDARY,)]


def test_lr_place_ref_te_family_map_and_format(tmp_path: Path) -> None:
    # The copy is named "X"; the map makes it synTE. A .txt needs the format.
    ann = tmp_path / "copies.txt"
    ann.write_text("chr1\t19900\t19970\tX\t0\t+\n")
    fmap = tmp_path / "map.tsv"
    fmap.write_text("X\tsynTE\n")
    _, sites = _place_with_bed(tmp_path, ann, "--ref-te-annotation-format", "bed",
                               "--family-map", str(fmap))  # fmt: skip
    assert [s.call.filters for s in sites] == [(FilterReason.REF_TE_BOUNDARY,)]


@pytest.mark.parametrize(("extra", "filters"), [
    ([], ()),                                          # Satellite copy skipped
    (["--include-non-te"], (FilterReason.REF_TE_BOUNDARY,)),
])  # fmt: skip
def test_lr_place_ref_te_non_te_class_needs_include_flag(
    tmp_path: Path, extra: list[str], filters: tuple
) -> None:
    gff = tmp_path / "copies.gff3"
    gff.write_text("chr1\tRM\tr\t19901\t19970\t.\t+\t.\t"
                   "ID=c1;Name=synTE;Class=Satellite\n")  # fmt: skip
    _, sites = _place_with_bed(tmp_path, gff, *extra)
    assert [s.call.filters for s in sites] == [filters]


def test_lr_place_records_family_map_and_non_te_in_metadata(tmp_path: Path) -> None:
    bed = _ref_bed(tmp_path, "chr1\t19900\t19970\tsynTE\t0\t+")
    meta, _ = _place_with_bed(tmp_path, bed)
    assert (meta["ref_te_family_map_sha256"], meta["ref_te_include_non_te"]) == (
        "none", "no")  # fmt: skip
    fmap = tmp_path / "map.tsv"
    fmap.write_text("X\tsynTE\n")
    other = tmp_path / "b"
    other.mkdir()
    meta, _ = _place_with_bed(other, bed, "--family-map", str(fmap),
                              "--include-non-te")  # fmt: skip
    assert (meta["ref_te_family_map_sha256"], meta["ref_te_include_non_te"]) == (
        annotation_sha256(fmap), "yes")  # fmt: skip


def test_lr_place_warns_when_no_site_family_is_annotated(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # The only copy is of family Other; the clip-only synTE site has no
    # same-family copy anywhere.
    caplog.set_level("INFO")
    _place_with_bed(tmp_path, _ref_bed(tmp_path, "chr2\t1\t70\tOther\t0\t+"))
    assert (
        "ref_te_annotation: 0 of 1 site families have a same-family annotated copy"
    ) in caplog.text
    warnings = [r for r in caplog.records if r.levelname == "WARNING"]
    assert [r.getMessage() for r in warnings] == [
        "no site family matches an annotation family; did you pass "
        "--family-map?"]  # fmt: skip


def test_lr_place_no_family_warning_when_a_family_matches(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # A synTE copy on another sequence: the family matches, nothing flagged.
    caplog.set_level("INFO")
    _place_with_bed(tmp_path, _ref_bed(tmp_path, "chr2\t1\t70\tsynTE\t0\t+"))
    assert (
        "ref_te_annotation: 1 of 1 site families have a same-family annotated copy"
    ) in caplog.text
    assert not [r for r in caplog.records if r.levelname == "WARNING"]


def test_lr_place_without_annotation_has_no_ref_te_metadata(tmp_path: Path) -> None:
    out = tmp_path / "o"
    assert main(["lr-place", "--sample", "S", "-o", str(out),
                 *_place_tables(tmp_path)]) == 0  # fmt: skip
    meta, _ = read_sites(out / "S.sites.tsv.gz")
    assert "ref_te_annotation" not in meta
    assert "ref_te_annotation_sha256" not in meta
    assert "ref_te_family_map_sha256" not in meta
    assert "ref_te_include_non_te" not in meta


@pytest.mark.parametrize("extra", [["--ref-te-annotation-format", "bed"],
                                   ["--family-map", "m.tsv"],
                                   ["--include-non-te"]])  # fmt: skip
def test_lr_place_ref_te_options_need_annotation(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, extra: list[str]
) -> None:
    out = tmp_path / "o"
    assert main(["lr-place", "--sample", "S", "-o", str(out),
                 *_place_tables(tmp_path), *extra]) == 1  # fmt: skip
    assert "--ref-te-annotation" in caplog.text
    assert not (out / "S.sites.tsv.gz").exists()


def test_lr_place_missing_ref_te_annotation_fails_before_work(tmp_path: Path) -> None:
    out = tmp_path / "o"
    assert main(["lr-place", "--sample", "S", "-o", str(out),
                 *_place_tables(tmp_path), "--ref-te-annotation",
                 str(tmp_path / "nope.bed")]) == 1  # fmt: skip
    assert _timing(out)[0]["status"] == "FileNotFoundError"
    assert not (out / "S.te_insertions.fa").exists()


def test_lr_place_help_lists_ref_te_options(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["lr-place", "--help"]) == 0
    out = capsys.readouterr().out
    for opt in ("--ref-te-annotation", "--ref-te-annotation-format",
                "--family-map", "--include-non-te"):  # fmt: skip
        assert opt in out


# --- lr-genotype on hand-written tables ------------------------------------------


def _genotype_tables(tmp_path: Path, *, sites_ref: str = "ref",
                     sidecar_ref: str | None = None,
                     skipped: bool = False) -> list[str]:  # fmt: skip
    """One unplaced site at chr1:500 with one clip read; r1 crosses as ref.

    With ``skipped``, a second site at chr1:800 (cluster k3, read r8) whose
    call lr-call filtered: placement ``skipped``.
    """
    clip, other = _clip("c1", "r9", 500), _clip("c2", "r8", 800)
    paths = {k: tmp_path / f"in.{k}.tsv.gz" for k in ("sites", "clusters", "sigs")}
    write_signatures(paths["sigs"], [clip, other], read_type=ReadType.HIFI,
                     reference_id="ref")  # fmt: skip
    write_clusters(paths["clusters"], [_cluster("k2", 500, [clip]),
                                       _cluster("k3", 800, [other])],
                   read_type=ReadType.HIFI, reference_id="ref")  # fmt: skip
    site = Site(
        site_id="ref:chr1:500", call=_lr_call("ref:chr1:500", 500, ("k2",)),
        breakpoint=500, tsd="", placement=Placement.UNPLACED,
        consensus_length=0, insert_length=0, families=("synTE",),
        split_from="", te_sequence="",
    )  # fmt: skip
    sites = [site]
    if skipped:
        call = replace(_lr_call("ref:chr1:800", 800, ("k3",)),
                       filters=(FilterReason.LOW_SUPPORT,))  # fmt: skip
        sites.append(replace(site, site_id="ref:chr1:800", call=call, breakpoint=800,
                             placement=Placement.SKIPPED))  # fmt: skip
    write_sites(paths["sites"], sites, read_type=ReadType.HIFI,
                reference_id=sites_ref, consensus_engine="spoa")  # fmt: skip
    bam = tmp_path / "x.lr.bam"
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    )
    with pysam.AlignmentFile(str(bam), "wb", header=header) as fh:
        seg = pysam.AlignedSegment(header)
        seg.query_name, seg.query_sequence = "r1", "A" * 600
        seg.reference_id, seg.reference_start, seg.mapping_quality = 0, 200, 60
        seg.cigartuples = [(0, 600)]  # 200..800 crosses [400, 600]
        fh.write(seg)
    pysam.index(str(bam))
    if sidecar_ref is not None:
        _write_sidecar(bam, sidecar_ref, "hifi")
    return ["--sites", str(paths["sites"]), "--clusters", str(paths["clusters"]),
            "--signatures", str(paths["sigs"]), "--bam", str(bam)]  # fmt: skip


def test_lr_genotype_on_hand_written_tables(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    caplog.set_level("INFO")
    out = tmp_path / "o"
    # min-depth 2: alt 1 (r9) + ref 1 (r1) = depth 2, AF 0.5 -> heterozygous.
    assert main(["lr-genotype", "--sample", "S", "-o", str(out), "--min-depth",
                 "2", *_genotype_tables(tmp_path, sidecar_ref="ref")]) == 0  # fmt: skip
    meta, genotypes = read_genotypes(out / "S.genotypes.tsv.gz")
    (g,) = list(genotypes)
    assert (meta["consensus_engine"], meta["reference_id"]) == ("spoa", "ref")
    assert (g.site.site_id, g.alt_reads, g.ref_reads, g.allele_fraction,
            g.genotype) == ("ref:chr1:500", 1, 1, 0.5, "heterozygous")  # fmt: skip
    row = _timing(out)[0]
    assert (row["stage"], row["status"], row["records_in"], row["records_out"]) == (
        "lr-genotype", "ok", "1", "1")  # fmt: skip
    assert "genotypes by class: heterozygous 1" in caplog.text
    assert "sidecar" in caplog.text and "matches" in caplog.text


def test_lr_genotype_skips_sites_lr_place_skipped(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, monkeypatch: pytest.MonkeyPatch
) -> None:
    # L7: a skipped site gets a not_genotyped row; only the clusters and
    # signatures of genotyped sites are loaded and handed to genotype_sites.
    caplog.set_level("INFO")
    seen: dict[str, set] = {}
    real = lr_cli.genotype_sites

    def spy(sites, clusters, signature_reads, *a, **kw):
        seen["clusters"], seen["signatures"] = set(clusters), set(signature_reads)
        return real(sites, clusters, signature_reads, *a, **kw)

    monkeypatch.setattr(lr_cli, "genotype_sites", spy)
    out = tmp_path / "o"
    assert main(["lr-genotype", "--sample", "S", "-o", str(out), "--min-depth",
                 "2", *_genotype_tables(tmp_path, skipped=True)]) == 0  # fmt: skip
    assert seen == {"clusters": {"k2"}, "signatures": {"c1"}}
    _, genotypes = read_genotypes(out / "S.genotypes.tsv.gz")
    g, skip = list(genotypes)
    # The genotyped site is unchanged by its skipped neighbour.
    assert (g.site.site_id, g.alt_reads, g.ref_reads, g.allele_fraction,
            g.genotype) == ("ref:chr1:500", 1, 1, 0.5, "heterozygous")  # fmt: skip
    assert (skip.site.site_id, skip.site.placement, skip.alt_reads, skip.ref_reads,
            skip.allele_fraction, skip.genotype) == (
        "ref:chr1:800", Placement.SKIPPED, 0, 0, 0.0, "not_genotyped")  # fmt: skip
    row = _timing(out)[0]
    assert (row["records_in"], row["records_out"]) == ("2", "2")
    assert "lr-genotype: 1 sites to genotype, 1 skipped (not placed)" in caplog.text
    assert "genotypes by class: heterozygous 1, not_genotyped 1" in caplog.text


def test_lr_genotype_refuses_existing_output(tmp_path: Path) -> None:
    out = tmp_path / "o"
    out.mkdir()
    (out / "S.genotypes.tsv.gz").write_bytes(b"old")
    args = ["lr-genotype", "--sample", "S", "-o", str(out), *_genotype_tables(tmp_path)]
    assert main(args) == 1
    assert (out / "S.genotypes.tsv.gz").read_bytes() == b"old"
    assert _timing(out)[0]["status"] == "FileExistsError"


def test_lr_genotype_rejects_mismatched_reference_id(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    args = _genotype_tables(tmp_path, sites_ref="other")
    assert main(["lr-genotype", "--sample", "S", "-o", str(tmp_path / "o"), *args]) == 1
    assert "differs between inputs" in caplog.text
    assert not (tmp_path / "o" / "S.genotypes.tsv.gz").exists()


def test_lr_genotype_rejects_sidecar_mismatch(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    args = _genotype_tables(tmp_path, sidecar_ref="other")
    assert main(["lr-genotype", "--sample", "S", "-o", str(tmp_path / "o"), *args]) == 1
    assert "recorded by lr-align" in caplog.text
    # lr-genotype has no --reference-id: the value comes from the sites table.
    assert "--reference-id" not in caplog.text
    assert f"reference_id 'ref' from {tmp_path / 'in.sites.tsv.gz'}" in caplog.text
    assert not (tmp_path / "o" / "S.genotypes.tsv.gz").exists()


@pytest.mark.parametrize(
    "option",
    [["--error-rate", "0"], ["--error-rate", "0.15"], ["--somatic-af", "0.5"],
     ["--somatic-af", "0.01"], ["--min-depth", "0"], ["--min-mapq", "-1"]],
)  # fmt: skip
def test_lr_genotype_rejects_bad_params(
    option: list[str], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Refused before any input is read.
    def no_read(path):
        raise AssertionError("an input was read")

    monkeypatch.setattr(lr_cli, "read_sites", no_read)
    out = tmp_path / "o"
    args = ["lr-genotype", "--sample", "S", "-o", str(out),
            *_genotype_tables(tmp_path), *option]  # fmt: skip
    assert main(args) == 1
    assert sorted(p.name for p in out.iterdir()) == ["timing.tsv"]
    assert _timing(out)[0]["status"] == "ValueError"


def test_lr_genotype_cram_without_genome_is_refused(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    args = _genotype_tables(tmp_path)
    cram = tmp_path / "x.lr.cram"
    cram.write_bytes(b"not read")
    args[args.index("--bam") + 1] = str(cram)
    out = tmp_path / "o"
    assert main(["lr-genotype", "--sample", "S", "-o", str(out), *args]) == 1
    assert "CRAM input needs --genome" in caplog.text
    assert not (out / "S.genotypes.tsv.gz").exists()


def test_lr_genotype_help_options(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["lr-genotype", "--help"]) == 0
    flat = " ".join(capsys.readouterr().out.split())
    assert "--somatic-af" in flat and "--somatic-max" not in flat
    # argparse may wrap after the hyphen of "lr-".
    assert "lr-signatures --min-mapq" in flat.replace("lr- ", "lr-")


@pytest.mark.parametrize("which", [1, 3, 5, 7])
def test_lr_genotype_missing_input_is_an_error(tmp_path: Path, which: int) -> None:
    args = _genotype_tables(tmp_path)
    args[which] = str(tmp_path / "nope")
    out = tmp_path / "o"
    assert main(["lr-genotype", "--sample", "S", "-o", str(out), *args]) == 1
    assert _timing(out)[0]["status"] == "FileNotFoundError"


# --- input checks -----------------------------------------------------------------


@pytest.mark.parametrize("text", ["", "\n\n", "synTE\nACGT\n", "@r\nACGT\n+\nIIII\n"])
def test_lr_annotate_rejects_non_fasta_library(
    text: str, tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    lib = tmp_path / "lib.fa"
    lib.write_text(text)
    sigs = _two_signatures_60bp_apart(tmp_path / "s.tsv.gz", ReadType.HIFI)
    rc = main(["lr-annotate", "--sample", "S", "-o", str(tmp_path / "o"),
               "--signatures", str(sigs), "--te-library", str(lib)])  # fmt: skip
    assert rc == 1
    assert str(lib) in caplog.text and "FASTA" in caplog.text
    assert _timing(tmp_path / "o")[0]["status"] == "ValueError"


def test_lr_annotate_library_may_start_with_blank_lines(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    lib = tmp_path / "lib.fa"
    lib.write_text("\n  \n>synTE\nACGT\n")
    sigs = _two_signatures_60bp_apart(tmp_path / "s.tsv.gz", ReadType.HIFI)
    monkeypatch.setattr(lr_cli, "annotate_signatures", lambda *a, **k: [])
    assert main(["lr-annotate", "--sample", "S", "-o", str(tmp_path / "o"),
                 "--signatures", str(sigs), "--te-library", str(lib)]) == 0  # fmt: skip


def test_lr_annotate_warns_when_nothing_hits(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    lib = tmp_path / "lib.fa"
    lib.write_text(">synTE\nACGT\n")
    sigs = _two_signatures_60bp_apart(tmp_path / "s.tsv.gz", ReadType.HIFI)

    def fake(signatures, library, *, threads, workdir, stats):  # noqa: ANN001, ANN202
        sigs = list(signatures)
        stats.update(signatures=len(sigs), queries=len(sigs), with_hit=0,
                     without_hit=len(sigs), hits=0)  # fmt: skip
        return [_hit(s, NO_HIT) for s in sigs]

    monkeypatch.setattr(lr_cli, "annotate_signatures", fake)
    assert main(["lr-annotate", "--sample", "S", "-o", str(tmp_path / "o"),
                 "--signatures", str(sigs), "--te-library", str(lib)]) == 0  # fmt: skip
    warnings = [r for r in caplog.records if r.levelname == "WARNING"]
    assert any("no signature" in r.getMessage() and str(lib) in r.getMessage()
               for r in warnings), caplog.text  # fmt: skip


def test_lr_align_bad_sidecar_value_fails_before_any_work(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    out = tmp_path / "o"
    rc = main(["lr-align", "--sample", "S", "-o", str(out),
               "--genome", str(tmp_path / "missing.fa"), "--read-type", "hifi",
               "--reads", str(tmp_path / "missing.fq"),
               "--reference-id", "a\tb"])  # fmt: skip
    assert rc == 1
    assert "tab or newline" in caplog.text
    assert _timing(out)[0]["status"] == "ValueError"  # not FileNotFoundError
    assert sorted(p.name for p in out.iterdir()) == ["timing.tsv"]


def test_write_meta_removes_partial_on_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def boom(self: Path, target: Path) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(Path, "replace", boom)
    path = tmp_path / "S.lr.meta.tsv"
    values = lr_cli._meta_values("ref", ReadType.HIFI, tmp_path / "g.fa")
    with pytest.raises(OSError, match="disk full"):
        lr_cli._write_meta(path, values)
    assert list(tmp_path.iterdir()) == []


def _genome_for_user_bam(tmp_path: Path) -> Path:
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "A" * 1000 + "\n")
    return fa


def test_lr_align_bam_checks_source_sidecar_before_linking(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    fa = _genome_for_user_bam(tmp_path)
    bam = _user_bam(tmp_path, "src.lr.bam")
    _write_sidecar(bam, "other", "hifi")
    out = tmp_path / "o"
    args = ["lr-align", "--sample", "L", "-o", str(out), "--genome", str(fa),
            "--read-type", "hifi", "--bam", str(bam)]  # fmt: skip
    assert main(args) == 1
    assert "'other'" in caplog.text and "'ref'" in caplog.text
    assert sorted(p.name for p in out.iterdir()) == ["timing.tsv"]

    _write_sidecar(bam, "ref", "ont")
    assert main(args) == 1
    _write_sidecar(bam, "ref", "hifi")
    assert main(args) == 0
    assert (out / "L.lr.bam").is_symlink()
    assert _read_meta_file(out / "L.lr.meta.tsv")["reference_id"] == "ref"


def test_sidecar_duplicate_key_is_an_error(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    bam = _user_bam(tmp_path)
    bam.with_suffix(".meta.tsv").write_text(
        "key\tvalue\nreference_id\tref\nreference_id\tother\nread_type\thifi\n"
    )
    rc = main(["lr-signatures", "--sample", "S", "-o", str(tmp_path / "o"),
               "--bam", str(bam), "--read-type", "hifi"])  # fmt: skip
    assert rc == 1
    assert "duplicate key 'reference_id'" in caplog.text
    assert "x.lr.meta.tsv:3" in caplog.text


@pytest.mark.parametrize("kind", ["dangling", "directory"])
def test_sidecar_path_that_is_not_a_file_is_an_error(kind: str, tmp_path: Path) -> None:
    bam = _user_bam(tmp_path)
    meta = bam.with_suffix(".meta.tsv")
    if kind == "dangling":
        meta.symlink_to(tmp_path / "gone.tsv")
    else:
        meta.mkdir()
    rc = main(["lr-signatures", "--sample", "S", "-o", str(tmp_path / "o"),
               "--bam", str(bam), "--read-type", "hifi"])  # fmt: skip
    assert rc == 1
    assert not (tmp_path / "o" / "S.signatures.tsv.gz").exists()


def test_lr_call_rejects_hit_for_unknown_signature(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    stray = TeHit("ghost", "r42", "synTE", "+", 0, 10, 10, 0, 10, 10, 0.99)
    args = _call_tables(tmp_path, extra_hit=stray)
    rc = main(["lr-call", "--sample", "S", "-o", str(tmp_path / "o"), *args])
    assert rc == 1
    assert "unknown signature 'ghost'" in caplog.text and args[5] in caplog.text


@pytest.mark.parametrize("option", [
    ["--min-support", "0"], ["--merge-window", "-1"], ["--min-te-identity", "1.5"],
    ["--min-te-reads-fraction", "-0.1"], ["--min-family-fraction", "2"],
    ["--min-te-coverage", "1.01"], ["--shared-read-window", "-1"],
])  # fmt: skip
def test_lr_call_rejects_bad_params(option: list[str], tmp_path: Path) -> None:
    out = tmp_path / "o"
    rc = main(["lr-call", "--sample", "S", "-o", str(out), *_call_tables(tmp_path),
               *option])  # fmt: skip
    assert rc == 1
    assert _timing(out)[0]["status"] == "ValueError"
    assert not (out / "S.calls.tsv.gz").exists()


def test_shared_read_window_defaults_agree() -> None:
    """CallParams, lr-call, run-all and nextflow.config share one default."""
    import argparse
    import re

    from RelocaTE3 import cli as top
    from RelocaTE3.longread.call import CallParams
    from RelocaTE3.longread.cli import _menu_lr_call

    params = CallParams(min_support=1, min_te_identity=0.8, merge_window=0)
    lr_call = argparse.ArgumentParser()
    _menu_lr_call(lr_call)
    run_all = argparse.ArgumentParser()
    top._menu_run_all(run_all)
    config = (Path(__file__).resolve().parent.parent / "nextflow.config").read_text()
    (nf,) = re.findall(r"^\s*shared_read_window\s*=\s*(\d+)\s*$", config, re.M)
    defaults = {
        "CallParams": params.shared_read_window,
        "lr-call": lr_call.get_default("shared_read_window"),
        "run-all": run_all.get_default("shared_read_window"),
        "nextflow.config": int(nf),
    }
    assert set(defaults.values()) == {500_000}, defaults
