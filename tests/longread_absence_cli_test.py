"""lr-absence: reference-TE absence from a long-read BAM (L5b).

Option and refusal tests use a small pysam BAM; the end-to-end tests align
reads from a synthetic sample genome with the real minimap2 and samtools
(lr-align) and run lr-absence on the result. Expected rows are worked by
hand in the comments (0-based, end exclusive).
"""

from __future__ import annotations

import csv
import random
import subprocess
from pathlib import Path

import pysam
import pytest

from RelocaTE3.cli import main
from RelocaTE3.longread.model import ReadType
from RelocaTE3.longread.refte import annotation_sha256
from RelocaTE3.longread.tables import read_ref_absences
from tests.longread_align_test import HAVE_TOOLS

needs_tools = pytest.mark.skipif(not HAVE_TOOLS, reason="minimap2/samtools not on PATH")

M, D = 0, 2  # pysam CIGAR op codes
HELP = ("Long reads, reference-TE absence: annotated copies missing from the "
        "sample (separate from the 8 insertion stages)")  # fmt: skip


def _timing(outdir: Path) -> list[dict[str, str]]:
    with (outdir / "timing.tsv").open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_bam(path: Path, dels: list[tuple[int, int]], n: int = 6) -> Path:
    """``n`` reads per deletion ``(start, end)``, each 2000M<del>D2000M."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "Chr3", "LN": 20000}]}  # fmt: skip
    segs = []
    with pysam.AlignmentFile(str(path), "wb", header=header) as fh:
        for k, (start, end) in enumerate(dels):
            for i in range(n):
                a = pysam.AlignedSegment(fh.header)
                a.query_name = f"d{k}r{i}"
                a.reference_id = 0
                a.reference_start = start - 2000
                a.mapping_quality = 60
                a.cigartuples = [(M, 2000), (D, end - start), (M, 2000)]
                a.query_sequence = "A" * 4000
                segs.append(a)
        for a in sorted(segs, key=lambda s: s.reference_start):
            fh.write(a)
    pysam.index(str(path))
    return path


def _sidecar(bam: Path, read_type: str = "hifi", reference_id: str = "ref") -> None:
    bam.with_suffix(".meta.tsv").write_text(
        f"key\tvalue\nreference_id\t{reference_id}\nread_type\t{read_type}\n"
        "genome\t/x.fa\n"
    )


def _bed(path: Path, rows: list[str]) -> Path:
    path.write_text("".join(r + "\n" for r in rows))
    return path


def _inputs(tmp_path: Path) -> tuple[Path, Path]:
    # Copies: c1 Gypsy1 [5000, 7000), c2 Copia1 [12000, 13000); reads delete
    # both exactly.
    bam = _write_bam(tmp_path / "s.lr.bam", [(5000, 7000), (12000, 13000)])
    bed = _bed(tmp_path / "copies.bed", ["Chr3\t5000\t7000\tGypsy1\t0\t+",
                                         "Chr3\t12000\t13000\tCopia1\t0\t-"])  # fmt: skip
    return bam, bed


def _args(tmp_path: Path, bam: Path, bed: Path, *extra: str) -> list[str]:
    return ["lr-absence", "--sample", "S", "-o", str(tmp_path / "o"),
            "--bam", str(bam), "--annotation", str(bed), *extra]  # fmt: skip


def _rows(tmp_path: Path, sample: str = "S"):
    meta, rows = read_ref_absences(tmp_path / "o" / f"{sample}.ref_absence.tsv.gz")
    return meta, list(rows)


# --- help -------------------------------------------------------------------


def test_help_lists_lr_absence(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["--help"]) == 0
    flat = " ".join(capsys.readouterr().out.split())
    assert "lr-absence" in flat
    assert HELP in flat
    assert "Long reads, 8/8: export" in flat  # insertion numbering kept


def test_lr_absence_help(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["lr-absence", "--help"]) == 0
    out = capsys.readouterr().out
    assert "usage: relocaTE3 lr-absence" in out
    for opt in (
        "--annotation-format",
        "--family-map",
        "--families",
        "--max-del",
        "--min-overlap",
        "--cluster-window",
        "--flank",
        "--somatic-af",
        "--include-non-te",
        "--min-unannotated-support",
    ):
        assert opt in out


# --- options and refusals -----------------------------------------------------


def test_lr_absence_writes_rows_with_sidecar_defaults(tmp_path: Path) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam, "ont", "rice")
    assert main(_args(tmp_path, bam, bed)) == 0
    meta, rows = _rows(tmp_path)
    assert (meta["read_type"], meta["reference_id"]) == ("ont", "rice")
    assert meta["annotation"] == "copies.bed"
    assert meta["annotation_sha256"] == annotation_sha256(bed)
    # 6 alt reads, 0 ref reads each -> homozygous.
    assert [(r.copy_id, r.del_start, r.del_end, r.alt_reads, r.ref_reads,
             r.genotype) for r in rows] == [
        ("Chr3:5001-7000:Gypsy1", 5000, 7000, 6, 0, "homozygous"),
        ("Chr3:12001-13000:Copia1", 12000, 13000, 6, 0, "homozygous"),
    ]  # fmt: skip
    (row,) = _timing(tmp_path / "o")
    assert (row["stage"], row["status"]) == ("lr-absence", "ok")
    # 12 evidence records (6 reads x 2 deletions) in, 2 rows out.
    assert (row["records_in"], row["records_out"]) == ("12", "2")


def test_lr_absence_merges_clusters_of_one_copy(tmp_path: Path) -> None:
    # Six reads delete [5000, 7000) and six [5200, 7000): starts 200 apart
    # (> the hifi window 50), so two clusters; both match copy c1 [5000,
    # 7000) (overlap 1.0 and 0.9). One row: alt 12, span of the larger
    # cluster (tie on reads -> larger overlap -> [5000, 7000)).
    bam = _write_bam(tmp_path / "s.lr.bam", [(5000, 7000), (5200, 7000)])
    bed = _bed(tmp_path / "copies.bed", ["Chr3\t5000\t7000\tGypsy1\t0\t+"])
    _sidecar(bam)
    assert main(_args(tmp_path, bam, bed)) == 0
    _, rows = _rows(tmp_path)
    assert [(r.copy_id, r.del_start, r.del_end, r.alt_reads, r.alt_reads_raw,
             r.n_cigar) for r in rows] == [
        ("Chr3:5001-7000:Gypsy1", 5000, 7000, 12, 12, 12)]  # fmt: skip


def test_lr_absence_family_filter(tmp_path: Path) -> None:
    # Only Gypsy1 is kept; the Copia1 deletion matches an annotated copy of
    # another family, so it is dropped, not reported as unannotated.
    bam, bed = _inputs(tmp_path)
    _sidecar(bam)
    assert main(_args(tmp_path, bam, bed, "--families", "Gypsy1")) == 0
    _, rows = _rows(tmp_path)
    assert [(r.family, r.genotype) for r in rows] == [("Gypsy1", "homozygous")]


def test_lr_absence_family_map(tmp_path: Path) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam)
    fmap = tmp_path / "fam.tsv"
    fmap.write_text("Gypsy1\tGYPSY\nCopia1\tCOPIA\n")
    assert main(_args(tmp_path, bam, bed, "--family-map", str(fmap),
                      "--families", "COPIA")) == 0  # fmt: skip
    _, rows = _rows(tmp_path)
    assert [(r.name, r.family) for r in rows] == [("Copia1", "COPIA")]


def _gff_satellite(tmp_path: Path) -> Path:
    # Same copies as _inputs, as GFF3 (1-based): c1 Gypsy1 LTR/Gypsy, c2 a
    # Satellite copy.
    path = tmp_path / "copies.gff3"
    path.write_text(
        "##gff-version 3\n"
        "Chr3\tRM\tr\t5001\t7000\t.\t+\t.\tID=c1;Name=Gypsy1;Class=LTR/Gypsy\n"
        "Chr3\tRM\tr\t12001\t13000\t.\t-\t.\tID=c2;Name=CentO;Class=Satellite\n"
    )
    return path


def test_lr_absence_skips_non_te_copies_by_default(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # The deletion over the Satellite copy matches it and is dropped (as a
    # --families miss is), not reported as an unannotated deletion.
    bam, _ = _inputs(tmp_path)
    _sidecar(bam)
    gff = _gff_satellite(tmp_path)
    caplog.set_level("INFO")
    assert main(_args(tmp_path, bam, gff)) == 0
    _, rows = _rows(tmp_path)
    assert [(r.copy_id, r.genotype) for r in rows] == [("c1", "homozygous")]
    assert "1 non-TE copies (Simple_repeat, Satellite, RNA classes ...)" in caplog.text


def test_lr_absence_include_non_te(tmp_path: Path) -> None:
    bam, _ = _inputs(tmp_path)
    _sidecar(bam)
    gff = _gff_satellite(tmp_path)
    assert main(_args(tmp_path, bam, gff, "--include-non-te")) == 0
    _, rows = _rows(tmp_path)
    assert [(r.copy_id, r.genotype) for r in rows] == [
        ("c1", "homozygous"), ("c2", "homozygous")]  # fmt: skip


def test_lr_absence_nested_non_te_copy_gives_te_row_only(tmp_path: Path) -> None:
    # One deletion [5000, 7000) matches the Gypsy1 copy c1 [5000, 7000)
    # (overlap 1.0) and a nested Satellite copy c2 [5100, 6900) (overlap
    # 1800 / 2000 = 0.9 >= 0.8): both match; the non-TE match is dropped by
    # default, so only the TE row is written.
    bam = _write_bam(tmp_path / "s.lr.bam", [(5000, 7000)])
    _sidecar(bam)
    gff = tmp_path / "copies.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "Chr3\tRM\tr\t5001\t7000\t.\t+\t.\tID=c1;Name=Gypsy1;Class=LTR/Gypsy\n"
        "Chr3\tRM\tr\t5101\t6900\t.\t+\t.\tID=c2;Name=CentO;Class=Satellite\n"
    )
    assert main(_args(tmp_path, bam, gff)) == 0
    _, rows = _rows(tmp_path)
    assert [(r.copy_id, r.genotype) for r in rows] == [("c1", "homozygous")]
    # With --include-non-te both copies are reported from the one deletion.
    out2 = tmp_path / "two"
    out2.mkdir()
    assert main(_args(out2, bam, gff, "--include-non-te")) == 0
    _, rows = _rows(out2)
    assert [r.copy_id for r in rows] == ["c1", "c2"]


@pytest.mark.parametrize(("read_type", "n", "extra", "kept"), [
    ("hifi", 1, [], False),     # hifi default min support 2
    ("hifi", 3, [], True),
    ("ont", 2, [], False),      # ont default 3
    ("hifi", 1, ["--min-unannotated-support", "1"], True),
])  # fmt: skip
def test_lr_absence_min_unannotated_support(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, read_type: str, n: int,
    extra: list[str], kept: bool,
) -> None:  # fmt: skip
    # n reads delete [9000, 10000), which no copy matches.
    bam = _write_bam(tmp_path / "s.lr.bam", [(9000, 10000)], n=n)
    _sidecar(bam, read_type)
    bed = _bed(tmp_path / "copies.bed", ["Chr3\t5000\t7000\tGypsy1\t0\t+"])
    caplog.set_level("INFO")
    assert main(_args(tmp_path, bam, bed, *extra)) == 0
    _, rows = _rows(tmp_path)
    if kept:
        # L7: not genotyped (0 alt/ref reads), the reads in alt_reads_raw.
        assert [(r.copy_id, r.alt_reads, r.alt_reads_raw, r.ref_reads,
                 r.genotype) for r in rows] == [
            (".", 0, n, 0, "unannotated_deletion")]  # fmt: skip
        assert "'unannotated_dropped': 0" in caplog.text
        assert (
            "genotyped 0 copy rows, 1 unannotated deletion rows not genotyped"
        ) in caplog.text
    else:
        assert rows == []
        assert "'unannotated_dropped': 1" in caplog.text


def test_lr_absence_records_family_options_in_metadata(tmp_path: Path) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam)
    assert main(_args(tmp_path, bam, bed)) == 0
    meta, _ = _rows(tmp_path)
    assert (meta["families"], meta["family_map_sha256"],
            meta["include_non_te"]) == ("all", "none", "no")  # fmt: skip
    # L7: unannotated deletions are not genotyped (zero counts, not measured).
    assert meta["unannotated_genotyped"] == "no"
    fmap = tmp_path / "fam.tsv"
    fmap.write_text("Gypsy1\tGYPSY\nCopia1\tCOPIA\n")
    out2 = tmp_path / "two"
    out2.mkdir()
    assert main(_args(out2, bam, bed, "--family-map", str(fmap), "--families",
                      "GYPSY, COPIA", "--include-non-te")) == 0  # fmt: skip
    meta, _ = _rows(out2)
    assert (meta["families"], meta["family_map_sha256"],
            meta["include_non_te"]) == (
        "COPIA,GYPSY", annotation_sha256(fmap), "yes")  # fmt: skip


@pytest.mark.parametrize("index", [".bam.bai", ".bai"])
def test_lr_absence_needs_bam_index(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, index: str
) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam)
    made = Path(str(bam) + ".bai")
    if index == ".bai":
        made.rename(bam.with_suffix(".bai"))
        assert main(_args(tmp_path, bam, bed)) == 0  # x.bai is found too
        bam.with_suffix(".bai").unlink()
    else:
        made.unlink()
    assert main(_args(tmp_path / "n", bam, bed)) == 1
    assert "has no index (.bai, .csi or .crai)" in caplog.text
    assert "samtools index" in caplog.text
    (row,) = _timing(tmp_path / "n" / "o")
    assert row["status"] == "ValueError"
    assert not (tmp_path / "n" / "o" / "S.ref_absence.tsv.gz").exists()


def test_lr_absence_refuses_existing_output(tmp_path: Path) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam)
    assert main(_args(tmp_path, bam, bed)) == 0
    assert main(_args(tmp_path, bam, bed)) == 1
    assert _timing(tmp_path / "o")[1]["status"] == "FileExistsError"


def test_lr_absence_refuses_existing_partial(tmp_path: Path) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam)
    (tmp_path / "o").mkdir()
    (tmp_path / "o" / "S.ref_absence.tsv.gz.partial").write_text("")
    assert main(_args(tmp_path, bam, bed)) == 1
    assert _timing(tmp_path / "o")[0]["status"] == "FileExistsError"


@pytest.mark.parametrize(
    ("extra", "message"),
    [
        (["--error-rate", "0.3"], "error_rate"),
        (["--min-depth", "0"], "min_depth"),
        (["--min-mapq", "-1"], "min_mapq"),
        (["--min-del", "0"], "--min-del"),
        (["--max-del", "40"], "--max-del"),
        (["--min-overlap", "0"], "--min-overlap"),
        (["--min-overlap", "1.5"], "--min-overlap"),
        (["--cluster-window", "-1"], "--cluster-window"),
        (["--flank", "-1"], "--flank"),
        (["--families", " , "], "--families"),
        (["--min-unannotated-support", "0"], "--min-unannotated-support"),
    ],
)
def test_lr_absence_bad_params_refused_before_reading(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, extra: list[str],
    message: str,
) -> None:  # fmt: skip
    # The BAM and annotation do not exist: a parameter error comes first.
    args = _args(tmp_path, tmp_path / "nope.bam", tmp_path / "nope.bed", *extra)
    assert main(args) == 1
    assert message in caplog.text
    assert "not found" not in caplog.text
    assert _timing(tmp_path / "o")[0]["status"] == "ValueError"


def test_lr_absence_sidecar_mismatch(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam, "hifi", "ref")
    assert main(_args(tmp_path, bam, bed, "--read-type", "ont")) == 1
    assert ("--read-type 'ont' differs from read_type 'hifi' recorded by "
            "lr-align") in caplog.text  # fmt: skip
    assert main(_args(tmp_path, bam, bed, "--reference-id", "other")) == 1
    assert ("--reference-id 'other' differs from reference_id 'ref' recorded "
            "by lr-align") in caplog.text  # fmt: skip
    assert not (tmp_path / "o" / "S.ref_absence.tsv.gz").exists()


def test_lr_absence_sidecar_agreeing_options_accepted(tmp_path: Path) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam, "hifi", "ref")
    assert main(_args(tmp_path, bam, bed, "--read-type", "hifi",
                      "--reference-id", "ref")) == 0  # fmt: skip


def test_lr_absence_no_sidecar_needs_read_type(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    bam, bed = _inputs(tmp_path)
    assert main(_args(tmp_path, bam, bed, "--reference-id", "ref")) == 1
    assert "--read-type" in caplog.text and "no sidecar" in caplog.text
    caplog.clear()
    assert main(_args(tmp_path, bam, bed, "--read-type", "hifi")) == 1
    assert "--reference-id" in caplog.text and "no sidecar" in caplog.text
    assert main(_args(tmp_path, bam, bed, "--read-type", "hifi",
                      "--reference-id", "ref")) == 0  # fmt: skip
    meta, _ = _rows(tmp_path)
    assert (meta["read_type"], meta["reference_id"]) == ("hifi", "ref")


def test_lr_absence_cluster_window_default_from_read_type(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    bam, bed = _inputs(tmp_path)
    _sidecar(bam, "ont")
    with caplog.at_level("INFO"):
        assert main(_args(tmp_path, bam, bed)) == 0
    assert f"cluster window {ReadType.ONT.default_cluster_window} bp" in caplog.text


# --- end to end (minimap2 + samtools) ---------------------------------------

REF_LEN = 30_000
COPY = (12_000, 14_000)  # the annotated 2 kb TE copy
FREE = (20_000, 21_000)  # a 1 kb region with no annotation


def _random_seq(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq: str, rate: float, rng: random.Random) -> str:
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def _spanning_reads(genome: str, left: int, right: int, n: int, prefix: str,
                    rng: random.Random) -> list[tuple[str, str]]:  # fmt: skip
    """``n`` reads 6-8 kb holding ``[left - 1500, right + 1500)`` of ``genome``;
    every third read gets 1% substitutions."""
    reads = []
    for i in range(n):
        length = rng.randint(6000, 8000)
        lo, hi = right + 1500 - length, left - 1500
        start = rng.randint(lo, hi)
        seq = genome[start : start + length]
        if i % 3 == 0:
            seq = _mutate(seq, 0.01, rng)
        reads.append((f"{prefix}{i}", seq))
    return reads


def _fastq(path: Path, reads: list[tuple[str, str]]) -> Path:
    with path.open("w") as fh:
        for name, seq in reads:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")
    return path


def _e2e(tmp_path: Path, deleted: tuple[int, int], n_alt: int, n_ref: int,
         *, cram: bool = False):  # fmt: skip
    """Align reads from a sample genome missing ``deleted`` (and ``n_ref``
    reads from the reference across the copy), then run lr-absence (on a
    CRAM made from the BAM with ``cram``; its sidecar is the BAM's)."""
    rng = random.Random(7)
    ref = _random_seq(REF_LEN, rng)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">Chr1\n{ref}\n")
    bed = _bed(tmp_path / "copies.bed",
               [f"Chr1\t{COPY[0]}\t{COPY[1]}\tGypsy1_LTR\t0\t+"])  # fmt: skip
    sample = ref[: deleted[0]] + ref[deleted[1] :]
    # In the sample genome the junction is at deleted[0]; reads hold 1.5 kb
    # on each side of it.
    reads = _spanning_reads(sample, deleted[0], deleted[0], n_alt, "alt", rng)
    reads += _spanning_reads(ref, *COPY, n_ref, "ref", rng)
    fq = _fastq(tmp_path / "reads.fq", reads)
    out = tmp_path / "o"
    assert main(["lr-align", "--sample", "S", "-o", str(out), "--genome", str(fa),
                 "--read-type", "hifi", "--reads", str(fq)]) == 0  # fmt: skip
    aln, extra = out / "S.lr.bam", []
    if cram:
        aln = out / "S.lr.cram"  # sidecar S.lr.meta.tsv, as for the BAM
        subprocess.run(["samtools", "view", "-C", "-T", str(fa), "-o", str(aln),
                        str(out / "S.lr.bam")], check=True)  # fmt: skip
        subprocess.run(["samtools", "index", str(aln)], check=True)
        extra = ["--genome", str(fa)]
    assert main(["lr-absence", "--sample", "S", "-o", str(out),
                 "--bam", str(aln), "--annotation", str(bed), *extra]) == 0  # fmt: skip
    return _rows(tmp_path)


@needs_tools
def test_e2e_homozygous_absence(tmp_path: Path) -> None:
    meta, rows = _e2e(tmp_path, COPY, n_alt=10, n_ref=0)
    assert (meta["read_type"], meta["reference_id"]) == ("hifi", "ref")
    (row,) = rows
    assert row.copy_id == "Chr1:12001-14000:Gypsy1_LTR"
    assert row.genotype == "homozygous"
    assert row.alt_reads >= 8 and row.ref_reads == 0
    assert abs(row.del_start - COPY[0]) <= 10 and abs(row.del_end - COPY[1]) <= 10


@needs_tools
def test_e2e_homozygous_absence_from_cram(tmp_path: Path) -> None:
    meta, rows = _e2e(tmp_path, COPY, n_alt=10, n_ref=0, cram=True)
    assert (meta["read_type"], meta["reference_id"]) == ("hifi", "ref")
    (row,) = rows
    assert row.copy_id == "Chr1:12001-14000:Gypsy1_LTR"
    assert row.genotype == "homozygous"
    assert row.alt_reads >= 8 and row.ref_reads == 0
    assert abs(row.del_start - COPY[0]) <= 10 and abs(row.del_end - COPY[1]) <= 10


@needs_tools
def test_e2e_heterozygous_absence(tmp_path: Path) -> None:
    _, rows = _e2e(tmp_path, COPY, n_alt=5, n_ref=5)
    (row,) = rows
    assert row.copy_id == "Chr1:12001-14000:Gypsy1_LTR"
    assert row.genotype == "heterozygous"
    assert row.alt_reads >= 4 and row.ref_reads >= 4


@needs_tools
def test_e2e_unannotated_deletion(tmp_path: Path) -> None:
    _, rows = _e2e(tmp_path, FREE, n_alt=10, n_ref=0)
    (row,) = rows
    assert (row.copy_id, row.genotype) == (".", "unannotated_deletion")
    # L7: not genotyped; the deletion's reads are in alt_reads_raw.
    assert (row.alt_reads, row.ref_reads, row.allele_fraction) == (0, 0, 0.0)
    assert row.alt_reads_raw >= 8
    assert abs(row.del_start - FREE[0]) <= 10 and abs(row.del_end - FREE[1]) <= 10
