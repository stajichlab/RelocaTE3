"""Long-read versioned TSV.gz tables: signatures, clusters, TE hits, calls,
sites and genotypes."""

from __future__ import annotations

import gzip
from dataclasses import replace
from pathlib import Path

import pytest

from RelocaTE3.longread.model import (
    NO_HIT, Call, CallTier, ClipSide, Cluster, FilterReason, Genotype, Locus,
    Placement, ReadType, Signature, SignatureKind, Site, TeHit,
)  # fmt: skip
from RelocaTE3.longread.tables import (
    CALL_COLUMNS, CLUSTER_COLUMNS, GENOTYPE_COLUMNS, SIGNATURE_COLUMNS,
    SITE_COLUMNS, read_calls, read_clusters, read_genotypes, read_signatures,
    read_sites, read_te_hits, write_calls, write_clusters, write_genotypes,
    write_signatures, write_sites, write_te_hits,
)  # fmt: skip

REF = "msu7"


def _signatures() -> list[Signature]:
    return [
        Signature(
            "s1", SignatureKind.INS, Locus(REF, "Chr3", 100, 100, "+"), 500,
            ClipSide.NONE, "r1", 10, 510, 60, "ACGT" * 5, "GGCC", "TTAA",
        ),
        Signature(
            "s2", SignatureKind.SPLIT_INS, Locus(REF, "Chr3", 105, 105, "-"),
            800, ClipSide.NONE, "r2", 200, 1000, 0, "", "AC", "",
        ),
        Signature(
            "s3", SignatureKind.CLIP, Locus(REF, "Chr3", 98, 98, "+"), 300,
            ClipSide.LEFT, "r3", 0, 300, 42, "TTTT", "", "GA",
        ),
    ]  # fmt: skip


def _clusters() -> list[Cluster]:
    return [
        Cluster(
            "c1", Locus(REF, "Chr3", 100, 100, "+"), 3, 1, 1, 1, 0,
            (500, 800, 300), ("s1", "s2", "s3"),
        ),
        Cluster(
            "c2", Locus(REF, "Chr3", 5000, 5000, "-"), 1, 0, 0, 0, 1,
            (), ("s9",),
        ),
    ]  # fmt: skip


def _write_raw(path: Path, lines: list[str]) -> Path:
    with gzip.open(path, "wt") as fh:
        fh.write("".join(line + "\n" for line in lines))
    return path


def _schema_line(schema: str, version: str = "v1") -> str:
    return f"#relocate3:{schema}\t{version}\tread_type=ont\treference_id={REF}"


def test_signatures_round_trip_and_metadata(tmp_path):
    path = tmp_path / "sigs.tsv.gz"
    n = write_signatures(
        path, iter(_signatures()), read_type=ReadType.ONT, reference_id=REF
    )
    assert n == 3
    assert path.exists()
    assert not Path(f"{path}.partial").exists()
    meta, rows = read_signatures(path)
    assert meta == {"schema": "lr-signatures", "version": "1",
                    "read_type": "ont", "reference_id": REF}  # fmt: skip
    got = list(rows)
    assert got == _signatures()
    assert got[0].clip_side is ClipSide.NONE
    assert got[2].kind is SignatureKind.CLIP


def test_signature_file_layout(tmp_path):
    path = tmp_path / "sigs.tsv.gz"
    write_signatures(path, _signatures(), read_type=ReadType.HIFI,
                     reference_id=REF)  # fmt: skip
    with gzip.open(path, "rt") as fh:
        lines = fh.read().split("\n")
    assert lines[0] == (
        f"#relocate3:lr-signatures\tv1\tread_type=hifi\treference_id={REF}"
    )
    assert lines[1] == "\t".join(SIGNATURE_COLUMNS)
    assert lines[3].split("\t")[-1] == ""  # empty right_flank kept
    assert lines[-1] == ""  # file ends with a newline


def test_clusters_round_trip(tmp_path):
    path = tmp_path / "clusters.tsv.gz"
    n = write_clusters(path, _clusters(), read_type=ReadType.ONT,
                       reference_id=REF)  # fmt: skip
    assert n == 2
    assert not Path(f"{path}.partial").exists()
    meta, rows = read_clusters(path)
    assert meta["schema"] == "lr-clusters"
    assert meta["version"] == "1"
    got = list(rows)
    assert got == _clusters()
    assert got[1].insert_lengths == ()
    with gzip.open(path, "rt") as fh:
        assert fh.read().split("\n")[1] == "\t".join(CLUSTER_COLUMNS)


def test_existing_output_refused(tmp_path):
    path = tmp_path / "sigs.tsv.gz"
    path.write_text("keep me")
    with pytest.raises(FileExistsError):
        write_signatures(path, _signatures(), read_type=ReadType.ONT,
                         reference_id=REF)  # fmt: skip
    assert path.read_text() == "keep me"
    assert not Path(f"{path}.partial").exists()


def test_wrong_schema_rejected(tmp_path):
    path = tmp_path / "clusters.tsv.gz"
    write_clusters(path, _clusters(), read_type=ReadType.ONT,
                   reference_id=REF)  # fmt: skip
    with pytest.raises(ValueError, match="schema"):
        read_signatures(path)


def test_unknown_version_rejected(tmp_path):
    path = _write_raw(
        tmp_path / "v2.tsv.gz",
        [_schema_line("lr-signatures", "v2"), "\t".join(SIGNATURE_COLUMNS)],
    )
    with pytest.raises(ValueError, match="version"):
        read_signatures(path)


def test_altered_header_rejected(tmp_path):
    cols = list(CLUSTER_COLUMNS)
    cols[3] = "begin"
    path = _write_raw(
        tmp_path / "hdr.tsv.gz", [_schema_line("lr-clusters"), "\t".join(cols)]
    )
    with pytest.raises(ValueError, match="header"):
        read_clusters(path)


def test_short_row_rejected(tmp_path):
    row = "\t".join(["c1", REF, "Chr3", "1", "1", "+", "1"])
    path = _write_raw(
        tmp_path / "short.tsv.gz",
        [_schema_line("lr-clusters"), "\t".join(CLUSTER_COLUMNS), row],
    )
    _, rows = read_clusters(path)
    with pytest.raises(ValueError, match="fields"):
        list(rows)


def test_failed_write_leaves_nothing(tmp_path):
    path = tmp_path / "sigs.tsv.gz"

    def gen():
        yield _signatures()[0]
        raise RuntimeError("boom")

    with pytest.raises(RuntimeError, match="boom"):
        write_signatures(path, gen(), read_type=ReadType.ONT, reference_id=REF)
    assert not path.exists()
    assert not Path(f"{path}.partial").exists()


def test_tab_in_field_rejected(tmp_path):
    path = tmp_path / "sigs.tsv.gz"
    bad = Signature(
        "s\t1", SignatureKind.INS, Locus(REF, "Chr3", 1, 1, "+"), 5,
        ClipSide.NONE, "r1", 0, 5, 60, "ACGTA", "", "",
    )  # fmt: skip
    with pytest.raises(ValueError, match="tab or newline"):
        write_signatures(path, [bad], read_type=ReadType.ONT, reference_id=REF)
    assert not path.exists()
    assert not Path(f"{path}.partial").exists()


@pytest.mark.parametrize("sig_id", ["", "r,1:INS:0"])
def test_ambiguous_signature_id_rejected(tmp_path, sig_id):
    path = tmp_path / "sigs.tsv.gz"
    bad = Signature(
        sig_id, SignatureKind.INS, Locus(REF, "Chr3", 1, 1, "+"), 5,
        ClipSide.NONE, "r1", 0, 5, 60, "ACGTA", "", "",
    )  # fmt: skip
    with pytest.raises(ValueError, match="signature_id"):
        write_signatures(path, [bad], read_type=ReadType.ONT, reference_id=REF)
    assert not path.exists()


@pytest.mark.parametrize("ids", [("",), ("s1", "a,b")])
def test_ambiguous_cluster_signature_ids_rejected(tmp_path, ids):
    path = tmp_path / "clusters.tsv.gz"
    bad = Cluster("c1", Locus(REF, "Chr3", 1, 1, "+"), 1, 1, 0, 0, 0, (5,), ids)
    with pytest.raises(ValueError, match="signature_ids"):
        write_clusters(path, [bad], read_type=ReadType.ONT, reference_id=REF)
    assert not path.exists()


@pytest.mark.parametrize(
    ("col", "value"), [("start", "x"), ("kind", "DEL"), ("strand", ".")]
)
def test_bad_row_value_names_line(tmp_path, col, value):
    path = tmp_path / "sigs.tsv.gz"
    write_signatures(path, _signatures(), read_type=ReadType.ONT,
                     reference_id=REF)  # fmt: skip
    with gzip.open(path, "rt") as fh:
        lines = fh.read().split("\n")
    fields = lines[3].split("\t")
    fields[SIGNATURE_COLUMNS.index(col)] = value
    lines[3] = "\t".join(fields)
    bad = _write_raw(tmp_path / "bad.tsv.gz", lines[:-1])
    _, rows = read_signatures(bad)
    with pytest.raises(ValueError, match=r"bad\.tsv\.gz:4: "):
        list(rows)


def test_none_field_rejected(tmp_path):
    path = tmp_path / "sigs.tsv.gz"
    bad = Signature(
        "s1", SignatureKind.INS, Locus(REF, "Chr3", 1, 1, "+"), 5,
        ClipSide.NONE, "r1", 0, 5, 60, None, "", "",  # type: ignore[arg-type]
    )  # fmt: skip
    with pytest.raises(ValueError, match="None"):
        write_signatures(path, [bad], read_type=ReadType.ONT, reference_id=REF)
    assert not path.exists()
    assert not Path(f"{path}.partial").exists()


def _te_hits() -> list[TeHit]:
    return [
        TeHit("s1", "r1", "mPing", "+", 0, 430, 430, 5, 435, 500, 0.9876),
        TeHit("s1", "r1", "Ping", "-", 100, 300, 5341, 200, 400, 500, 0.81),
        TeHit("s2", "r2", NO_HIT, ".", 0, 0, 0, 0, 0, 800, 0.0),
    ]  # fmt: skip


def _calls() -> list[Call]:
    return [
        Call(
            "call1", Locus(REF, "Chr3", 100, 100, "+"), CallTier.SPANNING, (),
            "mPing", "+", 1.0, 0.75, 0.9876, 3, 1, 1, 1, 0, 430, 0.95, 0.9123,
            False, ("c1", "c2"),
        ),
        Call(
            "call2", Locus(REF, "Chr3", 5000, 5000, "+"), CallTier.CLIP_ONLY,
            (FilterReason.NO_TE_HIT, FilterReason.LOW_SUPPORT), NO_HIT, ".",
            0.0, 0.0, 0.0, 1, 0, 0, 0, 1, 0, 0.0, 0.0, True, ("c3",),
        ),
    ]  # fmt: skip


def test_te_hits_round_trip_and_metadata(tmp_path):
    path = tmp_path / "hits.tsv.gz"
    n = write_te_hits(path, iter(_te_hits()), read_type=ReadType.HIFI,
                      reference_id=REF)  # fmt: skip
    assert n == 3
    assert not Path(f"{path}.partial").exists()
    meta, rows = read_te_hits(path)
    assert meta["schema"] == "lr-te-hits"
    assert meta["read_type"] == "hifi"
    assert meta["reference_id"] == REF
    assert list(rows) == _te_hits()


def test_calls_round_trip_and_filter_text(tmp_path):
    path = tmp_path / "calls.tsv.gz"
    n = write_calls(path, _calls(), read_type=ReadType.ONT, reference_id=REF)
    assert n == 2
    meta, rows = read_calls(path)
    assert meta["schema"] == "lr-calls"
    got = list(rows)
    assert got == _calls()
    assert got[0].passed
    assert got[1].filters == (FilterReason.NO_TE_HIT, FilterReason.LOW_SUPPORT)
    with gzip.open(path, "rt") as fh:
        lines = fh.read().split("\n")
    assert lines[1] == "\t".join(CALL_COLUMNS)
    col = CALL_COLUMNS.index("filter")
    assert lines[2].split("\t")[col] == "PASS"
    assert lines[3].split("\t")[col] == "no_te_hit,low_support"


def test_read_calls_rejects_te_hits_file(tmp_path):
    path = tmp_path / "hits.tsv.gz"
    write_te_hits(path, _te_hits(), read_type=ReadType.ONT, reference_id=REF)
    with pytest.raises(ValueError, match="wrong schema"):
        read_calls(path)


def test_ambiguous_call_cluster_ids_rejected(tmp_path):
    path = tmp_path / "calls.tsv.gz"
    good = _calls()[0]
    bad = Call(**{**good.__dict__, "cluster_ids": ("c1", "a,b")})
    with pytest.raises(ValueError, match="cluster_ids"):
        write_calls(path, [bad], read_type=ReadType.ONT, reference_id=REF)
    assert not path.exists()
    assert not Path(f"{path}.partial").exists()


def _sites() -> list[Site]:
    call1, call2 = _calls()
    return [
        Site("site1", call1, 103, "TAA", Placement.CONSENSUS, 436, 430,
             ("mPing",), "", "ACGT"),
        Site("site2", call2, 5000, "", Placement.UNPLACED, 0, 0, (), "", ""),
        Site("site3", call1, 2100, "GCA", Placement.SINGLE_READ, 900, 860,
             ("mPing",), "call1", "NNNN"),
        Site("site4", call1, 120, "ACGTA", Placement.ONE_SIDED, 9000, 8800,
             ("Retro1", "mPing", "Retro1"), "", "ACGTACGT"),
    ]  # fmt: skip


def _blank_te(site: Site) -> Site:
    return Site(**{**site.__dict__, "te_sequence": ""})


def test_sites_round_trip_and_metadata(tmp_path):
    path = tmp_path / "sites.tsv.gz"
    n = write_sites(path, _sites(), read_type=ReadType.ONT_HQ, reference_id=REF,
                    consensus_engine="abpoa")  # fmt: skip
    assert n == 4
    meta, rows = read_sites(path)
    assert meta["schema"] == "lr-sites"
    assert meta["read_type"] == "ont-hq"
    assert meta["reference_id"] == REF
    assert meta["consensus_engine"] == "abpoa"
    assert list(rows) == [_blank_te(s) for s in _sites()]


def test_skipped_site_round_trips(tmp_path):
    # L7: a call filtered by lr-call keeps a row, placement "skipped".
    call1, call2 = _calls()
    site = Site("site9", call2, 5000, "", Placement.SKIPPED, 0, 0, (), "", "")
    path = tmp_path / "sites.tsv.gz"
    write_sites(path, [site], read_type=ReadType.ONT, reference_id=REF,
                consensus_engine="abpoa")  # fmt: skip
    _, rows = read_sites(path)
    (back,) = list(rows)
    assert back == site and back.placement is Placement.SKIPPED
    assert str(Placement.SKIPPED) == "skipped"
    with gzip.open(path, "rt") as fh:
        assert "\tskipped\t" in fh.read().splitlines()[2]


def test_skipped_site_whose_call_passed_is_refused_on_read(tmp_path):
    # L7: lr-genotype reads sites with read_sites; a skipped site whose
    # call passed lr-call (filter PASS) is corrupt and refused clearly.
    _, call2 = _calls()
    site = Site("site9", call2, 5000, "", Placement.SKIPPED, 0, 0, (), "", "")
    path = tmp_path / "sites.tsv.gz"
    write_sites(path, [site], read_type=ReadType.ONT, reference_id=REF,
                consensus_engine="abpoa")  # fmt: skip
    with gzip.open(path, "rt") as fh:
        text = fh.read()
    assert "\tno_te_hit,low_support\t" in text
    bad = tmp_path / "bad.tsv.gz"
    with gzip.open(bad, "wt") as fh:
        fh.write(text.replace("\tno_te_hit,low_support\t", "\tPASS\t"))
    _, rows = read_sites(bad)
    with pytest.raises(ValueError, match="skipped"):
        list(rows)


def test_site_file_layout(tmp_path):
    path = tmp_path / "sites.tsv.gz"
    write_sites(path, _sites(), read_type=ReadType.ONT, reference_id=REF,
                consensus_engine="spoa")  # fmt: skip
    with gzip.open(path, "rt") as fh:
        lines = fh.read().split("\n")
    assert lines[0].endswith("\tconsensus_engine=spoa")
    assert lines[1] == "\t".join(SITE_COLUMNS)
    assert SITE_COLUMNS[1 : 1 + len(CALL_COLUMNS)] == CALL_COLUMNS
    rows = [dict(zip(SITE_COLUMNS, line.split("\t"))) for line in lines[2:6]]
    assert [r["tsd"] for r in rows] == ["TAA", ".", "GCA", "ACGTA"]
    assert [r["tsd_length"] for r in rows] == ["3", "0", "3", "5"]
    assert [r["families"] for r in rows] == ["mPing", ".", "mPing",
                                             "Retro1,mPing,Retro1"]  # fmt: skip
    assert [r["split_from"] for r in rows] == [".", ".", "call1", "."]
    assert [r["placement"] for r in rows] == [
        "consensus", "unplaced", "single_read", "one_sided"]  # fmt: skip
    assert rows[0]["position"] == "100" and rows[0]["breakpoint"] == "103"


def test_sites_extra_metadata_round_trip(tmp_path):
    path = tmp_path / "sites.tsv.gz"
    write_sites(path, _sites(), read_type=ReadType.ONT, reference_id=REF,
                consensus_engine="spoa",
                extra_meta={"ref_te_annotation": "copies.bed",
                            "ref_te_annotation_sha256": "ab" * 32})  # fmt: skip
    meta, rows = read_sites(path)
    assert meta["ref_te_annotation"] == "copies.bed"
    assert meta["ref_te_annotation_sha256"] == "ab" * 32
    assert meta["consensus_engine"] == "spoa"
    assert len(list(rows)) == 4


def test_ref_te_boundary_filter_round_trip(tmp_path):
    site = _sites()[0]
    site = replace(site, call=replace(site.call, filters=(
        FilterReason.DUPLICATE, FilterReason.REF_TE_BOUNDARY)))  # fmt: skip
    path = tmp_path / "sites.tsv.gz"
    write_sites(path, [site], read_type=ReadType.ONT, reference_id=REF,
                consensus_engine="spoa")  # fmt: skip
    with gzip.open(path, "rt") as fh:
        row = dict(zip(SITE_COLUMNS, fh.read().split("\n")[2].split("\t")))
    assert row["filter"] == "duplicate,ref_te_boundary"
    _, rows = read_sites(path)
    assert next(rows).call.filters == site.call.filters


def test_read_sites_requires_consensus_engine(tmp_path):
    good = tmp_path / "good.tsv.gz"
    write_sites(good, _sites()[:1], read_type=ReadType.ONT, reference_id=REF,
                consensus_engine="abpoa")  # fmt: skip
    with gzip.open(good, "rt") as fh:
        lines = fh.read().rstrip("\n").split("\n")
    lines[0] = lines[0].replace("\tconsensus_engine=abpoa", "")
    bad = _write_raw(tmp_path / "bad.tsv.gz", lines)
    with pytest.raises(ValueError, match="consensus_engine"):
        read_sites(bad)


def test_read_sites_rejects_calls_file(tmp_path):
    path = tmp_path / "calls.tsv.gz"
    write_calls(path, _calls(), read_type=ReadType.ONT, reference_id=REF)
    with pytest.raises(ValueError, match="wrong schema"):
        read_sites(path)


@pytest.mark.parametrize("engine", ["", "a\tb", "a\nb"])
def test_bad_consensus_engine_refused(tmp_path, engine):
    path = tmp_path / "sites.tsv.gz"
    with pytest.raises(ValueError):
        write_sites(path, _sites(), read_type=ReadType.ONT, reference_id=REF,
                    consensus_engine=engine)  # fmt: skip
    assert not path.exists()
    assert not Path(f"{path}.partial").exists()


def test_old_tables_have_no_extra_metadata(tmp_path):
    path = tmp_path / "calls.tsv.gz"
    write_calls(path, _calls(), read_type=ReadType.ONT, reference_id=REF)
    meta, _ = read_calls(path)
    assert set(meta) == {"schema", "version", "read_type", "reference_id"}


@pytest.mark.parametrize("field", ["families", "split_from"])
def test_dot_reserved_for_empty_in_sites(tmp_path, field):
    path = tmp_path / "sites.tsv.gz"
    value = (".",) if field == "families" else "."
    bad = Site(**{**_sites()[0].__dict__, field: value})
    with pytest.raises(ValueError, match="reserved"):
        write_sites(path, [bad], read_type=ReadType.ONT, reference_id=REF,
                    consensus_engine="abpoa")  # fmt: skip
    assert not path.exists()


@pytest.mark.parametrize("key", ["read_type", "reference_id", "schema", "version"])
def test_extra_meta_rejects_reserved_key(tmp_path, key):
    from RelocaTE3.longread import tables

    path = tmp_path / "sites.tsv.gz"
    with pytest.raises(ValueError, match="reserved"):
        tables._write_table(path, tables.SITE_SCHEMA, tables.SITE_COLUMNS, _sites(),
                            tables._site_fields, ReadType.ONT, REF,
                            {key: "x"})  # fmt: skip
    assert not path.exists()


def test_duplicate_filter_written_last_and_round_trips(tmp_path):
    path = tmp_path / "sites.tsv.gz"
    call = Call(**{**_calls()[0].__dict__,
                   "filters": (FilterReason.NO_TE_HIT, FilterReason.DUPLICATE)})  # fmt: skip
    site = Site("site1", call, 103, "TAA", Placement.CONSENSUS, 436, 430,
                ("mPing",), "", "")  # fmt: skip
    write_sites(path, [site], read_type=ReadType.HIFI, reference_id=REF,
                consensus_engine="spoa")  # fmt: skip
    with gzip.open(path, "rt") as fh:
        row = fh.read().split("\n")[2].split("\t")
    assert row[SITE_COLUMNS.index("filter")] == "no_te_hit,duplicate"
    _, rows = read_sites(path)
    assert list(rows) == [site]


def _genotypes() -> list[Genotype]:
    site1, site2, site3, site4 = _sites()
    return [
        # 30 alt / 0 ref: AF 1.0; values chosen with at most 4 decimals so
        # they survive the 4 dp text round trip unchanged.
        Genotype(site1, 30, 0, 1.0, 0.8865, 1.0, "homozygous", 12.3456),
        Genotype(site2, 15, 15, 0.5, 0.3315, 0.6685, "heterozygous", 4.5),
        # Depth 0: AF and both bounds 0.0, class "other", margin 0.
        Genotype(site3, 0, 0, 0.0, 0.0, 0.0, "other", 0.0),
        Genotype(site4, 3, 27, 0.1, 0.0346, 0.2562, "somatic_insertion", 0.25),
    ]  # fmt: skip


def test_genotype_columns_extend_site_columns():
    assert GENOTYPE_COLUMNS == (
        *SITE_COLUMNS, "alt_reads", "ref_reads", "allele_fraction", "af_low",
        "af_high", "genotype", "genotype_lr",
    )  # fmt: skip


def test_genotypes_round_trip_and_metadata(tmp_path):
    path = tmp_path / "genotypes.tsv.gz"
    n = write_genotypes(path, iter(_genotypes()), read_type=ReadType.HIFI,
                        reference_id=REF, consensus_engine="abpoa")  # fmt: skip
    assert n == 4
    assert not Path(f"{path}.partial").exists()
    meta, rows = read_genotypes(path)
    assert meta["schema"] == "lr-genotypes"
    assert meta["read_type"] == "hifi"
    assert meta["reference_id"] == REF
    assert meta["consensus_engine"] == "abpoa"
    expected = [
        Genotype(**{**g.__dict__, "site": _blank_te(g.site)}) for g in _genotypes()
    ]
    assert list(rows) == expected


def test_genotype_file_layout(tmp_path):
    path = tmp_path / "genotypes.tsv.gz"
    write_genotypes(path, _genotypes()[:2], read_type=ReadType.ONT,
                    reference_id=REF, consensus_engine="abpoa")  # fmt: skip
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    assert lines[0].split("\t")[:2] == ["#relocate3:lr-genotypes", "v1"]
    assert tuple(lines[1].split("\t")) == GENOTYPE_COLUMNS
    tail = lines[2].split("\t")[len(SITE_COLUMNS) :]
    assert tail == ["30", "0", "1.0000", "0.8865", "1.0000", "homozygous",
                    "12.3456"]  # fmt: skip


def test_not_genotyped_row_round_trips(tmp_path):
    # L7: a site lr-place skipped keeps a genotype row, class
    # "not_genotyped", with 0 counts and 0.0000 fractions (not empty).
    _, call2 = _calls()
    site = Site("site9", call2, 5000, "", Placement.SKIPPED, 0, 0, (), "", "")
    rows_in = [*_genotypes(), Genotype(site, 0, 0, 0.0, 0.0, 0.0, "not_genotyped", 0.0)]
    path = tmp_path / "genotypes.tsv.gz"
    assert write_genotypes(path, rows_in, read_type=ReadType.ONT, reference_id=REF,
                           consensus_engine="abpoa") == 5  # fmt: skip
    _, rows = read_genotypes(path)
    back = list(rows)
    assert back[-1] == rows_in[-1] and back[-1].site.placement is Placement.SKIPPED
    with gzip.open(path, "rt") as fh:
        tail = fh.read().splitlines()[-1].split("\t")[len(SITE_COLUMNS) :]
    assert tail == ["0", "0", "0.0000", "0.0000", "0.0000", "not_genotyped", "0.0000"]


def test_read_genotypes_rejects_sites_file(tmp_path):
    path = tmp_path / "sites.tsv.gz"
    write_sites(path, _sites(), read_type=ReadType.ONT, reference_id=REF,
                consensus_engine="abpoa")  # fmt: skip
    with pytest.raises(ValueError, match="wrong schema"):
        read_genotypes(path)
