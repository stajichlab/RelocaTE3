"""Tests for the long-read reference TE annotation reader (``longread/refte.py``)."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pytest

from RelocaTE3.longread.refte import (
    RefCopy,
    annotation_sha256,
    is_non_te,
    read_annotation,
    read_family_map,
    write_bed,
)

# RepeatMasker .out: header lines, then one forward and one complement copy.
# Forward: Chr1 101..200 (1-based inclusive) -> [100, 200).
# Complement: Chr2 1001..1430 -> [1000, 1430), strand '-'.
RM_TEXT = """\
   SW   perc perc perc  query      position in query           matching       repeat              position in  repeat
score   div. del. ins.  sequence    begin     end    (left)    repeat         class/family         begin  end (left)   ID

  1000   1.0  0.0  0.0  Chr1          101      200 (9800) +  mPing          DNA/MITE                 1  100    (0)      1
  2000   2.0  0.0  0.0  Chr2         1001     1430 (8570) C  Copia2_LTR      LTR/Copia              (0)  430      1      2
"""

GFF_TEXT = """\
##gff-version 3
# a comment
Chr1\tRepeatMasker\tdispersed_repeat\t94\t366\t1234\t+\t.\tID=TE110448;Target=TYPEU4 94 366;Class=DNA
Chr1\tRepeatMasker\tdispersed_repeat\t1001\t1100\t500\t-\t.\tName=mPing;Class=DNA/MITE
"""

BED_TEXT = """\
Chr1\t99\t200\tmPing\t0\t+
Chr1\t10\t50\tCopia2_LTR#LTR/Copia\t0\t-
Chr3\t5\t25\tPing
"""


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def _write_gz(path: Path, text: str) -> Path:
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


# --------------------------------------------------------------------- RefCopy


def test_refcopy_is_frozen():
    copy = RefCopy("id", "Chr1", 0, 10, "mPing", "mPing", "+")
    with pytest.raises(AttributeError):
        copy.start = 3  # type: ignore[misc]


@pytest.mark.parametrize(
    "start,end,strand",
    [(-1, 10, "+"), (5, 5, "+"), (6, 5, "-"), (0, 10, "x")],
)
def test_refcopy_validation(start, end, strand):
    with pytest.raises(ValueError):
        RefCopy("id", "Chr1", start, end, "mPing", "mPing", strand)


# ---------------------------------------------------------------- RepeatMasker


def test_repeatmasker_coordinates_strand_and_ids(tmp_path):
    copies = read_annotation(_write(tmp_path / "ref.out", RM_TEXT))
    assert copies == [
        RefCopy(
            "Chr1:101-200:mPing", "Chr1", 100, 200, "mPing", "mPing", "+", "DNA/MITE"
        ),
        RefCopy(
            "Chr2:1001-1430:Copia2_LTR",
            "Chr2",
            1000,
            1430,
            "Copia2_LTR",
            "Copia2_LTR",
            "-",
            "LTR/Copia",
        ),
    ]


def test_repeatmasker_gz(tmp_path):
    plain = read_annotation(_write(tmp_path / "ref.out", RM_TEXT))
    gz = read_annotation(_write_gz(tmp_path / "ref2.out.gz", RM_TEXT))
    assert gz == plain


# ------------------------------------------------------------------------ GFF3


def test_gff3_coordinates_names_and_ids(tmp_path):
    copies = read_annotation(_write(tmp_path / "ref.gff3", GFF_TEXT))
    assert copies == [
        RefCopy("TE110448", "Chr1", 93, 366, "TYPEU4", "TYPEU4", "+", "DNA"),
        RefCopy(
            "Chr1:1001-1100:mPing",
            "Chr1",
            1000,
            1100,
            "mPing",
            "mPing",
            "-",
            "DNA/MITE",
        ),
    ]


def test_gff_extension_and_gz(tmp_path):
    a = read_annotation(_write(tmp_path / "ref.gff", GFF_TEXT))
    b = read_annotation(_write_gz(tmp_path / "ref2.gff3.gz", GFF_TEXT))
    assert a == b and len(a) == 2


def test_gff3_without_target_or_name_is_an_error(tmp_path):
    path = _write(
        tmp_path / "bad.gff3", "Chr1\tRM\trepeat\t1\t10\t.\t+\t.\tID=x;Class=DNA\n"
    )
    with pytest.raises(ValueError, match="Target"):
        read_annotation(path)


# ------------------------------------------------------------------------- BED


def test_bed_coordinates_default_strand_and_ids(tmp_path):
    copies = read_annotation(_write(tmp_path / "ref.bed", BED_TEXT))
    assert copies == [
        RefCopy(
            "Chr1:11-50:Copia2_LTR#LTR/Copia",
            "Chr1",
            10,
            50,
            "Copia2_LTR#LTR/Copia",
            "Copia2_LTR",
            "-",
        ),
        RefCopy("Chr1:100-200:mPing", "Chr1", 99, 200, "mPing", "mPing", "+"),
        RefCopy("Chr3:6-25:Ping", "Chr3", 5, 25, "Ping", "Ping", "."),
    ]


def test_bed_gz(tmp_path):
    a = read_annotation(_write(tmp_path / "ref.bed", BED_TEXT))
    b = read_annotation(_write_gz(tmp_path / "ref2.bed.gz", BED_TEXT))
    assert a == b


def test_bed_skips_comment_track_browser_lines(tmp_path):
    text = "#c\ntrack name=x\nbrowser position Chr1\n\n" + BED_TEXT
    assert len(read_annotation(_write(tmp_path / "ref.bed", text))) == 3


def test_bed_requires_name_column(tmp_path):
    with pytest.raises(ValueError, match="name"):
        read_annotation(_write(tmp_path / "ref.bed", "Chr1\t0\t10\n"))


def test_path_containing_rm_is_parsed_by_extension(tmp_path):
    """The short-read ``repeatmasker|rm|\\.out`` path hint must not apply."""
    d = tmp_path / "rm_repeatmasker_dir"
    d.mkdir()
    copies = read_annotation(_write(d / "rm.bed", BED_TEXT))
    assert len(copies) == 3
    assert copies[1].copy_id == "Chr1:100-200:mPing"


# -------------------------------------------------------------- format choice


@pytest.mark.parametrize("name", ["ref.txt", "ref.tsv", "ref", "ref.gz", "ref.out.bz2"])
def test_unknown_extension_needs_explicit_format(tmp_path, name):
    with pytest.raises(ValueError, match="fmt"):
        read_annotation(_write(tmp_path / name, BED_TEXT))


def test_explicit_fmt_overrides_extension(tmp_path):
    path = _write(tmp_path / "ref.out", BED_TEXT)  # .out but BED content
    assert len(read_annotation(path, fmt="bed")) == 3
    txt = _write(tmp_path / "ref.txt", GFF_TEXT)
    assert len(read_annotation(txt, fmt="gff3")) == 2


def test_bad_fmt_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="fmt"):
        read_annotation(_write(tmp_path / "ref.bed", BED_TEXT), fmt="vcf")


# ------------------------------------------------------- families and the map


def test_family_first_word_rule(tmp_path):
    text = "Chr1\t0\t10\tGypsy1 extra words\t0\t+\nChr1\t20\t30\tA#B/C\t0\t+\n"
    copies = read_annotation(_write(tmp_path / "ref.bed", text))
    assert [c.family for c in copies] == ["Gypsy1", "A"]


def test_family_map_and_missing_names_keep_rule(tmp_path):
    copies = read_annotation(
        _write(tmp_path / "ref.bed", BED_TEXT),
        family_map={"mPing": "MITE_fam", "Ping": "PIF"},
    )
    assert {c.name: c.family for c in copies} == {
        "mPing": "MITE_fam",
        "Ping": "PIF",
        "Copia2_LTR#LTR/Copia": "Copia2_LTR",
    }


def test_families_filter(tmp_path):
    copies = read_annotation(
        _write(tmp_path / "ref.bed", BED_TEXT), families={"mPing", "Ping"}
    )
    assert [c.name for c in copies] == ["mPing", "Ping"]


def test_families_filter_applies_after_map(tmp_path):
    copies = read_annotation(
        _write(tmp_path / "ref.bed", BED_TEXT),
        family_map={"mPing": "MITE_fam"},
        families=["MITE_fam"],
    )
    assert [c.name for c in copies] == ["mPing"]


def test_read_family_map_lf_and_crlf(tmp_path):
    lf = _write(tmp_path / "lf.tsv", "mPing\tMITE\nPing\tPIF\n")
    crlf = tmp_path / "crlf.tsv"
    crlf.write_bytes(b"mPing\tMITE\r\nPing\tPIF\r\n")
    assert read_family_map(lf) == {"mPing": "MITE", "Ping": "PIF"}
    assert read_family_map(crlf) == {"mPing": "MITE", "Ping": "PIF"}


def test_read_family_map_duplicates_and_bad_rows(tmp_path):
    with pytest.raises(ValueError, match="duplicate"):
        read_family_map(_write(tmp_path / "d.tsv", "a\tX\na\tY\n"))
    with pytest.raises(ValueError):
        read_family_map(_write(tmp_path / "b.tsv", "a\n"))


# ------------------------------------------------------------ non-TE classes

NON_TE = [
    "Simple_repeat",
    "Low_complexity",
    "Satellite",
    "rRNA",
    "tRNA",
    "snRNA",
    "scRNA",
    "srpRNA",
]


def _rm_line(start: int, name: str, rm_class: str) -> str:
    return (
        f"  1000   1.0  0.0  0.0  Chr1  {start:8d} {start + 99:8d} (9800) +  "
        f"{name}  {rm_class}  1  100  (0)  1\n"
    )


def test_refcopy_rm_class_defaults_to_dot():
    assert RefCopy("id", "Chr1", 0, 10, "x", "x", "+").rm_class == "."


def test_bed_rm_class_is_dot(tmp_path):
    copies = read_annotation(_write(tmp_path / "ref.bed", BED_TEXT))
    assert {c.rm_class for c in copies} == {"."}


def test_gff3_without_class_is_dot(tmp_path):
    path = _write(tmp_path / "r.gff3", "Chr1\tRM\tr\t1\t10\t.\t+\t.\tName=x\n")
    assert read_annotation(path)[0].rm_class == "."


@pytest.mark.parametrize("rm_class", NON_TE + ["satellite/centr", "SIMPLE_REPEAT"])
def test_non_te_classes_skipped_repeatmasker(tmp_path, rm_class):
    # Line 1 (mPing, DNA/MITE) kept; line 2 (the non-TE class) skipped.
    text = _rm_line(101, "mPing", "DNA/MITE") + _rm_line(501, "(CT)n", rm_class)
    stats: dict[str, int] = {}
    copies = read_annotation(_write(tmp_path / "ref.out", text), stats=stats)
    assert [c.name for c in copies] == ["mPing"]
    assert stats == {"non_te_skipped": 1}


@pytest.mark.parametrize("rm_class", NON_TE)
def test_non_te_classes_skipped_gff3(tmp_path, rm_class):
    text = (
        "Chr1\tRM\tr\t1\t10\t.\t+\t.\tName=a;Class=LTR/Gypsy\n"
        f"Chr1\tRM\tr\t20\t30\t.\t+\t.\tName=b;Class={rm_class}\n"
        "Chr1\tRM\tr\t40\t50\t.\t+\t.\tName=c;Class=DNA\n"
    )
    stats: dict[str, int] = {}
    copies = read_annotation(_write(tmp_path / "ref.gff3", text), stats=stats)
    assert [(c.name, c.rm_class) for c in copies] == [
        ("a", "LTR/Gypsy"),
        ("c", "DNA"),
    ]
    assert stats == {"non_te_skipped": 1}


def test_te_like_classes_kept(tmp_path):
    # Unknown, Other, SINE, LINE, RC and a class merely containing "RNA" are kept.
    classes = ["Unknown", "Other", "SINE", "LINE/L1", "RC/Helitron", "DNA/rRNA-like"]
    text = "".join(_rm_line(101 + 200 * i, f"te{i}", c) for i, c in enumerate(classes))
    stats: dict[str, int] = {}
    copies = read_annotation(_write(tmp_path / "ref.out", text), stats=stats)
    assert [c.rm_class for c in copies] == classes
    assert stats == {"non_te_skipped": 0}


def test_bed_unaffected_by_non_te_rule(tmp_path):
    # BED has no class column: "(CT)n" is taken as given.
    text = "Chr1\t0\t50\t(CT)n\t0\t+\nChr1\t60\t90\tSatellite\t0\t+\n"
    copies = read_annotation(_write(tmp_path / "ref.bed", text))
    assert [c.name for c in copies] == ["(CT)n", "Satellite"]


def test_include_non_te_keeps_all(tmp_path):
    text = "".join(_rm_line(101 + 200 * i, f"r{i}", c) for i, c in enumerate(NON_TE))
    stats: dict[str, int] = {}
    copies = read_annotation(
        _write(tmp_path / "ref.out", text), include_non_te=True, stats=stats
    )
    assert [c.rm_class for c in copies] == NON_TE
    assert stats == {"non_te_skipped": 0}


def test_is_non_te():
    assert is_non_te("Simple_repeat") and is_non_te("tRNA/x") and is_non_te("srprna")
    assert not is_non_te(".") and not is_non_te("DNA") and not is_non_te("Unknown")


# ------------------------------------------------------------------ dup ids


def test_duplicate_copy_ids_are_an_error(tmp_path):
    with pytest.raises(ValueError, match="duplicate"):
        read_annotation(_write(tmp_path / "ref.bed", BED_TEXT + BED_TEXT))
    gff = GFF_TEXT + "Chr2\tRM\trepeat\t1\t10\t.\t+\t.\tID=TE110448;Target=X 1 10\n"
    with pytest.raises(ValueError, match="duplicate"):
        read_annotation(_write(tmp_path / "ref.gff3", gff))


# ------------------------------------------------------------------ write_bed


def test_write_bed_round_trip(tmp_path):
    copies = read_annotation(_write(tmp_path / "ref.gff3", GFF_TEXT))
    out = tmp_path / "out.bed"
    write_bed(copies, out)
    assert out.read_text().splitlines() == [
        "Chr1\t93\t366\tTYPEU4\t0\t+",
        "Chr1\t1000\t1100\tmPing\t0\t-",
    ]
    assert not Path(f"{out}.partial").exists()
    back = read_annotation(out, fmt="bed")
    key = [(c.sequence_id, c.start, c.end, c.name, c.family, c.strand) for c in copies]
    assert [
        (c.sequence_id, c.start, c.end, c.name, c.family, c.strand) for c in back
    ] == key


def test_write_bed_keeps_dot_strand(tmp_path):
    out = tmp_path / "o.bed"
    write_bed([RefCopy("i", "Chr1", 0, 5, "x", "x", ".")], out)
    assert out.read_text() == "Chr1\t0\t5\tx\t0\t.\n"


def test_write_bed_refuses_existing(tmp_path):
    out = _write(tmp_path / "o.bed", "keep\n")
    with pytest.raises(FileExistsError):
        write_bed([], out)
    assert out.read_text() == "keep\n"


# ---------------------------------------------------------------- sha256


def test_annotation_sha256(tmp_path):
    path = _write(tmp_path / "ref.bed", BED_TEXT)
    assert annotation_sha256(path) == hashlib.sha256(BED_TEXT.encode()).hexdigest()
