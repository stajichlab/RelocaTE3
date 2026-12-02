r"""Reference TE annotation reader for the long-read reference-copy stages.

Reads the annotated TE copies of the reference genome from a RepeatMasker
``.out`` file, a RepeatMasker GFF3 file or a BED file into :class:`RefCopy`
records with 0-based half-open coordinates.

Format choice: the explicit ``fmt`` argument, else the file extension
(``.out`` -> RepeatMasker, ``.gff``/``.gff3`` -> GFF3, ``.bed`` -> BED, each
optionally followed by ``.gz``). The short-read
``ReferenceTEAnnotator.load_existing_te`` path hint
(``repeatmasker|rm|\.out`` anywhere in the path) is deliberately NOT used:
it parses any path containing "rm" as RepeatMasker. Gzip input is detected
from the file's magic bytes, so an explicit ``fmt`` also works on a
gzipped file with any name.

Copy ids:

* RepeatMasker: ``<chrom>:<begin>-<end>:<name>`` (1-based inclusive
  coordinates as in the file). ``parse_repeatmasker`` does not expose the
  RM ``ID`` column, and that column is shared by the fragments of one
  joined element, so it would not be unique per row anyway.
* GFF3: the ``ID=`` attribute, else ``<chrom>:<start>-<end>:<name>``
  (1-based inclusive, as in the file). GFF3 allows one ``ID`` on several
  lines (the parts of a discontinuous feature); such a file is refused as
  a duplicate copy id rather than joined or split into copies.
* BED: always ``<chrom>:<start0 + 1>-<end>:<name>``; the name column is a
  TE name, which repeats across copies, so it is never used alone.

Family: ``family_map[name]`` when a map is given and holds the name, else
the first word of the name split on whitespace and ``#`` (so
``Copia2_LTR#LTR/Copia`` -> ``Copia2_LTR``). Names missing from a map fall
back to the first-word rule rather than being dropped or raising.

RepeatMasker class (``RefCopy.rm_class``): the ``class/family`` column of a
``.out`` file, the ``Class=`` attribute of a GFF3 feature, ``.`` when the
file has none (always for BED). By default :func:`read_annotation` skips
copies whose class, compared case-insensitively before any ``/``, is not a
TE: ``Simple_repeat``, ``Low_complexity``, ``Satellite``, ``rRNA``,
``tRNA``, ``snRNA``, ``scRNA``, ``srpRNA`` (:data:`NON_TE_CLASSES`;
maintainer decision 2026-12-02). The rule is class-based only: a BED copy
(class ``.``) is taken as given whatever its name. ``include_non_te=True``
keeps every copy.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import os
import re
import tempfile
from collections.abc import Collection, Iterable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote

from RelocaTE3.reference_te import parse_repeatmasker

FORMATS = ("repeatmasker", "gff3", "bed")
_EXTENSIONS = {".out": "repeatmasker", ".gff": "gff3", ".gff3": "gff3", ".bed": "bed"}
_GZIP_MAGIC = b"\x1f\x8b"
_FAMILY_SPLIT = re.compile(r"[\s#]")

#: RepeatMasker classes (lower case, the part before any ``/``) that are not
#: transposable elements; copies of these are skipped by default.
NON_TE_CLASSES = frozenset(
    c.lower()
    for c in (
        "Simple_repeat",
        "Low_complexity",
        "Satellite",
        "rRNA",
        "tRNA",
        "snRNA",
        "scRNA",
        "srpRNA",
    )
)


@dataclass(frozen=True)
class RefCopy:
    """One annotated TE copy in the reference.

    Attributes:
        copy_id: Unique id of the copy within its annotation file.
        sequence_id: Reference sequence (chromosome) name.
        start: 0-based start.
        end: 0-based exclusive end.
        name: Repeat name as given by the annotation.
        family: Family used for filtering and matching.
        strand: ``+``, ``-`` or ``.``.
        rm_class: RepeatMasker class, e.g. ``DNA/MITE``; ``.`` when unknown.
    """

    copy_id: str
    sequence_id: str
    start: int
    end: int
    name: str
    family: str
    strand: str
    rm_class: str = "."

    def __post_init__(self) -> None:
        """Validate coordinates and strand.

        Raises:
            ValueError: If ``start < 0``, ``end <= start`` or the strand is
                not one of ``+``, ``-``, ``.``.
        """
        if self.start < 0:
            raise ValueError(f"{self.copy_id}: start {self.start} < 0")
        if self.end <= self.start:
            raise ValueError(f"{self.copy_id}: end {self.end} <= start {self.start}")
        if self.strand not in ("+", "-", "."):
            raise ValueError(f"{self.copy_id}: strand {self.strand!r} not in '+-.'")


def _is_gzip(path: Path) -> bool:
    """Return True when the file starts with the gzip magic bytes."""
    with path.open("rb") as fh:
        return fh.read(2) == _GZIP_MAGIC


@contextmanager
def _open_text(path: Path) -> Iterator[io.TextIOBase]:
    """Open a plain or gzipped text file for reading."""
    if _is_gzip(path):
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            yield fh
    else:
        with path.open(encoding="utf-8") as fh:
            yield fh


def _format_from_extension(path: Path) -> str:
    """Choose the annotation format from the file extension.

    Raises:
        ValueError: If the extension is not a known annotation extension.
    """
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[: -len(".gz")]
    suffix = Path(name).suffix
    if suffix not in _EXTENSIONS:
        raise ValueError(
            f"cannot tell the annotation format of {path} from its extension; "
            f"pass fmt= one of {', '.join(FORMATS)} "
            "(known extensions: .out, .gff, .gff3, .bed, optionally + .gz)"
        )
    return _EXTENSIONS[suffix]


def first_word_family(name: str) -> str:
    """Return the first word of a repeat name, split on whitespace and ``#``.

    Args:
        name: Repeat name, e.g. ``Copia2_LTR#LTR/Copia``.

    Returns:
        The family, e.g. ``Copia2_LTR``.

    Raises:
        ValueError: If the name has no leading word.
    """
    family = _FAMILY_SPLIT.split(name.strip(), maxsplit=1)[0]
    if not family:
        raise ValueError(f"repeat name {name!r} has no family word")
    return family


def is_non_te(rm_class: str) -> bool:
    """Return True when a RepeatMasker class is not a TE class.

    Args:
        rm_class: Class such as ``Simple_repeat`` or ``tRNA/x``; ``.`` is
            unknown and never non-TE.

    Returns:
        Whether the part before any ``/``, lower-cased, is in
        :data:`NON_TE_CLASSES`.
    """
    return rm_class.split("/", 1)[0].strip().lower() in NON_TE_CLASSES


# A parsed row before the family is assigned:
# (copy_id, sequence_id, start0, end, name, strand, rm_class)
_Row = tuple[str, str, int, int, str, str, str]


def _rows_repeatmasker(path: Path) -> list[_Row]:
    """Parse RepeatMasker ``.out`` rows via the short-read ``parse_repeatmasker``."""
    if _is_gzip(path):
        # parse_repeatmasker opens a plain path; decompress to a private temp file.
        with tempfile.TemporaryDirectory() as tmp:
            plain = Path(tmp) / "annotation.out"
            with gzip.open(path, "rb") as src, plain.open("wb") as dst:
                while chunk := src.read(1 << 20):
                    dst.write(chunk)
            tes = parse_repeatmasker(plain)
    else:
        tes = parse_repeatmasker(path)
    return [
        (
            f"{te.chrom}:{te.start}-{te.end}:{te.name}",
            te.chrom,
            te.start - 1,
            te.end,
            te.name,
            te.strand,
            te.family or ".",
        )
        for te in tes
    ]


def _gff_attributes(field: str) -> dict[str, str]:
    """Parse a GFF3 column-9 attribute string (values left percent-encoded)."""
    attrs: dict[str, str] = {}
    for item in field.strip().split(";"):
        item = item.strip()
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        attrs[key.strip()] = value.strip()
    return attrs


def _rows_gff3(path: Path) -> list[_Row]:
    """Parse RepeatMasker GFF3 rows (1-based inclusive -> 0-based half-open).

    Raises:
        ValueError: On a malformed line or a feature with neither ``Target=``
            nor ``Name=``.
    """
    rows: list[_Row] = []
    with _open_text(path) as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) != 9:
                raise ValueError(
                    f"{path}:{lineno}: expected 9 GFF3 columns, got {len(cols)}"
                )
            chrom, start1, end1, strand = cols[0], int(cols[3]), int(cols[4]), cols[6]
            attrs = _gff_attributes(cols[8])
            if "Target" in attrs and attrs["Target"].split():
                name = unquote(attrs["Target"].split()[0])
            elif attrs.get("Name"):
                name = unquote(attrs["Name"])
            else:
                raise ValueError(f"{path}:{lineno}: feature has no Target= or Name=")
            copy_id = (
                unquote(attrs["ID"])
                if attrs.get("ID")
                else (f"{chrom}:{start1}-{end1}:{name}")
            )
            rows.append(
                (
                    copy_id,
                    chrom,
                    start1 - 1,
                    end1,
                    name,
                    "." if strand == "?" else strand,
                    unquote(attrs["Class"]) if attrs.get("Class") else ".",
                )
            )
    return rows


def _rows_bed(path: Path) -> list[_Row]:
    """Parse BED rows (0-based half-open; name required, strand defaults to ``.``).

    Raises:
        ValueError: On a line with fewer than 4 columns or an empty name.
    """
    rows: list[_Row] = []
    with _open_text(path) as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            cols = line.split("\t")
            if len(cols) < 4 or not cols[3].strip():
                raise ValueError(f"{path}:{lineno}: BED line needs a name in column 4")
            chrom, start0, end, name = cols[0], int(cols[1]), int(cols[2]), cols[3]
            strand = cols[5] if len(cols) >= 6 and cols[5] else "."
            rows.append(
                (
                    f"{chrom}:{start0 + 1}-{end}:{name}",
                    chrom,
                    start0,
                    end,
                    name,
                    strand,
                    ".",
                )
            )
    return rows


_PARSERS = {"repeatmasker": _rows_repeatmasker, "gff3": _rows_gff3, "bed": _rows_bed}


def read_annotation(
    path: str | os.PathLike[str],
    *,
    fmt: str | None = None,
    family_map: Mapping[str, str] | None = None,
    families: Collection[str] | None = None,
    include_non_te: bool = False,
    stats: dict[str, int] | None = None,
) -> list[RefCopy]:
    """Read a reference TE annotation into sorted :class:`RefCopy` records.

    Args:
        path: RepeatMasker ``.out``, RepeatMasker GFF3 or BED file, plain or
            gzipped.
        fmt: ``"repeatmasker"``, ``"gff3"`` or ``"bed"``; when None, chosen
            from the extension (never from other parts of the path).
        family_map: Optional repeat name -> family; names it lacks keep the
            first-word family rule.
        families: When given, keep only copies whose family is in it.
        include_non_te: Keep copies of non-TE RepeatMasker classes
            (:func:`is_non_te`); by default they are skipped.
        stats: When given, ``stats["non_te_skipped"]`` is set to the number
            of copies skipped as non-TE (counted before ``families``).

    Returns:
        Copies sorted by ``(sequence_id, start, end, copy_id)``.

    Raises:
        ValueError: On an unknown ``fmt`` or extension, a malformed line, an
            invalid copy, or a duplicate copy id (checked before the
            ``families`` filter).
    """
    path = Path(path)
    if fmt is None:
        fmt = _format_from_extension(path)
    elif fmt not in FORMATS:
        raise ValueError(f"unknown fmt {fmt!r}; expected one of {', '.join(FORMATS)}")
    rows = _PARSERS[fmt](path)

    copies: list[RefCopy] = []
    seen: set[str] = set()
    non_te = 0
    for copy_id, chrom, start, end, name, strand, rm_class in rows:
        if copy_id in seen:
            raise ValueError(f"{path}: duplicate copy id {copy_id!r}")
        seen.add(copy_id)
        if not include_non_te and is_non_te(rm_class):
            non_te += 1
            continue
        if family_map is not None and name in family_map:
            family = family_map[name]
        else:
            family = first_word_family(name)
        copies.append(
            RefCopy(copy_id, chrom, start, end, name, family, strand, rm_class)
        )
    if stats is not None:
        stats["non_te_skipped"] = non_te

    if families is not None:
        keep = set(families)
        copies = [c for c in copies if c.family in keep]
    copies.sort(key=lambda c: (c.sequence_id, c.start, c.end, c.copy_id))
    return copies


def read_family_map(path: str | os.PathLike[str]) -> dict[str, str]:
    """Read a two-column TSV of repeat name -> family.

    Blank lines and ``#`` comment lines are skipped; LF and CRLF line ends
    are both accepted.

    Args:
        path: TSV file (plain or gzipped) with ``name<TAB>family`` rows.

    Returns:
        Mapping of repeat name to family.

    Raises:
        ValueError: On a row without exactly two non-empty columns or a
            duplicate name.
    """
    path = Path(path)
    mapping: dict[str, str] = {}
    with _open_text(path) as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) != 2 or not cols[0] or not cols[1]:
                raise ValueError(f"{path}:{lineno}: expected 'name<TAB>family'")
            name, family = cols
            if name in mapping:
                raise ValueError(f"{path}:{lineno}: duplicate name {name!r}")
            mapping[name] = family
    return mapping


def write_bed(copies: Iterable[RefCopy], path: str | os.PathLike[str]) -> None:
    """Write copies as BED6 (name = copy name, score 0, strand as stored).

    Writes ``<path>.partial`` then renames it; the partial file is removed
    on failure. An existing ``path`` is never overwritten.

    Args:
        copies: Copies to write, in the order given.
        path: Output BED path.

    Raises:
        FileExistsError: If ``path`` or ``<path>.partial`` already exists.
        ValueError: If a field contains a tab or newline.
    """
    out = Path(path)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite {out}")
    partial = Path(f"{out}.partial")
    with partial.open("x", encoding="utf-8") as fh:
        try:
            for c in copies:
                for field in (c.sequence_id, c.name):
                    if any(ch in field for ch in "\t\r\n"):
                        raise ValueError(
                            f"{c.copy_id}: field {field!r} has a tab or newline"
                        )
                fh.write(
                    f"{c.sequence_id}\t{c.start}\t{c.end}\t{c.name}\t0\t{c.strand}\n"
                )
        except BaseException:
            fh.close()
            partial.unlink(missing_ok=True)
            raise
    if out.exists():
        partial.unlink(missing_ok=True)
        raise FileExistsError(f"refusing to overwrite {out}")
    os.replace(partial, out)


def annotation_sha256(path: str | os.PathLike[str]) -> str:
    """Return the hex SHA-256 of the annotation file's bytes (as stored).

    Args:
        path: Annotation file.

    Returns:
        Lowercase hex digest.
    """
    digest = hashlib.sha256()
    with Path(path).open("rb") as fh:
        while chunk := fh.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()
