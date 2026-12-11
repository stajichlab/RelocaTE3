"""L5b gate scorer: reference-TE absences against a truth table of deleted copies.

``validation/longread_l5b/score_absence.py`` matches called absences
(``homozygous``/``heterozygous`` rows of an ``lr-absence`` table) to truth
copies one-to-one (same copy id, or >= 80% reciprocal overlap of the deletion
span with the copy) and reports recall, precision and hom/het class accuracy,
with a per-length-bin table. Truth copies of non-TE RepeatMasker classes
(from the annotation) are left out unless asked. Every expected value below
is worked out by hand.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from RelocaTE3.longread.model import RefAbsence, ReadType
from RelocaTE3.longread.tables import write_ref_absences

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "validation" / "longread_l5b"))
import score_absence  # noqa: E402

COLUMNS = [
    "label", "n_truth", "n_truth_non_te", "n_called", "tp", "recall",
    "precision", "class_matched", "class_correct", "class_accuracy",
    "unannotated", "control_called",
]  # fmt: skip
PER_BIN_COLUMNS = [
    "bin", "n_truth", "tp", "recall", "class_correct", "median_af",
    "median_alt_reads", "median_ref_reads",
]  # fmt: skip

# (copy_id, name, start1, end1, class); Chr3, 1-based inclusive.
TRUTH = [
    ("TE1", "FAM1", 1001, 2000, "homozygous"),  # 1000 bp, bin 1000-2999
    ("TE2", "FAM2", 5001, 5400, "heterozygous"),  # 400 bp, bin <500
    ("TE3", "FAM3", 10001, 16000, "homozygous"),  # 6000 bp, bin >=6000
    ("TE4", "FAM4", 20001, 20700, "heterozygous"),  # 700 bp, bin 500-999
    ("TE5", "FAM5", 30001, 33000, "homozygous"),  # 3000 bp, bin 3000-5999
    ("TE6", "SAT1", 40001, 40969, "heterozygous"),  # Satellite (non-TE)
]
# Annotation: the truth copies plus TE7 (not deleted); TE6 is Satellite.
EXTRA_COPIES = [("TE7", "FAM7", 50001, 50500)]

# (copy_id, del_start, del_end (0-based half-open), genotype, af, alt, ref)
ABSENCES = [
    ("TE1", 1000, 2000, "homozygous", 1.0, 30, 0),  # TP by id, class right
    ("TE2", 5000, 5400, "homozygous", 0.9, 18, 2),  # TP by id, het called hom
    # Another copy id, but deletion [10100, 16000) overlaps TE3 [10000, 16000)
    # by 5900: 5900/6000 = 0.983 and 5900/5900 = 1.0 -> TP by overlap.
    ("TE3x", 10100, 16000, "homozygous", 1.0, 25, 0),
    ("TE4", 20000, 20700, "somatic_loss", 0.15, 3, 17),  # not called by default
    ("TE7", 50000, 50500, "heterozygous", 0.5, 10, 10),  # FP: TE7 not deleted
    # [30001, 32300) overlaps TE5 [30000, 33000) by 2299: 2299/3000 = 0.766
    # < 0.8 -> no match, FP.
    ("TE9", 30001, 32300, "heterozygous", 0.4, 8, 12),
    (".", 60000, 60200, "unannotated_deletion", 1.0, 5, 0),
]


def _truth(tmp_path: Path, rows=TRUTH) -> Path:
    path = tmp_path / "truth_absence.tsv"
    lines = ["copy_id\tfamily\tname\tchrom\tstart\tend\tlength\tclass\n"]
    for cid, name, s, e, cls in rows:
        lines.append(f"{cid}\t{name}\t{name}\tChr3\t{s}\t{e}\t{e - s + 1}\t{cls}\n")
    path.write_text("".join(lines))
    return path


def _annotation(tmp_path: Path, truth=TRUTH, extra=EXTRA_COPIES) -> Path:
    path = tmp_path / "annotation.gff3"
    lines = ["##gff-version 3\n"]
    copies = [(c, n, s, e) for c, n, s, e, _ in truth] + list(extra)
    for cid, name, s, e in copies:
        klass = "Satellite" if name.startswith("SAT") else "DNA/MuDR"
        lines.append(f"Chr3\tRepeatMasker\tTransposon\t{s}\t{e}\t100\t+\t.\t"
                     f"ID={cid};Target={name} 1 {e - s + 1};Class={klass};\n")  # fmt: skip
    path.write_text("".join(lines))
    return path


def _absence(cid, ds, de, genotype, af, alt, ref) -> RefAbsence:
    if genotype == "unannotated_deletion":
        copy = (".", ".", ".", 0, 0, ".")
    else:
        copy = (cid, f"F{cid}", f"F{cid}", ds, de, "+")
    return RefAbsence(
        copy_id=copy[0], family=copy[1], name=copy[2], sequence_id="Chr3",
        copy_start=copy[3], copy_end=copy[4], strand=copy[5], del_start=ds,
        del_end=de, alt_reads=alt, alt_reads_raw=alt, ref_reads=ref,
        allele_fraction=af, af_low=max(0.0, af - 0.1),
        af_high=min(1.0, af + 0.1), genotype=genotype,
        genotype_lr=0.0 if genotype == "unannotated_deletion" else 2.0,
        n_cigar=alt, n_split=0,
    )  # fmt: skip


def _write(tmp_path: Path, name: str, rows, reference_id: str = "ref") -> Path:
    path = tmp_path / f"{name}.ref_absence.tsv.gz"
    write_ref_absences(path, [_absence(*r) for r in rows],
                       read_type=ReadType.HIFI, reference_id=reference_id,
                       annotation="annotation.gff3",
                       annotation_sha256="0" * 64)  # fmt: skip
    return path


def _score(tmp_path: Path, **kw):
    return score_absence.score(_truth(tmp_path), _write(tmp_path, "s", ABSENCES),
                               _annotation(tmp_path), **kw)  # fmt: skip


def test_main_row(tmp_path):
    row = _score(tmp_path, label="x")
    assert list(row) == COLUMNS
    # Truth: 5 TE copies scored (TE6 is Satellite). Called (hom/het): TE1,
    # TE2, TE3x, TE7, TE9 = 5. Matched: TE1, TE2, TE3 -> recall 3/5,
    # precision 3/5. Class: TE1, TE3 right, TE2 wrong -> 2/3.
    assert row == {
        "label": "x", "n_truth": 5, "n_truth_non_te": 1, "n_called": 5,
        "tp": 3, "recall": "0.6000", "precision": "0.6000",
        "class_matched": 3, "class_correct": 2, "class_accuracy": "0.6667",
        "unannotated": 1, "control_called": "",
    }  # fmt: skip


def test_not_genotyped_unannotated_row_scores_the_same(tmp_path):
    # L7: an unannotated row now has 0 alt/ref reads and AF (its reads in
    # alt_reads_raw); it is still counted as unannotated and never called.
    from dataclasses import replace

    rows = [_absence(*r) for r in ABSENCES]
    rows[-1] = replace(rows[-1], alt_reads=0, ref_reads=0, allele_fraction=0.0,
                       af_low=0.0, af_high=0.0)  # fmt: skip
    path = tmp_path / "ng.ref_absence.tsv.gz"
    write_ref_absences(path, rows, read_type=ReadType.HIFI, reference_id="ref",
                       annotation="annotation.gff3",
                       annotation_sha256="0" * 64)  # fmt: skip
    row = score_absence.score(_truth(tmp_path), path, _annotation(tmp_path),
                              label="x")  # fmt: skip
    assert row == _score(tmp_path, label="x")
    assert row["unannotated"] == 1 and row["n_called"] == 5


def test_include_somatic(tmp_path):
    row = _score(tmp_path, include_somatic=True)
    # TE4 somatic_loss is now called and matches TE4 (het), class wrong.
    assert (row["n_called"], row["tp"], row["recall"], row["precision"]) == (
        6, 4, "0.8000", "0.6667")  # fmt: skip
    assert (row["class_matched"], row["class_correct"], row["class_accuracy"]) == (
        4, 2, "0.5000")  # fmt: skip


def test_include_non_te_keeps_satellite_truth(tmp_path):
    row = _score(tmp_path, include_non_te=True)
    assert (row["n_truth"], row["n_truth_non_te"], row["tp"], row["recall"]) == (
        6, 1, 3, "0.5000")  # fmt: skip


def test_non_te_truth_matched_by_a_call_is_not_counted(tmp_path):
    # A call on the excluded Satellite copy is neither a TP nor a truth row;
    # it stays in n_called (the scorer does not hide calls).
    rows = [*ABSENCES, ("TE6", 40000, 40969, "heterozygous", 0.5, 10, 10)]
    row = score_absence.score(_truth(tmp_path), _write(tmp_path, "s", rows),
                              _annotation(tmp_path))  # fmt: skip
    assert (row["n_truth"], row["n_called"], row["tp"]) == (5, 6, 3)


def test_greedy_prefers_larger_overlap(tmp_path):
    truth = _truth(tmp_path, [("TE1", "FAM1", 1001, 2000, "homozygous")])
    # Same id, overlap 900/1000 = 0.9 (het); other id, overlap 1.0 (hom).
    calls = _write(tmp_path, "s", [
        ("TE1", 1000, 1900, "heterozygous", 0.5, 10, 10),
        ("TEz", 1000, 2000, "homozygous", 1.0, 20, 0),
    ])  # fmt: skip
    row = score_absence.score(truth, calls, _annotation(tmp_path))
    assert (row["n_called"], row["tp"], row["class_correct"]) == (2, 1, 1)


def test_same_copy_id_matches_below_overlap(tmp_path):
    truth = _truth(tmp_path, [("TE1", "FAM1", 1001, 2000, "homozygous")])
    # Same id, deletion [1000, 1500): overlap 0.5 -> still a match by id.
    calls = _write(tmp_path, "s", [("TE1", 1000, 1500, "homozygous", 1.0, 9, 0)])
    row = score_absence.score(truth, calls, _annotation(tmp_path))
    assert row["tp"] == 1


def test_overlap_on_other_chromosome_does_not_match(tmp_path):
    truth = _truth(tmp_path, [("TE1", "FAM1", 1001, 2000, "homozygous")])
    path = tmp_path / "s.ref_absence.tsv.gz"
    a = _absence("TEz", 1000, 2000, "homozygous", 1.0, 20, 0)
    from dataclasses import replace

    write_ref_absences(path, [replace(a, sequence_id="Chr1")],
                       read_type=ReadType.HIFI, reference_id="ref",
                       annotation="a.gff3", annotation_sha256="0" * 64)  # fmt: skip
    row = score_absence.score(truth, path, _annotation(tmp_path))
    assert row["tp"] == 0


def test_no_calls_leaves_rates_empty(tmp_path):
    row = score_absence.score(_truth(tmp_path), _write(tmp_path, "s", []),
                              _annotation(tmp_path))  # fmt: skip
    assert (row["n_called"], row["tp"], row["recall"], row["precision"],
            row["class_accuracy"]) == (0, 0, "0.0000", "", "")  # fmt: skip


def test_per_bin(tmp_path):
    out = tmp_path / "bins.tsv"
    _score(tmp_path, per_bin=out)
    lines = [ln.split("\t") for ln in out.read_text().splitlines()]
    assert lines[0] == PER_BIN_COLUMNS
    assert lines[1:] == [
        ["<500", "1", "1", "1.0000", "0", "0.9000", "18.0000", "2.0000"],
        ["500-999", "1", "0", "0.0000", "0", "", "", ""],
        ["1000-2999", "1", "1", "1.0000", "1", "1.0000", "30.0000", "0.0000"],
        ["3000-5999", "1", "0", "0.0000", "0", "", "", ""],
        [">=6000", "1", "1", "1.0000", "1", "1.0000", "25.0000", "0.0000"],
    ]


def test_per_bin_empty_bin_has_empty_recall(tmp_path):
    out = tmp_path / "bins.tsv"
    truth = _truth(tmp_path, TRUTH[:1])
    score_absence.score(truth, _write(tmp_path, "s", ABSENCES[:1]),
                        _annotation(tmp_path), per_bin=out)  # fmt: skip
    rows = {ln.split("\t")[0]: ln.split("\t") for ln in out.read_text().splitlines()}
    assert rows["<500"] == ["<500", "0", "0", "", "0", "", "", ""]
    assert rows["1000-2999"][:5] == ["1000-2999", "1", "1", "1.0000", "1"]


def test_control_counts_called_rows(tmp_path):
    control = _write(tmp_path, "ctl", [
        ("TE1", 1000, 2000, "heterozygous", 0.2, 3, 12),
        ("TE4", 20000, 20700, "somatic_loss", 0.1, 2, 18),
        ("TE5", 30000, 33000, "other", 0.0, 1, 1),
        (".", 60000, 60200, "unannotated_deletion", 1.0, 5, 0),
    ])  # fmt: skip
    truth, sample, ann = (_truth(tmp_path), _write(tmp_path, "s", ABSENCES),
                          _annotation(tmp_path))  # fmt: skip
    assert score_absence.score(truth, sample, ann, control_path=control)[
        "control_called"] == 1  # fmt: skip
    assert score_absence.score(truth, sample, ann, control_path=control,
                               include_somatic=True)["control_called"] == 2  # fmt: skip


def test_control_reference_must_match(tmp_path):
    control = _write(tmp_path, "ctl", [], reference_id="other")
    with pytest.raises(ValueError, match="control reference_id"):
        _score(tmp_path, control_path=control)


def test_truth_copy_missing_from_annotation_raises(tmp_path):
    ann = _annotation(tmp_path, truth=TRUTH[1:])
    with pytest.raises(ValueError, match="TE1"):
        score_absence.score(_truth(tmp_path), _write(tmp_path, "s", ABSENCES), ann)


def test_truth_interval_must_equal_annotation(tmp_path):
    shifted = [("TE1", "FAM1", 1002, 2000, "homozygous"), *TRUTH[1:]]
    ann = _annotation(tmp_path, truth=shifted)
    with pytest.raises(ValueError, match="TE1"):
        score_absence.score(_truth(tmp_path), _write(tmp_path, "s", ABSENCES), ann)


def test_bad_truth_class_raises(tmp_path):
    truth = _truth(tmp_path, [("TE1", "FAM1", 1001, 2000, "somatic")])
    with pytest.raises(ValueError, match="class"):
        score_absence.score(truth, _write(tmp_path, "s", []), _annotation(tmp_path))


def test_bad_truth_length_raises(tmp_path):
    path = _truth(tmp_path, TRUTH[:1])
    path.write_text(path.read_text().replace("\t1000\thomozygous", "\t999\thomozygous"))
    with pytest.raises(ValueError, match="length"):
        score_absence.score(path, _write(tmp_path, "s", []), _annotation(tmp_path))


def test_existing_per_bin_is_refused(tmp_path):
    existing = tmp_path / "exists.tsv"
    existing.write_text("keep\n")
    with pytest.raises(FileExistsError):
        _score(tmp_path, per_bin=existing)
    assert existing.read_text() == "keep\n"


def test_cli_header_and_row(tmp_path, capsys):
    bins = tmp_path / "b.tsv"
    rc = score_absence.main([
        "--truth", str(_truth(tmp_path)),
        "--absences", str(_write(tmp_path, "s", ABSENCES)),
        "--annotation", str(_annotation(tmp_path)),
        "--label", "absence:hifi_cov30x_rep1", "--header", "--per-bin", str(bins),
    ])  # fmt: skip
    assert rc == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0].split("\t") == COLUMNS
    row = dict(zip(COLUMNS, lines[1].split("\t"), strict=True))
    assert (row["label"], row["tp"], row["n_truth_non_te"], row["control_called"]) == (
        "absence:hifi_cov30x_rep1", "3", "1", "")  # fmt: skip
    assert len(bins.read_text().splitlines()) == 6


def test_cli_flags(tmp_path, capsys):
    control = _write(tmp_path, "ctl", [("TE1", 1000, 2000, "heterozygous", 0.2, 3, 12)])
    rc = score_absence.main([
        "--truth", str(_truth(tmp_path)),
        "--absences", str(_write(tmp_path, "s", ABSENCES)),
        "--annotation", str(_annotation(tmp_path)), "--control", str(control),
        "--label", "x", "--include-somatic", "--include-non-te",
    ])  # fmt: skip
    assert rc == 0
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 1
    row = dict(zip(COLUMNS, lines[0].split("\t"), strict=True))
    assert (row["n_truth"], row["n_called"], row["tp"], row["control_called"]) == (
        "6", "6", "4", "1")  # fmt: skip
