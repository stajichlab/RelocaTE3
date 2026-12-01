"""L5 gate scorer: long-read genotypes against a truth table of insertions.

``validation/longread_l5/score_genotypes.py`` matches PASS sites of the
chosen tiers to truth sites one-to-one (the L3/L4 greedy rule, on the site's
breakpoint and first family) and reports recall, precision, germline genotype
accuracy and the allele-fraction error, with per-group and AF-calibration
tables. Every expected value below is worked out by hand.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from RelocaTE3.longread.model import (
    Call,
    CallTier,
    FilterReason,
    Genotype,
    Locus,
    Placement,
    ReadType,
    Site,
)
from RelocaTE3.longread.tables import write_genotypes

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "validation" / "longread_l5"))
import score_genotypes  # noqa: E402

COLUMNS = [
    "label", "n_truth", "n_scored", "tp", "recall", "precision",
    "germline_matched", "germline_correct", "germline_accuracy", "af_n",
    "af_median_abs_err", "control_scored",
]  # fmt: skip

# (position, biological_class, cellular_fraction, expected_vaf); all Chr3 mPing.
TRUTH = [
    (1000, "homozygous", 1.0, 1.0),
    (2000, "heterozygous", 1.0, 0.5),
    (3000, "heterozygous", 1.0, 0.5),
    (4000, "somatic_insertion", 0.1, 0.05),
    (5000, "somatic_insertion", 0.2, 0.1),
    (6000, "somatic_insertion", 0.4, 0.2),
    (7000, "homozygous", 1.0, 1.0),  # never called
]

# (position, called genotype, allele_fraction)
CALLED = [
    (1000, "homozygous", 0.95),  # correct
    (2000, "heterozygous", 0.55),  # correct
    (3000, "homozygous", 0.80),  # heterozygous called homozygous
    (4000, "somatic_insertion", 0.10),
    (5000, "heterozygous", 0.30),
    (6000, "somatic_insertion", 0.15),
    (20000, "heterozygous", 0.50),  # false positive
]

SPAN = CallTier.SPANNING
CLIP = CallTier.CLIP_ONLY


def _truth(tmp_path: Path, rows=TRUTH) -> Path:
    path = tmp_path / "truth_events.tsv"
    lines = ["event_id\tchrom\tposition\tte_family\tbiological_class\t"
             "cellular_fraction\texpected_vaf\tstrand\ttsd\ttsd_length\n"]  # fmt: skip
    for i, (pos, cls, cf, vaf) in enumerate(rows):
        lines.append(f"e{i}\tChr3\t{pos}\tmPing\t{cls}\t{cf}\t{vaf}\t+\tTAA\t3\n")
    path.write_text("".join(lines))
    return path


def _genotype(
    i: int,
    pos: int,
    genotype: str,
    af: float,
    *,
    family: str = "mPing",
    tier: CallTier = SPAN,
    passed: bool = True,
    reference_id: str = "ref",
) -> Genotype:
    call = Call(
        call_id=f"call{i}", locus=Locus(reference_id, "Chr3", pos, pos, "+"),
        tier=tier, filters=() if passed else (FilterReason.LOW_SUPPORT,),
        family=family, te_strand="+", family_fraction=1.0, strand_fraction=1.0,
        te_read_fraction=1.0, n_reads=3, n_ins=3 if tier is SPAN else 0,
        n_split_ins=0, n_clip_left=0 if tier is SPAN else 2,
        n_clip_right=0 if tier is SPAN else 1, median_insert_length=430,
        median_te_coverage=0.95, median_identity=0.99, nested=False,
        cluster_ids=(f"c{i}",),
    )  # fmt: skip
    site = Site(
        site_id=f"site{i}", call=call, breakpoint=pos, tsd="TAA",
        placement=Placement.CONSENSUS, consensus_length=430, insert_length=430,
        families=(family,), split_from="", te_sequence="",
    )  # fmt: skip
    return Genotype(site=site, alt_reads=3, ref_reads=3, allele_fraction=af,
                    af_low=af, af_high=af, genotype=genotype,
                    genotype_lr=1.0)  # fmt: skip


def _write(tmp_path: Path, name: str, genotypes, reference_id="ref") -> Path:
    path = tmp_path / f"{name}.genotypes.tsv.gz"
    write_genotypes(path, genotypes, read_type=ReadType.HIFI,
                    reference_id=reference_id, consensus_engine="spoa")  # fmt: skip
    return path


def _sample(tmp_path: Path, overrides: dict | None = None) -> Path:
    overrides = overrides or {}
    gts = [_genotype(i, p, g, af, **overrides.get(i, {}))
           for i, (p, g, af) in enumerate(CALLED)]  # fmt: skip
    return _write(tmp_path, "s", gts)


def test_main_row(tmp_path):
    row = score_genotypes.score(_truth(tmp_path), _sample(tmp_path), label="x")
    assert list(row) == COLUMNS
    # 6 of 7 truth matched, 1 false positive of 7 scored. Germline: e0, e1,
    # e2 matched; e0 and e1 called right, e2 (het) called homozygous.
    # AF error over het + somatic matches: 0.05, 0.30, 0.05, 0.20, 0.05.
    assert row == {
        "label": "x", "n_truth": 7, "n_scored": 7, "tp": 6,
        "recall": "0.8571", "precision": "0.8571", "germline_matched": 3,
        "germline_correct": 2, "germline_accuracy": "0.6667", "af_n": 5,
        "af_median_abs_err": "0.0500", "control_scored": "",
    }  # fmt: skip


def test_all_classes_right_gives_full_accuracy(tmp_path):
    gts = [_genotype(0, 1000, "homozygous", 1.0),
           _genotype(1, 2000, "heterozygous", 0.5),
           _genotype(2, 3000, "heterozygous", 0.4)]  # fmt: skip
    row = score_genotypes.score(_truth(tmp_path, TRUTH[:3]), _write(tmp_path, "s", gts))
    assert (row["germline_matched"], row["germline_correct"]) == (3, 3)
    assert row["germline_accuracy"] == "1.0000"
    # het errors 0.0 and 0.1: median 0.05
    assert (row["af_n"], row["af_median_abs_err"]) == (2, "0.0500")


def test_no_match_leaves_rates_empty(tmp_path):
    gts = [_genotype(0, 1000, "homozygous", 1.0, family="Dasheng")]
    row = score_genotypes.score(_truth(tmp_path), _write(tmp_path, "s", gts))
    assert (row["tp"], row["precision"]) == (0, "0.0000")
    assert (row["germline_matched"], row["germline_accuracy"]) == (0, "")
    assert (row["af_n"], row["af_median_abs_err"]) == (0, "")


def test_per_group(tmp_path):
    out = tmp_path / "groups.tsv"
    score_genotypes.score(_truth(tmp_path), _sample(tmp_path), per_group=out)
    assert out.read_text().splitlines() == [
        "group\tn_truth\ttp\trecall\tcalled_homozygous\tcalled_heterozygous\t"
        "called_somatic_insertion\tcalled_other\tmedian_called_af\t"
        "median_expected_vaf\tmedian_abs_af_err",
        "homozygous\t2\t1\t0.5000\t1\t0\t0\t0\t0.9500\t1.0000\t0.0500",
        "heterozygous\t2\t2\t1.0000\t1\t1\t0\t0\t0.6750\t0.5000\t0.1750",
        "somatic_10\t1\t1\t1.0000\t0\t0\t1\t0\t0.1000\t0.0500\t0.0500",
        "somatic_20\t1\t1\t1.0000\t0\t1\t0\t0\t0.3000\t0.1000\t0.2000",
        "somatic_40\t1\t1\t1.0000\t0\t0\t1\t0\t0.1500\t0.2000\t0.0500",
    ]


def test_af_calibration(tmp_path):
    out = tmp_path / "calib.tsv"
    score_genotypes.score(_truth(tmp_path), _sample(tmp_path), af_calibration=out)
    # 0.5 bin: AFs 0.55, 0.80; p10 = 0.55 + 0.1 * 0.25, p90 = 0.55 + 0.9 * 0.25.
    assert out.read_text().splitlines() == [
        "expected_vaf\tn\tmean_af\tmedian_af\tp10_af\tp90_af",
        "1.0\t1\t0.9500\t0.9500\t0.9500\t0.9500",
        "0.5\t2\t0.6750\t0.6750\t0.5750\t0.7750",
        "0.2\t1\t0.1500\t0.1500\t0.1500\t0.1500",
        "0.1\t1\t0.3000\t0.3000\t0.3000\t0.3000",
        "0.05\t1\t0.1000\t0.1000\t0.1000\t0.1000",
    ]


def test_tiers_option(tmp_path):
    # Site 0 (the matched homozygous) is clip-only, site 1 does not PASS.
    sample = _sample(tmp_path, {0: {"tier": CLIP}, 1: {"passed": False}})
    truth = _truth(tmp_path)
    row = score_genotypes.score(truth, sample)  # default spanning,clip_only
    assert (row["n_scored"], row["tp"], row["germline_matched"]) == (6, 5, 2)
    out = tmp_path / "calib.tsv"
    row = score_genotypes.score(truth, sample, tiers=("spanning",),
                                af_calibration=out)  # fmt: skip
    assert (row["n_scored"], row["tp"], row["germline_matched"]) == (5, 4, 1)
    assert row["germline_correct"] == 0  # only e2, called homozygous
    assert out.read_text().splitlines()[1] == "1.0\t0\t\t\t\t"


def test_unknown_tier_raises(tmp_path):
    with pytest.raises(ValueError, match="tier"):
        score_genotypes.score(_truth(tmp_path), _sample(tmp_path), tiers=("bogus",))


def test_control_counts_scored_sites(tmp_path):
    control = _write(tmp_path, "ctl", [
        _genotype(0, 300, "heterozygous", 0.5),
        _genotype(1, 700, "somatic_insertion", 0.1, tier=CLIP),
        _genotype(2, 900, "other", 0.0, passed=False),
    ])  # fmt: skip
    truth, sample = _truth(tmp_path), _sample(tmp_path)
    row = score_genotypes.score(truth, sample, control_path=control)
    assert row["control_scored"] == 2
    row = score_genotypes.score(truth, sample, control_path=control,
                                tiers=("spanning",))  # fmt: skip
    assert row["control_scored"] == 1


def test_control_reference_must_match(tmp_path):
    control = _write(tmp_path, "ctl",
                     [_genotype(0, 300, "heterozygous", 0.5, reference_id="other")],
                     reference_id="other")  # fmt: skip
    with pytest.raises(ValueError, match="control reference_id"):
        score_genotypes.score(_truth(tmp_path), _sample(tmp_path),
                              control_path=control)  # fmt: skip


def test_site_with_wrong_reference_id_raises(tmp_path):
    gts = _write(
        tmp_path, "s", [_genotype(0, 1000, "homozygous", 1.0, reference_id="other")]
    )
    with pytest.raises(ValueError, match="reference_id"):
        score_genotypes.score(_truth(tmp_path), gts)


def test_unknown_biological_class_raises(tmp_path):
    truth = _truth(tmp_path, [(1000, "deletion", 1.0, 1.0)])
    with pytest.raises(ValueError, match="biological_class"):
        score_genotypes.score(truth, _sample(tmp_path))


def test_existing_extra_outputs_are_refused(tmp_path):
    truth, sample = _truth(tmp_path), _sample(tmp_path)
    existing = tmp_path / "exists.tsv"
    existing.write_text("keep\n")
    with pytest.raises(FileExistsError):
        score_genotypes.score(truth, sample, per_group=existing)
    with pytest.raises(FileExistsError):
        score_genotypes.score(truth, sample, af_calibration=existing)
    assert existing.read_text() == "keep\n"


def test_cli_header_and_row(tmp_path, capsys):
    groups = tmp_path / "g.tsv"
    rc = score_genotypes.main(["--truth", str(_truth(tmp_path)),
                               "--genotypes", str(_sample(tmp_path)),
                               "--label", "hifi_cov30x", "--header",
                               "--per-group", str(groups)])  # fmt: skip
    assert rc == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0].split("\t") == COLUMNS
    row = dict(zip(COLUMNS, lines[1].split("\t"), strict=True))
    assert (row["label"], row["tp"], row["germline_correct"]) == ("hifi_cov30x",
                                                                  "6", "2")  # fmt: skip
    assert len(groups.read_text().splitlines()) == 6


def test_cli_without_header(tmp_path, capsys):
    rc = score_genotypes.main(["--truth", str(_truth(tmp_path)),
                               "--genotypes", str(_sample(tmp_path)),
                               "--label", "x"])  # fmt: skip
    assert rc == 0
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 1
    assert lines[0].split("\t")[0] == "x"
