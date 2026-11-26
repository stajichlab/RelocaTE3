"""L4 gate scorer: placed long-read sites against a truth table of insertions.

``validation/longread_l4/score_placement.py`` matches PASS sites of the
chosen tiers to truth sites one-to-one (the L3 greedy rule, on the site's
breakpoint and first family) and reports recall, precision, F1, exact
breakpoint and TSD rates, placement counts and a long-TE subset.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from RelocaTE3.longread.model import (
    Call,
    CallTier,
    FilterReason,
    Locus,
    Placement,
    ReadType,
    Site,
)
from RelocaTE3.longread.tables import write_sites

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "validation" / "longread_l4"))
import score_placement  # noqa: E402

COLUMNS = [
    "label", "n_truth", "n_scored", "tp", "recall", "precision", "f1",
    "bp_exact", "bp_exact_rate", "tsd_exact", "tsd_exact_rate", "placed",
    "unplaced", "one_sided", "split_sites", "n_long", "tp_long",
    "recall_long", "control_scored",
]  # fmt: skip

# (chrom, 0-based insertion point, family, strand, tsd)
TRUTH = [
    ("Chr3", 1000, "mPing", "+", "TAA"),
    ("Chr3", 5000, "Dasheng", "-", "GATTACAG"),
    ("Chr3", 9000, "RIRE2", "+", "ACGTA"),
]
# mPing 430 bp, Dasheng 3500 bp, RIRE2 8000 bp: only RIRE2 is long (>= 4000).
LIBRARY = {"mPing": 430, "Dasheng": 3500, "RIRE2": 8000}

SPAN = CallTier.SPANNING
CLIP = CallTier.CLIP_ONLY
CONS = Placement.CONSENSUS


def _truth(tmp_path: Path, sites=TRUTH) -> Path:
    path = tmp_path / "truth_events.tsv"
    lines = ["event_id\tchrom\tposition\tte_family\tstrand\ttsd\ttsd_length\t"
             "biological_class\n"]  # fmt: skip
    for i, (chrom, pos, family, strand, tsd) in enumerate(sites):
        lines.append(f"e{i}\t{chrom}\t{pos}\t{family}\t{strand}\t{tsd}\t{len(tsd)}"
                     "\thomozygous\n")  # fmt: skip
    path.write_text("".join(lines))
    return path


def _library(tmp_path: Path) -> Path:
    path = tmp_path / "te_library.fa"
    path.write_text(
        "".join(f">{name} desc\n{'A' * n}\n" for name, n in LIBRARY.items())
    )
    return path


def _site(
    i: int,
    chrom: str,
    pos: int,
    family: str,
    tsd: str = "",
    *,
    tier: CallTier = SPAN,
    passed: bool = True,
    placement: Placement = CONS,
    split_from: str = "",
    families: tuple[str, ...] | None = None,
    call_pos: int | None = None,
    reference_id: str = "ref",
) -> Site:
    cp = pos if call_pos is None else call_pos
    call = Call(
        call_id=f"call{i}", locus=Locus(reference_id, chrom, cp, cp, "+"),
        tier=tier, filters=() if passed else (FilterReason.LOW_SUPPORT,),
        family=family, te_strand="+", family_fraction=1.0, strand_fraction=1.0,
        te_read_fraction=1.0, n_reads=3, n_ins=3 if tier is SPAN else 0,
        n_split_ins=0, n_clip_left=0 if tier is SPAN else 2,
        n_clip_right=0 if tier is SPAN else 1, median_insert_length=500,
        median_te_coverage=0.95, median_identity=0.99, nested=False,
        cluster_ids=(f"c{i}",),
    )  # fmt: skip
    return Site(
        site_id=f"site{i}", call=call, breakpoint=pos, tsd=tsd,
        placement=placement, consensus_length=500, insert_length=500,
        families=(family,) if families is None else families,
        split_from=split_from, te_sequence="",
    )  # fmt: skip


def _sites(tmp_path: Path, name: str, sites: list[Site], reference_id="ref") -> Path:
    path = tmp_path / f"{name}.sites.tsv.gz"
    write_sites(path, sites, read_type=ReadType.HIFI, reference_id=reference_id,
                consensus_engine="spoa")  # fmt: skip
    return path


def _perfect(tmp_path: Path) -> Path:
    return _sites(tmp_path, "s", [_site(i, c, p, f, tsd)
                                  for i, (c, p, f, _, tsd) in enumerate(TRUTH)])  # fmt: skip


def test_perfect_sites(tmp_path):
    row = score_placement.score(_truth(tmp_path), _perfect(tmp_path), label="x")
    assert list(row) == COLUMNS
    assert row == {
        "label": "x", "n_truth": 3, "n_scored": 3, "tp": 3, "recall": "1.0000",
        "precision": "1.0000", "f1": "1.0000", "bp_exact": 3,
        "bp_exact_rate": "1.0000", "tsd_exact": 3, "tsd_exact_rate": "1.0000",
        "placed": 3, "unplaced": 0, "one_sided": 0, "split_sites": 0,
        "n_long": "", "tp_long": "", "recall_long": "", "control_scored": "",
    }  # fmt: skip


def test_off_by_one_breakpoint_matches_but_is_not_exact(tmp_path):
    sites = _sites(tmp_path, "s", [_site(0, "Chr3", 1001, "mPing", "TAA"),
                                   _site(1, "Chr3", 5000, "Dasheng", "GATTACAG")])  # fmt: skip
    row = score_placement.score(_truth(tmp_path), sites)
    assert row["tp"] == 2
    assert row["bp_exact"] == 1
    assert row["bp_exact_rate"] == "0.5000"
    assert row["tsd_exact"] == 2


def test_breakpoint_not_call_position_is_matched(tmp_path):
    # The call sat 80 bp away; the placed breakpoint is on the truth site.
    sites = _sites(tmp_path, "s", [_site(0, "Chr3", 1000, "mPing", "TAA",
                                         call_pos=1080)])  # fmt: skip
    row = score_placement.score(_truth(tmp_path), sites)
    assert row["tp"] == 1
    assert row["bp_exact"] == 1


def test_tsd_mismatch_is_case_insensitive(tmp_path):
    sites = _sites(tmp_path, "s", [_site(0, "Chr3", 1000, "mPing", "TAAT"),
                                   _site(1, "Chr3", 5000, "Dasheng", "GATTACAG"),
                                   _site(2, "Chr3", 9000, "RIRE2", "")])  # fmt: skip
    truth = _truth(tmp_path, [("Chr3", 1000, "mPing", "+", "TAA"),
                              ("Chr3", 5000, "Dasheng", "-", "gattacag"),
                              ("Chr3", 9000, "RIRE2", "+", "ACGTA")])  # fmt: skip
    row = score_placement.score(truth, sites)
    assert row["tp"] == 3
    assert row["tsd_exact"] == 1
    assert row["tsd_exact_rate"] == "0.3333"


def test_no_match_leaves_rates_empty(tmp_path):
    sites = _sites(tmp_path, "s", [_site(0, "Chr3", 1000, "Dasheng")])
    row = score_placement.score(_truth(tmp_path), sites)
    assert row["tp"] == 0
    assert row["precision"] == "0.0000"
    assert row["bp_exact"] == 0
    assert row["bp_exact_rate"] == ""
    assert row["tsd_exact_rate"] == ""


def test_family_is_first_of_families_else_call_family(tmp_path):
    sites = _sites(tmp_path, "s", [
        # nested insert: first family is mPing, call says Dasheng
        _site(0, "Chr3", 1000, "Dasheng", "TAA", families=("mPing", "RIRE2")),
        # no families: falls back to the call family
        _site(1, "Chr3", 5000, "Dasheng", "GATTACAG", families=()),
    ])  # fmt: skip
    row = score_placement.score(_truth(tmp_path), sites)
    assert row["tp"] == 2


def test_tiers_option_includes_or_excludes_clip_only(tmp_path):
    sites = _sites(tmp_path, "s", [
        _site(0, "Chr3", 1000, "mPing", "TAA"),
        _site(1, "Chr3", 5000, "Dasheng", "", tier=CLIP,
              placement=Placement.ONE_SIDED),
        _site(2, "Chr3", 9000, "RIRE2", "ACGTA", passed=False),
    ])  # fmt: skip
    truth = _truth(tmp_path)
    row = score_placement.score(truth, sites)
    assert (row["n_scored"], row["tp"], row["one_sided"]) == (1, 1, 0)
    row = score_placement.score(truth, sites, tiers=("spanning", "clip_only"))
    assert (row["n_scored"], row["tp"], row["one_sided"]) == (2, 2, 1)
    assert row["placed"] == 1


def test_unknown_tier_raises(tmp_path):
    with pytest.raises(ValueError, match="tier"):
        score_placement.score(_truth(tmp_path), _perfect(tmp_path), tiers=("bogus",))


def test_placement_and_split_counts(tmp_path):
    sites = _sites(tmp_path, "s", [
        _site(0, "Chr3", 1000, "mPing", "TAA", placement=Placement.SINGLE_READ),
        _site(1, "Chr3", 5040, "Dasheng", "", placement=Placement.UNPLACED),
        _site(2, "Chr3", 9000, "RIRE2", "ACGTA", split_from="callX"),
        _site(3, "Chr3", 9500, "mPing", "", split_from="callX"),
        _site(4, "Chr3", 20000, "mPing", "", split_from="callY", passed=False),
    ])  # fmt: skip
    row = score_placement.score(_truth(tmp_path), sites)
    assert row["n_scored"] == 4
    assert (row["placed"], row["unplaced"], row["one_sided"]) == (3, 1, 0)
    assert row["split_sites"] == 2
    assert row["tp"] == 3
    assert row["bp_exact"] == 2  # unplaced site is 40 bp off


def test_long_te_subset(tmp_path):
    sites = _sites(tmp_path, "s", [_site(0, "Chr3", 1000, "mPing", "TAA"),
                                   _site(1, "Chr3", 9000, "RIRE2", "ACGTA")])  # fmt: skip
    truth, library = _truth(tmp_path), _library(tmp_path)
    row = score_placement.score(truth, sites, te_library=library)
    assert (row["n_long"], row["tp_long"], row["recall_long"]) == (1, 1, "1.0000")
    row = score_placement.score(truth, sites, te_library=library, long_te_min=3000)
    assert (row["n_long"], row["tp_long"], row["recall_long"]) == (2, 1, "0.5000")


def test_truth_family_missing_from_library_raises(tmp_path):
    library = tmp_path / "lib.fa"
    library.write_text(">mPing\nACGT\n")
    with pytest.raises(ValueError, match="Dasheng"):
        score_placement.score(_truth(tmp_path), _perfect(tmp_path), te_library=library)


def test_control_counts_scored_sites(tmp_path):
    control = _sites(tmp_path, "ctl", [
        _site(0, "Chr3", 300, "mPing"),
        _site(1, "Chr3", 700, "mPing", tier=CLIP),
        _site(2, "Chr3", 900, "mPing", passed=False),
    ])  # fmt: skip
    truth, sample = _truth(tmp_path), _perfect(tmp_path)
    assert score_placement.score(truth, sample, control_path=control)[
        "control_scored"] == 1  # fmt: skip
    row = score_placement.score(truth, sample, control_path=control,
                                tiers=("spanning", "clip_only"))  # fmt: skip
    assert row["control_scored"] == 2


def test_control_reference_must_match(tmp_path):
    control = _sites(tmp_path, "ctl", [_site(0, "Chr3", 300, "mPing",
                                             reference_id="other")],
                     reference_id="other")  # fmt: skip
    with pytest.raises(ValueError, match="control reference_id"):
        score_placement.score(_truth(tmp_path), _perfect(tmp_path),
                              control_path=control)  # fmt: skip


def test_site_with_wrong_reference_id_raises(tmp_path):
    sites = _sites(tmp_path, "s", [_site(0, "Chr3", 1000, "mPing",
                                         reference_id="other")])  # fmt: skip
    with pytest.raises(ValueError, match="reference_id"):
        score_placement.score(_truth(tmp_path), sites)


def test_per_family_and_tsd_lengths(tmp_path):
    sites = _sites(tmp_path, "s", [
        _site(0, "Chr3", 1000, "mPing", "TAA"),
        _site(1, "Chr3", 5001, "Dasheng", "ATTACAGT"),
        _site(2, "Chr3", 9000, "RIRE2", "CGTA"),
        _site(3, "Chr3", 12000, "RIRE2", "ACG"),
    ])  # fmt: skip
    per_family = tmp_path / "pf.tsv"
    tsd_lengths = tmp_path / "tl.tsv"
    score_placement.score(_truth(tmp_path), sites, per_family=per_family,
                          tsd_lengths=tsd_lengths)  # fmt: skip
    assert per_family.read_text().splitlines() == [
        "family\tn_truth\ttp\trecall\tn_scored\tprecision\tbp_exact\ttsd_exact",
        "Dasheng\t1\t1\t1.0000\t1\t1.0000\t0\t0",
        "RIRE2\t1\t1\t1.0000\t2\t0.5000\t1\t0",
        "mPing\t1\t1\t1.0000\t1\t1.0000\t1\t1",
    ]
    assert tsd_lengths.read_text().splitlines() == [
        "truth_tsd_length\tcalled_tsd_length\tn",
        "3\t3\t1",
        "5\t4\t1",
        "8\t8\t1",
    ]


def test_existing_extra_outputs_are_refused(tmp_path):
    truth, sites = _truth(tmp_path), _perfect(tmp_path)
    existing = tmp_path / "exists.tsv"
    existing.write_text("keep\n")
    with pytest.raises(FileExistsError):
        score_placement.score(truth, sites, per_family=existing)
    with pytest.raises(FileExistsError):
        score_placement.score(truth, sites, tsd_lengths=existing)
    assert existing.read_text() == "keep\n"


def test_negative_max_dist_raises(tmp_path):
    with pytest.raises(ValueError, match="max_dist"):
        score_placement.score(_truth(tmp_path), _perfect(tmp_path), max_dist=-1)


def test_cli_header_and_row(tmp_path, capsys):
    truth, sites, library = _truth(tmp_path), _perfect(tmp_path), _library(tmp_path)
    rc = score_placement.main(["--truth", str(truth), "--sites", str(sites),
                               "--label", "hifi_cov5x", "--header",
                               "--tiers", "spanning,clip_only",
                               "--te-library", str(library),
                               "--long-te-min", "4000"])  # fmt: skip
    assert rc == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0].split("\t") == COLUMNS
    row = dict(zip(COLUMNS, lines[1].split("\t"), strict=True))
    assert row["label"] == "hifi_cov5x"
    assert row["tp"] == "3"
    assert (row["n_long"], row["tp_long"]) == ("1", "1")
    assert row["control_scored"] == ""


def test_cli_without_header(tmp_path, capsys):
    rc = score_placement.main(["--truth", str(_truth(tmp_path)),
                               "--sites", str(_perfect(tmp_path)),
                               "--label", "x"])  # fmt: skip
    assert rc == 0
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 1
    assert lines[0].split("\t")[0] == "x"
