> **Implemented 2026-11-26.** Final details that differ from this text are listed in docs/2026-11-26-long-read-l4.md ("Where the plan and the code differ").

# Long-read L4: consensus, exact placement, TSDs, clip-only calls — implementation plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task.

**Goal:** Add `lr-place` so every long-read call gets a consensus, an exact
breakpoint, an observed TSD and an insert sequence; split adjacent
(composite) insertions; place clip-only calls; and pass the L4 gate.

**Architecture:** A new stage after `lr-call`. `consensus.py` wraps abPOA /
spoa behind one function with an `auto` engine probe. `place.py` holds pure
placement logic (segments, junction geometry with TE-end trimming,
composite split, clip-only sides) plus one minimap2 run for junction pieces
and one for consensus TE annotation. A new `lr-sites` table and an insert
FASTA are the outputs. A new short-read ONT-HQ data set is built outside
RelocaTE3 (toolkit + workspace) and only symlinked.

**Tech Stack:** Python 3.12 (pixi), pysam, minimap2 2.31, pyabpoa 1.5.7,
pyspoa 0.3.x, pytest; PBSIM3 in the `simulate_data` toolkit.

Design: `plans/2026-11-25-long-read-l4-design.md` (approved 2026-11-25;
engine decision 2026-11-26).

---

## Fixed facts

| Name | Value |
|---|---|
| RelocaTE3 worktree | `/bigdata/stajichlab/nmath020/github/github_tools/RelocaTE/RelocaTE3_jason/RelocaTE3-lr-l4`, branch `feat/long-read-l4` from main `302c546` |
| Toolkit | `/rhome/nmath020/bigdata/github/github_tools/data_sim/simulate_data`, branch `feat/refactor-replan` (79e6b7f, local only). Work in a toolkit worktree on a new branch `feat/longread-read-length` |
| Workspace | `/rhome/nmath020/wessler_bigdata/rice/make_simulated_genome/make_simulation_new` (not git). Existing pipeline `pipeline/make_chr3_lr_small/` (defaults.sh, lib.sh, 01–04 steps, submit.sh, README.md) — template for the new one |
| Panel (long reads) | `tests/data/longread_small` -> `.../make_simulation_new/results/chr3_lr_small` |
| New panel (short reads) | `.../make_simulation_new/results/chr3_lr_short` -> symlink `tests/data/longread_short` (gitignored) |
| Genome | `tests/data/sim_genome/MSU7.Chr3_2M.fa` (`Chr3`) |
| Truth | `truth_events.tsv`; all 200 TSDs equal `reference[position - tsd_length : position]` (checked 2026-11-25) |
| Signatures | carry the insert (or clipped bases) and 200 bp read flanks (`SignatureParams.flank = 200`); CLIP: inner flank only |
| CPU note | `pyabpoa` from bioconda needs AVX2: SIGILL on Opteron 6376 (`batch`, `preempt` abu_dhabi). Run abPOA tests/gates on `epyc` or a compute node with AVX2; tests must skip abPOA cases when the probe fails |
| Run tests | `pixi run --frozen python -m pytest -o addopts="" -q -p no:cacheprovider <files>` |
| Lint | `PRE_COMMIT_HOME=/scratch/nmath020/$SLURM_JOB_ID/pre-commit pixi exec --spec pre-commit --spec python=3.11 pre-commit run --files <files>` |

Rules: compute only on compute nodes or via sbatch; never bare `git
stash`; short-read modules untouched; one implementer per worktree; no
simulation code in RelocaTE3; commits end with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and
`Claude-Session: https://claude.ai/code/session_01CT7G8cegsRz9swmwiAErPL`.

### Measurements behind this plan (2026-11-25, scratch experiment)

On the 20x panel calls (L3 PASS spanning, 196 matched per platform), with
segments `left_flank + insert + right_flank` (full 200 bp flanks, <= 20
reads by read id), consensus, junction pieces = first 300 / last 300 bp of
the consensus, `minimap2 -c -x map-ont --secondary=no` vs the genome:

| Variant | HiFi exact bp / TSD | ONT-HQ exact bp / TSD |
|---|---|---|
| L3 position (no placement) | 13 / – | 10 / – |
| junction ends as aligned | 142 / 96 | 141 / 96 |
| **trimmed at TE ends in the consensus** | **190 / 185** | **190 / 184–185** |

Trimming rule: annotate the consensus vs the TE library (L3 flags); TE
span in consensus = [min hit qstart, max hit qend). If the left piece's
aligned query end `lqe` > TE start `tqs`, breakpoint -= (lqe - tqs). If the
right piece's aligned query start in consensus coordinates `rq0` < TE end
`tqe`, right start += (tqe - rq0). Remaining misses: composite sites (no
TSD; handled by Task 6), a few 1–2 bp TE-end hit truncations.

Engines (same EPYC node): abPOA 37 s / 19 s, 1.3–1.6 GB; spoa 132 s /
155 s, 5.2 GB; identical accuracy (spoa 1 TSD fewer on ONT-HQ).

---

### Task 0: baseline

Confirm the symlink resolves and is untracked; run the full suite on a
compute node; record counts (expected ~1142 passed). No commit.

---

### Task D1: toolkit read-length options (simulate_data, not RelocaTE3)

Worktree: `git -C <toolkit> worktree add -b feat/longread-read-length
../simulate_data-read-length feat/refactor-replan`. Follow the toolkit's
own conventions (its tests, `pixi` env, lint; read its README/AGENTS).

- `simulate-data longread-panel-reads` gains `--length-mean INT` and
  `--length-sd INT` (default: the platform's values from `PLATFORMS`).
  They override `Platform.length_mean/length_sd` for every simulated set
  (`dataclasses.replace`), are validated (> 0), and are written into each
  set's simulation record (the file `write_simulation_record` writes) so
  `check_complete` refuses a finished set made with other lengths.
- `build_pbsim_command` already takes the `Platform`; no change there.
- Tests (TDD): override reaches the PBSIM3 command; default unchanged;
  record contains the lengths; `check_complete` refuses a length mismatch;
  bad values rejected.
- Docs: a short entry in the toolkit's docs for the new options.
- Commit on `feat/longread-read-length`; then fast-forward/merge into
  `feat/refactor-replan` (local, as in L1a). Report SHAs.

### Task D2: workspace short-read panel (make_simulation_new, sbatch)

- New `pipeline/make_chr3_lr_short/` modeled on `make_chr3_lr_small/`:
  no truth rebuild — it reuses
  `results/chr3_lr_small/truth/genomes/sample_h1.fa` (checked:
  `.complete` present) and copies/links `truth_events.tsv`,
  `config/te_library.fa`, `config/backbone.fa` into
  `results/chr3_lr_short/` (symlinks to the small panel, recorded in
  build info with sha256).
- Reads: ONT-HQ only, coverage 20, replicates 1, `--length-mean 4000
  --length-sd 2000`, plus the reference-only control (toolkit default).
  Manifest `panel_manifest.tsv` in the same format (platform `ont-hq`,
  sample `cov20x_rep1`).
- Check step: the toolkit's `check-longread-panel` if it fits; else a
  small check of read-length median (~4 kb) and manifest shape.
- `build_info.tsv` with pipeline sha256 rows; `.complete` guard; logs in
  `logs/chr3_lr_short/`; README with commands.
- Submit with sbatch (`epyc`). Afterwards measure: read-length median;
  how many of the 200 truth sites have zero reads spanning insert+2x200 bp
  (expected clip-only). Report both. If fewer than ~20 sites are
  clip-only, stop and report (the controller may lower the mean).

### Task D3: RelocaTE3 link and shape test

- `ln -s .../results/chr3_lr_short tests/data/longread_short`; add the
  path to `.gitignore` next to `longread_small`.
- `tests/longread_short_panel_test.py`: same lookup pattern as
  `tests/longread_small_panel_test.py` (env var
  `RELOCATE3_LR_SHORT_PANEL`, else the link; skip naming the path):
  manifest has one `ont-hq` 20x row with existing reads and control; truth
  has 200 rows; `.complete` exists.
- `docs/long-read-test-panel.md`: a section for the short panel (where it
  is built, how to link).
- Commit `tests: link the short-read long-read panel`.

---

### Task 1: dependencies and the consensus wrapper

**Files:** `pixi.toml` (+ `pixi.lock` via `pixi add`/`pixi install` on a
compute node), create `src/RelocaTE3/longread/consensus.py`, test
`tests/longread_consensus_test.py`.

- Add `pyabpoa = ">=1.5.7"` and `pyspoa = ">=0.3"` to the default
  dependencies (bioconda). Run `pixi install`; commit `pixi.toml` and
  `pixi.lock`. Confirm `pixi run --frozen python -c "import spoa"` works on
  the node and record whether `import pyabpoa` works there.
- `consensus.py`:

```python
ENGINES = ("auto", "abpoa", "spoa")

def abpoa_available() -> bool:
    """True when pyabpoa imports in a child process (it can SIGILL without AVX2)."""
    # subprocess.run([sys.executable, "-c", "import pyabpoa as p; p.msa_aligner()"],
    #                capture_output=True, timeout=60).returncode == 0; cache the result

def resolve_engine(name: str) -> str:
    """'auto' -> 'abpoa' if abpoa_available() else 'spoa' (log a WARNING).
    'abpoa' when unavailable -> RuntimeError naming AVX2 and the fallback.
    Unknown -> ValueError."""

def consensus(seqs: Sequence[str], engine: str) -> str:
    """Consensus of >= 1 sequences. One sequence is returned unchanged.
    abpoa: pyabpoa.msa_aligner().msa(seqs, out_cons=True, out_msa=False).cons_seq[0]
    spoa:  spoa.poa(list(seqs))[0]
    Empty input -> ValueError. Upper-cases output."""
```
- Tests: one sequence passes through; three noisy copies of a 300 bp
  random sequence (2% substitutions, fixed seed) give back the original
  with both engines; empty -> ValueError; unknown engine -> ValueError;
  `resolve_engine("auto")` with `abpoa_available` monkeypatched False ->
  `"spoa"` and a WARNING; `resolve_engine("abpoa")` unavailable ->
  RuntimeError. abPOA cases `skipif(not abpoa_available())`.
- Commit `longread: consensus wrapper (abPOA with spoa fallback)`.

### Task 2: model and `lr-sites` table

**Files:** `model.py`, `tables.py`, tests.

- `Placement` enum: `consensus`, `single_read`, `unplaced`, `one_sided`
  (same `__str__`/`__format__` pair as other enums).
- Frozen `Site`:
  `call: Call` fields flattened is awkward; instead
  `Site(site_id, call: Call, breakpoint: int, tsd: str, placement:
  Placement, consensus_length: int, insert_length: int, families:
  tuple[str, ...], split_from: str, te_sequence: str)` where
  `split_from == ""` unless split; `te_sequence` is not written to the
  table (FASTA only). Validation: `breakpoint >= 0`; `tsd` only ACGTN.
- `lr-sites` columns: `site_id`, then every `lr-calls` column except
  `call_id` replaced by `call_id` (kept as provenance), then
  `breakpoint`, `tsd`, `tsd_length`, `placement`, `consensus_length`,
  `insert_length`, `families`, `split_from`. `position` = `breakpoint`
  when placed, else the call's position.
- `_write_table` / `_parse_schema_line` gain optional extra metadata
  (`consensus_engine=...`) written after the required keys and returned
  in the meta dict; `write_sites(..., consensus_engine=...)`,
  `read_sites()`.
- Tests: round trip (placed, unplaced, split, nested families); meta has
  `consensus_engine`; `tsd` with a bad character refused.
- Commit `longread: lr-sites table`.

### Task 3: placement geometry (pure functions)

**Files:** create `src/RelocaTE3/longread/place.py`, test
`tests/longread_place_test.py`. Hand-built inputs; expected values worked
by hand.

```python
FLANK = 200          # must equal SignatureParams.flank
JUNCTION_INSERT = 100
MAX_READS = 20
WINDOW = 1000        # junction must align within this of the call position

def spanning_segments(sigs, flank=FLANK, max_reads=MAX_READS) -> list[str]:
    """left_flank + sequence + right_flank of INS/SPLIT_INS signatures with
    full flanks on both sides; one per read (longest insert if a read has
    several); first max_reads by read_id."""

def junction_pieces(cons, flank=FLANK, j=JUNCTION_INSERT) -> tuple[str, str]:
    """(cons[:flank + j], cons[-(flank + j):])."""

@dataclass(frozen=True)
class JunctionHit:   # one PAF line, '+' strand, on the call's sequence
    q_start: int; q_end: int; q_len: int; t_start: int; t_end: int

def te_span(hits: Sequence[TeHit]) -> tuple[int, int] | None:
    """(min query_start, max query_end) of kept TE hits on the consensus."""

def breakpoint_and_tsd(left: JunctionHit, right: JunctionHit, cons_len: int,
                       te: tuple[int, int] | None, ref: str, ref_offset: int
                       ) -> tuple[int, str]:
    """breakpoint = left.t_end, minus (left.q_end - te[0]) when the left
    alignment runs into the TE; right_start = right.t_start, plus
    (te[1] - rq0) when the right alignment starts inside the TE, where
    rq0 = cons_len - right.q_len + right.q_start. tsd = ref[right_start :
    breakpoint] when right_start < breakpoint else ''."""

def pick_junction(hits, seq_id, position, side) -> JunctionHit | None:
    """'+' strand hits on seq_id within WINDOW of position; left: smallest
    q_start; right: largest q_end; None if none."""
```

Tests: synthetic consensus `ref[p-200:p] + TE + ref[p-L:p+200]` for L in
{0, 3, 5, 8} with hand-made `JunctionHit`s -> exact breakpoint and TSD;
a TE whose first base equals `ref[p]` (alignment overshoot by 1) ->
trimmed back to p; a TE whose last bases equal the bases before the TSD
-> right start trimmed forward; no TE span -> untrimmed; `pick_junction`
rejects a hit 1001 bp away and a `-` hit; `spanning_segments` drops a read
with a 150 bp flank, keeps one per read, caps at 20 by read id.

Commit `longread: placement geometry`.

### Task 4: placement run (consensus, minimap2, assembly of sites)

**Files:** `place.py`, tests.

```python
JUNCTION_MINIMAP2_ARGS = ("-c", "-x", "map-ont", "--secondary=no")

def place_calls(calls, clusters, signatures, genome: Path, te_library: Path,
                *, engine: str, threads: int, workdir: Path,
                stats: dict[str, int] | None = None) -> list[Site]:
```
- For each call (all tiers; clip-only handled in Task 7 — until then
  `unplaced`): segments -> consensus (>= 2) / single read (1) /
  `unplaced` (0, breakpoint = call position, tsd '', te_sequence '').
- One minimap2 run for all junction pieces (names `<call_id>|L`,
  `<call_id>|R`) vs `genome`; one TE annotation of all consensuses with
  `annotate.py`'s flags (reuse `te_minimap2_command`/`parse_paf_line`;
  name = call_id). Temp files in a `TemporaryDirectory(dir=workdir)`.
- Breakpoint/TSD via Task 3. If either junction is missing ->
  `unplaced` (keep the call position). `insert_length` = consensus length
  - 2*FLANK (>= 0); `te_sequence` = consensus[te span]; `families` =
  families of TE hits in query order, merging runs of the same family.
- `site_id` = `{reference_id}:{sequence_id}:{breakpoint}` with `.1`, `.2`
  on repeats; output ordered by (ref, seq, breakpoint, call_id).
- Deterministic: sorted inputs; minimap2 output grouped then sorted.
- Tests: integration with real minimap2 on a synthetic genome (random
  20 kb, seed fixed) with a 1 kb TE inserted with an 5 bp TSD and 4
  simulated reads (2% errors): exact breakpoint and TSD, placement
  `consensus`; one read -> `single_read`; no full-flank read ->
  `unplaced`; stats keys.
- Commit `longread: placement run`.

### Task 5: dedup of placed sites

After placement, two PASS sites of the same family whose breakpoints lie
within the read type's cluster window are one site: keep the one with
more reads (tie: placed before unplaced, then site_id); the other gets the
filter reason `duplicate` (new `FilterReason.DUPLICATE`, written last).
Tests for keep/drop and different families kept. Commit
`longread: collapse duplicate placed sites`.

### Task 6: composite split and nested flag

Rules (module docstring):
- TE pieces in the consensus insert = TE hits merged per family run.
  Two adjacent pieces with an uncovered gap `g` (consensus bases between)
  of >= 10 bp: search `g` in `ref[position - WINDOW : position + WINDOW]`
  (exact first; else best Hamming match with <= 10% mismatches at the
  same length; ties -> leftmost). Found at `s`:
  - first site: breakpoint from the left junction (trimmed at piece 1
    start); its right end is `s`-anchored: TSD1 = `ref[s : bp1]` if
    `s < bp1` else ''.
  - second site: breakpoint `bp2 = s + len(g)`; TSD2 = `ref[rs : bp2]`
    where `rs` = right junction start (trimmed at the last piece end) if
    `rs < bp2`.
  - families: piece families; `split_from` = original call_id; both
    inherit the call's tier, filters and counts.
- Gap < 10 bp or not found -> one site, `families` = ordered list
  (nested), not split.
- Tests: `ref[..p1] + A + ref[p1-5 : p2] + B + ref[p2-3 ..]` with p2-p1 =
  26 -> two sites at p1 and p2 with TSDs of 5 and 3; `Retro1 + mPing +
  Retro1` with no gap -> one site, families `Retro1,mPing,Retro1`; gap
  not in the reference -> one site.
- Commit `longread: split composite inserts; flag nested TEs`.

### Task 7: clip-only placement

- For `CLIP_ONLY` calls: left side = signatures with `clip_side=RIGHT`
  (clipped at alignment end): segment = `left_flank + sequence[:300]`
  with a full 200 bp flank and >= 100 clipped bases; right side =
  `clip_side=LEFT`: `sequence[-300:] + right_flank`. Consensus per side
  (same rules). Junctions: left piece = left consensus; right piece =
  right consensus; aligned in the same minimap2 run.
- TE span per side from the TE annotation of each side's consensus; trim
  as in Task 3 (left: TE start; right: TE end).
- Both sides: breakpoint and TSD as in Task 3; `placement=consensus`;
  families must agree (else keep the call's family and add nothing; log).
  One side only: `one_sided`, breakpoint from that side, tsd ''.
  `te_sequence` = '' (insert not fully seen); `insert_length` = 0.
- Tests with synthetic clipped reads on the synthetic genome; one-sided.
- Commit `longread: clip-only placement`.

### Task 8: `lr-place` subcommand and insert FASTA

- `lr-place`: `--sample`, `-o`, `--calls`, `--clusters`,
  `--signatures`, `--genome`, `--te-library` (required),
  `--consensus-engine {auto,abpoa,spoa}` (default auto), `--threads`.
  Inputs must share read_type/reference_id (reuse `_check_same_origin`).
  Outputs `<sample>.sites.tsv.gz` (meta `consensus_engine=<resolved>`) and
  `<sample>.te_insertions.fa` (one record per site with a non-empty
  `te_sequence`: `>{site_id} family={families} tsd={tsd} placement=...`,
  60-column lines, `.partial` then rename, refuse existing). Timing stage
  `lr-place` (records_in = calls, records_out = sites). Help "Long reads,
  6/6"; renumber the others to /6.
- Tests: help; refuse existing; mismatched inputs; end to end (needs
  tools) on the synthetic 1 kb insert through six stages -> one PASS site
  at the exact insertion point with the TSD, FASTA has one record.
- Commit `longread: lr-place subcommand`.

### Task 9: panel end-to-end test

`tests/longread_small_panel_sites_test.py`: six stages on hifi
`cov5x_rep1` (threads 2, engine `auto`); assert >= 150 PASS spanning
sites; >= 80% of PASS spanning sites within 50 bp of truth have the exact
breakpoint (5x, loose); timing rows for six stages. Report measured time
and the exactness numbers. Commit.

### Task 10: gate scorer `validation/longread_l4/score_placement.py`

Reuse L3's matching by importing `validation/longread_l3/score_calls.py`
(`sys.path` insert of its directory; import `greedy_match`, `read_truth`).
- Scored sites: PASS and tier in `--tiers` (default `spanning`; the
  short-set run passes `spanning,clip_only`); position = `breakpoint`.
- Columns: `label n_truth n_scored tp recall precision f1 bp_exact
  bp_exact_rate tsd_exact tsd_exact_rate placed unplaced one_sided
  split_sites control_scored`, plus `--per-family` and `--tsd-lengths
  PATH` (truth length vs called length counts) outputs.
- `--long-te-min 4000` with `--te-lengths` from the library FASTA:
  report recall on truth sites whose TE is >= that length (columns
  `n_long`, `tp_long`, `recall_long`).
- Tests by hand as in L3 (exact vs off-by-one, TSD mismatch, tiers
  option, long-TE subset, control).
- Commit `validation: L4 placement scorer`.

### Task 11: gate script `validation/longread_l4/run_gate.slurm` + README

Copy the L3 gate; add `lr-place` (skip if output exists; stale checks
against calls/clusters/signatures); partition `epyc` (abPOA needs AVX2);
run both panels: main panel (4 rows) and short panel (1 row,
`--tiers spanning,clip_only`). Verdict:
- main panel 20x ONT-HQ and HiFi: recall >= 0.95, precision >= 0.95,
  `bp_exact_rate` >= 0.90, `tsd_exact_rate` >= 0.90;
- short panel ONT-HQ 20x: recall >= `MIN_SHORT_RECALL` (0.80),
  precision >= `MIN_SHORT_PRECISION` (0.95).
README as in L3. `bash -n`, shellcheck. Commit.

### Task 12: run the gate (controller)

sbatch; read results. If the short-panel thresholds fail on the baseline,
stop and bring the numbers to the maintainer (thresholds were "set after
a baseline"). Do not tune silently.

### Task 13: docs and PR

Results note `docs/2026-11-xx-long-read-l4.md` (gate, exactness, TSD
lengths, engine and CPU finding, timing, known limits, plan vs code),
"Implemented" pointers in the design and plan, full suite, lint, push over
HTTPS, PR; merge only when the maintainer says so.
