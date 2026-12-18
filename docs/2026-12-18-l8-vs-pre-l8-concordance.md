# L8 vs pre-L8 long-read concordance (2026-12-18)

Branch `analysis/l8-concordance` (from main 1fa4314). Requested by the relocate-dev orchestrator; run approved by the user in the `r3-longread` session.

## Purpose
Compare RelocaTE3 long-read calls from L8 (`relocate3-longread-l8`, 1fa4314, arrays 33257513 and 33257595) with pre-L8 (`relocate3-longread`, 2dcbaac). Inputs are read-only (`.run_complete` present for all).

## Scope
- 15 simulated samples (hifi 5x/15x, ont-hq 5x/15x/30x, 3 replicates each) and 5 real ONT lines (A119 A123 EG4 HEG4 NB).
- EXCLUDED: the 3 `hifi_cov30x` samples. data-sim's reference-control rebuilds (jobs 33266040, 33266064, 33266042) were still running, so those results are provisional.

## Commands
```bash
python -m pytest tests/l8_concordance_test.py -q
python scripts/l8_concordance.py | tee logs/l8_concordance.log   # writes results/l8_concordance/*.tsv
```
Outputs: `results/l8_concordance/concordance_by_sample.tsv`, `truth_scores_by_sample.tsv` (`results/` is gitignored, so these are local files).

## Method
- Concordance: 1:1 greedy nearest on (chrom, family name), windows 10 and 100 bp; same rule as relocate-benchmark `scoring/concordance.py`.
- Truth scoring (simulated only): window 10, tsd-interval truth span, family match, truth-ordered greedy; same rule as `score_calls.py`. Re-implemented here; not run through the benchmark's own scorer, so numbers are not yet checked against its reports.
- No parameter changes between versions other than the RelocaTE3 commit; pre-L8 reads and reference are the same panel.

## Results
| | pre-L8 | L8 |
|---|---|---|
| Simulated calls (15 samples) | 5803 | 4814 |
| Real ONT calls (5 lines) | 2634 | 2455 |
| Truth TP / FN / FP (pooled) | 4731 / 2769 / 1072 | 4725 / 2775 / 89 |
| Precision / recall / F1 | 0.815 / 0.631 / 0.711 | 0.982 / 0.630 / 0.767 |

Concordance: every L8 call is also a pre-L8 call (only-L8 = 0 in all 20 samples; shared = all L8 calls at both windows). 989 simulated and 179 real pre-L8 calls are absent from L8.

## Anomalies
- L8 is a strict subset of pre-L8, and 10 bp and 100 bp give identical counts. L8 only removes calls; it moves none.
- Pooled recall is 6 TP lower under L8 (4731 to 4725); the loss is `ont-hq_cov5x_rep1` (-2) and one TP each in `hifi_cov15x_rep2`, `hifi_cov15x_rep3`, `hifi_cov5x_rep2` and `ont-hq_cov15x_rep1`. Not yet checked whether these are real events or window artefacts.
- Real line NB has only 4 calls in both versions (pre-L8 NB earlier had a `failed-dupsig` directory, 2026-12-06).
- Real lines have no truth, so precision there is unmeasured; the 179 removed calls are not classified as ghost or real.

## Next steps
- Rerun with `hifi_cov30x` included once the control rebuilds finish.
- Check the 6 lost TPs and the 4-call NB result.
- Confirm against relocate-benchmark's own scorer.
