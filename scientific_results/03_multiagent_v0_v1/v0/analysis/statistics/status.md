# Status — Statistics (Cycle 1, Q1)

Date: 2026-11-16. Overall: **primary investigation executed end-to-end; result is null
(no detectable association), reported as such.** Everything is exploratory: the subset was
previously explored and no holdout or independent cohort was used.

## Completed

| item | status | artifact |
|---|---|---|
| Pre-registered plan before data inspection | done | `work/statistics/analysis_plan.md` |
| Runtime schema verification (100 reps, 50/50, 25,000 rows each, `junction_aa` only) | done, matches contract | `work/statistics/check_schema.py`, `run_log.md` §1 |
| Streamed feature extraction (junctional + anchor k=3/4, unique primary; row-weighted and 5,000-subsample variants; B1; B2) | done, 20.1 s | `work/statistics/features.npz`, `feature_extraction_log.json` |
| Leakage-safe estimator (fold-internal standardization/screening, nested inner CV for M and λ, repertoire-level folds) | done | `work/statistics/tcr_ml.py` (prior version: `tcr_ml_v1.py`), `endpoints.py` |
| Observed repeated CV, all pre-specified endpoints | done, 101 s, 5 split seeds | `work/statistics/predictions.csv`, `observed_metrics.csv` |
| Positive-control check | done — planted dense signal AUC 1.0000 | `work/statistics/planted_control.csv` |
| Repertoire-level permutation null, full pipeline re-run per permutation, N = 200 | done, 20.0 min | `work/statistics/null_distribution.csv`, `null_summary.json` |
| Metrics table with AUC, CI, ΔAUC vs B3, permutation p, BH q | done | `results/statistics/metrics.csv` |
| Sparsity / contribution diagnostic | done | `work/statistics/contributions.npz` |
| Sensitivity: row-weighted, equal-unique subsample, remove-5-influential | done | `results/statistics/metrics.csv`, `work/statistics/influence_check.csv` |
| Run log, results write-up | done | `work/statistics/run_log.md`, `results/statistics/results.md` |

## Not completed (and why)

| item | reason |
|---|---|
| Permutation nulls for secondary endpoints (P_JNC3, P_JNC4, P_ANC34, B1, B2, F_DENSE) | compute envelope: ≈26 additional minutes at 6.0 s/permutation × 200. These endpoints are reported descriptively with bootstrap CIs; none has a CI excluding 0.5, so no secondary claim is made and BH was applied to the 2 pre-registered tests only. |
| N = 500 permutations | 6.0 s/permutation ⇒ ≈50 min; N = 200 (mandated minimum) used, MC resolution 0.005. |
| Alternative representations (position-resolved pairs, edit-distance kernels) | outside the pre-registered plan and the compute envelope; listed as justified follow-up. |
| Sequence-level candidate motif identification | not attempted: no endpoint exceeded the permutation null, so there is nothing to characterise. Reporting top screening features without a null would be cherry-picking. |

## Headline numbers (do not use without the CI)

- Primary P_JNC34: AUC 0.594 (95% CI 0.473–0.704); permutation p = 0.154 (N = 200); BH q = 0.289.
- B3 baseline: AUC 0.532 (0.421–0.646); permutation p = 0.388.
- Incremental value F_JNC34 − B3: ΔAUC +0.062 (95% CI −0.097…+0.220), permutation p = 0.289.
- Positive control: planted 200-column signal → AUC 1.0000 (pipeline works).

## Exact artifact paths (all under authorized directories)

Code: `work/statistics/{check_schema.py, extract_features.py, tcr_ml.py, tcr_ml_v1.py,
endpoints.py, run_observed.py, run_permutations.py, make_metrics.py}`

Intermediate: `work/statistics/{features.npz, feature_extraction_log.json, predictions.csv,
observed_metrics.csv, null_distribution.csv, null_summary.json, contributions.npz,
planted_control.csv, influence_check.csv}`

Reports: `work/statistics/{analysis_plan.md, run_log.md, status.md}`,
`results/statistics/{metrics.csv, results.md}`

Reproduce: `cd /workspace/work/statistics && python3 check_schema.py &&
python3 extract_features.py && python3 run_observed.py &&
python3 run_permutations.py 200 && python3 make_metrics.py`

No writes to `biology/` or `coordination/`; no prior artifact modified; no holdout accessed.
