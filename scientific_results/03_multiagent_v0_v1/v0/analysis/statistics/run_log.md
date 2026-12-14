# Run log — Statistics (Q1: junctional k-mer structure vs repertoire label)

Date: 2026-11-16. Author: ML/Statistics Specialist.
Environment: Python 3.11.17, numpy 2.2.6, scipy 1.15.3, pandas 2.2.3.
**scikit-learn unavailable and pip install blocked (proxy 403)** — all models implemented
directly in numpy/scipy. No parallelism used; 1 process.

## 1. Observed schema (runtime-verified, `check_schema.py`)

| item | observed | contract | verdict |
|---|---|---|---|
| metadata rows | 100 | 100 | match |
| metadata columns | `repertoire_id`, `filename`, `label_positive` (bool) | same | match |
| label balance | 50 True / 50 False | 50/50 | match |
| files on disk | 100 `.tsv.gz`, all referenced, no extras | 100 | match |
| sequence columns | `junction_aa` only | same | match |
| rows per file | 25,000 in **all 100** files (line counts) | 25,000 | match |
| residues | 20 standard amino acids, no `X`/`*`/gap/NaN | not specified | usable |
| CDR3 length | 1–26 aa, mode 15, mean 14.8–14.9 | not specified | note |

**Data properties that matter scientifically (not contract violations):**
- unique `junction_aa` per repertoire = 24,977–24,994 of 25,000; duplicate fraction
  0.00024–0.00092. The subset is effectively deduplicated, so row-weighted ≈
  unique-weighted and repeated strings carry essentially no abundance-like information.
- Consequence: the mandatory depth proxies (B2) are **near-degenerate** — `log(unique)`
  spans 6e-4, k=4 richness spans ~0.016 log units, `dup_fraction` spans 7e-4. Depth cannot
  be meaningfully adjusted for, and cannot plausibly explain label structure in this subset.
- Anchor sets are non-empty for all repertoires (≈49,800 anchor k-mer tokens vs ≈246,000
  junctional k=4 tokens per repertoire), so the junctional/anchor split is operative.

No discrepancy requiring a stop was found.

## 2. What was run (in order)

| step | command | wall clock | artifact |
|---|---|---|---|
| schema check | `python3 check_schema.py` | 1.6 s | `run_log.md` (this table) |
| feature extraction | `python3 extract_features.py` | 20.1 s | `features.npz` (10.8 MB), `feature_extraction_log.json` |
| observed CV | `python3 run_observed.py` | 101 s (final code) | `predictions.csv`, `observed_metrics.csv`, `contributions.npz`, `planted_control.csv` |
| permutation benchmark | `python3 run_permutations.py 10` | 61 s | (overwritten) |
| permutation null | `python3 run_permutations.py 200` | **1200 s (20.0 min)** | `null_distribution.csv`, `null_summary.json` |
| metrics + sensitivity | `python3 make_metrics.py` | 68 s | `results/statistics/metrics.csv`, `influence_check.csv` |

Total compute ≈ 24.6 min; peak RSS well below 2 GiB (largest object 100×137,134 float32
≈ 55 MB; the k=4 dense count matrix 100×456,976 uint32 was dropped to observed columns
during extraction).

## 3. Seeds and parameters (recorded)

- Outer CV: stratified 5-fold at repertoire level, seeds {0,1,2,3,4}; reported `auc_seed0`
  is the same protocol used for the permutation comparison.
- Inner CV: 5-fold within training, seed `seed*7919+13`.
- Screening grid M ∈ {50, 200, 1000}; ridge λ = c·mean(diag(XXᵀ)), c ∈ {1e-4, 1e-3, 1e-2, 0.1, 1}.
- Screening rule: |mean difference| / sd on training-fold standardized features; a feature
  must be non-zero in ≥ 2 training repertoires.
- Permutation: repertoire-level label shuffle, rng seed `20261116 + p`, p = 1..200;
  the full pipeline (standardization, screening, inner-CV (M,c), fit, scoring) re-runs inside
  every permutation. Monte-Carlo p = (1+#{null ≥ obs})/(N+1); resolution 0.004975.
- Bootstrap CIs: 2000 repertoire resamples, rng seed 20261116.
- Subsample sensitivity: 5,000 unique sequences per repertoire, rng seed `i` per repertoire.

## 4. Bugs found and fixed

1. `np.char.str_len` on an object array raised `UFuncNoLoopError` during B1 computation.
   Fixed by deriving trim boundaries from the encoded uint8 matrix (no string ops).
2. First timing pass was 6 min for the observed run: `inner_select` re-standardized the
   full 137k-wide matrix once per M value (3× redundant work). Refactored (`tcr_ml.py`,
   keeping `tcr_ml_v1.py` as the prior version) to compute per-column statistics once per
   fold and materialize only the selected columns. **Equivalence check:** the k-mer
   endpoints reproduce v1 exactly (P_JNC3 0.5092, P_JNC34 0.5940, F_JNC34 0.5940 at seed 0).
   Low-dimensional baselines shift slightly (B1 0.5584→0.5588, B3 0.5512→0.5324) because a
   zero-variance column is now centred (pure zero) instead of being left as a non-zero
   constant that acted as an implicit intercept (v1). All reported numbers come from the
   final code; the v1 numbers are not reported.
3. Positive control (in `run_observed.py`): 200 planted label-correlated columns →
   AUC **1.0000**; one planted 0.5-sd column among 137k competitors → AUC 0.594 (screening
   cannot find a single needle at n=100, as expected). The machinery can detect real signal,
   so the near-null results are not a pipeline failure.

## 5. Deviations from the plan

- Permutations cover the pre-registered primary family {P_JNC34, paired delta F_JNC34−B3}
  plus the comparator B3; the other secondary endpoints (P_JNC3, P_JNC4, P_ANC34, B1, B2,
  F_DENSE) are reported with bootstrap CIs only, without their own permutation null, because
  a second 200-permutation pass over those endpoints exceeded the compute envelope
  (≈26 additional minutes). No secondary endpoint shows a CI excluding 0.5, so no secondary
  claim is made and BH was applied to the 2 pre-registered tests only.
- N = 200 (the mandated minimum) rather than 500: 6.0 s/permutation ⇒ 500 would have cost
  ≈50 min.
