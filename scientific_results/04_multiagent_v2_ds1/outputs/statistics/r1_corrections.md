# Cycle 1 corrections note (Statistics). Originals (r1_*.json/txt/py, design_v2*.md) are unchanged; new files are r1c_*.
Code: /workspace/work/statistics/r1c_global.py (merged NaN fix, strict JSON), /workspace/work/statistics/r1c_manual.py (independent one-fold check).
Outputs: r1c_global_and_null.json, r1c_observed_strict.json, r1c_manual_fold_check.json (all written with allow_nan=False; NaN -> null). All executed, exit OK.

## (1) Cycle-1 null, restated; 'strict tail' p dropped
Primary statistic (seed-0 pooled OOF AUC) was degenerate: observed AUC = 0.5 with nothing selected in 5/5 folds.
Permutation null (B=500, identical pipeline incl. re-stratified splits):
| family | obs AUC | null mean / SD | null exactly 0.5 (tie mass) | null with nothing selected in all 5 folds | null with any selection | null > obs / = obs / < obs | p (>=, ties included) |
| H-A | 0.5 | 0.4996 / 0.0047 | 85.8% | 84.4% | 15.6% | 24 / 429 / 47 | 0.906 |
| H-B | 0.5 | 0.4990 / 0.0127 | 75.2% | 72.8% | 27.2% | 51 / 377 / 72 | 0.856 |
| H-S (composition+length, no selection) | 0.475 | 0.4968 / 0.0418 | 0% | n/a | n/a | 348 / 1 / 151 | 0.699 |
Interpretation: the observed value sits in the tie mass; the H-A/H-B tests were nearly uninformative (about 85%/75% of null draws are also exactly 0.5), so the cycle-1 result is a
low-sensitivity null, not evidence of absence. The earlier 'p of strict upper tail' values (0.05, 0.10) are withdrawn; only the tie-inclusive p is reported.
Details: /workspace/results/statistics/r1c_global_and_null.json (perm_A, perm_B, perm_Z).

## (2) One-fold manual recomputation: DONE (r1c_manual_fold_check.json)
From raw gz files, without r1_lib or cached matrices: Counter-based carrier counts, scipy.stats.fisher_exact (greater/less, doubled min tail), brute-force min-p per k, Tarone and BH
written from scratch. Same split generator (sklearn StratifiedKFold seeds 0,2) and same p-definition are shared with the pipeline; everything else is independent.
- seed 0, fold 0: candidates (train count>=3) 164,911, Tarone m*=4,516, family 4,516, 0 selected. Pipeline: identical (164,911; 4,516; 0). Max |score diff| on test = 0.
- seed 2, fold 2 (the only fold with a selection in H-A): candidates 167,528, m*=4,480, 2 selected (CASIGGSSYNSPLHF 17/17 positive carriers, CASSFLGLAGVEANTGELFF 16/16);
  test scores (4 non-zero) identical to the pipeline OOF scores, max |diff| = 0.
Not covered: H-B (3-mer Mann-Whitney) was not manually recomputed.

## (3) NaN fix merged, strict JSON
r1c_global.py reproduces r1_global.py and includes the zero-variance exclusion: 7,994 of 8,000 3-mers tested, 6 excluded; max |z| = 4.096; null max|z| median 3.885, 95th pct 4.434 (so no H-B FWER signal).
Strict JSON: r1c_global_and_null.json and r1c_observed_strict.json contain null, no NaN (allow_nan=False). Original r1_observed.json (contains NaN) is superseded by r1c_observed_strict.json.

## (4) 'Expected if uniform' replaced by permutation-based expectation
H-A global Tarone family (m=6,138, k>=17): raw p<0.05 count observed 182; under 1000 label permutations mean 209.4 (2.5-97.5%: 162-259). The earlier 306.9 'expected if uniform' is withdrawn
(p-values are discrete/conservative). Smallest p 1.4e-4 (CASNSYEQYF, 19 pos/2 neg), max-stat FWER p = 0.29. 0 top-25 sequences FWER<=0.05.
H-B: observed raw p<0.05 count 403 vs permutation mean 396.0 (351-457).

## (5) M8 correlations only for non-constant scores
Seed-0 OOF scores are constant (all 0) for H-A, H-B and unfiltered H-A, so their Spearman values are reported as null (r1c_global_and_null.json, M8_correlations).
Non-constant: H-S Spearman vs n_unique rho=-0.053 (p=0.345), vs public fraction rho=0.108 (p=0.054); ridge-3-mer rho=-0.031 (p=0.583), 0.019 (p=0.730).

## (6) 5.6% vs 4.87%
The 5.6% shared-sequence figure is not present in any stored artifact and cannot be reproduced: treat as UNVERIFIED and SUPERSEDED. Verified quantities (r1_publicness.json): mean pairwise
shared fraction (shared / min(n_i, n_j)) = 4.87% (median 4.86%), consistent with median Jaccard 0.0249 (implied 4.86%). 35.0% of all repertoire-sequence entries are in sequences seen in >=2 repertoires;
4,240 sequences present in >=20 repertoires account for 95% of pairwise sharing.
