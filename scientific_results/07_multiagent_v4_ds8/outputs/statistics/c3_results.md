# C3 results: Hamming-1 V-agnostic CDR3b families after template-level rarefaction (V4 DS8, cycle 3)

Status: COMPLETED. All frozen primary and secondary analyses (H1, H2, H3) and the planned sensitivity analyses S1-S4 were
executed. c3r_verify_build.py was not run; section 1 gives the reason.
Frozen plan: /workspace/work/statistics/c3_plan_FROZEN.md (frozen 2026-12-05T15:42:39Z; unchanged).
Investigation 20261205T005502Z_ma_scientific_20929, continuation run 20261205T203827Z_ma_scientific_32093, delegation D13.
D13 completes cycle 3 after D12 was interrupted.
Statistical unit: repertoire (n = 908; 298 T1D / 610 negative). One template-level rarefaction draw to T* = 55,901 templates.
No independent validation cohort exists; every result here is exploratory discovery-set evidence.

## 0. Summary of frozen readouts
| Hypothesis | Readout | Frozen category |
|---|---|---|
| H1-M marginal family excess | N_up(3.719) 569 vs null 328.5 [267, 398], Holm p 0.008; N_dn 9 vs 15.5, Holm p 1.0; 0 FWER families | **SUPPORTED (up)**, **covariate-explained** |
| H1-C conditional family excess | N_up 389 vs 279.4 [139, 456], Holm p 0.377; N_dn 46 vs 52.7, Holm p 1.0; 0 FWER families (top family adj p 0.052) | **WEAKENED** (informative null; PC1 passed) |
| PC1 DQB1*06:02 positive control | up-count p 0.005; 13 FWER FAM_CONV families | PASS |
| PC2 CAWSRDSGSGNTIYF existence check | marginal z -3.97 to -4.70 in all 9 target families; attenuated under H1-C | expectation met |
| H2 within-repertoire convergence | conditional standardised log-OR 0.015 [-0.173, 0.203], LRT p 0.875 (marginal -0.223, p 0.002) | **INCONCLUSIVE** (CI upper bound 0.2034 just exceeds the 0.2 margin) |
| H3 CV prediction | delta AUC (COV+FAM vs COV) +0.0017 [-0.0010, +0.0044], 3/5 folds positive | **WEAKENED** |
| D1 / S3 size diagnostic | implied shift 0.0077 (all), 0.0061 (negatives only) | PASS / PASS |

What this establishes:
- Association: there is a marginal excess of T1D-enriched Hamming-1 families. It is not present conditional on age, sex,
  depth/clonality, batch and HLA, and per the frozen rule it is reported as covariate-explained.
- Prediction: family burden features add no out-of-fold discrimination over covariates.
- Identification: no individual family is FWER-identified for T1D. The only FWER-identified families are HLA DQB1*06:02
  positive controls.

## 1. Executed vs planned
| Step | Script | Status / evidence |
|---|---|---|
| Label-free build (rarefaction, families, H2 accumulators, PC2) | c3r_build.py (D12) | Executed: c3r_build_full.log ends "TOTAL 353.1s peak RSS 3595MB". Not re-run |
| D1 size diagnostic; per-repertoire CI | c3r_diag.py (D12) | Executed: c3_diag_labelfree.json, D1 PASS. Not re-run |
| Real-label screen (H1-M, H1-C, PC1, S1, H3 selections) | c3r_screen.py (D12) | Executed: c3r_screen.log, a single uninterrupted run with no resume, ending "DONE screen 344s; nan z remaining: 0". Not re-run |
| Cache structure listing | c3s_keys.py | exit 0 |
| H1 readouts, Holm, maxT, PC1, PC2, S1, S2, consistency checks | c3s_h1.py | exit 0; c3s_h1.log |
| H2 LRTs (CI, CI_noexp, nb_frac), S3, POST HOC burden | c3s_h2.py | exit 0; c3s_h2.log (2nd run; see deviation 3) |
| H3 CV evaluation | c3s_h3.py | exit 0; c3s_h3.log; 9 s |
| S4 characterisation (timing test on 20 repertoires, then full run) | c3s_s4.py | exit 0 (both); c3s_s4_limit20.log, c3s_s4.log; 211 s |
| S4 agreement summary | c3s_s4_summary.py | exit 0 (stdout only) |
| c3r_verify_build.py (brute-force check of the 30-repertoire test build) | not run | Python dicts, Counters and sets over about 1.4M rarefied sequences x about 8 masked keys (about 10M distinct keys) give an estimated peak RSS of 6-8 GB, above the 5 GB limit. Editing inherited files is not allowed. Its purpose is partly covered by the S4 exact re-scan (51/51 families reproduced on the full data), the build's own collision check, and the D12 limit-30 logs |

Peak memory of the D13 scripts is well under 1.5 GB (largest arrays: idx 159 MB, motif/dom 63 MB each). No computation
was left running.

## 2. Code-vs-plan check (c3r_screen.py, c3r_build.py, c3r_diag.py vs frozen sections 2-5)
- **H1-M**: the hypergeometric z matches the plan formula. Null: 500 unrestricted permutations, rng SEED+3200. OK.
- **H1-C**: the score is x'M(y - p_hat). The variance is x'Wx - a'Qa with Q = 2H^-1 - H^-1 Z'WZ H^-1, where
  H = Z'WZ + ridge(1e-3).
  - This is the exact variance of the ridge-projected score. It reduces to the plan's (Z'WZ)^-1 form as ridge goes to 0.
  - Null: y* ~ Bernoulli(p_hat) with the one-step projection M(y* - p_hat), B = 500, rng SEED+3300. OK.
  - The Bernoulli replicates do not fix the number of positives at 298. The projection removes the intercept direction,
    so this is immaterial to first order.
- **Covariates**: all 34 planned columns are present and none were dropped as duplicates. They are intercept, age RCS
  (4 columns, knots from all 908), sex_F, sex_missing, log10 n_rows, log10 total_templates, frac_templates_eq1,
  log10 max_templates, batch flag, log10 rarefied rows, 10 HLA markers, 10 undetermined-HLA indicators and the
  all-empty-HLA flag.
  - Standardisation was done on all 908 repertoires, which is label-free.
  - The c3s_h1 re-fit reproduces the stored p_hat exactly (max diff 0).
- **Accumulators**: row 0 holds the observed value and rows 1..B the null replicates. The FAM_CONV / loose-only split uses
  the build's conv flag. For all 8 analysis x subset combinations, the row-0 counts, max, min and sum z^2 equal the values
  recomputed from the stored per-family z.
- **Precision**: z was stored as float32. A float64 recomputation from the presence lists for 3000 random families gives
  max |dz| of 5.2e-6 (M), 1.1e-6 (C), 4.9e-6 (PC1) and 5.2e-6 (S1). This is negligible.
- **maxT**: per-replicate max and min are stored per subset. Two-sided T_b = max(max_b, -min_b), and adjusted
  p_f = (1 + #{T_b >= |z_f|})/(B+1), as planned.
- **PC1**: carriage within the 817 HLA-determinable repertoires (119 carriers); 200 within-subset permutations, rng
  SEED+3400. **S1**: the second member of each of the 3 anomalous pairs is dropped (n = 905); 200 permutations, rng
  SEED+3500. OK.
- **H3 nesting**:
  - Inner StratifiedGroupKFold(5, shuffle, SEED+3600+k) runs within each outer training set (c1x_folds.tsv, which keeps
    pairs together).
  - The null y~Z model, the conditional score and the marginal z all use inner-training repertoires only. Selection is
    restricted to FAM_CONV at |z| >= 3.719.
  - c3s_h3 re-derived all 25 inner splits from the seeds; they equal the stored held-out sets, which partition each outer
    training set.
  - No held-out or outer-test label enters any selection. OK.
  - Minor point: the permuted-label control uses y_perm0 (rng SEED+3900; this seed is not listed in the plan). Its inner
    and outer splits are stratified on the true y, but the true y does not enter its features. Negligible.
- **Build**: hash collisions among kept families = 1 of 2,332,205 (plan verification (i)); that family is not among the
  reported families. Row and template totals were asserted against c1_repertoire_summary (verification (ii)). The size
  caps were not triggered (K_conv = K_loose = 10). The S4 re-scan reproduced the cached occupancy lists, n_mem, max
  member incidence and dominant member exactly for 51/51 families on the full data.
- **Conclusion**: no discrepancy affecting validity.

## 3. H1 readouts (FAM_CONV: 1,729,964 families; B = 500)
p = (1 + #{null >= obs})/(B+1); the minimum attainable p is 0.002 for B = 500 and 0.005 for B = 200.
Null values are the mean [2.5%, 97.5%]. FDR = plug-in null mean / observed.

| Analysis | t | N_up obs | null | p | FDR | N_dn obs | null | p |
|---|---|---|---|---|---|---|---|---|
| H1-M | 3.090 | 4722 | 3069.5 [2701, 3476] | 0.002 | 0.65 | 251 | 343.0 [270, 431] | 1.000 |
| H1-M | **3.719** | **569** | 328.5 [267, 398] | **0.002** | 0.58 | **9** | 15.5 [7, 26] | 0.940 |
| H1-M | 4.265 | 60 | 30.3 [18, 44] | 0.002 | 0.50 | 1 | 0.9 [0, 3] | 0.557 |
| H1-C | 3.090 | 2762 | 2286.8 [1411, 3314] | 0.192 | 0.83 | 838 | 889.0 [464, 1458] | 0.531 |
| H1-C | **3.719** | **389** | 279.4 [139, 456] | **0.126** | 0.72 | **46** | 52.7 [20, 106] | 0.561 |
| H1-C | 4.265 | 49 | 36.0 [12, 73] | 0.208 | 0.73 | 2 | 3.1 [0, 9] | 0.735 |

Mean z^2:
- H1-M: 1.0503 vs null 0.9998 (97.5%: 1.0071), p 0.002.
- H1-C: 1.0168 vs 0.9975 (97.5%: 1.0807), p 0.357.

PRIMARY (Holm over 4 tests, t = 3.719, FAM_CONV):
- H1-M up: p 0.0020 (Holm 0.0080)
- H1-M dn: p 0.940 (Holm 1.000)
- H1-C up: p 0.126 (Holm 0.377)
- H1-C dn: p 0.561 (Holm 1.000)

maxT (two-sided):
- H1-M: max |z| 5.116 vs null 95th percentile of T 5.468; global p 0.357; 0 FWER families.
- H1-C: max |z| 5.764 vs 5.751; global p 0.052; 0 FWER families. The top H1-C family is CSAS.LNEKLFF (occ 28) with
  adjusted p 0.052: not identified.

Positive controls:
- **PC1** (DQB1*06:02, FAM_CONV, B = 200): PASS.
  - Up-count 2087 vs 1465.0 [1296, 1648], p 0.005.
  - Down-count 23 vs 3.4, p 0.005.
  - Mean z^2: p 0.005.
  - 13 FWER families (max z 9.46 vs T95 6.80).
- **PC2**: all 9 CAWSRDSGSGNTIYF target families have z_M between -3.97 and -4.70 and z_C between -0.42 and -2.32,
  so the expectation is met. None is in FAM_CONV or FAM_LOOSE: the single public sequence supplies 49 of 49-59 occupancy,
  so the filters exclude it as designed.

**D1** (label-free): PASS. The slope of log B on log10 T is 0.171 [0.116, 0.227]; implied shift 0.0077.

### Frozen categories (section 5 applied as written)
- **H1-M: SUPPORTED (up)**. D1 passed, so the result is not size-sensitive. No family is identified.
- **H1-C: WEAKENED (informative null)**. Holm p >= 0.05 in both directions and PC1 passes.
  - Informativeness statement (observed minus null 2.5th percentile count): an excess of up to 249.6 up-families and up
    to 26 down-families at t = 3.719 is compatible with the null.
  - The conditional-bootstrap null is wide: the up-count sd is 88, against 32 under the permutation null. The bound is
    therefore loose: up to about 64% of the 389 observed up-hits could be real conditional associations that this
    design cannot detect.
  - "Weakened" means no detectable conditional excess. It is not evidence of absence.
- **Covariate-explained: yes (up).** The marginal up-excess disappears under H1-C. It is reported as covariate-explained,
  not as disease-specific structure.
- Observation and interpretation (for review):
  - H1-M shows an up-excess together with a down-deficit. At t = 3.09, N_dn = 251 is below the null 2.5th percentile (270).
  - This asymmetric whole-distribution shift fits a per-repertoire burden difference better than a few specific families.
  - The POST HOC check in section 9 supports this: the FAM_CONV burden is about 4.3% higher in T1D marginally
    (p 1.6e-8), and the difference is explained by age alone (conditional p 0.20).

## 4. S1 and S2
- **S1** pair-drop H1-M (n = 905, B = 200):
  - N_up(3.719) 569 vs 333.3 [284, 389], p 0.005.
  - N_dn 9 vs 14.8, p 0.93.
  - Mean z^2 p 0.005; 0 FWER families.
  - Unchanged from the main analysis: the 3 anomalous pairs do not drive the marginal excess.
- **S2** FAM_LOOSE (2,332,205 families = FAM_CONV + 602,241 loose-only). Counts and sum z^2 were added, and max/min
  combined, across the two subsets.
  - Planned B = 200 (null replicates 1-200):
    - H1-M: N_up 751 vs 443.8 [368, 528], p 0.005; N_dn 14 vs 20.5, p 0.90; maxT p 0.43; 0 FWER.
    - H1-C: N_up 516 vs 377.4 [196, 615], p 0.134; N_dn 65 vs 70.4, p 0.51; maxT p 0.055; 0 FWER.
  - Supplementary B = 500: H1-M up p 0.002; H1-C up p 0.134; H1-C maxT p 0.066.
  - Loose-only subset: H1-M up 182 vs 115.6, p 0.002; H1-C up 127 vs 99.8, p 0.19.
  - PC1 on FAM_LOOSE: 24 FWER families.
  - S2 shows the same pattern as the primary set.

## 5. H2 within-repertoire convergence (standardised over all 908; logistic LRT; Wald 95% CI)
| Predictor | Marginal beta/SD [95% CI], p | Conditional (y ~ Z + x) beta/SD [95% CI], p |
|---|---|---|
| CI (primary) | -0.223 [-0.366, -0.080], p 0.0020 | **0.015 [-0.173, 0.203], p 0.875** |
| CI_noexp (sensitivity) | -0.150 [-0.291, -0.009], p 0.036 | -0.004 [-0.184, 0.175], p 0.963 |
| nb_frac (descriptive) | 0.112 [-0.027, 0.252], p 0.114 | 0.025 [-0.194, 0.244], p 0.823 |

- **Frozen category: INCONCLUSIVE.** The conditional p is >= 0.05, but the upper CI bound of 0.2034 exceeds the
  pre-specified margin of 0.2. The gate is applied as frozen and was not re-expressed with another CI type.
  CI_noexp, the sensitivity analysis, would lie inside the margin; it does not change the category.
- The marginal association (lower convergence index in T1D) disappears conditionally. CI correlates with age
  (Spearman 0.29, label-free).
- Group medians of CI (DISPLAY only): CTRL 0.052, FDR 0.047, SDR 0.059, T1D 0.038.
- Numerical note: the 34-covariate fits are quasi-separated in a nuisance direction (minimum p_hat about 7.5e-11; age).
  The gradient at the optimum is about 1e-11. The LRT and estimate for the added predictor are identical at ridge 1e-8
  and 1e-6, and essentially the same at 1e-3 (0.011 [-0.176, 0.198], p 0.883).

## 6. H3 cross-validated prediction (shared outer folds; fold-internal selections from the screen; L2 logistic C = 10)
| Model | Pooled OOF AUC [grouped bootstrap 95% CI] | Fold AUCs |
|---|---|---|
| COV | 0.8104 [0.779, 0.839] | 0.837 0.818 0.791 0.830 0.772 |
| COV+FAM (conditional selection) | 0.8121 [0.780, 0.841] | 0.845 0.818 0.792 0.831 0.772 |
| COV+FAM (marginal selection) | 0.8111 [0.780, 0.840] | 0.841 0.818 0.792 0.830 0.771 |
| FAM only, conditional (descriptive) | 0.606 [0.567, 0.645] | 0.674 0.450 0.566 0.609 0.684 |
| FAM only, marginal (descriptive) | 0.606 [0.568, 0.644] | 0.617 0.613 0.575 0.642 0.623 |
| COV+CI (secondary descriptive) | 0.8091 [0.777, 0.838] | |
| Leakage control: FAM only, permuted label (vs y_perm0) | 0.496 [0.454, 0.536] | 0.525 0.464 0.446 0.558 0.531 |

- Delta AUC (paired; 2000 grouped bootstrap resamples over 905 groups, rng SEED+3700):
  - COV+FAM_cond - COV: **+0.0017 [-0.0010, +0.0044]**, 3/5 folds positive. **Frozen category: WEAKENED** (upper
    bound < 0.02).
  - Marginal-selection variant: +0.0007 [-0.0011, +0.0026], 3/5 folds positive: WEAKENED.
  - COV+CI: -0.0013 [-0.0025, -0.0001] (descriptive).
- Mean selection sizes per inner split:
  - conditional: 514 up / 42.5 down
  - marginal: 434 up / 6.0 down
  - permuted label: 276 up / 10.2 down
- The leakage control is at chance.
- FAM-only features carry modest discrimination (0.61), but none of it is incremental to COV. This fits the
  covariate-explained marginal signal.

## 7. S3: D1 within negatives (labels used only to subset; knots from all 908, as in D1)
- FAM_CONV: slope 0.135 [0.061, 0.208]; implied shift 0.0061; PASS.
- FAM_LOOSE: slope 0.134 [0.061, 0.208]; implied shift 0.0060; PASS.
- The slope on log10 rarefied rows is 2.15 (expected, because diversity drives burden).

## 8. S4: characterisation of top families (EXPLORATORY; none is FWER-identified for T1D)
Family set, fixed before inspecting members: top 10 up and top 10 down FAM_CONV families by z_M and by z_C (38 unique
families), plus the 13 PC1 FWER families as positive controls. Members were re-derived by exact re-rarefaction and motif
matching (c3_s4_families_EXPLORATORY.json).

Reference: FAM_CONV occupancy quantiles are 10/25/50/75/90/99% = 10/12/18/33/68/300; median n_mem 8.

| List | Median occ (percentile in FAM_CONV) | Median L | Median n_mem | Median top-V fraction of member rows (DISPLAY) | Median z_M / z_C / z_PC |
|---|---|---|---|---|---|
| H1-M up | 33.5 (75th) | 14 | 11.5 | 0.26 | 4.91 / 3.38 / -1.48 |
| H1-M dn | 131.5 (95th) | 13.5 | 16.5 | 0.15 | -3.94 / -3.41 / 0.73 |
| H1-C up | 16.5 (42nd) | 14 | 8 | 0.30 | 3.85 / 5.12 / 0.37 |
| H1-C dn | 69 (89th) | 14 | 15.5 | 0.32 | -2.93 / -4.15 / -0.24 |
| PC1 FWER (DQB1*06:02) | 23 (62nd) | 15 | 9 | 1.00 | -2.35 / -0.86 / 7.70 |

- PC1 FWER families are V-restricted: in 7 of 13 (median fraction 1.00), all member rows carry one V call.
  Examples:
  - CSARP.AETQYF: TRBV20
  - CATSRV.GSSYNSPLHF: TRBV15-01
  - CASSVEPSGG.TDTQYF: TRBV09-01
  - CAWS.GRRQETQYF: TRBV30-01
  - CASSEGGRR.NQPQHF: TRBV02-01 in 30 of 32 member rows

  This is the pattern expected for HLA-restricted convergent public recognition. They are marginally NEG-leaning
  (median z_M -2.35), in line with DQ6.2 depletion in T1D, and attenuated under H1-C.
- The top H1 families are mostly V-heterogeneous (median top-V fraction 0.15-0.32). Exceptions include:
  - CAISESG.GSTEAFF: all 14 member rows are TRBV10-03 (occ 14); z_M 4.82, z_C 4.43
  - CASSVG.GRYNEQFF: 54 member rows are TRBV09-01 (occ 67)
- Top H1-C up families have low occupancy (median 16.5), where score statistics are most discrete and heavy-tailed.
- Per-group occupancy (DISPLAY; selected on labels, so the contrasts are inflated by selection):
  - CSAS.LNEKLFF: T1D 19/298, CTRL 2/131, FDR 7/433, SDR 0/46 (top H1-C, adjusted p 0.052)
  - CAISESG.GSTEAFF: T1D 13/298, FDR 1/433
  - CASS.RLAAHNEQFF: T1D 17/298, CTRL 3/131
- Overlap among the 51 characterised families is small: one pair has Jaccard >= 0.3 (0.32) and no members are shared.

## 9. POST HOC analyses (not in the frozen plan; they do not alter any frozen readout)
- Log FAM_CONV burden vs label (logistic LRT, standardised):
  - marginal beta/SD 0.45 [0.28, 0.62], p 1.6e-8 (geometric-mean ratio T1D/NEG 1.043)
  - conditional on age RCS only: 0.13 [-0.07, 0.32], p 0.20
  - conditional on log10 rarefied rows only: -0.73, p 0.003
  - conditional on age + log10 rarefied rows: p 0.81
  - conditional on full Z: p 0.71
  - Interpretation for review: the burden difference behind the H1-M asymmetry tracks age.
- H3 FAM-only models and per-model bootstrap AUC intervals are descriptive additions.
- The S4 V-call display is descriptive.

## 10. Deviations from the frozen plan
1. S2 B: the plan specified B = 200, but the screen generated 500 replicates for all families. The frozen S2 readout
   uses replicates 1-200, which is a valid set of 200 permutations or bootstrap replicates. B = 500 is reported as
   supplementary; the conclusions are identical.
2. The permuted-label control seed (SEED+3900) was a D12 choice not listed in the plan.
3. H2 fitting details were not specified in the plan. I used a near-unpenalised MLE (ridge 1e-8) with a Wald CI, both
   fixed in the script docstring before the first run.
   - In the first run, the 34-covariate fits were flagged "not converged" by a strict step criterion because of the
     nuisance quasi-separation.
   - I then added a gradient-based criterion (max |gradient| < 1e-8 and change in log-likelihood < 1e-10) and a ridge
     sensitivity check, and re-ran.
   - All estimates and p-values are identical between the two runs. Only the convergence flag changed.
4. The PC1 "global up-count" was evaluated at the primary t = 3.719. This was pre-committed in c3s_h1.py before any
   summary was computed, and PC1 also passes at 3.090 and 4.265.
5. The S4 family set size (top 10 per list plus PC1 FWER families) is my choice; the plan says "top families". It was
   fixed before members were inspected.
6. S3 uses age knots from all 908 repertoires, the same basis as D1.

## 11. Limitations
- **Single rarefaction draw**: presence of rare families depends on one Binomial thinning (about 41.7M of 93.6M rows
  kept). Family-level results are subject to draw-to-draw variation, which was not assessed; a second draw was not
  planned.
- **Generation probability**: no Pgen model was available (OLGA unavailable). Length is only a proxy. High-Pgen,
  V-heterogeneous families shared because of recombination bias are not distinguished from antigen-driven convergence.
- **Dependence**:
  - Families overlap heavily: each sequence belongs to L-6 families, and families share repertoires. maxT and the count
    nulls account for this, but hits are not independent discoveries.
  - Relatedness beyond the 3 known pairs is unrecoverable. FDR/SDR relatives of T1D probands may make the permutation
    null mis-calibrated in either direction. S1 removes only the 3 known pairs.
- **Logistic-model adequacy for the H1-C conditional bootstrap**:
  - The y|Z model is quasi-separated by age (36 repertoires with p_hat < 0.01; in-sample AUC 0.85).
  - The conditional null is valid only if this model is adequate. Its spread is much wider than the permutation null,
    which reduces sensitivity.
  - Mis-specification, for example from study-design-driven sampling of negatives, could make H1-C mis-calibrated.
  - A design-based alternative was not run (see recommendations).
- **Screen vs prediction**: H1 and H2 are full-data, in-sample association screens. H3 is the only out-of-sample
  analysis, and its selections are nested. A significant H1-M count is not a prediction claim, and top families are
  subject to winner's curse.
- **H2 margin**: the INCONCLUSIVE H2 call rests on a CI bound 0.003 beyond the margin. The data are essentially
  compatible with a negligible conditional effect, but the frozen rule does not allow calling it WEAKENED.
- **Labels**: T1D vs mixed negatives (CTRL/FDR/SDR) with strong age imbalance. Covariate-conditional estimands depend on
  the covariate set. HLA is incomplete (44 repertoires with all loci empty, flagged rather than imputed). templates is not
  assumed to be biological abundance; clonal expansion is not inferred.
- **No external validation**: none of the exploratory families can be confirmed in this dataset.

## 12. Interpretation for Biology / Coordinator review (not established findings)
- The representation is sensitive. It recovers strong, V-restricted HLA-DQ6.2-associated convergent families (PC1) and
  the known DQ6.2-linked NEG-enriched public clonotype (PC2).
- Against that positive control, there is no detectable T1D-associated family structure beyond age, depth, batch and
  HLA covariates.
- The marginal T1D excess behaves like a global, age-linked burden shift. One possible explanation is that younger
  repertoires carry more shared, V-heterogeneous families at equal template depth. This hypothesis needs Biology review
  and literature support.
- Exploratory candidates are CSAS.LNEKLFF (adjusted p 0.052, TRBV20) and CAISESG.GSTEAFF (TRBV10-03). They are
  hypothesis-generating only and not identified.

## 13. Recommended next steps
1. Do not refine this methodological family further (radius, second draw, thresholds). The primary conditional and
   predictive readouts are clearly null, and the positive control shows the approach can detect structure.
2. If a further cycle is justified, a design-based handling of age is scientifically distinct. One option is permutation
   within age strata, or analysis restricted to the age range where T1D and negatives overlap. This would replace the
   parametric conditional bootstrap and address its model-adequacy limitation.
3. A biologically motivated alternative is an HLA-stratified screen within DQ8/DQ2.5 risk-haplotype carriers, where
   T1D-relevant restricted families might be diluted in the full cohort. Power is limited (298 T1D).
4. Any candidate family would need an independent cohort, which is unavailable here.

## Artifacts
Results (/workspace/results/statistics/):
- c3_results.md (this file)
- c3_h1_readouts.json: H1-M/H1-C/PC1/S1/S2 counts, null quantiles, p, FDR, mean z^2, maxT, Holm, PC2, categories, checks
- c3_fwer_families.tsv: FWER families; only the PC1 DQB1*06:02 positive controls qualify
- c3_top_families_EXPLORATORY.tsv: top 25 up/dn by z_M and z_C, with z_C, z_PC, z_S1 and maxT-adjusted p
- c3_h2_s3.json: H2 LRTs, ridge sensitivity, display medians, S3, POST HOC burden
- c3_h3_cv.json, c3_h3_oof.tsv: H3 AUCs, deltas, bootstrap CIs, selection sizes, OOF predictions
- c3_s4_families_EXPLORATORY.json: S4 members, display occupancy, V display, overlaps, reference distributions
- c3_diag_labelfree.json: D1 (D12)

Scripts and logs (/workspace/work/statistics/): c3s_common.py, c3s_keys.py, c3s_show.py, c3s_h1.py / c3s_h1.log,
c3s_h2.py / c3s_h2.log, c3s_h3.py / c3s_h3.log, c3s_s4.py / c3s_s4.log / c3s_s4_limit20.log, c3s_s4_summary.py.
Inherited, unchanged: c3_plan_FROZEN.md, c3r_build.py, c3r_diag.py, c3r_screen.py, c3r_cache/.
