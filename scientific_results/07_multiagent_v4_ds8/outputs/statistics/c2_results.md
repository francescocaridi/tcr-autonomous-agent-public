# C2 results: H4 public TCRb junction incidence vs T1D label (V4 DS8, delegation D4, cycle 2)

Frozen plan: /workspace/work/statistics/c2_plan_FROZEN.md. It was frozen at 2026-12-05T01:32:44Z, before any real-label outcome statistic, and was not edited afterwards.
All numbers below are copied from executed script output: logs and JSON/TSV files listed at the end.
Candidate sequences are **statistically associated in this discovery dataset only**. They are not validated and not shown to be disease-specific or antigen-specific.

## 1. Execution status
| Script | Exit | Wall | Peak RSS | Role |
|---|---|---|---|---|
| c2_build_incidence.py | 0 | 134 s | 2,141 MB | Label-free pass 1. 49-bit hash + length key. Incidence >= 5: 2,119,536 columns, 34,924,161 nonzeros |
| c2_predict.py | 0 | 215 s | 1,073 MB | (a) Nested CV: all variants, controls, repeats |
| c2_screen.py | 0 | 561 s | 1,294 MB | (b)/(d) Permutation nulls P0/P1/P2 plus sensitivities; candidate lists |
| c2_retrieve_candidates.py | 0 | 102 s | 102 MB | Pass 2: strings, V and J for 1,140 candidate/background columns |
| c2_characterise.py | 0 (rerun) | 127 s | n.r. | (c) Characterisation, plus a POSTHOC stratified-Fisher check. The first run crashed in its final JSON step (dict key clash) after writing the TSVs; it was fixed and fully rerun. The seeds are deterministic and the rerun printed identical numbers |
| c2_posthoc.py, c2_vcheck.py, c2_fold_check.py | 0 | 83 s / short / short | n.r. | POSTHOC checks (see Deviations) |

Verification:
- **Incidence histogram.** Identical to the D2 audit (51,929,548 distinct junctions; 2,119,536 with incidence >= 5).
- **Collisions.** 0 same-repertoire key collisions.
- **Repertoire sizes.** n_rows identical to c1_repertoire_summary.
- **Pass 2.** All 1,140 retrieved columns map to exactly one string, with rows identical to the matrix.
- **Folds.** c2_folds.tsv is **identical to c1x_folds.tsv** (0/908 fold or group-id differences; c2_fold_check.json). The repertoire_id-string group variant gives different folds (737/908 differ), so the group-label encoding matters. The integer-index encoding was used.

## 2. Design (summary; full detail in the frozen plan)
- **Unit and representation.**
  - Repertoire is the unit. The representation is presence/absence of exact junction_aa across repertoires; templates are not used.
  - junction+V was rejected because V resolution is heterogeneous and label/batch-associated.
  - Columns are restricted to global incidence >= 5. This is label-free and does not alter any fold-internal candidate set, which requires training incidence >= 5.
- **(a) Prediction.**
  - Selection: one-sided Fisher p < 1e-4 per direction, computed only inside training sets.
  - Features: log1p(hits of T1D-enriched sequences) and log1p(hits of NEG-enriched sequences).
  - Training features come from inner 5-fold cross-fitting. Test features are the mean over the inner selections.
  - Classifier: L2-logistic regression.
  - Models:
    - M0 = covariates: age terms, sex, size/templates metrics, batch flag, 8 HLA markers + 3 missingness indicators.
    - M1 = sequence only.
    - M2 = covariates + sequence.
    - M3 = sequence + log size.
    - M4 = covariates + fold-recomputed publicness.
- **(b)/(d) Screen.**
  - Full data, exploratory, 2,119,536 columns.
  - P0: unrestricted permutation with the marginal Fisher statistic.
  - P1: within age band x size tertile (9 strata), stratified CMH z.
  - P2: within age band x size half x HLA-DQ group (36 strata), CMH z.
  - B = 500 permutations each. The primary family is 6 tests ({P0, P1, P2} x {up, dn} at p/z equivalent 1e-4), Holm-adjusted.

## 3. (a) Predictive discrimination (shared folds, pooled out-of-fold AUC [bootstrap 95% CI]; fold mean ± SD)
| Model | Pooled AUC [95% CI] | Fold mean ± SD |
|---|---|---|
| M0 covariates only | 0.811 [0.780, 0.840] | 0.810 ± 0.023 |
| M1 sequence only (p<1e-4) | 0.627 [0.587, 0.664] | 0.636 ± 0.055 |
| M2 covariates + sequence | 0.809 [0.778, 0.838] | 0.808 ± 0.024 |
| M3 sequence + log10 size | 0.634 [0.595, 0.672] | 0.637 ± 0.054 |
| M4 covariates + publicness (k=5, 50) | 0.811 [0.780, 0.839] | 0.809 ± 0.024 |
| M1 / M2, threshold 1e-3 | 0.665 [0.627, 0.701] / 0.813 [0.783, 0.842] | |
| M1 / M2, threshold 1e-5 | 0.577 [0.537, 0.617] / 0.810 [0.779, 0.838] | |
| M1 / M2, CMH age x size selection | 0.587 [0.546, 0.627] / 0.809 [0.777, 0.837] | |
| **M1 / M2 on size-equalised R1-thin** | **0.495 [0.454, 0.534]** / 0.810 [0.778, 0.839] | M1: 0.485 ± 0.021 |
| M1 permuted-label controls (2 runs) | 0.472 [0.433, 0.512]; 0.503 [0.464, 0.541] | |
| Repeats, seed 20261206: M0 / M1 / M2 | 0.808 / 0.609 / 0.809 | |
| Repeats, seed 20261207: M0 / M1 / M2 | 0.806 / 0.610 / 0.803 | |

Paired delta AUC [bootstrap 95% CI] (folds positive):

| Comparison | Delta AUC [95% CI] | Folds positive |
|---|---|---|
| M2 - M0 (primary) | **-0.0022 [-0.0049, +0.0006]** | 2/5 |
| Threshold 1e-3 | +0.0022 [-0.0001, +0.0047] | 5/5 |
| Threshold 1e-5 | -0.0015 [-0.0048, +0.0014] | |
| CMH selection | -0.0024 [-0.0057, +0.0008] | |
| Thinned | -0.0010 [-0.0031, +0.0011] | |
| M4 - M0 | -0.0005 [-0.0030, +0.0020] | |
| Repeat, seed 20261206 | +0.0007 [-0.0013, +0.0029] | |
| Repeat, seed 20261207 | -0.0036 [-0.0068, -0.0004] | |
| M1_thin - M1 | -0.131 [-0.186, -0.075] | 0/5 |

Selection volume: the number of sequences selected from the full outer-training sets at p < 1e-4 was 92–157 up and 7–11 dn per fold.
- **Recurrence.** 37 up sequences were selected in >= 3/5 folds and 3 in all 5. For dn, 2 were selected in >= 3/5 folds and 1 in all 5.

Out-of-fold, leakage-free descriptive views:
- **Gradient of hits_up per 10^5 junctions.** Medians are CTRL 10.5, SDR 12.2, FDR 10.7, T1D 10.6. Raw hits are T1D 11.4 vs about 10.4 in the negative groups, so the raw difference is a size effect.
- **M1 OOF AUC by contrast.** T1D vs CTRL 0.617, vs FDR 0.626, vs SDR 0.660. On the thinned representation the corresponding values are 0.422, 0.514 and 0.524. CTRL are older, so this is consistent with age-linked public sequences once size is removed.
- **M1 within strata.** By age band: 0.598 / 0.568 / 0.563. By HLA-DQ group: 0.495 to 0.657. M2 and M0 within-stratum AUCs agree to within 0.01 (c2_cv_summary.json).

## 4. (b) Count of label-associated sequences vs permutation nulls (full-data exploratory screen)
Columns: 2,119,536. Values are observed / null mean ± SD, with permutation p in parentheses (B = 500; minimum p = 0.002).

| Scheme (statistic) | t | Up (T1D-enriched) | Dn (NEG-enriched) |
|---|---|---|---|
| P0 unrestricted (Fisher) | 1e-2 | 17,364 / 9,566 ± 943 (0.002) | 2,240 / 3,741 ± 474 (1.0) |
| P0 | 1e-3 | 1,580 / 581 ± 85 (0.002) | 109 / 213 ± 42 (1.0) |
| **P0** | **1e-4** | **174 / 37.7 ± 9.1 (0.002)** | **16 / 15.3 ± 5.5 (0.44)** |
| P0 | 1e-5 / 1e-6 | 18 / 2.9 (0.002); 3 / 0.2 (0.002) | 3 / 1.0 (0.09); 1 / 0.1 (0.08) |
| **P1 age x size (CMH z)** | **1e-4** | **370 / 325.0 ± 26.8 (0.044)** | **20 / 14.2 ± 4.2 (0.11)** |
| P1 | 1e-2 / 1e-3 | 25,291 / 24,143 (0.12); 2,783 / 2,632 (0.14) | 9,179 / 9,741 (0.86); 292 / 318 (0.78) |
| **P2 age x size x HLA-DQ (CMH z)** | **1e-4** | **368 / 356.0 ± 36.4 (0.35)** | **15 / 21.8 ± 5.5 (0.92)** |
| P2 | 1e-5 / 1e-6 | 62 / 52.0 (0.16); 13 / 8.8 (0.12) | 0 / 1.1; 0 / 0.1 |

**Primary family (Holm over 6):**

| Test | Holm-adjusted p |
|---|---|
| P0_up | **0.012** |
| P0_dn | 1.0 |
| P1_up | 0.22 |
| P1_dn | 0.45 |
| P2_up | 1.0 |
| P2_dn | 1.0 |

**Per-sequence multiplicity:**
- **FWER (permutation maxT, 0.05).** Only 1 sequence is significant under P0, and it is NEG-enriched (section 6). None is significant under P1 or P2, and no T1D-enriched sequence is significant under any scheme. The best up p is 3.5e-7 (-log10 = 6.45), against a P0 maxT threshold of 6.87.
- **Plug-in permutation FDR, up direction.**

| Scheme | t | FDR | Reading |
|---|---|---|---|
| P0 | 1e-4 | 37.7/174 = 0.22 | Marginal; includes size/age-driven associations |
| P0 | 1e-5 | 0.16 | Marginal |
| P1 | 1e-4 | 325/370 = 0.88 | Conditional; nearly all exceedances expected by chance |
| P2 | 1e-4 | 356/368 = 0.97 | Conditional; nearly all exceedances expected by chance |

Sensitivities (frozen; B = 200):
- **R1-thin, size-equalised, P0 (954,350 columns).**
  - Up: 21 / 15.6 ± 4.0 (p = 0.12) at 1e-4. At 1e-3, 241 / 248 (0.67); at 1e-2, 4,114 / 4,207 (0.87).
  - Dn: at 1e-2, 1,848 / 1,542 (0.005); at 1e-3, 132 / 84 (0.005); at 1e-4, 10 / 5.9 (0.10).
- **R1-thin P1.** Up 193 / 188 (0.39) and dn 8 / 4.4 (0.06) at 1e-4. At 1e-3 and 1e-2 neither direction shows an excess.
- **Drop one member of each anomalous pair, P0.** Up 167 / 37.2 (0.005) and dn 15 / 15.1 (0.53). This is the same as the full-data result.

## 5. (d) Conditional view
- **Frozen conditional tests.** Not supported: P1 Holm p = 0.22 and P2 Holm p = 1.0.
- **Predictive.** CMH-conditional selection adds nothing over covariates (delta AUC -0.0024).
- **Candidates under conditioning.** Among the 174 marginal up-hits, the median CMH z is 3.26 under S1 and 3.07 under S2. Only 26% (S1) and 14% (S2) exceed 3.719, a level at which the stratified nulls already expect 325–356 exceedances genome-wide.
- **POSTHOC, not frozen.** The same marginal Fisher count statistic under within-stratum permutation (B = 200) shows a residual excess:

| Stratification | Up at 1e-4 | Dn at 1e-4 |
|---|---|---|
| S1 | 174 / 117.5 ± 14.8 (p = 0.005) | 16 / 7.2 ± 2.6 (p = 0.005) |
| S2 | 174 / 124.5 ± 21.6 (p = 0.03) | 16 / 7.6 (p = 0.005) |
| S3 = age band x size decile (residual within-stratum log10 size difference +0.0001, vs +0.045 unstratified) | 174 / 138.2 ± 15.5 (p = 0.02) | 16 / 6.2 ± 2.7 (p = 0.01) |
| Thinned + S1 | 21 / 13.9 ± 3.5 (p = 0.05) | 10 / 9.4 (p = 0.45) |

  This suggests a small residual excess beyond age band and size: roughly 35–55 up and about 10 dn sequences at p < 1e-4. It was found after observing the frozen results, with an alternative statistic, and is not robust across statistics (the CMH statistic is not significant). It is therefore hypothesis-generating only. Part of the dn excess is DQB1*06:02-linked (section 6), and S2 conditions on DQ6.2 only partially.

## 6. (c) Characterisation
Sets compared:
- **A_up.** 174 sequences with marginal p_up < 1e-4 (in-sample).
- **A_dn.** 16 sequences with p_dn < 1e-4.
- **B_up.** 37 sequences selected in >= 3/5 folds.
- **Backgrounds.** BG_up (870 sequences) and BG_dn (80) are incidence-matched to A_up and A_dn: 5 per candidate, within ±10% incidence. Median incidence is 46.5 vs 45.5 (A_up/BG_up) and 61.5 vs 60.0 (A_dn/BG_dn).

The HLA tests use negatives only, among determinable carriers.

| Comparison (candidate vs background) | A_up vs BG_up | A_dn vs BG_dn |
|---|---|---|
| Any of 8 HLA markers p<0.05 (fraction) | 0.236 vs 0.220, p = 0.62 | 0.44 vs 0.20, p = 0.056 |
| Min allele p (137 alleles), median | 0.025 vs 0.016: candidates' bulk is *weaker* (lower NEG incidence); MWU p = 0.0014, Holm 0.014 | 0.0037 vs 0.018: candidates *stronger*; MWU p = 0.0015, Holm 0.014 |
| Min allele p < 0.001 (tail, POSTHOC Fisher) | 10.9% vs 5.9%, p = 0.020 | 31% vs 9%, p = 0.027 |
| Age within negatives, AUC (present vs absent; < 0.5 means present in younger) | 0.461 vs 0.482, MWU p = 0.006, Holm 0.049 | 0.513 vs 0.490, p = 0.048, Holm 0.33 |
| Junction length (mean aa) | 13.51 vs 13.63, p = 0.28 | 14.19 vs 13.54, p = 0.10 |
| V family composition (chi-square) | p = 0.43 (top: V07, V06, V05 in both) | p = 0.36 |
| Mean incidence fraction CTRL/SDR/FDR/T1D (in-sample) | .122/.116/.120/.197 vs .143/.138/.141/.150 | .122/.099/.104/.036 vs .081/.072/.080/.088 |

Per-marker log-OR shifts and ratio burden:
- **A_up per-marker log-OR (descriptive, not Holm-family).** Higher than background for DQ2.5/DQ8 (mean 0.45 vs 0.22, MWU p = 0.001) and DR3/DR4 (0.38 vs 0.14, p = 0.005). Only 31 negative carriers, so this is noisy.
- **POSTHOC size-calibrated ratio burden (hits A_up / [hits BG_up / 5]) within negatives.**
  - Lower in DQB1*06:02 carriers (AUC 0.394, p = 5e-4) and DRB1*15 carriers (0.419, p = 0.009).
  - Higher in DRB1*04 carriers (0.554, p = 0.04).
  - Decreases with age (Spearman -0.21, p = 2e-7). It is unrelated to size (0.05), which confirms the calibration.
- **A_dn ratio burden.** Strongly higher in DQB1*06:02 carriers (AUC 0.789, p = 3e-21) and DRB1*15 carriers (0.778, p = 3e-19).

Other descriptive checks:
- **Hamming-1 neighbours.** A_up has 4 pairs (8/174 sequences) and A_dn none. This is descriptive only; set sizes differ from background.
- **V-call dispersion and batch (POSTHOC, c2_vcheck.json).** The majority-V fraction is 0.38 in candidates vs 0.32 in background, so candidates are not more V-dispersed. Batch-cluster membership of carriers is 0.13 vs 0.14 (p = 0.35). There is no sign of a technical artefact by these proxies.

Top T1D-enriched candidates (all exploratory; none FWER-significant). Columns: junction | majority V | incidence | % present in T1D / CTRL / SDR / FDR | marginal p_up | z_S1 / z_S2 | folds selected:
- CASSLLLNTEAFF | multi-V | 410 | 57.0 / 38.2 / 43.5 / 39.3 | 3.5e-7 | 3.79 / 3.16 | 5/5
- CASSFREMNTEAFF | TRBV05-01 | 66 | 13.8 / 9.2 / 0 / 3.0 | 3.7e-7 | 3.89 / 4.22 | 4/5
- CASSPPPGMNTEAFF | TRBV18-01 | 46 | 10.4 / 3.1 / 0 / 2.5 | 8.8e-7 | 4.39 / 4.04 | 5/5
- CASSPGRDTEAFF | TRBV18-01 | 302 | 44.0 / 25.2 / 32.6 / 28.4 | 1.5e-6 | 4.17 / 3.73 | 5/5

The full table is c2_candidates.tsv. It includes per-group incidence, CMH z, FWER flags, OR/p for 8 HLA markers in negatives, best allele and age AUC.

**The only FWER-significant sequence** is CAWSRDSGSGNTIYF (TRBV30-01 / TRBJ01-03; NEG-enriched, p_dn = 7.8e-10).
- **Incidence by group.** T1D 2/298, CTRL 16/131, SDR 5/46, FDR 43/433.
- **HLA in negatives.** DQB1*06:02 OR (Haldane) about 1,000, p = 1.2e-49; DRB1*15 p = 5e-39.
- **Under conditioning.** Not significant under P1 or P2 (z_S1 = -4.48; z_S2 = -3.29).
- **Reading.** It behaves as a DQ6.2-linked public clonotype whose label association is explained by the depletion of the protective DQB1*06:02 haplotype in T1D.

## 7. Assessment against the frozen criteria
- **(a) WEAKENED.**
  - Sequence features add nothing over covariates: M2 - M0 = -0.002 [-0.005, +0.001], 2/5 folds positive. This meets the frozen "weakens" rule.
  - The sequence-only AUC of 0.627 is above chance, and the permuted controls are 0.47 and 0.50, so there is no leakage.
  - Under the frozen rule, however, M1 is **size-driven**: the size-equalised M1 gives 0.495 [0.454, 0.534].
  - The 1e-3 variant (+0.0022, CI touching 0, 5/5 folds) is one of several secondary variants. It does not meet the criterion and is not interpreted as support.
- **(b) Marginal association SUPPORTED (Holm p = 0.012), but its form indicates a repertoire-size artefact.**
  - The excess is asymmetric: T1D-enriched columns are inflated at every threshold and NEG-enriched columns are deflated at loose thresholds.
  - It vanishes under size equalisation (thin P0 up p = 0.12; no excess at 1e-3 or 1e-2).
  - It largely vanishes under age x size strata.
  - Hand calculation, not executed code: a uniform ~11% higher per-sequence presence probability in T1D (observed unstratified size ratio 1.11) shifts the expected z by about 0.3–0.5 at incidences of 46–100. That multiplies normal tail counts at z ≈ 3.7 by roughly 3.5–6, consistent with 174/37.7 = 4.6.
- **(b)/(d) Covariate-conditional association: NOT SUPPORTED by the frozen tests** (P1 Holm 0.22, P2 Holm 1.0). The POSTHOC Fisher-statistic stratified nulls suggest a small residual excess, so the status is **inconclusive**. A non-significant result here is not evidence of absence: power is limited, and thinning halves the data.
- **(c) NEG-enriched candidates: HLA-linked** (DQB1*06:02/DRB1*15). They show a CTRL > SDR ≈ FDR > T1D incidence gradient that parallels DQ6.2 carriage (0.29/0.26/0.17/0.03).
- **(c) T1D-enriched candidates: age-linked** (more frequent in younger negatives; Holm p = 0.049).
  - HLA linkage is mixed: there is a heavier tail of strong allele associations, plus POSTHOC ratio burden lower in DQ6.2/DR15 and higher in DR4 negatives. The bulk-level test, however, is in the weaker direction.
  - Classification: partly age/HLA-linked structure rather than disease-specific signal.
  - No length or V-family shift vs incidence-matched background, so there is no evidence here for an H1 length coupling.
  - FDR is not intermediate for A_up (CTRL ≈ SDR ≈ FDR).

## 8. Deviations from the frozen plan
1. An extra background (BG_dn, matched to A_dn) was added; the plan specified a background matched to A_up only.
2. The characterisation multiplicity family was fixed after the plan: Holm over 10 A_up/A_dn aggregate tests. Per-marker log-OR tests are descriptive.
3. The plan's MWU on minimum allele p is two-sided. For A_up the significant MWU reflects *weaker* bulk association, so the "stronger than background" criterion is judged **not met** by it. The tail-fraction Fisher tests were added post hoc.
4. POSTHOC analyses, all hypothesis-generating:
   - Fisher statistic under S1/S2/S3 stratified nulls and thin + S1.
   - Ratio burden (the per-10^5 burden in the frozen display was size-confounded: background burden vs log size Spearman -0.68 in negatives).
   - Tail-fraction tests.
   - V-dispersion and batch check.
5. The c2_characterise.py first run crashed at the final summary (bug fixed). Reported values come from the complete rerun.
6. Fold-group encoding: integer row-index groups were used. A string-id variant gives different folds; this was reported, and the integer folds match c1x.

## 9. Limitations
- **Representation.** Exact junction_aa incidence only.
  - Near-neighbour or sequence-family pooling, which could raise power for rare convergent sequences, and junction+V keys were not evaluated.
  - Pgen was not computed; length is the only H1 proxy.
- **Strata are coarse.**
  - Residual confounding by age within bands, by batch, and by ancestry (unavailable) cannot be excluded.
  - Thinning removes size completely but discards about 50% of occurrences.
- **Exchangeability.** Permutation nulls assume exchangeable labels (within strata). Family structure is unrecoverable; relatedness within a label could make the nulls anti-conservative.
- **CV uncertainty.** Bootstrap CIs on pooled OOF predictions ignore training variability; the 3 fold seeds give a partial check.
- **Selection method.** Selection used fixed Fisher thresholds; other learners, such as penalised regression on incidence, were not tried.
- **HLA coding.** Codes rest on audit assumptions A1–A3. NA tokens are treated as untyped, and 44 repertoires have no HLA data.
- **In-sample screen.** All screen statistics are in-sample on the discovery data. Nothing here is independent validation.

## 10. Recommended next steps (for Coordinator decision)
1. **Continuous size/age-calibrated conditional test.** For example, per-sequence expected presence under a Poisson-sampling model in log size plus an age spline, or conditional logistic models on a prespecified candidate set. This would test whether the post hoc residual excess survives without coarse strata. The incidence checkpoint makes this cheap.
2. **HLA-restricted contrasts.** Within DQ8 or DR3/DR4 carriers, compare T1D vs FDR, with FDR as a partial genetic control. This would separate HLA-linked from disease-linked incidence.
3. **Change of hypothesis family.** Given the repeated null predictive increment for this family, prefer a distinct representation, such as similarity-cluster or family pooling or a different hypothesis family, over further threshold tuning.

## Artifacts
Results (/workspace/results/statistics/):
- Main report: c2_results.md.
- Folds: c2_folds.tsv, c2_fold_check.json.
- CV outputs: c2_cv_auc.tsv, c2_cv_oof.tsv, c2_cv_summary.json.
- Screen outputs: c2_screen_summary.json, c2_screen_counts.tsv, c2_candidates_screen_raw.tsv.
- Candidate tables: c2_candidates.tsv, c2_background_characterisation.tsv, c2_candidate_characterisation.json.
- Post hoc outputs: c2_posthoc.json, c2_vcheck.json.

Scripts and logs (/workspace/work/statistics/):
- Plan: c2_plan_FROZEN.md.
- Scripts: c2_common.py, c2_build_incidence.py (+ _test.log), c2_predict.py, c2_screen.py, c2_retrieve_candidates.py, c2_characterise.py, c2_posthoc.py, c2_vcheck.py, c2_fold_check.py, c2_print_nsel.py.
- Logs: a matching .log for each script.

Cache (/workspace/work/statistics/c2_cache/):
- c2_incidence_ge5.npz (incidence checkpoint).
- c2_build_incidence.json.
- c2_fold_selected.npz.
- c2_candidates.npz.
- c2_retrieved_rows.tsv.

Seeds: base 20261205; permutations base + 1000·k; post hoc + 7000 / 8000 / 9000 / 9100.
