# Cycle 1 results: frozen H1/H3 pipeline on real labels, plus Amendment A1 reporting

Author role: tcr-ma-statistics. V3 continuation, Delegation 7. Date: 2026-11-27.

Scope:
- Benchmark-100 discovery partition only.
- Every result is EXPLORATORY: all 100 repertoires were explored previously.
- No holdout or historical artefacts were accessed.
- Biological interpretation is left to Biology. This report gives the statistical reading only.

Execution status: **COMPLETE**.
- The frozen script ran unchanged.
- results.json status is "complete".
- 1999 of 1999 null rows are non-NaN for H1, H4 and the stability counts. 2000 of 2000 labellings are finite for P2/H3. 99 of 99 partner-null values are non-NaN.
- **C4 (PYTHONHASHSEED=0) is NOT addressed.** The runtime refused the env-var prefix ("This command requires approval"), so the run used no fixed hash seed. Its quantified effect is in Section 5.

---------------------------------------------------------------------------------------------

## 1. FROZEN PRIMARY RESULTS (as preregistered)

Source: `results.json` (frozen script output).
- B = 1999, so the minimum p is 0.0005.
- Standardised effect = (observed - null mean) / null SD. It is taken from `posthoc_descriptive_checks.json`, computed from the saved nulls.

| Test | Observed | Null mean (SD) | Std. effect | Raw p | MC 95% CI of raw p | Holm p | Joint minP (secondary) |
|---|---|---|---|---|---|---|---|
| P1: mean pooled OOF AUC, weighted, alpha 0.05 (upper tail) | 0.5217 | 0.4971 (0.0594) | +0.41 | 0.333 | [0.312, 0.354] | 0.333 | 0.594 |
| P2: TPM(0.05) (upper tail) | 771.7 | 652.5 (105.1) | +1.13 | 0.1375 | [0.122, 0.153] | 0.275 | 0.289 |
| P3: T, incidence 2-5 (two-sided) | 0.03412 | -0.00094 (0.01750) | +2.00 | 0.045 | **[0.032, 0.059]** (A1 C2 corrected; the frozen [0.0359, 0.0545] is superseded) | 0.135 | 0.1085 |

Null correlations: P1-P2 0.894, P1-P3 0.015, P2-P3 0.054. These match the design-stage values.

**Decision under R1/R2 (Amendment A1):**
- **No primary test survives Holm at FWER 0.05.** H1 (P1 or P2) is not supported, and H3 (P3) is not supported.
- P1 and P2: not significant (raw p > 0.05).
- P3: **"nominal only"**. Raw p = 0.045 <= 0.05, but Holm p = 0.135. Under R1 this is not support.
  - Its corrected MC interval [0.032, 0.059] straddles 0.05, so even the nominal label is Monte-Carlo-uncertain.
- R2: no test is MC-borderline. Each MC interval excludes its Holm step threshold:
  - P3, rank 1, threshold 0.0167;
  - P2, rank 2, threshold 0.025;
  - P1, rank 3, threshold 0.05.
- Per the preregistered table (design section 6), the outcome is "no evidence detected at the stated sensitivity". It is **not** "absence of signal".
- The observed P1 AUC of 0.522 is far below the minimal detectable mean AUC of about 0.62.

## 2. Frozen secondary results

### 2.1 H1 prediction variants
Minimum-p adjustment is over the 13-variant family.

| Variant | Observed AUC | Null mean | Raw p | minP-adj p | Mean selected per fold (S+, S-) |
|---|---|---|---|---|---|
| a0.05_weighted_logOR_primary | 0.5217 | 0.4971 | 0.333 | 0.792 | 165.9, 213.5 |
| a0.01_weighted_logOR | 0.5494 | 0.4998 | 0.191 | 0.602 | 16.6, 30.2 |
| a0.10_weighted_logOR | 0.5418 | 0.4965 | 0.2375 | 0.687 | 585.4, 692.0 |
| a0.05_unweighted | 0.5165 | 0.4981 | 0.3885 | 0.843 | 165.9, 213.5 |
| a0.005_unweighted | 0.5661 | 0.5021 | 0.1475 | 0.503 | 5.4, 14.5 |
| a0.01_unweighted | 0.5424 | 0.4999 | 0.232 | 0.677 | 16.6, 30.2 |
| a0.10_unweighted | 0.5191 | 0.4979 | 0.364 | 0.822 | 585.4, 692.0 |
| a0.05_weighted_canonical_only | 0.5234 | 0.4971 | 0.3255 | 0.785 | 165.5, 212.8 |
| a0.05_weighted_traininc_4-10 | 0.5110 | 0.4961 | 0.416 | 0.868 | 82.3, 104.0 |
| a0.05_weighted_traininc_11-40 | 0.5548 | 0.4987 | 0.216 | 0.652 | 39.6, 43.7 |
| a0.05_weighted_traininc_41-80 | 0.5117 | 0.4999 | 0.432 | 0.878 | 43.9, 65.8 |
| a0.05_weighted_posdir_only (descriptive) | 0.4475 | 0.4984 | 0.808 | 0.994 | 165.9, 213.5 |
| a0.05_weighted_negdir_only (descriptive) | 0.5666 | 0.4952 | 0.1085 | 0.4105 | 165.9, 213.5 |

**P1 uncertainty:**
- Per-repeat AUCs: 0.436, 0.550, 0.521, 0.545, 0.525, 0.490, 0.530, 0.511, 0.524, 0.584. SD 0.039, range 0.436-0.584.
- Null-centred AUC: +0.0245.
- Lower-tail (anti-learning) diagnostic: p = 0.668. There is no R4 anomaly.
- Per-fold mean AUC check: 0.542, against a null mean of 0.499 (SD 0.073); p = 0.2725.
- Stratified bootstrap 95% interval: [0.455, 0.592]. **This captures test-sampling variability only** (no refitting) and is not used for inference.

### 2.2 H1 association variants
Minimum-p adjustment is over the 9-statistic family.

| Statistic | Observed | Null mean | Null q95 | Raw p | minP-adj p |
|---|---|---|---|---|---|
| TPM_tau0.05 (P2) | 771.7 | 652.5 | 832.9 | 0.1375 | 0.413 |
| K_a0.001 | 7 | 1.53 | 5 | 0.0225 | 0.098 |
| K_a0.01 | 23 | 21.9 | 37 | 0.3965 | 0.856 |
| K_a0.05 | 194 | 167.7 | 212 | 0.1605 | 0.479 |
| K_a0.01_inc6-10 | 4 | 3.55 | 10 | 0.368 | 0.804 |
| K_a0.01_inc11-50 | 7 | 9.08 | 17 | 0.679 | 0.986 |
| K_a0.01_inc51-100 | 12 | 9.24 | 19 | 0.2565 | 0.670 |
| K_a0.01_posdir | 4 | 11.04 | 22.1 | 0.9655 | 1.0 |
| K_a0.01_negdir | 19 | 10.82 | 22 | 0.0905 | 0.304 |

K_a0.001 has a nominal excess (7 observed against a null mean of 1.53) that does not survive minP (0.098). Under R1 this is "nominal only".

Permutation-FDR curve: FDR_hat(t) = null mean count / observed count. All frozen values are <= 1, so the C3 cap changes nothing in this run.

| Threshold t | Observed K(t) | Null mean | FDR_hat | Monotone (descriptive) |
|---|---|---|---|---|
| 4.8e-5 | 1 | 0.062 | 0.062 | 0.062 |
| 1.06e-3 | 7 | 1.60 | 0.228 | 0.228 |
| 4.9e-3 | 15 | 9.34 | 0.623 | 0.623 |
| 1.07e-2 | 24 | 22.5 | 0.938 | 0.822 |
| 0.05 | 194 | 167.7 | 0.864 | 0.864 |

The single sequence at p <= 4.8e-5 is a per-sequence observation. By Markov's inequality, at most 6.2% of null labellings contain one or more such sequences. This is descriptive only and was examined after the results were seen.

### 2.3 H3 variants and decomposition
All p-values are two-sided. Minimum-p adjustment is over the 9-statistic family. The MC intervals are the A1 C2-corrected ones.

| Statistic | Observed | Null mean (SD) | Raw p | MC 95% CI | minP-adj p |
|---|---|---|---|---|---|
| T_2 | 0.0279 | -0.0007 (0.0257) | 0.261 | [0.231, 0.291] | 0.867 |
| T_3-5 | 0.0297 | -0.0007 (0.0161) | 0.066 | [0.050, 0.083] | 0.362 |
| **T_2-5 (P3)** | 0.0341 | -0.0009 (0.0175) | 0.045 | [0.032, 0.059] | 0.267 |
| T_6-10 | 0.0091 | -0.0005 (0.0163) | 0.52 | [0.481, 0.559] | 0.994 |
| T_11-50 | 0.00048 | -0.00003 (0.0027) | 0.804 | [0.760, 0.847] | 1.0 |
| T_>50 | 0.00055 | 0.00001 (0.00046) | 0.246 | [0.217, 0.275] | 0.844 |
| T_primary_excl_strong_pairs | 0.0168 | -0.0005 (0.0153) | 0.269 | [0.239, 0.300] | 0.876 |
| T_primary_strong_pairs_only | 0.0231 | -0.0004 (0.0192) | 0.229 | [0.201, 0.258] | 0.823 |
| LOO_partner_label_auc_primary (transductive, R6) | 0.656 | 0.496 (0.079) | 0.041 | [0.029, 0.054] | 0.248 |

**Decomposition of mean log O/E for PP, NN and PN pairs**, with aggregate O/E within vs between:

| Stratum | PP | NN | PN | Aggregate O/E within / between |
|---|---|---|---|---|
| 2 | -0.409 | -0.435 | -0.450 | 1.020 / 0.981 |
| 3-5 | -0.157 | -0.145 | -0.181 | 1.020 / 0.981 |
| 2-5 | -0.1772 | -0.1785 | -0.2119 | 1.020 / 0.981 |
| 6-10 | -0.138 | -0.144 | -0.150 | 1.002 / 0.998 |
| 11-50 | -0.0040 | -0.0044 | -0.0047 | 1.000 / 1.000 |
| >50 | 0.00017 | 0.00013 | -0.00039 | 1.000 / 1.000 |

In stratum 2-5 the nominal positive T is symmetric: PP and NN exceed PN by about the same amount (0.035 and 0.033). The strong-pair-excluded and strong-only variants both point the same way (standardised about +1.1 and +1.2). Neither is significant, so the data cannot say whether the nominal alignment is diffuse or partner-concentrated.

LOO_partner_label_auc is transductive (R6). It is an association statistic, NOT predictive accuracy.

### 2.4 H4 variants (sentinel)
The frozen tests are upper-tail. The lower-tail values are post hoc and descriptive, from `posthoc_descriptive_checks.json`.

| Variant | Observed AUC | Repeat SD | Null mean (SD) | Raw p (upper) | minP-adj | Lower-tail p (post hoc, descriptive) |
|---|---|---|---|---|---|---|
| all29_primary | 0.437 | 0.034 | 0.499 (0.072) | 0.7995 | 0.990 | 0.201 |
| length8 | 0.393 | 0.044 | 0.493 (0.073) | 0.9145 | 0.999 | 0.086 |
| centralAA20 | 0.474 | 0.020 | 0.498 (0.073) | 0.6275 | 0.950 | 0.374 |
| publicness5 | 0.581 | 0.015 | 0.494 (0.072) | 0.1045 | 0.2955 | 0.896 |

### 2.5 Partner sensitivity (descriptive)
- Partner-removed AUC: 0.4435 (per-repeat SD 0.042, range 0.387-0.524).
- Random-removed AUC (frozen control): 0.5598 (SD 0.039, range 0.507-0.626).
- Difference: -0.116.
- Training repertoires removed per test repertoire: mean 13.09, range 7-19.
- Partner-removed null (B = 99): mean 0.499, SD 0.054. Upper-tail p = 0.81.
- Section 3 (S1) shows this difference is NOT partner-specific.

### 2.6 Stability and selected-set sizes
- Stable sequences (selection frequency >= 0.5): 78 positive-direction + 128 negative-direction = 206.
- Null: mean 92.4 + 90.6 = 183.0 (positive-direction q95 128, negative-direction q95 125).
- Upper-tail p for the total: 0.2035.
- Per-fold selected-set sizes are in the Section 2.1 table.

## 3. AMENDMENT A1 RESULTS (not part of the original preregistration)

Definitions:
- `results/statistics/01_design/amendment_A1_statistics_operationalisation.md`, written and hashed before the run.

Outputs:
- `amendment_A1/amendment_A1_results.json`
- `amendment_A1/candidates_real_labels_A1_annotated.tsv`

Fidelity checks (all passed):
- The label vector was reconstructed from the saved permutations, consistent for 1999 of 1999 rows.
- The saved OOF AUCs were reproduced with difference 0.
- The candidate TSV was reproduced exactly.
- The recomputed null stable counts equal `null_stab` for all 199 permutations used.
- The frozen partner and random-removal AUCs were reproduced with difference 0.

### C2. MC interval for P3
- Smaller-tail count: c = 44 of 1999.
- Clopper-Pearson interval for the tail probability: [0.0160, 0.0294].
- Two-sided p = 0.045, MC 95% CI [0.0321, 0.0589].
- The frozen interval [0.0359, 0.0545] was too narrow and is superseded.

### C3. Set-level FDR of the stable set
- **FDR_stable = min(1, 183.0 / 206) = 0.888.** The median-based version is 0.879.
- Positive direction: 92.4 / 78 = 1.19, capped at **1.0**.
- Negative direction: 90.6 / 128 = **0.708**.
- By full-incidence stratum (199-permutation recomputed subset):

| Stratum | Observed | Null mean | FDR |
|---|---|---|---|
| 6-10 | 80 | 67.8 | 0.85 |
| 11-50 | 64 | 57.2 | 0.89 |
| >50 | 62 | 59.7 | 0.96 |

### C1. Incidence-matched, label-free backgrounds for the 206 candidates
Matched means are taken over all universe sequences with the same full-data incidence. The matched-resample interval uses 2000 draws. The null-selection reference uses 199 recomputed null stable sets.

| Attribute | Observed | Matched expected | Difference | Matched-resample 95% (p) | Null-selection reference for the difference: mean (SD), two-sided p |
|---|---|---|---|---|---|
| Holder strong-pair fraction | 0.1587 | 0.1649 | -0.0062 | [0.157, 0.172] (0.098) | -0.0007 (0.0083), 0.45 |
| Length (aa) | 14.38 | 14.00 | +0.38 | [13.74, 14.28] (0.006) | 0.001 (0.201), 0.07 |
| Canonical rate | 1.000 | 0.996 | +0.004 | [0.985, 1.0] (0.81) | 0.0001 (0.0052), 0.67 |

The frozen non-matched density 0.163 was the wrong reference. Against the correct matched background, candidates show no concentration of strong sharing partners among their holders.

By direction:
- Positive-enriched (n = 78): strong-pair fraction -0.0026 (p 0.67); length -0.15 (p 0.51).
- Negative-enriched (n = 128): strong-pair fraction -0.0084 (p 0.088); length **+0.71** (matched-resample p 0.001). No null-selection reference exists per direction.
- In the random-label test run (B = 30), candidate subsets also differed in length from their matched backgrounds (negative-enriched p 0.03; stratum 11-50 p 0.015). Matched-resample p-values therefore overstate how unusual such length differences are. The null-selection reference is the more relevant comparison.

### S2. Diagnostics so that a null H4 is not over-read (R7)

**(i) Publicness class differences, positive minus negative.** Single-step minP is over 5 strata; B = 1999.

| Stratum | Mean pos | Mean neg | Delta | Std. delta | Two-sided p | minP-adj |
|---|---|---|---|---|---|---|
| inc2 | 0.0892 | 0.0942 | -0.0050 | -0.47 | 0.022 | 0.1025 |
| inc3-5 | 0.0382 | 0.0387 | -0.0005 | -0.10 | 0.658 | 0.995 |
| inc6-10 | 0.00946 | 0.00995 | -0.0005 | -0.32 | 0.121 | 0.451 |
| inc11-50 | 0.0197 | 0.0198 | -0.0001 | -0.07 | 0.712 | 0.999 |
| inc>50 | 0.0527 | 0.0531 | -0.0004 | -0.22 | 0.268 | 0.772 |

Descriptive extras, outside the family:
- Private (incidence-1) fraction: 0.7908 vs 0.7843, delta +0.0065, two-sided p 0.031.
- Unique sequences per repertoire: 24,985 vs 24,986, p 0.19. Redundancy does not differ.
- Pooled within-class Spearman correlation of the OOF primary score with the >50 publicness fraction: -0.27. For the other strata it lies between -0.05 and +0.09.
- Frozen H4 publicness5: AUC 0.581, p 0.1045 (minP-adjusted 0.2955).

**(ii) Direction-specific AUCs.**
- posdir_only: 0.448 (two-sided p 0.386).
- negdir_only: 0.567 (upper-tail p 0.1085, two-sided 0.217).
- Difference: -0.119 (two-sided p 0.122).
- Mean: 0.507 (upper-tail p 0.39).

**(iii) S+/S- asymmetry**, A = (n+ - n-)/(n+ + n-):

| Set | n+ / n- | A | Two-sided p (null) |
|---|---|---|---|
| Per-fold selected at alpha 0.05 | 165.9 / 213.5 | -0.126 | 0.12 (199 recomputed) |
| Stable set | 78 / 128 | -0.243 | 0.089 (1999) |
| P2 K(0.01) | 4 / 19 | -0.652 | 0.047 (1999) |

- Per-fold total size: 379.4 against a null mean of 348.0, two-sided p 0.22.
- Direction fraction of the stable set: 0.379 positive against a null mean of 0.50, two-sided p 0.06 (199 permutations).

Reading against the pre-declared aid:
- The pattern matches the one A1 said a dense class publicness shift would produce:
  - direction AUCs on opposite sides of the null, with their mean at the null;
  - an excess of negative-enriched selection in all three representations;
  - all five publicness deltas negative (positives slightly more private);
  - a negative correlation between the OOF score and the public fraction.
- None of these diagnostics is significant after minP. They are strongly mutually dependent, so they are not independent evidence. They are descriptive.

### S1. Class-matched random-removal control (descriptive)

| Removal scheme | Mean AUC | SD | Range |
|---|---|---|---|
| Partner removal | 0.4435 | 0.042 | 0.387-0.524 |
| Frozen random control | 0.5598 | 0.039 | 0.507-0.626 |
| **Class-matched control** | **0.4510** | 0.055 | 0.365-0.540 |

Per-repeat differences:
- d = partner - random: mean -0.116, SD 0.048, negative in 10 of 10 repeats.
- dC = partner - class-matched: mean **-0.0075**, SD 0.031, range -0.046 to +0.050, negative in 7 of 10 repeats.

Other details:
- Mean positive fraction of the partner sets: 0.485. Class-matched shortfall: 0.

Reading: removing random repertoires with the same class composition as the partner set reproduces almost all of the partner-removal drop. **The frozen partner-minus-random difference is attributable to the class composition of the removed set, not to partner identity.** This is the Reviewer's S1 concern, now observed.

### R8 classifications (mechanical, as pre-declared)

**R8(a): not applicable.** Neither P1 nor P2 is Holm-significant.
- For the record, the classification would be "not localisable": every stratum statistic has minP-adj >= 0.65.
- Standardised effects:
  - traininc 4-10: +0.22
  - traininc 11-40: +0.79
  - traininc 41-80: +0.16
  - K inc6-10: +0.12
  - K inc11-50: -0.44
  - K inc51-100: +0.57

**R8(b): not applicable.** P1 is not Holm-significant. The descriptive values:
- m0 = 0.4991.
- e_P = -0.056, e_R = +0.061, e_C = -0.048.
- rho (frozen control) = -0.92.
- With the frozen control alone the rule would read "material dependence". With the class-matched control it is "not applicable" (e_C <= 0).
- Had R8(b) applied, the combined result would be "indeterminate (control-dependent)". S1 shows the frozen-control reading is a class-composition effect.

## 4. Candidate summary (EXPLORATORY; selection-biased; not validated)

**Overall:**
- 206 stable sequences: 78 positive-enriched, 128 negative-enriched.
- Full-incidence strata:

| Stratum | Count | Null mean |
|---|---|---|
| 3-5 | 0 | 0 |
| 6-10 | 80 | 67.8 |
| 11-50 | 64 | 57.2 |
| >50 | 62 | 59.7 |

- All 206 are canonical.

**Under R9:**
- Neither P1 nor P2 survives Holm.
- The set-level FDR estimate is **0.89** (positive direction 1.0, negative 0.71).
- The list is therefore **expected to be dominated by false positives and must not be interpreted as signal.**
- Their incidence-matched backgrounds are in Section 3, C1.

**Files:**
- Full lists: `/workspace/results/statistics/02_cycle1_primary/candidates_real_labels.tsv` (frozen) and `/workspace/results/statistics/02_cycle1_primary/amendment_A1/candidates_real_labels_A1_annotated.tsv` (with capped and monotone per-grid FDR, set-level FDR and matched backgrounds).

**Top 10.** These are ranked by selection frequency (all 1.0), then by the full-data two-sided Fisher p.
- Per-grid FDR is capped and is the FDR of {p2 <= t}, not of this list.
- The Fisher p is descriptive and selection-biased.

| junction_aa | Direction | n_pos / n_neg | Incidence | Fisher p2 | Per-grid FDR | Length (matched) | Strong-pair fraction (matched) |
|---|---|---|---|---|---|---|---|
| CAITRSTGNGEQYF | neg | 5 / 24 | 29 | 4.7e-5 | 0.062 | 14 (14.5) | 0.170 (0.167) |
| CASSNLPSGTGGYNEQFF | neg | 38 / 50 | 88 | 2.3e-4 | 0.258 | 18 (13.9) | 0.164 (0.164) |
| CSASGRDLNTEAFF | neg | 36 / 49 | 85 | 3.9e-4 | 0.178 | 14 (13.8) | 0.166 (0.164) |
| CSARDRTGYQETQYF | neg | 29 / 45 | 74 | 4.7e-4 | 0.178 | 15 (13.8) | 0.173 (0.164) |
| CASSQYLNTEAFF | pos | 40 / 23 | 63 | 8.0e-4 | 0.228 | 13 (13.7) | 0.163 (0.164) |
| CASSGGLAGGTDTQYF | neg | 1 / 13 | 14 | 8.5e-4 | 0.228 | 16 (14.0) | 0.154 (0.172) |
| CASSSLRDTQYF | neg | 30 / 45 | 75 | 9.7e-4 | 0.228 | 12 (13.8) | 0.172 (0.164) |
| CASSLSAPDSEDYGYTF | neg | 1 / 12 | 13 | 1.8e-3 | 0.342 | 17 (13.7) | 0.167 (0.171) |
| CASSPGRGGELFF | neg | 5 / 18 | 23 | 3.7e-3 | 0.623 | 13 (14.1) | 0.174 (0.163) |
| CASSLSVEQYF | pos | 23 / 9 | 32 | 4.9e-3 | 0.623 | 11 (13.9) | 0.173 (0.166) |

## 5. Execution record

**Order of operations** (UTC; log times are local, UTC+1):
1. A1 operationalisation file written at 22:06:52.
2. A1 script tested on random-label outputs only (B = 30), with output in `work/statistics/02_A1_test_random_labels/`. Final A1 script mtime 22:12:16.
3. Pre-run provenance recorded at 22:13:05 (`work/statistics/02_prerun_provenance.json`). At that moment `02_cycle1_primary/` and `checkpoint_real.npz` were both absent.
4. Real run from about 22:13:16 to 22:26:02.
5. A1 reporting on the real outputs from 22:26:20 to 22:27:29.
6. Post hoc checks at 22:29.

**Real-run command.** The requested `PYTHONHASHSEED=0 ...` was refused twice with "This command requires approval". The command actually run was:
`"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/01_h1_h3_pipeline.py --mode run --labels real`
- Foreground, Bash timeout 2,400,000 ms.
- The tool reported no error or non-zero exit, and the script printed its final "total wall" line.
- The console log is saved verbatim in `work/statistics/02_real_run_console_log.txt`.

**Completion checks:**
- results.json status "complete".
- B = 1999; 1999 of 1999 complete rows in null_h1, null_h4, null_stab and null_h1_fold.
- partner B = 99; 99 of 99 finite values.
- Kall and H3all: 2000 of 2000 finite labellings.

**Resources:**
- Total wall time 765.9 s (12.8 min).
- Main permutation replicate: mean 0.322 s (min 0.229, max 1.244). Partner permutation: 1.094 s.
- Peak RSS 852 MB, against 458 MB at the B = 30 timing stage. The increase is expected from the B = 1999 arrays and is not a problem.
- The A1 script took 64.2 s (peak not recorded).

**Seeds** (frozen):
- CV: 202611270 + r.
- Permutations: 202611271.
- Bootstrap: 202611274.
- Partner random control: 202611275.

New A1 seeds:
- S1: 202611280.
- C1 resampling: 202611281.

**Universe exactness assertion:** passed. Main kmin 4; partner worst-case kmin 3; up to 21 partners removed.

**PYTHONHASHSEED / C4: not addressed (unset).** The effect was quantified by recomputing observed statistics in a different process, also with an unset hash seed:
- The primary and all weighted-variant AUCs are identical (difference <= 2.2e-16).
- Unweighted variants differ by up to 3.0e-4 (`a0.005_unweighted`). This comes from tie-breaking of discrete scores.
- Stable counts and selected-set sizes are identical.
- P2 and P3 are built from exact integer counts.
- No p-value-relevant effect is expected.

**C5:** `work/statistics/01_pipeline/checkpoint_real.npz` was written by the frozen script with status "complete". It is not resumable, and it was not needed.

**Hashes:**

| File | SHA-256 |
|---|---|
| Frozen script | 1a41f807d6d685b50c805ffd8f02c2c647a22e6d0ca3c524da99e355b5dcc209 |
| Frozen design | 3c905e0e0abba48ba0e2bb1fb8b8810309d33eaea6aef30abcd52c5487487dfa |
| Coordinator A1 | 56c4c37cd10658f52b1fac645fdb1133c338d1a52fb7d8a26fb755ece345e058 |
| Statistics A1 | 676eaee413850af36fd6afab46acaa440a1e4e55b163b57d9f3fdc570735dc9a |
| A1 script | d2c39d55ecb6ff0cdbe96df99a1afe949010e5cbe3faee9218090c66d656461c |
| results.json | 9a556d823bdd64258113bb7081ae43260d05dd052426072e756f6b29714f1207 |
| null_distributions.npz | d36897390b0e0164d9784a3db2f59e5f7c6b0ba6879e768940e190fe5ca26735 |
| oof_scores.npz | 1c8b23bdaf01314b0f9067276882252a6852dda24340633bbd02837b1ba46b48 |
| candidates_real_labels.tsv | 82767234a7d52858b8798587b4f5f8c22d6d2e71e34d7a8f83fe7f439c8548a4 |

After the run, every pre-run file was re-hashed and found unchanged (`posthoc_descriptive_checks.json`).

**Anomalies:**
1. The PYTHONHASHSEED prefix was refused (C4 unaddressed; quantified above).
2. Partner-removed AUC (0.444) lies below the null mean while random-removed (0.560) lies above it. S1 explains this as a class-composition effect.
3. H4 length8 AUC is 0.393 (descriptive lower-tail p 0.086). This is not extreme.
4. One permutation replicate took 1.24 s, about 4x the mean. This is system jitter with no effect on results.
5. Peak memory was higher than at the timing stage (see Resources).

**Post hoc material.** `02b_posthoc_checks.py` was written AFTER the results were seen. It contains:
- the post-run hash verification;
- H4 lower-tail positions;
- primary standardised effects.

The Markov bound in Section 2.2 is also post hoc. None of these is preregistered or part of A1.

## 6. Strictly statistical reading under R1-R10

- **R1/R2.**
  - No member of the primary family survives Holm, and none is MC-borderline.
  - H1 is not supported, and H3 is not supported.
  - P3 is "nominal only": raw 0.045, Holm 0.135. Its MC interval also crosses 0.05.
  - Secondary nominal results are not support either: K_a0.001 (raw 0.0225, minP-adjusted 0.098) and LOO_partner AUC (raw 0.041, minP-adjusted 0.248).
- **Sensitivity context** (design section 6):
  - The data are compatible with no H1 effect.
  - They are also compatible with effects below the detection limits:
    - fewer than about 30 class-exclusive witnesses at about 16% prevalence;
    - moderately enriched public sequences (fewer than about 100 at OR about 2.3);
    - any incidence-2 signal.
  - H3 detects only very diffuse rare signals (about 3,000 sequences).
  - The P1 bootstrap interval [0.455, 0.592] (test-sampling only) excludes nothing in that range.
  - "No evidence detected at the stated sensitivity" is the correct summary, not "absence of signal".
- **R3.** Not triggered, because P3 did not survive Holm.
- **R4.** P1 lower-tail p = 0.668. There is no anti-learning anomaly in the primary.
- **R5.** T > 0 is nominal only. The decomposition is symmetric (PP and NN both exceed PN by about 0.034). The strong-pair split is uninformative. Even if confirmed, this data could not separate a diffuse rare label-associated signal from label-aligned population, batch or construction structure.
- **R6.** LOO_partner AUC 0.656 is a transductive association statistic, not predictive accuracy.
- **R7 / S2.**
  - The null publicness5 sentinel (p 0.1045) does not exclude publicness.
  - The S2 diagnostics show a coherent but non-significant pattern consistent with a small class difference in repertoire publicness: positive repertoires are slightly more private, especially in the incidence-2 fraction.
  - This pattern is in the direction that would also produce:
    - the negative-direction excess in K(0.01) and in the stable and selected sets;
    - the opposite-signed direction-specific AUCs.
  - The non-significant P2 excess (+1.13 SD) and the K_a0.001 excess may therefore partly reflect publicness, not sparse sequence-level association.
  - This is a statistical observation only.
- **R8.**
  - Neither classification is applicable.
  - Descriptively, the frozen partner-sensitivity difference is a class-composition artefact (S1), not evidence of partner dependence.
- **R9.**
  - The candidate list has a set-level FDR of 0.89.
  - It is expected to be dominated by false positives and is not interpreted as signal.
  - Candidates show no concentration of strong sharing partners relative to incidence-matched backgrounds. Their length excess (+0.38 aa) sits at the edge of what selection under exchangeable labels produces (null-selection p 0.07).
- **R10.**
  - Everything here is exploratory within a previously explored partition.
  - It is not validation.
  - There is no claim of antigen specificity, mechanism or disease specificity.

**Recommended next statistical steps for the Coordinator.** Biology should judge scientific merit.
1. Any follow-up on the S2 publicness and private-fraction pattern, or on the nominal rare-sharing homophily, is now **informed by this run's results**. It must be preregistered as a new exploratory hypothesis with this selection effect stated. The same 100 repertoires cannot confirm it.
2. If the partner analysis is revisited, a descriptive breakdown of partner-set class composition by test-repertoire class would explain the S1 result directly. It is cheap and uses training labels only.
3. Do not increase B or re-run the primaries. The frozen inference is final for this cycle.
