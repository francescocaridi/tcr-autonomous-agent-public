# 01 Pre-registered statistical design: Cycle 1 (H1 primary, H3 companion, H4 sentinel)

Author role: tcr-ma-statistics. V3 Delegation 3 (Cycle 1). Date: 2026-11-27.

Status: FROZEN before any real-label computation.
- In this delegation every computation used random labels or random labels plus implanted synthetic features. These are the timing runs, the implementation checks and the power simulation.
- The only code path that reads `label_positive` is `--mode run --labels real`. It was not executed.
- No real-label AUC, p-value, enrichment count or candidate list exists.

Inputs read:
- protocol v3
- Biology 01_hypotheses_and_literature.md
- statistics 00_data_audit outputs and scripts

The holdout and historical artefacts were not accessed. All results from this partition are exploratory because the 100 repertoires were explored previously.

Implementation: `/workspace/work/statistics/01_h1_h3_pipeline.py`. All configuration values below are hard-coded in `CFG`, `H1_VARIANTS` and `H4_VARIANTS` in that script.

---------------------------------------------------------------------------------------------

## 1. Hypotheses, null/alternative, unit, primary statistics, multiplicity

Statistical unit: the repertoire (n = 100; 50 positive / 50 negative).
- Sequences are features, never labelled observations.
- All inference permutes the repertoire label vector with the 50/50 margin fixed.
- Label semantics are unknown, so every procedure is direction-agnostic: either label-swap invariant or two-sided.

Interpretive caveat: each permutation test is formally a test of the global null that labels are independent of the data. Attribution to sequence-level incidence (H1) or to sharing structure (H3) rests on how the statistic is constructed and on the diagnostics in Sections 4-5.

### H1 (primary): label-differential incidence of exact junction_aa sequences
- H0: the label vector is exchangeable with respect to the repertoire x sequence presence/absence matrix.
- HA: some set of exact sequences has class-differential incidence, in either direction or both.

**P1 (out-of-fold prediction)**

Statistic: mean over 10 CV repeats of the pooled out-of-fold (OOF) AUC of the following score.

Score construction, inside each training fold (n1 = n0 = 40):
- For each sequence j, take its training-fold counts a_j (positive holders) and b_j (negative holders).
- Compute one-sided hypergeometric (Fisher) p-values in both directions:
  - p+_j = P(X >= a_j), with X ~ Hypergeom(80, n1, a_j + b_j).
  - p-_j is defined symmetrically.
- Selected sets: S+ = {p+ <= 0.05} and S- = {p- <= 0.05}.
- Weight: w_j = |log[(a+0.5)(n0-b+0.5) / ((b+0.5)(n1-a+0.5))]| (Haldane-Anscombe log odds ratio).

Score for a held-out repertoire i:

`s_i = sum_{S+} x_ij w_j / sum_{S+} w_j  -  sum_{S-} x_ij w_j / sum_{S-} w_j`

Each term is set to 0 if its set is empty.

Rationale for the score form:
- It is the weighted fraction of each class-enriched set that is present in the test repertoire.
- Under H0 both terms have the same expectation, so scores are comparable across folds.
- Repertoire-level "publicness" (degree) cancels to first order.
- Evidence for this: under one random labelling, the direction-specific scores diverged (pos-only AUC 0.58, neg-only 0.38) while the two-directional score did not (0.45).

Test direction: one-sided, upper tail.
- The procedure is label-swap invariant in distribution: swapping labels swaps S+ and S- and flips the sign, so the AUC is unchanged.
- The lower tail is reported only as an anti-learning diagnostic.

**P2 (aggregate association, all 100 repertoires)**

Statistic: the truncated-product statistic TPM = sum_j -log(p_j) * 1{p_j <= 0.05}.
- p_j is the two-sided Fisher p = min(1, 2 min(one-sided)) for sequence j with 50/50 margins.
- Test: upper-tail permutation p-value.
- The minimum attainable two-sided p is 0.495 at incidence 2, 0.24 at 3, 0.117 at 4, 0.056 at 5 and 0.027 at 6. TPM therefore effectively covers sequences with incidence >= 6.
- Per-sequence p-values are dependent: the null SD of K(0.01) is 8.3, against a Poisson SD of about 4.7. They are never treated as independent evidence. The permutation absorbs the dependence.

### H3 (companion): label alignment of the rare pairwise sharing structure
- H0: node labels are exchangeable with respect to pairwise sharing.
- HA: within-class pairs share more (homophily) or fewer (heterophily) rare sequences than between-class pairs, after degree correction.

**P3**

Pair quantities:
- O_ab = number of sequences with full-data incidence 2-5 shared by repertoires a and b.
- E_ab = t_a t_b, the label-free degree-corrected quasi-independence fit with row sums matched (as in audit 00c).
- r_ab = log((O_ab + 1) / (E_ab + 1)).

Statistic: T = mean_{a<b, y_a = y_b} r_ab - mean_{a<b, y_a != y_b} r_ab.

Test: two-sided node-label permutation (2 x smaller tail, capped at 1).
- O and E are fixed. Only the label assignment changes, so the full dependence structure is preserved.

Why incidence 2-5 is primary:
- This is where the audit documented the overdispersion (dispersion 29.3).
- It is the stratum where no single sequence is testable (no sequence of incidence <= 5 can reach two-sided p <= 0.05). H3 is the only evidence channel for the rare regime.
- Strata 6-10, 11-50 and >50 overlap H1 information and are secondary.

### H4 (secondary sentinel, not in the primary family)
Statistic: mean OOF AUC (same CV) of a shrinkage LDA on 29 per-repertoire composition features:
- 8 length-bin fractions: <=11, 12, ..., 17, >=18.
- 20 amino-acid frequencies of the central region s[4:L-4] (for L >= 10).
- The non-canonical fraction.

Model details:
- Standardisation fitted on the training fold.
- Pooled within-class covariance with Ledoit-Wolf shrinkage.
- Discriminant w = Sigma^-1 (m1 - m0).

Test: upper-tail permutation p-value.

Variant `publicness5`: fractions of a repertoire's sequences in full-data incidence strata 2, 3-5, 6-10, 11-50 and >50.
- These features are transductive but label-free.
- They were added because the random-label run showed that repertoire-level publicness can drive the direction-specific scores.

### Multiplicity
- **Primary family** = {P1, P2, P3}. Holm at FWER 0.05 governs all primary claims.
- H1 counts as supported if P1 or P2 survives Holm.
- Secondary view of the primary family: Westfall-Young single-step minP over the joint permutation distribution, reported as `p_minP_single_step_joint_secondary`. It exploits the strong null correlation of P1 and P2: rho = 0.89 over 299 random-label nulls. The P1-P3 and P2-P3 correlations are 0.05 and 0.12.
- Holm is deliberately conservative here.
- **Within each hypothesis**, every pre-declared variant (Section 8) receives a single-step minP-adjusted p-value over that hypothesis's variant family, using the same permutations. This accounts for adaptive selection.
- A variant never replaces the primary statistic. A secondary variant with a small raw p-value is reported only together with its minP-adjusted p-value.

## 2. Evaluation scheme

CV: stratified 5-fold, repeated 10 times.
- Fold assignment: `StratifiedKFold(5, shuffle=True, random_state=202611270 + r)`, r = 0..9.
- Training folds are 40/40 and test folds 10/10.
- The identical seed list is applied to every permuted label vector, so folds are re-stratified on the permuted labels.

Fitted inside training folds only:
- Training-fold counts a_j and b_j.
- Fisher p-values, selection at alpha, direction, and logOR weights.
- H4: feature standardisation, class means, Ledoit-Wolf covariance and discriminant.
- A test repertoire never contributes to the selection or weights used to score it.

Nested tuning: none.
- No hyperparameter is chosen from the data.
- The alpha grid and weighting variants are parallel pre-declared configurations, handled by minP.
- There are 0 tuning fits, so nested CV is unnecessary.

OOF score: s_i as above. Scores are pooled over the 5 test folds of a repeat to compute the AUC, and the AUC is averaged over the 10 repeats.
- A calibration-free check is also reported: the mean of per-fold AUCs (10 vs 10).

Computed label-free on all 100, and why each is acceptable:
1. **H1 universe pre-filter** (full-data incidence >= 3; 34,615 sequences).
   - Formally transductive, but provably non-binding.
   - At 40/40 a sequence can be selected only if its training incidence is >= 4 at the largest alpha (0.10), or >= 5 at alpha 0.05.
   - In the partner-removal analysis, the most unbalanced training set needs >= 3 at alpha 0.05.
   - Both conditions are asserted at runtime. The results are therefore identical to training-fold-only incidence filtering.
2. **Per-fold column restriction** (training incidence >= minimum selectable incidence). This is an exact speed shortcut.
   - Verified against the full universe: max |delta OOF score| = 1.8e-7 (float32 rounding) and identical selection frequencies.
   - The partner analysis gave identical AUCs with and without the shortcut.
3. **H3 O and E matrices.** These feed an association test, not a predictor. Labels enter only through the node permutation.
4. **Partner graph** (incidence-2 O/E > 2). It is used only to decide which training repertoires to drop in the sensitivity analysis.
5. **H4 composition features.** They are computed within each repertoire.
   - `publicness5` uses all-100 incidence: transductive and label-free, a sentinel only, and never used for a prediction claim.

## 3. Inference

Whole-pipeline label permutation:
- B = 1999 permutations, seed 202611271, drawn once and shared by P1, P2, P3, H4 and all variants.
- For P1, each permutation re-runs the complete CV pipeline: re-stratified folds, selection, weights, scores, all 10 repeats.
- P2 and H3 are recomputed on the same permuted label vectors.

p-values:
- Upper tail: p = (1 + #{T_b >= T_obs}) / (B + 1). Ties count as extreme.
- Two-sided: p = min(1, 2 min(upper, lower)).
- Monte-Carlo resolution: minimum p = 0.0005.
- MC standard error at the Holm threshold p = 0.0167 is about 0.0029.
- A Clopper-Pearson 95% MC interval is reported for each primary p-value.

Uncertainty:
- **P1**:
  - Per-repeat AUCs, with their SD and range (CV-split variability).
  - Null-centred AUC (observed minus null mean) as the effect size. CV-AUC under H0 is slightly below 0.5 (random-label null mean 0.496).
  - Stratified repertoire bootstrap of the OOF scores (2000 draws, seed 202611274), giving a percentile 95% interval. It captures test-sampling variability only and ignores training-set variability; no unbiased CV variance estimator exists (Bengio & Grandvalet 2004, background knowledge, not retrieved). It is therefore labelled as such and not used for inference.
- **P2**:
  - Excess over the null mean, and the null SD and quantiles.
  - Permutation-FDR curve at 41 thresholds from 1e-8 to 0.05: FDR_hat(t) = mean_b K_b(t) / K_obs(t).
- **P3**:
  - T, the null mean and SD, and the standardised effect (T - null mean) / null SD.
  - Decomposition into mean r for PP, NN and PN pairs, and aggregate O/E within vs between, per stratum.

## 4. Leakage and confounding risks, with handling

| Risk | Handling |
|---|---|
| Label leakage through selection/thresholds/weights | All fitted inside training folds. No tuning. The permutation re-runs the full pipeline. |
| Transductive filtering | Universe filter is provably non-binding (Section 2, items 1-2). Runtime assertion plus numerical equivalence check. |
| Pseudoreplication | Unit is the repertoire. Per-sequence p-values are inputs to repertoire-level statistics, judged only against the label-permutation null. |
| Sharing-structure / partner leakage | Direct pairwise leakage is impossible: a sequence shared only by test repertoire i and a training partner has training incidence 1, while selection needs >= 5 at alpha 0.05. The residual risk is indirect: prediction carried by label-aligned sharing clusters. Sensitivity analysis: partner strength is label-free, defined as incidence-2 O/E from the audit's degree-corrected fit. For each test repertoire, all training repertoires with O/E > 2 are removed (random-label folds: mean 13.1, range 6-19 of 80) and the selection is refitted. Control: remove the same number of random non-partner training repertoires (seed 202611275). Report AUC_partner, AUC_random, their difference, and a partner-removed permutation null (B = 99, same score as P1). |
| Generation probability / publicness (no Pgen, no V/J) | Fisher tests condition on each sequence's incidence, so generation-driven publicness alone cannot create label association. Training-incidence strata variants (4-10, 11-40, 41-80, roughly full-data 5-12, 14-50, >50) show where the predictive signal sits. `publicness5` (H4) tests a class difference in repertoire publicness. Direction-specific scores are flagged as publicness-confounded (shown under random labels). |
| Incidence-stratum reporting (2, 3-5, 6-10, 11-50, >50) | Strata 2 and 3-5 are not testable per sequence (min two-sided p >= 0.056) and are covered by H3 strata `2`, `3-5`, `2-5`. Strata 6-10, 11-50 and >50 are covered by K(0.01) stratum counts (P2 family), the training-incidence variants (P1 family), and H3 strata `6-10`, `11-50`, `>50`. |
| Technical artefacts (non-canonical, length) | Canonical-only variant of P1 (junction must start with C and end with F/W). Candidate table carries length and canonical flag; candidates are compared descriptively with incidence-matched background. H4 contains length bins and the non-canonical fraction. |
| Sharing structure as signal carrier vs confounder | No regression of structure before testing (Biology 3.3). H3 tests alignment directly. H3 strong-pair-excluded and strong-only variants, plus the candidates' holder strong-pair fraction (background 0.163), separate diffuse from partner-concentrated alignment. |
| Label-correlated HLA/ancestry/batch | Cannot be removed with the available data. It can only be characterised (H3, H4, partner sensitivity) and must be stated as an alternative explanation for any positive result. |
| CV small-sample bias | Handled by the permutation null. The null-centred effect is reported. |
| Prior exploration of all 100 repertoires | All results are labelled exploratory. No validation claim. |

## 5. Candidate-sequence reporting (secondary output)
- Selection stability:
  - Selection frequency of each sequence across the 50 training fits (5 folds x 10 repeats) at the primary alpha 0.05, per direction. Weighting does not change selection.
  - A sequence is "stable" if its frequency is >= 0.5 in one direction.
  - The total number of stable sequences is compared with its permutation null (secondary test).
- Per-sequence descriptive statistics:
  - n_pos, n_neg and incidence.
  - Full-data two-sided Fisher p, labelled descriptive and selection-biased.
  - Permutation-FDR estimate at that p.
  - Length and canonical flag.
  - Holder strong-pair fraction (versus background 0.163).
- Ranking: by selection frequency, then by p.
- Labelling: "EXPLORATORY candidate hypotheses; selection-biased; not validated".
  - No external annotation (no offline VDJdb/IEDB). Sequences are not sent to external services.
  - If neither P1 nor P2 survives Holm, the list is reported as expected to be dominated by false positives, with its FDR estimate, and must not be interpreted as signal.
- Output file: `/workspace/results/statistics/02_cycle1_primary/candidates_real_labels.tsv` (written by the real run).

## 6. What would support or weaken each hypothesis, and detectable-effect limits

| Outcome | Reading |
|---|---|
| P1 and/or P2 Holm p <= 0.05 | Support for H1 (exploratory association / within-partition prediction). Stronger if: (i) both P1 and P2 are significant; (ii) the stable-feature count exceeds its null; (iii) signal is not confined to the training-incidence 41-80 (public) stratum; (iv) the partner-removed AUC stays above its null with a small partner-minus-random difference; (v) the H4 publicness sentinel is null. |
| P1 significant, P2 not | Prediction rests on many weakly skewed features (diffuse burden). Report it as such. |
| P2 significant, P1 not | Association exists but does not transfer across CV splits at n_train = 80, e.g., very sparse features. |
| Large drop in partner-removed vs random-removed AUC | Prediction relies on partner-specific sharing. Compatible with both biology and confounding, and reported as such. |
| P3 Holm p <= 0.05, T > 0 | Label-aligned rare sharing (homophily). Diffuse if the strong-pair-excluded T persists. Possibly population/batch structure (Biology 3.3). Read the PP vs NN decomposition. |
| P3 significant with T < 0 | Heterophily, a likely design/technical artefact. Report and investigate. |
| H4 significant | A global composition/publicness shift qualifies any H1/H3 signal. |
| All primary p > 0.05 | "No evidence detected at the stated sensitivity". Never "absence of signal". Report observed effects with uncertainty against the limits below. |

Detectable-effect limits come from the label-free power simulation.
- Setup:
  - Real background, random labels.
  - M synthetic witness sequences implanted independently, present with probability p1 in the signal class and p0 in the other.
  - 20 replicates per scenario, 299 null labellings, critical value = null quantile 1 - 0.05/3 (Holm worst case).
  - MC SE of the power estimates is up to 0.11.
- Artefacts:
  - `/workspace/results/statistics/01_design/power_simulation_random_labels.json` (frozen variant list).
  - `power_simulation_random_labels_prefreeze.json` (identical RNG stream; informed the primary choice).
- The P1 random-label null has mean 0.496 and SD 0.058, so the minimal detectable mean OOF AUC at alpha/3 is about 0.62 (normal approximation).

| Scenario | M | p1 / p0 | witnesses per signal-class repertoire | P1 power (median AUC) | TPM (P2) | K(0.01) | H3 (P3) |
|---|---|---|---|---|---|---|---|
| exclusive intermediate | 10 | 0.16 / 0 | 1.6 | 0.10 (0.53) | 0.05 | 0.05 | 0.00 |
| exclusive intermediate | 30 | 0.16 / 0 | 4.8 | 0.60 (0.63) | 0.30 | 0.10 | 0.00 |
| exclusive intermediate | 100 | 0.16 / 0 | 16 | 1.00 (0.79) | 1.00 | 1.00 | 0.05 |
| enriched public | 10 | 0.5 / 0.3 | 5 | 0.05 (0.52) | 0.10 | 0.00 | 0.00 |
| enriched public | 30 | 0.5 / 0.3 | 15 | 0.00 (0.56) | 0.00 | 0.05 | 0.05 |
| enriched public | 100 | 0.5 / 0.3 | 50 | 0.35 (0.61) | 0.45 | 0.20 | 0.00 |
| rare exclusive | 300 | 0.04 / 0 | 12 | 0.05 (0.52) | 0.10 | 0.05 | 0.05 |
| rare exclusive | 1000 | 0.04 / 0 | 40 | 0.05 (0.51) | 0.05 | 0.00 | 0.10 |
| rare exclusive | 3000 | 0.04 / 0 | 120 | 0.20 (0.55) | 0.20 | 0.00 | 0.75 |
| ubiquitous shift | 30 | 0.85 / 0.65 | 25.5 | 0.25 (0.56) | 0.20 | 0.05 | 0.00 |
| ubiquitous shift | 100 | 0.85 / 0.65 | 85 | 0.80 (0.66) | 0.70 | 0.70 | 0.00 |
| bidirectional exclusive | 60 | 0.16 / 0, half each way | 4.8 per repertoire of each class | 1.00 (0.80) | 0.85 | 0.80 | 0.00 |

Summary of the limits:
- **Detectable by H1:** roughly 30-100 class-exclusive sequences at about 16% within-class prevalence (about 5-16 witnesses per signal-class repertoire, i.e., 0.02-0.06% of 25,000 sequences), or about 100 near-ubiquitous sequences with 0.85 vs 0.65 prevalence.
- **Not reliably detectable by H1:**
  - <= 10-30 such witnesses.
  - Moderately enriched public sequences (OR about 2.3) unless about 100 or more.
  - Any incidence-2 signal: power <= 0.2 even with 3,000 sequences.
- **H3:** detects only diffuse rare signals of about 3,000 class-exclusive rare sequences (about 120 per signal repertoire; about 1,750 of them land in the 2-5 stratum, about 1.2% of its 142,225 sequences). It is blind to sparse signals.
- **Optimism:** implanted witnesses are independent of one another. Heterogeneous, subgroup-restricted signals (Biology H5) would reduce power, so these limits are optimistic for such signals.

Mean power over the 12 scenarios:

| Statistic | Mean power |
|---|---|
| P1 primary | 0.37 |
| Unweighted alpha 0.05 | 0.26 |
| Weighted alpha 0.01 | 0.37 |
| TPM | 0.33 |
| K(0.01) | 0.25 |

## 7. Feasibility (measured with random labels)

Hardware and environment:
- 2 BLAS threads (OMP/OPENBLAS/MKL_NUM_THREADS = 2, set in the script). Python is otherwise single-threaded.
- WSL; Python 3.14.4, numpy 2.5.5, scipy 1.18.1, scikit-learn 1.9.1.
- Peak RSS about 458 MB.

Artefacts:
- `/workspace/results/statistics/01_design/feasibility_timing.json` (last run).
- Random-label run outputs in `/workspace/work/statistics/01_pipeline/random_label_timing_run/`.

| Unit (random labels) | Measured |
|---|---|
| Data load + incidence matrix + composition features | 4.6-6.1 s |
| H3 label-free matrices | 0.13 s |
| One full CV repeat of H1 (5 folds, all 13 variants) | 0.021-0.030 s |
| One permutation replicate (H1 x 10 repeats + H4 x 10 repeats, all variants) | mean 0.31-0.36 s (min 0.26, max 0.43; n = 30 per run, 3 runs) |
| One partner-removal permutation replicate (10 repeats x 100 refits) | 0.91-1.17 s |
| Vectorised P2 + H3 for 31 labellings | 0.10 s |
| Observed statistics incl. partner analysis with random control | 1.9-2.7 s |

Implemented execution counts for the real run:

| Item | Count |
|---|---|
| H1 fold fits | 2000 labellings x 10 x 5 = 100,000 |
| H4 LDA fits | 400,000 |
| Partner refits | 101,000 |
| P2/H3 labellings | 2,000 |
| Nested-tuning fits | 0 |

Extrapolated total:
- 12.1-14.3 min across runs: main permutations 10.4-12.1 min, partner null 1.5-1.9 min, remainder < 0.3 min.
- Worst case using the slowest replicate is about 16.6 min.
- Primary results (results.json, nulls, OOF scores, candidate table) are written as soon as the main loop ends. The partner null runs afterwards and updates the files.
- A checkpoint is saved every 100 permutations (`/workspace/work/statistics/01_pipeline/checkpoint_real.npz`, status flag "incomplete" until done).

Optimisations already applied (all exactness-checked):
- Per-fold restriction to selectable columns.
- Vectorised Ledoit-Wolf (matches sklearn to 2e-16).
- Vectorised P2/H3 across all permutations.

Fallback (must be decided BEFORE the real run, not after seeing results):
- `--n-perm 999` gives about 7 min. Minimum p = 0.001; MC SE at p = 0.0167 is 0.004.
- `--n-partner-perm 0` drops the secondary partner null.

## 8. Complete variant list (all computed on the same permutations), with the pre-declared primaries

**H1 predictive** (13 variants; minP family; alpha_sel is a one-sided training Fisher threshold):
- Primary: `a0.05_weighted_logOR_primary`.
- Alpha and weighting variants: `a0.01_weighted_logOR`, `a0.10_weighted_logOR`, `a0.05_unweighted`, `a0.005_unweighted`, `a0.01_unweighted`, `a0.10_unweighted`.
- Sensitivity/decomposition variants: `a0.05_weighted_canonical_only`, `a0.05_weighted_traininc_4-10`, `a0.05_weighted_traininc_11-40`, `a0.05_weighted_traininc_41-80`.
- Descriptive only (publicness-confounded): `a0.05_weighted_posdir_only`, `a0.05_weighted_negdir_only`.

Minimum selectable training incidence at 40/40:

| alpha | min training incidence |
|---|---|
| 0.005 | 8 |
| 0.01 | 7 |
| 0.05 | 5 |
| 0.10 | 4 |

Also reported for H1 prediction: per-fold mean AUC and its permutation p; repeat SD; bootstrap interval; mean selected-set sizes; stable-feature count vs null (secondary test).

**H1 association** (9 statistics; minP family):
- Primary: `TPM_tau0.05`.
- Counts: `K_a0.001`, `K_a0.01`, `K_a0.05`.
- K(0.01) by full-incidence stratum: `K_a0.01_inc6-10`, `K_a0.01_inc11-50`, `K_a0.01_inc51-100`.
- K(0.01) by direction: `K_a0.01_posdir`, `K_a0.01_negdir`.
- Also: the permutation-FDR curve (descriptive).

**H1 partner sensitivity** (descriptive): AUC_partner-removed, AUC_random-removed, their difference, and the partner-removed null (B = 99) with p.

**H3** (9 statistics; minP family; two-sided):
- `T_2`, `T_3-5`, `T_2-5` (primary), `T_6-10`, `T_11-50`, `T_>50`.
- `T_primary_excl_strong_pairs`, `T_primary_strong_pairs_only`.
- `LOO_partner_label_auc_primary`: each repertoire scored by its mean r to positive minus negative other repertoires; uses only other repertoires' labels.
- Also: PP/NN/PN decomposition and aggregate O/E within vs between, per stratum (descriptive).

**H4** (4 variants; minP family): `all29_primary`, `length8`, `centralAA20`, `publicness5`.

**Primary family:** {P1, P2, P3}, Holm (governing), plus joint minP (secondary).

Pre-freeze change log. All changes were made in this delegation, before any real-label computation, and were informed only by random-label runs and the label-free simulation:
1. P1 primary changed from unweighted alpha 0.05 to |logOR|-weighted alpha 0.05.
   - Simulation mean power rose from 0.26 to 0.37.
   - The cause was presence noise from selected near-ubiquitous sequences, whose Bernoulli variance is near its maximum and which dominated the unweighted score.
2. P2 primary changed from K(0.01) to TPM(0.05).
   - TPM's power was >= K's in 11 of 12 scenarios; mean 0.33 vs 0.25.
3. Added `a0.01_weighted_logOR`, `a0.10_weighted_logOR`, `TPM_tau0.05` and two simulation scenarios (ubiquitous shift, bidirectional), so the comparison is not tilted toward intermediate-incidence signals.
4. Added the H4 `publicness5` sentinel, after the random-label run showed a publicness-driven divergence of the direction-specific scores.
5. Partner-null B reduced from 199 to 99 for runtime (secondary, descriptive).

## 9. Seeds and fixed parameters

| Purpose | Value |
|---|---|
| Master (audit) | 20261127 |
| CV fold seeds | 202611270 + r, r = 0..9 |
| Label permutations (B = 1999) | 202611271 (`rng.permutation(y)` x B) |
| Simulation | 202611273 |
| Bootstrap (2000 draws) | 202611274 |
| Partner random-control removal | 202611275 |
| Random labels (timing/random runs only) | 202611279 |
| Implementation checks (random labels) | 5 (partner), 1 (Ledoit-Wolf) |

Fixed parameters:
- H3 pseudo-count 1.
- Partner/strong-pair threshold O/E > 2 (audit definition).
- Stability threshold 0.5.
- Haldane correction 0.5.
- FWER 0.05.

## 10. Execution of the frozen design (next delegation)

Command:

`"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/01_h1_h3_pipeline.py --mode run --labels real`

- Run in the foreground with a Bash timeout of 40 min.
- Outputs go to `/workspace/results/statistics/02_cycle1_primary/`: `results.json` (status field), `null_distributions.npz`, `oof_scores.npz`, `candidates_real_labels.tsv`.
- Completion criterion: status "complete" and B = 1999 non-NaN null rows.

## 11. Decisions the Reviewer should check
1. The primary score and P2 statistic were changed after a label-free simulation (Section 8 change log).
   - No outcome information was involved.
   - The simulated scenarios are researcher-chosen and the witnesses are independent of one another.
2. Pooled OOF AUC across folds assumes cross-fold score comparability. Per-fold mean AUC is reported as a check.
3. Holm over three permutation tests of the same global null.
   - P1 and P2 are about 0.9 correlated, so Holm is conservative.
   - Attribution of a rejection to H1 vs H3 is interpretive.
4. The universe pre-filter and per-fold shortcuts are claimed exact. Assertions and numerical checks exist, but are worth inspecting.
5. Partner definition:
   - Uses the incidence-2 O/E > 2 graph from all 100 repertoires (label-free).
   - Removing about 13 of 80 training repertoires also reduces power, hence the random-removal control.
   - Its null uses only 99 permutations.
6. H3 choices:
   - Pseudo-count 1 and log O/E.
   - The quasi-independence expectation is fitted on all 100 repertoires. It fits poorly at high incidence, which affects only the secondary strata.
7. The bootstrap interval ignores training variability. It is not used for inference.
8. H4 `publicness5` is transductive (label-free). It is a sentinel only.
