# Amendment A1: Statistics operationalisation (R8 definitions and A1.2 reporting additions)

**Status: pre-observation; Amendment A1; not part of the original preregistration.**

Author role: tcr-ma-statistics, V3 continuation, Delegation 7. Date: 2026-11-27.

Written BEFORE any real-label computation in this run:
- `results/statistics/02_cycle1_primary/` did not exist when this file was written.
- `work/statistics/01_pipeline/checkpoint_real.npz` did not exist either.
- SHA-256 hashes and modification times of this file, the coordinator amendment, the frozen script, the frozen design and the A1 reporting script are recorded in `work/statistics/02_prerun_provenance.json` before the real run.

Basis:
- Coordinator amendment `results/coordination/amendment_A1_pre_observation_interpretation_rules.md` (A1.0, R1-R10, A1.2).
- Reviewer findings `results/coordination/06_reviewer_results_blind_design_review.md` (C1-C5, S1-S7).

Unchanged by this file:
- The frozen design, `results/statistics/01_design/design_preregistration.md`.
- The frozen script, `work/statistics/01_h1_h3_pipeline.py`.
- The primary family {P1, P2, P3}, Holm, B = 1999 and partner B = 99.

Nothing here changes a primary statistic, p-value or decision. Every quantity below is computed after the frozen run by a SEPARATE script, `work/statistics/02_amendment_A1_reporting.py`. Its outputs are labelled "Amendment A1".

---------------------------------------------------------------------------------------------

## 0. Inputs, label vector and recomputation policy

The A1 script takes one input directory, the frozen run's output directory. It reads:
- `results.json`;
- `null_distributions.npz`;
- `oof_scores.npz`;
- `candidates_<label_mode>_labels.tsv`;
- label-free data from `/workspace/data/benchmark_100/`, loaded with the frozen `load_data()`. The frozen module is imported read-only via importlib with bytecode writing disabled; its file is not modified.

Outputs go to a separate directory, given as the second argument.

**Label vector.** The A1 script does NOT read `label_positive`. It reconstructs the run's label vector y from the saved permutation matrix:
- The frozen run generated `perms[b] = rng.permutation(y)` with `rng = default_rng(202611271)`.
- Regenerating the same index stream gives `perms[b] = y[idx_b]`.
- So y is recovered from `perms[0]` and the inverse of `idx_0`.

Before anything else is computed, y is verified in three ways:
- (a) `perms[b] == y[idx_b]` for every saved b.
- (b) The 10 per-repeat primary AUCs, recomputed from the saved OOF scores and y, match `results.json` within 1e-9.
- (c) The recomputed stable-set membership and n_pos/n_neg match the frozen candidate TSV exactly.

If any check fails, the script aborts.

**Recomputed quantities.** All are deterministic, use the frozen functions and the saved permutation matrix, and are explicitly labelled "recomputed" in the outputs.

| Recomputed quantity | Why the frozen run does not save it | Fidelity check |
|---|---|---|
| Observed selection frequencies, giving the stable set and its universe column indices | Only the TSV strings are saved | Set and n_pos/n_neg/incidence must equal the TSV |
| Label-free holder strong-pair fraction, length and canonical flag for every universe sequence | Needed for the incidence-matched backgrounds | sf must equal the TSV `holder_strong_pair_frac` for the candidates (4 significant digits) |
| Null stable sets and null per-fold S+/S- sizes for the FIRST min(199, B) saved permutations, `perms[0:199]` | The frozen run saves only stable COUNTS per permutation | Recomputed (n_stable_pos, n_stable_neg) must equal `null_stab[b]` exactly |
| Partner-removed and random-removed AUCs | Reproduced only to validate the S1 re-implementation | Must equal the frozen per-repeat values within 1e-6 (exact when PYTHONHASHSEED matches) |
| Class-matched random-removal AUCs (S1) | New, descriptive | No direct check; produced by the same validated loop |

The A1 script is run with `PYTHONHASHSEED=0`. Counts and selection are integer operations and do not depend on the hash seed.

New seeds, not used anywhere in the frozen pipeline:
- 202611280: S1 class-matched removal.
- 202611281: C1 incidence-matched resampling (2,000 draws).

**Test before use.** The A1 script was tested only on the random-label outputs in `work/statistics/01_pipeline/random_label_timing_run/` (B = 30, partner B = 2). The test outputs were written under `work/statistics/02_A1_test_random_labels/`.

---------------------------------------------------------------------------------------------

## 1. R8 operational definitions

### R8(a) "Signal not confined to the public (training-incidence 41-80) stratum"

**Applicability.** The classification is made only if H1 is supported under R1, i.e. P1 or P2 has Holm p <= 0.05. Otherwise the stratum statistics are reported descriptively with the label "R8(a) not applicable".

**Statistics used.** All are pre-declared frozen variants with their within-hypothesis single-step minP-adjusted p-values from the frozen run.
- P1 family (13 variants):
  - non-public: `a0.05_weighted_traininc_4-10`, `a0.05_weighted_traininc_11-40`;
  - public: `a0.05_weighted_traininc_41-80`.
- P2 family (9 statistics):
  - non-public: `K_a0.01_inc6-10`, `K_a0.01_inc11-50`;
  - public: `K_a0.01_inc51-100`.
- Training incidence 41-80 of 80 corresponds approximately to full-data incidence > 50 of 100.

**Classification.**
- **"Not confined to the public stratum":** at least one non-public statistic has minP-adjusted p <= 0.05 within its family. The public statistic may or may not also be significant.
- **"Confined to the public stratum (as far as resolvable)":** at least one public statistic has minP-adjusted p <= 0.05, and no non-public statistic does.
- **"Not localisable":** no stratum statistic has minP-adjusted p <= 0.05. This is possible even when the primary statistic is significant, because splitting the features lowers power.

**Justification.**
- The stratum variants were pre-declared, and minP already controls the selection among each family's variants.
- Requiring significance after minP prevents a raw-p localisation claim.
- Taking the union of two families (P1 and P2) is slightly liberal. The classification is a descriptive localisation conditional on a Holm-supported H1, not a separate claim.
- Null-centred standardised effects, (observed - null mean) / null SD, are reported for all six statistics as descriptive context.

### R8(b) "Material dependence on partner-specific sharing"

**Quantities.** All come from the frozen partner analysis, plus S1.
- m0 = mean of the frozen partner-removed permutation null (B = 99). It serves as the common null reference for all three removal schemes, because they remove the same number of training repertoires.
- Null-centred effects:
  - e_P = mean_r AUC_partner,r - m0
  - e_R = mean_r AUC_random,r - m0 (frozen control)
  - e_C = mean_r AUC_classmatched,r - m0 (S1)
- Per-repeat paired differences, r = 1..10:
  - d_r = AUC_partner,r - AUC_random,r
  - dC_r = AUC_partner,r - AUC_classmatched,r
- For each, report the mean, SD, range and the number of negative repeats.
- Retention:
  - rho = e_P / e_R (defined only when e_R > 0);
  - rhoC = e_P / e_C (defined only when e_C > 0).
- Also report the frozen partner-removed p against its B = 99 null, p_partner.

**Applicability.** The classification is made only if P1 survives Holm (a Holm-supported predictive signal) and e_R > 0. Otherwise every number is reported descriptively with the label "R8(b) not applicable".

**Classification for one control (rho, d_r).**
- **"Material dependence":** rho < 0.5, AND d_r < 0 in at least 8 of 10 repeats.
- **"No material dependence":** rho >= 0.5, AND p_partner <= 0.05.
- **"Indeterminate":** everything else. Examples:
  - rho < 0.5 with an inconsistent sign across repeats;
  - rho >= 0.5 but the partner-removed AUC does not exceed its null.

**Combined R8(b) classification.**
- The rule is applied separately with the frozen random control (rho, d_r) and the S1 class-matched control (rhoC, dC_r).
- If the two agree, that class is reported.
- If they disagree, the result is **"Indeterminate (control-dependent)"**.
- The frozen-control result is always shown as well.

**Justification.**
- Partner removal (about 13 of 80 training repertoires) also costs power. The equal-size random removal absorbs that cost.
- Losing more than half of the null-centred signal relative to that control is the declared convention for "material".
- The 8-of-10 sign rule guards against a single CV-split or removal-draw artefact. Under a sign-symmetric spread, P(>= 8 of 10 negative) = 56/1024 = 0.055.
- Repeats share the same data and are not independent, so this is a consistency criterion, not a test.
- The partner analysis cannot distinguish biological from confounded sharing (Reviewer section 6). Neither classification is read as one or the other.

---------------------------------------------------------------------------------------------

## 2. A1.2 reporting additions: exact definitions

### C1. Incidence-matched, label-free backgrounds for the candidate (stable) set

**Candidate set.** Sequences with selection frequency >= 0.5 in either direction at alpha 0.05 over the 50 training fits. This is identical to the frozen TSV.

**Per-sequence label-free attributes**, computed for every universe sequence j (full-data incidence k_j >= 3):
- sf_j = (number of strong pairs among holders of j) / C(k_j, 2). A strong pair is a pair with incidence-2 O/E > 2, the frozen label-free graph. This is the same formula as the frozen TSV.
- L_j = length, also summarised in the frozen 8 length bins.
- c_j = canonical flag (starts with C, ends with F or W).

**Matched expectation.** For each candidate, E[attr | k] = the mean of the attribute over ALL universe sequences with exactly the same full-data incidence k. The matched background for the set is the mean of E[attr | k_j] over the candidates.

**Reported, for the full set, by direction (pos-/neg-enriched) and by full-incidence stratum (3-5, 6-10, 11-50, > 50):**
- the observed mean;
- the matched expectation;
- the difference;
- a matched-resampling 95% interval and two-sided p:
  - 2,000 draws, seed 202611281;
  - in each draw, every candidate is replaced by a uniformly random universe sequence with the same k (with replacement);
  - p = min(1, 2 min(1 + #{draw >= obs}, 1 + #{draw <= obs}) / 2001).
- For length, the observed versus matched bin fractions are also reported.
- The frozen all-pairs strong-pair density (about 0.163) is shown only as the non-matched reference it is.

**Null-selection reference (recomputed, descriptive).**
- For each of the first min(199, B) saved permutations, the stable set is recomputed.
- For each such set, the same "observed minus matched" excess (sf, length, canonical) is computed, along with:
  - the incidence-stratum composition;
  - the direction split.
- The observed excess is located in this null distribution: percentile and two-sided p with the +1 convention, resolution 1/200.
- Purpose: label-driven selection of label-skewed holder sets may itself favour concentrated holder sets. Incidence matching alone does not remove this.

### C2. Correct MC interval for the two-sided P3 (and every H3 variant)

From the saved `H3all` (index 0 = observed; 1..B = null):
- ge = #{null >= obs - 1e-12}
- le = #{null <= obs + 1e-12}
- c = min(ge, le)

The reported two-sided p is min(1, 2(c + 1)/(B + 1)), identical to the frozen p_two.

The MC 95% interval uses Clopper-Pearson on c of B, [lo, hi], then doubles and caps:
- [min(1, 2 lo), min(1, 2 hi)]

The frozen (incorrect) P3 interval is shown alongside, labelled as superseded for P3 only. The P1 and P2 intervals from the frozen run are correct for upper-tail p and are reused.

**R2 MC-borderline flag.**
- Raw primary p-values are ranked.
- The Holm step threshold for rank i (0-based) is 0.05/(3 - i).
- A test is flagged "MC-borderline" if its MC interval (corrected for P3) contains its threshold.
- Ties in raw p are ranked as in the frozen `holm()`, by stable argsort.

### C3. Set-level FDR of the stable set (with caps)

**Primary C3 estimate:**

FDR_stable = min(1, mean_b[null_stab_pos,b + null_stab_neg,b] / (n_stable_pos,obs + n_stable_neg,obs))

This uses all B saved permutations.

Also reported:
- the direction-specific versions (pos, neg), each capped;
- a median-based version, as a sensitivity check;
- the frozen stability p (`p_total_upper`).
- If the observed stable total is 0, the FDR is undefined and reported as such.

**Stratum-specific stable-set FDR** (descriptive; from the recomputed null stable sets of the first min(199, B) permutations):
- min(1, mean null count in the stratum / observed count in the stratum).

**Per-grid curve:**
- fdr_hat_capped(t) = min(1, fdr_hat(t)), from the saved `fdr_counts`.
- A monotone version, q(t) = min over t' >= t of fdr_hat_capped(t'), is shown for readability. It is labelled descriptive.

**Annotated candidate TSV.** The per-candidate column of the frozen TSV (`perm_fdr_hat_at_grid`) is the FDR of the set {p2 <= grid}, uncapped. It is NOT the FDR of the selected list. The A1 annotated candidate TSV:
- replaces it with the capped (and monotone) per-grid value;
- adds the set-level FDR_stable as a constant column;
- adds the matched backgrounds E[sf | k], E[canonical | k] and E[length | k].

### S2. Diagnostics so that a null H4 is not over-read

**(i) Per-stratum class differences in repertoire publicness.**
- Features: the frozen publicness5 fractions (share of a repertoire's unique sequences in full-data incidence strata 2, 3-5, 6-10, 11-50, > 50).
- Statistic per stratum: delta_s = mean(pos) - mean(neg). The standardised version, delta_s / pooled within-class SD, is also given.
- Reference: the same statistic on all B saved permutations.
- Reported: two-sided p per stratum, and single-step minP-adjusted p over the 5 strata.
- Descriptive extras, outside that family, with the same permutation reference:
  - the private fraction (incidence 1);
  - the number of unique sequences per repertoire.
- The frozen H4 publicness5 AUC and p are juxtaposed. R7 applies: a null H4 publicness5 does not exclude a publicness explanation.
- Additional descriptive item, no p-value: the pooled within-class Spearman correlation between the repeat-averaged OOF primary score and each publicness fraction.

**(ii) Direction-specific AUCs.**
- From the frozen variants `a0.05_weighted_posdir_only` and `a0.05_weighted_negdir_only` and their saved nulls.
- Reported:
  - the observed AUC;
  - upper, lower and two-sided p;
  - the difference AUC_pos - AUC_neg (two-sided p);
  - the mean (AUC_pos + AUC_neg)/2 (upper p).
- Reading aid:
  - A dense class publicness shift predicts AUC_pos and AUC_neg on opposite sides of the null, i.e. a large |difference| with a mean near the null.
  - A bidirectional sequence signal predicts both above the null.

**(iii) S+/S- asymmetry.**
- Index: A = (n+ - n-) / (n+ + n-), with A = 0 if both are 0. Reported with two-sided permutation p.
- It is applied to:
  - per-fold mean selected-set sizes at alpha 0.05 (observed from the frozen `results.json`; null from the recomputed first min(199, B) permutations);
  - stable-set sizes (null: all B saved `null_stab` rows);
  - P2 direction counts `K_a0.01_posdir` / `K_a0.01_negdir` (null: all B saved `Kall` rows).

### S1 (optional): class-matched random-removal control. Included.

**Decision.** Include it. It is cheap: one extra observed pass of the partner loop, about 1-2 s, with no permutation null. It is descriptive only.

**Definition.**
- For test repertoire i, the frozen partner set P_i (label-free) contains k1 training positives and k0 training negatives. These counts use training labels only.
- The control removes k1 random training positives not in P_i and k0 random training negatives not in P_i.
- Seed 202611280, one generator, consumed in the frozen loop order (repeat, fold, test repertoire).
- If a class pool is too small, the shortfall is recorded. This is not expected, because partner sets have at most about 20 members.
- The test repertoire's label is never used. Selection and score are identical to the frozen partner analysis.

**Validation.** In the same pass, the frozen partner-removed and frozen random-removed AUCs are reproduced (frozen random seed 202611275, identical generator consumption) and compared with `results.json`.

**Use.** It is reported as e_C, dC_r and rhoC, and it enters R8(b) only through the "control-dependent" rule in Section 1.

---------------------------------------------------------------------------------------------

## 3. What A1 does NOT do
- It does not change, re-run or supersede any frozen primary or secondary statistic.
- It does not increase B.
- It adds no new hypothesis test to the primary family. All A1 p-values are descriptive diagnostics.
- It does not read `label_positive` directly. y is reconstructed from saved outputs and verified.
- It does not access the holdout or historical runs.
- It sends nothing to external services.
