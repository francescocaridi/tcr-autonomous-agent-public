# Q1 results — is the repertoire label associated with out-of-sample-predictable junctional k-mer structure?

Author: ML/Statistics Specialist · 2026-11-16
Status: **exploratory; this subset was previously explored; no holdout or external cohort;
not independently validated.**
Artifacts: `work/statistics/` (code, features, predictions, nulls, log) and
`results/statistics/metrics.csv`.

## 1. Question and hypothesis (pre-registered in `work/statistics/analysis_plan.md`)

Q1: Is the repertoire label associated with out-of-sample-predictable structure in the
composition of **junctional** CDR3β short sub-sequences (k-mers), beyond (a) global CDR3
length / amino-acid composition (B1) and (b) depth/duplicate proxies (B2), i.e. beyond B3?

H1: a *minority* of junctional k-mers (k = 3, 4) differ between labelled groups such that a
motif set estimated on training repertoires scores held-out repertoires above chance and
above B3.

## 2. Design

- **Unit of inference: the repertoire (n = 100, 50/50).** One feature row per repertoire;
  folds and label permutations are at repertoire level; labels never propagate to sequences.
- **Features (unique sequences counted once, primary):** Hellinger (sqrt relative frequency)
  of junctional k-mers (k = 3: 7,952 observed; k = 4: 129,182 observed) and of
  anchor-spanning k-mers. Anchors are trimmed before junctional extraction (leading Cys,
  terminal F/W); the two k-mer sets are disjoint and exhaustive. Fixed, label-free transform.
- **Estimator:** fold-internal standardization → screening by standardized mean difference
  (top M ∈ {50, 200, 1000}) → L2-penalized linear least squares (dual solve; λ = c·mean(diag XXᵀ),
  c ∈ {1e-4 … 1}). Inner 5-fold CV selects (M, c) inside the outer training fold only.
  Outer: stratified 5-fold at repertoire level, 5 repeat seeds; pooled out-of-fold AUC.
- **Null:** 200 repertoire-level label permutations, **re-running the entire pipeline**
  (standardization + screening + inner-CV selection + fit + scoring) each time. MC p =
  (1+#{null ≥ obs})/201 (resolution 0.005).
- **Baselines (mandatory):** B1 length + AA composition (30 features); B2 depth/duplicate
  proxies (9); B3 = B1 + B2 (39). Incremental model F_JNC34 = B3 ∪ junctional k-mers,
  screened jointly, compared with B3 on identical folds.

## 3. Results (numbers from `results/statistics/metrics.csv`)

### 3.1 Primary

| | AUC (seed 0) | 95% CI | AUC mean ± SD over 5 splits |
|---|---|---|---|
| P_JNC34 (primary) | 0.5940 | 0.473 – 0.704 | 0.5615 ± 0.0371 |

Permutation null (N = 200): mean 0.5069, SD 0.0825, 97.5th pct 0.6518, max 0.7380;
30/200 permutations ≥ observed → **p = 0.154**, BH q = 0.289 (2-test primary family).

Score difference (positive − negative, repeat 0) = +0.031, bootstrap CI −0.016 … +0.074.

**Observation:** the point estimate is above chance, but the interval includes 0.5, the
permutation p is not small, and the null distribution's upper tail reaches 0.74. There is
**no statistically defensible evidence of a label association** at this sample size.

### 3.2 Baselines and comparators

| endpoint | AUC (seed 0) | 95% CI | ΔAUC vs B3 | 95% CI of Δ |
|---|---|---|---|---|
| B1 composition | 0.5588 | 0.446 – 0.667 | +0.028 | −0.037 … +0.088 |
| B2 depth proxies | 0.4968 | 0.379 – 0.610 | −0.004 | — |
| **B3 (B1+B2)** | 0.5324 | 0.421 – 0.646 | — (null p = 0.388) | — |
| P_JNC3 | 0.5092 | 0.391 – 0.623 | +0.066 | −0.189 … +0.144 |
| P_JNC4 | 0.5996 | 0.484 – 0.711 | +0.065 | −0.089 … +0.224 |
| P_ANC34 (anchor, V/J-like only) | 0.5620 | 0.442 – 0.676 | +0.034 | −0.141 … +0.196 |
| F_JNC34 (B3 ∪ junctional) | 0.5940 | 0.473 – 0.704 | +0.071 | −0.097 … +0.220 |
| F_DENSE (all k-mers, no screening) | 0.5748 | 0.463 – 0.683 | +0.104 | −0.123 … +0.199 |

**Incremental value over B3:** observed ΔAUC = +0.062 (seed 0; +0.071 ± 0.071 over splits),
permutation p = **0.289** (57/200 null deltas ≥ observed; null mean 0.0025, SD 0.106).
The null distribution of ΔAUC is wide (−0.20 … +0.26 at 95%), i.e. with 100 repertoires the
increment is not estimable with useful precision. **No incremental value is demonstrated.**

B2 was near-degenerate by construction of the data (unique counts 24,977–24,994; dup
fraction ≤ 0.001), so this subset cannot adjudicate H4 either way: depth proxies carry
almost no variance and B2 is at chance (0.497).

### 3.3 Secondary observations (descriptive, no own null)

- F_DENSE (all 137k junctional k-mers, unscreened) is the most stable endpoint across split
  seeds (0.5748–0.6056, mean 0.589 ± 0.012). Its CI still includes 0.5 and it has no
  permutation null, so this is a lead for a properly nulled follow-up, not a finding.
- No endpoint separates H1 from the anchor (V/J-like) axis: P_ANC34 (0.562) is not clearly
  below P_JNC34 (0.594). Consequently, even if a weak signal existed, it could not be
  attributed to peptide-contacting junctional positions rather than V/J-usage-like features.

## 4. Robustness / sensitivity (all completed)

| check | result |
|---|---|
| 5 repeated split seeds | primary 0.5615 ± 0.0371 (range 0.5092–0.5940): split-unstable |
| row-weighted features (declared sensitivity) | 0.5577 (vs 0.5615 unique) — weighting is immaterial because the data are effectively deduplicated |
| equal-unique-count subsample (5,000/repertoire) | 0.4654 (JNC3 0.4223, JNC4 0.4890) — attenuates to/below chance |
| remove 5 most influential repertoires (no refit) | primary 0.5940 → 0.6148; B3 0.5324 → 0.5465 — not driven by a few repertoires |
| positive control (200 planted columns) | AUC 1.0000 — pipeline detects real signal |
| positive control (1 planted 0.5-sd column) | AUC 0.594 — single strong feature is not recoverable among 137k competitors at n=100 |

The subsample attenuation is the most informative sensitivity: the (non-significant) signal
in the full data is not reproduced when each repertoire is cut to 5,000 unique sequences,
which is consistent with a small-effect/many-feature pattern that does not survive reduced
feature coverage — or with noise. It cannot distinguish those two explanations at n = 100.

## 5. Multiplicity

The pre-registered primary family is {P_JNC34, paired ΔAUC F_JNC34−B3}; BH over these two
gives q = 0.289 (both p ≈ 0.15–0.29). The remaining endpoints are descriptive with bootstrap
CIs. Across the 9 main endpoints, 6 point estimates exceed 0.5 by 0.01–0.10 and none has a CI
excluding 0.5, which is what one expects from sampling noise at this n. No claim is made for
any secondary endpoint, so no further multiplicity correction is required for a claim.

## 6. Limitations

1. **Underpowered / low resolution.** n = 100 repertoires, 137k candidate features, and an
   AUC CI of roughly ±0.11. Effects below ~0.65 AUC are not distinguishable from chance here.
   This null is therefore **not evidence that no sparse junctional structure exists**; it is
   evidence that no such structure is detectable with this design, depth and sample size.
2. **Depth proxies degenerate** in this subset (near-perfect deduplication), so H4 cannot be
   excluded or supported, and depth adjustment is not possible.
3. **HLA, age, sex, batch, tissue and clinical covariates are unavailable** → an unexcluded
   alternative explanation for any pattern, including the weak descriptive excesses.
4. **Anchor vs junctional attribution is not resolved** — the anchor endpoint is not
   distinguishable from the junctional one; both are far from significant.
5. Screening + ridge on Hellinger k-mer frequencies is one of many defensible representations;
   a different representation (e.g. position-resolved pairs, edit-distance kernels) could in
   principle behave differently. Not tested, to stay inside the pre-registered plan.
6. **Exploratory on a previously explored subset**; no holdout, no independent cohort, no
   donor-independence guarantee. Repertoire IDs are not guaranteed to be distinct donors.
7. Only (a) repertoire-level association and (b) within-subset out-of-sample usefulness were
   assessable; neither is established. No statement about contributing sequences, antigen
   specificity, mechanism or clinical meaning is supported.

## 7. Interpretation (for biological review)

**Observed:** with a leakage-safe, permutation-controlled pipeline whose positive control
reaches AUC 1.0, no endpoint separates labelled repertoires beyond chance; the primary AUC is
0.594 (CI 0.473–0.704, permutation p = 0.154) and it adds nothing measurable to the
length/composition/depth baseline (ΔAUC +0.062, CI −0.097…+0.220, p = 0.289).

**Not observed / not claimed:** absence of disease-associated k-mer biology; any specific
motif; any V/J-usage difference; any depth artefact.

**Recommended next step (statistics):** either (i) a pre-registered analysis on a larger or
independent repertoire set, where an AUC CI of ±0.11 could be halved, with the same pipeline
and a full permutation null over all endpoints; or (ii) if compute permits, extend the null to
the secondary endpoints and add a representation-level sensitivity (position-resolved
features, kernel on edit distance) to test whether the weak F_DENSE excess (0.589 ± 0.012,
consistently > 0.5 across 5 splits) survives a proper null. Do not build sequence-level or
mechanistic claims on the present evidence.
