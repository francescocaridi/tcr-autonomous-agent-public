# D08 FROZEN ANALYSIS PLAN — cycle 2: cycle-1 corrections/cheap checks (Part A) + co-primary H6 (Part B)

Frozen: 2026-12-11 ~02:35 CET (01:35Z); file mtime is authoritative. Author: tcr-ma-statistics (D08).
Written BEFORE any D08 real-label analysis. Preceding steps were label-free only:
- d08_check_lambda_bounds.py: re-read of saved D03 hyperparameters (no new label computation) -> D08_A0_d03_lambda_bounds.json
  (lower bound 0.1 hit in T1D-vs-CTRL (20/25 folds) and positive control (25/25); upper bound 1e5 hit once in B0+H+Kc).
- d08_rawpass.py: raw pass, no labels read -> work/statistics/d08_k3c_multi.npz; verified EXACTLY equal to D02 central
  unique and template-weighted counts for all 908 repertoires (D08_rawpass_verification.json).
- d08_labelfree_feasibility.py: no labels/study groups read -> D08_labelfree_feasibility.json.
Any later change is logged as a DEVIATION in D08_key_results_and_deviations.json.
Statistical unit throughout: repertoire (n=908; 298 T1D / 610 negatives). k-mer features are repertoire-level aggregates.
study_group is never a feature; used only for labelled subgroup selection/evaluation.

## 0. Shared engine (d08_common.py; logic copied from reviewed d03_common.py, inherited file untouched)
- Kernel ridge on 0/1 outcome with unpenalized covariate design Z; per block: in-fold k-mer filter (training median count
  >= 5), log((c+0.5)/total), in-fold standardization, residualization on Z with training-fit coefficients, Gram normalized
  on training rows; lambda (and theta for two-block models, {0.05,0.2,0.4,0.6,0.8,0.95}) by GCV on training rows only.
  Many outcome columns (real + null) pushed through the identical pipeline (nulls re-run all tuning).
- A0 corrections: (i) E1 fix: sex not in {F,M} (the single "EMPTY" row) = explicit MISSING indicator (M reference);
  (ii) widened grid lambda in 10^linspace(-3,7,41) (same 0.25-decade spacing); per model the number of real-column folds
  at a grid bound is saved; (iii) engine verification on synthetic data (vs explicit primal ridge+GCV; AUC vs sklearn) and
  sklearn AUC recomputation from saved OOF are saved as artifacts (D08_A0_engine_verification.json, D08_verify.json).
- Designs: B0 = intercept + age B-spline (n_knots=5, degree 3, quantile knots fit in training fold, linear extrapolation)
  + sex F + sex MISSING + log10(n_rows) + log10(total templates). B0e = B0 + log10(n canonical junctions with templates>=2)
  (label-free size of the expanded compartment; H6 only, so that Kexp increments measure COMPOSITION, not amount).
  H (coarse, cycle-1) = 7 markers x {carrier, unknown} + all-HLA-empty flag. Hrich = cycle-1 A3 50-column class II design
  (DRB1/DQA1/DQB1 raw allele-code dosages with >=10 carriers; NA/9901 not decoded; per-locus undecodable count; all-empty).
  Hx = H union Hrich (65 columns before pinv; adds the DR3/DR4 and DQ2/DQ8 double-carrier indicators to Hrich).
- CV: R=10 x stratified 5-fold (key label x age band), seeds 20261211+r (identical to D03). AUC per repeat = pooled OOF AUC;
  reported as mean over repeats (min-max). Bootstrap: label-stratified over repertoires of repeat-averaged OOF AUC, B=1000,
  seed 20261213 (ignores training variability and familial dependence; stated).
- Strata for permutation: age band [0,10,15,20,30,40,inf) x sex (F/M/missing) x label-free global log-depth tertile.
- Parametric-bootstrap nulls: y* ~ Bernoulli(p_hat), p_hat from L2 logistic (C=1.0) on globally standardized design
  columns (B0/B0e + HLA set) fit to all data (EPV ~4 for Hx; mild penalty avoids quasi-separation). In-sample AUC reported.
- p-values: one-sided (1 + #{null >= obs}) / (1 + P); floors 1/(P+1) reported as "<= floor".

## PART A (reviewer D04 items 3-6; real-label follow-ups of reviewed cycle-1 analyses; exploratory, nominal p)
A1 split-half reproducibility of per-central-3-mer conditional disease t-profiles.
 Features: 5118 central 3-mers (global median >= 5; global standardized log-freq; label-free, identical to D03 per-k-mer).
 Conditioning sets: B0 (reference; reproduces D03 split-half), B0+H, B0+Hrich. t = OLS t for y in x ~ y + Z within each half
 (Z built inside the half). S=20 fixed half-splits stratified on the LABEL-FREE strata key (seed 20261240) so real and null
 labels share identical splits. Statistic = mean over splits of Spearman(t_half1, t_half2) (Pearson also reported).
 Null (primary, reviewer-specified): within-strata label permutations, P=1000 for H and Hrich, P=200 for B0 (seed 20261241).
 Null (sensitivity): parametric bootstrap from logistic y~Z, P=200 per set (seed 20261242).
 Also: full-data conditional t-profiles per set: max|t|, BH q<0.05 count, Spearman between sets.
 Rule: reproducible residual structure if p<0.05 (exploratory). Interpretation caveat stated in advance: with coarse H
 reproducibility is expected even under a pure-HLA explanation (M1); with Hrich, residual HLA (DP, class I, rare alleles,
 phase), age/depth nonlinearity, ancestry and familial structure remain alternative explanations to disease state.
A2 HLA mediation of the S block (length, 1-mers central+flank, V, J usage; D03 SBlock, in-fold filtered/standardized).
 Same R=10 folds. Contrasts: S|B0 = (B0+S)-(B0) [ref null: 200 within-strata perms, seed 20261251];
 S|H = (B0+H+S)-(B0+H) [pboot from B0+H, P=500, seed 20261249]; S|Hrich = (B0+Hrich+S)-(B0+Hrich) [pboot from B0+Hrich,
 P=500, seed 20261250]. Reference models on the same folds (E1-fixed corrected cycle-1 numbers): B0+Kc, B0+H+Kc,
 B0+Hrich+Kc with Kc|H and Kc|Hrich tested against the same pboot nulls (gives the null missing for cycle-1 post-hoc A3).
 Readouts: dAUC, bootstrap 95% CI, p; approximate mediated share 1 - dAUC(S|H.)/dAUC(S|B0) (different baselines -> approx).
A3 HLA carriage/missingness vs age, sex, depth, batch proxy among NEGATIVES (n=610; descriptively also by study group).
 For each of 7 coarse markers (known status only): carriage vs age (Mann-Whitney AUC, p), sex (Fisher OR, p), log10 n_rows
 (MW AUC, p), EQYV flag (Fisher); joint logistic LRT (age spline-free linear + sex + log depth). Missingness (marker
 unknown; all-HLA-empty) vs the same. BH across all A3 tests. Group-wise (T1D/CTRL/FDR/SDR) carriage/missingness rates and
 median age by carrier status (descriptive).
A4 (optional, label-free diagnostics; group distribution descriptive only) TRBJ2-7 "EQYV" cluster: flag = fraction of
 junctions not ending F/W > 0.005 (D02 definition). (i) bimodality; (ii) per flagged repertoire the fraction of TRBJ02-07
 junctions that are non-canonical (from D02 j_usage unique vs canonical_unique) — a heterozygous germline allele predicts
 clustering near a constant fraction (~0.5 absent selection) with rare homozygotes near ~1 (HWE with carrier freq 14% ->
 ~5 homozygotes); (iii) association with depth/QC metrics/age/sex (MW/Fisher); (iv) concordance within the 19
 HLA-identical components vs label-free permutation of flags (P=10000, seed 20261252). Neither germline nor batch can be
 proven (relatives may share both genotype and processing batch).

## PART B — co-primary cycle-2 hypothesis H6
Hypothesis: if non-HLA disease-state structure exists in k-mer space, it resides in the expanded (multi-template,
plausibly antigen-experienced) compartment rather than in unique-junction composition (which in cycle 1 was largely
redundant with HLA class II genotype). Templates semantics caveat: templates is a technical count, not established
biological abundance; t>=2 may also reflect sampling of naive clones or technical duplication.
Representation (primary) Kexp: central (trim-4) 3-mer counts over canonical junctions with templates >= 2, each junction
 counted ONCE (d08_k3c_multi.npz cent_t2). Justification (label-free): uses templates only as a binary threshold (robust to
 count semantics); >= 3,994 junctions and >= 17k central 3-mers in every repertoire (median 13.5k / 56k), so no repertoire is
 excluded; the DEC-03 weighted definition sum(templates-1) is dominated by a few large clones (PC1 11% of variance, rho -0.46
 with depth, +0.42 with age) and is retained as a sensitivity. Few-junction handling: all repertoires kept; pseudocount 0.5,
 in-fold median>=5 filter (~1.9k k-mers), B0e adjusts for compartment size; depth-equalized thinning as sensitivity.
Label-free confounding (already characterized): Kexp predicts age with CV R2 0.57 (Kc 0.68), log depth 0.28 (Kc 0.19);
 Kexp PCs are 75-87% explained by Kc top-20 PCs (largely shared composition). Conditioning on B0e is therefore required.
Models (identical R=10 folds; T1D vs all negatives):
 E0 B0e | E1 B0e+Kexp | E2 B0e+Hx | E3 B0e+Hx+Kexp | E4 B0e+Hx+Kc | E5 B0e+Hx+Kc+Kexp (two-block) | E6 B0e+Kc |
 E7 B0e+Kc+Kexp | E8 B0e+H | E9 B0e+H+Kexp | E10 B0e+Hrich | E11 B0e+Hrich+Kexp | E12 B0e+Hx+Kt1m | E13 B0e+Hx+Kexp_w |
 E14 B0e+Hx+Kexp_t3 | E15 B0e+Hx+Kexp_thin | E16 Kexp only (intercept) | E17 B0 (reference for B0e choice).
 Kt1m = singleton (templates==1) central counts hypergeometrically thinned per repertoire to that repertoire's own Kexp
 central total (seed 20261244): depth-matched non-expanded comparator. Kexp_thin = Kexp thinned to the minimum Kexp total
 17,192 (seed 20261243). Kexp_w = sum(templates-1) weighted central counts. Kexp_t3 = templates >= 3 (sparse; ~520 k-mers).
PRIMARY (co-primary of cycle 2; one-sided alpha 0.025, Bonferroni with H3): dAUC_H6 = AUC(E3) - AUC(E2).
 Conditioning set choice: Hx (fine allele dosages + T1D double-carrier indicators) because reviewer M1 showed coarse H leaves
 HLA information that k-mers encode (rejection under a pure-HLA explanation expected with coarse H).
 Null: parametric bootstrap from logistic y ~ B0e+Hx (C=1), P=1000 (seed 20261245), full pipeline re-run (floor 0.001).
 Reference null (reported, not decision-governing): within-strata permutation P=1000 (seed 20261248) for the same contrast.
Decision rule (frozen):
 - H6-conditional SUPPORTED (exploratory discovery-set): p <= 0.025 AND bootstrap 95% CI lower bound > 0 AND dAUC_H6 >= 0.01.
 - p <= 0.025 but dAUC_H6 < 0.01: "statistically detectable, negligible" (not support for a material HLA-independent signal).
 - p > 0.025: no HLA-independent expanded-compartment signal detectable at this sensitivity (not evidence of absence).
SECONDARY (nominal; no formal multiplicity correction; exploratory):
 B1 marginal: E1-E0, within-strata permutation P=1000 (seed 20261248), and E16 AUC.
 B2 specificity beyond unique-junction composition: E5-E4 (pboot Hx first 200 columns) and E7-E6 (strat perm first 200).
 B3 specificity vs depth-matched singletons: [E3-E2] - [E12-E2] = E3-E12 (paired bootstrap CI over repertoires).
 B4 conditioning-set sensitivity: E9-E8 (coarse H; pboot from B0e+H, P=500, seed 20261246; expected more liberal),
    E11-E10 (Hrich only; pboot from B0e+Hrich, P=500, seed 20261247).
 B5 representation sensitivity (bootstrap CI; pboot Hx first 200 columns): E13-E2, E14-E2, E15-E2; E17 vs E0.
 H6 is considered EXPANDED-SPECIFIC only if the primary is supported AND B2 (E5-E4) CI excludes 0 AND B3 CI excludes 0
 (positive). Primary positive but B2/B3 null => signal not specific to the expanded compartment.
SENSITIVITY (descriptive; R=5, seeds 20261211+r; bootstrap CIs; no nulls): refits of E0,E1,E2,E3 in T1D vs CTRL (n=429),
 T1D vs FDR (n=731), age<20 (n=386); grouped CV (StratifiedGroupKFold on 19 HLA-identical components, key=label); and
 evaluation of main-run E2/E3 OOF scores within T1D vs CTRL/FDR/SDR. Same-sign increments expected if robust; subsets need
 not be individually significant; sign reversal in T1D vs CTRL or age<20 weakens disease attribution.
LABEL-FREE (w.r.t. disease) POSITIVE CONTROL: among negatives, DR3_any / DR4_any / DQB1*06:02 carriage predicted by
 Kexp-only and Kt1m-only (R=5, bootstrap CI). Purpose: whether the expanded compartment also carries the HLA imprint
 (informs interpretation; not a gate).
What supports / weakens H6: supported -> primary rule met, ideally expanded-specific (B2,B3) and same-sign across subsets,
 thinning and conditioning sets. Weakened -> primary not detected; or detected only with coarse H; or not exceeding
 depth-matched singletons; or collapsing in T1D vs CTRL / age<20 / thinned representation.
Interpretation limits (stated in advance): association/prediction only, no mechanism or antigen specificity; HLA-restricted
 disease-pathway structure is not separable from genetic background; no family IDs (p-values/CIs possibly anti-conservative;
 relatives across labels likely bias against discrimination); Hx is a partial genotype (no DP/class I in conditioning, raw
 codes undecoded); discovery set only, no independent validation.

## Compute plan (2 cores shared with concurrent D09: single BLAS thread; target <= ~40 min total)
Timing of one H6 repeat (all models, all columns) before the full run; if projected H6 > 15 min: reduce in order
 (i) P for B4 500->200, (ii) reference strat-perm P 1000->500, (iii) R 10->5 (primary P=1000 kept). Part A2 similar (P 500->200).
A4 and the positive control are dropped first if time is short (logged). Partial outputs labelled as such.
