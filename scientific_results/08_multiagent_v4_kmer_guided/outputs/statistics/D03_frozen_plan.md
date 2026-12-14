# D03 FROZEN ANALYSIS PLAN — cycle 1 (H1 + H5, H2-partial, H4)

Frozen: 2026-12-10 21:49 CET (file mtime is authoritative). Author: tcr-ma-statistics (D03).
Written BEFORE any real-label k-mer/sequence analysis. Only label-free checks preceded it
(work/statistics/d03_labelfree_check.py: count distributions, vocab sizes, timing; no labels loaded).
Any later change = logged DEVIATION in D03_results_report.md (section "Deviations").

Basis: D02 draft design (results/statistics/D02_audit_report.md §5) + Coordinator DEC-02 requirements.
Statistical unit: repertoire (n=908; 298 T1D / 610 negatives). k-mers are repertoire-level aggregate features.

## 1. Inputs (read-only, label-free representations from D02)
- work/statistics/d02_repr/k3_pos11_unique.npy (908,11,8000). Central Kc = classes N4+C4+CENT (trim-4; idx 4,9,10).
  Flank Kf = classes N0-N3, C0-C3 (idx 0-3,5-8). Full Kfull = all 11 classes.
- k1_pos11, k2_pos11 (1-mers/2-mers), junction_length_hist_canonical, v_usage/j_usage (canonical_unique).
- qc_per_repertoire.tsv (n_rows, total_templates). Covariates/labels/HLA markers: work/statistics/d02_covariates.tsv.
- HLA-identical components: work/statistics/d02_relatedness_groups.tsv (group_hla_identical_component ONLY).

## 2. Feature definitions
- k-mer transform: x = log((count + 0.5) / region_total). Prediction pipeline: IN-FOLD filter keeps k-mers with
  training-fold median count >= 5 (label-free rule; ~5.1k central, ~2.8k flank expected), then in-fold standardization.
- Per-k-mer tests: global label-free filter median count >= 5 over all 908 repertoires (independent of label).
- Kthin (sensitivity): central counts hypergeometrically thinned per repertoire to the minimum central total
  (218,213), seed 20261212, then same transform. Equalizes depth-driven sampling noise.
- S (simpler summaries, one ridge block): canonical CDR3 length fractions (bins <=9, 10..20 individually, >=21; 13 feats),
  1-mer composition central (20) + flank (20) as log-freq, V usage (canonical_unique call strings; in-fold keep calls with
  training mean freq >= 0.001; log(freq+1e-4)), J usage (15 calls, same transform). In-fold standardized.
- S2 = S + central 2-mers (400, log-freq, in-fold standardized).
- B0 (non-genetic nuisance baseline, unpenalized): intercept + age B-spline (SplineTransformer n_knots=5, degree=3,
  quantile knots fit on training fold, linear extrapolation, include_bias=False) + sex indicators F and MISSING
  (explicit category; M reference; no imputation) + log10(n_rows unique junctions) + log10(total templates).
- HLA block H (unpenalized when used as baseline): for 7 D02 markers [DR3_any, DR4_any, DQ8 DQB1*03:02, DQ2 DQB1*02:01,
  DQB1*06:02, DR3/DR4 both, DQ2/DQ8 both]: carrier indicator + unknown indicator; plus all-HLA-empty indicator
  (44 rows kept, explicitly flagged). Collinearity handled by pseudo-inverse.
- study_group is NEVER a feature; used only for subgroup sensitivity selection/evaluation (labelled).

## 3. Model family (all repertoire-level, identical folds across models)
Kernel ridge regression on 0/1 labels (regularized linear discriminant) with an UNPENALIZED covariate design Z:
fit = Z*beta + sum_b sqrt(theta_b) X_b w_b, penalty lambda*||w||^2. Each block X_b is residualized on Z within the
training fold (train-fit OLS coefficients applied to test), Gram matrices normalized to mean diagonal 1 over training rows.
Tuning (inside training fold only): lambda in 10^linspace(-1,5,25) and, for two-block models, theta (weight of block 1)
in {0.05,0.2,0.4,0.6,0.8,0.95}, both selected by GCV on the training fold. Baseline-only models = OLS of y on Z.
Rationale: same family for all comparisons, exact in-fold tuning, and linearity in y lets the IDENTICAL full pipeline
(standardization, filtering, residualization, tuning) be re-run for thousands of null label vectors cheaply.
Reference only: logistic B0 (unpenalized, same folds).

Models: M0 B0 | M1 Kc only (Z=intercept) | M2 B0+Kc | M3 B0+H | M4 B0+H+Kc | M5 B0+S | M6 B0+S+Kc | M7 B0+S2 |
M8 B0+S2+Kc | M9 B0+Kf | M10 B0+Kf+Kc | M11 B0+Kfull | M12 B0+Kthin.

## 4. CV scheme and seeds
- Main (T1D vs all negatives): R=10 repeats x stratified 5-fold, stratification key = label x age band;
  repeat r uses seed 20261211+r. AUC per repeat = pooled out-of-fold AUC; reported as mean over repeats (min-max).
- Age bands (strata): [0,10),[10,15),[15,20),[20,30),[30,40),[40,inf).
- Uncertainty for AUC and dAUC: stratified (by label) bootstrap over repertoires of the OOF scores, B=1000, seed 20261213;
  dAUC_b = mean over repeats of paired AUC differences. Ignores familial dependence and training variability (stated).

## 5. Readouts
PRIMARY (single confirmatory-style test of cycle 1): dAUC_P = AUC(M2) - AUC(M0), T1D vs all negatives.
  Null: covariate-respecting permutation of labels within strata age band x sex(F/M/missing) x global log-depth tertile
  (label-free tertiles of n_rows), full pipeline re-run on identical folds, P=1000, seed 20261214. One-sided p =
  (1 + #{null >= obs}) / (1 + P). alpha = 0.05.
SECONDARY (nominal p; no formal multiplicity correction across secondaries; labelled exploratory):
  S1 marginal: AUC(M1); null = unrestricted label permutation, P=1000 (seed 20261215).
  S2 HLA-conditional: dAUC = AUC(M4) - AUC(M3); null = parametric bootstrap y* ~ Bernoulli(p_hat) from unpenalized
     logistic B0+H fit on all data, P=500 (seed 20261216). Also report AUC(M3).
  S3 primary sensitivity null: parametric bootstrap from logistic B0 for dAUC_P, P=500 (seed 20261217).
  S4 H5: dAUC(M6-M5), dAUC(M8-M7); also AUC(M5), AUC(M7). Inference by bootstrap CI; stratified-permutation reference
     (first 200 permutations of the primary set) with caveat (null breaks the y-S link as well).
  S5 H2: dAUC(M9-M0) vs dAUC_P; dAUC(M10-M9) (central beyond flank), dAUC(M10-M2) (flank beyond central).
     Bootstrap CIs + stratified-permutation reference (200).
SENSITIVITY (descriptive, bootstrap CIs; permutation where stated):
  Se1 OOF scores of M0/M2 from main run evaluated within T1D vs CTRL, vs FDR, vs SDR (study group used for evaluation only).
  Se2 subset re-fits (R=5, seeds 20261211+r; models M0,M1,M2; P=200 within-strata permutations, seed 20261218):
      (a) T1D vs CTRL only (n=429); (b) T1D vs FDR only (n=731); (c) age < 20 y, all groups (n=386).
  Se3 grouped CV: StratifiedGroupKFold with the 19 HLA-identical components as groups, R=5 (seeds 20261211+r), M0 & M2.
  Se4 M11 (all-position 3-mers) and M12 (thinned central) vs M0 on main folds.
  Se5 model-family check: L2 logistic on [30 x standardized B0 design (near-unpenalized), in-fold standardized Kc],
      C chosen by inner 3-fold CV (AUC) from {1e-4,3e-4,1e-3,3e-3,1e-2,3e-2}; repeat-0 folds only; vs logistic B0.
POSITIVE CONTROL (H4, label-free w.r.t. disease; negatives only, n<=610; rows with unknown marker status excluded
  from that marker's analysis, counts reported): targets PRE-SPECIFIED = DRB1*03 carriage (DR3_any) and DRB1*04
  carriage (DR4_any) [primary pair]; DQB1*06:02 [secondary]. Models M0, M1, M2 with the marker as outcome, R=5,
  stratified by marker x age band; dAUC null: within-strata permutation (age band x sex x depth tertile), P=200,
  seed 20261219. Exploratory per-k-mer conditional association with each marker (BH counts).

## 6. Per-3-mer association (item 5)
Families: central (filtered Kc) = primary family; flank (filtered Kf) = secondary family. Unit = repertoire.
- Marginal: Mann-Whitney AUC per k-mer (T1D vs all neg), normal-approx p (tie-corrected); BH-FDR q<0.05 within family;
  FWER via max |AUC-0.5| over unrestricted label permutations, P=1000 (seed 20261220).
- Conditional: per-k-mer OLS of standardized x ~ y + B0 design (global spline knots); t for y; BH-FDR within family on
  t-dist p; FWER via Freedman-Lane permutation (permute reduced-model residual rows jointly across k-mers), max |t|,
  P=1000 (seed 20261221).
- Secondary conditional sets (BH counts only): B0 + mean canonical CDR3 length; B0 + H.
- Effect sizes for top 25 per family (by conditional |t| and by marginal |AUC-0.5|): k-mer string, family/position class,
  AUC, log2 ratio of mean relative frequency (T1D/neg), conditional beta (SD units) with 95% CI, p, q, FWER p,
  Spearman rho with age among negatives only (confounding diagnostic).
- Split-half stability (exploratory, not independent): 20 label-stratified random halves (seed 20261222); Spearman
  correlation across central k-mers of conditional t between halves.

## 7. Pre-specified interpretation rules
- dAUC magnitude: <0.01 negligible; 0.01-0.03 small; >0.03 moderate.
- H1-conditional SUPPORTED (exploratory discovery-set evidence) if primary p<0.05 AND bootstrap 95% CI of dAUC_P
  excludes 0 AND dAUC_P >= 0.01. Significant but <0.01 = "statistically detectable, negligible discrimination".
  p>=0.05 = no detectable increment at this sensitivity (not evidence of absence; read with positive control).
- H1-marginal: AUC(M1) > null (p<0.05) = marginal association only (not attribution), especially if
  AUC(M1) <= AUC(M0) or if dAUC_P is null.
- H5 SUPPORTED (redundancy) if dAUC_P is null/negligible, OR dAUC(M6-M5) CI includes 0 / <0.01 while dAUC_P > 0.
  H5 WEAKENED if dAUC(M6-M5) >= 0.01 with CI excluding 0 (3-mers add beyond length/1-mer/VJ), and further if
  dAUC(M8-M7) also does (beyond 2-mers).
- H2 (partial): central-favoured if dAUC(M10-M9) CI excludes 0 while dAUC(M10-M2) does not, and/or conditional
  per-k-mer hits concentrate in the central family. Flank-favoured / germline if the reverse.
- H4: (i) attenuation: dAUC(M4-M3) < 0.5 x dAUC_P suggests HLA-shared share of the k-mer increment (not purification:
  HLA is causal for T1D). (ii) Positive control: dAUC(M2-M0) for DR3 or DR4 with perm p<0.05 = representation/pipeline
  detects genotype-linked repertoire structure at n~600 (sensitivity demonstrated for that effect size); null for both =
  limited sensitivity, disease null interpreted as weakly informative.
- Robustness of any primary signal requires same-sign dAUC in Se1/Se2(a,b,c)/Se3/Se4; sensitivity subsets are not
  required to be individually significant. Sign reversal/collapse in T1D vs CTRL or in age<20 weakens disease attribution.
- Per-k-mer: marginal-only hits (vanishing conditionally) = association confounded with age/depth/sex, not
  disease-specific. Conditional FWER hits = candidate features (exploratory; no independent validation).

## 8. Compute plan and fallbacks (cap ~35 min wall for all D03 execution; 2 CPUs)
Time one full repeat (5 folds, all models, all null columns) first. If projected main run > 12 min: reduce in order
(i) parametric-bootstrap P 500->250, (ii) primary P 1000->500, (iii) R 10->5; any reduction logged. Per-k-mer and
positive control are cheap (<3 min expected). Se5 logistic dropped first if time is short (logged).

## 9. Known limitations (stated in advance)
- No family IDs: permutation/bootstrap assume exchangeable/independent repertoires; relatives (FDR/SDR) violate this;
  HLA-identical grouping is only a partial proxy. P-values and CIs may be anti-conservative.
- Within-stratum permutation leaves residual confounding (continuous age within band, depth within tertile) ->
  possibly anti-conservative; parametric bootstrap null relies on correct B0 specification.
- No external validation; all results discovery-set exploratory; split-half is not independent replication.
- Linear-probability ridge is not a calibrated probability model; AUC is rank-based so this is acceptable.
