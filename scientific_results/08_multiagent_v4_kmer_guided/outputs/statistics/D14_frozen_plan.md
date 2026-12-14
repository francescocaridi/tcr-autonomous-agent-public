# D14 FROZEN ANALYSIS PLAN — cycle 3, arms H8 (real-label, primary) and H9 (label-free w.r.t. T1D; optional real-label part)

Frozen: 2026-12-11 ~12:35 CET (11:35Z); file mtime is authoritative. Author: tcr-ma-statistics (D14). Run 20261211T105908Z_ma_scientific_1337.
Written BEFORE any D14 real-label computation. Preceding D14 steps were label-free only:
- d14_labelfree_prep.py (12:18-12:29 CET): disease label and study group deleted after loading; stratum counts over all 908,
  Hxs column construction, marker prevalences, feature counts, engine verification on SYNTHETIC outcomes (engine2 == inherited
  d08 engine, max diff 0; masked kernel == primal ridge on stratum-expanded residualized features, 7e-14), timing with synthetic
  outcomes -> results/statistics/D14_labelfree_prep.json.
Existing real-label artifacts read for context only (no new computation): D03/D08 tables, D02 marker-by-group table.
Engine: work/statistics/d14_common.py (imports E1-fixed d08_common.py unchanged; d03_common.py NOT used).
Any later change is logged as a DEVIATION in results/statistics/D14_key_results_and_deviations.json.
Statistical unit throughout: the repertoire (one donor sample). study_group never a feature/target; used only for labelled
descriptive subgroup evaluation (T1D vs CTRL/FDR/SDR; CTRL vs FDR negatives in H9).

## 0. Shared components
- Kernel ridge (linear-probability) with unpenalized covariate design Z; blocks: in-fold k-mer filter (training median >= 5),
  log((c+0.5)/total), in-fold standardization, residualization on Z with training-fit coefficients, Gram normalized on training
  rows; lambda in 10^linspace(-3,7,41), block weights from a fixed grid (2 blocks: theta in {0.05,...,0.95}; 3 blocks: 39-point
  simplex grid), both by GCV on training rows only. All null columns go through the identical pipeline (tuning re-run).
- B0 = intercept + age B-spline (5 quantile knots fit in-fold, degree 3) + sex F + sex MISSING (E1 fix) + log10 n_rows +
  log10 total templates. H = 7 coarse markers x {carrier, unknown} + all-HLA-empty. Hx = H u Hrich (D08 definition, 65 cols).
- CV: stratified 5-fold, repeat r seed 20261211+r. AUC per repeat from pooled OOF scores; mean over repeats (min-max).
  Bootstrap CI: label-stratified over repertoires, B=1000, seed 20261213 (ignores training variability and familial dependence).
- p-values one-sided (1 + #{null >= obs})/(1 + P), floor 1/(P+1) reported as "<= floor".

## H8 — HLA-background-specific (effect-modified) disease-associated central 3-mer structure (REAL LABEL; primary)
Hypothesis: T1D-associated central 3-mer structure exists that differs between HLA class II backgrounds, so that a model with a
single set of k-mer coefficients plus additive HLA terms (cycles 1-2: Kc|Hx ~ 0) dilutes or misses it.
Strata (label-blind, from D02 DRB1 markers; counts over all 908 already computed label-free): S1 DR3+DR4- (218), S2 DR3-DR4+ (231),
S3 DR3+DR4+ (98), S4 DR3-DR4- (214), S5 DR3 or DR4 status unknown (147; includes all 44 all-HLA-empty rows; kept as own stratum,
no imputation). Label counts per stratum will be reported descriptively only.
Representation: Kc = central (trim-4) 3-mers of unique canonical junctions (d02 k3_pos11_unique classes N4+C4+CENT).
Stratum-specific kernel Kcs = (in-fold residualized Kc Gram) o 1[s_i = s_j] (= Kc x stratum interaction; PSD).
Models (T1D vs all negatives, n=908, R=10, key label x age band):
 M0 B0+Hx | M1 B0+Hx+Kc (shared, additive) | M2 B0+Hx+Kcs (stratum-specific only) | M3 B0+Hx+Kc+Kcs (shared + stratum-specific,
 weight tuned) | M4 B0+Hxs | M5 B0+Hxs+Kc | M6 B0+Hxs+Kc+Kcs.
 Hx contains the stratum main effects (DR3_any, DR4_any, both, unknown indicators) and additive DRB1/DQA1/DQB1 dosages that adjust
 for the second haplotype within strata. Hxs = Hx + 15 products of S1/S2 indicators with DRB1 raw-code dosages (>=10 non-zero rows;
 label-free rule) = stratum-specific second-haplotype adjustment (guards against k-mers capturing NON-ADDITIVE genotype risk).
Metrics: 'strat' = within-stratum-pair AUC (AUC over T1D-negative pairs in the same stratum; per-stratum AUCs weighted by
 n1s*n0s; S1-S5) — the estimand of H8 because between-stratum discrimination is carried by Hx by construction; 'pooled' AUC;
 per-stratum AUCs.
PRIMARY (single pre-declared test; one-sided alpha 0.05): dAUC_H8 = strat-AUC(M3) - strat-AUC(M1) (effect modification beyond
 the additive shared k-mer model). Null: parametric bootstrap y* ~ Bernoulli(p_hat), p_hat from L2 logistic (C=1) on
 standardized B0+Hx columns fit to all data, P=1000 (seed 20261401), full pipeline re-run (floor 0.001).
Decision rule (frozen): SUPPORTED (exploratory discovery-set) if p <= 0.05 AND bootstrap 95% CI lower bound > 0 AND
 dAUC_H8 >= 0.01. p <= 0.05 with dAUC < 0.01 = statistically detectable, negligible. p > 0.05 = no HLA-background-specific
 structure detectable at this sensitivity (qualified by the positive controls below; not evidence of absence).
SECONDARY (nominal unless stated):
 S-a M2-M0 strat (stratum-specific only vs baseline), pboot Hx. S-b M1-M0 strat and pooled (shared additive; replicates cycle-1
 Kc|Hx). S-c M3-M0 strat and pooled (any k-mer structure). S-d pooled-AUC version of the primary (M3-M1).
 S-e per-stratum dAUC (M3-M1 and M2-M0) on S1-S4 with the same pboot columns; Holm across S1-S4 within each contrast (S5 descriptive).
 S-f Hxs conditioning: strat M6-M5 and M6-M4; null pboot from B0+Hxs, P=200 (seed 20261403).
 S-g reference null for the primary: within-cell label permutation, cells = HLA stratum x age band x sex, P=500 (seed 20261402)
 (not decision-governing: it breaks label-second-haplotype association and may be anti-conservative).
SENSITIVITY (descriptive, bootstrap CIs, no nulls): grouped CV (StratifiedGroupKFold on the 19 HLA-identical components, key
 label, R=5) for M0-M3; main OOF scores evaluated within T1D vs CTRL, vs FDR, vs SDR (strat metric). Label counts and baseline
 within-stratum AUCs per stratum.
POSITIVE CONTROLS (label-free w.r.t. T1D; negatives only; Z = B0+Hs (B0 + stratum indicators), NOT Hx, because Hx contains the
 target loci). Same model structure: P0 B0+Hs | P1 +Kc | P2 +Kcs | P3 +Kc+Kcs; R=5 (seeds 20261211+r), key target x age band;
 null = within-cell permutation of the target (cells stratum x age band x sex), P=200 (seed 20261404).
 PC-A  T = DQB1*06:02 carriage (within-stratum genotype contrast, same direction in all strata).
 PC-A2 T = DQ8 (DQB1*03:02) carriage (within-DR4-background contrast, DR4-DQ8 vs other DR4 haplotypes; subtler).
 PC-B  T = DQB1*06:02 carriage in S1/S2 and NON-carriage in S4 (rows S1, S2, S4 only): opposite-direction, effect-modified
       genotype signal by construction = the dilution scenario H8 targets; readout P3-P1 (the primary-analogue contrast).
 Attenuation series (PC-A and PC-B): target labels flipped at random at rate f in {0.1, 0.2, 0.3, 0.4}, 20 replicates each
 (seed 20261405), same fits; detection = dAUC > null q95 of the unflipped-target permutation null (approximate: prevalence differs).
 Readout: strat dAUC, AUC levels, detection rate vs f. Purpose: qualify an H8 null by the effect sizes the pipeline detects at
 these stratum sizes (sensitivity to large genotype effects; attenuated versions approximate weaker effects). Not a gate.
Supports H8: primary rule met; per-stratum increments survive Holm in >=1 stratum; S-f persists with Hxs; same sign in grouped CV
 and in T1D vs CTRL and vs FDR. Weakens H8: primary not detected while PC-B (interaction contrast) is detected down to moderate
 attenuation -> the null bounds effect-modified signals of that size. Inconclusive: positive only under S-g or only pooled, or
 positive but vanishing under Hxs (points to non-additive genotype risk read via the k-mer HLA imprint, not disease state).
Stated limitations: residual HLA (DP, class I, rare alleles, phase, raw codes undecoded), age x HLA, familial structure (no family
 IDs) remain alternative explanations of any positive; a disease-state signal that is a pure function of genotype remains
 unidentifiable (D11 2.4 pt 4) — H8 tests only the within-background, non-collinear part. Small strata (S3 98) limit power.

## H9 — anatomy of the HLA imprint among negatives (LABEL-FREE w.r.t. T1D; in-fold cross-validated)
Rows: negatives (label used only for this selection, as in all previous positive controls) with known target status.
Targets: class II (primary set, pre-specified in cycles 1-2) DR3_any, DR4_any, DQB1*06:02; comparators A*02:01 (raw code A '201';
 class I reference) and DPB1*04:01 (raw code '401'; class II outside DR-DQ). Decoding of raw codes UNVERIFIED.
Blocks: G = CDR3 length fractions + V usage + J usage (germline usage); S = G + central/flank 1-mers (D03 S block);
 Kf = flank 3-mers (classes N0-N3, C0-C3; m<4); Kc = central trim-4 (m>=4); Kd = deep-central (CENT, m>=5). "Germline-dominated"
 = S + Kf. Kd still contains V/J-encoded residues in short/less-trimmed junctions (no N-D-N attribution).
Models (Z = B0; R=5; key target x age band): B0 | G | S | Kf | Kc | Kd | S+Kf | S+Kf+Kd | S+Kf+Kc | S+Kc | Kf+Kd | G+Kd;
 comparators additionally B0+H (coarse class II markers; LD reference) and B0+H+Kc.
PRIMARY H9 readout (per class II target): dAUC(S+Kf+Kd vs S+Kf) = deep-central composition beyond all germline-dominated
 features; bootstrap 95% CI + repeat range; descriptive share of residual discrimination dAUC/(1-AUC(S+Kf)).
Rule: "central region retains HLA predictivity beyond germline-dominated features" if dAUC >= 0.01 with CI lower > 0 for >= 2 of
 3 class II targets; "germline-dominated" if < 0.01 or CI including 0 for >= 2 of 3. No permutation p-values for H9 increments
 (stated limitation; GCV can down-weight a useless block, prior engine nulls of block increments centred <= 0).
Secondary: Kc beyond S; Kd beyond Kf; Kd beyond G; reverse (S+Kf+Kd vs Kd); single-block AUC ladder; comparator targets.
Robustness: grouped CV (HLA-identical components, R=3) for S+Kf and S+Kf+Kd on class II targets; main OOF evaluated within
 CTRL and within FDR negatives (descriptive).
H9-opt (REAL LABEL; descriptive; leakage-free in-fold): T1D vs all negatives, R=5 outer repeats x 5-fold (seeds 20261211+r).
 Within each outer training fold an HLA-imprint score per marker (DR3_any, DR4_any, DQ8, DQ2, DQB1*06:02) = Kc-only kernel ridge
 (Z = intercept, GCV) trained on TRAINING NEGATIVES with known marker status; cross-fitted (inner 5-fold) for all training rows,
 test rows scored by the mean of the 5 inner models (no test labels/HLA used). T1D models with scores I as unpenalized columns:
 B0 | B0+I | B0+Kc | B0+I+Kc | B0+H | B0+H+I | B0+Hx | B0+Hx+I. Readouts: captured share (AUC(B0+I)-AUC(B0))/(AUC(B0+Kc)-AUC(B0));
 residual Kc beyond I; I beyond H and Hx; H beyond I. Bootstrap CIs; no nulls (decomposition, not a test).

## Compute plan (2 CPUs shared with concurrent D13: 1 BLAS thread; target <= 50 min total incl. ~11 min already used)
Timing (synthetic outcomes): H8 one repeat, 7 models, 1701 columns = 17 s; H9 one target one repeat, 12 models = 16 s.
Projected: H8 main ~3-4 min; H8 PC ~2-3 min; H8 grouped ~1 min; H9 ~8 min; H9-opt ~5 min; total ~20 min.
If the projected remainder exceeds 35 min: reduce in order (i) PC flip replicates 20->10, (ii) S-g P 500->200,
(iii) H9 R 5->3, (iv) drop H9-opt (logged). Partial outputs labelled as such.
