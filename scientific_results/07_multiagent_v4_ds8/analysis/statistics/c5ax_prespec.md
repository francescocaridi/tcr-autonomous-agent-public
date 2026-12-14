# C5-3 pre-specification: descriptive characterisation of the within-cell aromatic axis d

- Statistics, delegation D20 (cumulative), investigation 20261205T005502Z_ma_scientific_20929, continuation run
  20261206T014503Z_ma_scientific_35916. Cycle 5 side analysis (Coordinator decision C7/C8), NOT a new cycle.
- **Written 2026-12-06T01:56:20Z (UTC), before any C5-3 statistic was computed.** At the time of writing, no
  d x HLA, d x age-by-label or d x study-group quantity had been computed by this delegation. Inputs inspected before
  writing: file headers of c4_repertoire_decomp.tsv and metadata.csv, c4_summary.json key "s_f", c1x_common.py,
  c4_analysis_r1.py (covsets / effect), c4_results.md, c1_data_audit.md (HLA coding and missingness text only).
- Script: /workspace/work/statistics/c5ax_run.py. Output: /workspace/results/statistics/c5_axis_results.md
  (+ c5ax_results.json, log c5ax_run.log).

## 0. Role and status
- A descriptive characterisation of the repertoire axis on which d lies, with estimands different from the cycle-4
  label effect. It is **not** a re-test of the T1D aromatic association and cannot change any frozen readout.
- d has been examined at least five times (cycle-1 screen, D5 post hoc, D7 review, cycle-4 plan, cycle-4 run); this is
  at least the sixth look. All p-values are nominal and unadjusted across cycles. EXPLORATORY.

## 1. Outcome and units
- d = column d_primary of /workspace/results/statistics/c4_repertoire_decomp.tsv (VJL cells, LOO reference,
  n_c >= 20; label-free). Units: s_f = 0.004531210496358282 (SD of the cycle-1 aromatic fraction, c4_summary.json),
  i.e. outcome = d_primary / s_f, so coefficients are directly comparable with cycle-4 beta_d (M1 +0.291, M2 +0.178).
- One pre-specified outcome sensitivity: d_DS_core / s_f (fixed-weight within-cell version) for estimand A1 only.
- Statistical unit: repertoire (one per donor; 908 = 298 T1D / 610 NEG).

## 2. Covariates and HLA coding (fixed rules, existing conventions, no imputation)
- Loaded via c1x_common.load_all() (identical to cycle 4): age (years), sexF, sexNA, log10 n_rows, log10 total
  templates, batch flag (frac_nonproductive_like > 0.01; 128 repertoires).
- "Adjustment set M1-like" = RCS(age, 5 knots at the 5/27.5/50/72.5/95th percentiles **of the analysed rows**) + sexF
  + sexNA + log_nrows + log_templates + batch. M2 HLA block = D["HLA"] (21 columns: 10 markers x {carrier,
  partially-undetermined} + all-HLA-empty), identical to cycle-4 M2.
- Compact HLA coding for the substantive questions (c1x parse_hla / carriage conventions; carrier if any non-NA token
  matches; non-carrier only if both tokens are non-NA and neither matches; otherwise undetermined; unphased AND for
  combined markers; "9901" occurs only at DRB3/4/5 and is irrelevant here):
  - DQ8 = DQB1*03:02 carriage (marker DQB1_0302).
  - DQ2.5 = DQB1*02:01 carriage (marker DQB1_0201; DQA1 not required, c1x convention).
  - DR3/DR4 = DR3-DR4 heterozygosity (marker DR3_DR4 = DRB1 03xx AND DRB1 04xx carriage).
  - Protective = DQB1*06:02 carriage (marker DQB1_0602).
  DR3 or DR4 single carriage is not modelled separately (strong LD with DQ2.5 / DQ8; collinearity).
- **Missing-data rule.** Compact-coding models: complete case on the 4 compact markers (any undetermined -> excluded
  from that model; n reported). Sensitivity: missing-indicator coding (carrier indicator + undetermined indicator
  per marker), all rows used. M2-block models use the M2 block as-is (it already contains undetermined indicators).
  No HLA value is imputed or recoded. Sex missing is handled by sexNA as in cycle 4.

## 3. Estimands and models (all OLS with HC3 SEs, t-based 95% CIs, via c1x_common.ols_hc3)
### (a) HLA and d among NEGATIVES
- **A1 (primary for a).** NEG only (label_positive False), complete case on compact markers:
  d/s_f ~ M1-like + DQ8 + DQ2.5 + DR3/DR4 + DQB1*06:02. Report 4 coefficients (s_f units), individual p, Holm over 4,
  and the joint HC3 Wald test (F approximation, 4 df) of the 4 markers.
- A1-sens: (i) age RCS only (no sex/depth/batch); (ii) missing-indicator coding, all NEG; (iii) outcome d_DS_core;
  (iv) one marker at a time (+ M1-like), descriptive.
- **"T1D direction".** T1D has higher d. Risk markers enriched in T1D (DQ8, DQ2.5, DR3/DR4) are in the T1D direction if
  their NEG coefficient is > 0; DQB1*06:02 (depleted in T1D) if < 0. The enrichment direction is verified from the
  label-HLA association delta (below), not assumed.
- **A2 (attenuation accounting).** Exact omitted-variable identity in the full sample:
  beta_M1 - beta_M2 = sum_k delta_k gamma_k, where delta_k = coefficient of the label in OLS of HLA column k on
  [1, label, M1-like] (n = 908) and gamma_k = coefficient of column k in the M2 model. Columns = the 21-column M2 block.
  - A_obs = beta_M1 - beta_M2 (recomputed; expected about 0.113). The identity is verified numerically.
  - **A_NEG = sum_k delta_k gamma_NEG_k**, with gamma_NEG from d/s_f ~ M1-like (NEG knots) + M2 block, NEG only.
    Columns constant within NEG get gamma = 0 (reported). Also A_T1D (gamma from T1D only), descriptive.
  - **Ratio R = A_NEG / A_obs**, with percentile bootstrap 95% CI: 2000 resamples, stratified by label, resampling
    the cycle-1 relatedness groups (3 anomalous pairs kept together), seed 20261205 + 5300; within each resample delta,
    gamma_NEG, beta_M1, beta_M2 are all re-estimated; age knots re-derived per resample.
  - Per-marker contributions (carrier + undetermined columns of each marker summed) for both gamma versions.
  - Secondary compact version: A_obs_c = beta(M1-like) - beta(M1-like + 4 compact markers) on complete-case rows,
    and A_NEG_c = sum delta_k gamma_NEG_k over the 4 markers (point estimates + same bootstrap).
### (b) d-age slope within NEG vs within T1D
- **B1 (primary for b).** Full sample: d/s_f ~ label + age10 + label x age10 + sexF + sexNA + log_nrows +
  log_templates + batch, age10 = age / 10 (linear). Estimand: slope_NEG, slope_T1D (per 10 years) and the difference
  slope_T1D - slope_NEG (the interaction coefficient), HC3.
- B1-sens: (i) adding the M2 HLA block (main effects only); (ii) restricted to the common age support
  [max of the two groups' 5th percentiles, min of their 95th percentiles]; (iii) nonlinearity: within each label
  separately, d/s_f ~ RCS(age, label-specific knots) + other M1 covariates; joint Wald of label x RCS(age; pooled
  knots) interaction terms in the pooled model; fitted d at ages 5, 10, 15, 20, 30, 40, 50 (other covariates at their
  pooled means), reported only where inside the label's 5th-95th age percentile range.
- Descriptive: label-specific age distributions (quantiles), so slopes are read against their support.
### (c) FDR position between CTRL and T1D
- **C1 (primary for c).** Full sample, study group used DESCRIPTIVELY ONLY (never as a predictor of the label;
  group indicators are the exposure of a descriptive regression; documented here): d/s_f ~ FDR + SDR + T1D
  (CTRL reference) + M1-like. Estimands: FDR - CTRL, T1D - FDR, T1D - CTRL, and the position
  rho = (FDR - CTRL) / (T1D - CTRL) with percentile bootstrap CI (2000 resamples stratified by study group,
  relatedness groups kept together; seed 20261205 + 5301). SDR reported descriptively (n = 46).
- C1-sens: (i) + M2 HLA block (if FDR's position reflects HLA intermediacy it should move towards CTRL);
  (ii) age RCS only.
- Descriptive: carriage of each compact marker by study group (counts / complete-case percentages), confirming
  whether FDR is HLA-intermediate in this dataset.

## 4. Multiplicity
- Primary family (Holm over 4): A1 joint Wald; B1 slope difference; C1 FDR - CTRL; C1 T1D - FDR.
- A1 individual markers: Holm over 4 within (a).
- All sensitivity analyses, A2 ratios, rho, A_T1D, nonlinearity and per-marker contributions: descriptive, no test of
  record. All p-values also nominal with respect to the five or more earlier looks at d.

## 5. Interpretation rules (fixed now)
- (a) **HLA shift among NEG**: "detectable" if A1 joint Holm-adjusted p < 0.05; otherwise "not detectable" (never
  "absent"); report the minimum detectable effect at 80% power, 2.80 x SE, per marker.
  **T1D direction**: per marker by sign as in section 3 (a). **Accounting for the attenuation**: from R and its CI:
  "accounts for most" if R >= 0.5 and the CI lower bound > 0; "accounts for little" if the CI upper bound < 0.5;
  otherwise "indeterminate". A NEG/pooled discrepancy (R << 1 while the identity holds with pooled gamma) would mean
  the attenuation is carried by HLA-d associations not present among negatives (e.g. within T1D, or HLA acting as a
  proxy for disease-related variation); read with A_T1D.
- (b) **Slopes**: "similar" if the 95% CI of slope_T1D - slope_NEG lies entirely within +/- 0.5 x |slope_NEG|;
  "different" if the CI excludes 0; otherwise "indeterminate (compatible with similar and with a difference)".
- (c) **FDR intermediate**: "intermediate (supported)" if FDR - CTRL > 0 and T1D - FDR > 0 with both CIs excluding 0
  (Holm-adjusted p < 0.05 for both); "point-ordered, not resolved" if CTRL < FDR < T1D on point estimates but at least
  one CI includes 0; "not intermediate" if the point order is violated (state which way).
- In all cases non-significance is not evidence of absence. Associations with HLA or study group are not evidence of
  mechanism; HLA can be confounder, effect modifier or on the path.

## 6. Known limitations accepted in advance
- Relatedness: FDR/SDR relatives of T1D probands, no family IDs; HC3 / bootstrap assume independence except the
  3 anomalous pairs; SEs may be biased in either direction.
- HLA missingness (complete-case loses repertoires; undetermined status may correlate with batch / group).
- HLA typing is two-field and unphased; DQ2.5 / DQ8 coded from DQB1 only.
- Low power for NEG-only HLA effects (NEG n <= 610; DR3/DR4 rare among NEG), and for SDR (n = 46).
- Age ranges differ by label and group; slopes partly extrapolate where supports do not overlap.
- Light computation only (about 1 core, < 2 GB RSS): load_all + OLS + 2 x 2000 small bootstraps.
