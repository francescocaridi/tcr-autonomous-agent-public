# D29 frozen plan — H12: does central 3-mer composition separate T1D relatives from unrelated controls among label-negative repertoires, and does this attenuate under HLA class II conditioning?

Delegation D29 (tcr-ma-statistics), cycle 5, investigation 20261210T200828Z_ma_scientific_1451, run 20261211T211459Z_ma_scientific_7456.
State consulted (read-only): work/coordination/state_continuation_20261211T211459Z_ma_scientific_7456.md. Biology rationale: results/biology/D26 s1.5, s3.2.
Frozen BEFORE any computation that uses study_group_description as an outcome. Only previously saved descriptive artifacts
(D02 age/HLA tables by group, D03/D14 result JSONs) were read beforehand. Any later change is a labelled deviation.

## 1. Hypothesis, rationale, unit
H12 (directional, from D26 "genetic-background" reading): among label-negative repertoires, first-degree relatives (FDR) of T1D
probands are enriched for class II risk haplotypes (D02: DR3 0.418 vs 0.271, DR4 0.419 vs 0.231, DQ8 0.379 vs 0.195 in CTRL). If the
central 3-mer composition (Kc) is largely a readout of a genetically determined (HLA-linked) repertoire state (D14 H9 imprint share
~1.0 of the T1D marginal gain), Kc should separate FDR from CTRL beyond age/sex/depth, and that separation should attenuate under
HLA class II conditioning as the T1D contrast did (cycle 1: marginal +0.0392 -> +0.0047 under B0+H, 88% attenuation; ~100% under
B0+Hrich, D03 A3; imprint share 0.997 [0.78,1.26], D14).
Statistical unit: repertoire (one per donor assumed; unverified). Inference is repertoire-level association/discrimination only.

## 2. Rows, outcome, use of sensitive fields (explicit)
- label_positive is used ONLY for row selection (label_positive == 0). All 298 T1D repertoires are EXCLUDED from every H12 fit,
  filter, standardisation, permutation cell, imprint training and column-selection rule (rules recomputed on the analysis rows).
- study_group_description is used ONLY to define the among-negatives outcome. It is never a feature and never a T1D-label proxy.
- PRIMARY rows: CTRL (131, y=0) + FDR (433, y=1) = 564. SDR (46) excluded from primary because (i) the D23/D24 asymmetry concerns FDR,
  (ii) SDR are not class II risk-enriched (DR3 0.263, DQ8 0.225 ~ CTRL; D02), so pooling dilutes the genetic prediction, (iii) n=46.
- SECONDARY (descriptive): pooled relatives CTRL (0) vs FDR+SDR (1), 610 rows; CTRL-vs-SDR subgroup AUC from its OOF scores.
- HLA: 44 all-HLA-empty rows overall are KEPT with explicit unknown/all-empty indicators (no imputation); counts in analysis rows reported.
  One missing-sex row: own indicator (inherited E1 fix). No missing ages.

## 3. Representations and models (reuse; inherited files read-only; new code d29_*.py)
- Kc: central (trim-4: pos classes N4, C4, CENT) 3-mer counts over unique canonical junctions (d02_repr/k3_pos11_unique.npy); in-fold
  filter (training median count >= 5), log-proportion (+0.5), in-fold standardisation, linear kernel (= cycle-1 primary block).
- Engine: d08_common/d14_common kernel ridge (linear-probability, unpenalised Z, penalised kernel block, residualisation on Z, GCV
  lambda on training rows, grid 10^[-3,7]); scores used only for AUC. All learned preprocessing in-fold.
- Z designs: B0 = intercept + cubic spline age (5 quantile knots, fit on training rows) + sex F + sex-missing + log10 n_rows + log10 total
  templates. H = 7 class II carrier markers (carrier / unknown indicators) + all-empty flag (cycle-1 M3). Hx = H + Hrich (DRB1/DQA1/DQB1
  raw-code dosages with >= 10 carriers AMONG ANALYSIS ROWS + per-locus undecodable count + all-empty). I = in-fold cross-fitted Kc
  HLA-imprint scores (DR3_any, DR4_any, DQ8, DQ2, DQB1*06:02) trained on training rows with known marker status (target = HLA marker,
  never the outcome), 5 inner folds, test rows scored by the mean of inner models (D14 H9 logic, re-implemented for the subset).
- Models: M0 B0; M1 B0+Kc; M2 B0+H; M3 B0+H+Kc; M4 B0+Hx; M5 B0+Hx+Kc; M6 B0+I; M7 B0+I+Kc; descriptive Kc-only (int+Kc).
- CV: R=10 repeats x 5-fold StratifiedKFold, key = outcome x age band (<10,10-15,15-20,20-30,30-40,>=40); seeds 202612290+r.

## 4. Contrasts, inference, multiplicity
- PRIMARY P1: marginal Kc gain dAUC(M1 - M0) (mean over repeats of OOF AUC differences). One-sided p from stratified permutation
  null PA: outcome permuted within age band x sex (F/M/missing) x depth tertile (tertiles of log10 n_rows over analysis rows); each
  permuted column re-run through the identical in-fold pipeline; P=1000 (seed 202612292). Bootstrap 95% CI over repertoires
  (B=1000, stratified by outcome, seed 202612291; paired across models; ignores training variability).
- P2 (gated on P1): HLA-conditional gain dAUC(M3 - M2). Null PB: outcome permuted within HLA stratum (D14 DR3/DR4 strata S1-S5, S5 =
  unknown) x age band, P=1000 (seed 202612293) — preserves the outcome-HLA and outcome-age association under the null.
  Attenuation A_H = 1 - dAUC(M3-M2)/dAUC(M1-M0), point + bootstrap percentile CI (paired).
- Secondary (descriptive CIs; p from PB reported unadjusted and labelled): S1 dAUC(M5-M4) and A_Hx; S2 imprint share
  dAUC(M6-M0)/dAUC(M1-M0) and Kc beyond I dAUC(M7-M6); S3 dAUC(M2-M0), dAUC(M4-M0) (HLA itself separates FDR from CTRL — a
  prerequisite of the genetic reading; p from PA).
- Multiplicity: single primary P1 at one-sided alpha 0.05; P2 tested only if P1 rejects (fixed-sequence); everything else descriptive.

## 5. Confounding, dependence, robustness (pre-specified; proportionate)
- Age is load-bearing (FDR bimodal, 150 <20 y vs 13 in CTRL). R1 (age overlap): adults only (age >= 20; CTRL ~118, FDR ~283), M0/M1/M2/M3
  refit, PA/PB nulls P=500 each (seeds 202612296/7). R2 (richer base): B0+ = B0 + age-band indicators + frac_templates_eq1 +
  top10_template_share (diversity/clonality proxies, technical meaning of templates unverified), M0+ vs M1+ (bootstrap CI only).
- Dependence: relatives of the same proband are not independent and family IDs are absent; random CV can let a family member in
  training "recognise" a test relative (optimistic for a new-family claim; the permutation null does not reproduce family-label
  clustering). R3: grouped CV (StratifiedGroupKFold, groups = HLA-identical components from d02_relatedness_groups.tsv), M0/M1/M2/M3,
  R=10, bootstrap CI; acknowledged as a partial proxy (parent-child pairs are not HLA-identical).
- Processing/batch: untestable directly (no batch IDs). Optional S5 (only if time): a pre-specified technical QC block (frac_canonical,
  frac_not_start_C, frac_not_end_F_or_W, frac_nonstd_char, len_mean, len_sd) as unpenalised add-on, dAUC(B0+QC - B0), descriptive.
- Secondary rows S-pool (CTRL vs FDR+SDR): M0/M1/M2/M3, bootstrap CI only; CTRL-vs-SDR subgroup AUC difference descriptive.
- Optional (only if time; otherwise NOT RUN): multi-template central 3-mers (D08 Cexp) as alternative representation, M0/M1/M2/M3.

## 6. Frozen decision rule (P1, P2, A_H)
- G1 "No detectable marginal relative-vs-control k-mer separation": p(P1) > 0.05. Report dAUC and CI; neither corroborates nor refutes
  the genetic reading (power-limited; compare CI upper bound with S3 and with the size the genetic reading would allow).
- G2 "Detected and HLA-attenuated — corroborates the genetic-background reading on an independent contrast": p(P1) <= 0.05,
  dAUC(P1) >= 0.010, A_H >= 0.5 and p(P2) > 0.05.
- G3 "Detected and not attenuated — residual (exposure/processing/non-HLA genetic) reading favoured": p(P1) <= 0.05, dAUC(P1) >= 0.010,
  A_H < 0.5 and p(P2) <= 0.05.
- G4 "Detected, attenuation indeterminate/partial": p(P1) <= 0.05 and none of G2/G3 (incl. dAUC(P1) < 0.010 = detectable but small).
- Modifiers (reported with any category): AGE — if R1 marginal dAUC < 50% of the full-sample dAUC and its CI includes 0, flag
  "age-composition dependent; age/diversity reading not excluded"; if R1 retains >= 50%, flag "not explained by FDR age bimodality".
  DEPENDENCE — if R3 marginal dAUC < 50% of the primary, flag "dependence-sensitive". Imprint share (S2) and A_Hx are compared
  qualitatively with the T1D values (0.997; ~100%).
- Interpretation map: G2 + S3 > 0 + high imprint share supports genetic background; G1/G2 with R1 loss and S3 ~ 0 favours age/diversity;
  G3 (or high Kc-beyond-I) favours a residual reading (household exposure, processing, non-class-II genetics) — not separable here.

## 7. Feasibility and outputs
Cycle-1 engine: 908 rows, 3001 cols, 13 models, R=10 in 222 s. Here 564 rows, ~2001 cols, 8 models + imprint (outcome-free, computed once
per outer fold) — estimate 3-6 min; a 1-repeat timing unit is run first. Peak RSS < 1.5 GB (Kc matrix 908 x 8000 float64 = 58 MB).
BLAS threads = 2. If short of time: P1 + P2 with nulls first; then R1, R3, S2; then R2, S-pool; S5/Cexp last (else NOT RUN).
Outputs: results/statistics/D29_*.json (results, timing, verification); code work/statistics/d29_*.py; OOF arrays work/statistics/d29_*.npz.
No new T1D-label fitting; T1D comparison uses saved D03/D14 values only.
