# C1x FROZEN analysis plan: H1 (CDR3b length/composition), H2 (TRBV/TRBJ usage), H3 (covariates vs TCR), H5 layer

Delegation D3, cycle 1, Statistics. Frozen at: 2026-12-05T01:32:12Z (UTC, from `date -u`; file mtimes on this host show local time UTC+1).
Status at freeze: NO real-label outcome for any c1x representation has been computed. Only label-free feature
extraction was timed on 10 files (c1x_features_pass.py 10; 4.2 s). This file will not be edited after real-label
results are seen; deviations go in a "Deviations" section of /workspace/results/statistics/c1x_results.md.

Prior exposure disclosure (not blind): the D2 audit (my own) already reported descriptive, in-sample marginal values
for some quantities: all-row mean junction length T1D 14.64 vs NEG 14.62 (SMD +0.19, AUC 0.558); age-only AUC ~0.71;
HLA marker carriage; size/template and pipeline-proxy SMDs (frac V slash -0.24, n distinct V +0.26). The marginal
mean-length test is therefore NOT a blind test of the literature direction; covariate-adjusted, distributional,
composition, V/J, CV and subset analyses below have not been seen.

## 1. Statistical unit, data, independence
- Unit: repertoire (n=908; 298 T1D / 610 NEG). Labels are repertoire-level. Sequences are never units of inference.
- Representations are per-repertoire summaries over UNIQUE junctions (incidence weighting; primary). Template-weighted
  length only as sensitivity (templates not interpreted as abundance).
- Productive-like (PL) restriction: junction starts with C and ends with F/W. Primary H1/H2 features use PL rows only;
  this removes most of the putative processing-batch artefact (non-F/W junctions, 128 "batch" repertoires).
- Independence: OLS/logistic inference assumes independent repertoires. Family structure is unrecoverable; the three
  anomalous pairs (first three data rows of c1_relatedness_top_pairs.tsv) share a CV group. Residual familial dependence
  can make SEs anti- or conservative (T1D-FDR within-family pairs act like matching; same-label relatives inflate
  apparent precision). This is an unresolved limitation, stated with every p-value.

## 2. Representations (all label-free; computed by c1x_features_pass.py)
- T_LEN (H1): PL length distribution fractions in 11 bins (<=10, 11, ..., 19, >=20), mean and SD of PL length.
  PRIMARY H1 ENDPOINT: mean PL junction length (unique-weighted), aa units.
- Secondary H1 length endpoints: SD length; V/J-adjusted mean length = observed mean - sum_{f,j} p_{r,fj} mu_{fj}, where
  mu_{fj} = pooled (all repertoires, label-free) mean PL length within V-family f x J gene j; template-weighted mean PL
  length; all-row mean length (D2) as sensitivity.
- T_AA (H1): amino-acid composition of the CENTRAL junction region (0-based positions [4, L-4) of PL junctions with
  L>=9; drops C+3 N-terminal and 4 C-terminal mostly germline residues), 20 fractions. Physicochemical summaries
  (association only): mean Kyte-Doolittle hydrophobicity, net charge per residue (K+R-D-E), aromatic fraction (F+W+Y).
- V-call handling rule (H2): family level PRIMARY. Family = number after TCRBV; slash calls are all within-family
  (03-01/03-02, 06-02/06-03, 12-03/12-04; verified programmatically, cross-family slash raises an error) and are
  assigned to that family; family-only calls (e.g. TCRBV20) go to their family; "-or09_02" orphons pooled as "orphon";
  TCRBVA/TCRBVA-01 pooled as "VA"; "unknown" excluded from the denominator. Categories with dataset-wide mean fraction
  < 0.0005 pooled into "rare_pooled" (label-free filter). T_V = family fractions among PL rows with known V.
- T_VGENE (secondary): raw v_call strings among PL rows (unknown excluded); family-only and slash strings are kept as
  their own categories (they partly encode call resolution, a pipeline proxy); mean fraction < 0.0005 pooled.
- T_J: 13 resolved J genes among PL rows; TCRBJ02 (family-only) and TCRBJ02-02P pooled as "J_other".
- For modelling, fractions are CLR-transformed (pseudocount 0.5 count before normalising); for per-feature OLS the
  outcome is logit(fraction) (same pseudocount), mean/SD/adjusted lengths and physchem summaries on raw scale.

## 3. Covariates (never study group)
- AGE: linear + restricted cubic spline (knots at 5/27.5/50/72.5/95th percentiles; 4 df). In CV, knots from the
  training fold only.
- SEX: female indicator + missing indicator (1 FDR repertoire with empty sex; not imputed).
- DEPTH: log10 unique rows, log10 total templates; BATCH indicator = D2 frac_nonproductive_like > 0.01 (128 reps).
- HLA (primary): 10 carriage markers using the D2 coding rule (carrier if >=1 non-NA token satisfies; non-carrier if
  both tokens non-NA and neither satisfies; else undetermined): DQB1*02:01, DQB1*03:02, DQB1*06:02, DRB1*03, DRB1*04,
  DRB1*15, DQA1*03, DQA1*05, DQ2.5/DQ8 (201&302), DR3/DR4. Encoding: carrier (undetermined -> 0) + per-marker
  "partially undetermined" flag (undetermined and not all-empty) + one all-HLA-empty indicator (44 reps). No imputation.
- HLAMISS: all-HLA-empty indicator alone.
- COV (primary baseline) = AGE + SEX + DEPTH + BATCH + HLA (incl. missingness).
- COVX (extended sensitivity baseline) = COV + class II allele carriage (DRB1, DQA1, DQB1 tokens with >=20 carriers;
  label-free threshold) + template-distribution metrics (mean templates/row, frac templates==1, log10 max templates) +
  pipeline proxies (frac V family-only, frac V slash, frac V unknown, frac D unknown, n distinct V).
- Association models: M0 = label only (MARGINAL); M1 = label + AGE + SEX + DEPTH + BATCH; M2 = M1 + HLA (COV).

## 4. H1/H2 association analysis (statistical association; in-sample)
- Per feature: OLS of standardised feature (overall SD) on label + covariates (M0, M1, M2); HC3 robust SE; t-based
  two-sided p and 95% CI. Effect = T1D - NEG difference in SD units (raw-scale difference also reported).
- Multiplicity: H1 PRIMARY endpoint (mean PL length) tested alone at alpha 0.05 at each model level (separate
  estimands, not combined). BH-FDR within each family x model level:
  F1 (H1 secondary): 11 length bins + SD + V/J-adjusted mean + template-weighted mean + 20 AA + 3 physchem (37 tests).
  F2 (H2 primary): V families (after pooling) + J categories.
  F3 (H2 secondary): V gene-level categories.
  Holm-significant counts also reported. BH assumes PRDS; compositional features are negatively dependent - noted.
- Omnibus association beyond covariates: in-sample logistic regression LRT, label ~ COV vs COV + block, unpenalised
  MLE; blocks: LEN (CLR of 11 bins, drop 1 coordinate; 10 df), AA (CLR 20, drop 1; 19 df), V (CLR, drop 1),
  J (CLR, drop 1), H12 = all four. Bonferroni over these 5 blocks. Same with COVX as sensitivity. Also M0 version
  (label ~ block alone).
- Conditionality (H3c), exploratory: M2 + label x HLA_highrisk (carrier of DQB1*02:01 or 03:02; complete-case for
  this marker) and M2 + label x age<18 interactions, for all F1/F2 features plus primary; BH within each interaction family.

## 5. H3 predictive discrimination (CV)
- Shared folds: metadata row order; y = label_positive; groups = one per repertoire except the 3 anomalous pairs;
  StratifiedGroupKFold(5, shuffle=True, random_state=20261205). Saved to results/statistics/c1x_folds.tsv; compared
  with c2_folds.tsv if present.
- Classifier: L2 logistic regression (lbfgs), StandardScaler and age-spline knots fitted on the training fold; C from
  logspace(-4, 2, 7) chosen by inner StratifiedGroupKFold(5, shuffle, random_state=20261205) on the training fold
  (ROC AUC), refit on the whole training fold. No feature selection. No label-aware preprocessing outside training.
- Models: AGE, SEX, DEPTH(+BATCH), HLA, HLAMISS, COV, COVX; T_LEN, T_AA, T_V, T_J, T_VGENE, T_H12 (=LEN+AA+V+J);
  COV+T_LEN, COV+T_AA, COV+T_V, COV+T_J, COV+T_H12 (PRIMARY increment), COVX+T_H12 (sensitivity).
- Metrics: pooled out-of-fold (OOF) AUC on the shared folds (primary seed), grouped bootstrap 95% CI (2000 resamples,
  seed 20261205), per-fold mean +/- SD. Repeats: seeds 20261206-20261214 (9 extra) for COV, COVX, T_H12, COV+T_H12,
  COVX+T_H12 (all models if time allows); report mean/SD/range over 10 repeats.
- PRIMARY H3 contrast: dAUC = AUC(COV+T_H12) - AUC(COV), paired grouped bootstrap 95% CI on primary-seed OOF scores,
  plus distribution over 10 repeats. Secondary: dAUC per block.
- Calibration / leakage check: 100 label permutations (seed 20261205; folds re-derived with permuted labels by the same
  rule) of the full CV pipeline for T_H12 -> null AUC distribution and empirical p. (Reduce to 50 if timing requires;
  will be recorded.)
- Note: TCR-only AUC can arise from covariate encoding (age, HLA, depth imprint); it does not establish disease
  specificity.

## 6. H5 layer and sensitivity analyses (study group used ONLY descriptively / to define subsets)
- For every F1/F2 feature and primary endpoint: raw group means (CTRL, SDR, FDR, T1D) and M1-covariate-adjusted
  group differences vs T1D (OLS with group indicators as a descriptive display of the feature, not a label predictor).
- Subset association (M0/M1/M2, BH within family per subset): T1D vs CTRL (n=429), T1D vs FDR (n=731).
- Subset CV: COV vs COV+T_H12 refit within T1D-vs-CTRL and T1D-vs-FDR subsets using each repertoire's shared fold id.
  OOF scores of the pooled models also summarised as AUC for T1D vs each negative group (descriptive).
- Pattern rule for features significant (q<0.05) in M0 or M1 pooled: with adjusted dC = T1D-CTRL, dF = T1D-FDR (M1):
  "familial/genetic-gradient-like" if sign(dC)=sign(dF) and |dF| < 0.5|dC|; "disease-like (T1D vs all)" if same sign and
  |dF| >= 0.5|dC|; "inconsistent" if signs differ. Descriptive only; SDR (n=46) low precision.
- Sensitivity (pre-specified): S1 exclude 128 batch repertoires; S2 template-weighted length (in F1); S3 HLA complete
  case (exclude 44 all-empty) for M2; S4 age strata <18 / >=18 (M1 within stratum) for primary + F1/F2; S5 subsets
  above; S6 COVX baseline; S7 all-row mean length; S8 drop the second member of each anomalous pair (association M2;
  OOF AUC recomputed on remaining repertoires).

## 7. Decision criteria (frozen)
- H1 length (primary endpoint, M1 adjusted, SD units): SUPPORTED (literature direction) if effect < 0 with p < 0.05 and
  M2 same sign; OPPOSITE-DIRECTION finding if effect > 0 with p < 0.05; WEAKENED if 95% CI lower bound > -0.15 SD
  (rules out T1D shortening >= 0.15 SD) without being significant in the literature direction; else INCONCLUSIVE.
- H1 composition: exploratory SUPPORT if >=1 F1 composition/physchem feature has BH q < 0.05 at M2 AND same-sign point
  estimates in T1D-vs-CTRL and T1D-vs-FDR (M1); otherwise not supported/inconclusive (low power is not absence).
- H2: marginal usage association if >=1 F2 feature q < 0.05 at M0; covariate/HLA-conditional association if >=1 at M2
  and block LRT (COV vs COV+V or +J) Bonferroni p < 0.05. "HLA-explained" share: of features q<0.05 at M1, the fraction
  with q >= 0.05 at M2 and median |beta_M2|/|beta_M1|.
- H3 discrimination beyond covariates: SUPPORTED if paired bootstrap 95% CI of primary dAUC has lower bound > 0 and the
  10-repeat mean dAUC > 0; WEAKENED if upper bound < 0.02 (rules out gains >= 0.02); else INCONCLUSIVE.
  Association beyond covariates: block LRT H12 Bonferroni p < 0.05 (association, not discrimination).
- All findings are exploratory discovery on one dataset; internal CV is not independent validation.

## 8. Feasibility and seeds
- Feature pass: 0.42 s/file measured -> ~6.5-8 min for 908 files, peak RAM < 1 GB, cache ~60 MB (ext4).
- Modelling: ~18 models x 5 folds x 36 fits + repeats + 100-permutation check + subset refits; will time one model
  first and cut repeats/permutations to stay within ~25 min (any cut recorded as a deviation).
- Seeds: folds 20261205; repeats 20261206-20261214; inner CV 20261205; bootstrap and permutation 20261205.
- Scripts: c1x_features_pass.py (label-free), c1x_analysis.py (association + CV), logs alongside.
