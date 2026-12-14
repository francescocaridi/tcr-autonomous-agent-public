# C4 FROZEN plan: germline-matched (V x J x length) decomposition of the central-CDR3b aromatic shift

Delegation D9 (cumulative), cycle 4, Statistics. Frozen at: 2026-12-05T09:42:46Z (UTC, from `date -u`).
Status at freeze: NO real-label statistic has been computed for any cycle-4 feature. Only the label-free pass
(work/statistics/c4_pass.py) was run on 10 files for timing and verification (10/10 match the cycle-1 window counts).
This file will not be edited after real-label results. Deviations go in /workspace/results/statistics/c4_results.md.

**Status of the evidence.** This is an EXPLORATORY follow-up of a finding that was SELECTED on the same data: cycle-1 F1,
aromatic_frac_central, M2 +0.215 SD, BH q=0.007. It is NOT independent confirmation. Nothing here can raise the
evidential status of the cycle-1 association. It can only decompose it.
**Prior exposure (not blind).** I have read the cycle-1 D5 post hoc results. Linear V-gene+J+length adjustment gave
+0.018 [-0.039, +0.075], and usage explained R^2=0.90 within NEG. So I expect a usage-mediated reading. The criteria below
are fixed so that this expectation cannot shape the readout.

## 1. Hypothesis, unit, independence
- H4 (intrinsic): conditional on age/sex/depth/batch/HLA, T1D repertoires carry more F/W/Y in the central window than
  expected from their own V x J x length usage under label-free pooled cell compositions. That is, the within-cell
  deviation is > 0.
  H4' (usage-mediated): the within-cell deviation is ~0, and the shift is carried by the usage-implied expectation.
- Unit: the repertoire (n=908; 298 T1D / 610 NEG). Sequences and cells are representation steps, never units of inference.
- Independence: OLS with HC3 SEs assumes independent repertoires. Family structure (FDR/SDR relatives) cannot be
  recovered, so SEs may be anti-conservative. Sensitivity: drop the second member of each of the 3 anomalous pairs
  (first three rows of c1_relatedness_top_pairs.tsv).

## 2. Representation (label-free; c4_pass.py)
- Rows: productive-like (PL) junctions (start C, end F/W) with L >= 9. Window: 0-based junction positions [4, L-4),
  exactly the cycle-1 aromatic_frac_central window and row set. Weighting: unique junctions (incidence); each window
  residue counts once. Templates are not used and are not interpreted as abundance.
- Sufficient statistics per repertoire r and cell c: n_rc (junctions), M_rc (window residues), A^x_rc (window count of
  class x), with x in {AROM=F+W+Y, F, W, Y, ILV=I+L+V, G}.
- Cells:
  - C_VJL (PRIMARY): raw v_call string x raw j_call x L (L 9..30 exact; >=31 pooled, none seen in the 10-file test).
  - Secondary: C_VJLD (x raw d_call: TCRBD01-01 / TCRBD02-01 / unknown) and C_VJ.
  - Usage characterisation only: C_V, C_J, C_L, C_VL, C_JL.
- V-call handling (label-free and fixed in advance). Every raw v_call string is its own V context:
  - resolved genes, the 3 within-family slash pairs, and orphons;
  - family-only strings (e.g. TCRBV05) and TCRBVA/TCRBVA-01;
  - "unknown".
  Rationale:
  - The decomposition stays exact for the cycle-1 outcome, because all rows are kept.
  - Call-resolution categories, which are pipeline proxies that differ by label, are compared only with sequences of
    the same resolution, the same J and the same length.
  - Unresolved contexts are germline-anchored only partly (family, or J+L), so SENS8 removes them.
  J: raw strings. The family-only TCRBJ02 and TCRBJ02-02P are their own contexts.
- Reference compositions. No labels or study group are used.
  - R_LOO (PRIMARY): pi_c^(-r) = (sum_s A_sc - A_rc) / (sum_s M_sc - M_rc). A repertoire's expectation never uses its
    own sequences, so there is no self-shrinkage.
  - R_FULL: pooled counts of all 908 repertoires.
  - R_EQW: each repertoire is scaled to equal total weight (A_sc/M_s, M_sc/M_s) before pooling.
  - Eligibility: cell c is eligible for r if its LOO pooled junction count n_c^(-r) >= 20 (PRIMARY; sensitivity >= 1 and
    >= 500). Ineligible residues are dropped from both observed and expected for that r. The dropped mass is reported.
- Per repertoire:
  - f*_r = sum_c A_rc / sum_c M_rc (observed; equals cycle-1 f_r if nothing is dropped).
  - e_r = sum_c M_rc pi_c / sum_c M_rc (usage-expected).
  - d_r = f*_r - e_r = sum_c w_rc (p_rc - pi_c) (residue-weighted within-cell deviation).
  All three are divided by s_f = SD(cycle-1 aromatic_frac_central, ddof=1). The OLS label effects are then exactly
  additive: beta(f*) = beta(e) + beta(d), in cycle-1 SD units. Also reported: percentage points, and SD(d) units.
  For classes F/W/Y/ILV/G, the analogous d^x is scaled by the SD (ddof=1) of the cycle-1 central fraction of x.

## 3. Covariates (never study group)
- M0: none (marginal).
- M1: age RCS (knots at the 5/27.5/50/72.5/95th percentiles of the analysed rows) + sexF + sexNA + log10 rows
  + log10 templates + batch indicator. This is cycle 1, identical to the c1x_posthoc2 covsets.
- M2 (PRIMARY): M1 + HLA = 10 carriage markers + 10 "partially undetermined" flags + the all-HLA-empty indicator
  (44 repertoires). No imputation.
- M3 (sensitivity): M2 + class II allele carriage (>=20 carriers) + COVX extras:
  - template metrics;
  - V-call resolution proxies;
  - frac_D_unknown;
  - n distinct V.
  M3 is sensitivity only, because it contains plausible mediators (frac_D_unknown for E2) and pipeline proxies (E7).

## 4. Endpoints and multiplicity
- **PRIMARY (single test, two-sided alpha 0.05):** beta_d (C_VJL, R_LOO, n_c^(-r) >= 20) under M2. OLS of d/s_f on
  label + M2, HC3 SE, t-based 95% CI.
- SECONDARY (BH-FDR over these 8, at M2):
  - S-a: beta_e (usage-driven component).
  - S-b, S-c, S-d: within-cell F, Y, W.
  - S-e: within-cell ILV (E3 contrast).
  - S-f: within-cell G (E2 D/N marker).
  - S-g: within-cell aromatic with C_VJLD (D-call matched; E2).
  - S-h: within-cell aromatic with C_VJ (no length conditioning; over-adjustment check).
  M0 and M1 values are reported for all of them, without tests of record.
- EXPLORATORY (descriptive; BH reported within each family; no confirmatory weight):
  - X1, usage characterisation (R_FULL): label effects (M0, M2) of e under C_V, C_J, C_L, C_VJ, C_VL, C_JL, C_VJL, C_VJLD.
    Exact additive contributions of each V context, J and L bin to beta(e^V), beta(e^J) and beta(e^L) at M2 (top 10).
    R^2 of f on e^VJL across all 908 repertoires (label-free) and within NEG (comparable to cycle 1's 0.90).
  - X2, positional (R_FULL, L 9..30): within-cell aromatic and ILV deviation by position k from the conserved C
    (k=1..15) and from the terminal F/W (k'=1..15), each over lengths with 1 <= k <= L-2. Label effect in pp at M2.
    BH over these 60. Zone summaries: V-flank [1,4), central [4,L-4) and J-flank [L-4,L-1) within-cell aromatic (M2).
    Profiles anchored at C and at the end are two views of the same data.
  - X3, D/N relation (E2):
    - within NEG and within T1D separately, OLS of standardised d on standardised frac_D_unknown + M1;
    - beta_d at M2 + frac_D_unknown;
    - change from PRIMARY to S-g.
  - X4: share = beta_d / beta(f*) at M2. Percentile CI from a bootstrap of repertoires (anomalous pairs resampled
    together; 2000 resamples; seed 20261205; covariate design, including age knots, fixed from the full sample).

## 5. Pre-specified interpretation criteria (PRIMARY, M2)
Let B = beta(f*) at M2 in the same run (expected ~ +0.215).
- **INTRINSIC:** the beta_d 95% CI lower bound is > 0 AND beta_d >= 0.5 B.
- **PARTLY INTRINSIC:** the beta_d CI lower bound is > 0 AND beta_d < 0.5 B.
- **USAGE-MEDIATED:** the beta_d CI includes 0 AND its upper bound is < 0.5 B (this rules out a within-cell share of half
  or more) AND the beta_e CI lower bound is > 0.
- **OPPOSITE:** the beta_d CI upper bound is < 0. Then within-cell depletion: usage over-explains the shift.
- **INCONCLUSIVE:** any other result, e.g. a CI including 0 but reaching 0.5 B, or beta_e not distinguishable from 0.
- Robustness qualifier. Apply the same rule (with B recomputed in each analysis) to:
  - SENS1 (non-batch);
  - SENS7 (R_FULL, R_EQW);
  - SENS8 (gene-resolved V);
  - SENS9 (M3).
  The reading is "robust" if all of them give the primary category, otherwise "category-sensitive" (the disagreeing
  analyses are listed). Subset analyses (CTRL, FDR, age strata) are descriptive, because their power is lower.
- E2 is supported if X3 shows a positive within-label association of d with frac_D_unknown AND S-g < PRIMARY.
  E3 is supported if S-e is same-signed and q < 0.05 AND X2 shows a focal positional peak.
  These readings are descriptive.

## 6. Sensitivity analyses (PRIMARY endpoint, M2 unless stated)
- SENS1: exclude the 128 batch repertoires (n=780).
- SENS2: T1D vs CTRL (n=429). SENS3: T1D vs FDR (n=731). Study group defines the subset only. M1 and M2.
- SENS4: HLA complete case (exclude the 44 all-empty; n=864).
- SENS5: drop the second member of each anomalous pair (n=905).
- SENS6: eligibility thresholds n_c^(-r) >= 1 and >= 500.
- SENS7: references R_FULL and R_EQW.
- SENS8: gene-resolved V only. Excludes "unknown", family-only V strings, TCRBVA and J TCRBJ02; keeps slash pairs and
  orphons.
- SENS9: M3 covariates.
- SENS10: rank-inverse-normal transform of d.
- SENS11: age strata <18 and >=18 (M1 within stratum, as in cycle 1).
- Leakage: the references and cells never see labels. No CV and no prediction (not the goal). study_group_description
  is used only for subsets and display.

## 7. Feasibility, seeds, files
- Pass: 0.42-0.46 s/file measured, about 7 min for 908 files. Max RSS 228 MB plus about 400 MB of sparse store
  (about 12.6k non-empty cells per repertoire). Compressed cache about 100 MB. Analysis: about 1-3 min, peak RSS < 1.5 GB.
- Seeds: bootstrap 20261205 (the only stochastic step).
- Scripts:
  - c4_pass.py (label-free);
  - c4_analysis.py (label statistics; run only after this file exists).
- Outputs (results/statistics/):
  - c4_results.md;
  - c4_effects.tsv;
  - c4_positional.tsv;
  - c4_usage_contrib.tsv;
  - c4_repertoire_decomp.tsv (label-free per-repertoire f*, e, d);
  - c4_summary.json.
