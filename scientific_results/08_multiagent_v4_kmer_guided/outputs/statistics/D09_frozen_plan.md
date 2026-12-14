# D09 FROZEN ANALYSIS PLAN — cycle 2, co-primary H3 (sparse 4-mer motif-carrier burden)

Frozen: 2026-12-11 (file mtime is authoritative; written before ANY real-label H3 computation).
Author: tcr-ma-statistics (D09). Investigation 20261210T200828Z_ma_scientific_1451, run 20261211T011500Z_ma_scientific_5306.
Preceding work was LABEL-FREE only: work/statistics/d09_labelfree_feasibility.py (-> results/statistics/D09_labelfree_feasibility.json:
witness-rate distribution, totals, kernel timing with synthetic Gaussian columns) and d09_run_main.py MODE=timing (synthetic random
labels, 1 fold, verification asserts; -> results/statistics/D09_timing_main.json). No real label entered any H3 computation before this file.
Code: work/statistics/d09_common.py (engine), d09_run_main.py (main), d09_sens.py (sensitivity; real-only + small nulls).
Any later change = logged DEVIATION in the hand-back.

## 1. Hypothesis and rationale
H3 (resolution hypothesis): disease-associated structure, if present, resides in a sparse subset of TRB junctions carrying
particular longer contiguous motifs (central 4-mers with low witness rate across repertoires), detectable as a repertoire-level
motif-carrier BURDEN (fraction of a repertoire's central 4-mer positions occupied by selected motifs) rather than as a shift of
mean composition (cycle 1: dense central 3-mer composition adds 0.0047 over B0+coarse HLA, ~-0.001 over B0+Hrich).
H3 further predicts the burden is less collinear with HLA class II than dense composition.
Statistical unit: repertoire (n=908; 298 T1D / 610 negatives). Labels are repertoire-level; motifs are repertoire-level aggregates.

## 2. Representation (label-free)
- d02_repr/k4_pos2_unique.npy class 1 = central 4-mers (fully inside junction[4:L-4]) of canonical unique junctions.
  Count of 4-mer j in repertoire i = c_ij (occurrences; label-free check: in the sparse band the mean count given presence is ~1.09,
  so occurrences ~ carrier junctions; double-counting of a junction carrying >=2 selected motifs is accepted and stated).
- T_i = total central 4-mer occurrences (168k-656k; Spearman 0.995 with n_rows).
- Per-motif feature x_ij = log((c_ij + 0.5) / T_i).
- SPARSITY criterion (label-free, IN-FOLD): training-fold witness rate w_j = fraction of training repertoires with c_ij > 0,
  candidates = {j : 0.02 <= w_j <= 0.5} (~79k of 160k; ~4.5% of central occurrences). Lower bound: motif carried by >= ~15
  training repertoires (minimum support for repertoire-level selection); upper bound: absent in >= half of repertoires
  ("low witness"). Implemented over a global label-free superset w_glob in [0.015, 0.6] (mathematically contains every
  in-fold band since training = 80% of rows).
- Burden for a selected set E: b_i(E) = log((sum_{j in E} c_ij + 0.5) / T_i), computed for all repertoires from motifs selected
  on training rows only.

## 3. Conditioning sets (designs Z; unpenalised; spline knots fit on training rows)
- B0 = intercept + age B-spline (5 quantile knots, degree 3, linear extrapolation) + sex F and sex MISSING indicators
  (E1 FIX: any value not in {F,M}, incl. "EMPTY", is its own MISSING category; M reference) + log10 n_rows + log10 total templates.
- H (coarse, cycle 1) = 7 D02 class II markers x (carrier, unknown) indicators + all-HLA-empty flag.
- Hrich (cycle-1 post-hoc A3 definition, now pre-specified) = 50 columns: allele-code dosages at DRB1/DQA1/DQB1 for codes with
  >=10 carriers in the cohort (label-free rule), NA/9901/empty not decoded, per-locus undecodable count, all-empty flag.
- PRIMARY conditioning set HX = B0 + H + Hrich (union; pseudo-inverse handles collinearity). Justification: reviewer M1 (coarse H
  leaves HLA information that k-mers encode -> rejection with H expected even under a pure-HLA explanation); Hrich adds
  allele-level class II; H adds DR3/DR4 and DQ2/DQ8 trans-heterozygosity (the dominant T1D risk interaction) and unknown flags.
  NOT included: class I, DPA1/DPB1, phase/haplotypes, allele x allele interactions beyond the two markers (overfitting with
  n_train ~726; stated limitation: residual HLA information can remain).
- Secondary: B0 (marginal) ; Sensitivity: B0+H (coarse; continuity with cycle-1 S2; interpreted under the M1 caveat).

## 4. In-fold selection, scoring and evaluation (identical for real and every null column)
For each repeat r (R=10, StratifiedKFold(5) on label x age band, seed 20261211+r — same folds as cycle 1) and fold:
 1. Training-fold witness band -> candidate set.
 2. For pipeline Z in {B0, B0H, B0HX}: residualise candidate features on Z (training rows), score_j = partial correlation
    (up to a per-column constant) of x_j with y given Z on TRAINING rows only.
 3. Select top-m positive scores (T1D-enriched given Z) and top-m negative scores (T1D-depleted), m in {25, 100, 400} (nested).
 4. Burdens b_enr, b_dep (section 2) for all rows.
 5. OLS linear-probability model fit on training rows: base y ~ Z ; full y ~ Z + b_enr + b_dep (also enr-only, dep-only at m=100).
    Predict held-out rows. AUC = pooled out-of-fold AUC per repeat; reported as mean over repeats (min-max).
Evaluation labels are never used for selection, scaling, band definition or model fitting.

## 5. Readouts and nulls
PRIMARY (co-primary of cycle 2; one-sided alpha 0.025, Bonferroni across H3/H6):
  dAUC_HX = AUC(B0+HX + b_enr + b_dep; m=100) - AUC(B0+HX), mean over R=10.
  Null: parametric bootstrap y* ~ Bernoulli(p_hat(Z)) with p_hat from L2-logistic on standardised B0+HX columns
  (C chosen by 5-fold CV log-loss from {0.01..10}, split seed 20261294), P=600 (seed 20261292). EVERY null replicate re-runs
  band, selection, burden and OLS on identical folds (null includes adaptive selection). p = (1 + #{null >= obs}) / (1 + P);
  floor 1/601. Reject iff p <= 0.025.
SECONDARY (nominal p, exploratory; no further multiplicity adjustment):
  S1 marginal: dAUC_B0 (m=100) with within-strata permutation null (strata age band x sex(F/M/MISSING) x global log-depth
     tertile), P=400, seed 20261290, full pipeline re-run.
  S2 coarse HLA: dAUC_H (m=100), parametric bootstrap from L2-logistic B0+H, P=200, seed 20261291.
  S3 m-grid (m=25, 400) and direction (enriched-only, depleted-only at m=100) in each pipeline, same null columns.
SENSITIVITY / DIAGNOSTICS (pre-specified; mostly descriptive):
  D1 Stability: mean pairwise overlap fraction of the 50 selected m=100 sets (5 folds x 10 repeats) per direction; real vs the
     same statistic in each pipeline's null columns (training sets overlap, so chance overlap is non-zero).
  D2 HLA predictivity (D05 "weakens" criterion): OOF burden component s = g_enr*b_enr + g_dep*b_dep (test rows, raw burdens)
     AUC for DR3_any, DR4_any, DQ8, DQ2, DQB1*06:02 among negatives (unknown status excluded), vs the burden component's
     AUC for the T1D label, and vs the null-column distribution of |AUC-0.5|.
  D3 Subgroup evaluation of OOF scores (study group used for evaluation only): T1D vs CTRL / FDR / SDR.
  D4 Depth: Spearman of OOF burden component with n_rows (all; negatives); age among negatives.
     Thinning: binomial thinning of every central 4-mer count to p_i = min_i T_i / T_i (seed 20261293), witness/superset
     recomputed on thinned data; B0 and B0HX pipelines, R=5 (first 5 main fold sets), real + 100 null columns each
     (first 100 of the main null seeds).
  D5 Familial proxy: StratifiedGroupKFold with the 19 HLA-identical components as groups, R=5 (seeds 20261211+r), B0 and
     B0HX, real + 100 null columns each.
  D6 Beyond dense composition: kernel ridge (cycle-1 Kc block: central 3-mers, in-fold median>=5 filter and standardisation,
     GCV lambda over 10^[-2,6]) with unpenalised Z vs Z + (b_enr, b_dep) from the same fold's real-label selection;
     Z in {B0, B0+HX}; R=10 main folds; real only, bootstrap CI (descriptive; no null — cost).
  D7 Sparse vs common contrast: identical pipeline with candidate band w in (0.5, 1.0] (common 4-mers; global superset >= 0.4),
     B0 and B0HX, R=10, real + 100 null columns each. H3 predicts sparse >= common conditional increment.
  D8 Positive control of the burden pipeline (negatives only; disease-label-free): target DR3_any and DR4_any carriage,
     Z = B0, m=100, R=3, real only, bootstrap CI. Shows whether sparse-motif burden can capture large genotype-linked structure.
  Motif lists: selection frequency of real-label motifs (B0 and B0HX) + descriptive witness/rate/HLA associations: EXPLORATORY
  (adaptively selected on the full discovery set, not validated, not disease motifs).
Uncertainty: stratified bootstrap of OOF scores (B=1000, seed 20261213), mean over repeats; ignores training variability and
familial dependence (stated).

## 6. Decision rule (pre-specified)
- dAUC materiality: <0.01 negligible; 0.01-0.03 small; >0.03 moderate (as cycle 1).
- H3-conditional SUPPORTED (exploratory discovery-set evidence) iff primary p <= 0.025 AND dAUC_HX >= 0.01 AND bootstrap CI
  lower bound > 0, with robustness = same positive sign in T1D-vs-CTRL and T1D-vs-FDR evaluation (D3), grouped CV (D5) and
  thinning (D4) (individual significance not required).
- p <= 0.025 but dAUC_HX < 0.01: "statistically detectable, negligible" (compare cycle-1 0.0047 coarse / -0.001 Hrich).
- p > 0.025: no HLA-conditional burden increment detectable at this sensitivity (NOT evidence of absence; read with D8).
- WEAKENING flags for H3 (reported regardless of primary outcome): stability not above null (p_stab > 0.05); thinned increment
  < half of unthinned with CI including 0; burden component predicts any class II marker among negatives with |AUC-0.5| >=
  |label AUC-0.5| of the same component (D05 criterion), or clearly above the null distribution in the B0HX pipeline (residual HLA);
  increment not exceeding the common-band contrast (D7), i.e. no specificity of sparse motifs.
- Marginal S1 significant while primary not: marginal association (incl. HLA-linked), not HLA-independent structure.
- Coarse-H S2 rejection alone is NOT evidence of HLA-independent structure (M1).

## 7. Compute plan and fallbacks
2 CPUs shared with a concurrent Statistics run -> 1 BLAS thread. Timing (synthetic labels): 8.0 s per fold for 1001 columns
(3 pipelines), peak RSS ~2.1 GB. Main run: 1 + 400 + 200 + 600 = 1201 columns x 50 folds, projected ~9-12 min.
Fallback if the main run is projected > 25 min: R 10 -> 5 (logged), P unchanged. Sensitivity (~5-10 min): if short of time drop
in order D7 nulls, D8, D5 nulls (logged). Hard total cap ~45 min.

## 8. Known limitations (stated in advance)
- No family IDs; FDR/SDR relatives; permutation/bootstrap assume exchangeability; grouped CV is a partial proxy only.
- Parametric-bootstrap null assumes an additive logistic model for y | B0+HX; misspecification (HLA interactions, class I,
  DP, ancestry/TRBV germline variation correlated with HLA) can make HLA-encoding motifs look "beyond HX" -> rejection does
  not by itself establish HLA-independence; D2 diagnoses residual HLA.
- Occurrence-based burden (not exact per-junction union); central region includes some V/J-encoded residues (no N-D-N claim).
- templates not used (not established abundance). Linear-probability OLS is not calibrated; AUC is rank-based.
- Discovery-set only; repeated analyses are not independent validation; motif lists are hypothesis-generating.
