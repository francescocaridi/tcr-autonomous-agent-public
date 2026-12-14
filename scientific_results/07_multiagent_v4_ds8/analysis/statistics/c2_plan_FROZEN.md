# C2 FROZEN analysis plan: H4 public/convergent TCRb clonotype incidence (V4 DS8, delegation D4, cycle 2)

FROZEN AT: 2026-12-05T01:32:44Z (UTC). Written before any real-label outcome statistic was computed.
No label-outcome analysis of sequences has been run by this delegation at freeze time. After freeze this
file is not edited; deviations go to the "Deviations" section of /workspace/results/statistics/c2_results.md.

## 0. Hypothesis (H4) and what would support / weaken it
H4: the incidence (presence/absence across repertoires) of some public TCRb junctions differs between T1D
(label_positive=True, n=298) and negative repertoires (n=610), beyond what is expected under a label-
permutation null, and/or such sequences carry out-of-sample predictive information.
Sub-questions: (a) predictive discrimination vs covariate-only baseline; (b) count of label-associated
sequences vs permutation null with multiplicity control; (c) characterisation of associated sequences
(HLA in negatives, age, length/V vs background, CTRL/SDR/FDR/T1D gradient); (d) covariate-conditional
association (age, size, HLA). Templates are NOT used as abundance; incidence only.

## 1. Statistical unit and dependence
- Unit = repertoire (908). Sequences are features of repertoires; all inference is over repertoires.
- Dependence: family structure unrecoverable. The 3 anomalous pairs (first 3 data rows of
  c1_relatedness_top_pairs.tsv) share a CV group. Permutation tests assume exchangeability of labels
  across repertoires (P0) or within covariate strata (P1, P2); relatedness within label can make
  permutation nulls anti-conservative; this is a stated, unresolvable limitation. Sensitivity: drop the
  second member of each anomalous pair (3 repertoires) and repeat the P0 global count test (B=200).

## 2. Representation
- R1 (primary): exact junction_aa string (includes conserved C and F/W), presence/absence per repertoire.
  Key = top 49 bits of Python SipHash (PYTHONHASHSEED=0) + 5-bit junction length (+10-bit repertoire
  index during sorting). Expected collisions among ~52M strings well below 1. One streaming pass.
- Columns kept: global incidence >= 5 (label-free; expected ~2.12M columns, ~34.9M nonzeros per audit).
  Justification: every fold-internal selection requires training incidence >= 5, which implies global
  incidence >= 5, so this filter does not change any fold-internal candidate set (not transductive in
  effect). Under a one-sided Fisher test a sequence needs incidence >= 9 (all T1D) to reach p<1e-4.
- junction+V clonotypes NOT used as primary: 15.6% of rows are V-family-only and 6.2% slash-ambiguous,
  and V-resolution proxies differ by label (SMD 0.2-0.3, audit) and by putative batch, so V-keyed
  identity would split clonotypes inconsistently and could create technical label association.
  V calls are retrieved for candidates only (second targeted pass) for descriptive composition.
- Near-neighbour / family grouping is not used as a primary representation (feasibility); Hamming-1
  connected components among top candidates are reported descriptively.
- Depth: incidence depends on repertoire size (unique junctions; T1D larger, SMD +0.38). Handled by
  (i) log10 n_rows (and templates metrics) as covariates; (ii) size strata in conditional nulls;
  (iii) sensitivity representation R1-thin: Bernoulli thinning of each repertoire's entries with keep
  probability n_min/n_rows_i (n_min = smallest repertoire, 49,106), seed 20261205, columns then
  restricted to thinned incidence >= 5. Thinning unique junctions = label-free subsampling of unique rows.

## 3. Folds (shared rule)
- Rows ordered as metadata.csv; y = label_positive; groups = integer row index 0..907, except the second
  member of each of the 3 anomalous pairs receives the row index of the first member.
- StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20261205). Saved to
  results/statistics/c2_folds.tsv. If c1x_folds.tsv exists at the end, identity is checked and reported.
  (A repertoire_id-string group variant is also computed and its identity to the integer version reported,
  because StratifiedGroupKFold output depends on group-label ordering.)
- Extra repeats (secondary): random_state 20261206 and 20261207, primary pipeline only.

## 4. Covariates (covariate-only baseline M0)
age, age^2, log(age); sex_F, sex_missing (1 FDR empty; not imputed, indicator); log10 n_rows (unique
junctions), log10 total_templates, frac_templates_eq1; putative batch indicator
(frac_nonproductive_like > 0.01, audit's 128-repertoire cluster); HLA markers coded carrier=1 /
non-carrier=0 / undetermined=0 with indicators hla_all_empty, DQB1_undetermined, DRB1_undetermined:
DQB1*03:02, DQB1*02:01, DQB1*06:02, DRB1*03 group, DRB1*04 group, DRB1*15 group, DQ2.5/DQ8 (201&302),
DR3/DR4. (Token rules exactly as in c1_covariates_relatedness.py; "NA" = untyped.)
study_group_description is NEVER a feature; used only for descriptive displays/sensitivity subsets.
Classifier: StandardScaler + LogisticRegression(L2, C=1, lbfgs, max_iter=5000), fitted on training folds.

## 5. (a) Predictive analysis (fold-internal, nested, no transductive label use)
- Selection (inside any training set T): columns with incidence within T >= 5; one-sided Fisher exact
  (hypergeometric) p_up (enriched in T1D) and p_dn (enriched in negatives) computed from T only.
  Primary threshold p < 1e-4 per direction. Secondary thresholds 1e-3 and 1e-5 (reported, not selected).
- Features: hits_up = number of selected T1D-enriched sequences present in a repertoire; hits_dn
  likewise; model inputs log1p(hits_up), log1p(hits_dn).
- Cross-fitting: within each outer training set, inner StratifiedGroupKFold(5, shuffle,
  random_state=20261205+outer_fold+1, same groups). Training-repertoire features = out-of-inner-fold hits.
  Test-repertoire features = mean of hits over the 5 inner selections (same scale as training features).
  Combiner fitted on training features only. Full-outer-train selection lists are kept for recurrence.
- Models (identical outer folds): M0 covariates; M1 sequence-only (log1p hits_up, hits_dn);
  M2 covariates + sequence; M3 sequence + log10 n_rows (size sensitivity);
  M4 covariates + publicness (label-free, recomputed per fold: fraction of a repertoire's junctions present
  in >= 5 and >= 50 OTHER training repertoires, logit-transformed) - tests H4 'increased sharing' form.
- Secondary selection variants for M1/M2: thresholds 1e-3, 1e-5; conditional selection by stratified
  CMH z (strata age band x size tertile, cut-points from training set; |z| > 3.719 i.e. one-sided 1e-4
  equivalent); R1-thin representation with primary threshold.
- Negative controls (leakage check): 2 runs of the full nested M1 pipeline with globally permuted labels
  (seeds 20261205+101, +102), same folds; expected pooled AUC ~0.5.
- Metrics: per-fold AUC, pooled out-of-fold AUC; 95% CI by repertoire bootstrap of pooled OOF predictions
  (2000 resamples, seed 20261205); paired bootstrap for delta AUC (M2 - M0, M4 - M0, M3 - M1). Fold
  SD. Bootstrap CIs ignore training variability (limitation); repeats give a partial check.
- Descriptive decomposition of OOF M1 scores and OOF test-fold hits_up: AUC T1D vs CTRL, vs FDR, vs SDR;
  AUC within age bands (<18, 18-30, >=30) and within HLA DQ groups (section 6).

## 6. (b)/(d) Global association: count of associated sequences vs permutation null (full data,
exploratory screen; NOT cross-validated)
- Columns: global incidence >= 5. Per column a = # T1D repertoires with presence, n = incidence.
- Marginal statistic: one-sided Fisher p_up, p_dn (N=908, K=298). Null P0: unrestricted label
  permutation (assumes full exchangeability; excess = marginal association, possibly covariate-driven).
- Conditional statistic: stratified (CMH-type) z = (a - E)/sqrt(V), E = sum_s n_s p_s,
  V = sum_s n_s p_s (1-p_s) (N_s - n_s)/(N_s - 1) (exact finite-population variance), p_s = T1D fraction
  in stratum s. Nulls: P1 = within-stratum permutation, strata S1 = age band (3: <18, 18-<30, >=30) x
  log10 n_rows tertile (3) = 9 strata; P2 = within-stratum permutation, strata S2 = age band (3) x size
  half (2, median split) x HLA DQ group (6: undetermined; 201&302; 302 only; 201 only; neither with
  DQB1*06:02; neither without 06:02) = 36 strata. Size/age cut-points label-free on all 908.
- Counts S_up(t), S_dn(t) at t in {1e-3, 1e-4, 1e-5} (z thresholds 3.090, 3.719, 4.265 for P1/P2).
  B = 500 permutations each for P0, P1, P2 (seeds 20261205+1000*scheme). Permutation p =
  (1 + #{null >= obs}) / (B + 1).
- PRIMARY FAMILY: 6 tests = {P0, P1, P2} x {up, dn} at t = 1e-4; Holm adjustment over the 6.
  t = 1e-3, 1e-5 are secondary/descriptive.
- Per-sequence multiplicity: permutation maxT FWER (min p / max |z| over all columns and both directions
  per permutation; sequence significant if beyond the 95th percentile of null maxima) within each
  scheme; plug-in permutation FDR at each t: FDR(t) = mean null count / observed count.
- Sensitivity: R1-thin with P0 and P1 (B = 200 each); drop-one-per-anomalous-pair with P0 (B = 200).

## 7. (c) Characterisation (exploratory; candidates are "statistically associated in this discovery
dataset only", not validated, not disease- or antigen-specific)
- Set A_up / A_dn: full-data marginal screen hits with p < 1e-4 (top 200 by p per direction if more),
  each flagged with FWER/FDR status. Set B: T1D-enriched sequences selected in >= 3 of 5 primary outer
  training folds. Background: 1000 columns sampled (seed 20261205) from global incidence >= 5, stratified
  to match A_up's incidence distribution (incidence bins).
- Per sequence: incidence in T1D / CTRL / FDR / SDR; marginal p; CMH z under S1 and S2; within NEGATIVE
  repertoires: Fisher exact OR/p for presence vs each of the 8 HLA markers (determinable only) and
  scan of all HLA alleles with >= 10 carriers (best allele and min p; doubled one-sided hypergeometric);
  within negatives: age AUC (present vs absent) with MWU p; same HLA tests within T1D (descriptive).
  Junction length; majority V family / V call and J call (second targeted pass); string.
- Aggregate comparisons vs incidence-matched background: fraction with within-negative HLA-marker p<0.05
  (per marker and any-marker min p, Fisher test vs background); within-negative min allele p
  distribution (MWU); age association; length (MWU); V-family composition (chi-square, descriptive).
- Group gradient: medians of OOF test-fold hits_up/n_rows (leakage-free) by CTRL/SDR/FDR/T1D.
- Near-neighbour: Hamming-1 components among A_up and A_dn.

## 8. Decision criteria (frozen)
(a) Supports incremental sequence information: pooled OOF delta AUC (M2 - M0) > 0 with paired bootstrap
    95% CI excluding 0 AND M2 > M0 in >= 4/5 folds. Weakens: CI includes 0 and point estimate <= 0.01.
    Otherwise inconclusive. Marginal sequence-level predictive information: M1 pooled AUC 95% CI lower
    bound > 0.5 with permuted-label controls in [0.45, 0.55]; if R1-thin M1 AUC drops to CI including
    0.5, the M1 signal is classified as size-driven.
(b) Supports marginal association: Holm-adjusted p < 0.05 for P0 up or dn. Supports covariate-conditional
    association: Holm-adjusted p < 0.05 for P1 (age/size) and/or P2 (age/size/HLA). Weakens: observed
    counts not exceeding nulls (Holm p >= 0.05) in all schemes - qualified as possibly low-powered,
    not evidence of absence. Per-sequence claims only for FWER-significant sequences; FDR-level lists are
    hypothesis-generating.
(c) "HLA-linked" classification for the candidate set if its within-negative HLA-marker association is
    significantly stronger than background (Fisher p < 0.05 for fraction with any-marker p<0.05, or MWU
    on min allele p < 0.05); "age-linked" analogously. FDR intermediate between CTRL/SDR and T1D is read as
    consistent with familial/HLA structure (descriptive only).
(d) Conditional: as in (b) for P2, plus CMH-selection predictive variant and within-stratum AUCs.

## 9. Feasibility (estimates before execution; to be timed on a 30-file test)
- Pass 1 (c2_build_incidence.py): read + junction extraction + hashing only; estimate 4-7 min; keys
  93.6M x uint64 = 750 MB; sort in place; grouping temporaries -> peak ~2.0 GB (c1 measured 1.85 GB).
  Checkpoint: work/statistics/c2_cache/c2_incidence_ge5.npz (~100 MB: uint16 repertoire indices, column
  starts, column keys, lengths).
- Analysis: one selection = 2 gathers over ~35M nonzeros + table lookup ~1 s; nested CV = 30 selections;
  all CV variants + controls ~ 5-8 min; permutations ~0.25 s each x (1500 + 600) ~ 9 min; peak < 1.5 GB.
- Pass 2 (c2_retrieve_candidates.py): targeted re-read for candidate/background strings and V/J calls,
  ~5-7 min, < 1 GB. Total target < 45 min compute.
- Seeds: base 20261205 (folds, bootstrap, thinning, background sampling); permutations 20261205+1000*k.
