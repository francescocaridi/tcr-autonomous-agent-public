# D13 FROZEN PLAN — H7 rare-motif triage (cycle 3, arm H7)

Frozen: 2026-12-11 (file mtime authoritative), written BEFORE any new real-label computation of D13.
Agent: tcr-ma-statistics (D13). Investigation 20261210T200828Z_ma_scientific_1451, run 20261211T105908Z_ma_scientific_1337.
Any later change = logged DEVIATION in the hand-back.

## 0. Label-free steps already executed (timestamps UTC)
- 11:13:41-11:13:46 work/statistics/d13_labelfree_prep.py -> d13_prep.npz, d13_prep_log.json. No labels read. Global witness
  counts; scan space; rare-richness; QC table; CS read from the STORED D09 real-label selection sets (d09_main_arrays.npz;
  no new label computation; recomputed >=50% counts 45/26/42/28 = D09 summary); matched references R1/R0 (seed 2026121301);
  synthetic-label scan timing (0.49 s per 200 columns).
- 11:14:33 work/statistics/d13_rawpass.py timing 12 (label-free junction extraction; 0 count mismatches vs D02).

## 1. Hypothesis, question, statistical unit
H7: D09's cross-fold-stable, T1D-enriched rare central 4-mers reflect (i) multiple independent motif-level associations;
(ii) one sample-level property of a small label-correlated set of repertoires (rare-sequence detection propensity,
depth/diversity/age); (iii) technical sharing artefact (cross-sample contamination) or public/high-generation-probability
junctions; or (iv) structurally convergent carriage consistent with a shared response. Identification-level triage,
hypothesis-generating. Statistical unit for every label association = repertoire (n=908; 298 T1D / 610 negatives).
Motifs are features (substrings of shared junctions; NOT independent units).

## 2. Definitions (identical to D09)
- Central 4-mer: fully inside junction[4:L-4] of canonical junctions (non-empty, 20 standard residues, C...F/W).
- Carriage x_ik = 1[c_ik > 0] (c = central occurrences of motif k in repertoire i; d02_repr/k4_pos2_unique.npy class 1).
- Scan space: 78,927 central 4-mers with GLOBAL (label-free) carrier count 19..454 (= D09 band [0.02, 0.5] applied globally).
  Rare sub-space: carrier count 19..90 (31,706 motifs).
- Characterisation set CS (from D09 stored real selection, top-100 per fold, 50 fold-sets): sel_freq >= 0.5 in B0 OR B0HX.
  CS_enr = 70 T1D-enriched motifs (30 rare); CS_dep = 47 T1D-depleted (12 rare). PRIMARY characterisation set = CS_enr_rare (30).
- Rare-richness (label-free sample property): rich_i = number of distinct rare-sub-space motifs present in repertoire i;
  rich_resid_i = residual of log rich_i on log T_i (OLS over all 908 rows, no labels). Spearman(rich, T) = 0.92.

## 3. Reference sets (all defined label-free except R2/R3 which are selection-matched)
- R1 (matched random): 20 motifs per CS motif with identical global carrier count (nearest if exhausted), excluding every motif
  ever selected by D09 (3,521); without replacement; seed 2026121301. For set-level statistics, R1 is split into 20 replicate
  sets each matched 1:1 to the CS set in question.
- R0: 3,000 uniform random rare-sub-space motifs (not D09-selected).
- R2: CS_dep (negative-enriched motifs from the same selection procedure).
- R3 (selection-matched null): for each of the first 200 S-A null permutations, the top-|set| rare motifs by null Z (same
  direction), evaluated with the permuted labels. Calibrates structure induced by selecting rare motifs on a label.

## 4. Per-motif scan (valid, pre-declared; full candidate space)
- Statistic: stratified (Cochran-Mantel-Haenszel-type) standardised score Z_k = sum_s (O_sk - E_sk) / sqrt(sum_s V_sk),
  O = T1D carriers in stratum s, E and V = hypergeometric mean/variance given stratum margins. Strata with V=0 contribute 0.
- S-A (D13 PRIMARY, inferential): strata = D09 S1 strata (age band edges 10/15/20/30/40 x sex F/M/MISSING x global
  log-depth tertile). Null = within-stratum label permutation (conditional exchangeability), P = 10,000, seed 2026121310.
  Westfall-Young single-step maxT on |Z| (two-sided). FWER-adjusted p_k = (1 + #{max_k' |Z*_k'| >= |Z_k|}) / (1 + P).
  Motif "FWER-significant" iff p_adj <= 0.05. Role: inferential statement about individual motifs over the full space from
  which D09 selected (this subsumes D09's adaptive selection; the scan is not restricted to CS).
- S-B (secondary, inferential at its own FWER 0.05): S-A strata additionally split at the median of rich_resid (label-free).
  Same P, seed 2026121311. Tests motif-level association beyond a sample-level rare-sequence propensity.
- Bulk-shift diagnostic (secondary; 2 tests, nominal two-sided alpha 0.05): mean Z over the rare sub-space (Mbar_rare) under
  S-A and S-B, null = the same permutation columns. Plus direct label test of the sample property: stratified (S-A strata)
  permutation test of mean rich_resid T1D vs negatives (P = 10,000, seed 2026121312).
- HLA sensitivity (descriptive, FWER-significant motifs and CS_enr_rare pooled count only): stratified Z with strata =
  S-A strata x DR3_any/DR4_any combination (4 levels; unknown as own level), per-motif permutation p (P = 10,000, unadjusted).
  Carriage vs DR3/DR4/DQ8/DQ2/DQB1*06:02 among negatives (counts, Fisher OR).
- Power note (stated in advance): FWER threshold expected near |Z| ~ 5; a 25/298 vs 8/610 motif has Z ~ 5.4. Only the most
  extreme motifs can pass; non-significance does not establish absence.

## 5. Characterisation observables (descriptive; CS_enr_rare primary; also CS_enr, CS_dep, FWER-significant motifs; vs R1/R0/R3)
O1 Carrier overlap: mean pairwise Jaccard of carrier sets; N_i = number of set motifs carried by repertoire i; dispersion
   var/mean of N_i; share of carrier incidences in the top-10% repertoires by N_i; same restricted to T1D carriers (label-
   dependent, compared with R3 under permuted labels). Pairs of motifs with Jaccard >= 0.5 listed.
O2 Same-junction co-occurrence: fraction of motif occurrences whose junction carries another motif of the same set; motif
   clusters linked by shared carrying junctions.
O3 Junction identity / structural diversity: per motif, distinct carrying junction strings / carriers; fraction of carriers
   whose carrying junction is exactly shared with >= 1 other repertoire; max repertoires sharing one carrying junction;
   distinct V genes (first V token, allele/ambiguity stripped), distinct J genes; SD of junction length.
O4 Templates / annotation quality of carrying junctions: fraction templates = 1; contamination signature among exactly shared
   carrying junctions (max templates >= 5 AND all other copies templates = 1); fraction d_call "unknown"; fraction v_call
   ambiguous ("/") or family-only. vs R1 junctions.
O5 Pairwise rare-junction sharing: exact sharing of junctions that carry any rare (count 14..90) target 4-mer, all 411,778
   pairs; expected from a rank-1 log-linear model E_ab = s_a s_b fitted label-free; robust z; outlier pairs (z > 6). Fraction
   of CS-carrier pairs (pairs sharing an exact CS-carrying junction) that are outlier pairs vs R1 pairs.
O6 Sample-level properties of carriers (label-free properties, evaluated WITHIN negatives and WITHIN T1D separately):
   carriers (N_i >= 1) vs non-carriers standardised mean differences for rich_resid, log n_rows, age, frac templates==1,
   top10 template share, mean length, d_frac_unknown, v_frac_ambiguous; vs R1 replicate sets. Within negatives: Spearman of
   N_i with rich_resid / age / log n_rows vs R1 replicate sets.
O7 Relatedness proxy: carriers of the same CS motif sharing one of the 19 HLA-identical components (count vs expectation).
O8 Negative subgroups (descriptive only; study_group never a feature or target): carrier counts CTRL/FDR/SDR for FWER-
   significant motifs and CS_enr_rare pooled.
Raw pass targets: rare superset (count 14..90) U CS U R1 U R0 U {FWER-significant (S-A or S-B) and top-20 |Z| motifs of S-A
and S-B} (written to d13_extra_targets.npy by the scan script before the raw pass).

## 6. What supports / weakens (i)-(iv) (pre-specified reading)
- (ii) sample-level: CS_enr_rare overlap/concentration > 95th pct of R1 replicates AND > R3 median; Mbar_rare (S-A) > 0 with
  p < 0.05 and attenuated (>= 50% reduction, p > 0.05) under S-B; FWER-significant motifs under S-A that lose significance
  under S-B; carriers' rich_resid elevated within BOTH label classes beyond R1.
- (i) independent motif-level: >= 2 motifs FWER-significant under S-A AND S-B, with pairwise carrier Jaccard <= R1 95th pct
  and no shared carrying junctions.
- (iii-contamination): carriage mainly via exactly shared junctions with the high/low templates signature, or carrier pairs
  concentrated in outlier-sharing pairs (O5) beyond R1.
- (iii-public/high-Pgen): carriage of significant/CS motifs mainly via one or few exactly shared junctions (max share >= 50%
  of carriers), with shorter length / fewer V-J contexts than R1.
- (iv) convergent: (i) holds AND carrying junctions structurally diverse (distinct junctions >= 80% of carriers, >= 3 V genes),
  not explained by (ii)/(iii).
- No FWER-significant motif, Mbar not shifted, overlap ~ references => D09's stable list is compatible with selection from
  the noise tail; no motif-level evidence at this sensitivity (not evidence of absence).
- Mixed outcomes are reported as such; no outcome supports T1D-specific / antigen-specific / autoreactive claims.

## 7. Confounders, assumptions, limitations
Age, sex, depth: strata (coarse; residual within-stratum confounding possible). Rare-sequence propensity: S-B.
HLA: descriptive sensitivity only (strata too sparse for a full HLA-stratified scan). Relatedness: exchangeability assumed;
no family IDs; O7 descriptive. templates not treated as abundance (only descriptive contamination signature).
No nucleotide sequences / Pgen model: public-vs-convergent judged by exact AA identity, V/J and length only.
Repeated analyses of the same discovery set: all results hypothesis-generating; no independent validation.

## 8. Compute plan
1 BLAS thread (concurrent D14; 2 CPUs). Scan: 2 variants x 10,000 permutations x 78,927 motifs (~25 s per variant measured
at 0.49 s / 200 cols). Raw pass ~3 min. Characterisation: small tables. Target total <= 45 min. Fallback if slow: P 10,000 ->
2,000 (logged), R3 200 -> 100.
