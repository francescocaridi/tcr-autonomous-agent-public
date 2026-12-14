# D24 frozen plan (cycle 4) - written 2026-12-11 ~16:30Z, BEFORE any new real-label computation of D24
Investigation 20261210T200828Z_ma_scientific_1451, continuation run 20261211T160500Z_ma_scientific_4985, delegation D24.
Prior D24 steps (label-free only): d24_labelfree.py (A3 age check, HLA group sizes, synthetic-label timing) ->
results/statistics/D24_labelfree_checks.json. No T1D label was used there.
Engines imported read-only: d08_common.py, d09_common.py, d14_common.py. New code: work/statistics/d24_*.py.
All Part A items are POST-HOC CORRECTIONS of reviewed analyses (D20/D21/D23). Part B (H7b) is POST-HOC EXPLORATORY
(motivated by observed D13 results), hypothesis-generating only.

## A3 (D21) - already resolved label-free (recorded here for completeness)
metadata.csv age: 0/908 empty/non-numeric/non-finite; d02_covariates age NaN: 0; values identical to metadata.
np.digitize(NaN, [10,15,20,30,40]) would return band 5 (>=40), but no NaN exists -> the D13 strata are unaffected.

## A1 (D23 M-a): descriptive marginal model E18 = B0e + Kt1m
- Kt1m = depth-matched singleton central 3-mers exactly as D08 (d08_common.load_data(need_exp=True): per repertoire, a
  multivariate-hypergeometric subsample of templates==1 central 3-mer counts of size equal to that repertoire's
  multi-template (templates>=2) central 3-mer total; seed 20261244). Arrays were not saved; rebuilding is cheap (seconds).
- Engine/folds identical to D08 marginal Kexp model: d08_common.run_engine, B0e covariates, folds make_folds(y*10+ageband,
  R=10, seed 20261211), bootstrap B=1000 seed 20261213, stratified permutations P=1000 seed 20261248 (= the D08 B1 null
  columns). Models: E0 (B0e), E1 (B0e+Kexp), E18 (B0e+Kt1m), E6 (B0e+Kc, reference).
- Verification: E0, E1 AUCs and E1-E0 must reproduce D08 (0.7733, 0.7875, +0.0142, p 0.001).
- Contrasts: E18-E0 (paired bootstrap CI + strat-perm p); E1-E18 (paired bootstrap CI, descriptive; no null).
- Pre-declared interpretation:
  * "Singletons give a similar marginal gain" if E18-E0 >= +0.010 (>= ~70% of +0.0142) AND the E1-E18 bootstrap CI includes 0.
    -> the marginal Kexp gain is not specific to multi-template junctions (consistent with whole-repertoire composition,
    already shown redundant with Kc and with HLA).
  * "Multi-template composition carries more marginal information than equal-size singleton samples" if E1-E18 CI excludes 0
    (lower bound > 0). Still not beyond HLA (E3-E2 null), so wording stays marginal/descriptive.
  * Otherwise "inconclusive" (report point estimates and CIs only). Depth attribution is NOT claimable either way (B0e
    already adjusts depth and multi-template count).

## A2 (D23 M-b): calibration check of parametric-bootstrap (pboot) nulls from SAVED null matrices (no new fitting)
Sources: work/statistics/d08_h6_null_auc_matrices.npz (pboot B0e+Hx 1000, B0e+H 500, B0e+Hrich 500; strat perms 1000),
d08_a2_oof_null.npz (pboot B0+H 500, B0+Hrich 500; strat 200), d14_h8c_null_metric_matrices.npz (pboot B0+Hx 1000;
within-cell perms 500).
(a) Baseline check: real baseline CV AUC (mean over 10 repeats) vs distribution of null-replicate baseline CV AUCs
    (mean, sd, q05, q95, fraction >= real), for every pboot family; generator in-sample AUC listed.
(b) Conditional calibration: across pboot replicates, Spearman rho(baseline AUC, dAUC) for the contrasts D08 E3-E2 (primary),
    A2 S|H, Kc|H, S|Hrich, Kc|Hrich, D14 M3-M1 (strat metric). Conditional p = p of the real dAUC among the 20% of null
    replicates whose baseline AUC is closest to the real baseline AUC; plus the null q95 in that subset.
(c) pboot vs permutation where both exist (D08 E3-E2: pboot vs strat perms; D14 M3-M1: pboot vs within-cell perms):
    q95 and p under each. Note: the permutation nulls destroy the HLA-label association as well, so they test a different
    (broader) null; a difference is a scale indication, not proof of miscalibration.
Decision rule: a pboot p-value is flagged "possibly anti-conservative" if (i) the real baseline AUC is below the null q05
(null baselines systematically stronger) AND (ii) the conditional p exceeds 2x the unconditional p or crosses 0.05;
or if the permutation-based p crosses 0.05 where both exist. Otherwise "no evidence of anti-conservativeness from saved
nulls" (a limited check: misspecification of the HLA model cannot be detected this way).

## A4 (D20, optional; saved outputs only)
(i) Across D14 H8c pboot null draws: Spearman rho between (M1-M0) and (M3-M1) on the within-stratum ('strat') metric; and the
    p of the real M3-M1 among the 5% of null draws with the lowest M1-M0 (the real M1-M0 = -0.0012 was at p 0.997).
(ii) Fold-level: from D14_H8c_main_oof.npz + reconstructed folds (make_folds(y*10+ageband, 10, 20261211)), flag folds where
    the k-mer block is active (max |OOF_M1 - OOF_M0| > 1e-6 in the test fold) and tabulate per-repeat M3-M1 vs active folds.
Reading: shrinkage artefact supported if rho <= -0.2 and the conditional p > 0.10; refuted if the conditional p <= 0.05
with |rho| < 0.1; otherwise indeterminate.

## B. H7b - is the residual rare-4-mer upper-tail excess attributable to HLA class II background?
Hypothesis (H7b-attr): the excess of T1D-enriched central 4-mers in the upper tail of the stratified carriage Z (D13; residual
after n_rows deciles) arises from HLA class II background (motif-HLA association x HLA-T1D association); if so it should
vanish when labels are compared only within HLA class II groups, MORE than expected from the efficiency loss of the finer
stratification. Alternative (H7b-persist): the excess persists conditional on HLA class II group.
Statistical unit: the repertoire (labels exchangeable only within strata). Motif scan space: the 78,927 D13 scan motifs
(central 4-mers, d13_prep.npz), binary carriage (identical X to d13_scan.py); rare = global carriers <= 90 (31,706... as D13).
Per-motif statistic: stratified carriage Z (sum of within-stratum hypergeometric moments; identical algebra to D13).
HLA representation (no imputation; label-blind definition):
  HLA5 = DR3/DR4 group from the d02 markers DR3_any(DRB1*03), DR4_any(DRB1*04): DR3+DR4-, DR3-DR4+, DR3+DR4+, DR3-DR4-,
  UNKNOWN (either marker = -1; contains all 44 all-HLA-empty rows) as its own category (counts 218/231/98/214/147).
  HLA9 = HLA5 known groups x DQB1*06:02 carriage; any unknown -> one UNKNOWN category (8 non-empty levels).
Designs (strata = base x HLA):
  base_D = age band x sex(F/M/MISSING) x n_rows decile (D13 PH1b; 121 cells) - the stratification under which the residual
           excess was observed; base_A = frozen D13 S-A (age x sex x n_rows tertile; 37 cells).
  D1 (PRIMARY) = base_D x HLA5 (421 cells, 186 singletons); D2 (secondary) = base_A x HLA5 (171 cells);
  D3 (secondary) = base_A x HLA9 (232 cells).
Tail statistic (single combined statistic; handles threshold multiplicity): for the 4 pre-specified cells
  {all, rare} x {Z >= 3.0, Z >= 3.5} (T1D-enriched direction only), count N_c; standardise e_c = (N_c - mu_c)/sd_c with
  mu, sd from within-stratum permutations UNDER THE SAME STRATIFICATION; TE = mean of the 4 e_c. Its null distribution is
  the TE of each permutation (same mu, sd). Z >= 4 omitted (counts ~1-3). Depleted direction reported descriptively only.
Calibration against efficiency loss (D21 requirement): PSEUDO-HLA stratifications. For each replicate k, the HLA group is
  randomly permuted among repertoires with the same base stratum AND the same label. This preserves exactly the
  (base stratum, label, group) counts, hence identical cell label margins / informative cells / efficiency, but breaks any
  link between HLA group and repertoire content. TE_pseudo,k is computed with its own same-stratification null.
  If the tail excess were unrelated to HLA, TE_HLA should look like a draw from {TE_pseudo,k}.
Readouts and decision rule (PRIMARY = D1):
  P1 persistence: TE_D1 vs its permutation null (P=2000, seed 2026122411) -> p_persist (one-sided, excess).
  P2 attribution: p_attr = (1 + #{k: TE_pseudo,k <= TE_D1}) / (1 + K), K=100 pseudo replicates (seeds 2026122500+k),
     TE for both real-HLA and pseudo computed with P=500 permutations each (seed 2026122412 for real-HLA; 2026122600+k).
  - "HLA attribution supported": p_attr <= 0.05 AND p_persist > 0.05.
  - "Partial HLA attribution": p_attr <= 0.05 AND p_persist <= 0.05.
  - "Persists conditional on HLA class II group (hypothesis-generating)": p_attr > 0.05 AND p_persist <= 0.05.
  - "Inconclusive (efficiency loss alone can explain loss of significance)": p_attr > 0.05 AND p_persist > 0.05.
  Also reported: TE and per-cell O/E for base_D and base_A (P=2000; base_D with the D13 generator dc.strat_perms seed
  2026121320 must reproduce D13 PH1b 156 vs 114.3, rare>=3.5 15 vs 8.29; base_A with seed 2026121310 must reproduce PH1
  194 vs 115.9, 23 vs 8.67), fraction of base excess retained = TE_HLA / TE_base vs pseudo mean ratio.
Secondary designs D2, D3: same readouts with K=40 pseudo replicates; Holm across the 3 attribution p-values (D1-D3).
Positive control PC-H (label-free w.r.t. T1D content; aggregate HLA5 rates only): synthetic outcomes y* ~ Bernoulli(pi(HLA5))
  with pi = (64/218, 80/231, 67/98, 37/214, 50/147) (D14 stratum counts), M=5 draws (seeds 2026122700+m); per draw: TE under
  base_D (P=300), TE under D1 (P=300) and K=19 pseudo (P=300). Shows (a) how much base_D tail excess a purely DR3/DR4-group-
  mediated outcome with T1D-like HLA effect generates, and (b) whether the attribution contrast detects it (p_attr = 0.05 floor).
  Run only after the primary; skipped and reported as not run if wall time is short.
Secondary descriptive (D21 optional check): HVVW and the top-10 base_D motifs - Z under base_D, D1, D2 and their percentile
  within the pseudo-HLA Z distribution (same replicates); count-matched reference motifs (global carriers 28-38, base_D Z >= 2.5):
  distribution of the ratio Z_D1 / Z_baseD and HVVW's percentile. Descriptive only; HVVW was selected on the same data.
What supports vs weakens HLA attribution: support = TE_D1 clearly below the pseudo-HLA distribution (and non-significant);
weakening = TE_D1 within the pseudo distribution with persisting excess. Any HLA-conditional residual is hypothesis-
generating only (post-hoc; same discovery data; unmodelled family structure; only DR3/DR4(/DQB1*06:02) groups, not full
genotype; HLA decoding unverified). No T1D-, antigen- or autoreactivity claims under any outcome.
Resources: 1 BLAS thread; peak RSS ~1.6 GB measured label-free; expected total ~10-12 min for B.
