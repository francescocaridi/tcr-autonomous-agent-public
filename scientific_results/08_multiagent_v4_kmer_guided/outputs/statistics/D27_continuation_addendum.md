# D27 continuation addendum to D24_frozen_plan.md (cycle 4)
Investigation 20261210T200828Z_ma_scientific_1451; continuation run 20261211T211459Z_ma_scientific_7456; delegation D27.
Written 2026-12-11 21:28:13Z (UTC; file mtime 22:28:13+01:00), BEFORE any D27 computation that uses T1D labels (A2/A4 read
saved real-label artifacts only; B/H7b real-label computation has not started at the time of writing).
[Correction 21:30Z: an earlier draft of this line said "~21:33Z", which was an estimate. The file mtime is authoritative.
A2/A4 ran 21:29:17Z. No H7b computation had started.]

## 1. Status and provenance
- D24 (run 4985) wrote D24_frozen_plan.md (~16:30Z), executed A3 (label-free) and A1 (E18), then was interrupted.
- No A2, A4 or B (H7b) output or driver exists. d24_common.py (H7b helpers) exists but was never run as a driver.
- It is UNKNOWN whether D24 ran any H7b real-label code that was not saved before the interruption. D24_labelfree_checks.json
  records only label-free timing with synthetic labels (labels_used=false). The frozen plan predates any such run, so the plan
  is executed here as written.
- D27 executes the REMAINING items unchanged: A2, A4, B (D1 primary; D2, D3 secondary; Holm across the three attribution
  p-values; base_D/base_A reproduction checks; HVVW/top-10 descriptive readout); PC-H only if wall time allows.
- A1 and A3 are NOT re-run.

## 2. d24_common.py review (read-only import; not edited)
Checked against d13_scan.py / d13_posthoc.py / d13_posthoc2.py and the frozen plan text:
- load_X: identical carriage matrix X (n x 78,927 scan motifs) and rare = global carriers <= 90.
- base_strata("A") = d09 M["strata"] (age band x sex F/M/MISSING x log10 n_rows tertile) = D13 S-A;
  base_strata("D") = age band x sex x global log10 n_rows decile = D13 PH1b strD. Identical.
- strat_EV / zcols: identical hypergeometric moment algebra (E = sum_s n1_s/n_s m_s; V = sum_s n1 n0 m (n-m) / (n^2 (n-1))).
- hla5 / hla9: as frozen (unknown = own category; counts 218/231/98/214/147 verified label-free by D24).
- tail_counts: cells {all,rare} x {Z>=3.0, Z>=3.5}, T1D-enriched direction; te_stat: e_c = (N_c - mu_c)/sd_c with mu, sd from the
  same-stratification null (population sd), TE = mean of the 4 e_c; null TE with the same mu, sd. As frozen.
- pseudo_group: permutes the HLA group among rows sharing (base stratum, label). As frozen.
- fast_strat_perms: uniform within-stratum permutation via random sort keys (distributionally identical to
  d09_common.strat_perms, different RNG stream). D27 adds a runtime assertion that per-stratum label counts are preserved.
Conclusion: the helpers implement the frozen algebra; they are imported read-only. No function needed modification.

## 3. Implementation-level details fixed now (not deviations from the frozen rules)
A2 (saved nulls only; no new fitting):
- Column layouts as written by the drivers: d08_h6_null_auc_matrices.npz uses its saved index arrays (pbhx, strat, pbh, pbhr);
  d08_a2_oof_null.npz: col 0 real, 1-200 strat perms, 201-700 pboot B0+H, 701-1200 pboot B0+Hrich (d08_a2_smediation.py);
  d14_h8c_null_metric_matrices.npz: col 0 real, pbhx 1-1000, perm 1001-1500 (saved arrays).
- "Baseline AUC" of a pboot family = mean over the 10 repeats of the CV AUC of the pboot GENERATOR model refitted on that column:
  D08 pbhx -> E2 (B0e+Hx); pbh -> E8 (B0e+H); pbhr -> E10 (B0e+Hrich); A2 ph -> B0+H; pr -> B0+Hrich; D14 pbhx -> M0 (B0+Hx),
  pooled metric (primary); M0 'strat' metric reported as a sensitivity for the D14 contrast.
- Unconditional p = (1 + #{null dAUC >= real dAUC}) / (1 + P), recomputed from the matrices and checked against the saved JSONs.
- Conditional subset = the ceil(0.2 P) null replicates with the smallest |baseline_null - baseline_real|;
  p_cond = (1 + #{subset dAUC >= real}) / (1 + n_subset); q95 within the subset.
- "Crosses 0.05" = the unconditional pboot p <= 0.05 while the conditional (or permutation) p > 0.05.
- Plan-listed contrasts (D08 E3-E2 primary; A2 S|H, Kc|H, S|Hrich, Kc|Hrich; D14 M3-M1 strat) get the frozen flag.
  Additionally reported, labelled "additional (not in plan list)": D08 E9-E8 (pbh) and E11-E10 (pbhr), same computations.
A4:
- (i) pbhx draws (1000), 'strat' metric; lowest-5% subset = 50 draws by (M1-M0); p_cond = (1 + #{M3-M1 >= real}) / (1 + 50).
- (ii) folds = d08_common.make_folds(y*10 + ageband, 10, 20261211) (as D14); active fold = max |OOF_M1 - OOF_M0| > 1e-6 over
  the test rows; additionally (descriptive) Kcs activity = max |OOF_M3 - OOF_M1| > 1e-6.
B (H7b):
- D1/D2/D3, real-HLA and pseudo-HLA nulls use d24_common.fast_strat_perms. The base_D/base_A reproduction checks use
  d09_common.strat_perms with the D13 seeds (2026121320, 2026121310), as frozen.
- Seeds: P1 null P=2000 seed 2026122411; P2 real-HLA null P=500 seed 2026122412; pseudo replicate k = 0..K-1: group seed
  2026122500+k, permutation seed 2026122600+k. D2 and D3 (K=40, k=0..39) use the same seed numbering as D1. The plan
  does not give separate seeds for them.
- p_persist = (1 + #{TE_null >= TE_obs}) / (1 + 2000). p_attr = (1 + #{k: TE_pseudo,k <= TE_HLA(P500)}) / (1 + K).
- Frozen category: applied to D1 with its UNADJUSTED p_attr, as the frozen rule is written. Holm-adjusted p_attr (D1-D3) is
  reported alongside. If Holm adjustment would change the D1 category, both readings are reported. The frozen
  (unadjusted) reading remains the category of record.
- Fraction retained: TE_D1(P1)/TE_baseD and TE_D1(P500)/TE_baseD versus mean(TE_pseudo)/TE_baseD. D2/D3 use TE_baseA.
- Depleted direction (Z <= -3.0, -3.5; all/rare): descriptive counts vs null means only.
- Top-10 base_D motifs = the 10 largest base_D Z values (T1D-enriched direction, matching the tail statistic).
  Z_pseudo,k for a motif = Z with the observed labels under pseudo-stratification k. The percentile of real-HLA Z is the
  fraction of pseudo replicates with Z_pseudo <= Z_realHLA, computed for D1 (K=100) and D2 (K=40).
- Count-matched reference motifs: global carriers 28-38 and base_D Z >= 2.5, HVVW excluded from the reference set.
  HVVW's percentile is the fraction of reference ratios Z_D1/Z_baseD <= HVVW's ratio.
- PC-H (only if time allows): synthetic draw m = 0..4: y* = Bernoulli(pi[HLA5]) with seed 2026122700+m; base_D null P=300
  seed 2026122800+m; D1 real-HLA null P=300 seed 2026122810+m; pseudo k = 0..18: group seed 2026124000+100m+k (permuted
  within base_D stratum x y*), permutation seed 2026125000+100m+k (P=300). p_attr floor 0.05; p_persist reported.
- Execution is checkpointed (separate scripts per design / pseudo-replicate chunk, 1 BLAS thread, outputs
  work/statistics/d27_*.npz). A summariser writes results/statistics/D27_H7b_results.json.

## 4. Deviations
None at the level of hypotheses, statistics, designs, decision rules, K or P. Section 3 only fixes details the frozen
plan left unspecified. Any later deviation will be listed in the results JSON with its reason and timing relative to the
real-label results.
