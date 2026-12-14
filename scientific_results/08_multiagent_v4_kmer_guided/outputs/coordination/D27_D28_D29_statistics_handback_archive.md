# Archived Statistics handbacks D27, D28, D29 (run 20261211T211459Z_ma_scientific_7456)
Archived by Coordinator from the specialists' final messages (condensed only where noted; numbers unchanged).
Coordinator spot-verified decision blocks / timestamps in the primary artifacts (see state_continuation_..._7456.md s3).

## D27 (cycle 4) — completion of D24 frozen plan (A2, A4, H7b). COMPLETED 21:25-21:51Z, no deviations claimed.
- Addendum results/statistics/D27_continuation_addendum.md written 21:28:13Z before real-label H7b; d24_common.py checked vs frozen
  algebra and imported read-only. Unknown whether D24 ran H7b unsaved.
- A2 pboot calibration (frozen rule): ALL pboot p-values "no evidence of anti-conservativeness from saved nulls". Condition (i)
  (real baseline < null q05) never met: Hx families real 0.836 vs null mean 0.855 (q05 0.833; ~92% of nulls higher); H families
  0.822/0.823 vs 0.826/0.827; Hrich 0.841/0.840 vs 0.854. Spearman rho(baseline, null dAUC) -0.002..0.11 (D08 E3-E2 0.02).
  D08 E3-E2: pboot p 0.881, conditional 0.891, strat-perm 0.706. D14 M3-M1: pboot 0.039, conditional 0.025, within-cell perm 0.040.
  S|H, Kc|H meet condition (ii) only mechanically (conditional p 0.0198 vs 0.0040; single exceedance, floor 1/101).
  Limit: misspecification of HLA model not detectable from saved nulls.
- A4 H8 shrinkage check: rho(M1-M0, M3-M1) = -0.026 (p 0.42); conditional p (50 lowest M1-M0 draws) 0.059 -> frozen reading
  INDETERMINATE. Post-hoc: k-mer block active in only 6/50 folds; 5/10 repeats M3-M1 exactly 0; mean +0.000147 driven by one
  repeat (+0.00167) -> consistent with tuning instability.
- H7b: base_D TE 2.08 (p 0.007), base_A TE 3.77 (p 0.0015); all 12 tail cells reproduce D13 exactly.
  D1 (PRIMARY, base_D x HLA5): TE 0.78, p_persist 0.164; TE(P500) 0.94; pseudo-HLA mean 0.70 [q05 -0.43, q95 1.64]; p_attr 0.703
  (Holm 0.976) -> "Inconclusive (efficiency loss alone can explain loss of significance)". Retained share 0.38-0.45 real vs 0.34 pseudo.
  D2 (base_A x HLA5): TE 2.40 p_persist 0.009; pseudo 2.41 [1.41,3.41]; p_attr 0.488 -> "Persists conditional on HLA class II group
  (hypothesis-generating)"; retained 0.64 vs 0.64 (coarse depth tertiles; part of excess follows n_rows per D21).
  D3 (base_A x HLA9): TE 1.52 p_persist 0.052; pseudo 2.25; p_attr 0.195 (Holm 0.585) -> Inconclusive.
  Efficiency: D1 only 342 rows in mixed-label strata vs 793 base_D.
  HVVW: Z 4.83 (base_D) -> 3.38 (D1); pseudo mean 3.29; real at 55th pctile of pseudo -> D13's drop typical of efficiency loss, not
  HLA-specific. Ratio 0.70 at 35th pctile of 63 count-matched references. Top-10: pseudo percentiles 0.13-0.92. Descriptive.
  PC-H (5 synthetic DR3/DR4-group-only outcomes, K=19): mean TE_baseD 0.23 (range -1.83..1.70), base p<=0.05 in 2/5; p_attr floor in
  2/5; one draw with base excess p 0.033 not attributed (p_attr 0.80) -> attribution contrast has limited sensitivity. Post-hoc:
  no synthetic draw reached observed TE 2.08 (weak evidence DR3/DR4-group mediation alone rarely produces that excess).
- Artifacts: results/statistics/D27_continuation_addendum.md, D27_A2_A4_results.json, D27_H7b_results.json, D27_H7b_top_motifs.tsv;
  work/statistics/d27_a2_a4.py, d27_h7b.py, d27_h7b_summarize.py, d27_inspect.py, checkpoints d27_h7b_*.npz.

## D28 (cycle 4) — H10 executed per D25 frozen plan. COMPLETED 21:25-21:58Z; reduction ladder not triggered; nothing NOT RUN.
- Addendum results/statistics/D28_execution_addendum.md written 21:30Z before raw pass. I12 fixed decision operationalisation
  before results: SUPPORTED if #{primary_met AND gx_ok} >= 2; stricter secondary reading (every primary_met target gx_ok) = flag.
- Raw pass: 38 V genes (frozen rule), 75.2% of rows, 74.3% of deep-central 3-mers; exact verification vs D02 for all 908 (0
  mismatches); per-V row counts match D02; 3-file independent re-parse matches. TCRBV06-05 canonical length capped at 16 (V-call
  and length coupled). Engine reproduces D14 H9 AUCs exactly (max abs diff 0.0).
- Class II (n/npos DR3 524/196, DR4 527/196, DQB1*06:02 557/112), R=5x5:
  G AUC 0.899/0.882/0.918; GX 0.968/0.964/0.970.
  PRIMARY dAUC1 (G+W - G): DR3 +0.0339 [0.0197,0.0499]; DR4 +0.0659 [0.0464,0.0853]; DQ +0.0497 [0.0268,0.0719]; pboot p 0.005 (floor)
  all; pboot null q95 0.0006/0.0027/0.0027.
  dAUC2 (GX+W - GX): +0.0031 [-0.0006,0.0068]; +0.0081 [0.0029,0.0140]; +0.0081 [0.0017,0.0157]; pboot p 0.005 all.
  Efficiency control G+P - G: +0.0333/+0.0670/+0.0497 (share dAUC1/G+P 1.016/0.983/0.999).
  G+E - G: +0.0034 [-0.0047,0.0113]/+0.0191/+0.0230. Kd beyond G+W +0.0048/+0.0123/+0.0002. W beyond G+Kd ~0.
  Wds +0.033/+0.056/+0.047; GX+WdsVL +0.0044 [0.0007,0.0082]/+0.0050 [-0.0007,0.0117]/+0.0043 [-0.0024,0.0111].
  S+Kf+W - S+Kf +0.020/+0.018/+0.018. W alone 0.905/0.934/0.947 (perm p floor). Grouped CV agrees.
  CTRL/FDR descriptive dAUC1 agree except DQ in CTRL (CI incl. 0).
- Comparators: A*02:01 W alone 0.639 (perm p floor), G+W - G +0.061 [0.027,0.091], W beyond B0+H +0.053. DPB1*04:01 W alone 0.596,
  G+W - G +0.008 [-0.008,0.023], W beyond B0+H +0.041.
- Per-V exploratory: class II 25/26/28 of 38 genes max-T adj p<=0.05; comparators 12/38, 10/38.
- Frozen category: SUPPORTED (I12 reading). Stricter reading FALSE (DR3 dAUC2 CI includes 0) -> would be PARTIALLY SUPPORTED.
- Flags: GCV lambda at LOWER grid bound 25/25 folds for Wc, G+Wc (and S+Kf+W DR3); 11-18/25 for Kd, GX+W (DQ), GX+WdsVL (DQ).
  Permutation noise floor for increments wide (q95 0.016-0.028) but not a valid increment test per frozen plan.
- Artifacts: results/statistics/D28_execution_addendum.md, D28_H10_rawpass_verification.json, D28_H10_results.json (decision block at
  ~line 3369), D28_H10_oof_*.npz; work/statistics/d28_rawpass.py, d28_models.py, d28_summary.py, d28_wdsvl_check.py,
  d28_v0605_check.py, d28_vset.json, d28_withinV_arrays.npz (reusable), d28_stage{A,B}_null_*.npz, d28_rawpass_chunks/.

## D29 (cycle 5) — H12 CTRL vs relatives among negatives. COMPLETED ~16 min; frozen plan 21:29:13Z < first outcome use ~21:31:13Z.
- Primary rows CTRL 131 (y=0) vs FDR 433 (y=1); SDR descriptive only. T1D rows excluded from all fits. Kc in inherited engine,
  R=10x5. P1 null within age x sex x depth cells (P=1000); P2 null within HLA stratum x age band (P=1000).
- P1 Kc over B0: 0.764 -> 0.779, dAUC +0.0153 [-0.0000, 0.0305], p 0.003 (null q95 0.0016).
  P2 Kc beyond B0+H: -0.0019 [-0.0059,0.0022], p 0.53. S1 beyond B0+Hx +0.0001, p 0.11. S2a imprint I over B0 +0.030 [0.007,0.053]
  p 0.001; S2b Kc beyond B0+I -0.0017 p 0.38. S3a H over B0 +0.041 [0.0085,0.071] p 0.001.
  Attenuation A_H 1.12 [0.55,2.70]; A_Hx 0.99 (Hx baseline overfits). Imprint share 1.97 [0.14,6.48] (unstable).
- Frozen category: G2 "Detected and HLA-attenuated - corroborates genetic-background reading". Modifiers: AGE "not explained by FDR
  age bimodality" (R1 adults 118 vs 283: +0.0222 [0.0021,0.0410], p 0.002; conditional -0.0025); DEPENDENCE "not dependence-sensitive"
  (R3 grouped CV +0.0157; only 13 rows grouped -> weak check). R2 richer base +0.0282. Pooled CTRL vs FDR+SDR +0.0116 [-0.0032,0.026].
  CTRL vs SDR +0.0056 (descriptive); H does not separate SDR from CTRL.
- Optional Kexp (multi-template) marginal -0.0016 p 0.91 -> does not explain D23 asymmetry for that compartment.
- Post-hoc DEV-2 direction check (saved cycle-1 T1D OOF scores; no new T1D fit): FDR score higher than CTRL on Kc part of T1D score
  AUC 0.599 [0.542,0.652] p 0.0002; after B0 0.597; after B0+H 0.504 p 0.25; SDR 0.470. CAUTION: probands sit in T1D training rows.
  DEV-3 ratios: Kc gain/H gain 0.37 (H12) vs 0.80 (T1D). DEV-4..6: fold seeds set in code; Kexp on B0e; imprint inner folds outcome-free.
- Specialist suggests Reviewer weigh "corroborates" vs "consistent with".
- Artifacts: results/statistics/D29_frozen_plan.md, D29_key_results_and_deviations.json, D29_primary_results.json, D29_timing_unit.json,
  D29_robustness_results.json, D29_verify.json, D29_optional_Kexp_results.json, D29_posthoc_direction_results.json;
  work/statistics/d29_common.py, d29_main.py, d29_robust.py, d29_verify.py, d29_optional_cexp.py, d29_posthoc_direction.py,
  d29_summary.py, d29_inspect_d03oof.py, d29_primary_oof.npz.
