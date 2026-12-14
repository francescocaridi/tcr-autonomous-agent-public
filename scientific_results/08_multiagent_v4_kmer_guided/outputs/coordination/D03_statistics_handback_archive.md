# D03 Statistics hand-back (archived by Coordinator because Statistics reported .md narrative restrictions, DEV-3)

Condensed from tcr-ma-statistics D03 final message (2026-12-10). Interpretation statements below are Statistics' ORIGINAL
wording; the Reviewer (D04) rejected "HLA imprint rather than disease-state structure" — see corrected wording in
/workspace/work/coordination/state.md section 4 and results/coordination/D04_reviewer_report_cycle1.md.

- Frozen plan results/statistics/D03_frozen_plan.md (21:49 CET) written before real-label k-mer runs (first timing run 21:54,
  full run 21:57). Engine: kernel ridge on 0/1 labels with unpenalised covariate block; in-fold filter (median count>=5),
  standardisation, spline knots, residualisation, GCV lambda/theta; nulls re-run tuning per null vector. Engine matched primal
  ridge to 1e-14 (d03_engine_test.py); OOF AUC recomputed with sklearn agreed to 2e-16 (d03_verify.py) — printed only, not saved.
- 10x5 CV; 1000 within-strata (age band x sex x depth tertile) perms; 1000 unrestricted; 500+500 parametric bootstrap.
- AUCs: B0 0.774; K-only 0.757; B0+K 0.813; B0+HLA 0.822; B0+HLA+K 0.827; B0+S 0.809; B0+S+K 0.818; B0+S2 0.816; B0+S2+K 0.818.
- dAUC B0+K vs B0 0.039 [0.027-0.053] p<=0.001; HLA-cond 0.0047 [0.0004-0.0092] p<=0.002; K beyond S 0.0091; beyond S2 0.0025;
  flank over B0 0.021; central beyond flank 0.017; flank beyond central -0.0006.
- Sensitivity: vs CTRL 0.054, FDR 0.031, SDR 0.074 (all-neg model); refit T1D vs CTRL 0.043 (p<=0.005), vs FDR 0.018, age<20
  0.080 (B0 0.640); grouped CV HLA-identical 0.0388; thinned 0.030; logistic 0.047.
- Positive control (negatives; K-only): DRB1*03 0.942, DRB1*04 0.961, DQB1*06:02 0.966.
- Per-3-mer (central 5118): marginal 1906 BH / 456 FWER; conditional B0 62 BH / 6 FWER (YSY, YLT, LYS, GLT, WTG, GYL);
  conditional B0+HLA 0. Flank (2812): 385/114; 15/7; 0.
- Post-hoc (DEV-1): A1 CTRL-only positive control 0.88/0.88/0.94; A2 HLA-conditional increment within subsets ~0;
  A3 50-col class II design -> K increment -0.0011. DEV-2 additions to per-k-mer script; DEV-4 grouped CV stratified on label.
- Artifacts: results/statistics/D03_*; code work/statistics/d03_*.py; nulls work/statistics/d03_main_null_auc_matrices.npz.
