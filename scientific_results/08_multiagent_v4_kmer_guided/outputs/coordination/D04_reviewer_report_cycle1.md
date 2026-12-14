# D04 Reviewer report — cycle 1 (archived by Coordinator; reviewer has read-only tools)

Archived from the tcr-ma-reviewer hand-back (2026-12-10). Condensed faithfully; no computational reproduction claimed by the reviewer.

## Files inspected (per reviewer)
State; protocol; D03_frozen_plan.md; D03_key_results_and_deviations.json; D03_main_cv_results.json (incl. per-fold lambda/theta);
D03_main_auc_table.tsv; D03_main_dauc_table.tsv; D03_sensitivity_posctrl_results.json; D03_perkmer_results.json;
D03_perkmer_top_tables.tsv (first 30 rows); D03_posthoc_followup_results.json; D02_audit_report.md; all d03_*.py code;
d02_stream_pass.py lines 85-194; d02_repr/kmer_schema.json; d02_covariates.tsv (partial); logs d03_run_main_full.log, d03_run_sens.log.
Not inspected: .npz nulls/OOF, full per-k-mer TSVs, timing log, rest of D02 build code.

## Overall
No leakage found: k-mer filter, scaling, spline knots, residualisation on Z (pinv(Z[tr])), Gram normalisation and GCV all fit
in training folds (d03_common.py ~95-157, 217, 247-263). GCV and theta are re-selected per null column -> nulls include tuning.
Within-strata permutation correct (185-194). Freedman-Lane max-T algebraically correct (d03_perkmer.py 42-58). K features derive
only from junction_aa.

## Confirmed error
E1 (minor): missing sex stored as "EMPTY" in d02_covariates.tsv, but d03_common.py line 139 tests == "" -> 1 FDR row coded male
in B0 (silent imputation, contrary to frozen plan). Stratification code handles it correctly. Impact negligible; fix in future runs.

## Major concerns (valid computation, interpretation issues)
- M1: HLA-conditional dAUC 0.0047 [0.0004,0.0092], p<=0.002 = "statistically detectable, negligible", not zero. Parametric null
  uses coarse 7-marker HLA, while K encodes HLA more finely, so rejection is expected under pure-HLA explanation. A3 (richer
  HLA, -0.001) is post-hoc, R=5, no null: consistent with, not demonstrating, the explanation. "88% attenuation" compares
  increments on different baselines -> approximate only.
- M2: "0 per-k-mer hits conditional on HLA" is a threshold effect: max |t| 4.63 -> 3.99 vs FWER threshold ~4.37; median |t|
  ratio 0.67; Spearman 0.85 between t-profiles with/without HLA. Attenuation, not elimination (coarse HLA only).
- M3: Non-identifiable explanations for C2: HLA-shaped structure may be on the disease pathway; ancestry/germline background
  (TRBV polymorphisms) correlated with HLA; ascertained design reduces sensitivity to HLA-correlated disease effects; only linear
  repertoire-averaged 3-mers tested (H3 untested).
- M4: Positive control plausible (no leakage route; CTRL-only AUC 0.88/0.88/0.94; lambda at lower grid bound -> possibly
  underestimated), possibly slightly inflated by relatedness/ancestry. Demonstrates sensitivity to large genotype effects
  (dAUC ~0.42) only, NOT to disease effects of 0.005-0.02.
- M5: K beyond S = 0.0091 borderline vs 0.01 cut and statistically detectable; S (V/J, 1-mers, length) adds 0.035 over B0 and
  its HLA mediation is untested. "Central" = junction[4:L-4] includes V- and J-encoded residues -> no N-D-N attribution.
- M6: Residual age confounding bounded (observed 0.039 ~12x null q99 0.0033; HLA conditioning collapses increment, which would
  not remove age/depth/batch proxies) provided HLA carriage is not associated with age/batch (unchecked, cheap check).
  Familial dependence across labels likely biases against discrimination (T1D vs FDR 0.018 < vs CTRL 0.043).

## Minor
Report permutation p-values as floors (<=0.001 P=1000; <=0.002 P=500; <=0.005 P=200). Bootstrap CIs ignore training variability
and familial dependence. Lambda grid bounds hit (positive control, T1D-vs-CTRL) -> widen. Save engine/verify outputs as artifacts.

## Unsupported/overstated claims
1 "HLA imprint rather than disease-state structure" -> supported wording: label information in linear repertoire-averaged central
3-mer composition is largely redundant with class II genotype; no HLA-independent signal of dAUC >~0.005-0.01 detectable at this
sensitivity. 2 "HLA-conditional dAUC ~0". 3 Zero conditional per-k-mer hits as absence. 4 Any N-D-N attribution. 5 S block as
nuisance-only. 6 Positive control as sensitivity evidence for small disease effects.

## Minimum corrections (ranked)
1 (required before relying on C2) wording corrections above. 2 (required) p-value floors + CI limitations.
3 (recommended, cheap) split-half reproducibility of per-k-mer t-profiles conditional on B0+H and B0+Hrich vs within-strata null.
4 (recommended, cheap) HLA mediation of S: B0+H+S vs B0+H; B0+Hrich+S vs B0+Hrich.
5 (optional, cheap) HLA-age and HLA-missingness association among negatives. 6 (minor) fix E1, save verify outputs, widen lambda grid.
No family reconstruction, simulation power gates or nested nulls recommended (disproportionate).

## Verdicts
C1 accept with qualification (label information beyond non-genetic covariates, not disease-state structure).
C2 accept attribution with qualification; reject "rather than disease-state" wording.
C3 accept with qualification (borderline K beyond S; S HLA mediation untested; no N-D-N reading).
C4 accept with qualification (large genotype effects only).
Recommendation: revise (wording + cheap checks 3,4). Cycle 2: distinct hypothesis preferred (sparse carrier-level H3; T1D vs FDR
within HLA strata).
