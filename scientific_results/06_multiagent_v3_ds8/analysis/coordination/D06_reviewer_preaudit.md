# D06 — tcr-ma-reviewer — pre-result audit (returned text, saved verbatim-in-substance by coordinator)

Delegation D06, cycle 1, session 2. Reviewer had read-only tools; no computation executed or reproduced.
Reviewer reported it did NOT open d03_out/, d05_out/ or any results files; no d05 scripts existed when it checked.

## Verdict
No blocking error found. D05 results can be interpreted as planned WITH QUALIFICATIONS. C1 tests "beyond the 108 cells
(+ C2 adjustment set)", not "beyond age/HLA/depth" in general.

## Files inspected
protocol; D02 report; D01 (lines 180–309 + grep); d02_core.py, d03_common.py, d03_real.py, d03_null.py,
d02_metadata_hla.py, d02_build_index.py, d02_pair_check.py; d02_profile_pass.py (grep); d02_out/index_summary.json;
covariates.tsv header (age column grep: no NaN).

## Leakage: none found
- fold_stats (d02_core L177–204) uses only ytr=(y==1)&train; one_cv (d03_common L114–124) writes test-index scores only.
- Global incidence ≥5 index is label-blind; training incidence ≤ global incidence, so no fold-selectable row is lost.
- Cells, depth tertiles, age knots, HLA strata, pseudo-families label-free (all-908 unsupervised; acceptable).
  Disclose: cell resolution chosen after seeing per-cell label counts (D02 §2.6 item 4; no TCR data).
- MINOR (confirmed): in null runs, metrics() L184–187 builds CTRL/FDR/SDR subsets from TRUE study group with PERMUTED labels;
  null M2/C4 values are not valid null references — must not produce p-values.

## Statistical correctness: formulas check out
Fisher hypergeom.sf(a−1,…) = P(X≥a); CMH U, V and one-sided continuity correction correct; O/E per spec; AUC, stratified
AUC ties OK; RCS Harrell parameterisation correct; Holm(2) thresholds 0.025/0.05. Permutation p / Holm / decision logic
were NOT in D03 code → any D05 implementation is unchecked.

## Issues
- I-1 MATERIAL (mechanism confirmed, size unknown): residual within-cell confounding (finer HLA incl. class I/DP/subtypes;
  continuous age in wide bands; sex; unmeasured CMV/EBV) → C1 could be anti-conservative. C2 lacks class I/DP/finer
  alleles. Fix: C2 sensitivity with full common-allele block (penalised/PCs); extend D1 to all alleles; permutation p
  would need re-run with saved null scores.
- I-2 MATERIAL (suspected alternative): O/E calibrates depth only; less clonal/younger T1D repertoires may show more public
  hits for ANY public set → positive C1 could be architecture (H4) not specific clonotypes (H3). Checks: label-free
  incidence-matched random public-set negative-control burden; C2 adjusted for public fraction and clonality.
- I-3 MATERIAL for sequence-level: CMH normal approx anti-conservative in sparse cells (e.g. 5 carriers each sole T1D in
  cell, π=0.2: Z=3.91 selected, exact p≈3e-4). C1 still valid (null re-runs same selection); CMH-arm q-values
  miscalibrated; D02 claim that a single family cannot create a selected clonotype does not hold for Arm C.
  Fix: exact/MC within-cell p for reported hits; calibrate BH discovery counts with 20–50 within-cell permutations.
- I-4 MATERIAL (interpretation): null mean ≈0.47–0.49 (CV selection bias); report raw AUC next to "effect".
- I-5 MATERIAL if C1 positive: S1 not implemented in D03.
- I-6 MINOR: MC precision; report Clopper–Pearson; extend B if Holm-relevant p in 0.01–0.10. Seed reuse is fine.
- I-7 MINOR: T1D–FDR within-cell pairs likely enriched for siblings (overmatching → toward null); undetected affected
  sibling pairs slightly anti-conservative; S4 removes only 15 detected groups.
- I-8 MINOR: C2 LRT two-sided (+OR>1 → one-sided 0.025) — keep pre-specified; Newton without step-halving / NaN pass-through
  — check null records; StratifiedGroupKFold shuffle behaviour — check per-fold class balance; bootstrap CIs ignore CV
  dependence; stale d02_core.score(); record code hash for resumable nulls.

## Claims the design cannot support
HLA-independent signal (only coarse DR/DQ conditioned; mediation vs confounding not separable); M1 vs 0.83 as T1D-specific
evidence; specific-clonotype burden without I-2 check; antigen specificity/mechanism/causality (post-onset samples);
validated sequence hits; generalisation/novelty (possible Rawat 2026 overlap); FDR as disease-free; H2 gradient as genetic
mediation; support from CTRL-only pairs or non-primary α; negative C1 as absence of signal (detectable ≳0.06).
