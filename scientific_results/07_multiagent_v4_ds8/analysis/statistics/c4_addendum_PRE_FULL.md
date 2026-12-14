# C4 addendum, written BEFORE full mode (post-freeze sensitivity analysis)

Delegation D10 (cumulative), cycle 4, Statistics (continuation of interrupted D9). Written at 2026-12-05T15:36:48Z
(UTC, from `date -u`).
Status at writing: NO real-label cycle-4 statistic has been computed. c4_analysis.py has run only in labelfree mode
(c4_analysis_labelfree.log). Before writing this file, I ran one LABEL-FREE feasibility check
(work/statistics/c4_addendum_lfcheck.py, log c4_addendum_lfcheck.log). It uses no labels or metadata.

**This addendum does NOT change** the frozen primary endpoint, the M0-M3 covariates, the decision categories, the 0.5B
rule, the robustness qualifier set (SENS1, SENS7, SENS8, SENS9), the secondary BH family of 8, or the exploratory
families X1-X4. Everything below is a POST-FREEZE SENSITIVITY ANALYSIS. It is descriptive and carries no confirmatory
weight.

## Code review outcome (before full mode)
I checked the full-mode block of c4_analysis.py (lines 284-599) and the helpers in c1x_common.py (load_all, rcs_basis,
age_knots, ols_hc3, bh) against c4_plan_FROZEN.md:
- primary endpoint;
- M0-M3, which match the c1x_posthoc2 covsets;
- HC3 and t-based CIs;
- the category function;
- the secondary family (8 members, BH);
- SENS1-SENS11 and the qualifier set;
- X1 to X4, including the bootstrap design.
I found no deviation from the plan that would change any number. One cosmetic issue: in c4_effects.tsv, rows with
family "sensitivity" carry the sensitivity name in the cells, reference and subset columns. It is left as is and
documented.
The addendum below needs a new script, c4_analysis_r1.py. It is a verbatim copy of c4_analysis.py with these changes:
(a) the log file name is c4_analysis_r1_{mode}.log;
(b) the block below is appended after X3 and before outputs. Its rows go to c4_effects.tsv (family
"addendum_DS_POSTFREEZE") and to c4_summary.json (key "addendum_DS_POSTFREEZE");
(c) the summary JSON records the script name.
c4_analysis.py itself is not modified.

## A1. Fixed-weight (direct-standardisation, DS) within-cell deviation (reviewer D7 point i)
Rationale. The primary d_r = sum_c w_rc (p_rc - pi_c) uses the repertoire's own residue weights w_rc = M_rc/M_r. If
within-cell deviations vary systematically across cells, a label-associated change in usage (w_rc) can move d even if
no cell is shifted by label. The label-free data show corr(e, d) = +0.15 (c4_analysis_labelfree.log), so this route is
plausible. A DS estimator gives every repertoire the same label-free cell weights, so usage cannot re-enter through
the weights.

Definition (VJL cells as in the primary analysis; LOO reference pi_c^(-r) as in the primary analysis; label-free):
- Standard weights w*_c = pooled residue share of cell c over all 908 repertoires (M_c / sum M_c).
- DS-core (lead addendum readout). The cell set K = VJL cells with >= 1 junction in ALL 908 repertoires: 1423 cells,
  59.6% of pooled residues, per-repertoire coverage 0.52-0.72. All are eligible, since pooled n >= 6890.
  Every repertoire uses the identical cell set and the identical weights.
  - f_DS,r = sum_{c in K} w*_c p_rc / sum_K w*_c;
  - e_DS,r = sum_K w*_c pi_c^(-r) / sum_K w*_c, which is near-constant and varies only through LOO;
  - d_DS,r = f_DS,r - e_DS,r.
- DS-support (coverage complement). The same formulas over the repertoire's own non-empty cells that pass the primary
  eligibility rule (n_c^(-r) >= 20), with the weights renormalised per repertoire. Its median standard-weight mass is
  0.976. Usage can still re-enter weakly through the presence pattern of rare cells.
- Scaling: divide by s_f (the cycle-1 SD), the same unit as the primary.
- Models: OLS with HC3 and t 95% CI, at M0, M1 and M2 (M2 is the readout), on all 908 repertoires. I report the label
  effects on f_DS, e_DS and d_DS. Additivity holds exactly.

Pre-specified descriptive reading for DS-core at M2 (B and 0.5B are the primary analysis's beta(f*) at M2):
- "fixed-weight within-cell shift": the d_DS CI lower bound is > 0;
- "fixed-weight shift below 0.5B": the CI includes 0 AND the upper bound is < 0.5B;
- "fixed-weight opposite": the upper bound is < 0;
- "indeterminate": any other result.
If this reading disagrees with the primary category's statement about the within-cell component, the report says that
the decomposition is sensitive to the weighting scheme. The primary category is NOT changed.
DS-support gets the same reading, reported alongside. Neither enters the robustness qualifier.

## Points ii and iii (no new analysis)
- ii. Trimming moves germline-encoded residues within a V x J x L cell. No germline reference is available offline. The
  frozen X2 positional profiles (anchored at C and at the end) and the V-flank / central / J-flank zone summaries are
  the planned partial check. A within-cell deviation can still reflect a label difference in trimming or N-addition
  rather than "intrinsic" selection. This is stated as an interpretive limitation and is not tested.
- iii. Informativeness margin. The frozen 0.5B rule is the margin. As a REPORTING addition (arithmetic on frozen
  outputs, no new test) I state the primary beta_d CI upper bound as a fraction of B.

## Resources
A1 reuses the cached VJL aggregate, so it adds < 200 MB beyond the label-free stage (peak 3.0 GB). The run is
single-shot, in the foreground.
