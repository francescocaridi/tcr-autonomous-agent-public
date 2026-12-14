# C4 results: germline-matched (V x J x length) decomposition of the central-CDR3b aromatic shift

Delegation D10 (cumulative), Statistics. It completes cycle 4 (interrupted D9) of investigation 20261205T005502Z_ma_scientific_20929,
continuation run 20261205T152251Z_ma_scientific_28181.
- Plan: work/statistics/c4_plan_FROZEN.md (frozen 2026-12-05T09:42:46Z).
- Addendum: work/statistics/c4_addendum_PRE_FULL.md (2026-12-05T15:36:48Z; written before any real-label cycle-4 statistic).

**Status: EXPLORATORY.** This decomposes an association that was selected on the same data (cycle-1 F1, aromatic_frac_central).
It is at least the fifth look at this feature. It is not independent confirmation and cannot raise the evidential status of
the cycle-1 association.

## 0. Bottom line
- **Decomposition evidence (frozen primary, M2), category INTRINSIC, robust.** Most of the T1D-associated central aromatic
  excess lies within germline-matched V x J x L cells, not in the aromatic content implied by T1D repertoires' usage.
  - beta_d = +0.178 [+0.094, +0.262], against B = +0.215. beta_e = +0.037 [-0.030, +0.105].
  - Share 0.83, bootstrap CI [0.60, 1.19]. All 5 qualifier analyses agree, and so does the post-freeze fixed-weight (DS)
    sensitivity.
- **Caveat, label-free and post hoc.** d is itself strongly linearly predictable from the repertoire's usage profile: R^2 =
  0.76 on the cycle-1 V-gene + J + length fractions, mostly gene-resolved V. This is why cycle 1's linear usage adjustment
  removed the association (+0.018). The excess is "intrinsic" only in the mechanical sense. It is not separable from a
  usage-correlated repertoire state, which also correlates with age and HLA.
- Absolute size: +0.08 percentage points of central residues, on a mean of 8.2% (about 1% relative).

## 1. Executed vs planned; execution status
- **Label-free pass (c4_pass.py).** Done in D9 (908/908 match cycle 1). NOT re-run. The D9 label-free decompositions were
  reproduced identically inside the full run.
- **Code review.** I reviewed the full-mode block and the c1x_common helpers (load_all, rcs_basis, age_knots, ols_hc3, bh)
  against the plan. Checked: primary endpoint, M0-M3 (identical to the c1x_posthoc2 covsets), HC3 and t CIs, the category
  function, the secondary family of 8 with BH, SENS1-11 and the qualifier set, and X1-X4 including the bootstrap design.
  **No deviation or bug that changes any number.** One cosmetic issue is listed in section 12.
- **Full mode.** Run ONCE, as `c4_analysis_r1.py full` (a verbatim copy plus the documented addendum; section 12).
  **Exit status 0:** the tool reported normal completion, and the final statement ran after all outputs were written (the
  log ends "done in 63.9s"). Peak RSS 3024 MB (< 3.5 GB); the plan's estimate (< 1.5 GB) was low.
- **Integrity** (c4_verify_outputs.py/.log): 5/5 outputs present; 0 non-finite values; 60 positional and 908 decomposition
  rows. The PRIMARY entries in the TSV and JSON agree, and the category re-derived from stored numbers is INTRINSIC. BH
  recomputed (max diff 3e-8). An independent lstsq re-estimate of beta_d from the decomp file differs by 4e-10.
- **Post hoc LABEL-FREE reconciliation** (c4_lf_reconcile*.py): run after the full run; uses no labels (section 10).
- Planned but not delivered: nothing.

## 2. PRIMARY decomposition
VJL cells, LOO reference, n_c^(-r) >= 20. Units: s_f = SD of the cycle-1 aromatic fraction (0.00453). OLS + HC3, t 95% CI,
n = 908 (298/610).
| Adjust | beta(f*) = B | beta(e), usage component | beta(d), within-cell | p(d) |
|---|---|---|---|---|
| M0 | +0.669 [+0.539, +0.799] | +0.182 [+0.090, +0.273] | +0.487 [+0.406, +0.569] | 1e-29 |
| M1 | +0.335 [+0.226, +0.443] | +0.044 [-0.019, +0.107] | +0.291 [+0.208, +0.374] | 1e-11 |
| **M2 (primary)** | **+0.215 [+0.102, +0.328]** | **+0.037 [-0.030, +0.105]** | **+0.178 [+0.094, +0.262]** | **3.7e-5** |
| M3 (SENS9) | +0.167 [+0.068, +0.265] | +0.046 [-0.010, +0.102] | +0.121 [+0.047, +0.195] | 0.0013 |
- Additivity is exact (asserted < 1e-9). B reproduces cycle 1 (+0.2147). f* differs from f by at most 2.7e-5, because a median
  of 0.044% of residues are ineligible.
- beta_d in other units: +0.0805 pp; +0.276 SD(d). beta_e = +0.0168 pp.
- **Frozen rule.** The CI lower bound is above 0, and 0.178 >= 0.5B = 0.107. **Category: INTRINSIC.** D9 had expected
  USAGE-MEDIATED (plan section 0), and the frozen criteria produced the opposite reading.
- Margin (reporting addition iii): the beta_d CI as a fraction of a fixed B is [0.44, 1.22]. Its lower end is below 0.5. The
  bootstrap share CI below accounts for the joint variability.

## 3. X4 share
- beta_d / B = 0.827, with percentile bootstrap 95% CI [0.600, 1.194].
- Settings: 2000 resamples of repertoires; anomalous pairs resampled together; seed 20261205; fixed M2 design and fixed
  reference.
- Bootstrap beta_d CI [+0.097, +0.261], close to the HC3 CI. Both assume independent repertoires.

## 4. Robustness qualifier (frozen set; B recomputed in each)
| Analysis | beta_d [95% CI] | beta_e | B | Category |
|---|---|---|---|---|
| SENS1 non-batch (n=780) | +0.177 [+0.085, +0.269] | +0.034 | +0.211 | INTRINSIC |
| SENS7 reference FULL / EQW | +0.177 [+0.093, +0.261] (both) | +0.037 | +0.215 | INTRINSIC (both) |
| SENS8 gene-resolved V | +0.177 [+0.093, +0.261] | +0.033 | +0.210 | INTRINSIC |
| SENS9 M3 | +0.121 [+0.047, +0.195] | +0.046 | +0.167 | INTRINSIC |
**Reading: robust** (5/5 give the primary category).

## 5. Secondary family (M2; BH over 8)
Within-cell classes are in SD units of the cycle-1 central fraction of that class.
| Endpoint | beta [95% CI] | pp | q |
|---|---|---|---|
| S-a AROM e (usage component) | +0.037 [-0.030, +0.105] | +0.017 | 0.28 |
| S-b F within-cell | +0.227 [+0.104, +0.350] | +0.023 | 0.0006 |
| S-c Y within-cell | +0.109 [+0.051, +0.168] | +0.037 | 0.0006 |
| S-d W within-cell | +0.236 [+0.095, +0.376] | +0.020 | 0.0017 |
| S-e ILV within-cell | +0.165 [+0.049, +0.281] | +0.054 | 0.0072 |
| S-f G within-cell | -0.128 [-0.263, +0.007] | -0.065 | 0.073 |
| S-g AROM within VJLD (D-call matched) | +0.175 [+0.093, +0.257] | +0.080 | 0.0002 |
| S-h AROM within VJ (no length) | +0.180 [+0.095, +0.266] | +0.082 | 0.0002 |
- 6/8 have q < 0.05. Within cells, F, Y, W and I/L/V are all higher in T1D, and G tends to be lower. The usage component is
  not distinguishable from 0.
- M0/M1 values are in c4_effects.tsv. They are not tests of record.

## 6. Other sensitivity analyses (primary endpoint; descriptive)
- Comparator subsets (study group defines the subset only): T1D vs CTRL (n=429) M1 +0.380 [+0.248, +0.511], M2 +0.162
  [+0.023, +0.301]; T1D vs FDR (n=731) M1 +0.262 [+0.173, +0.351], M2 +0.198 [+0.108, +0.288].
- SENS4 HLA-complete (n=864) +0.183 [+0.099, +0.267]; SENS5 drop pair members (n=905) +0.178 [+0.094, +0.262]; SENS6
  thresholds >= 1 / >= 500 +0.178 / +0.179; SENS10 rank-INT(d) +0.272 [+0.142, +0.402] SD of INT(d).
- SENS11 age strata (M1): < 18 (n=336) +0.268 [+0.145, +0.391], beta_e +0.004; >= 18 (n=572) +0.301 [+0.185, +0.417],
  beta_e +0.082.
- All of these fall in the INTRINSIC category. They are lower-powered and descriptive.

## 7. Addendum A1: POST-FREEZE fixed-weight (direct-standardisation) sensitivity; descriptive; reviewer D7 point (i)
The same label-free cell weights (pooled residue share) are applied to every repertoire. M2, s_f units.
- **DS-core** (the 1423 VJL cells present in all 908 repertoires; identical support; 59.6% of residues):
  d_DS = +0.188 [+0.105, +0.272], p = 1e-5, with e_DS about 0. Reading: "fixed-weight within-cell shift".
- **DS-support** (each repertoire's own eligible cells, renormalised fixed weights): d_DS = +0.185 [+0.101, +0.270]. Same
  reading.
- Label-free correlation with the primary d: 0.989 (core) and 0.998 (support).
- **The within-cell excess is not an artefact of usage-dependent aggregation weights.**

## 8. X1 usage characterisation (FULL reference, all residues; s_f units)
- Label effect of the usage expectation e^X, M0 / M2: V +0.011 / -0.011; J +0.168 / +0.046; L -0.010 / +0.002;
  VJ +0.173 / +0.035; VJL +0.182 / +0.037; VJLD +0.194 / +0.040. No M2 value differs from 0. The within-cell component at M2
  is +0.17 to +0.23 under every cell definition.
- Label-free R^2(f on e^X): V 0.079, J 0.563, L 0.063, VJ 0.580, VJL 0.595, VJLD 0.618. Within NEG, VJL gives 0.596, against
  0.90 for the cycle-1 linear usage regression (section 10).
- Contributions to beta(e^VJL) = +0.037 at M2: J2-07 +0.042, J1-02 -0.013; L15 +0.012, L14 +0.011; no V context exceeds
  |0.010|. The small usage component is essentially J2-7 (c4_usage_contrib.tsv).

## 9. X2 positional, X3 D/N, and the frozen E2/E3 readings
- **Zones** (within-cell aromatic per residue, M2): V-flank [1,4) +0.002 pp [-0.001, +0.004]; **central +0.080 pp
  [+0.042, +0.118]**; J-flank +0.001 pp [-0.001, +0.002]. ILV: central +0.054 [+0.016, +0.092]; flanks null.
- **Profiles.** 21/60 positions have q < 0.05 (BH over 60).
  - AROM from C: k = 4-10 positive, q < 0.05 (k4 +0.117, k5 +0.092, k8 +0.081 pp per junction).
  - AROM from the end: k' = 4-10 and 13 positive, q < 0.05.
  - Relative to the pooled positional frequency, the excess is about 1-2% at k = 4-8 from C and k' = 5-10 from the end.
  - It is lower where J-germline aromatics dominate: 0.4% at k' = 4 (position L-5, pooled 19%; e.g. the Y of J2-7 SYEQYF and
    J1-2 NYGYTF), and 0.6% / 0.2% at k = 9 / 10 from C.
  - Reading (arithmetic on c4_positional.tsv): **broad across the non-germline core, and relatively weakest at germline
    aromatic positions.**
  - ILV is localised on the V side: k5 +0.101 (q = 0.026) and k6 +0.081 (q = 0.042) from C; k' = 8-11 from the end.
- **X3, relation to frac_D_unknown.** The standardised d rises with frac_D_unknown within NEG (+0.158 [+0.084, +0.232]) and
  within T1D (+0.266 [+0.175, +0.357]), adjusted for M1. beta_d at M2 + frac_D_unknown is +0.170 [+0.089, +0.251] (down 4%).
  Label effect on frac_D_unknown at M2: +0.057 SD [-0.105, +0.219]. PRIMARY - S-g = +0.0023.
- **E2 (frozen descriptive rule): formally MET**, because both conditions hold. Substantively weak: D-call matching removes
  1.3% of beta_d and frac_D_unknown removes 4%. D/N attributes co-vary with d but do not carry the label effect.
- **E3: indeterminate.** S-e is same-signed with q = 0.007, but "focal positional peak" was not operationalised. The aromatic
  profile is broad; ILV is localised at k = 5-6 from C. Biology should judge the relevance; position conventions differ
  between studies.

## 10. Post hoc LABEL-FREE reconciliation with cycle 1 (no labels; c4_lf_reconcile.log, c4_lf_reconcile2.log)
Cycle 1 [D5]: f adjusted for M3 + raw V-gene + J + length fractions (GLF, 77 columns) = +0.018 [-0.039, +0.075].
Label-free R^2 across 908:
| Outcome | ~ GLF | ~ M3 | ~ M3 + GLF |
|---|---|---|---|
| f | 0.898 | 0.708 | 0.932 |
| e (usage-expected) | 1.000 | 0.786 | 1.000 |
| d (within-cell) | **0.760** (adjusted 0.738) | 0.595 | 0.841 |
| d_DS_core | 0.755 | 0.599 | 0.839 |
- Partial R^2 of d on GLF given M3 = 0.61.
- Usage blocks for d: gene-resolved V 0.567, V call-resolution columns 0.096, J 0.273, length bins 0.306.
- d correlates with age (r = -0.46), log rows (+0.13) and frac_D_unknown (+0.29). The HLA block explains R^2 0.23 of d,
  against 0.05 of e.
- **Reading.** e is an exact linear function of usage fractions, so by additivity the label effect on d after M3 + GLF must
  be about the cycle-1 +0.018. This is an arithmetic implication; it was NOT computed, so it is approximate. Mechanically,
  usage explains little of the T1D shift. Statistically, the usage profile predicts the within-cell excess (through V genes,
  not through their germline aromatic content). T1D repertoires lie along a repertoire-level axis on which V-gene usage and
  within-cell aromatic/hydrophobic content co-vary; that axis also correlates with age and HLA.
- Candidates, none tested: HLA- or selection-driven co-shaping (E6/E3); inherited TRB haplotype or within-gene allelic
  variation invisible to gene-level calls; age/thymic output (E5); unmeasured technical factors (E7). The weak prediction by
  call-resolution columns argues against the *measured* pipeline proxies as the main driver.

## 11. Decomposition evidence vs association evidence
- **Association:** the cycle-1 conditional association (B = +0.215 at M2) is reproduced, not re-tested. Its status is
  unchanged: exploratory, selected, and on the same data.
- **Decomposition** (new this cycle): given that association, about 83% (bootstrap 60-119%) is within germline-matched cells.
  It persists under fixed weights, spans F/Y/W and I/L/V, and lies in the non-germline core.
- This says nothing new about causality, independence from unmeasured confounders, or generalisation. "INTRINSIC" names the
  frozen decomposition category. It is not a claim about mechanism, antigen specificity or independence from usage-correlated
  repertoire state.

## 12. Deviations and changes
1. **Executed script.** work/statistics/c4_analysis_r1.py, a verbatim copy of the inherited c4_analysis.py (unchanged).
   Changes, listed in its docstring and the addendum: (a) log name c4_analysis_r1_full.log; (b) the A1 DS block, after X3;
   (c) a script tag in the JSON; (d) two label-free columns (d_DS_core, d_DS_support) in c4_repertoire_decomp.tsv. No
   number-changing bug was found.
2. **Addendum A1.** A post-freeze, pre-full-mode, descriptive sensitivity analysis. It changes neither the primary endpoint,
   the categories, the qualifier set nor the secondary family. A label-free feasibility check preceded it
   (c4_addendum_lfcheck.py/.log).
   - Reviewer point (ii) is treated as a limitation (no germline reference offline). X2 is the partial check.
   - Point (iii): the frozen 0.5B rule is the margin; the CI as a fraction of B is also reported.
3. **Cosmetic.** c4_effects.tsv rows of family "sensitivity" carry the sensitivity name in the cells, reference and subset
   columns.
4. **E3 "focal".** Not operationalised in the plan, so it is reported as indeterminate. No reading was chosen post hoc.
5. **Section 10** is post hoc and label-free, added after the run. It computes no label statistic.

## 13. Limitations
- **Selection history.** At least the fifth look at one selected feature (cycle-1 screen, D5 post hoc, reviewer, D9 plan,
  this run). CIs are nominal and not adjusted across cycles. Hypothesis-generating; no independent confirmation is possible
  in this partition.
- **Independence.** OLS/HC3 and the bootstrap treat repertoires as independent, apart from 3 anomalous pairs. FDR/SDR
  relatives of cases are present, and family IDs are not recoverable. Relatives share HLA, TRB haplotypes, environment and
  possibly processing, and the usage-d coupling (section 10) is exactly such a shared trait. SEs may therefore be
  anti-conservative.
- **HC3.** HC3 may be anti-conservative under clustering, and it is fragile with rank-deficient (pinv) designs and leverage-1
  singleton columns (cycle 1). Agreement between the bootstrap and HC3 does not address clustering.
- **Confounding.** Age: r(d, age) = -0.46, and M0 -> M1 attenuates 0.49 -> 0.29. The effect is present in both age strata,
  but residual confounding is possible. There are no batch IDs; the batch indicator is a proxy. HLA may be a confounder or
  lie on the path.
- **"Within-cell" also absorbs** trimming shifts of germline residues, within-gene allelic variation, and N-addition/trimming
  profiles (point ii). The positional pattern argues against a pure germline-edge artefact but cannot separate selection from
  recombination-level differences.
- **Other.** The bootstrap holds the label-free reference fixed. Composition is incidence-weighted (unique junctions);
  templates are not used as abundance. The effect is tiny in absolute terms, and no contributing TCRs are identified.

## 14. Interpretation for biological review; next step
- **Observation.** The T1D excess of central aromatic residues (and of I/L/V) is located within germline-matched cells and in
  the non-germline core. It is not a mechanical consequence of V/J/length usage. Across repertoires, it co-varies strongly
  with V-gene usage, age and HLA.
- **For Biology.** Weigh HLA-driven thymic selection, hydrophobic-CDR3 / self-reactivity, TRB haplotype, and age/thymic
  output against this "coupled usage-composition axis". Note that the ILV excess sits at k = 5-6 from C.
- **Possible next step.** Pre-specify whether the label effect on d survives conditioning on a *label-free, low-dimensional*
  usage axis: for example, top PCs of usage fractions, or a usage predictor of d fitted within NEG only. That would separate
  "T1D moves along the axis" from "T1D shifts composition beyond it". It would be a further look at the same selected
  feature, and section 10 already suggests the second option will be about 0. The expected gain is modest; a genuinely
  distinct hypothesis may be a better use of the remaining budget.

## 15. Artifacts
- Results, /workspace/results/statistics/: c4_results.md, c4_effects.tsv (141 rows), c4_positional.tsv (60),
  c4_usage_contrib.tsv (238), c4_repertoire_decomp.tsv (908; label-free), c4_summary.json.
- Work, /workspace/work/statistics/: c4_analysis_r1.py with c4_analysis_r1_full.log (the executed run),
  c4_addendum_PRE_FULL.md, c4_addendum_lfcheck.py/.log, c4_verify_outputs.py/.log, c4_lf_reconcile.py/.log,
  c4_lf_reconcile2.py/.log.
- Inherited and unchanged: c4_plan_FROZEN.md, c4_analysis.py, c4_analysis_labelfree.log, c4_pass.py, c4_pass_full.log,
  c4_cache/c4_cells_full.npz.
