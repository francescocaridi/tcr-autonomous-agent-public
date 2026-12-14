# D35 reviewer report on D24-A1 (E18) and D27 (A2, A4, H7b) — archived verbatim by Coordinator
Run 20261212T022500Z_ma_scientific_11687; tcr-ma-reviewer; attempt 35/35 (FINAL delegation); COMPLETED (23 tool uses, ~7.9 min).
Report text below is the reviewer's final message, unchanged (ASCII substitutions for a few typographic symbols only).

---

I found no critical errors and nothing needs to be redone. All four items are valid analyses. E18 is informative for its narrow question. A2, A4 and the primary H7b design are valid but weakly informative, so the wording needs qualifying. I found one small factual error in the D27 handback.

## 1. Files and evidence inspected

- `/workspace/work/coordination/state_continuation_20261212T022500Z_ma_scientific_11687.md` lines 1-64 (sections R, 0-4).
- `/workspace/results/statistics/D24_frozen_plan.md` lines 1-106 (full).
- `/workspace/results/statistics/D27_continuation_addendum.md` lines 1-76 (full).
- `/workspace/results/coordination/D27_D28_D29_statistics_handback_archive.md` lines 1-32.
- `/workspace/work/statistics/d24_a1_e18.py` lines 1-74 (full), and `/workspace/work/statistics/d08_common.py` lines 55, 84-106 (how the singleton subsample is built).
- `/workspace/results/statistics/D24_A1_E18_results.json` lines 1-273 (full).
- `/workspace/work/statistics/d27_a2_a4.py` lines 1-201 (full), and `/workspace/results/statistics/D27_A2_A4_results.json` (Grep of the key fields; lines 2-309 and 316-425).
- `/workspace/work/statistics/d24_common.py` lines 1-126, `/workspace/work/statistics/d27_h7b.py` lines 1-190 and `/workspace/work/statistics/d27_h7b_summarize.py` lines 1-208 (all full).
- `/workspace/results/statistics/D27_H7b_results.json`: Grep of the decision, reproduction, HVVW and PC-H fields (lines 6-1038), plus a read of lines 216-222 and 1022-1041.
- `/workspace/results/coordination/D23_reviewer_report_D08.md` line 26 (Grep). `/workspace/results/statistics/D08_key_results_and_deviations.json` lines 30-37 and `D08_H6_main_results.json` lines 582-606 (Grep, to check the source of the "+0.003" figure). 7456 state Grep for plan timing (lines 17-18, 75).
- I did not inspect: `run_engine`, `summarize_pair` or the bootstrap functions in d08_common (reviewed in D23), the layout of the saved null npz files, how the D14 within-cell permutation is defined, or file modification times (I have no shell).

## 2. Confirmed vs suspected errors

**Confirmed (minor)**
- **C1. Handback miscount for A4.** The handback says "5/10 repeats M3-M1 exactly 0". `D27_A2_A4_results.json` lines 337-413 show M3-M1 = 0.0 in **6/10** repeats (r0, r4, r6, r7, r8, r9). The k-mer block was inactive in all folds in 5/10 repeats; r8 had an active fold but M3-M1 was still 0. This is a reporting error only; the conclusion does not change.
- **C2. Undocumented trivial deviation.** Addendum section 3 says "1 BLAS thread", but `d27_h7b.py` line 12 sets 2 threads. The JSON records "BLAS 2 threads" yet says "deviations: none". It has no effect: all 12 D13 tail cells reproduce exactly.
- **C3. Plan overstates what the pseudo-HLA reference does.** The plan says the pseudo-HLA assignment "breaks any link between HLA group and repertoire content". In `d24_common.py` lines 117-126 the group is only shuffled within (base stratum x label) keys. Rows that are alone in their key keep their real group, and each key's set of HLA groups is kept, so HLA-content association between keys survives. This matters most for D1, because base_D has 121 cells, about 3.8 rows per key on average. The effect is to pull the pseudo distribution toward the real-HLA value, which makes the test less able to show attribution. It cannot create a false attribution. I did not quantify how large it is.

**Computational checks: no errors found**
- **E18**
  - The singleton subsample is drawn without labels: a multivariate-hypergeometric draw from the templates==1 counts, sized to each repertoire's multi-template total, seed 20261244 (`d08_common.py` lines 105-106).
  - The per-repertoire totals match (JSON line 6, true).
  - E0, E1 and E6 AUCs and the E1 out-of-fold predictions reproduce D08 with a maximum difference of 0 (lines 265-270).
  - It uses the same stratified-permutation columns as D08 B1.
  - Penalty values are not at the grid bounds.
- **A2**: all 8 recomputed unconditional p-values reproduce the saved ones exactly (`reproduces_saved_p` true). This supports the column mapping I could not see directly.
- **H7b**
  - The `category()` function (summarizer lines 119-126) matches plan lines 86-89 word for word.
  - Holm is applied across the 3 attribution p-values as frozen (0.703 / 0.488 / 0.195 -> 0.976 / 0.976 / 0.585). The D1 category is the same with or without Holm.
  - The pseudo-HLA code asserts that the (base, label, group) counts are preserved.
  - p_attr uses TE from 500 permutations for both the real-HLA and the pseudo replicates, as frozen.
- No leakage found. H7b uses only permutation tests; E18 uses out-of-fold predictions; A2 and A4 read only saved outputs. PC-H uses only the aggregate HLA5 case rates.

**Suspected / cannot verify**
- **S1. Timing of the D24 plan.** The E18 run started at 16:30:47Z; the plan is recorded only as "~16:30Z". I could not check the plan file's modification time. Even if A1 turned out to be post-hoc, its category holds under reasonable alternative thresholds (E18-E0 = 0.0154 against a threshold of 0.010), so the impact is small.
- **S2. Possible unsaved D24 H7b runs.** This cannot be determined. The plan text contains only quantities that do not need labels (cell counts, HLA group sizes) and D13 results that were already known, so there is no internal sign of peeking. The D27 addendum (21:28:13Z) precedes A2/A4 (21:29:17Z) and the H7b core run (21:31:02Z). Its choices are mechanical, and the category does not depend on them. Because H7b is declared post-hoc and its primary result is Inconclusive, no confirmatory claim rests on pre-specification. D2's "persists" result should carry this caveat in addition to being hypothesis-generating.

## 3. Unverified computations (read-only)

- I did not reproduce any number myself. All values come from the result JSONs, and the code paths I read are consistent with them.
- I spot-matched the handback numbers against the JSONs: E18; A2 baselines and p-values; A4 rho and conditional p; H7b TE, p_persist, p_attr, pseudo quantiles (D1 q05 -0.428, q95 1.636), HVVW, and the PC-H draws. All match except C1.

## 4. Unsupported or over-stated claims

1. **H7b "Inconclusive (efficiency loss alone can explain loss of significance)" reads one-sidedly.** In D1, efficiency loss alone removes about 2/3 of the standardised excess (pseudo mean 0.70 vs base 2.08).
   - If HLA explained the excess completely, TE_D1 would follow its own permutation null. That null has q95 1.38, so it is roughly 0 +/- 0.8.
   - To reach p_attr <= 0.05, TE_D1 must fall below the pseudo q05 of -0.43. My approximation (not computed) puts the chance of that under complete attribution at about 0.25-0.3.
   - PC-H shows this directly. Draw m0 is a purely DR3/DR4-mediated synthetic outcome, yet it gave base TE 1.58 (p 0.033), TE_D1 0.74, pseudo mean 0.30 and p_attr 0.80. That is essentially the observed real-data pattern.
   - So the primary result neither supports nor excludes attribution. It must not be read as evidence against an HLA role.
2. **PC-H "p_attr at floor in 2/5" overstates sensitivity.** Of the two draws with a significant base excess, only one was detected (m1). The other floor draw (m2) had no base excess (TE 0.18, p 0.38).
3. **PC-H post-hoc "DR3/DR4 mediation alone rarely produces that excess" is too strong.** The evidence is 0 of 5 draws (maximum 1.70 vs observed 2.08). The generator uses only coarse DR3/DR4 groups, so finer HLA mediation is not addressed.
4. **D2 "Persists conditional on HLA class II group" needs more context.**
   - D2 is a secondary design that stratifies depth only by n_rows tertiles. D21 showed that part of the excess follows depth (TE 3.77 under base_A vs 2.08 under base_D).
   - D2 persistence (p 0.009) survives Holm across the three persistence p-values (about 0.027). It is still hypothesis-generating and open to residual depth confounding.
   - It is, however, the design where the attribution contrast has room to work (pseudo q05 1.41), and there HLA5 removed no more than the pseudo stratification (2.33 vs 2.41). That counts as weak evidence against substantial DR3/DR4 attribution of the base_A excess.
   - D3 (HLA9) shows a non-significant reduction beyond the pseudo distribution (1.50 vs 2.25, p_attr 0.195).
5. **HVVW "not HLA-specific"** should read "the drop is no larger than expected from efficiency loss". Being at the 55th pseudo percentile neither shows nor excludes an HLA association. HVVW was selected on the same data (winner's curse; the JSON line 526 label is correct) and has only 33 carriers.
6. **E18 "similar"** is not equivalence. E1-E18 is -0.0012 [-0.0090, +0.0063]; the gain ratio is 1.08 [0.60, 2.23].
7. **D20 wording "nominal p most plausibly reflects shrinkage/tuning behaviour"** goes beyond A4.
   - The frozen check is indeterminate: rho is -0.026, so the hypothesised negative coupling was absent. The conditional p is 3/51 = 0.059; one fewer exceedance would have given "refuted".
   - The post-hoc fold-level data support a narrower statement. The +0.00015 mean comes from one repeat (r3 +0.00167; the other nine average about -0.00002). M3-M0 <= 0 in all 10 repeats.
8. **Subgroup reconciliation.** D23's +0.003 [-0.005, 0.010] for FDR (and +0.021 for CTRL) are both R5 subset refits (`D08_key_results_and_deviations.json` line 31), so D23 compared like with like. E18's subgroup figures are a different estimand: the all-data model evaluated on subsets. There E1-E0 is CTRL +0.022 [0.010, 0.034], FDR +0.010 [-0.001, 0.021], SDR +0.030 [0.009, 0.052].
   - The CTRL-FDR gap is smaller on this estimand (0.012 vs 0.018) and the intervals overlap.
   - The difference was never tested, the T1D rows are shared across comparisons, and SDR has only 46 negatives.
   - E18 shows the same subgroup pattern (0.021 / 0.012 / 0.031). Whatever drives the smaller FDR gain is therefore not specific to the multi-template compartment.

## 5. Minimum necessary corrections

**(i) Wording changes:** use the short wordings in section 7, and:
- Correct the A4 count to "M3-M1 exactly 0 in 6/10 repeats (k-mer block inactive in all folds in 5/10)".
- Add "BLAS 2 threads (plan: 1); no effect" to the D27 deviation record.
- Replace "breaks any link" with "breaks the HLA-content link within (base stratum x label) keys only (conservative for attribution)".
- Record that the pre-specification of H7b (and the exact A1 timing) cannot be fully verified, and that the results are treated as exploratory regardless.

**(ii) Recomputation.** None is required. None of the following would change any category; record them as unresolved optional checks.
- (a) Exact sensitivity of the D1 attribution contrast under complete attribution, from saved arrays: the fraction of D1 null TE values (`d27_h7b_core.npz`) below the pseudo q05.
- (b) The fraction of rows whose pseudo group is fixed because their key has one member.
- (c) E18 rerun with 2-3 more singleton-subsample seeds. This would shift E1-E18 by a few thousandths at most, against a 0.005 margin.

## 6. Proportionality

- **E18**: valid and informative for its narrow question (is the compartment special for the marginal 3-mer signal?). Weak as an equivalence statement.
- **A2**: valid but weakly informative. Because rho is about 0, conditioning cannot move the p-values. Condition (ii) cannot discriminate at small p-values, because the conditional floor (1/101) is more than twice the unconditional p of 0.004, so the "2x" branch is met automatically. In practice the check reduces to condition (i) plus agreement with the available permutation nulls.
  - It does detect a generator stronger than reality, below the flag threshold: for the Hx families the real cross-validated baseline sits at about the 8th percentile of the null baselines (0.836 vs mean 0.855), with a generator in-sample AUC of 0.891.
  - It cannot detect a mis-specified HLA coding (wrong alleles or loci, decoding errors) or family dependence. Both would mainly inflate the positive "beyond-H" increments (S|H and Kc|H, p 0.004; D14 M3-M1, p 0.039), not the null E3-E2 result (0.881 pboot / 0.706 stratified permutation).
  - No earlier p-value or wording of record changes.
- **A4**: valid, with low resolution (n = 50). Indeterminate is correctly derived. The post-hoc descriptive data are informative about how fragile the result is.
- **H7b**: valid. The TE statistic and its null, computed under the same stratification, handle discrete and correlated motif statistics correctly, because each permutation jointly permutes labels across all motifs and ties are counted conservatively. Exchangeability within strata is still limited by unmodelled family structure. The primary design was weakly informative by construction. D2 is more informative but confounded by depth. No redo is needed.

## 7. Verdicts and recommended wordings

**E18: accept with qualification.**
> "Post-hoc correction (D24-A1, frozen rule): a depth-matched random sample of singleton central 3-mers gives the same marginal gain over B0e as the multi-template compartment (E18-E0 +0.0154 [0.0065, 0.0240], p = 0.001 at floor; E1-E0 +0.0142 reproduced exactly; E1-E18 -0.0012 [-0.0090, +0.0063]; ratio 1.08 [0.60, 2.23]) -> 'Singletons give a similar marginal gain'. There is no evidence that the multi-template compartment carries compartment-specific marginal information in central 3-mer composition. Equivalence tighter than about +/-0.009 AUC is not shown. With E3-E2 null, H6 is not supported. The result does not attribute the gain to depth or sampling (B0e adjusts both), makes no claim beyond HLA, and says nothing about what templates measure or about antigen specificity. Subgroup gains (descriptive; out-of-fold evaluation subsets) are similar for E1 and E18 (CTRL +0.022/+0.021, FDR +0.010/+0.012, SDR +0.030/+0.031). The smaller FDR gain agrees in direction with the R5 refit (+0.003), but the two are different estimands and the difference was not tested."

**A2: accept with qualification.**
> "Calibration check of the parametric-bootstrap nulls from saved matrices (frozen rule): no p-value was flagged. This is a limited check. Null increments did not depend on generator strength (|rho| <= 0.11), and the pboot results agreed with the available permutation nulls (E3-E2 0.881 / 0.706; D14 M3-M1 0.039 / 0.040). The generators are modestly stronger than the real data (below the flag threshold). Mis-specified HLA coding and family dependence cannot be detected this way; they would mainly affect the positive 'beyond-H' increments. For S|H and Kc|H, condition (ii) is met only mechanically and carries no information. No earlier p-value or wording of record changes."

**A4: accept "indeterminate"; revise the D20 wording.**
> "Frozen shrinkage check: indeterminate (rho -0.026, so the hypothesised coupling was not seen; conditional p 0.059). Post-hoc, descriptive: the k-mer block was active in 6/50 folds; M3-M1 was exactly 0 in 6/10 repeats; the mean +0.00015 comes from a single repeat; M3-M0 <= 0 in every repeat. The nominal p = 0.039 concerns a negligible difference that depends on the CV partition and is consistent with tuning instability. It provides no evidence of HLA-restricted 3-mer structure beyond the HLA-only model."

**H7b: accept the analysis; revise the wording.**
> "Post-hoc exploratory (pre-specification not fully verifiable). The rare-4-mer tail excess (base_D TE 2.08, p 0.007; D13 reproduced exactly) is not significant after also stratifying on DR3/DR4 group (D1 TE 0.78, p 0.16). Real-HLA stratification did not reduce it more than label-margin-matched pseudo-HLA stratification (p_attr 0.70, Holm 0.98) -> Inconclusive. The contrast had little sensitivity: efficiency loss alone removes about 2/3 of the excess, and a purely DR3/DR4-mediated synthetic outcome reproduced the observed pattern (PC-H draw m0, p_attr 0.80). DR3/DR4-group attribution is therefore neither supported nor excluded. Secondary designs with coarse depth tertiles: under base_A x HLA5 the excess persisted (p 0.009) and was reduced no more than by pseudo-HLA (p_attr 0.49); under HLA9, persistence was borderline (p 0.052) with p_attr 0.20. This is hypothesis-generating only, with residual depth confounding possible (D21). HVVW's drop (4.83 -> 3.38) is typical of efficiency loss (descriptive; selected motif). No claim of HLA-independent, T1D-specific, antigen-specific or autoreactive motifs."

The remaining unsupported claims all appear in section 4 with their replacement wording. In short: H6 compartment specificity, depth attribution of any gain, HLA-independence of the rare-motif tail, PC-H "rarely", HVVW "not HLA-specific", and "most plausibly shrinkage" for H8.
