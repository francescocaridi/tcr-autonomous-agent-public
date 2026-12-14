# D33 reviewer report on D29 (H12) — archived verbatim by Coordinator
Run 20261212T022500Z_ma_scientific_11687; tcr-ma-reviewer; attempt 33/35; COMPLETED (22 tool uses, ~8.8 min).
Report text below is the reviewer's final message, unchanged.

---

# D33 review of D29 (H12: CTRL vs FDR among label-negative repertoires)

## 1. Files and evidence actually inspected
- `/workspace/work/coordination/state_continuation_20261212T022500Z_ma_scientific_11687.md`, lines 1-88 (whole file). Also `/workspace/work/coordination/state_continuation_20261211T211459Z_ma_scientific_7456.md`, lines 76-87 (the H7b limitation).
- `/workspace/results/statistics/D29_frozen_plan.md`, lines 1-86 (full).
- `/workspace/results/coordination/D27_D28_D29_statistics_handback_archive.md`, lines 56-79.
- Full reads of `/workspace/work/statistics/d29_common.py` (1-139), `d29_main.py` (1-118), `d29_robust.py` (1-146) and `d29_posthoc_direction.py` (1-52).
- `/workspace/results/statistics/D29_key_results_and_deviations.json`, lines 1-683 (read in four parts, so the whole file).
- `/workspace/results/statistics/D29_verify.json` (full).
- Targeted Grep/Read of inherited engines:
  - `d08_common.py`: line 63, lines 127-134 (KmerBlock), and the headers of make_Z, strat_perms and make_folds.
  - `d14_common.py`: lines 161-215 of run_engine2, plus the headers of hla_strata and summarize.
- `/workspace/results/biology/D26_interpretation_and_cycle5_options.md`, lines 97-121 and 241-256.
- **Not inspected:** `D29_primary_results.json`, `D29_robustness_results.json` and `D29_posthoc_direction_results.json` (I used the mirrored values in the key-results JSON). Also not read: `d29_verify.py`, `d29_optional_cexp.py`, `d29_summary.py`, `d29_inspect_d03oof.py`, all `.npz` arrays, the bodies of make_Z, resid_gram and boot_auc, and the D03 OOF file.

## 2. Confirmed vs suspected errors

**Confirmed computational or leakage errors: none found.** Each leakage question was checked against the code:
- **T1D rows are excluded everywhere.** `select_rows` (d29_common.py:43-52) keeps only `label_positive == False` and asserts that every kept row has T1D label 0. `load()` sets `D["y"]=None` (line 39). D29_verify.json confirms `rows_all_label_negative: true` and groups CTRL 131 / FDR 433.
- **study_group defines the outcome only.** It is used just to build y inside the negative rows (line 51). `D["group"]` appears nowhere else in d08_common (Grep: line 63 only) and not at all in d14_common.
- **Preprocessing is in-fold.**
  - KmerBlock (d08:127-134): log-proportions are computed per row, the median filter uses `rows[tr]`, and standardisation uses `tr`.
  - Z matrices are rebuilt per fold from `tr` (d14:180-185).
  - Tuning is selected per column (d14:213), so every permuted column is re-tuned.
- **Imprint score I is outcome-free and in-fold** (d29_common.py:96-119). Its target is the HLA marker. It is fitted only on inner-training rows with known marker status. Outer test rows are never fitted. The inner KFold is unstratified (DEV-6). Computing I once and reusing it across null columns is valid because it does not use the outcome.
- **Transductive but label-free steps** (Hrich >=10-carrier filter, depth tertiles) are computed over the 564 analysis rows. This is acceptable and affects only Hx and the permutation cells.
- **The decision rule is coded exactly as frozen** (d29_main.py:89-96 vs plan section 6). G2 requires:
  - p(P1) <= 0.05 (observed 0.003)
  - point dAUC >= 0.010 (observed 0.0153)
  - point A_H >= 0.5 (observed 1.12)
  - p(P2) > 0.05 (observed 0.53)

  The frozen rule does **not** require the P1 confidence interval to exclude 0, so G2 was applied correctly.
- **Timeline is consistent.** Plan mtime 21:29:13Z, as recorded by the specialist (I could not stat the file myself). Then: timing unit about 21:31:13-21:31:32, primary run 21:31:42-21:34:26, post-hoc work from 21:40:25. DEV-1 to DEV-6 match what the code does, and I found no undocumented deviations.

**Confirmed reporting issues (not computational errors):**
- **C1. The P1 bootstrap CI includes 0.** `boot_P1_frac_le_0 = 0.026`, which is above 2.5%, so the "-0.0000" lower bound is a small negative number. Only the point estimate meets the 0.010 magnitude threshold, so the data do not resolve G2 against G4's "detectable but small".
- **C2. The A_H interval [0.55, 2.70] is unreliable.** It is a ratio, and 2.6% of the bootstrap denominators are <= 0, so the lower percentile falls in the ill-defined region. The imprint-share interval [0.14, 6.48] is unstable for the same reason.
- **C3. The DEPENDENCE flag overstates robustness.** "Not dependence-sensitive" is the mechanical output of the frozen rule (R3 ratio 1.03), but R3 grouped only 13 rows in 6 components. It is nearly uninformative.

**Suspected risks (unverified):**
- **S1. Family clustering among FDR** (no family IDs). Both permutation nulls, PA and PB, treat repertoires as exchangeable within cells. Under clustering, random CV can let a model "recognise" relatives across folds, and permutation breaks that alignment. So p = 0.003 is optimistic for **both** an association claim and a new-family generalisation claim, by an unknown amount.
  - The null is already heavy-tailed: mean -0.0009, sd 0.0021, q95 0.0016, maximum 0.020, and 2 of 1,000 nulls reached the observed 0.0153 (D29_verify.json).
  - R3 (13 rows) and the post-hoc R3b (186 rows, 35 HLA-similarity groups, dAUC +0.0146) only show the **point estimate** is stable under weak proxies. Neither tests the p-value, and HLA similarity is not family membership (parent-child pairs are missed).
  - Mitigation: P2 ~ 0 makes substantial family "recognition" through non-HLA shared features unlikely.
- **S2. Mechanism behind the HLA attenuation.** H includes unknown/all-empty indicators, and these differ by group: unknown stratum 15/131 CTRL vs 74/433 FDR; all-empty 4 vs 19. Attenuation could therefore partly absorb a recruitment/typing artefact. This is largely countered by S2b: Kc adds nothing beyond its own HLA-imprint projection I (-0.0017), and I carries no missingness indicators.
- **S3. Family leakage in DEV-2** (see 4d).

## 3. Unverified computations
I reproduced nothing; I have read-only tools. All numbers come from the JSON files. The specialist's `d29_verify.py` recomputes P1/P2 from saved OOF arrays (maximum difference 1.4e-16), but that is an internal consistency check, not independent replication.

Not verified:
- that the B0 spline knots are fitted in-fold (inherited; reviewed in D20/D23);
- that the D03 OOF arrays are truly out-of-fold, and the "M2_B0+Kc" naming used by DEV-2;
- the Kexp script;
- the plan file mtime.

## 4. Unsupported or over-stated claims
- **a. "Corroborates the genetic-background reading on an independent contrast."** This is over-stated in three ways.
  - The contrast is independent in outcome but not in data or mechanism. The same CTRL/FDR rows were the negative class in cycle 1, and the result was largely predictable beforehand: FDR are enriched for HLA risk alleles (D02, read before freezing), Kc imputes HLA markers with AUC 0.91-0.96, and H alone gives +0.041.
  - What H12 adds is a consistency check that a contrast with no diagnosed disease reproduces the "marginal gain that is removed by HLA" pattern. The more informative part is the null residual (P2, S2b), which argues against a sizeable Kc-borne household, processing or batch component in this contrast, unless that component is correlated with HLA at the individual level (e.g. ancestry).
  - "Consistent with, and supportive of, an HLA-linked component" is warranted. "Corroborates that the T1D k-mer signal is a genetic-background readout" is not.
- **b. What H12 licenses about T1D.** It shows that HLA risk enrichment alone is **sufficient** to produce an HLA-attenuated Kc separation. It cannot exclude a disease-pathway component:
  - HLA conditioning cannot separate genotype-shaped composition from HLA-restricted disease responses.
  - FDR may include individuals with unmeasured preclinical autoimmunity.
  - The cycle-1 T1D residual under B0+H was +0.0047 [0.0004, 0.0092].
  - DEV-3 (Kc/H gain ratio 0.37 for H12 vs 0.80 for T1D, against similar I/H ratios of 0.73 vs 0.80) is not inferential and is ambiguous: it fits either lower Kc efficiency at n=564 or extra non-HLA T1D information.
- **c. "HLA-attenuated" (question d).** Unlike H7b, where efficiency loss alone explained the loss of significance, the conditional estimate here sits at its null mean (-0.0019 vs -0.0020). Its CI upper bound (0.0022) is about one-seventh of the marginal estimate, and the conditional test could detect gains above about 0.0016. So this is not simple power loss. But the marginal increment being "attenuated" is itself imprecise (its CI reaches 0). The precise wording is: "not detectable beyond HLA class II markers; the conditional increment is bounded below about 0.002". "Fully explained by HLA" should be avoided.
- **d. DEV-2 direction check.**
  - The cycle-1 scoring models probably include probands of the FDR as T1D positives, so relatives' OOF scores can be pushed up through shared haplotypes. That would inflate the 0.599 AUC.
  - Both family transfer and population-level HLA enrichment run through HLA, so removal after B0+H (0.504) cannot tell them apart.
  - Any T1D score with an HLA component would predict FDR > CTRL.
  - Legitimate conclusion: a post-hoc, descriptive check showing directional alignment, possibly inflated, and non-discriminating.
- **e. The motivating observation is not explained.** The D23 asymmetry that motivated H12 was in the multi-template compartment. That compartment shows no CTRL-vs-FDR separation (Kexp -0.0016 [-0.006, 0.003], p 0.91). So the genetic reading does not explain the D23 asymmetry, and this must accompany the G2 statement.
- **f. Other alternatives (question e).**
  - Age bimodality is adequately addressed: R1 adults give +0.0222 [0.0021, 0.041], p 0.002.
  - Depth and diversity are addressed: the PA cells include depth, and R2 (+0.028 [0.011, 0.048]) and S5 (QC block +0.009, CI includes 0) do not erase the gain.
  - Still viable and untestable: ancestry or recruitment-cohort differences correlated with HLA, and preclinical autoimmunity in FDR.

## 5. Minimum necessary corrections
**(i) Wording the Coordinator can adopt directly:**
- Report the P1 CI as "includes 0 (lower bound ~ 0)".
- Present A_H as a point estimate (1.12), and flag the ratio CI as unstable.
- Replace "not dependence-sensitive" with "dependence untested for the p-value; point estimate unchanged under weak grouping proxies (R3: 13 rows; post-hoc R3b: 186 rows)".
- Keep the frozen label G2 but qualify its interpretation as "consistent with" (see section 7).
- Carry the Kexp non-replication of the D23 asymmetry.
- Label DEV-2 and DEV-3 as post-hoc and non-discriminating.

**(ii) Recomputation: none required.** Optionally, a paired bootstrap CI of (marginal - conditional) could be computed from the saved `boot_dAUC_marg` and `boot_dAUC_H` arrays in `/workspace/work/statistics/d29_primary_oof.npz`. It would firm up the attenuation statement but **cannot change the frozen category**, which the frozen rule fixes as G2. No confirmed error meets the DEC-14 trigger for replacing D35.

## 6. Proportionality
The analysis is valid and proportionate for a narrow, repertoire-level association claim. Its pre-specification, outcome-free imprint, in-fold pipeline, matched nulls and age/diversity robustness checks are good practice. Family-ID-based inference is impossible with these data and should not be demanded; it belongs in the limitations, not in a redo. The weaknesses are low severity (the result was largely predictable), an imprecise effect size, and untested dependence. These make the result weakly informative about T1D mechanism, not invalid.

## 7. Verdict
**Accept with qualification and revise wording. No redo is needed.**

Recommended wording of the H12 result:
> "H12 (D29, frozen plan, reviewed D33). Among label-negative repertoires (T1D rows excluded; study group used only to define the outcome), central 3-mer composition added a small increment over an age/sex/depth baseline in separating first-degree relatives (n=433) from unrelated controls (n=131): dAUC +0.015 (bootstrap 95% CI -0.000 to 0.031; within-cell permutation p = 0.003 under repertoire exchangeability, which unobserved family clustering among relatives may make optimistic). The increment was not detectable beyond seven HLA class II carrier markers (-0.002 [-0.006, 0.002], p = 0.53) or beyond the composition's own HLA-imprint scores (-0.002), whereas HLA markers themselves separated the groups (+0.041). The pattern held in adults (+0.022 [0.002, 0.041]) and with diversity proxies, and the point estimate was unchanged under weak relatedness-grouping proxies. Frozen category G2. Interpretation: the separation is small and is accounted for by HLA class II carrier status. This is consistent with the k-mer composition carrying an HLA-linked genetic-background component, and shows that the HLA-attenuation pattern seen for T1D can arise without diagnosed disease. It does not show that the T1D k-mer signal is exclusively genetic, because HLA conditioning cannot distinguish genotype-shaped composition from HLA-restricted disease responses, relatives may include unmeasured preclinical autoimmunity, and HLA-correlated ancestry or recruitment differences remain possible. The multi-template-compartment asymmetry that motivated H12 was not reproduced (dAUC -0.002, p 0.91). A post-hoc projection onto saved cycle-1 T1D scores (relatives > controls, AUC 0.60, removed by HLA adjustment) is directionally consistent but may be inflated by probands contributing to the scoring models."
