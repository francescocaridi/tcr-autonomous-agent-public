# D21 reviewer handback (verbatim content; saved by Coordinator)
Run 20261206T014503Z_ma_scientific_35916. Reviewer is read-only; this file is the Coordinator's transcription.

---

# D21 Review: Cycle 5 (C5-1 primary, C5-2 secondary)

**Recommendation: accept, with moderate wording revisions. No computation is required.**

- I found no critical or validity-affecting error.
- The frozen categories were computed as frozen and applied correctly: C5-1 SUPPORTED, PC1 PASS, C5-2 NOT DETECTED.
- Several interpretive statements in c5_results.md go beyond the evidence (section 6). None of the corrections changes a frozen readout.

## 1. Files inspected

**Read in full:**
- c5_plan_FROZEN.md and c5_results.md.
- Scripts: c5r_screen.py, c5r_post.py, c5r_posthoc.py, c5r_inspect.py.
- Logs: c5r_screen_test.log, c5r_screen.log, c5r_post.log, c5r_posthoc.log.
- Pre-freeze design: c5_design_prefreeze.py and .log.
- Result tables: c5_cell_balance.tsv, c5_top_families_EXPLORATORY.tsv, c5_c52_families_EXPLORATORY.tsv.
- D16_reviewer_c3.md.
- c5ax_prespec.md and c5_axis_results.md, read only for chronology and scope; not reviewed on substance.

**Read in part:**
- Protocol lines 52-261 (data contract and sections 4, 5, 5.1, 6).
- Errata addendum (c1c4_errata_addendum_S1S2.md) lines 100-177: section S2 and the status table.
- c5_readouts.json: lines 1-120, plus a search for the N_up_3.719 blocks.
- c1x_common.py: carriage, parse_hla and bh only.

**Not inspected:**
- data_contract_brief.md, c5_fwer_families.tsv, c5_posthoc_vdisplay_batch.json, c5r_posthoc_limit25.log, c5_design_prefreeze.json, c5ax_run.py/.log.
- All cycle-3 artifacts (family build, H1-M outputs) and the c1 summary and relatedness tables.
- File mtimes.

I reproduced no computation.

## 2. What is supported

**Freeze integrity**
- The documented order is: plan 02:02Z, then screen script, then test, then full run.
- The test log prints only dz and variance checks, no counts. It ran after the freeze, so its use of real labels is harmless.
- The screen log shows one uninterrupted run with no "resumed" line.
- Log clock times (03:05-03:13) are consistent with a UTC+1 local clock against the reported 02:05-02:13Z. I could not verify mtimes.

**Pre-freeze tables**
- c5_design_prefreeze.py crosses labels with age, sex and HLA only. Its TCR diagnostics are label-free.
- These tables guided the choice of scheme A and the M0 trimming. There is no plausible route from them to the TCR outcome, so I see no material forking-path risk.
- The real forking path is across cycles: same family set, threshold and direction as cycle 3; at least the sixth look. This is disclosed.
- Cosmetic point: the concurrent C5-3 job computed label contrasts on the aromatic axis d at about 01:58Z, before the freeze. That is a different representation and cannot have informed the FAM_CONV design. The plan's section 0 statement that no real-label cycle-5 TCR statistic existed should be limited to C5-1/C5-2.

**Cells**
- Burden halves come from the label-free total burden, ranked within M0 age strata with ties broken by index (c5r_screen.py:96-102).
- M0 depends only on the T1D age range, a metadata function.
- Within cells, burden is balanced (CMH +0.005; R6 p 0.30).

**Statistic and inference**
- I checked the algebra of the variance assembly (c5r_screen.py:246). It is the exact within-cell finite-population permutation variance of (x − a·w)·ỹ.
- The brute-force log shows max |dz| ≤ 6e-7.
- Permutations shuffle labels within cells with label counts preserved, and the same permutations are used for every family.
- The p-value is (1+#{null ≥ obs})/(B+1), giving p = 0.0150. With B = 2000 the Monte Carlo SE is about 0.003, so p < 0.05 is not a Monte Carlo artefact.
- The maxT adjusted p is computed correctly (c5r_post.py:97-103).
- Seeds match the plan, e.g. 20266306 = SEED5 + 5100.

**Categories, qualifiers and PC1**
- Categories, qualifier text and the PC1 rule are applied exactly as frozen (c5r_post.py:130-142).

**Plug-in FDR and excess**
- The plug-in FDR of 255.4/294 = 0.87 is correctly computed and correctly read: no individual hit is credible.
- The "5-71" range is arithmetic inversion of the null quantiles. It is not a confidence interval for the number of truly associated families (cosmetic).

## 3. Critical errors

None.

## 4. Major concerns

### (a) Primary interpretation (items 2-3)

"Frozen SUPPORTED; weak and not robust" is the right summary. Two qualifiers should be added: the result depends on the cell design, and it is conditional on one rarefaction draw.

The top of the hit list is essentially the same across designs (from c5_top_families_EXPLORATORY.tsv):
- All 25 top-up families have z_S3 ≥ 3.96.
- 23 of 25 have z_S4 ≥ 3.719.

The spread of global p-values (P 0.015, S3 0.17, S4 0.64) therefore comes from families near the threshold and from a null count distribution that changes with the cell design (null means 255, 260 and 285). A single-threshold count is a fragile summary of a weak signal.

**Exchangeability** (suspected, unquantifiable):
- Childhood cells hold FDR/SDR negatives almost exclusively (c5_cell_balance.tsv, CTRL 0-3 per cell).
- A proband and sibling in the same cell are a between-label pair. This attenuates differences, which is conservative.
- Several siblings of one proband are a within-label cluster. This can make the test anti-conservative.
- The excess is 2.25 null SDs, so modest unmodelled within-label dependence could move p across 0.05.
- The sex imbalance (−5.2 percentage points female in T1D) is unlikely to matter.

**Batch:** S2, together with a batch share of 0.172 (at the top of the 20-replicate null range 0.105-0.179), means a contribution from batch-flagged repertoires is not excluded.

### (b) S2 "weakly informative" argument (confirmed reporting flaw; conclusion stands)

The conclusion is sound:
- About 86% of informative repertoires remain; the null SD is 17.
- A heuristic expected excess of about +20 (no simulation) against the observed +1 cannot discriminate.

But the supporting sentence is not diagnostic. The sentence is: "median z falls from 3.91 to 3.63, which is exactly that factor".
- For hits selected on z_P, E[z_sub | z_full] ≈ sqrt(n_sub/n)·z_full whether the hits are signal or pure noise.
- The match to 0.93 is therefore expected under both hypotheses.
- "125/294 hits retained" is likewise non-diagnostic.

### (c) S4 and the HLA characterisation (confirmed mischaracterisation)

They do not really conflict.
- S4's observed count (279) equals S3_adj's (279). Its loss of significance comes from a higher null mean (285 vs 260), not from fewer hits.
- S4 also drops the burden halves. It is not specific to HLA.
- The characterisation among negatives (DQ8 z 1.04, null range −1.42 to 1.31) has low power.
- **Report:** keep the frozen qualifier verbatim, and add "S4 provides no specific evidence of HLA mediation; HLA mediation is neither shown nor excluded."

### (d) The "about 85% age" decomposition

The arithmetic is correct: 1 − 36/240. The construction is comparable: H1-M is a one-cell permutation test with hypergeometric z, the same as S3_un with one stratum. Three problems:
- **Imprecise.** The S3_un excess of +36 has a null SD of 24.7, so the reduction is roughly 65-100%.
- **Not additive.** Excess counts above a threshold under different nulls do not decompose like effects.
- **Not only age.** Age strata also align age-linked factors, including study-group mix and clonality.

**Wording:** "age stratification removes most of the marginal excess count".

### (e) Single rarefaction draw (item 4)

**Validity is not affected.** The draw is label-independent, its seed was fixed in cycle 3, and the permutation test is exact conditional on the draw.

**Robustness is.**
- About 45% of rows are kept, and most rows have 1 template. Presence of the low-occupancy families, which include most top hits, is therefore largely re-randomised by each draw.
- Addendum S2.4 shows the top family's rank depends on a favourable draw.
- How much the aggregate excess varies from draw to draw is unknown. A borderline excess (2.25 SD) could plausibly fall on either side of 0.05 with another draw.

**Proportionality:** a second draw would require rebuilding the families from 93.6M rows. It would be a seventh, unplanned look with no frozen combination rule, and either outcome leaves the conclusion "weak; needs independent data" unchanged. It is not required; state the conditioning in the text. If one is run anyway, declare it as descriptive before running and use the frozen pipeline unchanged.

### (f) V-call resolution as a technical marker (item 5)

This is not supported as a confounder of the aggregate result. The label-free baseline in addendum S2.2/S2.4 shows:
- Family-level "TCRBV20" is the usual call in every repertoire.
- Repertoire-level TRBV20 resolution is 0.879 in T1D vs 0.880 in negatives, and 0.878 vs 0.880 by batch.

Resolution is therefore specific to rows and junctions, not a pipeline marker at repertoire level. The C5-2 families (96-100% family-level calls) match this baseline. The other repertoire-level technical summaries are balanced within cells (batch +0.005, log rarefied rows +0.002). Unmeasured technical factors remain possible and are already stated as a limitation.

**Action:** reword section 10; no check is warranted. Optionally and cosmetically, add the repertoire-level frac_v_family_only to the cell-balance table.

### (g) C5-2 (item 6)

**Step A pooled T1D and negatives (confirmed).**
- c5r_screen.py:113: `("DQ8", M0 & det302, cellAB, car302 ...)`, with labels unused.
- DQ8 carriage is 146/264 in T1D vs 178/544 in negatives.

**Effect of pooling:**
- A family's step-A score contains its T1D effect times the within-cell covariance of DQ8 and T1D, which is positive.
- Selection therefore favours families enriched in T1D carriers and depleted in T1D non-carriers.
- This biases step C toward T1D > NEG, the non-carrier contrast downward, and the interaction toward "carrier-specific".
- Test size under the strict null is unaffected, because S does not depend on carriers' T1D labels.
- The observed results run against the bias (z_car −0.73, z_non +0.62, interaction −1.36). So NOT DETECTED is not an artefact of pooling, and the +9% upper bound is if anything generous.
- The negatives-only DQ8 z values (3.63-6.90) show that DQ8 dominates the selection.
- The plan's "no reuse/selection bias" is correct about test size, not about the estimand under alternatives.

**Fallback:** 8 up-FWER families, fewer than 10, so the top 10 by z_DQ8 were taken (c5r_post.py:309-312). The two added families have adjusted p 0.062 and 0.090. Applied as frozen.

**Bound:** the CMH difference equals T/Σ(m1·m0/N_c) exactly. The interval [−0.50, +0.23] is consistent with z −0.73. It is an approximate Wald interval using the null SD and assumes independence.

**Interaction:** independent within-group permutations test the joint null (no effect in either group). The z-difference also mixes effect size with precision (n 324 vs 484; mean load 2.45 vs 0.94). It is not significant, so this is cosmetic.

**"NOT DETECTED, large differences excluded":** the category is justified. Change "excluded" to "approximate 95% interval −20% to +9% of mean load, assuming independence; the comparison is against carrier negatives who are mostly FDR relatives (attenuation possible); this is an aggregate of 10 families only."

## 5. Unsupported or overstated claims (c5_results.md)

1. **Section 10, "generation-driven or chance sharing rather than HLA-restricted selection".**
   - No Pgen was computed.
   - V-heterogeneity does not diagnose HLA association: 3 of the 10 DQ8 families are V-heterogeneous (top-V fraction 0.09, 0.26, 0.39), and the primary top hit CASRLAG.ETQYF is V-heterogeneous with z_DQ8 3.65.
   - What is supported: "V composition resembles occupancy-matched random families".
2. **Section 10, "V-call resolution, a possible pipeline-version marker".** This contradicts the addendum's repertoire-level baseline (see 4f).
3. **Sections 10, 11 and 15, named families.**
   - CSAS.LNEKLFF and CAISESG.GSTEAFF are offered as follow-up candidates without the single-draw caveat.
   - Addendum S2.4 recommends not naming CSAS.LNEKLFF.
   - Topping the list again is expected on the same draw, so it is not even partial confirmation.
4. **Section 7, "exactly that factor".** Non-diagnostic (see 4b).
5. **Section 8, "conflicts in part with S4".** Not a real conflict (see 4c).
6. **Section 9, "not T1D-contaminated".** Overstated (see 4g).
7. **Sections 5, 0 and 14, "about 85% an age effect".** Imprecise and broader than age (see 4d).
8. **Section 14, "no robust TCR-beta sequence-level T1D signal beyond age".** Should read "detected": non-detection is not absence.

## 6. Minimum corrections (all wording; none needs computation)

| Priority | Correction |
|---|---|
| Material | None |
| Moderate | Add "conditional on one label-independent rarefaction draw; hit ranks are draw-sensitive (S2.4)" to sections 0, 4 and 14. In sections 11 and 15, cite named families only with this caveat and plug-in FDR 0.87; do not offer CSAS.LNEKLFF or CAISESG.GSTEAFF as candidates. |
| Moderate | Section 7: remove the median-z support; keep "weakly informative" on the basis of n and the null SD; add that a batch contribution is not excluded (batch share at the top of its null range). |
| Moderate | Sections 0, 4 and 8: keep the S4 qualifier verbatim; add that the observed count equals S3_adj's (279), that the null rises to 285, and that 23 of 25 top hits keep z_S4 ≥ 3.719; therefore S4 is not HLA-specific evidence. |
| Moderate | Section 10: remove "generation-driven ... rather than HLA-restricted" and "possible pipeline-version marker". |
| Moderate | Section 9: state that selection pooled both labels, give the direction of the resulting bias (favours a positive result), and qualify "large differences excluded" as in 4g. |
| Moderate | Sections 5 and 14: "age stratification removes most (point estimate about 85%, imprecise) of the marginal excess count, i.e. age and age-linked factors". Add that within-label relatedness could account for an excess of this size. |
| Cosmetic | Describe the interaction null as the joint null. Limit the plan's section 0 disclosure to C5-1/C5-2 and mention C5-3. Note that log times are local. Say the "39 excess" is not the number of true families. Section 14: "detected". |
| Optional, not required | A second rarefaction draw (not proportionate); frac_v_family_only added to the cell-balance table. |

## 7. Unverified

- Every numeric output: counts, null distributions, p-values, z values, C5-2 statistics.
- File mtimes and the freeze chronology. I relied on documented times; the log content is consistent with them.
- The cycle-3 H1-M figures (569 vs 328.5).
- The cycle-3 family construction and rarefaction.
- The addendum S2 numbers.
- The "+20 expected" S2 heuristic (no simulation).
- The batch-share null, which rests on only 20 replicates.

## 8. Verdict per finding

| Finding | Validity | Informativeness | Verdict |
|---|---|---|---|
| Freeze; test run with real labels | Valid as documented (mtimes unchecked) | n/a | Supported |
| Pre-freeze label × metadata tables | No material forking-path risk | n/a | Supported |
| Cells, statistic, exact variance, permutations, p-value, maxT | Valid (code checked) | n/a | Supported |
| Frozen categories and qualifiers | Applied as frozen | n/a | Supported |
| Exchangeability (relatedness, sex, batch) | Assumed; mixed direction | Limits the primary | Limitation; add wording |
| C5-1 frozen SUPPORTED | Valid | Weak; depends on design and draw | Supported as "weak, not robust" plus qualifiers |
| S2 argument | Conclusion correct | Low | Remove non-diagnostic support |
| S4 vs HLA characterisation | Both valid | Neither HLA-specific | Reword |
| 85% decomposition | Arithmetic correct | Imprecise, not additive | Reword |
| Plug-in FDR 0.87 | Correct | n/a | Supported |
| Single draw | Valid conditional on the draw | Robustness unknown | Wording; no extra draw |
| V-resolution confounding | Not supported at repertoire level | n/a | Reword section 10 |
| C5-2 pooled step A | Size valid; bias favours a positive result | Null not explained by it | Wording |
| C5-2 fallback, contrast, bound, interaction | As frozen; bound approximate | Moderate | Supported with qualifiers |
| C5-2 NOT DETECTED | Valid | Bound −20% to +9% (approximate) | Supported; soften "excluded" |
| Named families; "generation-driven" | n/a | Hypothesis only; draw-dependent | Unsupported as worded |
