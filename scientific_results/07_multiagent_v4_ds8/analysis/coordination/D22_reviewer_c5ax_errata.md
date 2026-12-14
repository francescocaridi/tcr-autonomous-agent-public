# D22 reviewer handback (verbatim content; saved by Coordinator)
Run 20261206T014503Z_ma_scientific_35916. Reviewer is read-only; this file is the Coordinator's transcription.

---

# Review D22: Statistics deliverables D18 (errata), D20 (S1/S2 addendum) and D20 C5-3 (axis characterisation)

I re-ran nothing. Numbers come from the reports, logs and outputs listed below. I checked the BH q-values by hand from the stored p-values.

## 1. What I inspected
- **Read in full:**
  - protocol sections 5, 5.1 and 6; data_contract_brief.md; D14_reviewer_c4_corrections.md; D16_reviewer_c3.md
  - c1c4_errata_D14_D16.md; c1c4err_x1_bh.py; c1c4_errata_addendum_S1S2.md
  - c1c4err2_s1/s1b/s2/s2b/s2c .py and .log
  - c5ax_prespec.md; c5_axis_results.md; c5ax_run.py; c5ax_run.log
  - c4_positional.tsv; c3s_h2.log
- **Read in part:**
  - c4_effects.tsv (X1, PRIMARY/triplet and SENS7 rows); c4_results.md (lines 116-135 plus grep)
  - c1c2corr_thin_sizecheck.log:1-43; c3s_h1.log:1-30 plus Holm lines; c3_plan_FROZEN.md:100-113
  - c1x_common.py:78-187 (parse_hla, carriage, HLA_MARKERS, load_all); c5ax_results.json (head)
  - c1c2corr_lrt_boot.log (grep); RNG lines of c3r_build.py and c3s_s4.py (grep)
  - "imprint" grep across /workspace
- **Not inspected:**
  - c1c4err2_*.json (checked only through the logs); c1c4err2_npzinfo.py
  - c3r_screen.py; c3s_common.py (fit_null/project); c3r_cache contents
  - c4_repertoire_decomp.tsv; c5_results.md and the other cycle-5 files
  - Biology files beyond the grep hits
- **Timestamps:** only Glob modification-time ordering.

## 2. Overall
None of the three deliverables has a critical error or an invalid analysis. D18 implements D14/D16 faithfully but misquotes one number. The S1/S2 addendum is accurate and its conclusions are mostly sound. C5-3 is valid, correctly implemented and correctly pre-registered. Several of its interpretive statements go beyond the evidence and need rewording. No correction requires computation.

## 3. D18 errata (c1c4_errata_D14_D16.md)
**F1.1 C4-m8 misquoted BH value (confirmed by arithmetic; cosmetic; wording only).**
- The script (BH step-up) is correct.
- From the stored p-values (c4_effects.tsv rows 92 and 104: J M2 p 0.1237, JL M2 p 0.1056), BH over 16 tests ranks these 8th and 7th. That gives q = 0.247 and 0.241, not "0.41-0.73".
- So "At M2 no usage-expectation effect has q < 0.4" is false under BH16. It is true under BH8 (0.495-0.726). All M0 values are correct.
- The conclusion is unchanged, because no M2 q is below 0.05.
- Fix: "no M2 q < 0.2 (BH16 0.24-0.73; BH8 0.49-0.73)".
- The script only prints its output, so the transcription cannot be audited. If it is re-run, log the output.

**F1.2 Faithfulness.**
- All D14 items (M1-M3, minors 1-8) and D16 items (M1-M3, minors, cosmetics) are implemented as requested.
- The refinements in section 3a narrow the reviews' wording; none contradicts them.

**F1.3 Spot checks, all correct:**
- C4-M1a: 1.2%, 0.4%, 0.6%/0.2%, +0.117 pp, q 4e-4; q < 0.05 at k 4-10 and k' 4-10 and 13.
- C4-M2a trajectory: 0.487 / 0.291 / 0.178 / 0.121.
- C4-m3: 0.1774 / 0.1774 vs 0.1777.
- CC-M3a/c: 0.9993, 0.9991, 0.9983, slope -0.003 [-0.032, 0.026], 0.9966, 0.9933/0.9835, 0.9754/0.9593.
- C3-M1b: 389 vs 279.4 and 569 vs 328.5 (46%); Holm 0.377.
- C3-M2a: 0.45 to 0.13 (72%) and -0.73.
- C3-c1: [0.0052, 0.0102], about 18% / 24%.

**F1.4 Frozen category names.** Keeping them verbatim with D16's glosses is the right call, because renaming would be a post hoc redefinition. Cosmetic: in the final report, put the gloss first and the frozen name in quotes, so "informative null" is not read literally.

## 4. D20 addendum (S1/S2)
**S1, regeneration: verified as far as the artifacts allow.**
- Z, the null fit and p_hat are identical to the stored versions.
- Accumulators recomputed from the regenerated Y* match the stored ones in 500/501 FAM_CONV rows and 501/501 loose-only rows. The one differing row is off by 1 in a non-primary cell, plausibly float32 summation.
- "Exact" should read "verified (one non-primary count differs by 1)". Cosmetic.

**S1, decomposition: the numbers match the logs, but the reading needs rewording (minor; wording).**
- The 77-80% figure regresses a tail count of z on the dispersion of the same z values. That relationship is close to mechanical. It identifies the form of the shock (a scale change, not a location shift), as the addendum's caveat already says.
- S1.4 and the status table then set "low-p pathway 12%, minor" against "dispersion about 80%, dominant" as if they were competing causes. They are not: dispersion is the channel through which any Y*-driven shock acts.
- The causes identified from Y* alone are:
  - the count of y* = 1 draws among low-p_hat repertoires: 12%;
  - the Pearson residual norm, which is the direct operationalisation of D16's unfixed-norm mechanism: 44% (46% jointly).
- About 54% of the variance is not attributed to any Y*-only quantity.
- Suggested wording: "D16's mechanism (unfixed residual norm) confirmed (Pearson norm about 44%). Low-p y* = 1 draws contribute about 12%. The shock acts as a replicate-wide scale change. The rest of its cause is not identified."

**S1, what the observed data show (minor; from existing numbers).**
- The real labels have n05 = 5, against 2.71 expected; 64/500 replicates are at 5 or more.
- The observed H1-C mean z² (1.0168; c3s_h1.log:15) equals the mean for those replicates (1.018). Their up-count is 341.5 (SD 91.5), against the observed 389.
- Conditioning on the shock level would therefore not have strengthened H1-C for this realisation. "Insensitivity from null construction" is a statement about the design's power, not evidence that the observed statistic was penalised. One sentence would cover this.
- Declining a scale-conditional test is justified.
- "±8% spread" refers to the variance; in SD terms it is about ±4%. Cosmetic.

**S2, batch cross-tab: correct.** The reproduction is exact and uses the same RNG as c3r_build.py:120-122. Carriage in batch-flagged repertoires is 4/28, against 14.1% overall. "Not plausibly a marker of this batch proxy" is justified, with the proxy caveat stated.

**S2, rarefaction-draw dependence: the expectation is correct in principle.**
- Each row is thinned independently by Binomial(t, π). So P(row retained) = 1 − (1 − π)^t, and P(repertoire is a carrier) = 1 − Π(1 − π)^t over its member rows. Summing over repertoires gives the expected carriers.
- The calibration check holds overall: 29 realised vs 29.2 expected.
- Realised carriers were T1D 19 vs 12.45 expected and NEG 9 vs 16.2. By my rough Poisson-binomial approximation that is about +2.7 and −2.4 SD: a favourable draw, consistent with winner's curse among about 1.7 M families.
- "Does not bias the null" is correct, because the draw is independent of the labels.
- Not naming CSAS.LNEKLFF is justified and proportionate. It was not FWER-significant (maxT p 0.052), it is post hoc and its rank depends on the draw. The residual contrasts (draw-averaged 4.2% vs 2.7%; unrarefied 8.1% vs 6.2%) are weak and unadjusted.

**S2.4 item 1 (minor; wording).** The V-status × label result (OR 3.5, p 0.03) is a post hoc label test on a sub-split of a family selected on these labels. In rarefied form it also depends on the draw. Drop the p-values or state that this is not evidence.

## 5. C5-3 (c5ax_prespec.md, c5_axis_results.md)
**Pre-spec integrity: adequate.**
- File ordering (pre-spec, then script, then log) is consistent with the claimed sequence. The script implements every pre-specified estimand.
- Built-in checks pass: HC3 matches c1x; cycle-4 betas reproduce (0.2908 / 0.1777); compact carrier columns equal the M2 columns; the omitted-variable (OVB) identity holds to 9.7e-17.
- The failed run's log was overwritten, so the account of that run is self-attested.
- By code order, A1 and the A2 point estimate (R = 1.25) had already been printed when the assertion stopped the run.
- The strata fix was forced, since a T1D–FDR pair cannot be stratified by label. It is minimal (a size-1 stratum) and affects CIs only. The A2 reading is far from its decision boundary (A_obs ≤ 0 in 0/2000 resamples). Impact nil.
- Cosmetic: add to the deviation note that the point estimates had been seen.

**Models, HLA coding and missing data: correct as specified.**
- Markers are coded on any-token carriage: DQB1*02:01, DQB1*03:02, DRB1 03xx AND 04xx, and DQB1*06:02. Typing is unphased and DQB1-only, which is disclosed.
- Complete-case and missing-indicator analyses give the same reading.
- Unverified technical risk, low impact: the within-group γ fits (a2_point) use pinv without a rank check. If some of the 21 columns were collinear within NEG only, A_NEG would depend on how the minimum-norm solution splits them. The compact version, which has no undetermined columns, agrees (R_c 1.33 [1.10, 1.77]).

**A1: valid and informative.**
- Effects: DQ2.5 +0.33, DQB1*06:02 −0.47 s_f, consistent across all sensitivity analyses.
- This is not independent of cycle 4, which had already shown an HLA R² of 0.23 for d in a sample that is 67% NEG. It is a characterisation, not a confirmation.
- FDR-vs-CTRL composition within NEG cannot produce effects this large. By my arithmetic, a 0.17 group gap with carriage differences of about 12 pp induces coefficients of about 0.02-0.03. No extra check is needed.

**A2 (R = 1.25 [1.01, 1.71]).**
- Estimand: the attenuation implied by HLA–d coefficients estimated in NEG only, divided by the observed M1→M2 attenuation.
- Construction is correct. Everything is re-estimated in each resample, the knots are re-derived per resample, and the percentile CI is valid because A_obs stays away from 0.
- It answers one narrow question validly: the attenuation does not depend on HLA–d associations that exist only in T1D, so HLA is not acting only as a proxy for disease (A_NEG 0.142 ≈ A_T1D 0.136).
- Three caveats:
  - (i) "HLA accounts for most of the M1→M2 attenuation" is tautological in its plain reading. With pooled γ the identity attributes 100% of the attenuation to HLA by construction. Read it as "NEG-only HLA–d associations reproduce the attenuation".
  - (ii) The attenuation is 39% of the M1 effect. 61% (0.178) remains after HLA adjustment, so it must not be read as "HLA explains most of the T1D–d association".
  - (iii) A_obs is below both group-specific values. The pooled γ combines the group estimates with matrix weights and shares covariate coefficients across groups, so R > 1 has no substantive meaning. The report already says so. Do not cite "the CI excludes 1".

**B1: valid but weakly informative.** "Indeterminate" is correctly applied. Section 5 says "of similar magnitude in both labels", which conflicts with the frozen definition of "similar". Reword to "point estimates close; equivalence not established". Cosmetic.

**C1: valid, and it does not break the label-proxy rule.**
- Study group is the exposure in a descriptive regression on a label-free outcome. There is no prediction, the use is pre-documented, and the data contract permits descriptive analyses of negative subgroups and T1D vs CTRL.
- Two qualifications (moderate; wording):
  - (a) T1D−FDR (inside the Holm family) and T1D−CTRL are contrasts of the label itself, i.e. re-estimates of the T1D–d effect. So "NOT a T1D re-test" is inaccurate for them. Call them a sixth look at the T1D contrast, not new evidence.
  - (b) "FDR's intermediate position is fully accounted for by HLA" overstates the result. The adjusted difference is −0.012 [−0.115, +0.091], and the upper bound is 53% of the unadjusted 0.171. Write "statistically removed by HLA adjustment (compatible with about half to all)".
- Suspected minor issue: CTRL has no donors under about 17.5 y, while a quarter of FDR are under 14.3 y, so FDR−CTRL relies on the shared age spline. No label × age interaction was found, which mitigates this. State it as a limitation.

**Interpretation and recommended framing (moderate; wording).**
- **"Non-diseased donors":** replace with "T1D-negative donors (71% first-degree relatives; preclinical status unknown)".
- **Alternatives to add:**
  - Ancestry is unavailable and can confound associations between HLA and V-gene usage.
  - Only class II markers were tested; LD with class I genes on extended haplotypes is not separable.
- **Link to V usage:** d is 76% predicted by V-gene usage across repertoires (c4). The HLA association is therefore with that V-usage-coupled axis. Whether HLA relates to within-cell content beyond V usage was not examined.
- **"Fits HLA-shaped thymic selection of CDR3b composition":** "thymic" and "CDR3 composition" are unsupported. Use "compatible with HLA-dependent selection (thymic or peripheral) acting on V usage and/or CDR3β; not tested".
- **"Supports treating HLA as common cause (confounder)":** the data rule out an HLA–d link that runs only through disease. They cannot distinguish a common cause from HLA → axis → T1D. Protocol 5 warns against automatically treating HLA-linked structure as nuisance. Write "HLA is upstream of both; M1 and M2 answer different questions".
- **Section 8 framing:** it drops the V-usage coupling required by D14/D18. Write "…on a V-usage/age/HLA class II-associated axis…". Also state that the M2-adjusted excess (about 0.18 s_f) attenuates further under usage adjustment: 0.12 at M3, and about 0.02 after the cycle-1 V-gene + J + length fractions (an arithmetic implication).
- **"HLA-imprinted":** this phrase appears in the Biology files c1_hypotheses, c2_interpretation and c3_interpretation, not in C5-3. It is not supported as worded, because it implies causal developmental imprinting. Use "associated with HLA class II haplotype carriage among T1D-negative donors (age/sex/depth/batch-adjusted)". Genotype precedes the repertoire, so reverse causation is excluded, but ancestry, relatedness and haplotype LD remain unaddressed.

**Multiplicity: adequately disclosed** (at least the sixth look; HLA questions chosen after cycle 4; p-values nominal). Add one line saying that A1 re-estimates an association already seen.

## 6. Corrections
| Priority | Correction | Type |
|---|---|---|
| Material | None | — |
| Moderate | C5-3: label T1D−FDR/T1D−CTRL as T1D re-looks; replace "fully accounted"; replace the confounder framing; drop "thymic/CDR3 composition"; add ancestry and class I LD alternatives; harmonise section 8 with the V-usage-coupled vocabulary and further attenuation; use "HLA-associated" rather than "HLA-imprinted" in the final report | Wording |
| Minor/cosmetic | D18 C4-m8 BH16 range; S1 12%-vs-80% framing plus the observed-n05 note; S2.4 p-values; "similar magnitude"; "non-diseased"; A2 "accounts for most" plain-reading caveat; failed-run disclosure; "exact"; ±8%; frozen-name presentation | Wording |
| Optional (not required) | Rank check of the within-group A2 designs; C1 restricted to common age support (a further look at d) | Light computation |

No new hypothesis families are proposed.

## 7. Verdicts
| Item | Validity | Informativeness | Verdict |
|---|---|---|---|
| D18 errata | Faithful to D14/D16 | — | Accept; one cosmetic numeric fix (F1.1) |
| D18 frozen names with glosses | Appropriate | — | Accept |
| S1 regeneration | Verified | — | Accept |
| S1 decomposition | Numbers correct | Descriptive | Accept with rewording |
| S2 batch | Valid | Adequate for proxy | Accept |
| S2 draw dependence | Correct in principle | Material for interpretation | Accept; not naming the family is justified |
| C5-3 pre-spec/deviation | Adequate; harmless | — | Accept (add disclosure) |
| A1 | Valid | Informative | Supported as association |
| A2 | Correct construction | Narrow question only | Supported narrowly; R > 1 not meaningful |
| B1 | Valid | Weak | Supported as "indeterminate" |
| C1 primary | Valid; no proxy breach | Moderate | Supported (descriptive) |
| C1 HLA explanation | Valid sensitivity | Wide CI | Overstated ("fully") |
| Section 5/8 interpretation | — | — | Revise wording |

**Recommendation: accept all three with revisions; wording only, no computation required.**
