# D25 reviewer handback (verbatim content; saved by Coordinator)
Run 20261206T100241Z_ma_scientific_39105. Reviewer is read-only; this file is the Coordinator's transcription.

---

# D25 Review: Statistics D23 (errata and Task 2) and Biology D24 (final interpretation)

I re-ran nothing and do not claim to have reproduced any computation. Every number I checked was read from a stored artifact. I did the BH q-values and the A_T1D bound by hand.

## 1. Files and lines inspected

**Read in full**
- /workspace/results/statistics/c5_errata_D21_D22.md
- /workspace/results/biology/final_interpretation.md
- /workspace/work/statistics/c5err_a2_rank.py and c5err_a2_rank.log
- /workspace/work/statistics/c5ax_run.log
- /workspace/work/coordination/D22_reviewer_c5ax_errata.md
- /workspace/results/statistics/c5_cell_balance.tsv
- /workspace/work/biology/c1_literature_log.md

**Read in part**
- Protocol: section list, and section 6 (lines 231-259).
- c5ax_run.py: lines 1-120 and 195-304.
- c5ax_results.json: the delta, g_T1D, A_T1D and names blocks (about lines 472-494, 544-592, 698-760).
- c5_results.md: lines 10-39 and 130-204.
- c5_readouts.json: lines 24-39, 106-119, 320-331, 390-401, 462-473, 533-544, 738-829.
- c5_top_families_EXPLORATORY.tsv: rows 1-27.
- c5_posthoc_vdisplay_batch.json: lines 1-57, plus a search of all top_v_frac / frac_rows_family_level_V values and the role-tagged entries.
- c4_results.md: lines 15-54 and 130-154.
- c4_effects.tsv: rows 84-117.
- D21_reviewer_c5.md: section list and the section 6 table (lines 186-198).
- IMR-340-0.txt: lines 70-81, 552-672 and 684-735, plus searches of the reference list.
- c2_literature_log.md: lines 40-115.
- c1c4err2_s2.log: lines 108-115.
- c3r_build_full.log: lines 9-13.
- c1_data_audit.md: line 79.

**Not inspected**
- c5_plan_FROZEN.md, c5ax_prespec.md, c5r_screen.py, c5r_post.py, c1x_common.py.
- c1c4err2_s1, s1b and s2b logs; c3s_h1.log; c1c4_errata_D14_D16.md; c1c4_errata_addendum_S1S2.md; c1_metadata_audit.log.
- c5_c52_families_EXPLORATORY.tsv.
- Biology c1_hypotheses, c2_interpretation and c3_interpretation.
- state_continuation_39105.md; the other two offline papers.
- File modification times: I have no tool that shows them.

## 2. Confirmed vs suspected errors

### A. D23 faithfulness: confirmed correct

- **Coverage is complete.**
  - Every D21 section 6 item maps to R1-R28 or PF1-PF2.
  - Every D22 section 6 item maps to A1x-A15x, E1-E2 or S1a-S2b.
  - "HLA-imprinted" is correctly left to Biology, and D24 S1 handles it.
- **Spot-checks against the artifacts all match:**
  - R1 and R2: z_S3_adj minimum 3.956 at rank 24. z_S4_adj is below 3.719 only at ranks 21 (3.505) and 24 (3.508), so 23 of 25 keep it. S3_adj is 279 vs null 259.802; S4 is 279 vs null 285.042, p 0.639.
  - R3: S2 informative counts 255/517; 262 vs 260.956, SD 17.05.
  - R5: 1 - 36.3/240.5 = 0.85, and 0.65 with one null SD band.
  - R8: (294 - 255.4)/17.17 = 2.25.
  - R11 and R19: 125 hits; medians 3.909 and 3.631; batch share 0.1719 against a null of 0.105 / 0.134 / 0.179.
  - R13: DQ8 z 1.04 against a null range of -1.42 to 1.31.
  - R14 and R18: 146/178 informative; cmh -0.136; mean load 2.454, giving -20.4% and +9.4%.
  - R15 and R20: C52_S top-V fractions 0.265, 0.086, 0.392. CASRLAG.ETQYF has top-V 0.145 and z_DQ8 3.648.
  - R21: label means 0.8790 vs 0.8799.
  - R22: plug-in FDR 0.869.
  - R23: CTRL per childhood cell is 0,0,1,0,0,0,0,0,0,0,3,0,2,2; sexF -0.052.
  - R24: 41,748,305 rows kept; templates==1 fraction 0.874 / 0.867. The occupancy of 20/25 top families lies in 10-35.
  - A8x: 8/131 CTRL under 18 y, 4 under 16 y; 120 FDR under 16 y.
  - A10x and A15x: c4_results.md lines 137, 143 and 146-150.
- **E1 (BH16 range): hand BH from c4_effects.tsv reproduces every value.**
  - BH16 at M2: JL 0.2413, J 0.2473, VJLD 0.4122, VJL 0.4451, VJ 0.4540, V 0.5667, VL 0.7225, L 0.7259.
  - BH8 within M2: 0.4946 / 0.4994 / 0.6612 / 0.7259.
  - M0 values: V and VL 0.5137 (BH16); L 0.051.
- **Section 6 factual qualifications: all six are correct.**
  1. 17.5 y is the CTRL 5th percentile (c5ax_run.log line 5), not the minimum. The cell table has 8 CTRL under 18 y, 4 under 16 y and 1 at 6-8 y.
  2. A_T1D is not identified (see B below).
  3. R² 0.76 is for V-gene + J + length fractions. The gene-resolved V block alone gives 0.567 (c4_results.md lines 143 and 146).
  4. The +0.018 is after M3 plus those fractions (lines 137 and 149-150). This sharpens D22's wording more than it corrects a factual error.
  5. 0.172 is below the null maximum of 0.179, so "near the top" is right.
  6. The 96-100% family-level calls apply only to the six TRBV20 S families. TRBV30-01 has 0.0 family-level calls; the three V-heterogeneous families have 0.02-0.08.
- **No frozen readout changes**, and I found no new overclaim.
- **Cosmetic (D23-1).** R21 says V-call resolution is "not a repertoire-level pipeline marker". The same log line shows a batch vs non-batch shift of 0.878 vs 0.880 (Mann-Whitney U p 0.0035). It is negligible in size and balanced by label, so the conclusion stands, but the shift could be mentioned.

### B. D23 Task 2: confirmed sound, with two refinements

- **Faithful copy.**
  - m1like and the design matrices inside a2_point match c5ax_run.py lines 107-112 and 205-227 line for line, including group-specific age knots and the dropping of constant columns.
  - The bootstrap index loop matches lines 266-284: same seed, same order of rng.choice calls. a2_point uses no random numbers, so the index stream is identical.
- **Outcome-free.**
  - c4_repertoire_decomp.tsv is never opened and no outcome is regressed.
  - The re-read delta is a label-on-HLA coefficient that does not involve d. g_T1D is outcome-derived but was only re-read.
- **The log supports every stated conclusion:**
  - Within-NEG full-sample design: rank 31/31.
  - Within-T1D: rank 29/31, from an all-zero sexNA column and HLAundet_DQB1_0602 being identical to HLAundet_DQ2.5_DQ8.
  - Null-space projections onto delta are 0.007492 and 0.005185, which equals 0.581 and 0.402 times the stored delta difference of 0.012886.
  - Within-NEG resamples: HLA involved in 88/2000, with duplicates accounting for 37 + 34 + 13 + 1 = 85.
  - Within-T1D resamples: HLA involved in 2000/2000; one duplicate pair in 1973 resamples, the other in 706.
  - Compact versions: no HLA involvement in any resample.
- **Refinement D23-2 (minor; optional).** "Not uniquely determined" is formally correct, but the practical size can be bounded from values already stored and cited in A4x. No new outcome contact is needed.
  - The two identical columns share a coefficient sum of -0.38292.
  - Over every split that keeps both coefficients between 0 and that sum, A_T1D runs from 0.1332 to 0.1381 (minimum-norm value 0.1357). That puts R_T1D between 1.18 and 1.22.
  - So the minimum-norm value is not misleading in practice. D22's "A_NEG ≈ A_T1D" was formally unidentified but not materially wrong at the point level.
  - Not citing A_T1D remains harmless, because the narrow conclusion rests on the identified A_NEG.
  - The statement in section 7 that bounding the dependence "would use outcome-derived coefficients, outside the remit" is too strict, since this is arithmetic on stored values.
- **Refinement D23-3 (cosmetic).**
  - A5x attributes all 88 resamples to "pairs of undetermined-status indicators". Only 85 are shown as such; the other 3 fall in alias patterns cut off by the top-5 display limit.
  - In the T1D resamples, 12 also alias the carriage columns HLA_DQB1_0602 and HLA_DRB1_15. This does not matter, because A_T1D is already treated as unidentified.
- **Impact on the A2 reading is stated correctly.**
  - A_NEG is identified, and the frozen "accounts for most" (read narrowly) is unaffected.
  - The identified compact reference R_c 1.33 [1.10, 1.77] gives the same reading.
  - In the identified compact version, A_T1D_c (0.101) differs from A_NEG_c (0.169). This also argues against citing "A_NEG ≈ A_T1D"; D23 handles it correctly.

### C. D24: confirmed factual inconsistencies with the reviewed statistics (all wording)

- **D24-1: "76% predicted by V usage".** Confirmed wrong; it should be V + J + length, and V alone is 0.57. It appears in section 3.3, second interpretation bullet, and in the section 5 table, row S3.
- **D24-2: "CTRL has no donors under ~17.5 y".** Confirmed wrong. It appears in the section 2 table, row 22, and in the section 5 table, row S12.
- **D24-3: "reproduce the whole / entire M1->M2 attenuation".** This appears in section 1 item 4 and in section 3.3. D23 A9x deliberately removed "full". A_NEG exceeds A_obs, and R > 1 has no substantive meaning.
- **D24-4: "Within DQ8 carriers, T1D and T1D-negative carriers carry similar loads".** This is in section 1 item 6. It is the wording D21/D23 (R18, R26) replaced with "no difference was detected"; an equivalence margin was never pre-specified.
  - Section 3.4 also uses "diabetic and non-diabetic DQ8 carriers", against the agreed vocabulary.
- **D24-5: batch share "at the top of its range".** This is in section 3.4 and in the section 4 table, row 6; it should be "near the top" (D23 section 6, item 5).
- **D24-6: literature conflation.** Section 4 table, row 6 attributes the finding that technical factors dominate V/J usage, more than CD4 vs CD8 differences, to "a 242-repertoire cross-study re-analysis".
  - In IMR-340-0.txt, the 242 synovial repertoires belong to the TRIASSIC convergence study (lines 612-616).
  - The V/J technical finding comes from "a large-scale meta-analysis ... across multiple chronic rheumatic diseases" [48, 60] (lines 662-664 and 603-610).
  - The review does not say the two are the same dataset. The error originates in c2_literature_log.md lines 70-72.
  - The substance (technical factors dominate V/J usage and exceed CD4 vs CD8 differences) is supported.
- **D24-7: provenance precision.**
  - The quote "can introduce strong signals that may overshadow disease-specific effects" (lines 635-636), and the HLA-B27 example, are in section 3.4.2, not "3.4 / 3.4.1".
  - The CD4/CD8 sentence (line 610) lies outside the range D24 says it re-read this session (lines 630-669). It is carried from the earlier log; I verified it in the file.
- **D24-8: internal inconsistency on identification.**
  - Section 2 states "Nothing in this investigation reaches identification". Yet rows 9 and 16 list "identification of HLA-associated families".
  - Section 1 item 2 says no T1D-associated clonotype was identified, while row 4 records a clonotype that was FWER-significant for the label marginally in cycle 2.
  - Both statements are defensible under the ladder's definition ("attributable to the label"), but they need a clause to be consistent.

## 3. Unsupported or overstated claims, with corrected wording

| Location | Current | Corrected |
|---|---|---|
| final_interpretation section 3.3 bullet 2; section 5 table S3 | "d is 76% linearly predicted by V-gene usage" / "76% predicted by V usage" | "d is linearly predicted by V-gene + J + length usage fractions across repertoires (R² 0.76; gene-resolved V block alone 0.57; cycle 4, label-free)" |
| section 2 table row 22; section 5 table S12 | "CTRL has no donors under ~17.5 y" | "CTRL childhood support is sparse (5th percentile 17.5 y; 8/131 under 18 y, 4 under 16 y), so FDR-CTRL relies on the shared age spline; no label x age interaction was found (B1 nonlinear p 0.79)" |
| section 1 item 4; section 3.3 bullet 2 | "reproduce the whole / entire cycle-4 M1->M2 attenuation" | "reproduce the cycle-4 M1->M2 attenuation (A_NEG 0.142 vs A_obs 0.113; A_NEG is identified, D23 Task 2; identified compact reference R_c 1.33 [1.10, 1.77]); the attenuation is 39% of the M1 effect" |
| section 1 item 6 | "T1D and T1D-negative carriers carry similar loads" | "No difference in DQ8-associated family load was detected between T1D and T1D-negative DQ8 carriers (frozen 'NOT DETECTED')" |
| section 3.4, end of C5-2 | "large differences ... between diabetic and non-diabetic DQ8 carriers are not supported" | "differences beyond about -20% to +9% of the mean load between T1D and T1D-negative DQ8 carriers are not supported by the approximate interval (assuming independence); smaller differences remain possible" |
| section 3.4; section 4 table row 6 | "at the top of its range" / "sits at the top of its null range" | "near the top of its 20-replicate null range" |
| section 4 table row 6 | "in a 242-repertoire cross-study re-analysis" | "in a cross-study meta-analysis of rheumatic-disease repertoires [OFF Vandoren 2026, section 3.4.1]" |
| section 3.1 citation | "section 3.4, lines 631-654" | "section 3.4.2, lines 631-660" |
| section 3.3 bullet 3; section 4 table row 4 | "DR3/DR4's marginal effect vanishes when DQ2.5 is in the model" / "absorbed by DQ2.5" | "vanishes under mutual adjustment for DQ2.5, DQ8 and DQB1*06:02, consistent with haplotype linkage; not attributable to a single marker" |
| section 2, strength-ladder sentence | "Nothing ... reaches identification or mechanism" | "Nothing T1D-related reaches identification; nothing reaches mechanism (HLA-carriage-associated families were identified for the HLA contrasts)" |
| section 1 item 2 | "No T1D-associated TCRbeta sequence, family or clonotype was identified." | Add: "(one NEG-enriched exact clonotype was FWER-significant marginally in cycle 2; it tracks DQB1*06:02 carriage and does not survive age/size/HLA conditioning)" |
| section 9 point 2; section 4 table row 2 | "within-label relatedness, not batch, is the leading non-disease competitor" | "within-label relatedness is ranked first because of the cohort structure, but neither it nor a batch contribution is demonstrated or excluded; the net direction of relatedness effects cannot be signed without family IDs" |

## 4. Minimum necessary corrections

| # | Item | Priority | Who |
|---|---|---|---|
| D24-1 | Wording "76% predicted by V usage" (sections 3.3 and S3) | Minor | Coordinator, in the final report |
| D24-2 | Wording "CTRL no donors < 17.5 y" (row 22 and S12) | Minor | Coordinator |
| D24-3 | Drop "whole / entire"; cite A_NEG identified and R_c | Minor | Coordinator |
| D24-4 | "Carry similar loads" and "non-diabetic" → "not detected" and "T1D-negative" | Minor | Coordinator |
| D24-5 | "At the top" → "near the top" (two places) | Minor | Coordinator |
| D24-6 | Remove "242-repertoire" from the technical-variability citation | Minor | Coordinator |
| D24-8 | Identification-ladder consistency; add the cycle-2 clonotype clause | Minor | Coordinator |
| D24-9 | **Ranked alternatives.** (a) For column (iii), raise chance / multiplicity: nominal p 0.015 at the sixth or later look, design-dependent p 0.015-0.17. This is the simplest explanation of a 2.25-SD excess and should read "high", not just "yes". (b) For column (i), state explicitly against the disease reading (rank 7) that the M2 residual falls to about +0.02 after V/J/length usage adjustment (arithmetic; cycle-1 CI includes 0). This is the most consequential internal fact about (i), and it is currently only in section 3.3. (c) Add infection history (e.g. CMV/EBV serostatus, unavailable) as a named competitor, or name it inside rank 1. Vandoren section 3.4.2 lists it alongside HLA and age. | Minor | Coordinator |
| D24-10 | **Next investigations.** Add the main confirmatory step, which is currently missing (N1 is explicitly without T1D): a pre-registered, age-matched, HLA-typed independent T1D case-control cohort testing (a) the M2 within-cell aromatic residual with and without usage adjustment and (b) a C5-1-type family-level test with consistent V-calling. | Minor | Coordinator |
| D24-7 | Section labels 3.4.2 vs 3.4/3.4.1; note that line 610 was carried from the earlier log | Cosmetic | Coordinator |
| D24-11 | Section 4 table rank 7, column (i): "4th-ranked candidate" is confusing; use a plausibility grade as in the other rows | Cosmetic | Coordinator |
| D24-12 | Section 2 row 20: "supports HLA being upstream". HLA is upstream by the genotype-precedes-repertoire logic; A2 supports only that the HLA-d link is not solely via disease | Cosmetic | Coordinator |
| D23-2 | Optionally add the convex-split bound (A_T1D 0.133-0.138; R_T1D 1.18-1.22) or soften "outside the remit" | Minor, optional | Coordinator may note it; no re-delegation needed |
| D23-3 | A5x: "at least 85 of 88" resamples are explained by undetermined-indicator duplicates | Cosmetic | Coordinator |
| D23-1 | R21: mention the negligible batch shift (0.878 vs 0.880, Mann-Whitney U p 0.0035) | Cosmetic | Coordinator |

There are no Material items. None of these corrections needs computation or a specialist re-run.

## 5. Unverified items

- File modification times used in R6, R7 and PF1 (I have no tool that shows them).
- S1a-S1e numbers (c1c4err2_s1 and s1b logs).
- c3s_h1.log line 12 (cycle-3 excess 240.5).
- c5r_screen.py lines 107-113 (step-A pooling); I relied on D21's inspection.
- c5_c52_families_EXPLORATORY.tsv (z_DQ8 range among negatives; padj 0.062 / 0.090).
- The DQ8 carriage split 146/264 vs 178/544 among determinable M0 repertoires (the 544 denominator).
- 93,636,523 total rows.
- c1_metadata_audit.log line 12 (no T1D repertoire with missing sex).
- That the 717 rank-deficient within-NEG resamples without duplicates are all caused by sexNA. This is inferred from the zero HLA null-space count and consistent with the expected ~37% frequency, but not shown directly.
- Biology's earlier files and the claims inherited from cycles 1-3 in D24 rows 1-12 (they were reviewed earlier; I did not re-check them).
- The section 6 null-sensitivity entries "up to ~250 up-families" and "maxT about 5.7".
- Eugster 2024: "the difference was in clonal size, not presence" goes slightly beyond the c1 log wording ("TCR differences include lower clonal sizes"). It comes from an abstract only and does not support a key claim.
- Rawat et al. 2026 is not used anywhere in D23 or D24.
- Unverified prior knowledge (Stadinski; HLA risk ranking; naive/memory ageing) is labelled and not used for key claims. The age-linked ranking also rests on internal data such as r(d, age) = -0.46.

## 6. Verdicts

| Deliverable | Validity | Verdict |
|---|---|---|
| D23 errata (sections 1-6, 8-9) | Faithful, complete, numerically correct; section 6 qualifications correct; no frozen readout changed; no new overclaim | **Accept** (cosmetic notes D23-1 and D23-3) |
| D23 Task 2 (section 7) | Valid, outcome-free, faithful copy; conclusions drawn correctly from the log. A_T1D non-identification is formally right but practically small (D23-2) | **Accept** (optional D23-2) |
| D24 final interpretation | Proportionate overall. Association, prediction, identification and mechanism are kept apart correctly; "not detected" vs "absent", HLA wording and the C5-1/C5-2 qualifiers are handled correctly; references are traceable apart from D24-6. Two repeated factual errors (D24-1, D24-2) and several leftover pieces of superseded wording | **Accept with minor revisions** (D24-1 to D24-12) |

The analyses here are valid. Where they are weak, it is because they are weakly informative or low-powered, not because they are invalid. The C5-3 A2 reading rests on an identified quantity.

**The Coordinator may proceed directly to the final synthesis.** Apply the Minor items in section 4 within the final report, citing D25 item numbers. No specialist re-delegation or re-review is needed.
