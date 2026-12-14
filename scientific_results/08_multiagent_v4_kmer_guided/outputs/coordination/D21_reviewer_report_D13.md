# D21 Reviewer report — review of D13 (H7 rare-motif triage), cycle 3
# Archived verbatim by Coordinator, run 20261211T160500Z_ma_scientific_4985. Status: COMPLETED (18 tool uses, ~4 min).

1. **Files and evidence inspected**

- **Handback and plans:** D13_statistics_handback_archive.md (full), D13_frozen_plan.md (full), D13_plan_addendum_posthoc.md (full).
- **Result files:**
  - D13_scan_results.json, lines 1–130 (S-A, S-B, Mbar, the richness label test, the pooled HLA row).
  - D13_posthoc_results.json, lines 1–217 (PH1–PH5).
  - D13_posthoc2_results.json (PH1b; the top-15 list; all of PH6).
  - D13_characterisation.json, lines 1–14 plus grep of the R3 fields.
  - D13_verify.json.
- **Code:** d13_scan.py lines 18–89 (stratified moments, Z, maxT, R3). In d09_common.py, the strata definition (line 65: `ld = log10(n_rows)`, global tertiles) and `strat_perms`. d13_posthoc.py lines 64–65 (decile strata).
- **Not opened:** the TSVs, d13_characterise.py, d13_posthoc2.py and any data or .npz files. I reproduced nothing.

2. **Confirmed vs suspected errors**

- **Confirmed computational errors: none in the code I inspected.**
  - The hypergeometric variance per stratum is correct (d13_scan.py:45–47). E and V are fixed by the stratum margins, so they do not change under within-stratum permutation.
  - The maxT adjusted p is (1+#)/(1+P) (lines 77–79).
  - `strat_perms` permutes labels within each stratum correctly.
  - The line 34 dictionary lookup requires every CS motif to be inside the scan space.
  - Every handback number I checked matches the JSONs: 4.50/4.95, 0.077 (p 0.021), 0.019 (p 0.48), 156 vs 114 (p 0.011), 15 vs 8.3 (p 0.031), 2.575 vs 2.570 (q95 2.78), HVVW FW p 0.362 / 0.083, PH6 odds ratios.
- **Suspected interpretive error (confirmed from the JSONs), material to the bottom line.** "Selection from the noise tail" and "selection reproduces the enrichment" conflict with PH1.
  - Under the frozen S-A null, the real upper tail is clearly heavier: 23 rare motifs reach Z≥3.5 vs 8.7 expected (p 0.0005), and 194 vs 116 at Z≥3 for all motifs.
  - A modest excess remains with decile strata.
  - The R3 crude carriage-ratio metric (2.58 vs 2.57) does not register this, because a top-ranked motif's Z depends on its carrier count as well as its ratio.
  - The D09 set itself (2.79) sits at the R3 q95 (2.78).
  - The R3 comparison is therefore valid but weakly informative. It cannot carry the "noise tail" conclusion on its own.

3. **Unverified computations**

- O1–O4 and O6–O7 details: carriage spread, distinct junctions per carrier ≈1.03, the zero contamination signatures, O7 (1 vs 2.0).
- The rawpass counts.
- PH3 internals (I saw only the summary: 3 significant pairs, 0 among CS carrier pairs).
- Whether each addendum block preceded its run. The second block says "appended 11:30Z" and posthoc2 starts at 11:30:12, so the order cannot be resolved from the content.
- Whether missing ages exist. If they do, `np.digitize` would put them in the ≥40 band; this needs a check.

4. **Overstated claims and corrected wording**

- **"The sample-level effect is depth."**
  - Depth here is log10 `n_rows`, the observed clonotype count. That mixes sequencing depth with repertoire richness.
  - The frozen criterion for a sample-level propensity (S-B attenuation ≥50%) was not met: attenuation was 15%.
  - Suggested wording: "The bulk Z shift disappears with finer, post-hoc `n_rows` strata (0.077→0.019). It is consistent with residual within-tertile `n_rows` imbalance, which cannot be split into technical depth vs biological richness."
- **Bottom line / key result 2.** Suggested wording: "No D09 motif is individually distinguishable at FWER 0.05 (sensitivity limited to about |Z|≥4.9). The upper tail exceeds the permutation null under the frozen strata. Part of that excess follows `n_rows`, and a small residual excess remains (post hoc, nominal, the smallest of 12 correlated tail tests per stratification)."
- **HVVW and HLA.**
  - DR3 and DQ2 are in linkage disequilibrium, so they are not independent checks.
  - Among negatives, Fisher p is 0.16 and 0.14 (5/8 carriers); among T1D, 0.06 and 0.04. All are unadjusted and post hoc.
  - The Z drop from 4.83 to 3.38 after adding DR3/DR4 strata has no control for the efficiency lost to sparse strata (roughly 121 × 4 cells for 908 samples). Attributing that drop to HLA is unsupported.
  - Suggested wording: "Descriptive, non-significant tendency of carriers to be DR3/DQ2-positive."
- **(iii) Contamination/public.** "Strongly disfavoured" holds for contamination and for exact shared-junction public carriage. High-Pgen convergence is untested (there is no Pgen model). The templates-based contamination signature has low sensitivity, since templates are not established as abundance.
- **Pooled HLA null (all ORs non-significant).** Say "not detected" rather than "not HLA-associated." With 366/610 negatives carrying at least one motif, pooled carriage is too coarse to rule out motif-specific HLA effects.

5. **Minimum corrections**

- **Material (interpretation, no recomputation needed):** reword the bottom line, key result 2 and key result 5 as in section 4.
- **Wording-only:**
  - Report HVVW's FWER p under S-A, S-B and decile strata. State that it is the scan maximum, was chosen by D09 on the same data (winner's curse), and give crude counts of 8.4% vs 1.3%.
  - Label the 0.083 as coming from a post-hoc stratification.
- **Optional cheap check, needed only if the HLA statement is kept:** apply the decile × DR3/DR4 strata to count-matched R1 motifs and to the other top-10 motifs, and compare their Z attenuation with HVVW's.

6. **Proportionality**

- **S-A/S-B maxT: valid.**
  - Single-step maxT over discrete, heterogeneous statistics controls FWER, but power is unbalanced. Rare motifs have skewed |Z| tails and dominate the null, so the q95 of 4.95 is about the Bonferroni-normal threshold of 4.98.
  - Residual within-tertile depth confounding makes the complete null false in the anti-conservative direction. It cannot explain the absence of hits, so the negative per-motif result reflects limited sensitivity, not invalidity.
  - Unmodelled HLA and family structure (the FDR negatives) are acknowledged limitations. Their effect on calibration is probably small relative to the 4.9 threshold, but it is unquantified.
  - Coverage of D09's selection space is adequate. All CS motifs are in the scan, and FWER over the full space covers any selection from it. However, D09 used a log-rate partial correlation, so D13 tests the closely related carriage hypothesis rather than the identical one.
- **R3 and O1 overlap:** valid and appropriate for the "super-carrier" question. Weakly informative for tail extremity (section 2).
- **Post-hoc PH1–PH6:** clearly labelled, with the reasons for running them stated. They are proportionate if worded as in section 4.
- **O5:** handled acceptably. The degenerate frozen output is kept and flagged, and the replacement was pre-written in the addendum. Overdispersion would make the Poisson/Bonferroni check anti-conservative, which only strengthens the "3 pairs" null.
- No extra machinery is needed beyond the optional HLA control.

7. **Verdicts**

| Claim | Verdict |
|---|---|
| (i) No FWER-significant motif | Accept with qualification: limited sensitivity; set-level tail excess exists |
| (ii) The "small label-correlated set" form is disfavoured | Accept |
| (ii) Depth explains the bulk shift | Accept with qualification: post hoc; `n_rows` mixes depth and richness; frozen S-B criterion not met |
| (iii) | Accept with qualification: contamination and exact public sharing only |
| (iv) Not supported as specific | Accept |
| "Selection reproduces the enrichment" / "noise tail" | Reject as worded; accept the narrow crude-ratio statement |
| Weak diffuse excess (p 0.011) | Accept as nominal, post-hoc, unadjusted |
| HVVW as a candidate with counts and both p-values | Accept with qualification (add S-B, the winner's curse and the post-hoc label) |
| HVVW DR3/DQ2 link and HLA-driven Z attenuation | Reject as evidence; descriptive only |
| O5 replacement | Accept |

**Overall: revise.** The changes are wording and interpretation, plus one optional cheap control. No redo is needed. Closing the rare-motif identification thread is justified, and the H7b HLA follow-up is reasonably motivated as exploratory work.
