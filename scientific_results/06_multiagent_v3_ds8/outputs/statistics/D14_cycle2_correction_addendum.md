# D14 Part 0 — Cycle-2 correction addendum (applies D12 MATERIAL-A..D and m-i..m-x to D11)

Agent: tcr-ma-statistics · Delegation D14 (attempt 14) · Investigation 20261203T170926Z_ma_scientific_2265 · run 20261204T143405Z_ma_scientific_13901 · 2026-12-04

**Scope.** Wording corrections only. **Nothing was recomputed.** The D11 files are preserved unedited (`D11_cycle1_addendum.md`, `D11_HA_prespecification.md`, `D11_HA_sensitivity_results.md`, `d11_out/*`). Where this addendum differs from them, it supersedes them for interpretation. All numbers are quoted from D11 or D12, which checked them against the saved JSON outputs.

I accept all D12 items. One small refinement is noted under MATERIAL-A, and one procedural clarification under m-viii. I disagree with no item.

## MATERIAL-A — remove the "OR ≈ 2–2.5 coherence" equivalence (D11 results §6)

The paragraph "Coherence with the cycle-1 quasi-positive control", with its claim that "T1D's association with DR/DQ risk markers … is of OR ≈ 2–2.5 size … labels with an enrichment of that size are essentially unreadable", is **withdrawn**. It compared two different quantities:
- the D02 ORs are **marginal**, T1D vs all negatives, and attenuated because 71 % of negatives are relatives;
- the planted ω = 2 OR (MH-OR 2.4) is **within** the 108 cells, and those cells are themselves defined by the DR/DQ risk stratum.

**Replacement wording.** Cycle 1 conditions on the DR/DQ risk stratum, age band and depth tertile. By design, this removes most HLA-DR/DQ-mediated T1D structure from the conditional readout. The planted curve shows that any **residual within-cell** signal would need strong enrichment in a highly TCR-readable trait to be detected. How large a plausible residual within-cell T1D signal would be is **unknown**.

*Refinement:* the removal is "most", not "all", because the strata are coarse (6 DR/DQ risk levels). Within-cell variation in other class II alleles, including DQA1\*01:01 (within-cell variance share 0.81), remains and can still carry structure.

## MATERIAL-B — the ω thresholds are optimistic, anchor-conditional bounds (D11 results §4, §6)

Add to the §6 sensitivity statement: *"The thresholds ω₅₀ = 4 (MH-OR ≈ 5) and ω₈₀ = 8 (MH-OR ≈ 14) are lower bounds on the enrichment a real signal would need. They are conditional on the A\*02:01 anchor, the most TCR-readable trait available (sAUC 0.977). For a less readable architecture, more enrichment is needed for the same power."*

It must not be read as "cycle 1 detects anything with MH-OR ≥ 14".

## MATERIAL-C — HLA-provenance caveat, fixed (replaces D11 results Limitation 1)

The provenance of the HLA annotations is not stated by the data contract.

**Dataset-internal features favour laboratory typing** (D02 §2.3–2.4):
- strongly uneven NA counts by locus;
- 44 wholly untyped repertoires;
- 9901 paralogue-absence coding, consistent with the DRB1 group in 710/761 evaluable genotypes;
- 18 haplotype-inconsistent genotypes;
- identical complete genotypes coinciding with extreme rare-clonotype sharing.

None of this proves laboratory typing. HLA-associated public TCRβ structure is an established phenomenon (DeWitt et al., eLife 2018, cited as reference 61 in the offline Vandoren et al. 2026 text; the citation is verified, the paper was not read). A within-cell sAUC of about 0.98 is therefore not by itself evidence of circularity.

**If the annotations were TCR-inferred:**
- the direct-target positive control (T-A/T-B/T-C) would be circular and uninformative;
- the direction of the planted curve (limited sensitivity at moderate enrichment) would be unaffected or stronger.

The cycle-2 conclusion is to be stated so that it does not collapse if provenance is later contradicted. The D12 §8 wording, adopted below, does this.

## MATERIAL-D — Part A summary: "attenuated, but not eliminated" is withdrawn (D11 addendum, MATERIAL-1 and conclusion)

Replace with: *"At α = 1e-3 the marginal Arm-M association was attenuated by conditioning to a non-significant residual (within-cell sAUC 0.525, p = 0.26). This is consistent with full explanation by within-cell covariate structure."* The same change applies to the MATERIAL-1 "Corrected wording" bullet.

## Minor items

- **m-i.** "INFORMATIVE" is a pre-specified formality: power at ω = ∞ ≥ 10/12 is near-tautological once T-A is detected. The scientific content is the planted power curve (ω₅₀, ω₈₀ with CIs), which is the primary cycle-2 sensitivity result.
- **m-ii.** §6 wording with CIs:
  - ω = 2: no detectable power, 1/12 (Clopper–Pearson 95 % CI 0.00–0.38), not "essentially none";
  - ω = 4: 8/12 (0.35–0.90), not "roughly two-in-three";
  - ω = 8: 11/12 (0.62–1.00).
- **m-iii.** All 54 planted p-values use the same 200 saved D05 null records. Replicate outcomes are therefore weakly dependent, and the critical value (0.5538, the 10th-largest of 200) carries Monte-Carlo error.
- **m-iv.** The ω = 1 calibration (6 replicates, tolerance ±0.043) excludes gross planting errors only. The stronger guarantees of correct null reference are:
  - exact reproduction of D05 null record b = 0 (|Δ| = 0);
  - the planted-margin assertion;
  - the fact that ω = 1 planting is algebraically a uniform within-cell permutation.
- **m-v.** For B = 40 the **raw** p floor is 1/41 = 0.0244. The **Holm-adjusted** floor for 2 targets is 2/41 = 0.0488. T-B and T-C therefore sit at the Holm floor, so their "DETECTED" status rests on effect size (8–12 null SDs), not on the formal p.
- **m-vi.** `StratifiedGroupKFold` stratifies on the full target vector, so the fold partition depends on test-fold target values. This is the same mild transductive property as cycle 1. It is benign here: the partition is identical in real and null runs, and fold statistics were verified invariant to test-fold labels. It stays on the limitations list.
- **m-vii.** The D11 freeze time (10:43:18) is asserted in prose, not independently verifiable. `d11_check.py` and `d11_design_labelfree.py` did not write to `runlog.jsonl`. From D14 onward, the first runlog entry records the sha256 of the frozen design file and of the scripts.
- **m-viii.** Tarone-type procedure, stated as coded in `d10_partA.py` lines 177–201:
  - Taking the 2,115,252 exact public junctions with global incidence c ≥ 5, compute the minimal attainable one-sided Fisher p for each, given the full-cohort margins (908 repertoires, 298 positive): `hypergeom.sf(c−1, 908, 298, c)`, i.e. all carriers positive.
  - Starting at k = 1, increase k by 1 until m(k) = #{rows with minimal attainable p ≤ 0.05/k} ≤ k.
  - Result: k = 530,989, threshold 9.4e-8, minimal testable incidence 15.
  - The observed minimum Fisher p of 3.5e-7 fails. It would pass only if the testable family shrank below about 1.4e5.
  - *Clarification:* margins are full-cohort and incidence is global, so this is a label-margin-only (label-free in content) count. It is not fold-wise.
- **m-ix.** In D11 Part A MATERIAL-4, the comparison "0.52–0.55 … far below the 0.765 that the cell prevalence itself attains" is withdrawn. 0.765 is a covariate→label AUC, not an achievable target for a TCR→label pipeline. The retained statement is: *labels carrying the full 108-cell structure are read by the exact-clonotype Arm-M pipeline at marginal AUC ≈ 0.52–0.55 (O/E keys). This is weak sensitivity to diffuse covariate-linked structure; it is not a positive-control failure.*
- **m-x.** The 49 clonotypes selected in all 25 A\*02:01 fits are **allele-plus-LD-haplotype-associated**. They are not A2-restricted or antigen-specific. They must not be reused as T1D features without fresh, pre-specified selection (D11 results §2 LD caveat and Limitation 5, carried forward verbatim).

## Adopted cycle-2 conclusion

Adopted verbatim from D12 §8; numbers as verified by D12:

> Cycle 2 asked whether the cycle-1 negative reflects a blind instrument. Two pre-specified readouts were executed after a written design freeze, with the T1D label used only as a stratification variable and as per-cell positive margins, never as a target or feature. (i) The unchanged cycle-1 pipeline recovers HLA carriage strongly: A\*02:01 at stratified AUC 0.977 within 216 cells (108 covariate cells × T1D) against a within-cell permutation null of 0.495 ± 0.032 (p = 0.0099 at B = 100, effect +0.483), stable across five partitions, unchanged under one-repertoire-per-pseudo-family restriction, with 49 clonotypes selected in all 25 fits; DQA1\*01:01 0.948 and DPB1\*04:01 0.759 are also read (Holm p = 0.049, at the B = 40 floor, effects 8–12 null SDs). Cycle 1's negative is therefore not attributable to a globally insensitive assay — conditional on the HLA annotations being independent of the TCR data, which the data contract does not state and which dataset-internal features (per-locus NA patterns, 9901 structural-absence coding, haplotype-inconsistent genotypes) support but do not prove. (ii) Planting a pseudo-disease with T1D's exact per-cell margins and carrier-weighted enrichment for A\*02:01, evaluated with the exact cycle-1 C1 statistic against the saved D05 within-cell null (calibration at ω = 1 passed), gives power 1/12 at realised MH-OR 2.4, 8/12 at 5.1 (CI 0.35–0.90), 11/12 at 13.9 and 12/12 at ω = ∞. Because the anchor is the most TCR-readable trait available, these are lower bounds on the enrichment a real signal would need. Conclusion: the cycle-1 WEAKENS verdict is informative only against strong, HLA-like-architecture exact-public-clonotype signals — many moderately public clonotypes consistently shared across patients — and is uninformative about moderately enriched, private, similarity/motif-level or abundance-level signals, and about signals mediated by less TCR-readable traits. No biological or mechanistic claim about T1D follows; the HLA-associated clonotypes identified here are allele-plus-haplotype associations and must not be reused as T1D features without fresh pre-specified selection.

**Status:** cycle 2 is executed and reviewed (D12: ACCEPT WITH CORRECTIONS). The corrections are applied by this addendum and have not been independently re-reviewed.
