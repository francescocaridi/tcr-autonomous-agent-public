# D16 reviewer handback (verbatim content; saved by Coordinator)
Run 20261205T203827Z_ma_scientific_32093. Reviewer is read-only; this file is the Coordinator's transcription.

---

# D16 Review: Cycle 3 (Hamming-1 V-agnostic CDR3b families after template-level rarefaction)

Recommendation: accept with moderate revisions to wording. No critical error. The frozen categories (H1-M SUPPORTED-up, H1-C WEAKENED, H2 INCONCLUSIVE, H3 WEAKENED) are computed correctly and applied as frozen. Three interpretive statements go beyond the evidence and should be reworded (M1-M3). None of the needed changes alters a frozen readout.

## 1. Inspected
Read in full: results/statistics/c3_results.md; work/statistics/c3_plan_FROZEN.md; protocol sections 5, 5.1, 6; D7 review section 9; c3r_screen.py, c3r_diag.py, c3s_h3.py; c3_diag_labelfree.json, c3s_h2.log, c3s_h3.log.
Read in part: c3s_h1.py lines 95-224; c3s_h1.log (checks, readouts, Holm, categories); c3s_h2.py (grep LRT and gate); c3r_build.py (grep rarefaction, label reads, conv flag, collision check); c3r_build_full.log (grep); c3r_screen.log (grep: no "resumed" line, ends DONE); c3_s4_families_EXPLORATORY.json (CSAS.LNEKLFF and CAISESG.GSTEAFF entries).
Not inspected: c3s_common.py, c3s_s4.py, c3s_s4_summary.py, H2 accumulator code in c3r_build.py, hashing internals, c3_h1_readouts.json, c3_h2_s3.json, c3_fwer_families.tsv, top-families TSV, c3r_screen_meta.json, file timestamps. No computation reproduced.

## 2. Supported
- Representation/leakage: build reads no labels (c3r_build.py:1); family keys fixed, radius 1, V-agnostic, 3 N- and 3 C-terminal positions never wildcarded (V-agnostic follows D7 9a). Freezing chronology rests on documents (timestamps not checked).
- H1-M: permutation null, hypergeometric z, Holm over 4, maxT (c3s_h1.py:126-130, #{T_b >= |z|} via searchsorted) correct. Dense, diffuse shift: 0 FWER families, plug-in FDR 0.58.
- H1-C variance: algebra checked; with M = I - WZH^-1Z', Var(x'ME) under Var(E)=W equals x'Wx - a'(2H^-1 - H^-1Z'WZH^-1)a (c3r_screen.py:114-117, 302); exact for ridge-projected score; projection removes intercept exactly (unpenalised). Null mean of mean z^2 0.9975 consistent with correct scaling.
- H3 nesting sound: inner fits masked to inner-training (c3r_screen.py:195-210); training features inner OOF; outer-test features average 5 inner selections (c3s_h3.py:55-70); scaler fit on outer training; inner splits re-derived and matched; permuted control 0.496. Family filters and T* use all 908 (label-free, harmless).
- H2 INCONCLUSIVE applied correctly (c3s_h2.log:3: upper bound 0.2034 > 0.2); not re-expressed post hoc.
- H3 WEAKENED correctly applied (upper 0.0044 < 0.02).
- Deviations 1-6 disclosed and harmless.

## 3. Errors
Confirmed: none affecting validity.
Suspected, moderate effect on interpretation (S1): why the H1-C null is wide.
- Mechanism (reviewer analysis, not computed): permutation fixes the residual norm sum (y_pi - ybar)^2 = N ybar(1-ybar); the Bernoulli bootstrap does not (c3r_screen.py:154). Each repertoire's Pearson term (y* - p)^2/w has variance (1-4w)/w, very large when p near 0. 36 repertoires p < 0.01, 129 p < 0.05 (c3s_h3.log:1). One y*=1 draw in such a repertoire shifts z_C upward for every family it carries (median burden ~68k families) -> replicate-level common shocks. Fits null mean-z^2 97.5th pct 1.081 vs 1.007 under permutation (c3s_h1.log:13,15) and count SD 88 vs 32. One-step linearisation may overstate residuals for flips in quasi-separated region. "Immaterial to first order" holds for the mean of the score, not its spread.
- Effect: if y|Z model is adequate, null remains valid (unconditional size), so not invalid; but part of insensitivity comes from null construction, not the conditional estimand. Further weakens "informative null" and "covariate-explained".
- Check: regenerate Y* (seed SEED+3300, stored p_null); tabulate replicate up-counts vs number of y*=1 draws among repertoires with p < 0.05. Reporting only; cannot change frozen category.
Suspected, minor (S2): CSAS.LNEKLFF and V resolution: 29 member rows split 16 "TCRBV20" (family-level) and 13 "TCRBV20-01" (c3_s4_families_EXPLORATORY.json:185-193). Family-level V resolution is batch-associated (D7) -> possible batch marker. Check: cross-tab carriers by V-resolution status and batch flag before naming it again.

## 4. Unsupported or overstated claims
- M1 (c3_results lines 23-24 "not present conditional on..."; line 135 "covariate-explained"): the frozen rule is met mechanically, but evidence only shows not detectable conditionally. H1-C point excess (389 vs 279, ~+110) is ~46% of H1-M excess (~+240), against a null ~2.75x wider. Post hoc burden model on full Z: CI [-0.52, 0.77] (c3s_h2.log:38), includes marginal 0.45 (burden nearly collinear with log10 rarefied rows, slope 2.14). Wording: "not detectable conditionally; not separable from age and diversity".
- M2 (line 141 "explained by age alone, conditional p 0.20"): beta/SD 0.45 -> 0.13, CI [-0.07, 0.32] (c3s_h2.log:35): ~70% attenuation, not full explanation. Omits that conditioning on rarefied unique rows alone reverses sign (-0.73, p 0.003; c3s_h2.log:36). Simpler reading: at T* = 55,901 templates median repertoire keeps 47,314 unique rows (c3r_build_full.log:12), so burden mostly measures inverse clonality (plan section 2 caveat). "Younger repertoires carry more families" inferred from attenuation; no label-free burden-vs-age estimate shown.
- M3 (lines 128, 297-300 "informative null"; "representation is sensitive"; "against that positive control, no detectable T1D-associated structure"): PC1 is a marginal permutation test of a strong HLA effect (119/817 carriers); does not calibrate the conditional bootstrap design, nor weaker/private/HLA-mediated T1D structure. DQB1*06:02 is in Z and PC1 families attenuate under H1-C. Section 12 omits diversity/clonality from the listed conditioning set.
- Minor: line 228 "convergent public recognition" -> "HLA-restricted selection" (recognition implies antigen specificity). "Mostly V-heterogeneous" compares two selected lists; no FAM_CONV baseline for top-V fraction.

## 5. Corrections
| Priority | Correction |
|---|---|
| Material | None |
| Moderate | Reword M1-M3. In section 0 table, qualify H1-C as "WEAKENED (frozen rule); weakly informative: PC1 validates marginal sensitivity only". State that H1-C conditions on diversity and clonality. |
| Moderate (optional, cheap) | S1 replicate tabulation; S2 V-resolution/batch cross-tab for CSAS.LNEKLFF. |
| Cosmetic | D1 passes on point estimate; CI-implied shift [0.0052, 0.0102], upper end exceeds 0.01 (c3_diag_labelfree.json:9-15; rule as frozen c3r_diag.py:67); report it; immaterial (~18% of 4.3% burden gap). State that H3 bootstrap CI treats OOF predictions as fixed. |

## 6. Proportionality
Report already gives informativeness bound and says null is not evidence of absence. No second rarefaction draw, radius grid or Pgen work recommended. Section 13.1 (stop refining this family) is sound.

## 7. Verdict per finding
| Finding | Validity | Informativeness | Verdict |
|---|---|---|---|
| Rarefaction design and D1 | Defensible: model-based size neutrality, small residual slope checked | Adequate; aggregate only | Valid |
| Family definitions, V-agnostic | Label-free, fixed in advance (per documents) | Mixes generation-driven sharing (no Pgen) | Valid |
| H1-M SUPPORTED-up | Valid | Diffuse burden/clonality shift, not family-specific | Supported as worded in 3/12; "covariate-explained" overstated (M1) |
| H1-C WEAKENED | Valid if y|Z adequate (not verifiable) | Weakly informative; wide null (S1) | Category correct; "informative" overstated (M3) |
| maxT / FWER (0 T1D families) | Valid | - | Supported |
| PC1 / PC2 | Valid | PC1 marginal only; PC2 circular | Supported in a narrow sense |
| H2 INCONCLUSIVE | Valid | Near margin | Supported |
| H3 WEAKENED | Valid, nested, no leakage | Informative (upper 0.0044) | Supported |
| Post hoc age-burden claim | Exploratory | - | Overstated (M2) |
| S4 candidates | Descriptive | Winner's curse; possible batch link (S2) | Hypothesis only |

## 8. Advisory for the single remaining cycle (risks only)
(a) Design-based age handling (age-overlap restriction or within-stratum permutation): positivity (overlap region may be small; single-label strata contribute nothing); strata fixed before any TCR statistic; residual confounding within strata (steep childhood age effects, study-group mix FDR siblings vs CTRL adults, batch, sex); FDR relatives within strata break exchangeability; within-stratum diversity differences will again drive family counts unless global burden is handled, otherwise a positive result is not family-specific. Upside: permutation fixing per-stratum label counts avoids S1; leaving HLA out of conditioning keeps HLA-mediated structure (protocol 5). Pre-specify what a null would mean.
(b) Screen within HLA risk-haplotype carriers: needs DQA1+DQB1 typing (incomplete; missing-typing handling fixed in advance; may be batch-linked); carrier negatives mostly FDR (relatedness concentrated); age confounding remains; residual HLA heterogeneity (DQ2.5 vs DQ8 vs heterozygotes, DR linkage); subgroup selection needs prior justification; no matched positive control (DQ6.2 rare in T1D); islet-reactive clones may be too rare to reach occupancy >= 10 after rarefaction; a null would be weakly informative unless sensitivity addressed.
(c) Other: age- and depth-adjusted but HLA-marginal estimand (cannot separate genotype-mediated association from disease process), or label-free characterisation of age-clonality-burden structure (little multiplicity risk; no T1D claim).
For any option: >= sixth look; keep one primary statistic; freeze gates before real-label results; named families hypothesis-generating only.
