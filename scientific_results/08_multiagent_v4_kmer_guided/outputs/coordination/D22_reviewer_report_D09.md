# D22 Reviewer report — review of D09 (H3 sparse 4-mer burden) and Coordinator decision DEC-06, cycle 2
# Archived verbatim by Coordinator, run 20261211T160500Z_ma_scientific_4985. Status: COMPLETED (19 tool uses, ~3 min).

**Review D22: D09 (H3 sparse 4-mer burden) and DEC-06**

**Bottom line:** DEC-06 reaches the right conclusion for the wrong main reason. The frozen decision rule already says H3 is not supported, so this isn't an illegitimate post-hoc override. Recommendation: **revise**, mostly wording, with one material change to the marginal claim.

### 1. What I inspected (read-only; nothing re-run)
- D09_frozen_plan.md (all), D09_frozen_plan_addendum_DV1.md (all).
- D09_main_dauc_table.tsv, D09_DV1_dauc_table.tsv (all).
- Parts of D09_main_results.json (null means, stability, D2), D09_sensitivity_results.json lines 34–300, D09_verify_outputs.json (null calibration), D09_DV1_crossfit_results.json (D2 block).
- Code: d09_common.py lines 186–303 (`ols_eval`, `burden_engine`); d09_crossfit.py lines 56–81. I only searched the null-generation code in d09_run_main.py (line 45).
- First 3 lines of the exploratory motif TSV. File timestamps, via the order Glob returned them.
- State files: only the E-D09 and DEC-06 bullets, plus the H3 lines of the current state file.

### 2. Confirmed vs suspected

**Confirmed: the bias mechanism is real.** Motifs are scored on training rows only (d09_common.py 244–251), and the burden coefficients are fitted on those same rows (282–284). No test labels enter either step. The result is inflated coefficients that hurt held-out ranking, so under the null dAUC centres at −0.046, not 0.

**Confirmed: the frozen p-value is still valid against its stated null.** Every null replicate re-runs the same selection and fitting. The addendum itself says so (line 9). So "the statistic is biased" is a reason to distrust the *effect size*, not the *test*. DEC-06 treats it as a reason to distrust the test, which is wrong.

**Why a negative dAUC can "reject":** the test is one-sided against the null's upper tail, with p = (1 + #null ≥ obs)/601. −0.0224 sits above about 98% of null values. That means the burdens hurt discrimination less than expected under the null. It does not mean they improve it: the bootstrap CI is [−0.0326, −0.0124], entirely negative.

**Confirmed: the frozen rule already gives "not supported".** Plan §6 requires p ≤ 0.025 **and** dAUC_HX ≥ 0.01 **and** CI lower bound > 0. The result falls into the frozen category "statistically detectable, negligible". DEC-06's conclusion therefore matches the frozen gate; it does not loosen it.

**Suspected only: null miscalibration.**
- Real baseline AUC is 0.836 vs a null mean of 0.803, and only 1.5% of null label sets reach it (verify_outputs line 43). This plausibly comes from the shrunken L2-logistic fit used to generate null labels.
- But within the null, dAUC barely tracks baseline AUC (r = 0.029, sensitivity line 30). So this is plausible but not shown to shift the dAUC null.

**Fragile result:** 12 of 600 null values ≥ the observed value. The Monte Carlo 95% range for p is roughly 0.011–0.035, which straddles 0.025.

**DV-1 (post-hoc cross-fitting) is valid.**
- Selection is done on inner-training rows, burdens on inner-held-out rows, and coefficients are fitted on the outer fold using those honest burdens (d09_crossfit.py 63–80).
- The test-row burdens come from motifs selected on the full outer fold. m is fixed at 100, so there is no tuning.
- The addendum was written before the DV-1 runs (file order: main results, then addendum, then DV-1 results). Timestamps are weak proof.
- Minor: burdens from the three inner splits come from different motif sets and aren't re-centred. This probably weakens the coefficients (conservative), and the null includes the same effect.

**Suspected reporting slip:** in D8 the coefficient values for m400 are identical to m100 (sensitivity lines 50–53 vs 67–70). They were probably only stored for m=100.

### 3. Not verified
- The null-label generation code beyond line 45; that DV-1 nulls re-run the inner selection; the bootstrap code.
- That the first D2 block in the DV-1 JSON is B0 (I inferred this from the order).
- The dense-composition (Kc) comparator AUC of about 0.43.
- Earlier unreviewed D10/D12/D17/D18 outputs.

### 4. Overstated claims and corrected wording
- **DEC-06 "statistic biased, so not accepted":** should read "The frozen test rejects (p = 0.0216, fragile) but dAUC_HX = −0.022 (CI entirely below 0) fails the frozen support criteria, giving the frozen category 'detectable, negligible'. The rejection shows a weak departure from an additive B0+HX logistic null, not a gain in discrimination. Plan §8: it does not establish independence from HLA."
- **"Corrected analysis is null":** DV-1 doesn't replace the frozen test. Report both, with DV-1 labelled post-hoc.
- **Marginal claim B0 +0.0042:** should read "a weak, post-hoc marginal association that is not robust and is plausibly HLA- or depth-linked." The support:
  - Thinning cuts it from +0.006 to +0.0003, which trips the frozen weakening flag. This could be a depth artefact or simply lost power.
  - HLA-identical grouped CV gives +0.0012 [−0.0028, 0.0055].
  - In DV-1 D2 the burden predicts DR4 among negatives (AUC 0.527, p = 0.035) and DQ8 (0.531) at least as well as it predicts T1D (0.519). That meets the D05 weakening criterion.
  - It adds nothing beyond dense 3-mer composition (−0.0011 [−0.0027, 0.0008]).
  - Positive: sparse-band motifs beat common-band ones marginally (+0.0094 [0.0027, 0.0156]), and the enriched set is more stable than chance under B0 (p = 0.005). Under HX, stability is not above chance (p = 0.073).
- **"Stable T1D-enriched rare motifs (HVVW 8.4% vs 1.3%)":** should be "repeatedly selected across overlapping training folds." The witness rates are computed on the whole discovery set, so they are inflated by selection from about 79k candidates. They are not validated or disease motifs. The filename carries "EXPLORATORY" and plan §5 says the same, but the TSV itself has no caveat.

### 5. Minimum corrections
- **Material:** (i) restate DEC-06 using the frozen §6 category and drop "biased" as grounds against the p-value; (ii) list all the triggered weakening flags alongside the marginal claim.
- **Wording or reporting only:** the Monte Carlo uncertainty on p; "possible, not shown" for calibration; the motif-list wording; the D8 coefficient duplication.
- **Sensitivity framing:** D8 shows the method picks up genotype structure only weakly (DR3 +0.035, DR4 +0.039 at m100). So the null HX result means "not detectable at this sensitivity", not absence.
- **Not needed:** recalibrated nulls or more runs. The frozen rule already settles H3.

### 6. Proportionality
Nothing here is statistically invalid. The frozen estimator has low power because of the overfitting it builds in, which is a design weakness, not leakage. DV-1 is sound and only weakly informative. The marginal signal is real at the nominal level but small and confounded-looking.

### 7. Verdicts
- **DEC-06:** legitimate conclusion, partly wrong reasoning. Revise the wording.
- **DV-1:** valid post-hoc analysis, correctly labelled. HX is null (−0.0006, p = 0.34).
- **Marginal claim:** acceptable only as a weak, non-robust, possibly HLA- or depth-linked exploratory association.
- **H3 overall:** no detectable HLA-conditional sparse-motif burden increment at this sensitivity; the frozen support criteria are not met.

Files referenced:
- /workspace/results/statistics/D09_frozen_plan.md
- /workspace/results/statistics/D09_frozen_plan_addendum_DV1.md
- /workspace/results/statistics/D09_main_dauc_table.tsv
- /workspace/results/statistics/D09_main_results.json
- /workspace/results/statistics/D09_DV1_dauc_table.tsv
- /workspace/results/statistics/D09_DV1_crossfit_results.json
- /workspace/results/statistics/D09_sensitivity_results.json
- /workspace/results/statistics/D09_verify_outputs.json
- /workspace/results/statistics/D09_motif_candidates_EXPLORATORY.tsv
- /workspace/work/statistics/d09_common.py
- /workspace/work/statistics/d09_crossfit.py
- /workspace/work/statistics/d09_run_main.py
