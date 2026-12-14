# D20 Reviewer report — review of D14 (H8/H9), cycle 3
# Archived verbatim by Coordinator, run 20261211T160500Z_ma_scientific_4985. Status: COMPLETED (20 tool uses, ~3.5 min).

**D14 review (D20): DEV-1 correction, H8 primary and positive controls, H9 anatomy and imprint score**

**Recommendation: revise, mostly in wording; no redo.** I found no leakage and no error in the corrected code. The overall conclusions stand. The H8 p=0.039 and two of the claims need rewording. I read files and code only; I did not run anything.

### 1. What I inspected
- `/workspace/results/coordination/D14_statistics_handback_archive.md` (all of it).
- `D14_frozen_plan.md` lines 26–100 and `D14_frozen_plan_addendum_DEV1.md` (all).
- `D14_H8c_dauc_table.tsv` (all) and the `hyper_real_column` block of `D14_H8c_main_results.json`.
- `D14_key_results_and_deviations.json`, `D14_DEV1_masked_kernel_diagnostic.json`, `D14_verify.json`, `D14_H8_sensitivity_posctrl.json`: targeted searches only.
- Code: `d14_common.py` lines 57–246 (the masking step and the `run_engine2` engine), `d14_h9_imprint.py` lines 25–55 and 79–85, `d14_h8_main.py` lines 26–62 (searched).
- Not inspected: `D14_H9_anatomy_results.json`, `D14_H9_imprint_results.json`, `dc.resid_gram`, the `.npz` arrays. My H9 numbers come from the handback and key-results JSON.

### 2. Confirmed vs suspected errors
**Confirmed errors: none in the corrected code.**
- **The DEV-1 fix is correct.** The corrected path (`d14_common.py` lines 193–195) takes the masked, residualised Gram and re-residualises it on Z using training-fit coefficients. That is exactly the primal form: stratum-expanded residualised features, residualised again on Z. The diagnostic agrees:
  - Run 1: maximum df 791 versus a training n of 726, and GCV chose λ=1e-3.
  - Corrected: maximum df 726, and the corrected kernel matches the primal solve to 4.8e-14 (reported).
- **The DEV-1 handling was legitimate.**
  - Run 1 is kept unchanged.
  - The addendum (12:36:55 CET, as reported) predates the corrected run, which started about 12:37:16 (end time 12:39:33 minus 137 s).
  - The decision rule is unchanged, and the fix is applied identically to real and null outcomes.
  - The fix implements the plan's own stated intent ("= Kc × stratum interaction").
  - Run 1 was itself "not detected", so there was no incentive to change the result.

**Suspected artefact behind p=0.039 (likely; not verifiable without fold-level outputs):**
- **λ at the grid bound:** M1 and M3 have λ at the upper bound in the same 44/50 folds, with the same minimum λ (3.16). In those folds the predictions are essentially the baseline M0.
- **M3 cannot reduce to M1:** the 2-block weight grid excludes θ=1. M3 picked weights (0.95, 0.05) 13 times and (0.05, 0.95) 37 times (`D14_H8c_main_results.json` lines 1003–1005). In the few folds off the bound, M3 at weights (0.95, 0.05) is approximately M1 with the shared k-mer block shrunk about 5% more, plus a small stratum-specific term.
- **Mechanism:** with real labels, M1 hurts within-stratum AUC (M1−M0 = −0.0012, p=0.997, below 99.7% of the null). Extra shrinkage therefore recovers a little: M3−M1 = +0.00015, about 5 of roughly 35,400 within-stratum pairs.
- **Why the null misses it:** in null draws M1 is rarely degraded (null mean of M1−M0 is −0.0001), so the null of M3−M1 sits at zero.
- **Consequence:** the p-value reacts to how the real data depart from the baseline model on the k-mer side. It is not specific to effect modification. The bootstrap CI [−0.0001, 0.0004] includes 0 and disagrees with the p-value.

### 3. Unverified computations
- The 4.8e-14 primal match, the 1e-16 match against sklearn, and the p-value recomputation (reported in `D14_verify.json`).
- That `resid_gram` trace-normalises the kernel.
- All H9 AUCs and confidence intervals.
- Whether the V/J frequencies used in H9 are computed from unique sequences or from `templates`.

### 4. Overstated claims and corrected wording
- **H8 primary.** The formal frozen-rule category ("statistically detectable, negligible") is correct and should be stated. Suggested wording: "Nominal p=0.039 for +0.00015 within-stratum AUC, with a CI including 0. M3 never beats the no-k-mer baseline. This most plausibly reflects tuning and shrinkage behaviour (λ at the bound in 44/50 folds; the weight grid excludes θ=1), not HLA-restricted structure. Not evidence for H8."
- **Sensitivity.** "Effect-modified signals ≥0.03 would probably have been detected" is too strong. Suggested wording: "In a constructed, strongly imprinted genotype interaction (PC-B; about 460 negatives; weaker baseline without the fine HLA terms; null q95 0.021), detection was about 95% at median dAUC 0.115, 60% at 0.027 and 0% at about 0. Sensitivity to diffuse or weak disease signals in the full design adjusted for fine HLA (null q95 0.00009) is not directly established."
- **H9 "imprint mostly carried by V/J/length".** Not supported as worded:
  - Central 3-mers alone score higher than V/J/length alone for all three targets (0.937–0.971 vs 0.882–0.918).
  - The increments run both ways: deep-central beyond germline +0.018 to +0.027; germline beyond deep-central +0.012 to +0.045.

  Suggested wording: "The imprint is largely shared between germline-usage and central-composition representations, and each adds a modest non-redundant increment."
- **"Independent HLA information" in deep-central 3-mers.** Replace with "beyond the measured germline-usage summaries". Deep-central 3-mers still contain V/J-encoded residues and V-specific trimming.
- **Imprint share "essentially all".** Replace with "most (point estimate about 1.0; CI 0.78–1.26)". The CI ignores training variability.
- **"Imprint".** Treat it as association between HLA and TRB composition, not HLA-driven thymic selection. Ancestry and shared family germline (433 first-degree relatives; only 23 HLA-identical pairs available for grouping) remain alternative explanations. The investigators already acknowledge this.

### 5. Minimum corrections
- **Material (wording of the conclusions of record):** the H8 primary rewording, the sensitivity rewording, and the "mostly V/J/length" rewording above.
- **Optional, cheap, no new label use:** from saved outputs, tabulate fold-level λ, weights and M3−M1. Alternatively, check the correlation between M1−M0 and M3−M1 across the saved null draws. This would confirm or refute the shrinkage mechanism. It is not needed for the null conclusion.
- **Wording only:** label the H9 CIs as optimistic, and state that the bridge from "statistically detectable, negligible" to "weakened" is the specialist's interpretation.

### 6. Proportionality
- **Invalid:** H8 run 1 only (correctly set aside).
- **Valid but weakly informative:**
  - The H8 corrected p-value.
  - The PC-B mapping to H8 sensitivity.
  - The size of the H9 increments, which are near the AUC ceiling and have no permutation nulls. They are corroborated by grouped CV and the first-degree-relative subgroup; the control-only subgroup CI includes 0 for DQB1\*06:02.
- **Valid and no leakage:** the H9 imprint-score analysis. Inner folds split only the training rows. Imprint models are fit on inner-training negatives, with filtering and standardisation fit on those rows only. Test rows are scored by the mean of the 5 inner models, using no test labels or test HLA (`d14_h9_imprint.py` lines 42–52).
- **Null design:** parametric bootstrap from a logistic fit on all data, with λ and weights re-tuned per draw. Valid for "no k-mer signal beyond B0+Hx", but not calibrated for M3−M1 when the shared k-mer block behaves differently, as it does with real labels.
- **No new analyses are needed.**

### 7. Verdicts
| Claim | Verdict |
|---|---|
| DEV-1 fix and how it was handled | Accept |
| H8: no detectable HLA-restricted 3-mer structure | Accept with qualification |
| p=0.039 as evidence of effect modification | Reject; report as a non-specific nominal result |
| Sensitivity "≥0.03 probably detected" | Accept with qualification (reword) |
| H9: central region keeps HLA predictivity beyond germline summaries (3/3) | Accept with qualification |
| H9: "imprint mostly carried by V/J/length" | Reject as worded; revise |
| H9 imprint score captures the marginal T1D 3-mer gain; no leakage | Accept with qualification ("most") |
| Fine genotype adds beyond the imprint (+0.021 [0.001, 0.042]) | Accept with qualification (CI lower bound near 0) |

**Overall: revise, wording-level only.**
