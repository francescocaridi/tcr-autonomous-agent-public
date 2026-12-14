# Amendment C2-A: pre-observation interpretation clarifications for Cycle 2 (H2')

- **Author:** tcr-ma-coordinator, V3 Continuation 3 (finalisation).
- **Status:** written AFTER the D14 pre-results review (results/coordination/14_reviewer_cycle2_prereg_review.md, verdict "GO WITH NON-BLOCKING CORRECTIONS") and BEFORE any Cycle 2 real-label computation. At writing time results/statistics/04_cycle2_primary/ does not exist, and no Cycle 2 real-label statistic has been computed or seen by any agent.
- **Scope:**
  - Reporting, interpretation and post-processing only. The frozen code (c2_run.py, c2_core.py) and the frozen preregistration (design_preregistration_cycle2.md) are NOT modified.
  - The primary test P4, its single-step minP, B = 9999, perm seed 20261212 and alpha = 0.05 are unchanged.
  - Where this amendment and the preregistration differ on interpretation wording, this amendment takes precedence. Where they differ on the statistical procedure for P4, the preregistration stands. This amendment does not alter P4.
- **Proof of ordering:** Statistics will record the sha256 and mtime of this file in the pre-run provenance record, before executing the real-label command.

## 1. Adopted Reviewer clarifications (verbatim adoption)
Clarifications **C-F1 to C-F9** in Section 4 of results/coordination/14_reviewer_cycle2_prereg_review.md are adopted in full. Briefly:

| ID | Topic | What it requires |
|---|---|---|
| C-F1 | R2-9 sparse/dense | Applied manually. The `dense_shift` flag is reported only as "nominal dense shift in ≥1 representation". Dense takes precedence. fdr_hat = null gives "undetermined". No classification if P4 > 0.05. |
| C-F2 | Leading representation | All representations tied at the minimum component_raw_p. Supportive classifications must hold in every leading representation; weakening caveats apply if they hold in any one. |
| C-F3 | Candidate maxT p | Corrected for float32 exclusion of the observed row. Floor 1/(B+1). |
| C-F4 | Individual significance | Within-representation scope; p_perm_two_sided is never used for significance; low-count features are described as rare k-mer differences. The cross-grid criterion is replaced by Section 2(c) below. |
| C-F5 | P4adj | Exact test of the global null only. Deflated and conservative under label-covariate alignment. Prescribed wordings for the outcome combinations. |
| C-F6 | P4 rejection | Phrased as non-exchangeability with respect to private-junction central k-mer profiles (exploratory), with the stated alternatives (latent population/batch/construction structure; privateness composition). Directionality is not required. |
| C-F7 | R2-3 null wording | Point estimates with exact Clopper-Pearson bounds. "Power ≥ 0.8" and "bounds" are not used. |
| C-F8 | Conditional flags | Not interpreted if P4 > 0.05. A P4adj-only positive is hypothesis-generating. No descriptive p is a finding on its own. |
| C-F9 | MC intervals | Clopper-Pearson intervals for any permutation p used near 0.05. |

## 2. Coordinator decisions on the Reviewer's optional suggestions (F10)
(a) **Hash verification (adopted, mandatory).**
- Before the real run, Statistics verifies the sha256 of c2_run.py, c2_core.py and the design document against freeze_manifest_cycle2.json, using a saved script.
- **Any mismatch means ABORT.** No real-label run takes place, and the issue is reported.

(b) **Label-covariate alignment descriptive (adopted; post hoc, descriptive only).**
- Definition: ρ_Z(y) = ‖(I−H_Z)w_y‖² / ‖w_y‖², where:
  - w_y = weights_from_labels(y);
  - Z is the frozen label-free covariate matrix P["Z"] = [1, private fraction, mean eligible length, 5 C2 PCs];
  - H_Z is its projection matrix.
- It is reported for the observed y, together with its permutation reference over the same Yall rows (perm seed 20261212, B = 9999). Report the lower-tail p, the null mean and the null 2.5%/97.5% quantiles.
- Use: it only conditions the P4adj reading under C-F5. A low ρ_Z means labels align with the covariates, so P4adj is deflated. It is never evidence for or against H2'.
- Also report Z's rank and the fraction of standardised-C2 variance captured by the 5 PCs (label-free).

(c) **Cross-representation (grid-level) candidate p (adopted; replaces the C-F4 Bonferroni criterion for calls).**
- For each written candidate j (top 25 per representation):
  - p_grid(j) = #{r ∈ 0..B : max_g M_g[r] ≥ |d_j| − 1e-6} / (B+1);
  - M_g[r] are the per-representation max|d| components (P4 columns 0, 2, 4, 6) in permutation_statistics.npz;
  - row 0 is the observed vector;
  - floor 1/(B+1).
- This is single-step maxT over all features of the 4-representation grid. All features share the exact permutation SD 0.2.
- **Calls:** "significant across the four-representation grid" requires p_grid ≤ 0.05. The Bonferroni p* ≤ 0.0125 is reported only as a conservative cross-check and is not used for calls. "Individually significant within representation" follows C-F3/C-F4 (p* ≤ 0.05).
- Candidate claims of any kind are made only if P4 ≤ 0.05 (C-F8 / R2-11).

(d) **Determinism (noted).** Multithreaded BLAS may not be bitwise reproducible. A rerun with identical seeds may differ in the last float digits. This does not affect the interpretation.

## 3. Additional wording corrections (Reviewer Section 7)
- **Preregistration Section 1.** "Supported" is read as "exploratory support", per R2-12. Directional localisation is not a requirement for "association detected", because H2' is two-sided (C-F6).
- **N0 calibration.** Described as "consistent with nominal or mildly conservative (0.038; about 1.8 effective SE below 0.05)".
- **Flank-spill reading.** Simulated "removal by P4adj" is at least partly global deflation from label-covariate alignment. P4adj's retention of a central signal under a co-occurring covariate shift was not simulated.
- **Shortcut validation.** The base-null power shortcut was checked against exact nulls in 3 replicates only. That is limited validation.

## 4. Post-processing discipline (anti-flexibility)
1. Statistics writes ONE post-processing script implementing Sections 1-2: the R2-9 manual classification, leading representation(s), p*, p_grid, ρ_Z, the C-F9 intervals and the exact C-F7 bounds.
2. The script is tested FIRST on the existing random-label dress-rehearsal outputs (work/statistics/03_cycle2/dress_rehearsal_random/). That rehearsal is not rerun.
3. The script's sha256 is recorded BEFORE the real-label run.
4. After the real-label run, it is applied UNCHANGED to the real outputs.
5. Any later fix is labelled a post-observation correction, with the original output preserved.
6. Real-label outputs of the frozen run go only to results/statistics/04_cycle2_primary/ (written by c2_run.py). Post-processing and the results report go to new files in a separate directory.

## 5. What remains unchanged
- R2-1 (primary decision, MC-borderline labelling).
- R2-2 (cross-cycle Holm over {P1, P2, P3, P4}).
- R2-6 (B0 never evidence for H2').
- R2-7 (with the C-F6 qualification).
- R2-8 and R2-10 (with C-F2).
- R2-12 (exploratory scope; no antigen-specificity, mechanism or validation claim).
- The holdout remains excluded. This is an exploratory analysis on previously explored data.
