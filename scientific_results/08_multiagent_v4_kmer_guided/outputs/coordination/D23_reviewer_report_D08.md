# D23 Reviewer report — review of D08 (shared engine, H6, checks A1-A4), cycle 2
# Archived verbatim by Coordinator, run 20261211T160500Z_ma_scientific_4985. Status: COMPLETED (19 tool uses, ~3.5 min).

**D23 review of D08 (cycle 2): engine, H6, and checks A1–A4**

**1. What I inspected (read-only; I re-ran nothing)**
- Results files in /workspace/results/statistics/:
  - D08_frozen_plan.md (all of it)
  - D08_key_results_and_deviations.json (all of it)
  - D08_H6_dauc_table.tsv
  - Targeted searches in: D08_A0_engine_verification.json, D08_verify.json, D08_A1_splithalf.json, D08_A3_hla_covariate_assoc.json, D08_A4_eqyv_diagnostics.json, D08_H6_main_results.json
- Code in /workspace/work/statistics/:
  - d08_common.py, lines 55–346
  - d08_h6_main.py, lines 20–61, plus a search for the contrast definitions
  - d08_h6_sens.py (search only)
- State: the E-D08 lines of the cycle-2 state file, the current state file (search), and the D04 headings plus M6.
- Not inspected: null matrices, d08_engine_test.py, the A2/A3/A4 scripts, d08_rawpass.py, D08_A0_d03_lambda_bounds.json, D08_A2_dauc_table.tsv.

**2. Errors**

*Confirmed (interpretation, not computation): the "matched depth-matched singletons" claim was never tested in the marginal setting.*
- The B3 contrast compares E3 (B0e+Hx+Kexp) with E12 (B0e+Hx+Kt1m). Both are conditioned on Hx (d08_h6_main.py lines 50 and 82–83).
- No B0e+Kt1m disease model exists (lines 38–55). d08_h6_sens.py uses Kt1m only to predict HLA carriage among negatives (lines 48–57).
- Under Hx both increments are null (E3−E2 −0.0009; E12−E2 −0.0012). So the +0.0003 is the difference between two nulls and says nothing about the marginal +0.0142.
- Attributing the marginal gain to depth or sampling is therefore unsupported. B0e already adjusts for depth and compartment size.
- The subset results point elsewhere: marginal gain is +0.021 for T1D vs CTRL but +0.003 [−0.005, 0.010] for T1D vs FDR. That fits a genetic-background/HLA explanation better than sampling.

*Engine (d08_common.py): no leakage found.*
- The k-mer filter and standardisation are fitted on training rows (lines 121–134); the spline on training rows (174–176).
- Residualisation uses pinv(Z[tr]) and is applied to test rows with training coefficients (187–192, 260).
- GCV is computed per outcome column on training rows only, so null columns re-run λ and θ tuning (276–298). Test predictions use only Ytr.
- I checked the GCV algebra (RSS, df = rank(Z) + Σe/(e+λ)) and the out-of-fold prediction: both are correct.
- The E1 fix is confirmed: sex_missing indicator (lines 65, 177) and its own stratum (line 81).
- Minor, negligible: there is only one EMPTY row. When it is in training, its indicator fits it exactly; when it is in a test fold, the pinv coefficient is 0, so it is predicted as the male reference.

*Suspected, and it carries over to D13/D14 and A2: the parametric-bootstrap (pboot) null may be too narrow.*
- The null-generating logistic fits in-sample AUC 0.891 with 76 columns (D08_H6_main_results.json line 16). The cross-validated E2 AUC is 0.836.
- The pboot q95 is 0.0006, versus 0.0014 for the stratified-permutation reference.
- Over-fitted or misspecified (additive) HLA effects can make "beyond-HLA" pboot p-values anti-conservative when the kernel block itself encodes HLA.
- This does not matter for the H6 primary, which was not rejected. It does matter for A2 (S|H p=0.004, Kc|H p=0.004) and for D14 (p=0.039).

*Known by design: the bootstrap CIs ignore training variability.*
- For example, the primary CI [−0.0014, −0.0005] excludes 0. That should not be read as "Kexp harms" or as a tight bound.

**3. Computations I could not verify**
- None of the AUCs, nulls or p-values were reproduced.
- The sklearn agreement (2.2e-16) and the recomputed primary p (0.881) are taken from D08_verify.json.
- How Kexp/Kt1m were built from raw data, and the A2–A4 scripts, were not inspected.

**4. Overstated claims and corrected wording**
- **Marginal gain:** "Kexp's marginal gain (+0.014) adds nothing beyond whole-repertoire unique composition (E7−E6 −0.0007) and disappears under Hx conditioning. Whether depth-matched singletons give a similar marginal gain was not tested."
- **H6 primary:** the decision wording is correct. Add: "GCV chose the upper λ bound in 40/50 folds, effectively switching off the block. The smallest detectable effect was not quantified."
- **"Expanded compartment":** use "multi-template (templates≥2) junctions". Templates semantics are unverified, and Kexp composition largely overlaps Kc (PCs 75–87% explained). Drop "antigen-experienced" except as a hypothesis.
- **A4:** "The bimodal variant fraction (122 at ~0.2, 6 at ~1.0) is compatible with a cis-acting TRBJ2-7 allele and hard to explain as a depth/QC artefact." Also state:
  - the planned heterozygote prediction (~0.5) failed;
  - the usage model that rescued it was added after seeing the A4 output (DEV-2);
  - 6 vs 4.9 homozygotes is a low-powered check, and Hardy–Weinberg proportions are not expected in a family-enriched cohort;
  - batch is not excluded, and the female excess (p=0.0027) is unexplained.
- **A3:** replace "bounds M6" with "No detectable association of HLA carriage or missingness with age, sex, depth or the EQYV flag among negatives (0/60 tests p<0.05; MW AUC ≤0.55; n=610). Batch is unobservable, so this only partly addresses M6."
- **A1:** "No reproducible per-k-mer residual structure was detected after Hrich (rho −0.04; null q95 0.08). Coarse H is borderline (p 0.067/0.075), as anticipated." Do not say "absent".
- **Positive control (Kexp vs Kt1m, DR4 +0.073):** exploratory; 1 of 3 targets, with no multiplicity correction.

**5. Minimum corrections**
- *Material:*
  - Either remove the B3 marginal attribution, or add one cheap descriptive model, E18 = B0e+Kt1m, compared with E1 by paired bootstrap.
  - Run a pboot calibration check from the saved d08_h6_null_auc_matrices.npz: compare the null E2 baseline AUCs with the real 0.836. If the null baselines are systematically higher, flag the pboot p-values in A2 and D14 as possibly anti-conservative.
- *Wording only:* items in section 4, the CI caveat, and the λ-bound note.
- *Optional:* a planted-signal power check, only if the H6 negative is going to be cited as a constraint.

**6. Proportionality**
- The H6 primary is valid but weakly informative. Its non-rejection is robust to the null choice (observed value below the null mean).
- A1 and A2 under Hrich are valid non-detections.
- A3 and A4 are valid descriptives with overstated wording.
- Nothing here is statistically invalid. The B3 point is a misattribution, not a computing error.

**7. Verdicts**

| Claim | Verdict |
|---|---|
| Engine leakage-free, E1 fixed | Accept |
| H6 primary (not detected at this sensitivity) | Accept |
| Marginal gain "matched by singletons" / due to depth | Unsupported |
| Marginal gain redundant with Kc and Hx | Supported |
| A1 | Accept, with wording |
| A2 | Accept (note the pboot caveat for S\|H) |
| A3 | Revise wording |
| A4 | Revise wording |

**Overall: revise** — wording fixes, plus the B3 correction and the pboot calibration check. No redo needed.

**Key paths**
- /workspace/work/statistics/d08_common.py
- /workspace/work/statistics/d08_h6_main.py
- /workspace/work/statistics/d08_h6_sens.py
- /workspace/results/statistics/D08_H6_dauc_table.tsv
- /workspace/results/statistics/D08_H6_main_results.json
- /workspace/work/statistics/d08_h6_null_auc_matrices.npz
