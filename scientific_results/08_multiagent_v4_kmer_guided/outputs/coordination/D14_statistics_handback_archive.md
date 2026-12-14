# D14 Statistics handback (archived verbatim by Coordinator, run 20261211T105908Z_ma_scientific_1337)
# Status at archive time: COMPLETED per specialist; UNREVIEWED; H8 result of record is POST-HOC CORRECTED (DEV-1).

## D14 handback (cycle 3, H8 + H9): all steps completed

**Bottom line:**
- **H8 (real labels): weakened.** There is no detectable T1D-associated central 3-mer structure specific to an HLA background. The positive controls show the null is informative for moderate-to-large effects.
- **H9 (labels used only to select negatives): supported.** The class II imprint is carried mostly by V/J/length usage, but deep-central 3-mers keep independent HLA information.
- **Engine error (DEV-1):** I found and corrected an error in my own new stratum-specific kernel. The corrected H8 result is labelled post-hoc-corrected and needs review.

Wall time was 11:10–11:54Z, about 26 min of compute on 1 BLAS thread (2 CPUs shared with D13). No process is left running. Every step exited 0 and wrote its output file. The verification pass passed: engine AUCs match sklearn within 1e-16, and the primary p-values recompute exactly from the saved nulls.

### Timestamps and deviations
- **Frozen plan:** mtime 12:31:30 CET (11:31:30Z). The "~12:35" written inside the file is wrong; the mtime is authoritative (DEV-2).
- **First real-label computation:** 11:32:30Z (H8 run 1), after the freeze. Before that, only a label-free prep step ran (labels and study group deleted; synthetic outcomes only).
- **Addendum:** written at 12:36:55 CET, after run 1 and before the corrected run and every other analysis.
- **DEV-1 (engine error, mine):** masking a Z-residualized Gram by stratum breaks its orthogonality to the covariates.
  - Effect: effective df exceeded the training n (790 vs 726), so GCV chose near-interpolating lambda.
  - Consequence: out-of-fold AUC dropped for real and null outcomes alike (null mean −0.050).
  - Fix: re-residualize the masked Gram on Z. This matches the explicit ridge to 5e-14; confirmed label-free.
  - Run-1 outputs are kept unchanged (D14_H8_*). Run 1 formally gave −0.034 [−0.055, −0.015], p = 0.085; I do not treat it as an informative test.
  - Inherited engines are unaffected.
- **DEV-0:** a needlessly large verification solve (25,590 features, ~5 GB) cost about 10 min and high memory on the shared host. Results are unaffected.
- **DEV-3:** I added an unplanned descriptive readout: how well each imprint score predicts its own marker in held-out negatives and held-out T1D.
- **DEV-4:** no narrative report file was written (runtime rule); this message is the narrative.
- **NOTE-1:** the imprint models' GCV chose the smallest lambda on the grid in 477 of 625 fits. This matches the D08 positive controls; held-out accuracy confirms they work.

### H8: does disease-associated 3-mer structure differ by HLA background?
**Design:**
- **Strata** (label-blind) and T1D/negative counts: S1 DR3+DR4− 64/154, S2 DR3−DR4+ 80/151, S3 DR3+DR4+ 67/31, S4 DR3−DR4− 37/177, S5 unknown 50/97 (includes all 44 rows with no HLA; not imputed).
- **Comparison:** baseline + fine HLA dosages + shared k-mer coefficients (M1) vs. the same plus stratum-specific coefficients (M3).
- **Readout:** AUC over T1D–negative pairs in the same stratum ("within-stratum AUC"), 10 repeats of 5-fold CV.
- **Null:** outcomes simulated from the HLA baseline model, 1000 draws, full pipeline re-run (p floor 0.001).

**Primary result (corrected):** dAUC = **+0.0001** [−0.0001, 0.0004], per-repeat range −0.0003 to 0.0017, **p = 0.039**.
- By the frozen rule this is "statistically detectable, negligible": p ≤ 0.05 but the effect is far below the 0.01 threshold.
- The p-value comes from a null concentrated at zero (74% of null values ≤ 0; 95th percentile 0.00009).
- The interaction model never beats the no-k-mer baseline (M3 − M0 = −0.0010, p = 0.98). Lambda hit the upper bound, i.e. zero k-mer contribution, in 44 of 50 folds.

**Secondary results:**
- Stratum-specific coefficients only: −0.0001 (p = 0.50).
- Shared k-mers over HLA: −0.0012 (p = 0.997), replicating cycles 1–2.
- With stratum-by-DRB1 adjustment for the second haplotype: −0.0000 (p = 0.52, P = 200, floor 0.005).
- No stratum survives Holm correction (smallest adjusted p 0.20).
- Grouping HLA-identical pairs in CV: −0.0001 [−0.0002, 0.0002]. T1D vs CTRL, FDR, SDR separately: all about 0.

**Positive controls** (negatives only; 200 permutations, floor 0.005):

| Control | Shared model | Interaction model | Detection with label noise |
|---|---|---|---|
| PC-B: DQB1\*06:02 with opposite direction in S4 vs S1/S2 | +0.002 (p = 0.17) — blind to it | +0.344 [0.284, 0.403] (p ≤ 0.005) | 100% / 95% / 60% / 0% at 10/20/30/40% noise (median dAUC at 30%: 0.027) |
| PC-A: DQB1\*06:02 carriage | +0.50 | no added effect (−0.0006), as expected | 60% at 30% noise |
| PC-A2: DQ8 within DR4 (subtle) | within-stratum AUC only 0.41→0.60 (+0.19, p = 0.01) | — | 10% at 10% noise |

PC-B shows the dilution mechanism behind H8 is real: an additive model misses an opposite-direction signal that the interaction model finds.

**Interpretation:** HLA-specific structure that the additive model dilutes does not explain the earlier HLA-conditional nulls.
- An effect-modified signal giving roughly ≥0.03 within-stratum AUC would probably have been detected. Subtle within-background differences (DQ8-like) would not.
- The thresholds map only approximately: the controls use 460–560 negatives and a weaker baseline than the 908-sample analysis.
- A disease signal that is purely a function of genotype remains unidentifiable (D11 2.4 pt 4).

### H9: what carries the HLA imprint among negatives (5 repeats, bootstrap CIs, no permutation nulls)

**Single representations, out-of-fold AUC:**

| Target | V+J+length | Flank 3-mers | Central 3-mers | Deep-central 3-mers |
|---|---|---|---|---|
| DR3 | 0.899 | 0.919 | 0.937 | 0.909 |
| DR4 | 0.882 | 0.927 | 0.956 | 0.952 |
| DQB1\*06:02 | 0.918 | 0.932 | 0.971 | 0.952 |

Germline segment usage alone carries most of the imprint.

**Primary: deep-central beyond all germline-dominated features** (V/J/length, 1-mers, flank 3-mers):

| Target | dAUC [95% CI] | Share of remaining discrimination | Grouped CV |
|---|---|---|---|
| DR3 | +0.021 [0.013, 0.031] | 31% | +0.020 |
| DR4 | +0.027 [0.018, 0.038] | 43% | +0.027 |
| DQB1\*06:02 | +0.018 [0.007, 0.029] | 37% | +0.016 |

All three meet the rule, so "the central region retains HLA predictivity" is supported (3/3).
- The reverse also holds: germline features add +0.012 to +0.045 beyond deep-central, so the two channels are partly non-redundant.
- The effect is positive in FDR negatives for all three. In CTRL negatives (n ≈ 118) it is positive but smaller, and the CI includes 0 for DQB1\*06:02.

**Comparators:**
- A\*02:01 (class I): weak imprint (central 0.60). Class II markers alone reach 0.59, consistent with linkage or ancestry, and central adds only +0.015 [−0.006, 0.035] beyond them.
- DPB1\*04:01 (class II, outside DR/DQ): moderate imprint (central 0.66) that is not explained by DR/DQ markers (+0.097 [0.059, 0.134]).

**Optional real-label part: in-fold HLA-imprint score vs T1D:**
- The 5 k-mer-predicted class II carriage scores (fit on training negatives, cross-fitted) reproduce essentially all of the marginal T1D central-3-mer gain: share 0.997 [0.78, 1.26].
- Central k-mers add nothing beyond the imprint (−0.0005 [−0.003, 0.002]).
- The imprint adds nothing beyond measured genotype (+0.002 over coarse HLA; −0.0015 over fine HLA). Fine genotype does add beyond the imprint (+0.021 [0.001, 0.042]).
- Descriptive only: imprint accuracy in held-out T1D vs negatives is similar for DR3, DR4 and DQ2 (0.93–0.97). It is lower in T1D for DQ8 (0.881 vs 0.919; no CI; likely different genotype makeup in patients) and for DQB1\*06:02 (only 7 T1D carriers).

### Limitations
- **Uncertainty:** bootstrap CIs ignore training variability and family structure; there are no family or batch IDs, and HLA-identical grouping is only a partial proxy. H9 has no permutation nulls, and AUCs near the ceiling compress increments.
- **HLA coding:** the raw-code reading of HLA alleles (DRB1, DQB1, A\*02:01, DPB1\*04:01) is unverified. Class II linkage prevents attributing effects to a single locus.
- **"Deep-central" is not N-D-N:** short junctions still contain V/J-encoded residues, and trimming depends on the V/J genes.
- **Ancestry:** HLA and TRB germline allele frequencies both vary with ancestry, so part of the "imprint" (especially the V/J usage part) could be ancestry co-variation rather than HLA-driven selection. This cannot be tested with the available fields.
- **H8 scope:** H8 used one stratification (DR3/DR4) and linear k-mer effects only; S3 has just 31 negatives.

### Unresolved and next step
1. The corrected H8 run (DEV-1) needs Reviewer scrutiny. My engine imports the shared engine (d08_common.py) unchanged, so any engine-level error D12 finds there carries over to D14.
2. I don't recommend extending H8: there is no signal and its sensitivity is now characterised.
3. If another cycle is justified, the one mechanistic refinement left is label-free: a raw pass computing central 3-mers within fixed TRBV genes, to test whether the DR4 / DQB1\*06:02 imprint persists when V usage and V-specific trimming are held constant.
4. Otherwise, the k-mer composition/HLA line looks complete for synthesis, with three representations plus the H9-opt decomposition all agreeing.

### Artifacts (all under /workspace)
- Plan and deviations: results/statistics/D14_frozen_plan.md, D14_frozen_plan_addendum_DEV1.md, D14_key_results_and_deviations.json, D14_verify.json
- Label-free checks: results/statistics/D14_labelfree_prep.json, D14_DEV1_masked_kernel_diagnostic.json
- H8 corrected (result of record): results/statistics/D14_H8c_main_results.json, D14_H8c_dauc_table.tsv, D14_H8c_main_oof.npz; work/statistics/d14_h8c_null_metric_matrices.npz
- H8 run 1 (kept unchanged): results/statistics/D14_H8_main_results.json, D14_H8_dauc_table.tsv, D14_H8_main_oof.npz; work/statistics/d14_h8_null_metric_matrices.npz
- H8 grouped CV and positive controls: results/statistics/D14_H8_sensitivity_posctrl.json
- H9: results/statistics/D14_H9_anatomy_results.json, D14_H9_imprint_results.json
- Code (work/statistics/): d14_common.py, d14_labelfree_prep.py, d14_h8_main.py, d14_diag_masked.py, d14_h8_sens_pc.py, d14_h9_anatomy.py, d14_h9_imprint.py, d14_verify.py
Seeds: folds 20261211+r; bootstrap 20261213; null draws 20261401/20261402/20261403; positive controls 20261404 (permutation) and 20261405 (label noise); diagnostic 20261406; inner imprint folds 20261411+10r+f.
No state files or inherited artifacts were modified, and nothing was sent to any external service.
