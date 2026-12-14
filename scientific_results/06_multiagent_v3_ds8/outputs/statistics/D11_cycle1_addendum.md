# D11 Part A — Cycle-1 addendum: corrections requested by D07 (POST HOC, UNADJUSTED)

Agent: tcr-ma-statistics · Delegation D11 · Investigation 20261203T170926Z_ma_scientific_2265 (run 20261204T092352Z_ma_scientific_10442) · 2026-12-04

**Scope.** This addendum addresses D07 MATERIAL-1..4 and m-1..m-5. Every number below is **post hoc and unadjusted**. All of them come from the saved D05 outputs; the D05 pipeline was not re-run.
- The **pre-specified D05 verdict is unchanged: WEAKENS.**
- `D05_primary_results.md` is preserved unedited. Where wording below differs from D05, this addendum supersedes D05 for interpretation.

## 0. Provenance and integrity of the inherited computation

| Item | Source / result |
|---|---|
| Numbers | Computed by the interrupted D10 (`/workspace/work/statistics/d10_partA.py`, sha256 3878843f…, mtime 00:45:35) into `/workspace/work/statistics/d10_out/partA_addendum.json` (sha256 d61ee092…, mtime 00:45:43; logged runtime 3.7 s) |
| D11 integrity check | `/workspace/work/statistics/d11_partA_check.py` → `/workspace/work/statistics/d11_out/partA_check.json` |
| Re-derived independently with new code from raw `d05_out` (null 200/200 and 100/100, complete b) | within-null marginal AUC mean/SD, perm p (marginal vs within-null, and sAUC), for M\|1e-3\|oe, M\|1e-4\|oe and C\|1e-4\|oe; C1 critical values; 95 % upper bound; 50 %-power shift; m-2 share. **Max abs difference vs D10 = 0** |
| D05 code hashes | Identical to the D10 record |
| JSON values | No non-finite values |

**Verdict: no integrity problem, so no recomputation.**

The only label-using quantity that D10 newly computed is a covariate-level reference: the AUC of the 108-cell T1D prevalence. It involves no TCR data.

## MATERIAL-1 — α = 1e-3 Arm-M readout: "vanishes under conditioning" was overstated

D05 cited the Arm-C C1 analog. The relevant readout is Arm M's score evaluated within cells.

| M\|1e-3\|oe (repeat 0; repeats 0–4) | Observed | Null mean (SD) | Perm p |
|---|---|---|---|
| Marginal AUC vs unrestricted null (B = 100) | 0.602 (0.575–0.602) | 0.498 (0.028); max 0.572 | 0.0099 (floor) |
| Marginal AUC vs **covariate-preserving within-cell null** (B = 200) | 0.602 | **0.549 (0.025)**; max 0.610 | **0.015** |
| Within-cell sAUC, 108 cells | **0.525** (0.501, 0.570, 0.533, 0.539; 5/5 above null median 0.498) | 0.499 (0.035) | **0.26** (effect +0.025) |
| C2 score_M (D05) | OR/SD 1.10 | — | 0.42 |

**Corrected wording.**
- At α = 1e-3, the marginal association is **attenuated, not eliminated**, by age-band × DR/DQ-stratum × depth-tertile conditioning:
  - about half of the marginal excess over the unrestricted null (0.051 of 0.104 AUC) is reproduced by covariate-preserving permutations;
  - the residual within-cell effect (+0.025 sAUC) is not significant, and C2 is not significant either.
- The marginal AUC still exceeds the covariate-preserving null (p = 0.015). That p is unadjusted and is one of 8 score keys examined post hoc (×8 = 0.12).
- It cannot be attributed to T1D rather than to residual within-cell confounding (coarse age bands, unmodelled HLA). It is not evidence for the hypothesis.

## MATERIAL-2 — corrected power / detectability statement

Shift model: alternative = permutation null + δ, same dispersion. This is an approximation.

| Readout (null) | Critical value: one-sided .05 / Holm .025 | δ for 50 % power (.05 / .025) | δ for 80 % power | One-sided 95 % upper bound on δ | P(obs or lower \| δ) |
|---|---|---|---|---|---|
| C1 (within-cell, B = 200; mean 0.502, SD 0.035) | 0.554 / 0.572 (effect 0.052 / 0.069) | 0.055 / 0.07 | 0.085 / 0.10 | **0.043** | δ = 0.03: 0.12 · 0.04: 0.07 · 0.05: 0.035 · 0.06: 0.02 |
| M1 (unrestricted, B = 100; mean 0.501, SD 0.029) | 0.546 / 0.564 | 0.05 / 0.07 | 0.07 / 0.09 | 0.065 | δ = 0.04: 0.27 · 0.06: 0.08 |

**Corrected wording** (replaces "only effects of ≈ 0.06–0.07 or more are reliably detectable"):
- C1 had only about **50 % power at a conditional effect of 0.055–0.07**, and needed **0.085–0.10 for 80 %**.
- Given the observed 0.489, a pipeline effect of 0.05 or more is unlikely: P ≤ 0.035 under the shift model, and the one-sided 95 % upper bound is 0.043.
- **Conditional effects of 0.04 or less are not excluded.**

## MATERIAL-3 — scope of the verdict (corrected)

The WEAKENS verdict applies to **held-out burden of exact public TCRβ junction_aa (presence only, incidence ≥ 5) selected at α = 1e-4, evaluated beyond 108 coarse cells (age band × DR/DQ risk stratum × depth tertile) and the C2 adjustment set.**

"Marginally null" holds **at the primary threshold only**: M1 = 0.524, Holm p = 0.50. At α = 1e-3 (secondary, unadjusted), marginal AUCs of 0.575–0.602 lie above all 100 unrestricted nulls (see MATERIAL-1).

The verdict does not extend to other representations (similarity families, V/J, abundance) or other thresholds.

## MATERIAL-4 — sensitivity limits of the cycle-1 instrument

**No excess conditional discovery.** Arm C at α = 1e-4 selects **43.9 clonotypes/fold** with real labels, against a within-null mean of **42.3** (SD of run-means 5.3). 36 % of null runs reach or exceed the real 25-fold mean.

**score_C rests on very few hits.** The mean is **1.6–1.7 selected-clonotype hits per repertoire** (all repeats).

**Free quasi-positive control (marginal AUC under the 200 covariate-preserving within-cell nulls).**
- Every within-null label vector retains the full 108-cell label structure: the cell-prevalence AUC is 0.854 in-sample and 0.765 leave-one-out.
- Despite that, the exact-clonotype Arm-M pipeline reads it only weakly:

| Key | Within-null marginal AUC, mean (SD) | Unrestricted-null mean |
|---|---|---|
| M\|1e-3\|oe | 0.549 (0.025) | 0.498 |
| M\|1e-4\|oe | 0.532 (0.031) | 0.501 |
| M\|1e-5\|oe | 0.517 (0.029) | 0.500 |
| M\|1e-3\|raw | 0.593 (0.015) | 0.496 |
| M\|1e-4\|raw | 0.571 (0.024) | 0.500 |

- One record (b = 3) reaches only 0.504 at 1e-4.

**Interpretation (requires review).** Labels that carry strong age/HLA-stratum/depth structure are recovered by this instrument at AUC ≈ 0.52–0.55 (O/E) — far below the 0.765 that the cell prevalence itself attains. This indicates **limited sensitivity of the instrument to diffuse repertoire-level structure**. It is not a true positive control, because covariate-linked labels need not be TCR-readable. The H-A control (D11 Part B) addresses this directly.

## Minor items

- **m-1 (S6 raw score).** The raw-score M1 analog of 0.560 (p = 0.04 vs unrestricted null) is fully inside the **covariate-preserving** null: mean 0.571, SD 0.024, p = 0.68. Corrected wording: "explained by covariate-cell structure: depth, entangled with age and HLA stratum". Depth alone is too narrow.
- **m-2 (selection counts; descriptive only, no pre-specified test).**
  - **M\|1e-4:** real 122.9/fold vs unrestricted 32.3 vs within-cell 102.4 (SD 10.4). 77 % of the excess over the unrestricted null is reproduced within-cell.
  - **M\|1e-3:** 1155.9 vs 439.8 vs 1009.1 (SD 64.9); 80 % reproduced.
  - **Dispersion:** only 2–2.5 % of within-null runs reach the real Arm-M mean at 1e-3 and 1e-4. Arm C counts are central: 27–36 % of runs reach them.
  - Real-label marginal selection therefore sits in the upper tail of the covariate-preserving null while conditional selection does not. This is consistent with residual within-cell covariate structure or with a weak signal not captured by Arm C, and the two cannot be separated here.
- **m-3 (H2 offset of score_C).** The offset is a **Jensen effect** (log of small counts), not mainly winner's curse.
  - For C\|1e-4: mean hits 1.64–1.74 vs mean expectation E 1.71–1.81 (ratio 0.95–0.98).
  - Mean score is −0.19 to −0.23, against a Poisson-Jensen expectation of −0.205 to −0.208 if hits = E.
  - Winner's-curse shrinkage is therefore minor (2–5 % fewer hits than expected).
- **m-4 (C4/M2).** Report null mean/SD only, not D05's descriptive permutation p:
  - T1D–FDR sAUC 0.497 (within-null 0.501 ± 0.044);
  - T1D–CTRL sAUC 0.435 (0.510 ± 0.065);
  - M2 unrestricted-null SDs 0.042 (CTRL), 0.029 (FDR), 0.053 (SDR).
- **m-5 (provenance).**
  - D05 code hashes were recorded post hoc (D10) and are verified unchanged now. d05_null.py's mtime (23:32:26) predates all null outputs. No hash was recorded at chunk time, so constancy of the code during chunks is inferred, not proven.
  - S1 seeds were chosen after the freeze, as D05 disclosed.
  - **BH family:** 1,625,437 of 2,115,252 candidates (incidence below the testable range) cannot attain the BH rank-1 threshold of 2.4e-8, so BH was conservative.
  - **Tarone-type count:** 530,989 testable rows give a threshold of 9.4e-8 (minimum testable incidence 15). The observed minimum Fisher p of 3.5e-7 still fails, so there are **no discoveries under the less conservative procedure either**.

## Corrected cycle-1 conclusion (for adoption; D07 wording with checked numbers)

**What was tested and found.** The design was pre-specified, then executed (D05) and reviewed (D07). The held-out burden of exact public TCRβ junctions selected at α = 1e-4 showed no detectable T1D association conditional on age band × DR/DQ risk stratum × depth tertile:
- C1 0.489 vs null 0.502 ± 0.035, Holm p = 0.65;
- C2 OR/SD 0.98, p = 0.84;
- S1 and S3–S5 concordant;
- the pre-specified marginal readout M1 was also not significant (0.524, Holm p = 0.50).

The verdict is **WEAKENS, for this representation and procedure only.**

**Effect bounds.**
- Conditional pipeline effects of 0.05 or more are unlikely (one-sided 95 % bound 0.043).
- Effects of 0.04 or less are not excluded.
- Design power was about 50 % at 0.055–0.07.

**Secondary, unadjusted results.**
- At α = 1e-3, marginal AUC was 0.575–0.602, above all unrestricted nulls.
- That association was attenuated, but not eliminated, by conditioning (within-cell sAUC 0.525, p = 0.26).
- No clonotype passed FDR or Tarone-type control.

**Context and limits.**
- Comparisons were mostly against FDR comparators (77 % of within-cell pairs).
- The instrument's sensitivity to diffuse repertoire structure appears limited (MATERIAL-4); its sensitivity to a known strong signal is tested in D11 Part B.
- Signal in other representations is not excluded.
