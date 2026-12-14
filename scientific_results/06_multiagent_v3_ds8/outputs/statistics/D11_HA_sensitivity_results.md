# D11 Part B — H-A assay-sensitivity control: RESULTS

Agent: tcr-ma-statistics · Delegation D11 · Investigation 20261203T170926Z_ma_scientific_2265 (run 20261204T092352Z_ma_scientific_10442) · Cycle 2 · 2026-12-04

Design: `/workspace/results/statistics/D11_HA_prespecification.md`, frozen at 10:43:18. The first HLA-target run started at 10:46:19 (`d11_out/runlog.jsonl`).

**Execution status: COMPLETE.** Every pre-specified run finished; no null is partial.

| Component | Runs |
|---|---|
| T-A (A\*02:01) | 5 real + 100 null |
| Planted curve | 54 / 54 |
| T-B (DQA1\*01:01) | 1 real + 40 null |
| T-C (DPB1\*04:01) | 1 real + 40 null |

**The T1D label was never a target.** It was used only in two places:
- as a stratification variable (216 cells) for the direct targets;
- as per-cell margins (n1k) for the planted labels.

## 1. Verification of the inherited machinery (`d11_check.py` → `d11_out/check.json`, 97 s)

`d11_common.py` copies the d10_common functions verbatim; d10_common itself was not edited. All checks passed:
1. `one_cv_target(t, det = all True)` equals `d05_common.one_cv` on synthetic labels: max |Δscore| = 0, and nsel and folds are identical.
2. The saved D05 within-null record b = 0 is **reproduced exactly**:
   - |Δ| = 0 for AUC and sAUC on 5 keys;
   - identical nsel;
   - 266 flipped labels, matching the record.
3. Scores are invariant (|Δ| = 0) to the target values of undetermined repertoires, so undetermined repertoires are correctly excluded from training.
4. Test-fold label flips leave the fold statistics unchanged (no leakage).
5. `perm_within` (216 cells) preserves counts and leaves undetermined repertoires untouched. Planted margins are exact.
6. carriage() token logic is correct.

Code hashes were constant across all 7 launches: d11_common 6fc44585…, d11_run 05fb7d09…, d02_core 808d2072… (the last is unchanged since D05).

## 2. Execution log (foreground, 2 workers)

| Step | Wall time | Completeness |
|---|---|---|
| T-A real, 5 repeats | 82 s | 5 / 5 |
| Planted curve | 412 s | 54 / 54 |
| T-A null | 778 s | 100 / 100, b complete |
| T-B real + null | 32 + 323 s | 1 + 40 / 40 |
| T-C real + null | 33 + 324 s | 1 + 40 / 40 |

- **Total ≈ 35 min**, including checks.
- **Integrity:**
  - every null has the real number of determinable positives (T-A 354/851, T-B 204/839, T-C 491/809);
  - no NaN;
  - unique, complete b;
  - all planted labels have n_pos = 298.
- **Seeds (SEED = 20261203).**

| Run | Seed |
|---|---|
| Real CV | SEED + r |
| T-A null | SEED + 50000 + b |
| T-B null | SEED + 51000 + b |
| T-C null | SEED + 52000 + b |
| Planted (level l, replicate j) | SEED + 60000 + 100·l + j |

Each seed drives both the permutation/planting RNG and the CV partition.

## 3. Results

### 3.1 Primary T-A: A\*02:01 carriage

Determinable: 354 carriers vs 497 non-carriers; 57 undetermined, excluded. Null: within-216-cell permutation, B = 100, so the p floor is 0.0099.

| Readout | Observed (repeat 0; repeats 0–4) | Null mean (SD); max | p | Effect |
|---|---|---|---|---|
| **P1:** sAUC216, C\|1e-4\|oe | **0.977** (0.977, 0.971, 0.971, 0.977, 0.979) | 0.495 (0.032); 0.562 | **0.0099** | **+0.483** |
| P2: sAUC108, C\|1e-4\|oe | 0.978 | 0.497 (0.028) | 0.0099 | +0.481 |
| P3: marginal AUC, M\|1e-4\|oe | 0.981 | 0.519 (0.034); 0.616 | 0.0099 | +0.462 |
| P4: sAUC216, M\|1e-4\|oe | 0.981 | 0.496 (0.031) | 0.0099 | +0.485 |
| P5: sAUC216, C\|1e-3\|oe / C\|1e-5\|oe | 0.926 / 0.986 | 0.496 / 0.499 | 0.0099 | +0.43 / +0.49 |
| **P6:** S4 (one per pseudo-family), sAUC216, C\|1e-4\|oe | **0.980** | 0.495 (0.032) | 0.0099 | **+0.486** |

**P7 — selected clonotypes per fold (real vs null mean; null max).**

| Key | Real | Null mean | Null max |
|---|---|---|---|
| C\|1e-4 | 99.9 | 18.2 | 25.8 |
| M\|1e-4 | 128.2 | 25.5 | 38.0 |
| C\|1e-3 | 466 | 304 | — |
| M\|1e-3 | 648 | 439 | — |

**P8 — feature stability over the 25 real fits, at α = 1e-4.**

| Arm | Distinct clonotypes ever selected | Selected in ≥ 20/25 fits | Selected in all 25 fits |
|---|---|---|---|
| Arm C | 445 | 62 | **49** |
| Arm M | 549 | 75 | 60 |

For contrast, the cycle-1 T1D analysis (D05) had:
- Arm M: 1,236 distinct, 4 in ≥ 20/25, and **0 in all 25**;
- Arm C: a maximum of 16/25.

### 3.2 Secondary targets (null B = 40, so the p floor is 0.024; Holm across 2 targets)

| Target | Determinable carriers / non | P1 sAUC216 (C\|1e-4\|oe) | Null mean (SD); max | p / Holm p | Effect | S4 effect | M\|1e-4 marginal AUC (null) | nsel C\|1e-4, real vs null |
|---|---|---|---|---|---|---|---|---|
| T-B DQA1\*01:01 | 204 / 635 | **0.948** | 0.502 (0.037); 0.590 | 0.024 / **0.049** | +0.447 | +0.444 | 0.964 (0.512) | 224.6 vs 67.0 |
| T-C DPB1\*04:01 | 491 / 318 | **0.759** | 0.494 (0.033); 0.535 | 0.024 / **0.049** | +0.265 | +0.263 | 0.804 (0.499) | 14.6 vs 3.8 |

Both Holm p-values sit at the B = 40 floor (2/41), so they lie just under 0.05 *by construction*. The observed values exceed every null value by more than 0.2, i.e. about 8–12 null SDs.

### 3.3 Planted T1D-design-matched curve (anchor A\*02:01)

Design: exact cycle-1 C1 pipeline with T1D's per-cell margins. Null: saved D05 within-cell null, B = 200, mean 0.502, SD 0.035. The test is significant at p < 0.05 when obs > 0.5538, and at p < 0.025 when obs > 0.5717.

| ω | n | Realised MH-OR (median) | Carrier fraction, pos / neg | C1 mean (SD) | C1 effect | **Power at .05** (95 % CI) | Power at .025 | nsel C\|1e-4 per fold | Secondary: M\|1e-4 marginal power vs within-null | POSTHOC: fraction ≤ T1D C1 0.4895 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 (calibration) | 6 | 1.05 | 0.41 / 0.42 | 0.496 (0.029) | −0.007 | 0/6 (0–0.46) | 0/6 | 39.6 | 0.00 | 0.33 |
| 2 | 12 | 2.39 | 0.49 / 0.38 | 0.501 (0.029) | −0.001 | **1/12** (0.00–0.38) | 1/12 | 44.6 | 0.00 | 0.42 |
| 4 | 12 | 5.12 | 0.56 / 0.35 | 0.573 (0.068) | +0.071 | **8/12** (0.35–0.90) | 6/12 | 46.8 | 0.08 | 0.25 |
| 8 | 12 | 13.9 | 0.62 / 0.31 | 0.644 (0.045) | +0.142 | **11/12** (0.62–1.00) | 11/12 | 55.1 | 0.75 | 0.00 |
| ∞ | 12 | ∞ | 0.69 / 0.28 | 0.786 (0.025) | +0.283 | **12/12** (0.74–1.00) | 12/12 | 64.4 | 1.00 | 0.00 |

- **Calibration (ω = 1): PASS.** |0.496 − 0.502| = 0.007, within the tolerance of 0.043.
- **ω = 4 individual C1 values:** 0.639, 0.480, 0.617, 0.562, 0.530, 0.659, 0.609, 0.471, 0.637, 0.488, 0.630, 0.556.

## 4. Literal evaluation of the pre-specified criteria

**T-A: DETECTED.**

| Criterion | Value | Met? |
|---|---|---|
| (i) P1 p < 0.05 | 0.0099 | Yes |
| (ii) Effect ≥ 0.05 | +0.483 | Yes |
| (iii) Above the null 95th percentile (0.547) in ≥ 4/5 repeats | 5/5 | Yes |
| (iv) S4 effect ≥ 0.03 | +0.486 | Yes |

**T-B and T-C: both DETECTED** (Holm p 0.049 < 0.05; effects ≥ 0.05; S4 effects ≥ 0.03). They are descriptive and do not enter the classification.

**Planted curve.**
- Calibration passed.
- ω₈₀ = **8** (realised MH-OR ≈ 14; carrier fraction 0.62 vs 0.31).
- ω₅₀ = **4** (MH-OR ≈ 5; 0.56 vs 0.35).

**Classification of the cycle-1 negative: INFORMATIVE.** T-A was DETECTED, and planted power₀.₀₅ at ω = ∞ was 12/12, meeting the ≥ 10/12 requirement.

## 5. Observations (no interpretation)

1. Unchanged cycle-1 machinery, with a T1D-stratified null, separates A\*02:01 carriers from non-carriers almost perfectly:
   - within-cell sAUC 0.977 against a null of 0.495 ± 0.032;
   - stable across 5 partitions;
   - unchanged under S4.
   - Class II targets are also read: DQA1\*01:01 at 0.948 and DPB1\*04:01 at 0.759.
2. For A\*02:01 the selected feature set is stable: 49 clonotypes are selected in all 25 fits. Cycle-1 T1D selection had none.
3. In the exact cycle-1 C1 design (298 positives, T1D cell margins, the D05 null), C1 detection of planted labels depends on enrichment:
   - **absent** at MH-OR ≈ 2.4 (mean effect −0.001; 1/12);
   - **intermediate and bimodal** at MH-OR ≈ 5 (+0.071; 8/12; replicates split into 0.47–0.49 and 0.53–0.66);
   - **reliable** at MH-OR ≈ 14 (+0.142; 11/12) and at ω = ∞ (+0.283; 12/12).
4. Arm-C selection counts rise only modestly with ω (39.6 → 64.4 per fold, against a null of 42.3). Detection rests on a small number of selected HLA-associated clonotypes.
5. The marginal Arm-M readout, judged against the covariate-preserving null, is less sensitive than C1 in this design. Its power is 0.08 at ω = 4 and 0.75 at ω = 8.
6. POSTHOC (not pre-specified): the observed T1D C1 of 0.4895 lies below all 24 planted replicates at ω ≥ 8. At ω = 4, 3 of 12 replicates were at or below it.

## 6. Interpretation (requires Biology/Reviewer review)

**The instrument is not blind.**
- The cycle-1 exact-public-clonotype burden pipeline reads a known genetic repertoire signal very strongly in ds8, at this depth and cohort size, for class I and class II.
- So the cycle-1 T1D negative is **not** an artefact of an insensitive instrument in general.

**Informative, but only about strong signals.** In the T1D design itself, the instrument has a sharp, effectively threshold-like sensitivity:
- C1 would very probably have detected a T1D-associated signal whose exact-public-clonotype imprint matched a within-cell pseudo-disease enriched about 8-fold in weight (MH-OR ≈ 14) for a near-perfectly TCR-readable HLA trait;
- at MH-OR ≈ 5 it had roughly two-in-three power;
- at MH-OR ≈ 2.4 it had essentially none.

The cycle-1 negative therefore argues against **strong, HLA-like-architecture** T1D signals: many moderately public clonotypes, consistently associated across patients. It is **uninformative about weaker signals**, and about signals with different architecture: private, motif/similarity-level, or abundance-level.

**Consistency with the shift-model power statement (D11 Part A, MATERIAL-2).**
- Planted ω = 4 had a mean effect of 0.071 and 8/12 = 0.67 power.
- The location-shift approximation predicts about 0.69 at δ = 0.07.
- At this one point, the empirical calibration supports the corrected power statement.

**Coherence with the cycle-1 quasi-positive control (MATERIAL-4).** This is interpretive and unproven.
- T1D's association with DR/DQ risk markers in this cohort is of OR ≈ 2–2.5 size (D02 §2.3 carriage fractions).
- Labels with an enrichment of that size are essentially unreadable to this instrument (planted ω = 2: effect ≈ 0; marginal AUC 0.534).
- That matches the weak marginal reading (0.53–0.55) of covariate-linked labels in the D05 within-null.

## 7. Deviations from the pre-specification

1. **2 workers instead of 4.** The session exposes only 2 CPUs (`nproc` = 2; D02 had 12). Results are seeded and deterministic, so they are unaffected. The unit cost was 15.4 s per run per worker (about 7.5 s effective), against the pre-specified estimate of 6.5 s. The T-A real step ran with 4 workers (oversubscribed, 55 s per run) and was still correct.
2. **Total compute was about 35 min**, against the estimate of about 30 min. That is within the 45-min envelope.
3. **POSTHOC addition:** the fraction of planted replicates with C1 ≤ the T1D observed value. It is flagged and does not enter any criterion.
4. No other deviation. All criteria were applied literally, as coded in `d11_summarize.py`.

## 8. Limitations

1. **Provenance of the HLA annotations is not in the data contract.** If the provider had *inferred* HLA from TCR repertoires, this control would be partly circular, and near-perfect separation (0.98) would be expected by construction. Some features point to laboratory typing, but this is **unverified**:
   - NA tokens;
   - the 9901 paralogue-absence code;
   - occasional haplotype-inconsistent genotypes (D02 §2.3).

   This needs a Reviewer/Coordinator decision on wording.
2. **The calibration is architecture-specific and single-anchor.**
   - The planted curve uses one class I anchor, A\*02:01, which is very strongly readable.
   - A CD4/class II-type T1D signal resembling the less readable DPB1\*04:01 (0.76) would need larger enrichment for the same power. This was not computed.
   - The within-cell weighting is a stylised disease model.
   - With 12 replicates per level, the power CIs are wide (ω = 4: 0.35–0.90).
3. **Familial dependence.**
   - Undetected relatives share HLA and clonotypes, so permutation p-values are approximate.
   - S4 covers only detected clusters.
   - The T-A effect of about 15 null SDs cannot plausibly be produced by this, but the T-B and T-C formal p-values are floor-limited (B = 40).
4. **LD.** Signals belong to allele-plus-haplotype. No allele-specific restriction is claimed. DQA1\*01:01 is partly linked to the stratum-defining DQ region; its within-cell variance share is 0.81.
5. **Use of the T1D label.** It entered as a stratification variable (216 cells) and as planted margins only. The selected HLA-associated clonotypes must **not** be reused as T1D features without fresh, pre-specified selection.
6. **Discovery data only.** Nothing here is independent validation.

## 9. Recommended next steps (proposals; not executed)

1. **Calibrate any cycle-3 representation before its T1D readout.** Any new T1D design (e.g. similarity families, H-B) should receive the same planted calibration with its own ω grid and null. Its sensitivity curve can then be compared with this one; an improvement at ω ≈ 2–4 is the relevant target.
2. **Optional, about 7 min:** a class II-anchored planted curve (DQA1\*01:01 or DPB1\*04:01) to calibrate CD4-type signals.
3. **Reviewer:** check the HLA-provenance caveat, the 216-cell conditioning choice and the planted null-equivalence argument (§1 item 2 shows exact reproduction of the D05 null machinery).

## 10. Artifacts

**Scripts** (`/workspace/work/statistics/`):
- `d11_common.py`
- `d11_design_labelfree.py`
- `d11_check.py`
- `d11_run.py`
- `d11_summarize.py`
- `d11_partA_check.py`

**Outputs** (`/workspace/work/statistics/d11_out/`):
- `design_labelfree.json`
- `check.json`
- `runlog.jsonl` (argv + code hashes per launch)
- `real_TA.jsonl`, `real_TA_r0..r4.npz` (out-of-fold scores and selected rows)
- `null_TA.jsonl` (100)
- `real_TB.jsonl` / `null_TB.jsonl` (40)
- `real_TC.jsonl` / `null_TC.jsonl` (40)
- `real_TB_r0.npz`, `real_TC_r0.npz`
- `planted_A0201.jsonl` (54)
- `HA_summary.json` (all readouts, criteria, classification)
- `partA_check.json`

**Reports** (`/workspace/results/statistics/`):
- `D11_cycle1_addendum.md`
- `D11_HA_prespecification.md`
- this file

Inherited files (`d02_*`, `d03_*`, `d05_*`, `d10_*`, their outputs, `cache_d02/`) and `/workspace/data/ds8/` were read only.
