# D05 — Statistics: execution of the frozen D02 §4 primary design (real labels)

Agent: tcr-ma-statistics · Delegation D05 · Investigation cycle 1 · Run 20261203T222045Z_ma_scientific_4968 (continuation of investigation 20261203T170926Z_ma_scientific_2265) · 2026-12-03/04

**Status: COMPLETE.** Every pre-specified primary and secondary step was executed in full, including the optional S1. No null run is partial:
- within-cell null: 200/200;
- unrestricted null: 100/100;
- S1 null: 100/100.

**Pre-specified verdict: WEAKENS.** The data weaken the hypothesis "T1D structure beyond age/HLA/depth". The marginal criterion is also not met.

**Recovered state.** No `d03_out/` directory existed at the start, so no D03 output was used. All results below were computed in D05.

---

## 1. Verification of the inherited D03 implementation against frozen D02 §4

I read `d02_core.py`, `d03_common.py`, `d03_real.py` and `d03_null.py`. I also ran `d05_check.py` (label-free / synthetic-label checks; output `d05_out/check.json`).

| Design element (D02 §4) | Finding |
|---|---|
| **Representation:** canonical junction_aa presence (blake2b-64), candidates with training incidence ≥ 5, index at global incidence ≥ 5 (label-blind superset) | Faithful. `core.Index(min_global_inc=5)` has 2,115,252 rows, matching D02. |
| **108 label-free cells:** 6 age bands × 6 HLA strata × 3 depth tertiles | Faithful. Cut-points 89,870 / 115,664 rows. Exactly 73 cells contain both labels (273 T1D, 483 NEG), giving 1,618 within-cell pairs, as in D02. |
| **Arm M:** one-sided Fisher test, p < 1e-4, training labels only | Faithful (`fold_stats` uses the `train` mask only). |
| **Arm C:** continuity-corrected one-sided CMH over 108 cells, Z > 3.719 | Faithful. The hypergeometric variance term was checked by hand. |
| **Score:** `log((hits+0.5)/(E+0.5))`, with E built from training incidence fractions and canonical depth | Faithful. |
| **Leakage** | Flipping all test-fold labels on synthetic labels left test-fold scores **identical** for both arms (`check.json`). |
| **CV:** StratifiedGroupKFold(5), pseudo-family groups, seeds SEED + r for 5 repeats | Faithful. There are 891 groups (15 multi-member). An added assertion confirms no group is split and test folds partition all 908 repertoires. |
| **Within-cell null** (B = 200; seed SEED + 10000 + b for both permutation and CV partition; both arms; all α) | Faithful. An added assertion confirms per-cell label counts are preserved. |
| **Unrestricted null** (B = 100, Arm M only, seed SEED + 20000 + b) | Faithful (Fisher-only copy of the same code). |
| **Metrics** | Faithful: AUC; stratified AUC (sAUC) for all, noR0 (S3), S4 and S5; per-group AUC/sAUC (M2/C4); C2 adjustment set exactly as specified. |
| **p-values, Holm, decision criteria** | **Not implemented in D03.** Newly written in `d05_summarize.py`. |

**Genuine bugs found:** none affecting results. The only defect was that importing `d03_common` creates `d03_out/` as a side effect.

**Implementation choices and deviations (all flagged; none changes the frozen design):**
1. **Copies instead of imports.** The inherited files were copied to `d05_common.py`, `d05_real.py` and `d05_null.py`, with OUT set to `d05_out/`. Inherited files were not edited.
   - **Added:** leakage and partition assertions, a permutation-margin assertion, and fold bookkeeping.
2. **Trimmed to the frozen plan.** `d05_real.py` drops unplanned extras that were in `d03_real.py`:
   - D1 for score_C, D1 for DQB1*06:02, and the T1D-only age correlation;
   - a bootstrap CI for the AUC of score_C;
   - H2 for raw scores.

   It keeps one label-free implementation check: Spearman correlation of out-of-fold scores with log depth.
3. **S1 seeds were not specified in D02.** I used:
   - subsample seed SEED + 55 (as in D02 feasibility);
   - CV seed SEED (as in repeat 0);
   - within-cell permutation and CV seeds SEED + 10000 + b, b = 0–99, i.e. paired with the primary null.
4. **Decision-rule reading.** "C1 p" in the Inconclusive/Weakens rules and "M1 p" in the Marginal rule were read as Holm-adjusted p (primary family). Using unadjusted p gives the same verdict.
5. **C2 p.** This is the two-sided LRT permutation p, as specified. A one-sided signed-root permutation p is reported as supplementary only.
6. **By-products, reported but not interpreted:**
   - SDR in C4;
   - null means for M2 (from the unrestricted null);
   - in-sample AUC of the covariate-only C2 base model, 0.839. This was a convergence check; the model uses no TCR data.
7. **C2 numerics.** The missing-sex indicator applies to one repertoire, causing quasi-separation (coefficient magnitude ≈ 16). The log-likelihood is finite and the problem affects the base and full models alike, so the LRT is unaffected in practice.

## 2. Execution log

Bash calls ran in the foreground with sandboxing; none returned a non-zero exit status. `$?` could not be echoed because compound commands need approval. Checkpoint integrity was verified with `d05_inspect.py`.

| Step | Script | Wall time | Result |
|---|---|---|---|
| Implementation checks | `d05_check.py` | 16.9 s | All checks passed |
| Within-cell null, smoke test (time limit 60 s) | `d05_null.py within 200 60 4` | 60.3 s | b = 0–4 written. These are legitimate null runs, part of B = 200 |
| Real-label CV (5 repeats), readouts, sequence-level | `d05_real.py` | 71.4 s (setup 15.2; CV 44.9; sequence 5.4) | DONE; parent max RSS 2.54 GB |
| Within-cell null, chunks 1–3 (time limit 500 s) | `d05_null.py within 200 500 4` | 511.3 s, 511.8 s, 230.2 s | **200/200**; b = 0–199 unique; 0 corrupt lines; n_pos = 298 in every run; 24.1 s/run/worker (4 workers) |
| Unrestricted null, Arm M | `d05_null.py unres 100 500 4` | 161.1 s | **100/100**; b = 0–99 unique; 6.0 s/run/worker |
| S1 subsampled index and observed value | `d05_s1.py real` | 22.3 s | 48,000 junctions/repertoire; 934,179 index rows (matches D02); 13.2 M occurrences |
| S1 within-cell null | `d05_s1.py null 100 500 4` | 189.1 s | **100/100** |
| Summary, Holm, criteria | `d05_summarize.py` | < 5 s | `primary_summary.json` |

**Seeds** (SEED = 20261203):
- real CV: SEED + r, r = 0–4;
- M1 bootstrap: SEED (2000 resamples);
- within-cell null: SEED + 10000 + b;
- unrestricted null: SEED + 20000 + b;
- S1 subsample: SEED + 55.

Total compute was about 30 minutes, with 4 workers.

## 3. Primary results (repeat 0 inferential)

| Readout | Observed | Null mean (SD) | Null median / 90th pct | Effect (obs − null mean) | Perm p | Holm p |
|---|---|---|---|---|---|---|
| **M1:** AUC of score_M, T1D vs all NEG | **0.524**; bootstrap 95 % CI 0.484–0.562 (approximate; ignores CV dependence) | 0.501 (0.029), unrestricted B = 100 | 0.497 / 0.537 | +0.023 | **0.248** | **0.495** |
| **C1:** 108-cell sAUC of score_C | **0.489** | 0.502 (0.035), within-cell B = 200 | 0.501 / 0.545 | **−0.013** | **0.647** | **0.647** |

- **M1 across repeats 0–4:** 0.524, 0.520, 0.531, 0.502, 0.529.
- **C1 across repeats 0–4:** 0.489, 0.467, 0.505, 0.499, 0.514. Only **2 of 5** repeats exceed the null median of 0.501.
- **Minimum attainable p:** 0.0050 (B = 200) and 0.0099 (B = 100).

## 4. Secondary readouts (same permutation runs)

**C2:** logistic regression on the full adjustment set + z(score); p from the within-cell permutation distribution of the LRT.

| Score | OR per SD (nominal Wald 95 % CI) | LRT | Perm p | Nominal χ²₁ p | Supplementary one-sided perm p |
|---|---|---|---|---|---|
| score_C | **0.977** (0.826–1.155) | 0.074 | **0.841** | 0.785 | 0.602 |
| score_M | **0.958** (0.800–1.147) | 0.222 | **0.751** | 0.638 | 0.662 |

**C3:** sAUC of score_M = 0.499 (null 0.501 ± 0.037; perm p 0.577). Repeats: 0.499, 0.490, 0.517, 0.477, 0.509.

**C4 (score_C, within-cell T1D-vs-group sAUC, repeat 0):**

| Comparison | Observed | Repeats 0–4 | Within-cell null mean (SD) | Pairs |
|---|---|---|---|---|
| T1D–FDR | **0.497** | 0.485–0.513 | 0.501 (0.044) | 1,252 |
| T1D–CTRL | **0.435** | 0.406–0.536 | 0.510 (0.065) | 276 |
| T1D–SDR (by-product) | 0.556 | 0.41–0.73 | — | 90 |

**M2 (score_M, AUC by negative subgroup, repeat 0):**

| Comparison | Observed | Unrestricted null SD |
|---|---|---|
| vs CTRL | 0.529 | 0.042 |
| vs FDR | 0.519 | 0.029 |
| vs SDR | 0.554 | 0.053 |

None is clearly separated from 0.5.

**D1 (score_M among the 610 negatives):**
- DR3-DQ2 carriers vs non-carriers: AUC 0.505, MWU p = 0.85 (190 vs 390).
- DR4-DQ8 carriers: AUC 0.550, p = 0.069 (156 vs 402).
- Age: Spearman ρ = −0.109, p = 0.007 (score slightly higher in younger negatives).

**H2 overlay (repeat 0, age-adjusted mean O/E score ± SE):**

| Score | T1D | CTRL | FDR | SDR |
|---|---|---|---|---|
| score_M | −0.021 ± 0.015 | −0.035 ± 0.021 | −0.014 ± 0.012 | −0.036 ± 0.036 |
| score_C | −0.228 ± 0.041 | −0.239 ± 0.060 | −0.214 ± 0.033 | −0.247 ± 0.101 |

- No group ordering, and no consistent ordering across repeats.
- The common negative offset of score_C reflects winner's-curse shrinkage: test hits fall below the training-incidence expectation.

**Implementation check (label-free):** Spearman correlation of out-of-fold score with log canonical depth is −0.048 for score_M (p = 0.15) and −0.023 for score_C (p = 0.48). The depth calibration therefore holds on real data.

## 5. Sensitivity analyses (secondary; unadjusted for multiplicity)

| ID | Readout | Observed | Null mean (SD) | Perm p |
|---|---|---|---|---|
| S2 α = 1e-3 | C1 analog (sAUC score_C) | 0.515 | 0.507 (0.035) | 0.418 |
| S2 α = 1e-3 | M1 analog (AUC score_M) | **0.602** | 0.498 (0.028); null max 0.572 | **0.0099** (= minimum attainable) |
| S2 α = 1e-3 | C2 score_C / score_M | OR 1.07 / 1.10 | — | 0.597 / 0.423 |
| S2 α = 1e-5 | C1 / M1 analogs | 0.454 / 0.480 | 0.501 / 0.500 | 0.960 / 0.842 |
| S2 α = 1e-5 | C2 score_C / score_M | OR 0.92 / 0.90 | — | 0.378 / 0.328 |
| S3 | C1 excluding R0 cells (1,448 pairs) | 0.475 | 0.502 (0.037) | 0.786 |
| S4 | C1, one per pseudo-family (1,563 pairs) | 0.485 | 0.502 (0.035) | 0.677 |
| S5 | C1 excluding batch-flagged (1,180 pairs) | 0.469 | 0.502 (0.038) | 0.781 |
| S6 raw `log1p(hits)` | C1 analog | 0.498 | 0.501 (0.033) | 0.562 |
| S6 raw `log1p(hits)` | M1 analog | 0.560 | 0.500 (0.026) | 0.040 |
| **S1** (48,000 junctions/repertoire; B = 100) | C1 analog | **0.522** | 0.505 (0.032); **90th pct 0.550** | 0.297 |

S2 threshold behaviour, read without changing the verdict:
- **α = 1e-3:** the larger selected set (≈ 1,150 clonotypes per fold) yields a marginal AUC of 0.60, beyond all 100 unrestricted-null runs. This signal vanishes under covariate conditioning:
  - C1 analog p = 0.42;
  - C2 score_M p = 0.42.
- **Why this does not change the verdict:**
  - S2 was pre-specified as "not used to choose a threshold";
  - this is one of several unadjusted secondary p-values;
  - the Marginal rule is defined on M1 at α = 1e-4.

S6 raw M1 analog (p = 0.04): the raw burden is known to track depth (D02 §3), and depth alone has AUC 0.61 for T1D. The unrestricted null does not preserve the depth–label association, so depth confounding is the most plausible explanation.

## 6. Selected clonotypes per fold (real labels)

| Arm / α | Repeat 0, folds 1–5 | Mean over 25 folds | Within-cell null mean per fold | Unrestricted null mean per fold |
|---|---|---|---|---|
| M / 1e-3 | 1331, 965, 1098, 1196, 1203 | 1155.9 | 1009.1 | 439.8 |
| **M / 1e-4** | **144, 79, 132, 130, 122** | **122.9** | 102.4 | 32.3 |
| M / 1e-5 | 16, 11, 14, 13, 10 | 12.0 | 11.4 | 2.5 |
| C / 1e-3 | 488, 461, 466, 474, 501 | 486.5 | 475.0 | — |
| **C / 1e-4** | **41, 33, 45, 51, 56** | **43.9** | 42.3 | — |
| C / 1e-5 | 5, 3, 4, 5, 9 | 5.3 | 4.2 | — |

All 25 per-fold counts for each key are in `primary_summary.json` (`nsel_real_all_repeats`).

Two descriptive observations (no dispersion-based comparison was pre-specified, so these are not used as evidence):
1. Real-label Arm M selects about 3.8 times more clonotypes than unrestricted permutations, and most of that excess is reproduced by within-cell (covariate-preserving) permutations.
2. Arm C selection counts are at the within-cell null level.

## 7. Literal evaluation of the pre-specified decision criteria

| Criterion for "Support" (all required) | Value | Met? |
|---|---|---|
| C1 Holm p < 0.05 | 0.647 | **No** |
| C1 effect ≥ 0.03 | −0.013 | **No** |
| Observed sAUC above null median in ≥ 4 of 5 repeats | 2 of 5 | **No** |
| C2 (score_C) perm p < 0.05 with OR > 1 | p = 0.841, OR 0.977 | **No** |
| T1D–FDR sAUC > 0.5 | 0.497 | **No** |
| S1 (run) observed above its null 90th percentile | 0.522 vs 0.550 | **No** |

The other rules:
- **Support:** not met.
- **Inconclusive** (C1 p < 0.05 with a robustness failure): not met, because C1 p ≥ 0.05.
- **Weakens** (C1 p ≥ 0.05 or effect < 0.02): **met**, on both conditions.
- **Marginal** (M1 p < 0.05 with C1 not supported): **not met**. M1 Holm p = 0.495 (unadjusted 0.248).

**Pre-specified verdict: WEAKENS.** There is no detectable conditional (age/HLA/depth-stratified) exact-clonotype burden effect. The design's power statement applies: with a null SD of about 0.035, only conditional effects of roughly 0.06–0.07 in sAUC or more were reliably detectable. The observed −0.013 is about 2 null-SDs below such an effect. This is an approximate statement and assumes similar dispersion under the alternative.

**Comparison with covariate-only discrimination:**
- M1 AUC of 0.524 is **0.31 below** the covariate-only CV AUC of 0.834 from D02.
- The exact-clonotype burden at the primary threshold does not even recover the confounded structure (age alone reaches 0.76).
- The TCR score adds nothing detectable beyond covariates (C2 OR ≈ 1).

## 8. Exploratory sequence-level analysis (circular on discovery data; exploratory only)

The sequence-level statistics were fitted on all 908 repertoires, with BH correction within each arm across 2,115,252 candidates (incidence ≥ 5).

- **q < 0.05: 0 clonotypes in Arm M and 0 in Arm C.** None reaches q < 0.10 either.
- **Smallest p-values:** Fisher 3.5e-7; CMH 1.35e-6. For comparison, the BH rank-1 threshold is 0.05 / 2.1 M ≈ 2.4e-8.

**Selection stability over the 25 real-label CV training fits (α = 1e-4):**
- **Arm M:** 1,236 distinct clonotypes were ever selected. 710 were selected only once, none in all 25, and 4 in ≥ 20 (maximum 24/25).
- **Arm C:** 539 were ever selected. 349 were selected only once, none in ≥ 20 (maximum 16/25).

**Sequence table and HLA/age profile:** `seq_exploratory_q05.tsv` contains only its header row. String recovery by TSV re-scan was therefore not executed (0 files scanned), and the HLA/age profile of q < 0.05 candidates is **not applicable**. I did not profile the non-significant, stably selected clonotypes because that was not pre-specified (see §10).

## 9. Interpretation for review (observations vs interpretation)

**Observed.** The pre-specified Emerson-style public-clonotype burden pipeline (exact TCRβ junction_aa, presence only) shows:
- no out-of-sample T1D discrimination beyond permutation expectations, either marginally (M1) or within age × HLA × depth cells (C1, C2);
- the same result under the robustness variants S1, S3, S4 and S5;
- no individually significant clonotypes after multiple-testing correction.

The only nominally positive secondary results follow patterns expected from confounding:
- α = 1e-3 marginal AUC 0.60, which is eliminated by conditioning;
- raw-score M1 analog 0.56, which is depth-prone.

**Interpretation (requires Biology and Reviewer review).** The data provide no evidence for a detectable conditional T1D-associated exact-public-clonotype burden at this cohort size. Alternative explanations for the negative result:
- **Biology:** disease-relevant (e.g. islet-antigen-specific) clones are rare in peripheral blood and largely private.
- **Representation:** exact matching misses near-identical CDR3 families; β-chain presence ignores α chains and abundance.
- **Comparison groups:** heterogeneous negatives, with FDR sharing HLA and family environment, dilute contrasts. However, T1D–CTRL is also null (0.435).
- **Design and power:** coarse age bands; power limited to large effects; approximate exchangeability under undetected familial structure.

This result does **not** show absence of T1D-related TCR structure.

The S2 α = 1e-3 pattern shows that real labels yield more marginally enriched clonotypes than unrestricted permutation predicts, and that this excess is largely reproduced by covariate-preserving permutations. This is consistent with marginal clonotype–label associations being driven mainly by age, HLA or depth. It is a threshold-dependent, unadjusted secondary observation.

## 10. Limitations
- **Discovery data only:** repeated analyses on these data are not independent validation.
- **Approximate p-values:** permutation p-values are approximate because undetected relatives violate within-cell exchangeability. S4 handles only the detectable clusters.
- **Coarse conditioning:** age bands are 4–15 years wide (C2 adjusts with a spline). HLA risk strata assume cis phase. R0 (102 repertoires) is uncontrolled for HLA.
- **Approximate CI:** the M1 bootstrap CI ignores CV-induced dependence.
- **Bounded null resolution:** B = 100 for the unrestricted and S1 nulls bounds p at 0.0099.
- **Narrow representation:** exact β-chain junction presence only. No V/J (ambiguous), no templates, no similarity grouping.
- **Statement scope:** the conclusions apply to this representation and selection procedure, not to TCR-level T1D signal in general.

## 11. Recommended next steps (proposals; none executed)
1. **Reviewer audit** of D05 code and outputs (priority).
2. **HLA positive control** (D02 optional refinement): run the same pipeline to predict DR4-DQ8 or DR3-DQ2 carriage from TCRs. This tests whether the pipeline has sensitivity for a known, strong TCR-repertoire signal, which is essential for interpreting this negative result. The run would be label-free with respect to T1D.
3. **Similarity-aware representation** (Hamming-1 / TCRMatch-style clusters) to gain power from near-identical CDR3s. This would be a new pre-specified analysis with its own permutation null.
4. **Descriptive follow-ups (exploratory; need Coordinator approval):**
   - profile of the 4 Arm-M clonotypes selected in ≥ 20/25 fits (strings, HLA/age of carriers);
   - dispersion of null selection counts versus real counts;
   - D1-type diagnostics at α = 1e-3.

## 12. Artifacts

**Scripts** (`/workspace/work/statistics/`):
- `d05_common.py`
- `d05_check.py`
- `d05_real.py`
- `d05_null.py`
- `d05_s1.py`
- `d05_summarize.py`
- `d05_inspect.py`

Inherited `d02_*` and `d03_*` files and `cache_d02/` are unchanged.

**Outputs** (`/workspace/work/statistics/d05_out/`):
- `check.json`: implementation checks
- `real_metrics.json`: all metrics per repeat and key; selected counts per fold
- `real_extra.json`: M1 bootstrap, D1, H2, sequence-level summary, log
- `real_oof_scores.npz`, `real_oof_scores_primary.tsv`: out-of-fold scores, all repeats
- `null_within.jsonl` (200 records), `null_unres.jsonl` (100), `null_s1.jsonl` (100)
- `s1_index_inc5.npz` (label-blind subsampled index), `s1_real.json`
- `seq_exploratory_q05.tsv`: header only; 0 clonotypes at q < 0.05
- `primary_summary.json`: all p-values, Holm, effects, sensitivity analyses, criteria, verdict

**Report:** `/workspace/results/statistics/D05_primary_results.md` (this file).

The original input `/workspace/data/ds8/` was only read.
