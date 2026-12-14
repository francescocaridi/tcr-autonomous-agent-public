# Erratum to the Cycle 1 results report: Reviewer D8 corrections

**Corrections per Reviewer D8; NOT independently re-reviewed. Wording/reporting only; no numerical result of Cycle 1 changes. The original report is preserved unchanged.**

- Author role: tcr-ma-statistics (report owner). V3 Continuation 2, Delegation 11. Date: 2026-11-28.
- Corrected document: `/workspace/results/statistics/02_cycle1_primary/cycle1_results_report.md` (SHA-256 `3fba8ccbe9f6a49879e53ea7b8eacdc6ed7d0c16693c53a20e54bd13dc675082`, unchanged).
- Review implemented: `/workspace/results/coordination/08_reviewer_cycle1_results_review.md` (findings F1-F7; required W1-W3, optional O1-O5).
- Line numbers refer to the original report as preserved.
- No Cycle 1 analysis was re-run, and nothing was computed on real labels. The only new code is `/workspace/work/statistics/02c_erratum_arithmetic.py`. It reads existing JSON files only, writes nothing to disk, and performs the hand-checkable arithmetic quoted below: power MC SEs, the critical value, the universe share, S1 ratios, an implied null correlation, and the O2 verification.
- Precedence: if this erratum and the original report disagree, this erratum takes precedence for the wording listed here. All numerical values in the original report stand.

---

## 0. Corrected Cycle 1 conclusion (unchanged in substance)

Cycle 1 (frozen H1/H3 pipeline plus Amendment A1 reporting, benchmark-100 discovery partition) provides **no Holm-supported evidence for H1 or H3**.
- P1 (raw p 0.333) and P2 (raw p 0.1375) are not significant.
- **P3 is nominal only**: raw p 0.045, Holm p 0.135, corrected MC 95% CI of the raw p [0.032, 0.059]. Under A1 R1 it is not support.
- The other nominal or descriptive patterns are not support either: K_a0.001, the transductive LOO_partner AUC, the S1 class-matched vs frozen-random gap, and the incidence-2 S2 component. They are mutually dependent, outside the primary family, or both.
- The candidate list has a set-level FDR of about 0.89 and is consistent with being entirely null.
- The frozen partner-minus-random contrast is confounded by the class composition of the removed set and is not evidence of partner dependence.
- The S2 diagnostics neither establish nor exclude a publicness explanation.

The outcome is **"no evidence detected at the stated, scenario-specific sensitivity"**, not "absence of signal".
- About 0.62 is the α/3 critical value of the P1 AUC, so a true effect with that median AUC is detected only about half the time.
- Simulated power was 0.60 (MC SE 0.11) for 30 class-exclusive witnesses at 16% prevalence, and 0.35-0.45 for 100 moderately enriched public sequences.
- These limits are optimistic because the implants were independent.
- They apply only to exact sequences with full-data incidence >= 3, about 12% of each repertoire's unique sequences.

All results are **exploratory** within a previously explored partition. No validation, antigen specificity or mechanism is claimed.

---

## 1. Required corrections

### W1: S1 wording (Reviewer F1, major, wording)

**W1.1 Primary location:** Section 3, "S1. Class-matched random-removal control (descriptive)", the "Reading" paragraph, line 264.

Original (verbatim):
> Reading: removing random repertoires with the same class composition as the partner set reproduces almost all of the partner-removal drop. **The frozen partner-minus-random difference is attributable to the class composition of the removed set, not to partner identity.** This is the Reviewer's S1 concern, now observed.

Corrected:
> Reading: The frozen partner-minus-random contrast (-0.116) is confounded by the class composition of the removed set. Class-matched random removal reproduces almost all of it (paired dC = -0.0075; 7/10 negative; descriptive, single draw, no null). Conditional on class composition, no additional partner-specific effect is detectable. The frozen contrast is therefore not evidence of partner dependence.
>
> Qualifications:
> - Class matching reproduces about 94% of the frozen gap: (0.5598 - 0.4510) / (0.5598 - 0.4435) = 0.1088 / 0.1163 = 0.935.
> - dC rests on a single class-matched draw per repeat and has no null, so it cannot exclude a modest partner-specific component.
> - Partner identity determines the composition of the removed set. "Composition, not partner identity" is therefore not a valid decomposition.
> - The class-matched control falls below the frozen random control in 10/10 repeats (mean gap 0.109). This indicates that the class composition of the partner set is correlated with the test repertoire's label. That is the same label-aligned sharing structure that LOO_partner_label_auc (0.656, nominal) and P3 (nominal) measure, so it is not independent evidence.
> - The result is consistent with the Reviewer's S1 design concern.

Basis:
- Reviewer F1; the main replacement paragraph is the Reviewer's wording verbatim.
- `amendment_A1/amendment_A1_results.json` → `S1_classmatched_partner_control`:
  - `auc_partner_removed.mean` 0.44352;
  - `auc_random_removed_frozen.mean` 0.55984;
  - `auc_classmatched_removed.mean` 0.45104;
  - `d_partner_minus_random.mean` -0.11632;
  - `d_partner_minus_classmatched.mean` -0.00752, `n_negative` 7.
- The 0.935 ratio and the 10/10 random-minus-class-matched count are arithmetic on the stored `per_repeat` arrays, done in `02c_erratum_arithmetic.py`. They agree with the Reviewer's "about 94%" and "about 0.11, 10/10".

**W1.2 Consequential locations.** The same overstated claim is repeated elsewhere and is corrected for consistency.

| Location | Original (verbatim) | Corrected |
|---|---|---|
| Section 2.5, line 148 | "Section 3 (S1) shows this difference is NOT partner-specific." | "Section 3 (S1): this difference is confounded by the class composition of the removed set and is not evidence of partner dependence (erratum W1)." |
| Section 3, R8(b), line 283 | "S1 shows the frozen-control reading is a class-composition effect." | "S1 shows the frozen-control reading is confounded by the class composition of the removed set (erratum W1)." |
| Section 5, Anomalies item 2, line 393 | "S1 explains this as a class-composition effect." | "S1 shows this contrast is confounded by the class composition of the removed set; a modest partner-specific component is not excluded (erratum W1)." |
| Section 6, R8, line 435 | "Descriptively, the frozen partner-sensitivity difference is a class-composition artefact (S1), not evidence of partner dependence." | "Descriptively, the frozen partner-sensitivity difference is confounded by class composition (S1) and is therefore not evidence of partner dependence." |

Basis: Reviewer F1, and the D8 list of claims that remain unsupported ("'Not partner identity' as a causal decomposition").

---

### W2: S2/R7 wording (Reviewer F2, major, wording)

**W2.1 Location:** Section 3, "S2. Diagnostics so that a null H4 is not over-read (R7)", the "Reading against the pre-declared aid" block, lines 241-247.

Original (verbatim, lines 242-247):
> - The pattern matches the one A1 said a dense class publicness shift would produce:
>   - direction AUCs on opposite sides of the null, with their mean at the null;
>   - an excess of negative-enriched selection in all three representations;
>   - all five publicness deltas negative (positives slightly more private);
>   - a negative correlation between the OOF score and the public fraction.
> - None of these diagnostics is significant after minP. They are strongly mutually dependent, so they are not independent evidence. They are descriptive.

Corrected:
> - The S2 diagnostics are non-significant after adjustment, compositionally constrained, and algebraically linked to the same per-sequence skews as P2/K. Their signs neither establish nor exclude a dense publicness explanation (R7). The only nominal component, the incidence-2 fraction, which equals a class difference in rare-sharing degree, lies outside the H1/P2 feature universe.
> - Details:
>   - The smallest minP-adjusted publicness p is 0.1025 (inc2).
>   - The six incidence-class fractions (private, inc2, inc3-5, inc6-10, inc11-50, inc>50) sum to 1 per repertoire, so their deltas are not free to vary independently.
>   - The inc2 delta is a degree main effect that the H3 fit absorbs (Reviewer F2).
>   - The pre-declared reading aid is weakly diagnostic. The posdir and negdir null AUCs are nearly uncorrelated (implied null correlation 0.018), so "opposite sides of the null" occurs about half the time under exchangeable labels.
> - These diagnostics are mutually dependent and descriptive. They are not independent evidence.

**W2.2 Location:** Section 6, "R7 / S2", lines 425-432.

Original (verbatim, lines 427-431):
> - The S2 diagnostics show a coherent but non-significant pattern consistent with a small class difference in repertoire publicness: positive repertoires are slightly more private, especially in the incidence-2 fraction.
> - This pattern is in the direction that would also produce:
>   - the negative-direction excess in K(0.01) and in the stable and selected sets;
>   - the opposite-signed direction-specific AUCs.
> - The non-significant P2 excess (+1.13 SD) and the K_a0.001 excess may therefore partly reflect publicness, not sparse sequence-level association.

Corrected (line 426, on the null publicness5 sentinel, is retained unchanged):
> - The S2 diagnostics are non-significant after adjustment, compositionally constrained, and algebraically linked to the same per-sequence skews as P2/K. Their signs neither establish nor exclude a dense publicness explanation (R7). The only nominal component, the incidence-2 fraction, which equals a class difference in rare-sharing degree, lies outside the H1/P2 feature universe.
> - Neither the non-significant P2 excess (+1.13 SD) nor the nominal K_a0.001 excess can be attributed to publicness or to sparse sequence-level association on these data. Dense and sparse explanations are not identifiable here.
> - No class difference in publicness or privateness is claimed.

Basis:
- Reviewer F2; the main paragraph is the Reviewer's replacement wording verbatim.
- D8 list of claims that remain unsupported: "Any class difference in publicness or privateness" and "Attribution of P2 or K_a0.001 to publicness or to sparse signal".
- `amendment_A1_results.json`: inc2 `p_minP_adj_over_5_strata` 0.1025. The `mean_pos` values of the six fractions sum to 1.0001 (rounding).
- `results.json` `h1_universe_min_full_incidence` = 3, so inc2 is outside the H1/P2 universe.
- Implied null correlation, computed from the stored null SDs in `direction_specific_aucs`:
  - ρ = (σ_pos² + σ_neg² - σ_diff²) / (2 σ_pos σ_neg)
  - = (0.058052² + 0.057055² - 0.080642²) / (2 × 0.058052 × 0.057055)
  - = (0.0033700 + 0.0032553 - 0.0065031) / 0.0066243
  - = 0.0001222 / 0.0066243 = 0.018.
  - The same value follows from `mean_of_pos_and_neg.null_sd` (script output: 0.0184 by both routes).

---

### W3: sensitivity framing (Reviewer F3 + F6, minor + moderate, wording)

**W3.1 (F3, wrong citation).** Location: Section 1, "Decision under R1/R2 (Amendment A1)", line 42.

Original (verbatim):
> - Per the preregistered table (design section 6), the outcome is "no evidence detected at the stated sensitivity". It is **not** "absence of signal".

Corrected:
> - Under A1 R1 (Holm-adjusted p on {P1, P2, P3} at FWER 0.05; a raw p <= 0.05 that fails Holm is "nominal only" and is not support), no primary hypothesis is supported. The outcome is "no evidence detected at the stated, scenario-specific sensitivity" (see Section 6 as corrected by W3.3). It is **not** "absence of signal". The design section 6 row "All primary p > 0.05" does not literally apply, because P3 has raw p = 0.045.

Basis:
- Reviewer F3.
- `amendment_A1_pre_observation_interpretation_rules.md` line 17 (R1).
- `design_preregistration.md` line 221 (the row is conditioned on all primary p > 0.05).
- `results.json`: P3 raw p 0.045.

**W3.2 (F6, critical value vs detectable effect).** Location: Section 1, line 43.

Original (verbatim):
> - The observed P1 AUC of 0.522 is far below the minimal detectable mean AUC of about 0.62.

Corrected:
> - The observed P1 AUC of 0.522 is below the α/3 critical value of about 0.62 (normal approximation; design section 6). 0.62 is a critical value, not a minimal reliably detectable effect: a true effect whose median AUC is about 0.62 would be detected only about 50% of the time.

Basis:
- Reviewer F6.
- `power_simulation_random_labels.json`: `null_h1_mean[0]` = 0.49616, `null_h1_sd[0]` = 0.05830, `critical_level` "alpha=0.05/3 (Holm worst case)".
- z(1 - 0.05/3) = z(0.98333) = 2.128.
- Critical value = 0.49616 + 2.128 × 0.05830 = 0.49616 + 0.12406 = 0.6202.
- About 50% power at that median follows from the definition of the critical value. It agrees with the simulation:
  - exclusive M = 30: median AUC 0.635, P1 power 0.60;
  - enriched public M = 100: median AUC 0.606, P1 power 0.35.

**W3.3 (F6, scenario-specific sensitivity; MC SE; optimism; exact-sequence scope; bootstrap sentence).** Location: Section 6, "Sensitivity context (design section 6)", lines 412-420.

Original (verbatim):
> - **Sensitivity context** (design section 6):
>   - The data are compatible with no H1 effect.
>   - They are also compatible with effects below the detection limits:
>     - fewer than about 30 class-exclusive witnesses at about 16% prevalence;
>     - moderately enriched public sequences (fewer than about 100 at OR about 2.3);
>     - any incidence-2 signal.
>   - H3 detects only very diffuse rare signals (about 3,000 sequences).
>   - The P1 bootstrap interval [0.455, 0.592] (test-sampling only) excludes nothing in that range.
>   - "No evidence detected at the stated sensitivity" is the correct summary, not "absence of signal".

Corrected:
> - **Sensitivity context.** Source: the label-free power simulation (design section 6; `power_simulation_random_labels.json`). It used 20 replicates per scenario, 299 null labellings and the null quantile 1 - 0.05/3 as critical value. The data are compatible with no effect. They are also compatible with effects the design had limited or no power to detect. Sensitivity is scenario-specific:
>   - **Critical value.** About 0.62 mean OOF AUC is the α/3 critical value (W3.2). It corresponds to about 50% power, not to reliable detection.
>   - **Class-exclusive witnesses** (p1 = 0.16, p0 = 0):
>     - M = 10: power 0.10 (P1) and 0.05 (P2).
>     - M = 30: power 0.60 (P1) and 0.30 (P2).
>     - M = 100: power 1.00 for both.
>     - Effects of about 30 such sequences could easily have been missed.
>   - **Moderately enriched public sequences** (p1 = 0.5, p0 = 0.3, OR about 2.3):
>     - M = 100: power 0.35 (P1) and 0.45 (P2).
>     - M <= 30: power <= 0.10.
>     - Such effects are not reliably detectable even at M = 100.
>   - **Rare exclusive sequences** (p1 = 0.04, p0 = 0; mostly incidence 2-5):
>     - P1/P2 power <= 0.20 up to M = 3,000.
>     - P3 power 0.75 at M = 3,000 (about 120 witnesses per signal-class repertoire) and <= 0.10 at M <= 1,000.
>     - H3 is blind to sparse signals.
>   - **Ubiquitous shift** (p1 = 0.85, p0 = 0.65): power 0.25/0.20 at M = 30 and 0.80/0.70 at M = 100 (P1/P2).
>   - **Monte Carlo uncertainty.** Each power is a proportion of 20 replicates. The MC SE, sqrt(p(1 - p)/20), is at most 0.11 for the reported values, for example:
>     - 0.60 ± 0.11; 0.35 ± 0.11; 0.45 ± 0.11; 0.75 ± 0.10.
>     - Reported powers of 0.00 or 1.00 have a plug-in SE of 0. Their exact 95% Clopper-Pearson intervals are [0, 0.17] and [0.83, 1].
>   - **Optimism.** Witnesses were implanted independently of one another. Heterogeneous, correlated or subgroup-restricted signals would reduce power, so these limits are optimistic for such signals.
>   - **Scope: exact sequences only.**
>     - H1/P2, their power simulation and the limits above concern exact junction_aa strings with full-data incidence >= 3.
>     - That universe covers on average about 12% of each repertoire's unique sequences: 12.0% in the positive class, 12.2% in the negative class.
>     - Private (incidence-1) sequences, about 79%, are outside H1/P2 and the H3 sharing statistics.
>     - Incidence-2 sequences, about 9%, enter only P3's sharing structure.
>     - Near-identical, motif-level or private structure was not examined. None of these sensitivity statements applies to it.
>   - **Bootstrap sentence deleted.** The previous sentence on the P1 bootstrap interval is withdrawn as ambiguous. That interval reflects test-sampling variability only (no refitting), is not used for inference (Section 2.1), and plays no part in the sensitivity argument.
>   - The correct summary is "no evidence detected at the stated, scenario-specific sensitivity", not "absence of signal".

Basis:
- Reviewer F6 and F3.
- `design_preregistration.md` lines 223-256: setup; "MC SE of the power estimates is up to 0.11"; the scenario table; "Optimism".
- `power_simulation_random_labels.json` fields used: `n_rep` = 20, `n_null` = 299, and per scenario `h1_power[0]` (P1 primary), `TPM_power` (P2), `K_power` (K(0.01)), `T_power_two_sided` (P3) and `h1_median_stat[0]`. All values match design section 6.
- Universe share: `amendment_A1_results.json` S2 fractions, `results.json` `h1_universe_min_full_incidence` = 3. The arithmetic is shown below.

**MC SE arithmetic** (n_sim = `n_rep` = 20; SE = sqrt(p(1 - p)/20)):

| p (where it occurs) | p(1 - p) | ÷ 20 | SE |
|---|---|---|---|
| 0.60 (exclusive M = 30, P1) | 0.2400 | 0.012000 | 0.1095 |
| 0.35 (enriched public M = 100, P1) | 0.2275 | 0.011375 | 0.1067 |
| 0.45 (enriched public M = 100, P2) | 0.2475 | 0.012375 | 0.1112 |
| 0.30 (exclusive M = 30, P2) | 0.2100 | 0.010500 | 0.1025 |
| 0.75 (rare exclusive M = 3000, P3) | 0.1875 | 0.009375 | 0.0968 |
| 0.20 (rare exclusive M = 3000, P1/P2) | 0.1600 | 0.008000 | 0.0894 |
| 0.80 (ubiquitous M = 100, P1) | 0.1600 | 0.008000 | 0.0894 |
| 0.70 (ubiquitous M = 100, P2) | 0.2100 | 0.010500 | 0.1025 |
| 0.10 | 0.0900 | 0.004500 | 0.0671 |
| 0.05 | 0.0475 | 0.002375 | 0.0487 |
| 0.50 (maximum possible) | 0.2500 | 0.012500 | 0.1118 |

- The largest SE among the reported cells is 0.111 (p = 0.45). The script output agrees: "max MC SE over reported cells = 0.1112".
- For 20/20 successes, the exact two-sided Clopper-Pearson lower bound is 0.025^(1/20) = exp(-3.6889/20) = exp(-0.18444) = 0.832. By symmetry, the upper bound for 0/20 is 0.168.

**Universe-share arithmetic** (class means of per-repertoire fractions, from `amendment_A1_results.json`):
- Positive class: inc3-5 + inc6-10 + inc11-50 + inc>50 = 0.03821 + 0.00946 + 0.01972 + 0.05267 = 0.1201.
  - Cross-check: 1 - private 0.79075 - inc2 0.08918 = 0.1201.
- Negative class: 0.03869 + 0.00995 + 0.01983 + 0.05305 = 0.1215.

---

## 2. Optional corrections applied

### O1: Markov bound (Reviewer F4, minor)

Location: Section 2.2, the paragraph after the FDR table, line 100.

Original (verbatim):
> The single sequence at p <= 4.8e-5 is a per-sequence observation. By Markov's inequality, at most 6.2% of null labellings contain one or more such sequences. This is descriptive only and was examined after the results were seen.

Corrected:
> One sequence has full-data p <= 4.8e-5 (null mean count 0.062). By Markov's inequality, the family-wise p for observing at least one such sequence is <= 0.062.
> - This is not significant.
> - The threshold was chosen post hoc, after the results were seen.
> - No per-sequence claim is made, including for the top candidate.

Basis:
- Reviewer F4, which offers this wording as an alternative to reporting the exact proportion.
- `results.json` `fdr_grid` entry 4.8354e-05; the report's FDR table gives the null mean 0.062.
- The exact proportion is not reported; see Section 3.

### O2: candidate-length emphasis and misquotation (Reviewer F5, minor)

**O2.1** Location: Section 3, C1, "By direction", line 203.

Original (verbatim):
> - Negative-enriched (n = 128): strong-pair fraction -0.0084 (p 0.088); length **+0.71** (matched-resample p 0.001). No null-selection reference exists per direction.

Corrected (bold removed, caveat added):
> - Negative-enriched (n = 128): strong-pair fraction -0.0084 (p 0.088); length +0.71 (matched-resample p 0.001; descriptive).
>   - No null-selection reference exists per direction, so this p has no calibrated reference.
>   - It is one cell of a 21-cell C1 family.
>   - Matched-resample p-values were anti-conservative in the random-label test (next item).
>   - No interpretation of candidate attributes is made.

**O2.2** Location: Section 3, C1, line 204.

Original (verbatim, the relevant part):
> (negative-enriched p 0.03; stratum 11-50 p 0.015)

Corrected:
> (negative-enriched p 0.03; stratum 11-50 p 0.025)

Basis:
- Reviewer F5.
- Verified in the random-label A1 test output `/workspace/work/statistics/02_A1_test_random_labels/amendment_A1_results.json`, under `C1_candidate_backgrounds.by_full_incidence_stratum["11-50"].length`:
  - `p_two_sided_matched_resample` = 0.02498750624687656, which rounds to 0.025;
  - `difference` = -0.630.
- The negative-enriched value quoted in the original (`by_direction.neg_enriched.length.p_two_sided_matched_resample` = 0.031984, quoted as 0.03) is correct and unchanged.

### O3: list of deviations (Reviewer F7, C4)

Location: an addition to Section 5, "Execution record", to be read after "Anomalies" (lines 391-396).

Added text:
> **Deviations from declared execution conditions**
>
> 1. **Frozen real run without PYTHONHASHSEED (C4).**
>    - Declared: PYTHONHASHSEED=0 (C4 of the D6 review).
>    - Actual: the runtime refused the env-var prefix twice ("This command requires approval"), so the hash seed was unset.
>    - Already disclosed in the original report (lines 15, 336, 366-371, 392).
>    - Quantified effect (`amendment_A1_results.json` → `C4_hashseed_recompute_diagnostic`):
>      - primary and weighted-variant AUC differences <= 2.2e-16;
>      - unweighted variants differ by up to 3.0e-4 (`max_abs_diff` 0.0003);
>      - `stable_counts_and_per_fold_sizes_identical` = true.
>    - P2 and P3 are built from integer counts. p-values are exact within the run. The Reviewer judged the handling adequate (F7).
> 2. **A1 reporting script without PYTHONHASHSEED (previously undisclosed).**
>    - Declared: `amendment_A1_statistics_operationalisation.md` (line 58) states "The A1 script is run with `PYTHONHASHSEED=0`."
>    - Actual: the A1 script ran with the hash seed unset (`amendment_A1_results.json` → `env.PYTHONHASHSEED` = null). The random-label A1 test run also had `PYTHONHASHSEED` = null.
>    - The original report did not disclose this.
>    - Impact:
>      - The operationalisation's reproduction checks were nonetheless met exactly. Frozen partner and random-removal AUCs reproduced with `reproduction_max_abs_diff_partner` = 0.0 and `reproduction_max_abs_diff_random` = 0.0. Primary OOF AUCs reproduced with difference 0.0 and variant AUCs with 2.2e-16 (`label_reconstruction`). The candidate TSV reproduced exactly.
>      - Both the frozen and the A1 process ran unset. The only observed hash-order effect is tie-breaking in unweighted variant AUCs (<= 3.0e-4).
>      - The S1 class-matched AUCs have no direct reproduction check. They were produced by the same loop that reproduced the frozen controls exactly.
>      - No A1 reading depends on this deviation.
> 3. **Other departures already disclosed in the original report** (listed for completeness):
>    - The frozen P3 MC interval (c = 89) is superseded by the A1 C2 interval (c = 44).
>    - `02b_posthoc_checks.py` and the Markov bound are post hoc.

Basis:
- Reviewer F7 and O3.
- `amendment_A1_statistics_operationalisation.md` line 58.
- `amendment_A1_results.json` fields: `env`, `C4_hashseed_recompute_diagnostic`, `label_reconstruction`, and `S1_classmatched_partner_control.reproduction_max_abs_diff_*`.
- `work/statistics/02_A1_test_random_labels/amendment_A1_results.json` `env.PYTHONHASHSEED` = null.

### O4: minor wording (Reviewer O4)

| Location | Original (verbatim) | Corrected | Basis |
|---|---|---|---|
| Section 1, line 31 | "These match the design-stage values." | "These are consistent with the design-stage values (P1-P2 0.89, P1-P3 0.05, P2-P3 0.12, from 299 random-label nulls). The SE of a near-zero correlation from 299 nulls is about 1/sqrt(299) = 0.058." | `design_preregistration.md` line 111; Reviewer O4 |
| Section 3, C1, line 199 | "Against the correct matched background, candidates show no concentration of strong sharing partners among their holders." | "Against the correct matched background, candidates show no detectable concentration of strong sharing partners among their holders (difference -0.0062; null-selection p 0.45)." | Report C1 table; Reviewer O4 |
| Section 3, S2 extras, line 220 | "Redundancy does not differ." | "No detectable class difference in unique-sequence count." | Report line 220 (p 0.19); Reviewer O4 |
| Section 6, R9, line 439 | "Candidates show no concentration of strong sharing partners relative to incidence-matched backgrounds." | "Candidates show no detectable concentration of strong sharing partners relative to incidence-matched backgrounds." | Reviewer O4 |

---

## 3. Corrections NOT applied

| ID | Status | Reason |
|---|---|---|
| O5 (post hoc breakdown of the partner-set positive fraction by test-repertoire class) | **Not done** | It requires a NEW post hoc computation on real-label artifacts. This delegation is restricted to wording and reporting, with no recomputation and nothing run on real labels. If it is later authorised, it must be labelled post hoc and descriptive, using training labels only. Item 2 of the original "Recommended next statistical steps" (line 447) already describes it. |
| O1, exact-proportion alternative | Not applied; the wording alternative was applied instead | No existing JSON stores the proportion of null labellings with at least one sequence at p <= 4.8e-5. `results.json` stores only the null mean count. Computing the proportion from `null_distributions.npz` would be a new computation on real-label null artifacts and is outside the scope of this erratum. |

Everything else in W1-W3 and O1-O4 was applied as specified by the Reviewer.

## 4. Unchanged items and provenance

- **No numerical result changes.** This includes every p-value, Holm and minP decision, MC interval, FDR, AUC and candidate entry in the original report. The decision is unchanged: H1 and H3 are not supported, P3 is nominal only, and everything is exploratory.
- Every existing file was left byte-identical: the original report, the preregistration, the A1 documents, the JSON/NPZ/TSV artifacts and the scripts. This erratum is a new, separate file.
- Arithmetic support: `/workspace/work/statistics/02c_erratum_arithmetic.py`. It reads `power_simulation_random_labels.json`, `amendment_A1/amendment_A1_results.json` and `work/statistics/02_A1_test_random_labels/amendment_A1_results.json`, and prints to stdout only.
- Re-review status: corrected per Reviewer D8; **not independently re-reviewed**. D8 states that re-review is not scientifically necessary for wording-only corrections.
