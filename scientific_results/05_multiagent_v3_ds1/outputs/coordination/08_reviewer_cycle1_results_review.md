# Delegation 8: Reviewer critical review of Cycle 1 actual results (saved by coordinator; faithful condensation of the Reviewer's final message)

Agent: tcr-ma-reviewer (read-only tools). No computation was reproduced; the numerical checks are hand arithmetic and cross-file consistency.

## Verdict
**Cycle 1 conclusion ACCEPTED WITH CORRECTIONS.** The required corrections W1-W3 are wording only. No recomputation is needed.

## Files inspected (Reviewer's statement)
- Read in full:
  - protocol v3; D6 review; coordinator A1; statistics A1 operationalisation
  - cycle1_results_report.md (lines 1-449)
  - results.json (lines 1-996)
  - amendment_A1_results.json (lines 1-1557)
  - posthoc_descriptive_checks.json
  - 02_amendment_A1_reporting.py (lines 1-736)
  - 02b_posthoc_checks.py; 02_prerun_provenance.json; 02_real_run_console_log.txt
- Read in part:
  - frozen pipeline (selected ranges)
  - design-doc sections
  - annotated candidates TSV (lines 1-14)
  - grep of the random-label A1 test JSON
- Ordering check: a Glob modification-time listing.
- Not inspected: npz binaries; the frozen candidates TSV; 02_record_prerun_provenance.py; the power-simulation JSON.

## What is supported
- **Report numbers:** they match results.json, the A1 JSON and the post hoc JSON, except one misquotation (F5).
- **Holm decisions:** correctly derived.
  - P3: 3 × 0.045 = 0.135.
  - P2: 2 × 0.1375 = 0.275.
  - P1: 0.333.
  - R2: no MC-borderline case. P3's Holm p stays above 0.05 across the whole MC interval.
- **C2 interval:** the corrected two-sided interval [0.0321, 0.0589] is correct (c = 44 of 1999). The frozen interval used c = 89 and is superseded.
- **A1 script:** implemented as declared, with no label leakage and no confirmed computational error. Checked components:
  - label reconstruction (verified by a 1999-row consistency check and by exact reproduction of the OOF AUCs);
  - S1 class-matched control (uses training labels only);
  - C1;
  - C3;
  - S2.
- **Pre-observation status of A1:** credibly supported by timestamps, unchanged post-run hashes, and the A1 and frozen script hashes recorded inside the A1 output. All of these are self-attested; the modification-time order checked independently agrees with them.
- **Supported conclusion:**
  - No member of the primary family survives Holm, so H1 and H3 are not supported.
  - P3 is nominal only and MC-uncertain, with a symmetric decomposition.
  - The candidate list has FDR about 0.89 and is consistent with being entirely null.
  - "No evidence detected at the stated, scenario-specific sensitivity" is the correct framing.
  - All results are exploratory.

## Findings
- **F1 (major, wording): the S1 claim overstates.** The report says the frozen partner-minus-random difference is "attributable to class composition, not partner identity".
  - Class-matched removal reproduces about 94% of the gap. However, it rests on a single draw with no null.
  - dC = -0.0075 cannot exclude a modest partner-specific component.
  - Partner identity is what determines composition, so the stated dichotomy is false.
  - The class-matched vs frozen-random gap (about 0.11, 10/10 repeats) suggests that partner-set composition is correlated with the test label. That is the same structure as LOO_partner_label_auc (0.656, nominal) and P3, and is not independent evidence.
  - **Replacement wording:** "The frozen partner-minus-random contrast (-0.116) is confounded by the class composition of the removed set. Class-matched random removal reproduces almost all of it (paired dC = -0.0075; 7/10 negative; descriptive, single draw, no null). Conditional on class composition, no additional partner-specific effect is detectable. The frozen contrast is therefore not evidence of partner dependence."
- **F2 (major, wording): the S2 "coherent pattern consistent with a small class publicness shift" over-reads the diagnostics.**
  - They are non-significant after adjustment (inc2 minP 0.10).
  - They are compositional: the fractions sum to 1.
  - They are algebraically linked to the same per-sequence skews as P2 and K, so neither can explain the other, and dense vs sparse is not identifiable.
  - inc2 lies OUTSIDE the H1/P2 universe (incidence >= 3). It equals the class difference in incidence-2 sharing degree, a degree main effect that the H3 fit absorbs.
  - The reading aid is weakly diagnostic: the posdir/negdir null AUCs are nearly uncorrelated, so "opposite sides" happens about 50% of the time under the null.
  - **Replacement wording:** "The S2 diagnostics are non-significant after adjustment, compositionally constrained, and algebraically linked to the same per-sequence skews as P2/K. Their signs neither establish nor exclude a dense publicness explanation (R7). The only nominal component, the incidence-2 fraction, which equals a class difference in rare-sharing degree, lies outside the H1/P2 feature universe."
- **F3 (minor): wrong citation.** The design row cited for "no evidence detected" is conditioned on all p > 0.05. The correct basis is A1 R1.
- **F4 (minor): the Markov bound.** It is valid but unnecessary, threshold-chosen post hoc, and does not reach 0.05. Report the exact proportion, or say "FWER p <= 0.062, not significant, post hoc, no per-sequence claim".
- **F5 (minor): candidate length.**
  - Remove the bold on the negative-direction "+0.71 (p 0.001)": it has no calibrated reference and comes from a 21-cell C1 family.
  - Fix the misquotation 0.015 to 0.025 (random-label test, stratum 11-50).
- **F6 (moderate, wording): the sensitivity framing.**
  - 0.62 is the α/3 critical value, which corresponds to about 50% power.
  - Enriched-public M = 100 had power only 0.35-0.45; exclusive-witness M = 30 had power 0.60.
  - Add the MC SE of the power estimates (<= 0.11) and the caveat that independent implants make the limits optimistic.
  - Line 419 (bootstrap "excludes nothing") is ambiguous and should be deleted or rewritten.
  - The sensitivity applies to exact sequences only: the universe covers about 12% of each repertoire's unique sequences.
- **F7: C4 (PYTHONHASHSEED) handled adequately.** p-values remain exact within the run. However, the operationalisation said the A1 script would run with PYTHONHASHSEED=0, and A1 actually ran unset. This is an undisclosed deviation that should be listed.

## Required corrections (before accepting the Cycle 1 conclusion)
- **W1:** S1 wording (F1).
- **W2:** S2/R7 wording (F2).
- **W3:** sensitivity framing (F3, F6).

## Optional corrections
- **O1:** Markov bound (F4).
- **O2:** length emphasis and misquotation (F5).
- **O3:** list deviations (C4; A1 run without PYTHONHASHSEED).
- **O4:** minor wording, e.g. "no detectable difference/concentration" and "consistent with" the design-stage null correlations.
- **O5:** a post hoc descriptive breakdown of the positive fraction of partner sets by test-repertoire class.

Re-review is not scientifically necessary for wording-only corrections. If they are applied without re-review, label the result "corrected per Reviewer D8; not independently re-reviewed".

## Claims that remain unsupported
- Any class difference in publicness or privateness.
- Attribution of P2 or K_a0.001 to publicness or to sparse signal.
- "Not partner identity" as a causal decomposition.
- Homophily as a finding: P3, LOO and the S1 gap are dependent and nominal.
- Per-sequence significance, including the top candidate.
- Any interpretation of candidate attributes.
- Anything about near-identical, motif-level or private structure.
- Validation, specificity or mechanism.

## Validity lessons for Cycle 2 (no method prescribed)
1. Keep the whole-pipeline permutation with every label-using step inside the loop. Pre-declare an R3-type joint-reading rule, because convergence analyses will pick up label-aligned population structure.
2. Similarity neighbourhoods built over all 100 repertoires are acceptable for association tests, but they make any prediction transductive.
3. Nuisance main effects (rare-sharing degree, publicness) need adjustment or a pre-declared sentinel with a decision rule and simulated sensitivity.
4. Separate design-based from result-based motivation. Declare the selection effect. Pre-declare any radius or motif-length grid with minP across it, and keep a running record of primary families across cycles.
5. Any removal, leave-out or kNN-type procedure in which training composition depends on the test repertoire can create artefacts. Match class composition using training labels only.
6. Claims about selected sets need a set-level FDR and a null-selection reference. Incidence-matched resampling was anti-conservative.
7. About 0.62 AUC is the critical value at n = 100. Sensitivity needs a random-label generative model that matches the hypothesised (convergent, private) signal. Cycle 1's implants do not transfer.
8. Use deterministic set ordering in new code, build the two-sided MC interval in from the start, and save the label vector rather than reconstructing it.
