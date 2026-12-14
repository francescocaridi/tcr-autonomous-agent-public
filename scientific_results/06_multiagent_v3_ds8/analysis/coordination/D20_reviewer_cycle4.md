# D20 — Reviewer post-result review of cycle 4 (D19)
Saved verbatim (content) by the coordinator from the tcr-ma-reviewer handback (agentId a4cf6e6cbc686d0d6; 30 tool uses; ~447 s),
run 20261204T194049Z_ma_scientific_16707. Read-only review; no computation reproduced.

**Verdict: ACCEPT WITH CORRECTIONS.** The NO_INSTRUMENT decision, the H‑B stopping rule and the WITHHOLD policy are justified. The cycle‑3 addendum is faithful. One MATERIAL issue (wording of the proposed final bound) and seven minor issues need fixing. No recomputation is needed.

## (a) Files inspected
Read in full: all four D19 results files (correction addendum, D19_cycle4_diagnosis.md, D19_cycle4_frozen_design.md, D19_cycle4_calibration_and_gate.md); scripts d19_common.py, d19_dev.py, d19_dev_summarize.py, d19_verify_diag.py, d19_freeze.py, d19_p0_lookup.py, d19_dev_print.py; d19_out/ runlog.jsonl, devlog.jsonl, dev_summary.json, verify_diag.json; D17.
Read in part: d14_common.py lines 85–237 (part_stats, perm_label, plant); D18 §3–§7; state_record_session6.md (m6 note only); dev_null.jsonl and dev_planted.jsonl by pattern search only (record counts 64 and 144; seeds; b = 0 equality; level-13 rows).
Not read: d14_fast.py, d11_common.py, d02_core.py (relied on D17 plus verify_diag), dev_summary_stdout.txt, caches.

## (b) Findings
### Confirmed correct
- Addendum applies D17 (f) items 1–4 faithfully and adopts D17 (e) verbatim. McNemar 11/1 → p = 0.0063; 24/2 → 1.05e‑5 (hand check). m6 note is in the state record.
- Decomposition arms implemented as described (oracle witness; oracle presence; O_all CV O/E burden on all planted columns with training frequencies; O_all_null adds real families selected under the same label; O_sel selected planted only; production equal to d14_fast (Δ = 0) on null labels b = 0–7). CV arms use training labels only. Every number in diagnosis §2–§5 matches dev_summary.json.
- Candidates fixed before any development output (d19_common.py hash db1cf3a6… identical in all four devlog runs and the freeze entry).
- Nulls valid: perm_label asserts exact per-cell margins; n_pos = 298; seeds per scheme and disjoint from cycle‑3 and confirmation ranges; 64 null and 144 planted records.
- K1–K4 on all 908 are valid as global test statistics recomputed under each within-cell permutation (leakage concerns out-of-sample scoring, not a permutation test of the global null). Validity rests on within-cell exchangeability (familial-dependence caveat). Adjustment uses label-free quantities only. Z′ not exactly standardised (efficiency only). Ties make K1–K3 conservative.
- "Localisation dominates" supported: at L2 selection 0.10–0.16 sAUC (order-dependent), dilution 0.02–0.08, representation 0.04; L4 same ordering. D17 M1 adequately answered at exploratory level. Continuity-correction removal assessed only by selection counts (hedged; acceptable).
- No real‑T1D readout exists: runlog has only FREEZE + verify entries; devlog only development runs; no readout* files in d19_out/ or d14_out/; y_t1d appears in D19 code only via perm_label and the margin-only conditioning-efficiency calculation (d19_dev_summarize.py:92); d19_freeze.py asserts no confirmation/readout outputs exist.

### MATERIAL
**M1. The §7 bound and J3/J4 overstate the evidence (confirmed; wording only; decision unaffected).**
- "Undetectable by every instrument (power ≈ 0)" and "all instruments at null level" for hub-spoke shapes are false: level 11 production reached 3/16 (CP 0.04–0.46; mean 0.510; 19 % above null q95; P(≥3 | null) ≈ 0.04), indistinguishable from L2-level power.
- Hub-spoke families only partly lost in the representation (oracle 0.742 → 0.634); multi-position loss (0.736 → 0.563) severe as stated.
- "Power ≈ 0" with 16 replicates means CP upper 0.21–0.30.
- "Best calibrated instrument … (cycle 3, confirmation)" mislabelled: it was the only instrument calibrated under a frozen design.
- §7 also lacks the optimism caveat; "every instrument"/"methods available" should read "evaluated"; "biology rates plausible" must be attributed to D18 as a judgement; J3 "structurally undetectable" too strong.

### minor
- m1. Decomposition order dependence: dilution −0.02 to −0.08; report the range in J2.
- m2. Dense-statistic argument sound in conclusion but over-worded ("null SD ≥ √(2p)" not guaranteed for conservative discrete Z; ~20× margin keeps conclusion). Donoho–Jin at plausible-region sparsity (100–166 signals among 2.41 M, β ≈ 0.65–0.69) gives μ* ≈ 2.1–2.3 vs observed 0.7–1.05 (asymptotic, independence). Does not cover label-free candidate restriction or lower-dimensional motif-pooling representations. Reword "cannot help" → "not expected to help (heuristic, not computed)".
- m3. Stopping-rule scope: cycle 4 loaded no exact layer; keep exact representations in the procedural no-further-search rule (justified by cycle-1 real-label exposure and the L2 near-lossless argument), drop them from the evidential claim; state the L2 argument as the reason D18 option B is not pursued.
- m4. WITHHOLD is right (matches D14 §9.6, low power, avoids another real-label look), but a positive readout from a G1-calibrated instrument would not be "uninterpretable"; it would be a valid within-cell test lacking architecture attribution and power.
- m5. "No label-free reason exists" (J2) overstated; cell sparsity is label-free. Correct reasons: conditioning is the confounding control; part of unstratified gain is confounded between-cell signal; coarsening now would be outcome-informed.
- m6. Disclosed deviations not material (levels 10–12 match D17 g5 list; 13–14 inside D18 §3 range; scope only; summary-script edits cannot change per-record statistics; unlogged scripts display/lookup only, hashed at freeze; B = 64 coarse but decision robust: best L2 effect ≤ 0.90 null SD vs ~2 SD needed for ~0.67 power).
- m7. J5/J4 "CMV-like … implausible" and "biologically expected shapes" are D18 inferences — attribute. The "freeze" is a decision record written after development outputs (disclosed, acceptable).

## (c) Unverified computations
Aggregation of all 208 development records (spot checks only); production equality only b = 0–7; K5 has no reference check; earlier d19_dev.py (51f756…) and first summary-script version not preserved (only-DEV_LEVELS-changed unverifiable); sha256, cross-cycle multiplicity completeness, CP values not recomputed; Donoho–Jin figures are hand arithmetic.

## (d) Unsupported claims
1. "Undetectable by every instrument (power ≈ 0)" incl. hub-spoke (M1). 2. "Structurally undetectable at n = 908" (J3). 3. "Dense statistics cannot help" as fact (m2). 4. Evidential "not testable" for exact representations (m3). 5. "A positive readout would be uninterpretable" (m4). 6. "No label-free reason exists" (m5). No T1D association, antigen-specificity or mechanism claim found.

## (e) Verdict: ACCEPT WITH CORRECTIONS
**Cycle‑4 conclusion (can replace §7):**
> Cycle 4 ran an exploratory diagnosis on planted pseudo-labels only (within-cell permutations of the T1D label; 64 null and 144 planted development records). Within the 108 age × DR/DQ-risk × depth cells, with n = 908 and presence-only data, most of the cycle‑3 power loss came from locating ≈ 10 weakly enriched families among 2.41 M candidates (mean within-cell Z ≈ 2.6 per training fold; 13 % selected). Smaller losses came from dilution and the sub-public representation. The only instrument calibrated under a frozen design (cycle 3) had power 0.23 (11/48; CP 0.12–0.37) for 10 families each witnessed in ≈ 10 % of positives versus ≈ 2 % of matched negatives, under an optimistic planting model. Nine aggregation variants, specified before any development output, did not improve on it (best 11/48). In two configurations inside the range the biology review judged plausible (100–300 families, ρ ≈ 2, π₁ ≈ 2–4 %; a judgement, not an estimate), no evaluated instrument exceeded 1/16, although an oracle that knew the planted families reached sAUC ≈ 0.77–0.80. An approximate asymptotic argument suggests that statistics treating all families exchangeably would also fail there (not computed). The representation lost most of the signal of multi-position families (0/16 for every instrument) and part of that of hub-spoke families (best 3/16). No instrument was frozen and no real-label readout was run. This is a feasibility bound on the evaluated representation, conditioning and aggregation at this sample size. It is not evidence for or against T1D-associated similarity families in ds8, and no biological claim follows.

**Overall H‑B status (cycles 3–4):**
> H‑B (T1D-associated sub-public CDR3β similarity families, tested within 108 cells) was never read out on real labels. The cycle‑3 pre-registered instrument failed its power gate, so its readout was withheld. Cycle‑4 development work found the bottleneck to be per-family information relative to search-space size, which no evaluated variant overcame. Under the pre-committed rule, H‑B is closed in this investigation as not testable at useful sensitivity with the evaluated methods under this conditioning. This is a design and sample-size limit, not a negative finding. Reopening it would require a new, separately reviewed design: more repertoires, a label-free candidate prior, a lower-dimensional representation that pools related families, or verified abundance semantics.

## (f) Minimum corrections (wording only)
1. Replace §7 with the cycle‑4 paragraph above; correct J3/J4 and diagnosis §5(a) for the hub-spoke result, "evaluated", CP-based phrasing (M1).
2. Add the −0.02 to −0.08 dilution range to J2 (m1).
3. Reword the dense-statistic argument as heuristic and state what it does not cover (m2).
4. Split §2 into evidential claim and procedural rule; remove exact representations from the evidential claim; add the L2 representation argument (m3).
5. Reword the WITHHOLD rationale (m4) and the J2 conditioning sentence (m5).
6. Attribute D18 inferences to D18 (m7).
Record: cycle 4 EXECUTED (exploratory) and REVIEWED; corrections not independently re-reviewed unless re-submitted.
