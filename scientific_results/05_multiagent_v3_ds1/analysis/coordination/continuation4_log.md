# V3 Continuation 4 Log (Cycle 3, the final cycle): tcr-ma-coordinator

This continues the same V3 investigation. It is not an independent run.
- Source run: 20261128T163013Z_ma_scientific_8222.
- Original run: 20261127T152217Z_ma_scientific_4509.
- The 91 inherited files are immutable (launcher hash-verified; manifest sha 1c79983e...). All new outputs go to NEW filenames.

## Provenance checks (coordinator, read-only tools)
- **continuation4_provenance.json read:** 19 delegations attempted, 6 remaining (D20-D25), cycles_completed 2, cycle_3 "not started", holdout_used false.
- **File count (Glob):** 47 under results/ and 45 under work/, 92 in total. Excluding continuation4_provenance.json leaves 91, which matches the manifest count. The coordinator has no shell and cannot recompute SHA-256.
- **Required reading done:**
  - protocol v3 and background v1;
  - continuation3_log.md;
  - D17 review (all);
  - D18 erratum (all);
  - D19 biology interpretation (all);
  - interim final_scientific_report.md (INTERIM: written before Cycle 2 execution, so it is not final);
  - data_audit_report.md;
  - Biology 01 sections 3-7;
  - Cycle 2 prereg sections 0-5.

## Verified data contract (unchanged since the D1 audit; re-stated for Cycle 3 delegations)
**Available:**
- 100 repertoires, 50/50 `label_positive`. Metadata fields: repertoire_id, filename, label_positive.
- Gzip files, each with the single header `junction_aa`. Exactly 25,000 rows per repertoire, about 24,986 unique.
- String duplication is negligible (max multiplicity 2-3), so there is no abundance.
- Median length 15; 99.39% canonical (C ... F/W).
- 2,116,819 global unique strings:
  - 92.95% private (incidence 1);
  - 5.41% at incidence 2;
  - 1,809 at incidence >50 (max 98).
- Rare sharing is overdispersed (dispersion 29.3). One mild overlap-outlier pair; no duplicate repertoires.

**Unavailable:** V/J/D calls, abundance, HLA, alpha chain, nucleotide sequence, age, sex, clinical data, batch/run, donor or timepoint identity, label meaning, data origin.

## Cumulative evidence entering Cycle 3
- **Primary tests:**

| Test | Hypothesis | Raw p |
|---|---|---|
| P1 | H1 OOF AUC | 0.333 |
| P2 | H1 TPM | 0.1375 |
| P3 | H3 rare-sharing homophily; MC [0.032, 0.059] | 0.045 |
| P4 | H2' | 0.2207 |

  None survives Holm.
- **Nominal sentinels:** C2 flank/length (0.0152) and B0 private fraction (+0.0065; 0.029). Origin unknown.
- **Documented blind spots (D17 §E, D19 §1):**
  - subset-prevalence / HLA-restricted-like signals;
  - heterogeneous multi-motif signals;
  - signals in shared junctions;
  - other motif geometries (gapped, position-anchored, short junctions);
  - flank-region signals.
- **Not re-reviewed:** the D18 erratum and the D19 interpretation.

## Budget plan (ceilings; 6 remaining)
| # | Agent | Purpose |
|---|---|---|
| D20 | biology | Cycle 3 hypothesis plus Europe PMC (at most 3 queries); choice autonomous |
| D21 | statistics | Design, label-free and random-label calibration, freeze. No real labels. |
| D22 | reviewer | Pre-execution design review (GO/NO-GO), plus re-review of D18/D19 (combined to save budget) |
| D23 | statistics | Single real-label execution at the frozen hash, plus results report |
| D24 | reviewer | Results review |
| D25 | reserve | Targeted correction, or Biology interpretation, if warranted |

- If D22 is NO-GO with an uncorrectable defect, D23 becomes the correction and re-freeze, and re-review may be impossible. This will be documented.
- **HARD STOP:** no Cycle 4. A NEW final report goes to results/coordination/final_scientific_report_v3_cycles1-3.md.

## Delegation record (this session)
| # | Agent | Cycle | Purpose | Status |
|---|---|---|---|---|
| D20 | biology | 3 | Cycle 3 hypothesis plus Europe PMC | COMPLETED (~7.4 min). Output: results/biology/04_cycle3_hypothesis_and_literature.md. Three EPMC queries, all successful: N1-N7 with PMIDs. Six options considered (O-A to O-F), including "no new test". **Recommended H6 / P5:** within-repertoire convergence relative to a label-free LOO cross-repertoire expectation; two-sided; at most 2-4 components; go/no-go gate (power < 0.5 at 1% witness for SM1/SM3/SM4 leads to fallback O-A). Signal models SM0-SM5; confounder controls CC1-CC3. Adaptive-selection declaration present. Coordinator read in full. |

## Decision after D20 (coordinator)
- **H6 accepted as the Cycle 3 hypothesis. Reasons:**
  - It is not a repeat of P1-P4: it needs no cross-repertoire feature identity.
  - It targets the most-cited documented blind spot (D17 §E; D19).
  - It is cheap at inference, because the score is label-free and label permutation of a fixed vector is whole-pipeline permutation.
  - It has a pre-declared go/no-go gate and a fallback.
- **The coordinator does not prescribe** the similarity definition, components or simulation implementation; those are Statistics' choice.
- **Next, D21 (statistics):** design plus label-free simulations plus a random-label rehearsal, then freeze. NO real labels. The label-free real-data score vector may be computed and hash-frozen before any label exposure. Its relation to labels must not be examined.

## D21 record (statistics; Cycle 3 design)
**Status:** COMPLETED (~75.9 min; 49 tool uses). Gate: GO. No real label read (per the agent; code path isolated).

**Frozen design:**
- Three label-free components:
  - g_ind1: Hamming-1 pairing excess over the LOO expectation;
  - g_tail: Poisson-tail cluster excess;
  - l5_tail: local 5-mer tail excess.
- P5 is single-step minP, two-sided, B = 9999, perm seed 20261399.
- The real-data score vector is frozen: label_free_scores.npz, sha 1d9080db...

**Calibration:** N0 0.0445 [0.036, 0.054]; N1 consistent with α.

**Power (60 reps):**
- SM1/SM4 at 100% prevalence: 1.0 at 0.04% witness;
- SM3: 0.83-0.95 at 0.1%;
- SM0 (homogeneous class motif) absorbed.

**KEY CAVEAT: NON-SPECIFIC.**
- CC1 (privatization, m = 160): 60/60.
- CC2 (error stars): 60/60.
- P5adj does not remove either.
- These are encoded in the frozen reading rules R3-1 to R3-9.

**Deviations:**
- SM4 cluster count;
- SM3-with-existing-members and CC3 not simulated;
- P5adj simulation approximations;
- pilot selection by index tie-break (l5 vs l6).

**Artifacts:**
- results/statistics/05_cycle3_design/{design_preregistration_cycle3.md, freeze_manifest_cycle3.json, label_free_scores.npz(.sha256), label_free_scores_summary.json, power_simulation_cycle3.json, p5adj_simulation.json, pilot_selection.json, feasibility.json}
- work/statistics/05_cycle3/ (code, sims, rehearsals, D21_status.md)

The coordinator read the prereg in full and checked c3_run.py / c3_core.py inference logic (not an independent review).

## Decision after D21 (coordinator)
- **No separate pre-execution Reviewer delegation.** The rationale is in results/coordination/amendment_C3A_pre_observation_clarifications.md §2, written BEFORE any real-label execution.
- **Pre-observation clarifications C3-1 to C3-7 recorded** in the same file.
- **Revised budget plan:**

| # | Agent | Purpose |
|---|---|---|
| D22 | statistics | Provenance gate, single frozen real-label run, results report |
| D23 | reviewer | Design + code + results review, plus a brief re-review of the D18 erratum and the D19 interpretation |
| D24 | if needed | Targeted correction (statistics) or Biology interpretation |
| D25 | if needed | Re-review, or reserve |

## D22 record (statistics; execution)
**Status:** COMPLETED (~5.8 min).

**Gate:** PASSED at 23:13:44.94Z. 23/23 manifest hashes match; amendment C3-A sha 857f4393...; output directory absent.

**Run:** the exact frozen command, once; outputs written at 23:13:51Z; runtime 0.37 s.

**Results** (coordinator verified directly in cycle3_results.json):

| Quantity | Value |
|---|---|
| P5 | 0.1499, MC [0.1429, 0.1570], not borderline |
| g_ind1 | d/SD −0.03, raw 0.88 |
| g_tail | d/SD +0.39, raw 0.0535, adjusted 0.1499 (label_1 higher) |
| l5_tail | d/SD −0.27, raw 0.17 |
| P5adj | 0.1959 |
| Holm P1-P5 | P3 0.225; all others 0.55 |

- R3-3 null reading. No candidates.
- The private_frac difference of +0.006488 reproduces Cycle 2's B0, a label-mapping consistency check.

**Report:** results/statistics/06b_cycle3_report/cycle3_results_report.md (sha 15d61714...).

**Minor:**
- The first gate launch was permission-blocked before running; it did not run.
- The console log is a transcription.

## D23 record (reviewer; Cycle 3 review plus the D18/D19 re-review)
**Status:** COMPLETED (~9.2 min). Saved verbatim to results/coordination/23_reviewer_cycle3_review.md.

**Verdict:** COMPUTATION: VALID WITH MINOR ISSUES ; INTERPRETATION: ACCEPTED WITH CORRECTIONS ; D18: ACCEPTED ; D19: ACCEPTED WITH MINOR OPTIONAL CORRECTIONS.

**Confirmed:**
- the score is label-free, so permutation is valid;
- counting is correct;
- inference functions are correct;
- the numbers match;
- rules are applied correctly;
- the gate was applied as declared.

**REQUIRED (wording):**
- F5: the simulated regime (novel private implants, E ≈ 0) is the most favourable. The null is uninformative about clusters with cross-repertoire neighbours.
- F6: SM2 used EXACT 5-mers only, so degenerate motifs were not simulated.

**OPTIONAL:**
- F2 l5 incidence wording;
- F3 g_tail X = 0 centring description;
- F6 weak cells;
- F9: c3_core.py was edited (mtime 23:07:58) AFTER the score npz (23:04:04). Closable by a label-free recomputation of S with the frozen code;
- softening the D19 wording at lines 86/94/96;
- the CC1 footnote, only in the exact wording given or omitted.

**No computational correction is needed.**

## Decision after D23 (coordinator)
**D24 (statistics):**
- (a) label-free recomputation of S, covariates and diagnostics with the FROZEN c3_core.py / c3_freeze_scores.py, compared value-wise to the frozen npz (closes F9; no labels);
- (b) an erratum to cycle3_results_report.md as a NEW file, implementing F5 and F6 (required) and F2, F3 and the F6 weak cells (optional).

Then the coordinator writes the final report, and D25 (reviewer) does a brief final check of the D24 erratum and the final report, if time permits. Otherwise both are classified as not independently re-reviewed.
