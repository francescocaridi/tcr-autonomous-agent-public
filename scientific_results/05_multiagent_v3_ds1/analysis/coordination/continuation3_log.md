# V3 Continuation 3 Log (Finalisation): tcr-ma-coordinator

This continues the same V3 investigation. It is not an independent benchmark or replication.
- Restored source: 20261128T113345Z_ma_scientific_2354.
- Original investigation: 20261127T152217Z_ma_scientific_4509.
- Inherited files (67, hash-verified by the launcher) are preserved UNCHANGED.
- All new coordinator outputs go to new filenames.

## Provenance checks (coordinator, read-only tools)
- **continuation3_provenance.json** was read:
  - completed delegations [1, 2, 3, 6, 7, 8, 9, 11, 12]; interrupted [4, 5, 10, 13];
  - cycle_2_real_labels = "not executed"; checkpoint manifest sha256 b3dcddf0...5be9.
- **File count.** Glob: 33 files under work/ and 35 under results/, 68 in total. Excluding continuation3_provenance.json, that is 67, which matches the launcher.
- **No D13 handback exists.** There is no Reviewer Cycle 2 file in results/coordination/. Interrupted D13 is treated as producing NO review and NO approval.
- **No Cycle 2 real-label output exists.** There is no results/statistics/04_cycle2_primary/. The only Cycle 2 run outputs are the random-label dress rehearsal (work/statistics/03_cycle2/dress_rehearsal_random/) and the label-free simulations.
- **Hashes.** The coordinator has no shell and cannot recompute SHA-256. Before any real-label execution, Statistics will verify the frozen-file hashes against freeze_manifest_cycle2.json using a saved script.
- **Required reading done:**
  - protocol v3; biological background v1;
  - continuation2_log.md; continuation3_provenance.json;
  - design_preregistration_cycle2.md; freeze_manifest_cycle2.json;
  - power_simulation_cycle2.json (summary sections; the per-replicate content is large);
  - cycle1_erratum_D8_corrections.md;
  - frozen c2_run.py and c2_core.py (read in full);
  - dress-rehearsal (random-label) cycle2_results.json.

## Verified data contract (unchanged; from the D1 audit)
- 100 repertoires, 50/50 labels (label_positive).
- junction_aa only; 25,000 rows per repertoire.
- No usable abundance, V/J, HLA, alpha chain, or clinical/batch covariates.
- 92.95% of global unique sequences are private.
- Overdispersed rare-sharing structure (incidence-2 dispersion 29.3).

## Budget (cumulative)
- 13 delegation attempts before this session (9 completed, 4 interrupted). Ceiling 25.
- No Cycle 3 will be opened (per the continuation instructions). The aim is to complete Cycle 2 and the final synthesis.

## Plan for this session (decided before any new delegation)
1. **D14 (reviewer), pre-results review** of the frozen Cycle 2 design and code. It must give an explicit GO / GO WITH NON-BLOCKING CORRECTIONS / NO-GO verdict. The coordinator saves the handback verbatim to results/coordination/14_reviewer_cycle2_prereg_review.md, because the reviewer has read-only tools.
2. **Gate.**
   - **NO-GO** (a substantive defect invalidates the frozen primary analysis): document the defect and STOP the real-label analysis. Any corrected protocol would be a separate, versioned exploratory analysis that needs a new decision.
   - **GO with non-blocking corrections**: record them in a coordinator pre-observation clarification file BEFORE execution. Frozen code stays unchanged; corrections apply to reporting and interpretation only.
3. **D15 (statistics), execution.** Hash verification, then the exact frozen command with B = 9999, then a results report applying the preregistered rules (with clarifications). No tuning, and the simulations are not rerun.
4. **D16 (reviewer), results review.** Computational validity separated from interpretive validity.
5. Targeted correction only if needed. Optionally a Biology interpretation, only if the results warrant it.
6. Final synthesis to a NEW file: results/coordination/final_scientific_report_continuation3.md.

## Delegation record (this session)
| # | Agent | Cycle | Purpose | Status |
|---|-------|-------|---------|--------|
| 14 | reviewer | 2 | Results-blind pre-execution review of the frozen H2' design and code | COMPLETED (~9.1 min). **VERDICT: GO WITH NON-BLOCKING CORRECTIONS.** No blocking defect in P4. Non-blocking F1-F9 confirmed: dense_shift ≠ R2-9; leading-representation ties; candidate maxT float32 exclusion; scope of "individually significant"; P4adj tests the global null only and is deflated under label-covariate alignment; P4-rejection qualification; overstated power wording; unconditional flags plus a missing rule; incomplete MC intervals. Saved verbatim as results/coordination/14_reviewer_cycle2_prereg_review.md. |

## Gate decision after D14 (coordinator)
- The D14 verdict is GO WITH NON-BLOCKING CORRECTIONS. No defect invalidates the frozen primary analysis, so the frozen code is NOT patched.
- The coordinator checked the C-F3 float32 claim against the rehearsal TSV and JSON values the reviewer quoted. It agrees with the code: there is a separate 1-row float32 matmul, compared with tolerance 1e-9.
- **Pre-observation clarifications recorded:** results/coordination/amendment_C2A_pre_observation_clarifications.md. It adopts C-F1 to C-F9 and the coordinator's decisions on F10:
  - (a) mandatory hash verification, with abort on mismatch;
  - (b) ρ_Z label-covariate descriptive;
  - (c) grid-level single-step maxT candidate p (replaces Bonferroni for calls);
  - (d) BLAS determinism noted.
  - Discipline: the post-processing script is tested on the rehearsal outputs and hash-recorded BEFORE the real run.
- **AUTHORISED:** one exact execution of the frozen command with B = 9999, conditional on the hashes matching.

## D15 record (statistics; execution)
**Status:** PARTIAL handback. The agent stopped at its 48-turn limit (~14.1 min) before writing the results report.

The coordinator verified the artifacts directly (read-only):
- **Pre-run provenance.** work/statistics/04_cycle2_exec/prerun_provenance.json, recorded 2026-11-28T16:56:55Z.
  - All 8 freeze-manifest hashes match, including c2_run.py 5b27e152..., c2_core.py 53fcf497... and the design document 7d8a7b1d...
  - GATE = PASSED. At that time the real results directory did not exist.
  - Hashes recorded at the gate:
    - amendment C2-A: 796747e8..., mtime 16:44:38Z;
    - D14 review: a6d55d95..., mtime 16:43:59Z;
    - 04b_postprocess.py: 1e20fbad..., mtime 16:55:45Z; tested on the rehearsal with self-tests passing.
- **Real run.** Console log at work/statistics/04_cycle2_exec/real_run_console_log.txt.
  - One invocation of the exact frozen command. Total 25.7 s (setup 11.9 s, loop 13.3 s); max RSS 1.74 GB.
  - Console timestamps are local time: 17:57 local corresponds to 16:57Z. This is inferred from the ordering and is not independently verified.
  - Outputs: results/statistics/04_cycle2_primary/{cycle2_results.json, label_vector.json, candidates_top25_per_representation.tsv, permutation_statistics.npz}.
- **Post-processing.** results/statistics/04b_cycle2_postprocessing/postprocessing_real.json, started 16:57:49Z.
  - Script sha 1e20fbad..., identical to the gate-recorded hash. Self-tests pass.
  - Integrity checks pass: Yall first rows equal, B0 reproduced exactly, Z PCs reproduced.
- **Key numbers (coordinator read):**

| Quantity | Value | Reading |
|---|---|---|
| P4 | p 0.2207, MC 95% [0.2125, 0.2289] | NULL |
| Leading component | red8_5:max | raw 0.0335, minP-adjusted 0.2207 |
| Cross-cycle Holm P4 | 0.4414 | |
| P4adj | 0.9796 | |
| C2 | 0.0152, MC 95% [0.0128, 0.0177] | nominal sentinel; driven by C2:max (raw 0.0079); C2:meansq 0.28 |
| B0 | 0.029 | positives more private by +0.0065 |
| ρ_Z | 0.834, lower-tail p 0.0173 | labels align with the covariates, so P4adj is deflated per C-F5 |
| Motif-space decomposition | H p 0.91; A p 0.0044 | descriptive only under C-F8 |
| R2-9 | not classified (P4 > 0.05) | |
| Mechanical flags | none disagree with the manual rules for this outcome | dense_shift = false |
| Candidates | not interpreted | R2-11 / C-F8 |

- **Missing:** results report (Step 5) and a complete handback.

## D16 record (statistics; report only)
**Status:** COMPLETED (~5.7 min). No real-label recomputation.
- **Report:** results/statistics/04b_cycle2_postprocessing/cycle2_results_report.md (sha 2244029c...).
- **File evidence:** work/statistics/04_cycle2_exec/output_file_evidence.json, from the new script 04d_output_file_evidence.py (hashes and mtimes only).
- **Single completed real invocation:**
  - outputs fall 25.5-39.6 s after the gate;
  - the results directory was absent at the gate;
  - the refuse-to-overwrite guard;
  - one console invocation.
- **Dev tries:** random-label only, and both predate the gate.
- **Console times** are UTC+1, confirmed against file mtimes.
- **Minor inconsistencies reported:**
  - exact3 rank-3 maxT p is off by 1/(B+1) (float32 issue at a non-top feature);
  - B0 field naming.
- The coordinator read the report in full. Its numbers agree with cycle2_results.json and postprocessing_real.json as read by the coordinator.
- **NOT yet independently reviewed.**

## D17 record (reviewer; results review)
**Status:** COMPLETED (~11.4 min). Saved verbatim: results/coordination/17_reviewer_cycle2_results_review.md.

**Verdict:** COMPUTATION: VALID WITH MINOR ISSUES ; INTERPRETATION: ACCEPTED WITH CORRECTIONS.
- **Confirmed:**
  - provenance: hash gate, single completed run, post-processing unchanged, random-only dev tries;
  - 04b implements C-F1, C-F2, C-F3, p_grid, ρ_Z and C-F9 as specified. The Yall sequence is effectively fully verified through the B0 exact match on all 10,000 rows.
  - The rules are applied correctly, and A p 0.0044 is correctly left uninterpreted.
  - Z conditioning is purely scale-induced and is not a numerical concern.
- **REQUIRED corrections (wording):**
  - F3: the Cycle 1 P3 MC CI must be cited as the A1-corrected [0.032, 0.059], not the superseded [0.0359, 0.0545].
  - F4: ρ_Z only conditions the P4adj reading. The composition statement must rest only on the R2-5 (C2) and R2-6 (B0) wordings, with "are consistent with" in place of "indicate".
  - Section C: the coordinator's post hoc S15 remark is acceptable only with the Reviewer's qualified wording, or it is omitted.
- **OPTIONAL:** F1 wording; F5 hash typo; F6 singular-value identity; F7 deflation quantification; F8 the prereg Section 1 "weakened" reading, with C-F7 scope.
- **No post-observation computational correction is needed.**

## Decision after D17
- **D18 (statistics):** a wording-only erratum to cycle2_results_report.md as a NEW file, implementing F3 and F4 (required) and F5, F6, F8 and the F1 wording (optional). F7 is optional, and is allowed only as descriptive arithmetic with the C-F8 constraint. The original report stays unchanged.
- **D19 (biology), in parallel:** biological interpretation of the Cycle 2 outcome (H2' null; nominal C2/B0 composition sentinels) and input to the final synthesis. At most 2 generic Europe PMC queries.
- **D20 (reviewer):** brief final check of the D18 erratum, the D19 interpretation and the coordinator's final report, if time permits. Otherwise the corrections are classified as not independently re-reviewed.

## Decision after D15
Delegate D16 (statistics) for a REPORT-ONLY task: write cycle2_results_report.md from the existing artifacts, with no new computation and no rerun. It should also confirm from file evidence that there was a single real invocation and that the dev_tries were random-label only. Then D17 (reviewer) does the results review.
