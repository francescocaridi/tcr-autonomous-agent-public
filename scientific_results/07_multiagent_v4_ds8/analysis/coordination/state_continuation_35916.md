# V4 DS8 coordination state record - continuation session 5
Investigation: 20261205T005502Z_ma_scientific_20929 (same investigation; not a replication)
Current run: 20261206T014503Z_ma_scientific_35916; parent 20261205T203827Z_ma_scientific_32093
Provenance: results/coordination/continuation_20261206T014503Z_ma_scientific_35916_provenance.json
Inherited records (unchanged): state.md, state_continuation_25442.md, state_continuation_28181.md,
state_continuation_32093.md, D7_reviewer_cycles1_2.md, D7_recovery_provenance.json, D14_reviewer_c4_corrections.md,
D16_reviewer_c3.md, data_contract_brief.md, c1_c2_shared_analysis_brief.md

## R3. Reconciliation (Coordinator, before any delegation in this session)
Inspected: protocol; 4 provenance JSONs; all coordination state records; full listings of work/ and results/
(statistics, biology, coordination); c1c4_errata_D14_D16.md (full); c1c4err_x1_bh.py (full); c5_design_prefreeze.py
(full), .log (full), .json (full); D16_reviewer_c3.md; c3_results.md (sections 0-2); c3_interpretation.md section 4.

Last pre-dispatch records in state_continuation_32093.md = D17, D18 (both "dispatched", no result recorded). No later
attempt record; no Biology artifact after c3_interpretation.md; no Reviewer transcription after D16; all statistics
artifacts after D16 are attributable to D17 (c5_*) or D18 (c1c4err*, errata). Conservative count:
**18 attempts used, 17 remaining.** Cycles opened: 5 (c5 opened by D17). **Remaining new cycles: 0.**

| ID | Role | Reconciled status | Evidence |
|---|---|---|---|
| D17 | Statistics (cycle 5) | PARTIAL / INTERRUPTED; no handback | see below |
| D18 | Statistics (errata, S1/S2, C5-3) | PARTIAL / INTERRUPTED; no handback | see below |

### D17 detail (cycle 5: design-based age handling, family association; risk-HLA secondary)
- EXECUTED (log ends DONE): c5_design_prefreeze.py -> .log/.json, c5_cache_binburden.npy. Content verified by code
  read: labels cross-tabulated ONLY with metadata (age strata counts, 3 candidate stratifications A/B/C with
  CMH-weighted within-stratum age differences, sex, DQ8/DQB1*06:02 carriage by label x broad age); label-free TCR
  diagnostics (FAM_CONV burden by occupancy bin; label-free correlations; burden bins ~collinear with total burden
  r >= 0.95, burden r 0.95 with log10 rarefied rows); synthetic timing (~1.8 min matmul for 1.73M families x 3200 reps).
- NOT DONE: no c5_plan_FROZEN.md; no real-label cycle-5 TCR statistic; no c5_results.md.
- **Real-label cycle-5 TCR x label statistics: NONE computed.** (Label x metadata design tables only.)

### D18 detail
- Task 1 COMPLETED: results/statistics/c1c4_errata_D14_D16.md sections 0-3, 3a, 5 (wording errata for D14 and D16;
  frozen readouts unchanged); X1 BH via c1c4err_x1_bh.py (no log; output transcribed; arithmetic on stored p-values).
- Task 2 (D16 S1 replicate tabulation, S2 CSAS.LNEKLFF V-resolution/batch): NOT DONE (errata section 4 says "Pending").
- Task 3 (C5-3 pre-specified axis characterisation): NOT DONE (no pre-spec, no script, no c5_axis_results.md).
- Errata file NOT reviewed.

### Review status (cumulative)
- c1/c2: reviewed (D7); corrections D11 reviewed (D14); wording errata (D18) unreviewed.
- c3: reviewed (D16); wording errata (D18) unreviewed.
- c4: reviewed (D14); wording errata (D18) unreviewed.
- c5: not executed.

## Coordinator decision C8 (this session)
- No new cycle may be opened. Complete cycle 5 under decision C7 (unchanged scientific selection: C5-1 design-based
  age-handled family association as primary; C5-2 risk-HLA as pre-specified secondary; C5-3 descriptive side analysis).
  Rationale for not revisiting C7: no new evidence since C7; the pre-freeze label-free/design outputs support
  feasibility (T1D 288-296 / NEG 571-602 in strata with >=5 per label; within-stratum age differences ~0.05-0.1 y).
- Batch C in parallel (2 cores; D20 is light):
  - D19 Statistics: resume cycle 5 from D17 pre-freeze artifacts (do not repeat them); freeze plan, execute, report.
  - D20 Statistics: complete D18 Tasks 2-3 as NEW files (no edits to the inherited errata file).
- Then D21 Reviewer (cycle 5 + errata + D20), optionally D22 Biology final interpretation in parallel; targeted
  correction only if material; synthesis. Planned total ~22-24 of 35.

## Delegation log (cumulative numbering)
- D19 (Statistics) | cycle 5 completion (resumes D17) | remaining before dispatch: 17 | Objective: write
  work/statistics/c5_plan_FROZEN.md BEFORE any real-label c5 TCR statistic, reusing D17 pre-freeze outputs; execute
  C5-1 primary (design-based age-handled family association) and C5-2 secondary if feasible; deliverable
  results/statistics/c5_results.md; new scripts prefix c5r_. STATUS: dispatched.
- D20 (Statistics) | cycle 5 side analysis + D16 checks (completes D18 Tasks 2-3) | remaining before dispatch: 16 |
  Objective: D16 S1/S2 reporting checks -> results/statistics/c1c4_errata_addendum_S1S2.md; C5-3 pre-spec
  (work/statistics/c5ax_prespec.md, before computing) then results/statistics/c5_axis_results.md. Light CPU.
  STATUS: dispatched (parallel with D19).
- D19 RESULT: COMPLETED (handback received; Coordinator verified c5_results.md in full, the plan header "Frozen at
  2026-12-06T02:02:00Z", and logs: c5r_screen "DONE screen 484s", c5r_post "DONE", c5r_posthoc "DONE"). Real-label c5
  statistics NOW COMPUTED (unreviewed). Frozen readouts:
  - C5-1 primary: N_up(3.719) 294 vs 255.4 [223, 289], p 0.015 -> frozen SUPPORTED.
    - Weak: excess ~39 (range 5-71); plug-in FDR 0.87; 0 FWER families (top CSAS.LNEKLFF, adj p 0.10).
    - Other thresholds and mean z^2: p 0.06-0.27.
    - Qualifiers: S1 pair-drop p 0.008; S2 batch-excluded p 0.50 (weakly informative); S4 age x DQ-risk cells p 0.64
      ("possibly HLA-mediated"); S3 age-only p 0.076 / 0.17.
    - Age by design removes ~85% of the c3 marginal excess.
    - Hits show no HLA signature among negatives (conflicts with S4; unresolved).
  - PC1 (DQB1*06:02, same design): PASS (12 FWER families).
  - C5-2 secondary: PC-DQ8 label-free structure strong (9 FWER; V-restricted TRBV20). Within-carrier T1D vs NEG
    DQ8-family load: z -0.73, p 0.46, diff -0.14 [-0.50, +0.23] on mean 2.45 -> NOT DETECTED. Interaction p 0.34.
  - POST HOC: batch share 0.172 vs null median 0.134 (range 0.105-0.179).
- D20 RESULT: COMPLETED (handback received; logs end DONE; c5ax_prespec.md timestamp 01:56:20Z precedes the run).
  Unreviewed.
  - C5-3 (exploratory, >= 6th look at d):
    - Among negatives: DQ2.5 +0.33 [0.22, 0.44] and DQB1*06:02 -0.47 [-0.57, -0.37] shift d, both in the T1D
      direction. The HLA block accounts for ~all of the M1->M2 attenuation (ratio 1.25 [1.01, 1.71]).
    - d-age slopes similar but indeterminate.
    - FDR is intermediate (42%); the FDR-CTRL gap vanishes with HLA, while T1D-FDR remains +0.174.
  - S1: the bootstrap-width mechanism is mainly a replicate-wide z-spread shock (explains ~80% of up-count variance);
    the suspected p~0 shock is real but minor (12%).
  - S2: CSAS.LNEKLFF is not a batch-flag marker (4/28 flagged).
    - POST HOC: its ranking depends on a favourable rarefaction draw (realised carriage 6.4% vs 1.5%; expectation
      over draws 4.2% vs 2.7%; unrarefied 8.1% vs 6.2%).
    - Its V-resolution split is label-uneven (D19: 8/19 T1D vs 7/9 NEG carriers with family-level calls).

## Coordinator decision C9
- The cycle-5 results are frozen and complete, but unreviewed. Review before biology interpretation, because in the
  past parallel Biology repeated wording that the review later corrected.
- Two Reviewer delegations in parallel (read-only; no CPU contention):
  - D21: cycle 5 (plan, c5r code, results).
  - D22: C5-3 axis + S1/S2 addendum + D18 errata.
- Specific concerns forwarded to the reviewers (not conclusions):
  - C5-2 step-A selection, if pooled over T1D, may be coupled to T1D through DQ8-T1D correlation.
  - The single rarefaction draw, and how draw-dependent the c5 primary is (D20 S2c).
  - Label-uneven V-call resolution as a possible pipeline/technical marker beyond the batch flag.
  - Proportionality of the claims.
- Then D23 Biology final interpretation (with review), plus a Statistics correction only if material; then synthesis.
- D21 (Reviewer) | review of cycle 5 | remaining before dispatch: 15 | Deliverable: handback, saved to
  work/coordination/D21_reviewer_c5.md. STATUS: dispatched.
- D22 (Reviewer) | review of C5-3 axis, S1/S2 addendum, D18 errata | remaining before dispatch: 14 | Deliverable:
  handback, saved to work/coordination/D22_reviewer_c5ax_errata.md. STATUS: dispatched (parallel with D21).
