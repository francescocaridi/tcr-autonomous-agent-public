# V4 DS8 coordination state record - continuation session 3
Investigation: 20261205T005502Z_ma_scientific_20929 (same investigation; not a replication)
Current run: 20261205T152251Z_ma_scientific_28181; parent 20261205T102313Z_ma_scientific_27784
Provenance: results/coordination/continuation_20261205T152251Z_ma_scientific_28181_provenance.json
Inherited records (unchanged): state.md, state_continuation_25442.md, D7_reviewer_cycles1_2.md,
D7_recovery_provenance.json, data_contract_brief.md, c1_c2_shared_analysis_brief.md

## R1. Reconciliation (Coordinator, before any delegation in this session)
Inspected: protocol; both provenance JSONs; all coordination records; listings of work/ and results/ for
statistics and biology; c4_plan_FROZEN.md; c4_pass_full.log; c4_analysis_labelfree.log; c4_analysis.py
(mode logic and output section); c3_build.py header; c3 probe/build logs and JSON; c3_check_env.py;
c3_verify_build.py header; grep of the c3 scripts for label use.

Run 27784 was a recovery-only snapshot: 0 new scientific delegations and 0 model calls (D7_recovery_provenance.json).
Its only artifact is the verbatim recovered D7 handback.

Cumulative delegation attempts: 9 (D1-D9). The last pre-dispatch record is D9, and every artifact can be attributed
to D1-D9, so there is no evidence of further attempts. Conservative count: 9 used, 26 remaining.
Cycles opened: 4 (cycle 1 = D3/D5; cycle 2 = D4; cycle 3 = D8; cycle 4 = D9). Remaining new cycles: 1.

| ID | Role | Reconciled status | Evidence |
|---|---|---|---|
| D1 | Biology | completed | results/biology/c1_hypotheses.md |
| D2 | Statistics | completed | c1_data_audit.md + logs |
| D3 | Statistics (cycle 1) | partial; completed by D5 | c1x_* |
| D4 | Statistics (cycle 2) | artifacts complete | c2_results.md |
| D5 | Statistics (cycle 1 completion) | completed | c1x_results.md, c1x_posthoc2_* |
| D6 | Biology | partial (turn limit); deliverable present | results/biology/c2_interpretation.md |
| D7 | Reviewer (cycles 1-2) | COMPLETED (handback recovered verbatim) | work/coordination/D7_reviewer_cycles1_2.md |
| D8 | Statistics (cycle 3) | INTERRUPTED; handback never received | see below |
| D9 | Statistics (cycle 4) | INTERRUPTED; handback never received | see below |

### D8 (cycle 3, similarity / convergent families): planned, not frozen, not executed
- Exists, all label-free: c3_check_env.py; c3_build.py (probe/build modes); 40-repertoire probe (rep0) and
  build (rep9) logs/JSON/npz; c3_verify_build.py (brute-force check; no log, so whether it ran is unknown).
- No c3_plan_FROZEN.md, no full build, no results/statistics/c3_*.
- Grep shows the c3 scripts read only repertoire_id/filename from metadata. NO real-label c3 analysis has been done.
- Design note: c3_build.py equalises size by uniform row subsampling to NMIN=49,106. D7 E1 (confirmed) shows that
  presence-level thinning is not size-neutral for public/high-occupancy sequences (D8 ran in parallel with D7 and
  did not see the review).

### D9 (cycle 4, germline-matched V x J x L composition): FROZEN, label-free complete, real-label NOT executed
- FROZEN plan: work/statistics/c4_plan_FROZEN.md (09:42:46Z).
- Label-free pass complete: c4_pass_full.log reports 908/908 matching cycle 1.
- c4_analysis.py was run in "labelfree" mode only (c4_analysis_labelfree.log ends "no label statistics computed").
- The script opens c4_analysis_{MODE}.log at start. No c4_analysis_full.log exists, so "full" (real-label) mode was
  never launched. No results/statistics/c4_* exist.
- Code for full mode exists (lines 284-599) but has not been executed or reviewed.

### D7 review: corrections NOT yet implemented
Material:
- E1: R1-thin is not size-neutral.
- S1: calibrate the H12/AA block LRTs by parametric bootstrap.
- S2: wording/range for the aromatic attenuation.
Moderate: Biology interpretation updates. Cosmetic: E2.

Real-label analyses already performed: cycles 1-2 (D3/D4/D5). None for cycles 3-4.

## Coordinator decision C4 (this session)
- Batch A in parallel. Memory caps are given; there are 2 cores.
  - D10, Statistics: complete cycle 4. Run the existing frozen c4 design in full mode; do not rerun the label-free
    pass. Any extra sensitivity analysis (for example, D7 9(b) on pooled-cell weights) must be declared in a separate
    addendum BEFORE full mode. Write c4_results.md.
  - D11, Statistics: implement the D7 statistical corrections (S1 parametric-bootstrap LRT calibration; E1 optional
    size-neutrality check plus withdrawal statement; S2/E2 corrected wording) as NEW files. Inherited files must
    not be edited.
  - D12, Statistics: resume cycle 3, reusing the D8 label-free code where valid. Address D7 E1 and 9(a) in a NEW
    frozen plan before any real-label statistic, then build and execute.
- Then D13, Biology: interpret c3/c4 and the corrected c1/c2 readouts; corrected interpretation as a new file
  (D7 item 4). Europe PMC is NOT to be retried: the investigation already had 2 consecutive 502s (protocol rule),
  so only offline literature is used.
- Then D14, Reviewer: review c3, c4 and the corrections.
- Cycle 5 decision is deferred until after D14 (protocol 5.1 comparison).
- No pre-review for c3: D7 9(a) already gives the design risks, and the review budget is kept for results.

## Delegation log (cumulative numbering)
- D10 (Statistics) | cycle 4 completion | remaining before dispatch: 26 | Objective: verify that the c4 full-mode
  code implements c4_plan_FROZEN.md, optionally declare a pre-full addendum, then execute full mode once and write
  results/statistics/c4_results.md. No rerun of the label-free pass. STATUS: dispatched.
- D11 (Statistics) | cycles 1-2 corrections | remaining before dispatch: 25 | Objective: D7 corrections, namely the S1
  parametric-bootstrap LRT calibration (new script), the E1 withdrawal plus optional size-neutrality check, and the
  S2/E2/S4 corrected wording. Deliverable: results/statistics/c1c2_corrections.md and new outputs. Inherited
  files are untouched. STATUS: dispatched.
- D12 (Statistics) | cycle 3 resumption | remaining before dispatch: 24 | Objective: similarity/convergent-family
  analysis; new frozen plan addressing D7 E1 and 9(a) before any real-label statistic; build, execute, and write
  results/statistics/c3_results.md. STATUS: dispatched.
