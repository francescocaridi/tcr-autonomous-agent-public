# Cycle 4 pre-execution record and failure contingency (Coordinator; written BEFORE any real-label read)

Author: tcr-ma-coordinator, V3 Continuation 6. Written after the D29 results-blind review (verdict GO WITH NON-BLOCKING CORRECTIONS) and before delegation D30. This file implements D29's "before execution" corrections 1-3. It does not modify any frozen file.

## 1. Updated G0 (D29 correction 1)
- Ceiling: 32 cumulative specialist attempts. Attempted so far: D1-D29. D27 was partial (turn limit, no hand-back); D28 failed (turn limit, no output); D29 completed.
- Remaining:
  - D30: Statistics, the single real-label P6 run;
  - D31: Reviewer, post-results review;
  - D32: single reserve.
- G0 ("budget allows the real-label run and a post-results Reviewer assessment") still holds, with one reserve slot.
- **Wall clock.** The coordinator cannot read the launcher clock directly. From delegation durations (D27 about 28 min, D28 about 7 min, D29 about 4.5 min) plus coordinator time, the estimate is about 60-70 min used of the 180-min safety limit. The frozen run cost is about 3.2 min (rehearsal 191 s). This is judged sufficient for D30, D31 and synthesis.

## 2. Frozen execution (unchanged)
- Command (no overrides permitted):
  `"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/08_cycle4_d27/h7_run.py --labels real`
- Frozen manifest: results/statistics/08_cycle4_design/freeze_manifest_cycle4.json. The post-freeze record (work/statistics/08_cycle4_d27/d27_postfreeze_record.json) gives manifest SHA-256 b9dbba152e8e3e345ba8cc43a14b7fe407cc1c4d10cd2020f870ab39a7a6276e.
- The D30 delegate must verify that the manifest SHA-256 equals this value BEFORE running (D29 correction 3, optional but adopted).
- No file listed in the manifest may be edited, including the preregistration's dangling reference to cycle4_gate_report.md. That is handled as a post-hoc addendum.

## 3. Failure contingency (D29 correction 2; pre-declared)
1. **Logging.** Stdout and stderr of the run must be captured to a console log OUTSIDE results/statistics/09_cycle4_primary/, for example in work/statistics/09_cycle4_exec/. A thin, separately saved wrapper script may launch the frozen command as a subprocess and record the exit status; it must not alter arguments.
2. **Failure before labels are read** (hash gate, missing file, or existing output directory). The runner aborts before line 320. Report the exact message. No real-label information is exposed, so the cause may be diagnosed. Any fix that changes a frozen file is a recorded deviation requiring a re-freeze and a Coordinator decision.
3. **Failure after labels are read** (an exception between h7_run.py lines 325 and 397). The run is deterministic (fixed B = 19,999, perm seed 20261490, fixed frozen structure).
   - **ONE identical rerun** of the unchanged command is permitted, after moving the partial output directory aside to a NEW name. Record both attempts, and preserve the partial directory and both console logs.
   - No code change is allowed. If the identical rerun also fails, P6 is reported as **NOT OBTAINED (execution failure)**, with no reading.
4. **Partial or unexpected outputs.** Any output that is partial or unexpected is labelled incomplete and never interpreted.
5. **No additional real-label computation** beyond the frozen runner is authorised in D30: no exploratory label analyses, no "even" variant, no re-tuning.

## 4. Pre-declared reporting additions (D29 "after execution" corrections; wording only, decided before the result)
These are written down now so that they cannot depend on the outcome.
- **If null:** add to "a null does NOT exclude":
  - symmetric two-class family enrichment, which the odd aggregation cancels;
  - label-associated families carried by about 10 or fewer repertoires each.
  "Less likely at the simulated parameters" applies only to the simulated shape: about 25 carriers per family in one class, every carrier carrying every seed family (seeds of incidence 3-15).
- **If positive:** add that CC-POP specificity was shown only for balanced latent splits, which odd cancels largely by construction. Asymmetric population structure, CC4 (contamination), CC1 at m = 320 and length shifts in shared junctions were not tested.
- **If MC-borderline:** no positive reading. Diagnostics are not interpreted, even if P6 ≤ 0.05. Any candidates file is described as borderline.
- **Always:**
  - cycle4_gate_report.md does not exist (D27 stopped at its turn limit). The gate evidence is gate_cycle4_d27.json, power_simulation_cycle4_d27.json, d27_postfreeze_record.json and d27_hashgate_test.json.
  - The realised mean witness for SMF4_p50_w100 was 0.4006% (nominal 0.4%). G2 holds through other scenarios regardless.
  - The implicit selection over Biology's option set and the odd/even choice is not counted in Holm m = 6. Every result is exploratory.
