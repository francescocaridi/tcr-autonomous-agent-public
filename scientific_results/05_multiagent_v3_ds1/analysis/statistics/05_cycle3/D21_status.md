# D21 status (Cycle 3 design, H6 / P5) -- tcr-ma-statistics -- COMPLETE

No real label was read in this delegation. label_positive is read only by
c3_core.load_labels_real(), called only from c3_run.py --labels real (never invoked).

## Milestones (all complete)
- [x] Feasibility: full label-free score 35-51 s, RSS 3.3-3.5 GB; incremental engine validated vs full recompute (max |diff| 2.2e-14); hash checks exact.
- [x] Pilot (seed 20261320): selected S07 = {g_ind1, g_tail, l5_tail} by the pre-declared rule (tie with S08 broken by index).
- [x] Main simulation (seed 20261360): 42 scenarios x 60 reps, 2428 s. N0 89/2000 = 0.0445 [0.036, 0.054].
- [x] Gate: GO (calibration passes; power 1.00 at 1% witness for SM1, SM3, SM4).
- [x] Key caveat: CC1 (near-variant privatization, m=160) and CC2 (error stars, m>=24) both give P5 power 1.0; P5adj does not remove them.
- [x] Frozen scores: results/statistics/05_cycle3_design/label_free_scores.npz, sha256 1d9080db7a99dcfca85ce5c1c3ed73e9d2b0a8eeacff1cdde920ea318e71e2a1.
- [x] c3_run.py rehearsals (random seed 20261390, B 9999): pre-freeze and post-freeze (manifest_checked true), P5 0.8108.
- [x] Preregistration: results/statistics/05_cycle3_design/design_preregistration_cycle3.md.
- [x] Freeze manifest: results/statistics/05_cycle3_design/freeze_manifest_cycle3.json.

## Not done (declared)
- SM3 variant with existing intermediate-incidence members; CC3 (length shift); simulated responses of the diagnostics.

## Real-label command (NOT run)
"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/05_cycle3/c3_run.py --labels real --B 9999
