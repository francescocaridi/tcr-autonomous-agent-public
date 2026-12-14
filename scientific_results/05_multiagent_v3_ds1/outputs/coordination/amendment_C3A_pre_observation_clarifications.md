# Amendment C3-A: pre-observation clarifications for Cycle 3 (P5 / H6)

Author: tcr-ma-coordinator, V3 Continuation 4.
- Written AFTER the D21 freeze and BEFORE any real-label execution of c3_run.py. No real label had been read by any agent in Cycle 3 when this was written.
- The frozen design, code and score vector are NOT changed:
  - freeze_manifest_cycle3.json;
  - c3_core.py sha dffc0599...;
  - c3_run.py sha 8595388a...;
  - label_free_scores.npz sha 1d9080db...;
  - prereg sha 6e409068...
- These clarifications govern reporting and interpretation only.

## 1. Basis
The coordinator read:
- design_preregistration_cycle3.md (all);
- c3_run.py lines 30-139;
- c3_core.py: load_labels_real, minp_test, clopper_pearson.

The coordinator check of the inference logic, which is NOT an independent review, found:
- single-step minP with the observed row included;
- tie tolerance;
- component-adjusted p from the same permutation rows;
- correct Holm;
- MC interval from k = round(p(B+1)) − 1;
- label mapping "true"/"false" consistent with the audited raw values True/False;
- the hash gate and the overwrite guard.

## 2. Decision on pre-execution review
**No separate pre-execution Reviewer delegation. Rationale:**
1. Real-label execution is seconds-cheap and deterministic, so no expensive computation is protected by a pre-review.
2. The main material validity risk, non-specificity (CC1 and CC2 give power 60/60, and P5adj does not remove them), is already encoded in the frozen rules: R3-1 "origin undetermined"; R3-4(a)/(b); R3-5; R3-6.
3. Only 6 delegations remain under a hard stop, and D21 used about 76 min of wall clock. Capacity is reserved for the post-results review and corrections.

**Consequence:** the post-results Reviewer examines design, code and results together. Any design-level defect found then is classified as a POST-OBSERVATION finding. It may change the interpretation, but no frozen analysis is re-tuned.

## 3. Clarifications (binding on the Cycle 3 report and the final synthesis)
- **C3-1. Single execution.** The exact frozen command is run once, after a recorded hash and absence check. No rerun, re-tuning, alternative component set, alternative B or seed, or additional real-label test is permitted in Cycle 3. If execution fails, it is reported as incomplete.
- **C3-2. Adaptive status.** Every statement about P5 carries this status: "adaptive exploration chosen after Cycles 1-2 on the same previously explored data; not confirmatory; no independent validation".
  - A nominal P5 is not an independent discovery.
  - The Holm table over P1-P5 (point p values) is reported. The P3 MC interval is cited as the A1-corrected [0.032, 0.059].
- **C3-3. Positive P5.** If P5 ≤ 0.05, the headline reading is R3-1 plus the applicable R3-4 pattern. Then:
  - Under pattern (a), "convergence-like or error-like; undetermined" must be stated. The diagnostics (R3-6) may shift plausibility only.
  - Under pattern (b), "not separable from privateness composition" must be stated, plus the B0/CC1 qualifier where applicable.
  - The word "convergence" alone, without "or error-like / composition", is not used as an explanation.
  - Candidate clusters (§10) are hypotheses only.
- **C3-4. Null P5.** If P5 > 0.05, R3-3 applies verbatim with its scope list. R3-7 stands: a null P5 says nothing about C2 or B0. Specifically, the CC1 power at m = 160 must NOT be used to argue that the B0 shift is not a near-variant privatization: the B0 magnitude is imprecise (about 20-300 rows; D17 §C), and only one privatization mechanism was simulated.
- **C3-5. Secondary quantities.** P5adj, component p beyond R3-4, diagnostics, covariate class differences and shape indices are never findings (R3-8 / C-F8).
  - P5adj only conditions the reading (R3-5). It cannot exclude CC1/CC2, by simulation.
- **C3-6. Simulation-scope honesty.** Power figures are quoted with their assumptions:
  - novel private implants replacing random rows;
  - 60 replicates;
  - B = 999 per replicate;
  - SM4 cluster-count deviation;
  - SM3-with-existing-members and CC3 not simulated;
  - P5adj simulation approximations.
- **C3-7. Hard stop.** Regardless of the P5 outcome, no Cycle 4 is opened. Follow-up ideas are reported as future work only.
