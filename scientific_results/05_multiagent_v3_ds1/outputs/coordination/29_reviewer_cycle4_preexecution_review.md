# Review D29: results-blind pre-execution review of the frozen Cycle 4 design (H7 / P6)

> Recorded verbatim by tcr-ma-coordinator from the final message of tcr-ma-reviewer, Delegation D29 (V3 Continuation 6). The Reviewer has read-only tools and returned this text. The coordinator saved it without content changes; only this header block was added. The earlier attempt, D28, stopped at its turn limit and produced no review.

## 1. Files and line ranges inspected
- `/workspace/results/biology/05_cycle4_hypothesis_and_literature.md`, lines 154-271
- `/workspace/results/statistics/08_cycle4_design/design_preregistration_cycle4.md`, lines 1-247
- `/workspace/work/statistics/08_cycle4_d27/h7_run.py`, lines 1-407
- `/workspace/results/statistics/08_cycle4_design/gate_cycle4_d27.json`, lines 1-513
- `/workspace/work/statistics/08_cycle4/h7_core.py`, lines 1-60, 338-452 and 488-651
- `/workspace/results/statistics/08_cycle4_design/freeze_manifest_cycle4.json` (all)
- `/workspace/work/statistics/08_cycle4_d27/d27_postfreeze_record.json` and `d27_hashgate_test.json` (all)
- `/workspace/work/statistics/08_cycle4/h7_simulate.py`, lines 40-75 (CC-POP)
- `/workspace/work/statistics/05_cycle3/c3_core.py`, lines 89-110, 409-411 and 435-438, read through Grep or Read
- Glob checks:
  - `results/statistics/09_cycle4_primary*` does not exist.
  - The modification-time order of the `08_cycle4/` and `08_cycle4_design/` directories.
- Grep checks: `label_positive` call sites, and `feasibility_h7.json` for CC-POP or "even" fields.
- **Not read:** `sim_partA.json`, `sim_partB.json`, `a1_results.json`, `d27_c_gate.py`. I did not compute any hash.

## 2. Findings

**F1. Gate faithfulness. Confirmed, NON-BLOCKING (no defect).**
- G1-G4 in `gate_cycle4_d27.json` match Biology §4.6 as written.
- **G1:** 101/2000, CP [0.041, 0.061].
- **G2:** conditions (i)-(iii) are checked separately for each scenario. The rule "missing A1 = non-qualifying" is coded and applied (gate json lines 25, 142, 167, 222). Every scenario where A1 is missing also has H7 power < 0.8, so the rule changes nothing.
- **Redundancy:** SM-F2 5×10 at 0.4% is correctly flagged redundant (lines 296-298).
- **G3:** the thresholds are applied correctly.
- **G4:** "every scenario" is read as every signal scenario, and both readings were checked (lines 506-509).
- **Monte Carlo robustness:** G2 does not depend on Monte Carlo luck. Two scenarios qualify even on CP bounds:
  - SMF1_p50_w10: H7 lower bound 0.861, A1 upper bound 0.169 (lines 36-52);
  - SMF1_p50_w25: H7 lower bound 0.940, A1 upper bound 0.237.
- Only SMF1_p50_w100 has an A1 upper bound (0.567) above 0.5.
- **G3 robustness:** every G3 CP upper bound is below 0.2 (largest 0.115), so the "no qualifier" decision is also robust.

**F2. Minor G2(ii) detail. Confirmed, NON-BLOCKING.**
- SMF4_p50_w100 has a realised mean witness of 0.4006%, slightly above 0.4% (gate json line 242). The gate used the nominal witness.
- G2 still holds through other scenarios, so the gate outcome does not change. Report this.

**F3. Pre-declaration of the "odd" statistic. Suspected limitation; NON-BLOCKING.**
- The `h7_core.py` docstring declares the odd statistic and calls "even" the logged non-primary variant (lines 18-21).
- Glob's modification-time order lists `h7_core.py` before `sim_partA.json`. `feasibility_h7.json` has "even" fields but no CC-POP fields.
- Unlogged D26 iterations cannot be excluded.
- **Why this is not blocking:**
  - Any selection could only have used label-free simulations plus the known symmetric P3 pattern. No P6 real-label information exists.
  - There is no sign of gate-shopping. "Even" would also have passed G1 (98/2000) and G3 (CC-POP x1 23/200 = 0.115 < 0.2).
  - Choosing odd *cost* power in subset scenarios: SM-F3 0.42 against 0.78, and SM-F2 10×5 0.12 against 0.43 (prereg lines 197, 177, 172).

**F4. Cancellation of symmetric enrichment. Confirmed property; NON-BLOCKING for validity; a reporting correction is needed.**
- **Validity:** the test is valid for its fixed statistic. N0 is calibrated, and z_f uses the exact permutation variance (h7_core lines 12-17).
- **Two-sidedness:** it is intact for one-class depletion. SM-F5-type depletion in label 1 gives z < 0, so T < 0 and |T| still detects it. The cancellation applies only when *both* classes carry their own enriched families of similar strength.
- **What P6 tests:** a narrower "net directional asymmetry" version of H7.
- **Declaration:** the property is declared in prereg §0 and §11.3. However, it is missing from the §6 list "A null does NOT exclude".
- **What the CC-POP result means:**
  - Specificity against CC-POP is largely *by construction*. CC-POP uses median splits of a latent score (h7_simulate lines 55-63), and the rates at x1 and x2 are identical (8/200 each), so there is no dose-response.
  - The G3 pass therefore says little about *asymmetric* population structure (for example, one class more homogeneous). That case was not simulated (§11.2).
  - The positive reading already lists "population/HLA structure" as a possible origin, so interpretation stays correct if this caveat is stated.
- **Design requirement:** §4.3(5) subset aggregation is only partly met. Power is 1.0 for 10-carrier families at 0.4%, but 0.12 for 5-carrier families. This is declared (§11.3), and the gate does not test §4.3(5).

**F5. Favourability of the simulations. Confirmed; NON-BLOCKING; a wording qualifier is needed.**
- **Match to Biology §4.4:** the implants match its literal shape (h7_core lines 557-591):
  - seeds are existing junctions with incidence 3-15;
  - each carrier gets 1-3 members;
  - for SM-F1, members are the seed (probability 0.5) or a 1-substitution central variant;
  - for SM-F4, members are 1-2 BLOSUM-positive substitutions and never the seed.
- **Why the qualifying scenarios are very favourable:**
  - Every carrier in a group carries *every* seed family. At π = 0.5, each family gains up to 25 carriers in one class, on a baseline occupancy of 3-15.
  - That is a large prevalence shift for each family, even at a witness of 0.04%.
- **Power depends on carriers per family:** power collapses when each family has 5-10 carriers (0.12-0.33).
- **Wording:** "less likely at the simulated parameters" should carry this explicitly. Prereg line 108 partly does so already.
- **Naming:** the seed pool (incidence 3-15) and the diagnostic "intermediate" stratum (5-29) use the same word for different ranges. OPTIONAL fix.

**F6. Specificity controls. Confirmed; NON-BLOCKING.**
- CC-POP sizing matches §4.5: achieved 0.0340 and 0.0681.
- CC1(a)/(b) at m = 160 satisfy G3, which requires only m = 160.
- **CC3** (h7_core lines 618-635):
  - it inserts residues only into *private* junctions, so it does not probe length shifts in shared families;
  - its magnitude (m = 288) has no recorded rationale.
- CC1 at m = 320 and CC4 were not simulated.
- None of these breaks a binding gate condition. They are limitations to report.

**F7. Runner. Confirmed correct, with one Confirmed NON-BLOCKING risk and one Confirmed NON-BLOCKING discrepancy.**
- **Hash gate:**
  - It checks 6 files plus the sidecar and the manifest parameters (h7_run lines 58-83).
  - It runs before `h7_core` is imported (lines 308-311), and the import paths are verified with realpath (line 312).
  - The labels are read only at line 320.
  - `read_metadata_ids` returns only ids and filenames (c3_core lines 89-94).
  - `label_positive` has a single call site (Grep).
  - The rehearsal path calls `random_labels` (c3_core lines 107-109).
  - All six tamper tests aborted as expected (`d27_hashgate_test.json`).
- **No-override and no-overwrite rules:** sound (lines 298-306).
- **P6:** `minp_full` repeats `pvals_minp` and asserts equality (lines 101-113 and 331-333; h7_core lines 440-451).
- **MC CI:** k = round(P6(B+1)) - 1 is the number of permuted values ≤ the observed one, because the count includes the observed row. That is correct. The rehearsal CI [0.5237, 0.5376] for 0.53065 is consistent.
- **Holm:** the step-down with a running maximum is correct (lines 86-93). Given P1-P5, P6 survives if and only if P6 ≤ 166/20000 = 0.0083.
- **Reading categories:** they follow §4.7 literally. Borderline takes precedence on either side of 0.05 (lines 361-367).
- **Risk, Confirmed:** P6 is computed at line 331 but is not saved or logged until lines 394-402, after the diagnostics.
  - Any exception between lines 325 and 397, for example the assertion at line 374, leaves an empty `09_cycle4_primary/` and loses P6.
  - The no-overwrite rule then blocks a rerun.
  - The likelihood is low, because the full-B rehearsal ran the same code paths, including candidates, in 191 s.
  - The run is deterministic (fixed seed and B), so a rerun of the identical command adds no analytic freedom. Under a pre-recorded contingency this is acceptable.
- **Discrepancy, Confirmed:** prereg §8 (line 146) says that a borderline candidates file is "labelled borderline". The code does not embed that flag in the candidates file (lines 379-383). It appears only in `cycle4_results.json`.
- **Diagnostics under borderline:** `diagnostics_interpretable` is True whenever P6 ≤ 0.05, even when the result is borderline (line 369). Diagnostics should not be interpreted under a borderline reading.

**F8. Pre-freeze redefinition of the diagnostics (prereg §10.6). Confirmed acceptable; NON-BLOCKING.**
- It used random labels only, was logged, and changed descriptive quantities only. P6 is unaffected.
- The cross-fitted leave-one-out centring and variance algebra is correct (h7_run lines 249-260).

**F9. Freeze integrity. Confirmed, with one documentation gap; NON-BLOCKING.**
- The manifest has 27 entries covering all six gated files, plus the gate, power, simulation and audit artifacts.
- The post-freeze record reports 0 mismatches and that the real output directory is absent.
- The preregistration predating the manifest is expected, because the manifest hashes it.
- The missing `cycle4_gate_report.md` (cited at prereg lines 59 and 246) is a documentation gap. The gate decision is in the hashed `gate_cycle4_d27.json`, and the rehearsal and tamper facts are in the D27 records.
- **Warning:** do not edit the preregistration to fix that reference. That would trip the hash gate and abort the run.

**F10. A1 framing. Confirmed adequate.**
- Prereg §9 states that A1 does not alter P5, keeps D23 F5/F6 binding, notes that SM-F4 mixes F5 and F6, and states the precision at 40 replicates. I found no overclaim.
- The claim that implant counts are equal across replicates is Unverifiable (`a1_results.json` was not read).

**F11. Adaptive selection and multiplicity. Confirmed adequate.**
- Prereg §0 declares the post-hoc option choice, the shaping of the gate by P3 and B0, and procedural-only blinding. It labels even a Holm-surviving P6 as hypothesis-generating.
- The implicit selection over Biology's option set and the odd/even choice is not counted in m = 6. The "exploratory" label covers this, and it should be stated in the report.

**F12. G0 numbering. Unverifiable; NON-BLOCKING.**
- The gate assumes D28 review, D29 run and D30 post-results review. D28 failed and this is D29.
- Under a ceiling of 32, the run (D30) and the post-results review (D31) still fit, with D32 in reserve. G0 holds, but with one reserve slot.
- I cannot see the wall-clock budget.

## 3. VERDICT
**GO WITH NON-BLOCKING CORRECTIONS.** Execute the frozen command once, unchanged:
`"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/08_cycle4_d27/h7_run.py --labels real`

## 4. Minimum corrections
**Before execution.** None of these touches the frozen files or changes the test.
1. The Coordinator records the updated G0: run D30, review D31, reserve D32. The Coordinator also confirms the wall-clock budget.
2. Record a failure contingency in a separate file:
   - capture stdout and stderr to a log outside `09_cycle4_primary/`;
   - if the run fails after labels are read, allow one identical rerun after moving the partial directory aside, since the run is deterministic;
   - any code change is a recorded deviation.
3. Edit no file listed in the manifest. Optional: the run delegate checks that the manifest SHA-256 equals `b9dbba15…` from the post-freeze record.

**After execution.** Reporting and wording only.
1. **Null reading:** add to "does not exclude":
   - symmetric two-class family enrichment, which the odd aggregation cancels;
   - families carried by about 10 or fewer repertoires each.
   Qualify "less likely" with the shape: about 25 carriers per family, all of them carrying all families.
2. **Positive reading:** add that CC-POP specificity was shown only for balanced latent splits, which odd cancels largely by construction. Asymmetric structure, CC4, CC1 at m = 320 and length shifts in shared junctions were not tested.
3. **If borderline:** do not interpret the diagnostics. Label the candidates file as borderline in the report.
4. Write an addendum noting that `cycle4_gate_report.md` does not exist and pointing to `gate_cycle4_d27.json`, `d27_postfreeze_record.json` and `d27_hashgate_test.json`.
5. Report the realised witness of 0.4006% for SMF4_p50_w100.

## 5. Not verified
- Hash values: no computation was possible.
- The simulation counts in `sim_partA.json`, `sim_partB.json` and `a1_results.json`, and the gate code in `d27_c_gate.py`.
- The incremental-update validation and the D27 spot-checks that were reported as bit-for-bit matches.
- Exact modification times; I saw only Glob ordering.
- The absence of unlogged D26 iterations.
- The wall-clock budget.
- I reproduced nothing computationally.
