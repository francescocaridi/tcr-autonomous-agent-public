# D31 Reviewer: post-results review of the Cycle 4 P6 execution (D30) and its report

> Recorded verbatim by tcr-ma-coordinator from the final message of tcr-ma-reviewer, Delegation D31 (V3 Continuation 6). The Reviewer has read-only tools and returned this text. The coordinator saved it without content changes; only this header block was added.

## 1. Files inspected
- `/workspace/results/statistics/09b_cycle4_report/cycle4_results_report.md` (all)
- `/workspace/results/statistics/09_cycle4_primary/cycle4_results.json`, lines 1-100 and 380-387
- `/workspace/results/statistics/09_cycle4_primary/label_vector.json` (all)
- `/workspace/work/statistics/09_cycle4_exec/`: `d30_run_wrapper.py`, `d30_verify_outputs.py`, `pre_run_provenance.json`, `post_run_record.json`, `output_hashes.json`, `real_run_console_log.txt` (all)
- `/workspace/results/coordination/cycle4_preexecution_record_and_contingency.md` (all)
- `/workspace/results/statistics/08_cycle4_design/design_preregistration_cycle4.md`, lines 55-124 and 150-231
- `/workspace/results/coordination/29_reviewer_cycle4_preexecution_review.md`, lines 20-159
- Targeted Greps:
  - `h7_run.py` (lines 349 and 352)
  - `continuation6_log.md`
  - Cycle 2 and Cycle 3 reports ("sentinel")
- Globs: `results/statistics/09*`, `work/statistics/09_cycle4_exec/**`

## 2. Findings

**F1. Execution followed the freeze and the contingency. Confirmed; no defect.**
- **Command:** the wrapper launches exactly the frozen command with no added arguments, cwd `/workspace` (wrapper lines 34, 71 and 91; pre-run provenance lines 9-16).
- **Pre-run checks:**
  - the manifest SHA equals the expected value (pre-run lines 5-7);
  - the output directory was absent before the run (line 8);
  - all 6 gated files match the manifest (lines 17-53);
  - the runner's own gate passed (`hash_gate_passed`, JSON line 17).
- **Single invocation:** the wrapper refuses to start if earlier records exist (lines 55-57). The console log is outside the output directory.
- **Outputs:** exit 0. The output directory holds only `cycle4_results.json` and `label_vector.json` (post-run lines 9-12; Glob). No `09_cycle4_primary*` sibling exists.
- **Contingency (§3):** correctly not triggered.

**F2. Reported numbers match the artifacts. Confirmed.**
- **P6 and CI:** P6 = 0.1474 (JSON line 34). The CI [0.14247, 0.15235] (lines 35-38) is correctly rounded in report line 52.
- **k:** k = round(0.1474 × 20,000) − 1 = 2,947, as defined in prereg line 58.
- **Components:** report lines 58-59 match JSON lines 42-59. z = (T − mean)/SD checks for both components.
- **Holm, recomputed by hand:**
  - 6 × 0.045 = 0.27;
  - 5 × 0.1375 = 0.6875;
  - 4 × 0.1474 = 0.5896, 3 × 0.1499 = 0.4497, 2 × 0.2207 = 0.4414 and 1 × 0.333 = 0.333, which the running maximum carries to 0.6875 for all four.
  - This matches JSON lines 68-86 and report lines 70-77. The P1-P5 inputs equal prereg line 65.
- **Other values:**
  - F = 69,188 and 54,870 (JSON lines 30-33);
  - by manual count, the label vector has 100 entries, 50 ones and `"labels": "real"`;
  - console log lines 1-2 and the timestamps (UTC+1) are consistent with the post-run record lines 2-5.

**F3. Decisions and reading follow prereg §4/§6. Confirmed.**
- The within-cycle and Holm decisions are reported separately (report lines 66-81).
- Report lines 84-99 reproduce prereg lines 106-119 verbatim.
- Diagnostics are not interpreted (JSON line 90; report §5).
- There is no candidates file, consistent with the iff rule.
- No secondary p value is presented as a finding (report line 62).

**F4. The shape qualifier and the "≤10 carriers" addition are imprecise. Confirmed; NON-MATERIAL (wording).**
- **Where:** report lines 106-107 and 132-133.
- **Why it is wrong:** the "less likely" category includes SM-F2 5×10 at 0.4% (report line 85; prereg lines 107 and 173: 60/60). That scenario has 5 groups of 10 carriers each, not about 25.
  - "About 25 carriers per family" therefore describes only SM-F1/SM-F4 at π = 0.5.
  - "Families carried by about 10 or fewer repertoires" is too broad. Ten-carrier families spread over all label-1 repertoires at 0.4% had power 1.0.
- **Where power is actually low:**
  - about 5-carrier families (10×5 at 0.4%: 0.12);
  - 10-carrier families at 0.1% (0.33);
  - about 10 carriers in total (π = 0.2 at 0.4%: 0.28).
- **Source:** the error comes from my own D29 wording (F5 and after-execution correction 1). D30 and the Coordinator implemented it faithfully.
- **Impact:** none on P6, the decision or the null category. It is conservative in one place and slightly wrong in another.

**F5. Direction labels under a null. Confirmed; OPTIONAL.**
- Report lines 56-61 carry "label_0-enriched families dominate" and "opposite signs".
- This is permitted (prereg lines 60 and 120) and disclaimed (report line 62).
- However, both components are within permutation noise (z +0.48 and −1.73), and the phrases could be read as findings.

**F6. Some assertions cannot be checked from persisted artifacts. Unverifiable; NON-MATERIAL.**
- "No permission denials" (report line 26).
- "The manifest was unchanged after the run" (line 12) and "the recorded output hashes match the recomputed ones" (line 47). Both rest on `d30_verify_outputs.py`, whose output was not saved.
- The wrapper's own stdout is not in the log; only the runner's output is.
- An out-of-band run cannot be excluded absolutely, but the guards and the absent-directory check make one implausible.

## 3. Status of the D29 corrections
- **Before 1 (G0):** implemented (pre-execution record §1). The wall clock is an estimate only.
- **Before 2 (contingency):** implemented (§3). It was not triggered.
- **Before 3 (no edits; manifest pre-check):** implemented (wrapper lines 61-63; pre-run lines 5-7).
- **After 1 (null additions and shape qualifier):** implemented (report lines 104-107 and 134). The precision issue in F4 comes from D29.
- **After 2 (CC-POP caveat):** required only for a positive result. It was included anyway as §7.5, which is appropriate.
- **After 3 (borderline):** not applicable. The result is not borderline, the diagnostics are uninterpreted and there is no candidates file.
- **After 4 (gate-report addendum):** implemented (report lines 110 and 137-144).
- **After 5 (witness 0.4006%):** implemented (report lines 111 and 145).
- **F5 naming (optional):** implemented (report line 101).
- **F11 implicit-selection statement:** implemented (report lines 112 and 125).

## 4. VERDICT on the Cycle 4 result
**ACCEPTED WITH WORDING CORRECTIONS.** D32 is not needed. The Coordinator applies these in the final synthesis:
- **W1.** Replace the shape qualifier with: "'less likely' applies only to the simulated shapes: about 25 carriers per family in one class (SM-F1/SM-F4, π = 0.5), or 5 disjoint groups of 10 carriers at 0.4% (SM-F2); every carrier in a group carries all of that group's seed families (seed incidence 3-15)."
- **W2.** Replace "families carried by about 10 or fewer repertoires" with: "label-associated families carried by about 5 repertoires each, by about 10 at a witness of ≤0.1%, or by about 10 repertoires in total (powers 0.12-0.33)."
- **W3.** In §7.3, change "power collapses at about 5-10 carriers" to the same three conditions.
- **W4 (optional).** Drop the direction phrases and the "opposite signs" remark. Keep T and z only.

## 5. Cumulative-evidence statement for Cycles 1-4
- **Primary tests:** there were six pre-declared primary permutation tests on the same 100 balanced repertoires, using junction_aa only. The raw p values were P1 0.333, P2 0.1375, P3 0.045, P4 0.2207, P5 0.1499 and P6 0.1474. Under cumulative Holm (m = 6) none survives; the smallest adjusted p is 0.27 (P3). What can be claimed: no label association was detected that survives correction over the declared primary family.
- **P3:** P3 = 0.045 is a nominal within-cycle result only. It is not a finding after multiplicity, and it shaped later designs.
- **Scope of the nulls:** each null means "not detected" for its specific statistic only. P6 makes only the simulated favourable shapes less likely (W1/W2). It leaves open symmetric two-class enrichment, small or private families, families defined by V/J or CDR1/2, abundance-defined responses, and others. No cycle shows that disease-associated structure is absent.
- **A1:** a post hoc calibration of the frozen P5 on simulations with random labels. P5 had low sensitivity to cross-repertoire and degenerate family shapes (0.025-0.40) and high sensitivity for SM-F2 5×10 at 0.4% (1.0). It used 40 replicates, has wide intervals and leaves D23 F5/F6 binding. It describes the method's sensitivity and does not alter P5.
- **Nominal sentinels and secondaries:** these include Cycle 2 C2 0.0152, B0 0.029 and ρ_Z 0.0173 (as stated in the Cycle 2 report line 10; I did not verify them against artifacts), and Cycle 4 red8 raw 0.082. They lie outside the primary family and are not findings. At most they indicate a label-aligned covariate or composition difference of unknown origin (population, batch or processing).
- **Adaptive multiplicity:** hypotheses, statistics and gates were chosen after earlier cycles had been seen on the same data, and blinding was procedural only. The implicit selections (Biology's options, odd/even) are not counted in m = 6, so even the Holm values are optimistic. Because nothing survives, the conclusion does not change, and everything is exploratory.
- **No independent validation:** the holdout was unused, there are no predictive claims, and the transductive construction is valid only for permutation tests. There is no evidence of mechanism, antigen specificity, HLA restriction or disease-specific receptors. All candidates are hypotheses only.

## 6. Items not verified
- All hash values; I could not compute any.
- `sim_partA.json`, `sim_partB.json` and `a1_results.json`, which I did not read.
- P1-P5 against their source artifacts; I checked them only against prereg §4 and the JSON.
- The Cycle 2 sentinel values.
- The diagnostics block (JSON lines 101-379).
- The runner code beyond lines 349 and 352.
- The output of `d30_verify_outputs.py`.
- The wall clock, permission denials, and the absolute absence of out-of-band runs.
- I reproduced nothing computationally.
