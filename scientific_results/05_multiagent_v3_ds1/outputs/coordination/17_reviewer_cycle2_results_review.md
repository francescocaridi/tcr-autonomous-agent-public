COMPUTATION: VALID WITH MINOR ISSUES ; INTERPRETATION: ACCEPTED WITH CORRECTIONS

# D17: independent post-results review of the Cycle 2 (H2') real-label analysis

## 1. Files and line ranges inspected
All reading was read-only. I recomputed nothing; the only checks were hand arithmetic on reported values.

- **The report under review:** `/workspace/results/statistics/04b_cycle2_postprocessing/cycle2_results_report.md`, lines 1-386 (all).
- **Primary results:** `/workspace/results/statistics/04_cycle2_primary/cycle2_results.json`, lines 1-335 (all).
- **Post-processing output:** `/workspace/results/statistics/04b_cycle2_postprocessing/postprocessing_real.json`, lines 1-395, 3364-3398, 4397-4456 and 5410-5997.
- **Post-processing script:** `/workspace/work/statistics/04_cycle2_exec/04b_postprocess.py`, lines 1-709 and 800-904. I did not read the self-test bodies at lines 709-800.
- **Frozen run code:**
  - `/workspace/work/statistics/03_cycle2/c2_core.py`, lines 255-386, plus grep hits at 99-121 and 133-148;
  - `/workspace/work/statistics/03_cycle2/c2_run.py`, lines 150-270;
  - `/workspace/work/statistics/03_cycle2/c2_simulate.py`, lines 1-30 and 59-61.
- **Provenance:**
  - `/workspace/work/statistics/04_cycle2_exec/prerun_provenance.json` (all);
  - `04a_prerun_provenance.py`, lines 60-96;
  - `real_run_console_log.txt` (all);
  - `output_file_evidence.json` (all);
  - `04d_output_file_evidence.py` (grep only);
  - `00_inspect_rehearsal_npz.py` (all).
- **Rules:**
  - `/workspace/results/statistics/03_cycle2_design/design_preregistration_cycle2.md`, lines 1-200;
  - `/workspace/results/coordination/amendment_C2A_pre_observation_clarifications.md` (all);
  - `/workspace/results/coordination/14_reviewer_cycle2_prereg_review.md`, lines 200-264.
- **Simulation:** `/workspace/results/statistics/03_cycle2_design/power_simulation_cycle2.json`, lines 7201-7240 and 7558-7593.
- **Cycle 1 context:**
  - `/workspace/results/statistics/02_cycle1_primary/cycle1_results_report.md`, lines 20-35, plus grep hits at 175-176;
  - `cycle1_erratum_D8_corrections.md`, grep hits at lines 18 and 308;
  - `/workspace/results/biology/02_cycle1_interpretation_and_cycle2_hypothesis.md`, grep hit at line 84.
- **Not opened:**
  - `candidates_top25_per_representation.tsv` (I saw its contents only as echoed in `postprocessing_real.json`);
  - `permutation_statistics.npz` and `label_vector.json`;
  - `pp_try1.json`, `pp_try2.json` and `postprocess_rehearsal_random.json`;
  - any data or holdout file.

## 2. Overall assessment
- **What is supported:**
  - The primary conclusion is supported: P4 = 0.2207, MC CI 0.2125-0.2289, so no H2' association was detected. The prescribed C-F7 wording is used.
  - The execution discipline is sound: hash gate passed, one real run, post-processing at the gate-recorded hash, and dev tries on random labels only.
  - The post-processing implements the clarifications as written.
  - Every number in the report that I checked matches the JSON artifacts, with two exceptions (Findings 3 and 5). Neither affects any conclusion.
- **What needs correcting:** two wording-level REQUIRED corrections (Findings 3 and 4). There is no computational error that needs a post-observation correction.

## 3. Findings

**Finding 1. The provenance claims are supported.** Confirmed. No correction required; Optional wording improvements below.
- **Hash gate:** passed at 16:56:55Z (`prerun_provenance.json`, lines 2 and 82-83 for the gate; 120-123 for results absent at the gate). The gate requires matching manifest hashes, absent real results, and a post-processing hash equal to the tested version (`04a_prerun_provenance.py`, lines 80-83).
- **One completed real run:**
  - The outputs fall in a 14.1 s window, 25.5-39.6 s after the gate (`output_file_evidence.json`, lines 131-146).
  - The console log shows one invocation (lines 1-4).
  - The overwrite guard is at `c2_run.py` lines 161-162.
  - The timing is consistent: inferred start 16:57:08.5Z, plus 11.93 s of setup, gives the `label_vector.json` mtime of 16:57:20.466Z.
- **Post-processing unchanged:** `postprocessing_real.json` lines 3 and 9-13 give the self-computed `script_sha256`, which equals the gate record (`prerun_provenance.json`, line 102). Its input hashes equal the primary output hashes.
- **Dev tries:** both have `label_mode` random, the rehearsal `in_dir`, and predate the gate (`output_file_evidence.json`, lines 93-111 and 138-141).
- **Optional wording changes:**
  1. In report line 80, change "leaves no room" to "leaves essentially no room". About 12.7 s passed between the provenance file mtime (16:56:55.83Z) and the inferred start, against 11.9 s of setup before labels load. Even an interrupted earlier run in that window would have exposed only the label vector, not a statistic.
  2. Add the stronger argument: seeds and code are fixed and the pipeline is deterministic up to BLAS last digits, so a repeat run could not have been used to select an outcome.
  3. Mention `00_inspect_rehearsal_npz.py`. It is unreported, read-only by design (it prints npz shapes and row 0) and wrote no output file. I cannot verify which directory it was run on, but it has no consequence.

**Finding 2. `04b_postprocess.py` implements C-F1, C-F2, C-F3, §2(b), §2(c) and C-F9 as specified.** Confirmed. No correction required.
- **C-F1:** lines 234-270 match D14 lines 206-212. Dense takes precedence, `fdr_hat` = null gives "undetermined", and nothing is classified when P4 > 0.05.
- **C-F2:** lines 213-222 use exact equality on the minimum raw p.
- **C-F3:** lines 203-207 match D14 line 221.
- **§2(c) p_grid:**
  - Lines 342 and 353 take the maximum over npz P4 columns [0, 2, 4, 6] across all B+1 rows, including row 0, test `≥ |d| − 1e-6`, and apply the floor 1/(B+1).
  - The `:max` components are max|d| (`c2_core.py` line 312), so they are on the same scale as candidate |d|.
- **§2(b) ρ_Z, Yall regeneration:**
  - Yall is regenerated identically to the frozen run (`04b` lines 418-419 vs `c2_run.py` lines 181-182).
  - It is verified against the five stored `Yall_first_rows` (with a STOP on mismatch, lines 420-424).
  - B0 recomputed for all 10,000 rows matches the npz exactly (max diff 0.0; lines 426-429; JSON lines 5716-5717). This effectively verifies the whole permutation sequence, not just its first five rows.
- **§2(b) ρ_Z, formula and reference:**
  - Lines 433-439 compute ‖(I−H_Z)w‖²/‖w‖² with Q from QR, the same basis as `c2_core.py` line 285.
  - The lower tail includes the observed row (line 445).
  - The analytic null mean 1 − 7/99 = 0.9293 is correct, because w ⊥ 1 and 1 ∈ span(Z). It agrees with the empirical 0.9285.
- **C-F9:** lines 181-200 and 480-524. Doubled two-sided p values (A, prevalence, length residual) use the wider of the literal and doubled intervals. The stored CIs for P4, P4adj, C2 and B0 are reproduced exactly (JSON lines 4397-4442).
- **Rule selector:** lines 556-642 branch correctly. In particular, no C-F5 wording is emitted when P4 > 0.05 and P4adj > 0.05 (lines 579-591).

**Finding 3. The report cites a superseded Cycle 1 P3 interval.** REQUIRED: erratum only, with no effect on conclusions. Confirmed.
- **What the report says:** report lines 127 and 196 give P3's MC CI as 0.0359-0.0545, and `postprocessing_real.json` lines 5494-5513 mark it `matches_stored_cycle1: true`.
- **What the authoritative record says:** that value is the frozen interval in `results.json`. The Cycle 1 report explicitly supersedes it with the A1-corrected doubled interval [0.032, 0.059] (`cycle1_results_report.md` lines 29 and 175-176; erratum line 18; erratum line 308, "c = 89 superseded by … c = 44").
- **Why it happened:** `04b` line 510 calls `ci_perm` for P3 without `doubled=True`.
- **Correction:** cite [0.032, 0.059] in the Cycle 2 report and the final synthesis. P3 is MC-borderline under either interval, and no recomputation is needed.

**Finding 4. ρ_Z is used beyond its pre-declared role.** REQUIRED: wording. Confirmed, by comparing the text with the amendment.
- **The rule:** Amendment §2(b) (line 37) says ρ_Z "only conditions the P4adj reading under C-F5". C-F8 adds that "No secondary or descriptive p is a finding on its own".
- **The deviation:** report line 10 and §9.2 (lines 324-327) list ρ_Z as one of three nominal quantities that "together … indicate" a covariate-composition difference.
- **Correction:**
  - Base the composition statement only on the prescribed R2-5 (C2) and R2-6 (B0) wordings.
  - Report ρ_Z only as documenting the label–Z alignment that deflates P4adj.
  - Replace "indicate" with "are consistent with".
- **Context (my arithmetic, post hoc, not for use as evidence):** from Δpf = 0.00649 and the private-fraction SD of about 0.0144 implied by the Z singular values (see Finding 6):
  - the private-fraction direction accounts for about 0.048 of 1 − ρ_Z = 0.166, against a null expectation of 0.010 for one dimension;
  - the other six directions account for about 0.118, against a null expectation of 0.061;
  - so ρ_Z overlaps B0 partly, but it is not B0 restated.

**Finding 5. One abbreviated hash is wrong.** Optional. Confirmed.
- Report line 32 gives the D14 hash as `a6d55d95…6b29`. The actual value ends in `…746b01` (`prerun_provenance.json`, line 95).
- This is a typo only.

**Finding 6. Z's conditioning is not a numerical concern, and the report's explanation is adequate.** Optional addition. Confirmed by arithmetic.
- **Where the small singular values come from:**
  - Singular values 2-6 equal the C2 PC norms. For example, √(0.04490 × 129 × 99) = 23.947 and √(0.03088 × 12,771) = 19.86. So the two small values belong to the [1, pf, meanlen] block.
  - The top singular value of 150.99 implies a mean eligible length of about 15.0 aa.
  - The singular value 0.1434 corresponds to a private-fraction SD of about 0.0144. That is consistent with the B0 result: 0.00649 / (0.2 × 0.0144) ≈ 2.25 SD, normal two-sided p ≈ 0.024, against the permutation p of 0.029.
  - The singular value 0.0074 × about 15 corresponds to a mean-length SD of only about 0.011 aa, which is roughly sampling noise for about 19,500 junctions. The ill-conditioning is therefore purely scale-induced, and meanlen is close to a noise covariate.
- **Numerical safety:**
  - Householder QR in float64 at a condition number of 2e4 gives a subspace error of about 1e-12.
  - The `matrix_rank` tolerance is about 3e-12, far below 0.0074.
  - The SVD cross-check reproduces ρ_Z to 15 digits.
  - The same Z defines both the observed value and the permutation reference.
- **Conclusion:** there is no concern for P4adj or ρ_Z. The report could add the singular-value identity above to firm up its "unverified inference" (lines 152-154).

**Finding 7. The P4adj deflation can be quantified from the reported numbers.** Optional. This is my arithmetic; the interpretation of the per-component drops is suspected, not verified.
- **Prediction:** global C-F5 deflation predicts that observed d² values shrink by a factor of ρ_obs / E[ρ_null] = 0.834 / 0.929 ≈ 0.90 relative to the permutations.
- **Top-25 components:** all four shrink by 9.6-10.7%:
  - exact3: 10.086 → 9.067;
  - exact4: 12.965 → 11.661;
  - red8_4: 8.812 → 7.871;
  - red8_5: 11.304 → 10.214.
- **Max components:** exact3 and exact4 shrink by 1.4% and 4.9%, which fits global deflation. red8_4 and red8_5 shrink by 12.9% and 19.3%, more than global deflation, which suggests covariate-aligned contrast in those leading features.
- **What this means:** it supports the "uninformative" reading. Report line 345 ("qualitatively what deflation predicts") is accurate for the top-25 components but incomplete for the red8 maxima. Under C-F8 this must not be used to interpret the red8_5 feature.

**Finding 8. The preregistration's Section 1 reading is omitted.** Optional. Confirmed.
- `postprocessing_real.json` lines 5960-5963 record "H2' weakened by a P4 null …" (prereg line 19). The report never states it.
- It may be added, but only with the C-F7 scope: weakened only for homogeneous whole-class signals of the simulated kind.

**Finding 9. Rules and wording are applied correctly.** Confirmed. No correction required.
- R2-1 to R2-12 and C-F1 to C-F9 are applied correctly.
- The R2-3/C-F7 text is correct, with exact CP intervals that match `viii_power_CP` (JSON lines 5551-5605).
- The R2-5 and R2-6 prescribed phrases are used.
- R2-4, R2-7, R2-8, R2-9 and R2-10 are correctly left uninterpreted.
- The A p (0.0044) is correctly left uninterpreted:
  - no rule attaches to it, R2-7 requires a positive P4, and the C-F8 general clause applies;
  - it is the smallest of about two dozen unadjusted descriptive p values, and a Bonferroni-type threshold would be about 0.002;
  - the effect is about 1% of PP/NN (A = 1.06e-4 against roughly −0.0102).
- No biological, antigen or mechanistic overclaim was found. The overclaim is Finding 4; the underclaim is Finding 8.

## 4. Answer to C (the post hoc remark)

**Verdict:** defensible only if clearly labelled post hoc and qualified more than the proposed wording is. As proposed, it is incomplete. If it is included, adding these qualifications is REQUIRED.

**What holds:**
- S15 was preregistered at exactly this results-informed magnitude: Biology line 84 gives 0.7908 vs 0.7843, about 160 rows. So the scenario was not chosen after the results.
- The counts are confirmed (`power_simulation_cycle2.json`, lines 7220-7231):
  - S15: C2 1/30 (exact CP about 0.001-0.17), B0 18/30.
  - S16 (m = 320): C2 18/30, B0 30/30 (lines 7577-7588).

**What the proposed wording omits:**
1. **The observed shift is imprecise.**
   - The standard error of Δpf is about 0.2 × 0.0144 ≈ 0.003, my estimate.
   - That gives an approximate 95% range of 0.0008-0.012, or roughly 20-300 rows out of 25,000. This reaches the S16 magnitude, where C2 rejected in 0.60 of replicates.
   - The estimate is internally consistent with the simulation: it predicts S15 B0 power of about 0.57 (observed 0.60) and S16 power of about 0.99 (observed 1.00).
   - "At the observed magnitude" therefore means only "at the point estimate".
2. **The C2 rate is unconditional.** 1/30 is a marginal rate, not conditioned on a B0 as large as the observed one. B0 and C2 statistics may covary through the pf–composition correlation; this was not checked.
3. **Only one mechanism was simulated.** Shared junctions became near-variants through one central substitution, which keeps the parent's length and flanks (prereg lines 117 and 194). That makes it a minimal-C2 route to privateness. Other routes (insertion length, V/J usage, age or clonality, depth or processing) could couple privateness to flank/length composition much more strongly.
4. **The remark must not narrow R2-5.** R2-5 explicitly keeps "a privateness composition shift" among the possible origins. "Not readily explained" invites an unsupported non-privateness reading.

**Suggested wording, if used:**
> "Post hoc remark (not preregistered, not a test, no inferential weight). The observed private-fraction difference (+0.0065, about 160 of 25,000 rows; B0 p = 0.029) matches the results-informed magnitude of simulation S15 (m = 160). In S15, the single simulated privateness mechanism (shared junctions converted to private near-variants by one central substitution, preserving length and flanks) produced C2 rejection in 1/30 replicates (exact 95% CI 0.001-0.17) and B0 rejection in 18/30. At m = 320, C2 rejected in 18/30. Because the observed shift is itself imprecisely estimated (B0 is only nominal; roughly 0 to 2 times the S15 magnitude is compatible), simulated C2 rates were not conditioned on the observed B0, and other privateness mechanisms were not simulated, the simulation neither explains nor excludes a privateness contribution to the nominal C2 difference, whose origin remains unknown (R2-5)."

Leaving the remark out entirely is also acceptable.

## D. Required corrections, and whether the computation needs correcting
- **REQUIRED:**
  - Finding 3: the Cycle 1 P3 interval erratum.
  - Finding 4: the ρ_Z role and "indicate" wording.
  - Section C: the qualifications, if the remark is used.
- **OPTIONAL:** Findings 1 (wording), 5, 6, 7 and 8.
- **Computation:** no post-observation correction is needed. Finding 3 is a citation fix. Correcting the `04b` output itself would be unnecessary; if done, it would have to be labelled a post-observation correction under Amendment §4.5.

## E. Overall evidence assessment for the final synthesis

**What the investigation does and does not support:**
- **No preregistered hypothesis is supported.** Four primary tests were run across two cycles (P1 0.333, P2 0.1375, P3 0.045, P4 0.2207), and none survives Holm (minimum adjusted p 0.18). H1, H3 and H2' are all unsupported.
- **Scope of the H2' null:**
  - It covers homogeneous whole-class central k-mer signals among private junctions of the simulated kind. These are less likely, not excluded: estimated power was 0.80-1.00 at 0.02-0.05% witness, under optimistic assumptions and with n = 30 replicates per scenario.
  - At 0.008% witness the null is weak (power 0.30-0.70).
  - The Cycle 1 nulls keep the scope set in the D8-corrected Cycle 1 report.
- **What the nulls do not address:**
  - subset-prevalence (HLA-restricted-like) signals;
  - heterogeneous multi-motif signals;
  - signals in shared or recurrent junctions;
  - anything that needs abundance, V/J, HLA, alpha-chain or batch information.

  They do not support "no disease-associated TCR structure exists".
- **A weak, recurrent, label-aligned composition pattern:**
  - It consists of nominal rare-sharing homophily (P3, MC-borderline), positives being slightly more private (+0.0065; B0 0.029, on the same data as the Cycle 1 post hoc observation) and a nominal flank/length sentinel (C2 0.0152).
  - The components are unadjusted, non-independent and unconfirmed, and the pattern is of unknown origin: technical, germline, HLA, disease or privateness composition.
  - It is not evidence for any hypothesis.
- **No sequence-level claims:** there is no support for antigen specificity, mechanism, or any individual motif or candidate. No candidate reaches p_grid ≤ 0.05, and the lists are not interpretable.
- **Unit of inference:** labels are at repertoire level and n = 100. The transductive label-free preprocessing is valid for permutation association tests but would not support predictive claims.
- **Execution vs scope:** execution was strong (preregistration, hash gate, single run, pre-tested post-processing). The limits are scope (previously explored data, simulation optimism, no independent validation), not computation.

**Future work (not to be executed here):**
1. Confirm the composition pattern on independent data. Preregister a directional private-fraction and flank/length test, run once, on an independent cohort or under a new holdout-specific protocol.
2. Obtain metadata (batch/run, depth, age, HLA, V/J calls, abundance) and test whether the composition differences survive batch-stratified permutation or covariate adjustment.
3. Extend the simulations to realistic privateness mechanisms (insertion length, age, depth) and to realistic convergent signals (subset prevalence, multiple motifs, shared junctions), so that sentinels like C2 and B0 can be read mechanistically.
4. Use designs with power for HLA-restricted or heterogeneous signals: HLA-stratified analysis, paired-chain or V-gene-aware clustering, and larger cohorts.

## 6. Items I could not verify
- **Hashes:** I cannot compute sha256 values. I checked only that the records are consistent with each other.
- **Unopened artifacts:** the npz, `label_vector.json`, the TSV (seen only as echoed in JSON), the dev-try outputs, the rehearsal outputs, and the self-test bodies (lines 709-800).
- **Run evidence:**
  - the authenticity of the agent-saved console log;
  - that no untracked invocations occurred, beyond the file evidence;
  - which directory `00_inspect_rehearsal_npz.py` was run on.
- **Scale assumptions:** whether n_unique ≈ 25,000 (this affects the "≈160 rows" conversion), and the mean eligible length (inferred to be about 15 aa).
- **Unidentified columns:** which C2 column attains C2:max.
- **B0–C2 covariation:** the correlation between the B0 and C2 statistics under permutation.
- **Not re-reviewed:** Cycle 1 content beyond the P3 interval.

---
Coordinator provenance note (not part of the Reviewer's text):
- Saved verbatim from the D17 tcr-ma-reviewer handback, V3 Continuation 3. Agent id a38077ba1dce5eaf5; duration about 11.4 min; 46 tool uses.
- The Reviewer has read-only tools; this file was written by the Coordinator.
- Reviewed object: the Cycle 2 real-label results, the post-processing and the D16 report.
