# Cycle 3 results report: primary test P5 (H6), single real-label execution

Author: tcr-ma-statistics, V3 Continuation 4, Delegation D22 (Cycle 3 execution and results; final cycle, hard stop). Date 2026-11-29.

**Status (C3-2, R3-9).** Adaptive exploration chosen after Cycles 1-2 on the same previously explored data; not confirmatory; no independent validation. Exploratory; same previously explored data; no independent validation. There is no claim of antigen specificity, mechanism or biological origin.

Sources:
- **Results.** Every number below comes from the frozen outputs of c3_run.py: /workspace/results/statistics/06_cycle3_primary/cycle3_results.json and label_vector.json.
- **Other numbers.** Exceptions are the P1-P4 values hard-coded in c3_run.py, the P3 interval required by C3-2, and the D22 provenance files.
- **No re-analysis.** No real-label computation was done beyond the single frozen run.
- **Label coding.** label_1 means `label_positive` = "true", and label_0 means "false" (c3_core.load_labels_real). The biological meaning of the label is unknown.

---

## 0. Headline (rule-prescribed)

| Quantity | Value |
|---|---|
| P5 (single-step minP over g_ind1, g_tail, l5_tail; B = 9999; perm seed 20261399) | **0.1499** |
| MC 95% CI (Clopper-Pearson, k = 1498 of 9999) | [0.1429, 0.1570] |
| MC-borderline (does the CI contain 0.05?) | **No** |
| Cross-cycle Holm-adjusted P5 (m = 5) | 0.55 |
| P5adj (secondary, conditioning only) | 0.1959 (not a finding) |
| Candidates file | Not produced, because P5 > 0.05 (§10) |

**R3-3 reading:** "No H6 association was detected." The full verbatim scope is in §5.3.
- R3-4 to R3-7 are **not interpreted** (R3-8, C3-5).
- No Cycle 4 is opened (C3-7).

---

## 1. Provenance (a)

### 1.1 Pre-run gate
Script: /workspace/work/statistics/06_cycle3_exec/06a_prerun_provenance.py. Output: /workspace/work/statistics/06_cycle3_exec/prerun_provenance.json, recorded 2026-11-28T23:13:44.94Z.

| Gate condition | Result |
|---|---|
| SHA-256 of every file in freeze_manifest_cycle3.json matches | **23/23 match** |
| The 3 files checked by c3_run.py (c3_run.py, c3_core.py, label_free_scores.npz) are in the manifest and match | true |
| amendment_C3A_pre_observation_clarifications.md exists and is hashed | sha256 `857f43932f0355a1249bbbfa82cad83eb8e8e5f495fb6935b2bbc7602e67160c` |
| /workspace/results/statistics/06_cycle3_primary/ absent | true |
| Additional check: label_free_scores.npz matches its .sha256 sidecar | true |
| Additional check: sha prefixes cited in amendment C3-A match the manifest | true |
| **GATE** | **PASSED** |

Other gate details:
- Manifest sha256: `412cee2d5d014ec60fd0ec389e498a6d11741be2f421a43f44b77d1bb6144a9d`.
- Informational data hashes, not gated: metadata.csv.gz and an aggregate over the 100 repertoire files. These are recorded in prerun_provenance.json; file bytes were hashed only, and no label was parsed.

### 1.2 Single invocation
- **Command.** It was run exactly once, in the foreground, about 7 s after the gate:
  `"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/05_cycle3/c3_run.py --labels real --B 9999`
- **Exit status: 0.** The tool reported normal completion with no abort or error message. The script's final log lines, which follow the JSON writes, were printed. All integrity checks passed (§1.3).
- **Timing:**
  - console stamp [00:13:51] local time (CET, UTC+1), i.e. 23:13:51Z;
  - output files mtime 23:13:51.92Z;
  - internal runtime reported by c3_run.py: 0.371 s. This runs from after argument parsing to before the final write, so it excludes interpreter start-up.
- **Console log.** Transcribed verbatim to /workspace/work/statistics/06_cycle3_exec/real_run_console_log.txt.

### 1.3 Output hashes and integrity
Script: 06b_output_hashes.py. Output: /workspace/work/statistics/06_cycle3_exec/output_hashes.json, recorded 2026-11-28T23:14:23.04Z. `all_integrity_checks_pass` = true.

| File | sha256 |
|---|---|
| /workspace/results/statistics/06_cycle3_primary/cycle3_results.json | `84edfe17ddde5f5b0f602918d3bf1cf3992a76ee76cac89313f7ba3d9336242e` |
| /workspace/results/statistics/06_cycle3_primary/label_vector.json | `8b494da3ebaf3be082ad80a760814e48240c84154560486bf7689757eaff6e96` |
| c3_run.py, after the run (unchanged) | `8595388aa4b921735084cab8791337fdca5747c974b67005381fbf86440df35a` |
| c3_core.py, after the run (unchanged) | `dffc0599ad487187f283330895a653367c59aed0584d737d56471c13c9d123a2` |
| label_free_scores.npz, after the run (unchanged) | `1d9080db7a99dcfca85ce5c1c3ed73e9d2b0a8eeacff1cdde920ea318e71e2a1` |

The output directory contains exactly these 2 files. The checks confirmed:
- `labels` = "real";
- B = 9999 and permseed = 20261399;
- `verification.manifest_checked` = true, with hashes equal to the frozen ones;
- the label vector is n = 100 with 50 label_1;
- the components are in frozen order;
- candidate-file absence is consistent with P5 > 0.05.

---

## 2. P5 (b)
- **P5 = 0.1499.** This is the omnibus single-step minP p with the observed vector included: (1498 + 1) / (9999 + 1).
- **MC 95% CI = [0.14287, 0.15696]**, Clopper-Pearson on k = 1498 of B = 9999.
- **MC-borderline: no.** The CI excludes 0.05, so the null outcome is not Monte-Carlo-uncertain.
- **Leading component** (minimal raw p): g_tail.

## 3. Components (c)
SD is the real-data SD across all 100 repertoires. Adjusted p is the single-step minP-adjusted p. higher_in gives the direction, per R3-1.

| Component | d = mean(label_1) − mean(label_0) | d / SD | raw p | minP-adjusted p | higher_in |
|---|---|---|---|---|---|
| g_ind1 | −4.46e-05 | −0.031 | 0.8796 | 0.9980 | label_0 |
| g_tail | +1.031e-04 | +0.390 | 0.0535 | 0.1499 | label_1 |
| l5_tail | −2.355e-04 | −0.273 | 0.1707 | 0.4232 | label_0 |

Because P5 > 0.05, these component p values are not findings (R3-8). R3-4 does not apply.

## 4. Cross-cycle Holm over P1-P5 (d)
The Holm adjustment uses point p values (C3-2). m = 5.

| Test | raw p | MC 95% CI (where cited) | Holm step (rank, multiplier) | multiplier × p | Holm-adjusted p |
|---|---|---|---|---|---|
| P3 | 0.045 | **[0.032, 0.059]** (A1-corrected) | 1, ×5 | 0.225 | 0.225 |
| P2 | 0.1375 | – | 2, ×4 | 0.550 | 0.55 |
| P5 | 0.1499 | [0.1429, 0.1570] | 3, ×3 | 0.4497 | 0.55 |
| P4 | 0.2207 | – | 4, ×2 | 0.4414 | 0.55 |
| P1 | 0.333 | – | 5, ×1 | 0.333 | 0.55 |

- These values match `cross_cycle_holm` in cycle3_results.json, and the arithmetic was checked by hand.
- **None of the five primary tests (P1-P5, Cycles 1-3) has a Holm-adjusted p ≤ 0.05.** Within Cycle 3, P5 itself is > 0.05.

## 5. Primary rule readings (e)

### 5.1 R3-1
- The positive reading does **not** apply, because P5 = 0.1499 > 0.05.
- MC-borderline: **no**.
- Direction per component (`higher_in`): g_ind1 label_0, g_tail label_1, l5_tail label_0. These directions are reported, not interpreted (R3-8).

### 5.2 R3-2
**Does not apply**, because it requires P5 ≤ 0.05. For the record, the cross-cycle Holm-adjusted P5 is 0.55.

### 5.3 R3-3 (applies; quoted verbatim from design_preregistration_cycle3.md §9, per C3-4)
> **R3-3 Null.** If P5 > 0.05: "No H6 association was detected." The assumptions behind the following figures are:
>   - members novel and private, replacing random rows;
>   - 60 replicates;
>   - B = 999 per replicate.
>
>   Under those assumptions, estimated P5 power was 1.00 (60/60; lower 95% bound 0.94) for:
>   - one private cluster per carrier in all 50 members of one class at ≥ 0.04% witness;
>   - the same in 25 members at ≥ 0.1%;
>   - the same in 10 members at ≥ 0.4%;
>   - many small (2-5 member) clusters in ≥ 25 members at ≥ 0.1%;
>   - a per-carrier local 5-mer in all 50 members at ≥ 0.1%.
>
>   It was also 0.95 (57/60; lower bound 0.86) for 10 HLA-like groups of 5 carriers at 0.1%, and 0.83 (50/60; lower bound 0.72) for 5 groups of 10 at 0.1%.
>   - These shapes are "less likely at the simulated parameters", not excluded.
>   - The null is uninformative about:
>     - signals at 0.02% witness (power 0.02-0.52);
>     - 10-carrier subsets below 0.4%;
>     - homogeneous class-wide motifs below 1% (P4's domain);
>     - single or mutually dissimilar clonotypes;
>     - V/J-, abundance-, alpha- or HLA-dependent signals.
>   - It is not evidence of "no disease-associated structure". The words "bounds" and "power ≥ 0.8" are not used.

**Reading.** No H6 association was detected. The power figures above carry the simulation-scope qualifications in §8 (C3-6).

---

## 6. R3-4 to R3-7, candidates, and descriptive quantities (f)

### 6.1 Rule status
- **Not interpreted.** P5 = 0.1499 > 0.05, so R3-4 (component pattern), R3-6 (diagnostics) and R3-7 (sentinel joint reading) are **not interpreted** (R3-8, C3-5). R3-5 is handled in §7.
- **R3-7 / C3-4 (stands for a null P5).** A null P5 says nothing about C2 or B0.
  - The CC1 power at m = 160 is **not** used to argue that the B0 shift is not a near-variant privatization.
  - The B0 magnitude is imprecise (about 20-300 rows, D17 §C), and only one privatization mechanism was simulated.
- **Candidates policy (§10).** No candidate list was produced: candidates_hypotheses_only.json is absent from the output directory. None is interpreted.
- **Helper flags in cycle3_results.json, all false:**
  - R3_1_P5_le_0.05;
  - R3_4_increase_pattern_g_tail;
  - R3_4_increase_pattern_l5_tail;
  - R3_4_g_ind1_only;
  - R3_5_P5adj_le_0.05.

### 6.2 Descriptive by-class quantities: uninterpreted numbers only (no inferential weight; never a finding; R3-8)
Each p is a single-quantity two-sided permutation p on the same 9999 permutations. There is no multiplicity control.

| Quantity | mean label_1 | mean label_0 | d (1 − 0) | descriptive p |
|---|---|---|---|---|
| private_frac | 0.790754 | 0.784266 | +0.006488 | 0.0278 |
| mean_len | 14.87759 | 14.87815 | −0.00056 | 0.803 |
| c2_pc1 | 0.2583 | −0.2583 | +0.5167 | 0.2934 |
| c2_pc2 | 0.1989 | −0.1989 | +0.3977 | 0.3974 |
| c2_pc3 | −0.6043 | 0.6043 | −1.2086 | 0.0058 |
| c2_pc4 | 0.1118 | −0.1118 | +0.2235 | 0.5898 |
| c2_pc5 | 0.0298 | −0.0298 | +0.0597 | 0.882 |
| strong_partners | 1.12 | 0.88 | +0.24 | 0.2611 |
| frac_linked_in_ge3 | 0.296457 | 0.296330 | +0.000127 | 0.9792 |
| frac_pairs_flank_position | 0.014499 | 0.013950 | +0.000549 | 0.5762 |
| frac_pairs_snv_reachable | 0.521981 | 0.521876 | +0.000105 | 0.9712 |
| frac_star_among_ge3 | 0.618026 | 0.622430 | −0.004404 | 0.6838 |
| g_ind1_private | 0.0012174 | 0.0011037 | +0.0001137 | 0.6652 |
| g_ind1_shared | 0.0088376 | 0.0092056 | −0.0003680 | 0.6181 |
| g_ind1_len_lt11 | 0.0096727 | 0.0116751 | −0.0020024 | 0.6729 |
| g_ind1_len_ge11 | 0.0027744 | 0.0028069 | −0.0000326 | 0.9141 |
| g_tail_private | 0.0013621 | 0.0012243 | +0.0001378 | 0.0346 |
| g_tail_shared | 0.0007125 | 0.0007435 | −0.0000310 | 0.738 |
| g_tail_len_lt11 | 0.0007120 | 0.0025766 | −0.0018646 | 0.0169 |
| g_tail_len_ge11 | 0.0012291 | 0.0011133 | +0.0001158 | 0.0297 |
| n_components_ge3 | 83.44 | 83.40 | +0.04 | 0.9908 |
| n_within_pairs | 608.94 | 610.08 | −1.14 | 0.848 |

### 6.3 Distribution shape: uninterpreted numbers only (R3-8)

| Component | higher class | median label_1 | median label_0 | SD label_1 | SD label_0 | skew label_1 | skew label_0 | label_1 in top-10 | label_1 in bottom-10 | share of mean difference from top-10 of higher class |
|---|---|---|---|---|---|---|---|---|---|---|
| g_ind1 | label_0 | 0.0027224 | 0.0025768 | 0.0013357 | 0.0015637 | −0.132 | 0.032 | 4 | 4 | 9.95 |
| g_tail | label_1 | 0.0012124 | 0.0011343 | 0.0002601 | 0.0002609 | −0.175 | −0.306 | 7 | 3 | 0.874 |
| l5_tail | label_0 | 0.0008201 | 0.0011416 | 0.0007855 | 0.0009267 | 2.311 | 2.278 | 3 | 7 | 1.378 |

---

## 7. P5adj (g)
- **P5adj = 0.1959**, with MC 95% CI [0.1881, 0.2037].
- Covariate-conditioned component adjusted p: g_ind1 0.9992, g_tail 0.1959, l5_tail 0.4354.
- Covariates (8):
  - private_frac;
  - mean_len;
  - c2_pc1 to c2_pc5;
  - strong_partners.

**R3-5 status.** P5 > 0.05 and P5adj > 0.05, so none of the three R3-5 branches applies:
- "P5 ≤ 0.05 and P5adj > 0.05": not met;
- "P5adj ≤ 0.05": not met;
- "P5 > 0.05 and P5adj ≤ 0.05": not met.

P5adj is reported as a number only. Per R3-8 and C3-5 it is not a finding. P5adj conditions the reading only, and by simulation it cannot exclude CC1 or CC2.

---

## 8. Simulation scope (h; C3-6)
The power figures quoted in §5.3 hold only under these assumptions:
1. **Implants.** Implants are novel and private, and they replace randomly chosen existing rows; every repertoire keeps 25,000 rows.
2. **Precision.** Each estimate uses 60 replicates per scenario with B = 999 permutations per replicate. That gives about ±2/60 MC noise near p = 0.05, and the CP limits quoted are exact for 60 replicates.
3. **SM4 cluster-count deviation.** SM4 uses clusters of 2-5 members, and their number grows with witness rate. The count exceeds 10 at w ≥ 50, which departs from Biology's c = 3-10.
4. **Not simulated:**
   - SM3 with about 25% existing intermediate-incidence members;
   - CC3 (length shift);
   - the responses of the R3-6 diagnostics.
5. **P5adj simulation approximations.** Private fraction and mean length were recomputed per replicate. The C2 PCs and the strong-partner count were held at their base values.
6. **Grid interpolation (verified against power_simulation_cycle3.json scenario_specs).** The "≥" ranges in R3-3 are supported by simulated grid points only. Intermediate witness rates were not simulated:
   - SM1 at 50 carriers: w = 10, 25, 250 (no w = 100);
   - SM1 at 25 carriers: w = 25, 250 (no w = 100);
   - SM2 at 50 carriers: w = 25, 250 (no w = 100);
   - SM4 at 50 carriers: w = 25, 250 (no w = 100).

   Power at the intermediate rates rests on assumed monotonicity in witness rate.
7. **Non-specificity.** The simulated responses to CC1 (near-variant privatization) and CC2 (error-like stars) show that P5 is non-specific. This is the reason a positive P5 would have been "origin undetermined". For a null P5 it carries no implication about B0 or C2 (C3-4).

## 9. Adaptive status and scope (i)
- **C3-2.** Adaptive exploration chosen after Cycles 1-2 on the same previously explored data; not confirmatory; no independent validation.
- **R3-9.** Exploratory; same previously explored data; no independent validation.
  - No claim is made of antigen specificity, mechanism or biological origin.
  - Biology cannot be distinguished from technical errors or construction.
- **C3-7.** Cycle 3 was the final cycle, and no Cycle 4 is opened. Follow-up ideas appear in §12 as future work only.

---

## 10. Validation checks performed (no real-label recomputation)
1. **Gate and integrity.**
   - The gate passed before the run (§1.1).
   - After the run, the frozen inputs are byte-identical to the manifest (§1.3).
   - The output directory holds only the expected files, and the internal verification block in cycle3_results.json reports `manifest_checked` = true.
2. **Holm arithmetic.** Recomputed by hand from the five point p values (§4). It matches the stored values.
3. **MC CI.** k = round(0.1499 × 10000) − 1 = 1498. As a sanity check, the normal approximation gives [0.1428, 0.1568], consistent with the stored Clopper-Pearson interval [0.1429, 0.1570].
4. **d/SD consistency.** The implied SDs (d divided by d/SD) are:
   - g_ind1 0.001447 (prereg 0.00145);
   - g_tail 0.000264 (prereg 0.00026);
   - l5_tail 0.000863 (prereg 0.00086).

   So the frozen score vector used is the one described in the prereg.
5. **Console against JSON.** Every number in the console log equals the corresponding JSON field.

## 11. Deviations, unverified items and limitations (j)

### 11.1 Deviations from the frozen protocol
**None.** The command, B, seed, component set and output directory were exactly as frozen, and the real-label command was invoked once.

Procedural notes, which do not change the analysis:
1. **Blocked first gate attempt.** The first attempt to launch the gate script, with a trailing `echo $?`, was blocked by the permission system before execution. Evidence: the second launch created prerun_provenance.json, and that script refuses to overwrite an existing file. The gate therefore ran once.
2. **Exit status source.** For the same reason, the exit status of c3_run.py was taken from the tool's normal-completion report, not from a printed `$?`. Normal completion is corroborated by the final log lines and the complete outputs.
3. **Console log transcription.** The log was transcribed with the Write tool from the captured tool output, not piped with tee.
4. **Extra gate conditions.** The gate included two conservative conditions beyond those requested (the npz sidecar and the amendment's cited prefixes), plus informational data hashes. Both extra conditions passed.
5. **Time zones.** Console timestamps are local time (CET, UTC+1). JSON timestamps are UTC.

### 11.2 Unverified items
1. **P5 not recomputed.** P5 and the component values were not independently recomputed from label_vector.json and the frozen scores, because D22 prohibits any additional real-label analysis. They rest on the frozen code.
2. **No independent code review.** The Coordinator's check of the inference logic (amendment §1) is explicitly not an independent review. The post-results Reviewer has not yet examined design, code and results together (amendment §2).
3. **Score construction.** The correctness of the label-free score construction rests on the D21 validations (exact hashing checks; incremental against full recomputation, max |diff| 2.2e-14). These were not repeated here.
4. **Interpolated power.** Power at the unsimulated intermediate witness rates (§8 item 6) is assumed, not measured.

### 11.3 Limitations (from prereg §11, restated)
1. **Non-specificity.** The score responds strongly to error-like substitution stars and to near-variant privatization. These cannot be separated from convergent structure without nucleotide sequence, UMIs or batch metadata.
2. **Pooled LOO reference.** The leave-one-out reference pools both classes, so class composition differences can leak into the centring. It uses a Poisson approximation.
3. **Simulation simplifications.** See §8.
4. **Scope of the null.** The null concerns only these three label-free summaries of within-repertoire Hamming-1 and 5-mer link structure. It does not cover other representations, and it is not evidence of "no disease-associated structure".
5. **Data limits.** Duplicate rows (about 14 per repertoire) are collapsed. There is no abundance, V/J, HLA or alpha-chain information, and the label meaning is unknown.
6. **Adaptivity.** H6 was selected after seeing Cycle 1-2 results on the same data. Even a positive result would have been hypothesis-generating only.

---

## 12. Additional remarks: post hoc, no inferential weight
These remarks are not rule-prescribed readings. None is a finding.

1. **P5 equals g_tail's adjusted p.** With single-step minP, the omnibus p equals the minP-adjusted p of the leading component, here g_tail (0.1499). This is by construction.
2. **Holm monotonicity.** P5's own Holm product is 3 × 0.1499 = 0.4497. The reported 0.55 arises from step-down monotonicity: it inherits P2's 4 × 0.1375.
3. **Label-mapping consistency.** The descriptive private_frac class difference here is +0.006488 (label_1 higher). The Cycle 2 B0 class difference was +0.00649 (cycle2_results_report.md, B0 row). Same sign and magnitude means the Cycle 3 label loading uses the same label mapping as Cycle 2. It is the same quantity on the same data, so it adds no evidence about B0 and implies nothing about its origin (C3-4).
4. **Nominal descriptive p values.** 5 of the 22 descriptive single-quantity p values are ≤ 0.05, uncorrected: private_frac, c2_pc3, g_tail_private, g_tail_len_lt11 and g_tail_len_ge11.
   - private_frac and the C2 PCs re-express the label-aligned composition differences already flagged in Cycle 2 (B0, C2) on the same data.
   - The g_tail strata are sub-decompositions of g_tail, so they are not independent of it.
   - The random-label rehearsal also produced a nominal descriptor (c2_pc4, 0.0198).
   - Per R3-8 none is a finding, and none is interpreted.

## 13. Recommended next step
- **Within the current experiment:** the post-results Reviewer delegation (amendment §2) should examine design, code and results together. Any design-level defect found there is a post-observation finding; it may change the interpretation, but no frozen analysis is re-tuned.
- **Future work only (C3-7; not to be run in this experiment):**
  - an independent cohort with untouched labels, for any of the Cycle 1-3 hypotheses;
  - nucleotide sequences or UMIs, to separate substitution errors from convergent recombination;
  - V/J, HLA and abundance data, to test the domains on which this null is uninformative (§5.3).

## Artifact paths
- Frozen outputs (written by c3_run.py):
  - /workspace/results/statistics/06_cycle3_primary/cycle3_results.json
  - /workspace/results/statistics/06_cycle3_primary/label_vector.json
- Provenance:
  - /workspace/work/statistics/06_cycle3_exec/06a_prerun_provenance.py
  - /workspace/work/statistics/06_cycle3_exec/prerun_provenance.json
  - /workspace/work/statistics/06_cycle3_exec/06b_output_hashes.py
  - /workspace/work/statistics/06_cycle3_exec/output_hashes.json
  - /workspace/work/statistics/06_cycle3_exec/real_run_console_log.txt
- This report: /workspace/results/statistics/06b_cycle3_report/cycle3_results_report.md
