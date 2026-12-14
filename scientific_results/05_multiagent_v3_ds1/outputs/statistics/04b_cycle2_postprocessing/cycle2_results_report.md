# Cycle 2 (H2') results report: frozen real-label run and pre-declared post-processing

## 1. Header
- **Author / delegation:** tcr-ma-statistics, Delegation D16 (report only). Written from the existing D15 artifacts. **D16 ran no computation on real labels.** The only thing D16 executed was a file-evidence script that records hashes and mtimes (Section 2.4).
- **Status:** the frozen real-label run was executed **once**, with B = 9999 and perm seed 20261212 (`cycle2_results.json` → `B`, `perm_seed`, `label_mode: "real"`). The pre-declared post-processing (`04b_postprocess.py`, sha256 `1e20fbad…5674`) was then applied unchanged.
- **Review status:** this report has **NOT yet been independently reviewed**.
- **Scope:** exploratory analysis of previously explored data (100 repertoires, 50/50, junction_aa only). The holdout was not accessed.
- **Binding rules:** R2-1 to R2-12 (`design_preregistration_cycle2.md`), as clarified by C-F1 to C-F9 (`14_reviewer_cycle2_prereg_review.md` §4) and Amendment C2-A §2(a)-(d) and §3. Where the amendment and the preregistration differ on wording, the amendment takes precedence.

**Preregistered conclusion, in one line.** P4 p = 0.2207 (MC 95% CI 0.2125-0.2289) > 0.05, so **no H2' association was detected**. The R2-3/C-F7 null wording applies, and the conditional rules R2-4, R2-7 to R2-11 are not interpreted (C-F8). Three secondary or sentinel quantities are nominal: C2 p = 0.0152, B0 p = 0.029 and ρ_Z lower-tail p = 0.0173. They indicate a label-aligned covariate-composition difference of unknown origin. They are not evidence for H2'.

---

## 2. Execution record

### 2.1 Command
Recorded in `prerun_provenance.json` → `real_label_command` and in line 1 of the console log:
```
"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/03_cycle2/c2_run.py --labels real --B 9999
```

### 2.2 Hash gate (Amendment C2-A §2(a))
- **Source:** `/workspace/work/statistics/04_cycle2_exec/prerun_provenance.json`, recorded 2026-11-28T16:56:55Z. `GATE: "PASSED"`, `critical_hashes_match: true`, `all_manifest_hashes_match: true`.
- **Manifest:** `freeze_manifest_cycle2.json`, sha256 `74a53b2c689a71762e7fa01ec42c549d20cfbd6f7d1017573681b07f50778188`, frozen 2026-11-28T12:09:43Z.
- **Critical items (observed = expected):**
  - `design_preregistration_cycle2.md`: `7d8a7b1d7168c7317d3ce2615b58eaf16ae0b3af6994f16a39b10c6b974a2a00`
  - `c2_run.py`: `5b27e15292bd0b9979005e0a19904f97a66aa8dce77e6469faaf5098a7ec1409`
  - `c2_core.py`: `53fcf49771ece5343dc19ffd9abc6f7a172f13a7d18dda33ff2cac64c3049e29`
- **Non-critical items, all matching:** `c2_simulate.py`, `c2_freeze.py`, `power_simulation_cycle2.json` (`dcfe854f…9b31`), `pilot_smoke.json` and the dress-rehearsal random output.
- **Pre-run records:**
  - amendment C2-A: sha256 `796747e8…90aa`, mtime 16:44:38Z;
  - D14 review: `a6d55d95…6b29`, mtime 16:43:59Z;
  - `04b_postprocess.py`: `1e20fbad831cb83d5a6df4d786c06898a20153f43056b4464aa84518fffc5674`.
- **Rehearsal test of the post-processing:** `status ok`, `self_tests_all_pass: true`, `label_mode: random`, and `postprocess_sha256_equals_tested_version: true`.
- **Before the run:** `real_results_dir_exists: false` and `real_results_file_exists: false`.
- **D16 re-check:** the current sha256 values of `c2_run.py` and `c2_core.py` still equal the manifest values, and the current `04b_postprocess.py` hash still equals the gate-recorded hash (`output_file_evidence.json` → `c2_run_sha256_equals_manifest`, `c2_core_sha256_equals_manifest`, `postprocessing_script_sha256_equals_gate_recorded`, all true).

### 2.3 Timeline (UTC)
Console timestamps are **local time (UTC+01:00)**. `ls --time-style=full-iso` shows `+0100`, and the console marks agree with the file mtimes to within 1 s. For example, console `[17:57:20]` matches the `label_vector.json` mtime of 16:57:20.466Z, and console `[17:57:34]` matches the `cycle2_results.json` mtime of 16:57:34.269Z.

| UTC | Event | Evidence |
|---|---|---|
| 16:43:59 | D14 pre-results review file final | provenance `pre_run_records.reviewer_D14.mtime_utc` |
| 16:44:38 | Amendment C2-A file final | provenance `pre_run_records.amendment_C2A.mtime_utc` |
| 16:54:01-16:54:15 | Dev try 1 of the post-processing on **random-label** rehearsal data. Pre-final script, sha `d1a0d312…4ff1` | `dev_tries/pp_try1.json` lines 3-5, 132-133; file mtime |
| 16:55:45 | `04b_postprocess.py` final version (sha `1e20fbad…5674`) | file mtime |
| 16:55:56-16:56:08 | Dev try 2 on **random-label** rehearsal data, using the final script | `pp_try2.json` lines 3-5, 164-165 |
| 16:56:30 | Formal rehearsal test output (`postprocess_rehearsal_random.json`, random labels, all self-tests pass) | provenance `rehearsal_test` |
| 16:56:55 | **Hash gate PASSED** | provenance `recorded_utc`, `GATE` |
| ≈16:57:08.5 | Real run starts. Inferred: `cycle2_results.json` mtime minus `total_s` 25.74 s | `timing.total_s` |
| 16:57:20 | Label-free setup done (11.9 s); `label_vector.json` written | console line 2; file mtime |
| 16:57:33 | Permutation loop done (10,000 label vectors, 13.3 s) | console line 3 |
| 16:57:34.27-16:57:34.59 | `candidates_top25…tsv`, `cycle2_results.json` and `permutation_statistics.npz` written | console line 4; file mtimes |
| 16:57:43 | Console log saved | file mtime |
| 16:57:49-16:58:02 | Post-processing applied unchanged to the real outputs | `postprocessing_real.json` → `started_utc`, `runtime_s` 12.50; file mtime |

### 2.4 Runtime, memory and output hashes
- **Real run** (`cycle2_results.json` → `timing`): label-free setup 11.93 s, permutation loop 13.26 s, total 25.74 s, max RSS 1736.0 MB.
- **Post-processing** (`postprocessing_real.json` → `runtime_s`, `maxrss_mb`): 12.50 s and 1735.9 MB. This includes a label-free rebuild of 12.05 s.
- **Output hashes:** recorded by D16 in `output_file_evidence.json`. The four primary hashes equal `postprocessing_real.json` → `input_sha256` (all `true`).

| File | sha256 | size (bytes) | mtime UTC |
|---|---|---|---|
| 04_cycle2_primary/cycle2_results.json | 311420c269d37d744779c76428204f4912a4cf727011dfafdf339edae99b3f76 | 7,408 | 16:57:34.268841 |
| 04_cycle2_primary/candidates_top25_per_representation.tsv | 321a7cc562f3d24999902b7cc15b4824e97fe82782378d12b8611daa6496ea98 | 14,769 | 16:57:34.267075 |
| 04_cycle2_primary/label_vector.json | 88fd82de22b330c88f6fcf37ecb7af091d27a06617de7a39bf630cee5f692f8e | 3,963 | 16:57:20.466054 |
| 04_cycle2_primary/permutation_statistics.npz | 8d28245eabf73f5e4549b850bc99c35bdc03006134e8d14bc88dda54a9c103b4 | 1,786,434 | 16:57:34.587880 |
| 04b_cycle2_postprocessing/postprocessing_real.json | b89c064412c894829ea8f51f0db7ed6324e33c116b10084b33a8a1900568e42f | 175,328 | 16:58:02.005330 |
| 04_cycle2_exec/real_run_console_log.txt | 11736bd348a431e42a0f745a342a82bcd96110d0a3086fe8abcd1ea2e1fa11e0 | 361 | 16:57:42.999662 |
| 04_cycle2_exec/dev_tries/pp_try1.json | 59158fb938fa27daa3269bc7ecc8057599f1c99c4b983902a9673acf85e9eec2 | 165,772 | 16:54:15.526063 |
| 04_cycle2_exec/dev_tries/pp_try2.json | b8d35ed7bcea8f2f18669e99c375d8a15cde4c1c8c10fe0c906b8e4d90510102 | 174,545 | 16:56:08.182851 |

### 2.5 Single-invocation evidence and dev-try label modes
**Evidence for exactly one completed real-label invocation** (file evidence, not proof):
1. At the gate (16:56:55Z), the real results directory and `cycle2_results.json` did not exist (`real_results_dir_exists: false`, `real_results_file_exists: false`).
2. `c2_run.py` lines 161-162 raise `SystemExit("refusing to overwrite existing real-label results…")` when `--labels real` finds an existing `cycle2_results.json`. No second completed real run could therefore have replaced the file.
3. All four primary outputs have mtimes between 25.5 s and 39.6 s after the gate, within a 14.1 s span (`primary_outputs_seconds_after_gate`, `primary_outputs_mtime_span_s`). This matches the single 25.7 s run logged in the console.
4. The console log records one invocation.

Caveat: the guard checks only for `cycle2_results.json`, so it cannot by itself exclude an earlier real invocation that was interrupted before writing that file. However, the window between the gate and this run's inferred start (about 13 s) leaves no room for one, and no such evidence exists.

**Dev tries were random-label only** (`output_file_evidence.json` → `dev_tries_all_random: true`):
- pp_try1 and pp_try2 both have `label_mode: "random"`, `label_vector_mode: "random"` and `in_dir: /workspace/work/statistics/03_cycle2/dress_rehearsal_random`.
- Both predate the gate (`dev_tries_predate_gate`).
- `postprocessing_real.json` has `label_mode: "real"`, `label_vector_mode: "real"` and `in_dir: /workspace/results/statistics/04_cycle2_primary`.

### 2.6 Deviations
- D15 reached its turn limit after the run and post-processing but before writing this report. D16 wrote the report from the existing artifacts, with no recomputation and no modification of existing files.
- D16 added one new file-evidence script and its output. They record hashes, mtimes and dev-try label fields only.
- No deviation from the frozen command, B, seed or the gate-recorded post-processing script was found.

---

## 3. Primary result (R2-1, R2-2)

### 3.1 P4: single-step minP over 8 components, B = 9999
- **P4 p = 0.2207**, MC 95% Clopper-Pearson CI **[0.21253, 0.22888]** (`cycle2_results.json` → `P4.p`, `P4.mc_ci95`). The CF9 recomputation matches (`vii_CF9_intervals.stored_intervals_verification.P4.match: true`).
- **MC-borderline: no.** The CI excludes 0.05 (`outcome_flags.P4_mc_borderline: false`; manual false).

Component results (`P4.component_obs`, `component_raw_p`, `component_adj_p_minP`; CF9 component intervals in `vii_CF9_intervals.components.P4.raw`):

| Component | Observed | Raw p | minP-adjusted p |
|---|---|---|---|
| exact3:max | 0.7384 | 0.6300 | 0.9968 |
| exact3:top25 | 10.086 | 0.3239 | 0.9158 |
| exact4:max | 0.7964 | 0.8429 | 1.0000 |
| exact4:top25 | 12.965 | 0.7498 | 0.9996 |
| red8_4:max | 0.8157 | 0.0899 | 0.4790 |
| red8_4:top25 | 8.812 | 0.5695 | 0.9929 |
| red8_5:max | 0.9103 | **0.0335** (CF9 CI 0.0300-0.0371) | **0.2207** |
| red8_5:top25 | 11.304 | 0.8178 | 0.9997 |

- The minimum raw component p is red8_5:max (0.0335). It is the unique minimum and determines P4 (P4 = its minP-adjusted p).
- That raw p is the selected minimum over 8 correlated components, and it is not a finding by itself (C-F8).

### 3.2 Cross-cycle Holm (R2-2; m = 4)
`cycle2_results.json` → `cross_cycle_holm`:

| Test | Raw p | Holm-adjusted |
|---|---|---|
| P1 (Cycle 1) | 0.333 | 0.4414 |
| P2 (Cycle 1) | 0.1375 | 0.4125 |
| P3 (Cycle 1) | 0.045 | 0.18 |
| P4 (Cycle 2) | 0.2207 | **0.4414** |

- The Cycle 1 inputs match the stored Cycle 1 intervals (`vii_CF9_intervals.cross_cycle_inputs.*.matches_stored_cycle1: true`).
- Cycle 1 P3 is MC-borderline (CI 0.0359-0.0545).
- Sensitivity of the Holm-adjusted P4 to MC error in P4 gives a range of 0.4251-0.4578 (`cross_cycle_holm_P4_at_P4_ci_endpoints`).
- No test survives. R2-2 is formally not applicable, because P4 > 0.05. The Holm values are reported for the cumulative record.

---

## 4. Secondary and sentinel results (outside the primary family; conditioning only)

These are **outside the primary family**, are **not multiplicity-adjusted among themselves** and are **used only to condition the interpretation** (prereg §3; R2-4 to R2-6; C-F5; C-F8). None is a finding on its own.

| Quantity | p | MC 95% CI | Notes |
|---|---|---|---|
| P4adj (P4 on Z-residualised features) | 0.9796 | [0.97663, 0.98228] | All 8 adjusted component p ≥ 0.9796 (`P4adj.component_adj_p_minP`) |
| C2 (flank/length sentinel; minP over 2 components) | **0.0152** | [0.01280, 0.01769] | C2:max obs 0.7716, raw p 0.0079, adj 0.0152. C2:meansq obs 0.04295, raw p 0.2831, adj 0.4279 |
| B0 (private fraction, upper tail of \|d\|) | **0.029** | [0.02571, 0.03238] | Class difference (pos − neg) = +0.00649 (`B0_private_fraction.class_diff_pos_minus_neg`). Field named `p_two_sided`; CF9 note says it is the upper tail of \|d\|, not a doubled p |

- Neither the C2 CI nor the B0 CI contains 0.05, so neither is MC-borderline.
- C2 is driven by its max component, not by the mean-square component. The artifacts do not identify which of the 129 C2 columns attains the max.

**ρ_Z, the label-covariate alignment descriptive** (Amendment §2(b); `postprocessing_real.json` → `vi_rho_Z`, lines 5722-5767):
- **Definition:** ρ_Z(y) = ‖(I−H_Z)w_y‖²/‖w_y‖², with Z = [1, private fraction, mean eligible length, 5 C2 PCs].
- **Observed ρ_Z = 0.83364.** The SVD projection check gives the identical value.
- **Lower-tail p = 0.0173**, CI [0.01474, 0.01995], over the same 10,000 Yall rows (seed 20261212, B = 9999).
- **Null distribution:** mean 0.92853, 2.5% quantile 0.84334, 97.5% quantile 0.98227, min 0.69772, max 0.99674. The analytic null expectation 1 − (rank−1)/99 = 0.92929 agrees with the null mean.
- **Reading:** the observed labels are more aligned with Z than about 98% of the permutations, and the observed value lies below the null 2.5% quantile.
- **Z** (`Z_shape`, `Z_rank`, `Z_singular_values`): shape 100 × 8, rank 8. Singular values 150.99, 23.95, 22.66, 21.61, 20.22, 19.86, 0.1434 and 0.00742; condition number 20,360.
  - The two small singular values are plausibly the unstandardised private-fraction and length columns being nearly collinear with the intercept. That is D16's inference and was not verified.
  - H_Z does not depend on column scaling at full rank, and the SVD-projection cross-check agrees exactly.
- **C2 variance captured:** the 5 retained PCs capture **0.1846** of the standardised C2 variance (129 columns). Per PC: 0.0449, 0.0402, 0.0366, 0.0320, 0.0309 (`C2_variance_fraction_top5_PCs`, `…per_PC_1to5`).
- **Prescribed use (Amendment §2(b)):** "it only conditions the P4adj reading under C-F5 … It is never evidence for or against H2'."

---

## 5. Rule-by-rule application (R2-1 to R2-12, as clarified by C-F1 to C-F9 and Amendment §2-3)
Source: `postprocessing_real.json` → `rule_application` (lines 5852-5964). D16 checked each entry by hand against the rule texts.

- **R2-1 (primary). Applies.**
  - P4 = 0.2207 > 0.05, so "H2' association detected" is **not** reported.
  - The CI [0.2125, 0.2289] excludes 0.05, so the result is not MC-borderline.
  - The R2-3/C-F7 wording applies instead.
- **R2-2 (cross-cycle). Not applicable** (P4 > 0.05). Holm-adjusted P4 = 0.4414 is reported for the record only.
- **R2-3 / C-F7 (null wording). Applies.** The amendment takes precedence over the prereg phrase "no evidence detected at the simulated sensitivity", and the phrases "power ≥ 0.8" and "bounds" are not used. The prescribed wording, with the exact Clopper-Pearson intervals from `viii_power_CP` (S02 [0.8843, 1.0], S04 [0.6928, 0.9624], S06 [0.6143, 0.9229]), as emitted in `rule_application.R2-3.wording`:
  > "No H2' association was detected. Under the simulation's assumptions (one motif carried by all 50 members of one class, implanted junctions forced to remain private and novel, base-null shortcut), estimated P4 power was: 1.00 (30/30; exact Clopper-Pearson 95% interval 0.88-1.00) for an exact 4-mer at 0.02% witness rate; 0.87 (26/30; exact Clopper-Pearson 95% interval 0.69-0.96) for a BLOSUM-degenerate motif at 0.02%; 0.80 (24/30; exact Clopper-Pearson 95% interval 0.61-0.92) for a background-degenerate motif at 0.05%. These signals are therefore less likely, not excluded. The result is uninformative about subset-prevalence (HLA-restricted-like) signals up to 1% witness rate, multi-motif heterogeneous signals, and signals carried partly by recurrent (shared) junctions."

  Additional context from `viii_power_CP`, not part of the prescribed wording:
  - At 0.008% witness, power was 0.70 (21/30; CP 0.506-0.853) for an exact motif (S01) and 0.30 (9/30; CP 0.147-0.494) for a BLOSUM-degenerate motif (S03).
  - Calibration (Amendment §3): N0 P4 rate 0.038 (76/2000; CP 0.0301-0.0473), "consistent with nominal or mildly conservative (0.038; about 1.8 effective SE below 0.05)". The computed deviation is 1.846 effective SE.
- **C-F6 (qualifying a P4 rejection). Not applicable.** P4 was not rejected.
- **R2-4 / C-F5 (covariate conditioning). No prescribed wording applies.**
  - Every C-F5 wording requires P4 ≤ 0.05 or P4adj ≤ 0.05. Here P4 = 0.2207 and P4adj = 0.9796.
  - The general C-F5 statement still governs how P4adj is read: "P4adj is an exact permutation test of the same global exchangeability null as P4. It is not an exact test of association beyond the covariates. When labels are correlated with the covariates (e.g. C2 or B0 nominal), P4adj is deflated and conservative."
  - The C-F8 rule for P4 > 0.05 with P4adj ≤ 0.05 does not apply either.
  - ρ_Z (lower-tail p 0.0173) documents the alignment that C-F5 warns about. See Section 9.3.
- **R2-5 (C2). Applies, because C2 p = 0.0152 ≤ 0.05.** Prescribed prereg wording (first bullet; the P4-positive sub-bullets do not apply):
  > "If C2 is positive, report a flank/length composition difference of unknown origin: technical, germline, HLA, disease, or a privateness composition shift. C2 responded to privateness shifts of ≥ 320 rows in simulation."

  Reported therefore as a **flank/length composition difference of unknown origin: technical, germline, HLA, disease, or a privateness composition shift**. Per C-F8 and `rule_application.R2-5`: "No secondary or descriptive p is a finding on its own; the random-label rehearsal produced three nominal descriptors."
- **R2-6 (B0). Applies, because B0 p = 0.029 is nominal.** Prescribed wording:
  > "A nominal B0 is 'consistent with, not confirmation of' the Cycle 1 post hoc observation, because the data are the same. It is never evidence for H2'."

  Reported therefore as **consistent with, not confirmation of, the Cycle 1 post hoc observation, because the data are the same; never evidence for H2'**.
- **R2-7 (joint reading with population structure). Not applicable.** The rule requires P4 positive, and C-F8 bars interpreting `symmetric_homophily` when P4 > 0.05. The symmetric-homophily criteria are also not met (H p = 0.9081).
- **R2-8 (direction). Not applicable.** The rule applies only if P4 is positive (prereg line 83; C-F8).
- **R2-9 (sparse vs dense; C-F1). Not classified.** C-F1: "If P4 > 0.05, no sparse/dense classification is made." (`i_R2_9.classification`). The descriptive inputs: no representation has dense p ≤ 0.05; no representation has N(|z|>3.29) above 1% of F; in red8_5, N(|z|>3.89) obs = 1 but fdr_hat = 1.0 > 0.5.
- **R2-10 (backgrounds). Not applicable.** The caveats belong to the conditional-flag group (C-F8). In red8_5 neither would have triggered: prevalence p = 0.6038 and length-residual p = 0.0764.
- **R2-11 (candidates). Applies in its null form:** "list expected to be dominated by false positives; not interpreted; no candidate claims (P4 > 0.05; R2-11/C-F8)". See Section 7.
- **R2-12 (scope). Applies:** "All results are exploratory. There is no claim of antigen specificity, mechanism or validation, and biology cannot be distinguished from construction."
- **C-F8. Applies:**
  > "If P4 > 0.05, none of these are interpreted (they are reported descriptively at most): symmetric_homophily, one_directional, dense_shift, generation_favoured_concentration, length_associated, best_component, localisation p values, and candidate lists. … No secondary or descriptive p is a finding on its own; the random-label rehearsal produced three nominal descriptors."
- **C-F9. Applies.** Intervals for every reported permutation p are in `vii_CF9_intervals`. None of the primary or secondary p values is MC-borderline. The only MC-borderline value in the record is Cycle 1 P3.

### 5.1 Why R2-4/C-F5, R2-7, R2-8, R2-9, R2-10 and R2-11 are not interpreted
- The preregistration conditions R2-7, R2-8, the "sparse" class of R2-9 and the interpretation in R2-11 on a positive P4. D14 F8 found that the flags are nevertheless computed unconditionally.
- Under random labels, those descriptors already produced three nominal hits.
- C-F8 therefore fixes, before observation, that none of them is interpreted when P4 > 0.05.
- The R2-4/C-F5 composite readings require P4 ≤ 0.05 or P4adj ≤ 0.05, and neither holds.
- Reading these descriptors now would be outcome-dependent flexibility.

### 5.2 Descriptive quantities that C-F8 says are NOT interpreted (reported for completeness only)
**Motif-space decomposition** (`cycle2_results.json` → `decomposition_motifspace_similarity`):
- PP = −0.010180, NN = −0.010286, PN = −0.009969.
- H (homophily) = −0.000264, H p (upper) = 0.9081.
- A (asymmetry) = +0.000106, **A p (two-sided) = 0.0044**. CF9 interval used: 0.0026-0.0064 (doubled one-sided interval, `vii_CF9_intervals.decomposition.A_p_two_sided`).
- **NOT INTERPRETED (C-F8 / R2-7 conditional on P4).** The A p is nominal, but it is one of many unadjusted descriptives and carries no rule.

**Localisation** (`cycle2_results.json` → `localisation`). **NOT INTERPRETED (C-F8).** No localisation p is ≤ 0.05.

| Representation | dense p | N(\|z\|>3.29) obs / null mean / p | N(\|z\|>3.89) obs / null mean / p | top-25 pos frac (p) | prevalence pct p | length residual p |
|---|---|---|---|---|---|---|
| exact3 | 0.6125 | 5 / 5.39 / 0.6286 | 0 / 0.40 / 1.0 | 0.56 (0.6905) | 0.1138 | 0.3624 |
| exact4 | 0.4811 | 45 / 43.48 / 0.431 | 1 / 2.87 / 0.9444 | 0.40 (0.4386) | 0.13 | 0.3478 |
| red8_4 | 0.9462 | 2 / 3.01 / 0.8031 | 1 / 0.23 / 0.2053 | 0.52 (1.0) | 0.3598 | 0.0684 |
| red8_5 | 0.8019 | 10 / 16.19 / 0.9618 | 1 / 1.14 / 0.6783 | 0.68 (0.1122) | 0.6038 | 0.0764 |

**Mechanical flags** (`outcome_flags`). **NOT INTERPRETED (C-F8).**
- `dense_shift = false`. Per C-F1 its only permitted wording is "nominal dense shift in ≥1 representation", and that did not occur.
- `best_component = "red8_5:max"` (unique minimum).
- `symmetric_homophily`, `one_directional`, `generation_favoured_concentration` and `length_associated` are all false.

---

## 6. Mechanical flags vs manual rules
Source: `postprocessing_real.json` → `mechanical_flag_vs_manual` (lines 5768-5851).

| Flag | Mechanical | Manual | Agree |
|---|---|---|---|
| P4_significant | false | false | yes |
| P4_mc_borderline | false | false | yes |
| P4_survives_cross_cycle_holm | false | false | yes |
| P4adj_significant | false | false | yes |
| C2_significant | true | true | yes |
| B0_nominal | true | true | yes |
| symmetric_homophily | false | false | yes |
| best_component | red8_5:max | leading = {red8_5:max} (unique minimum) | yes |
| dense_shift | false | R2-9 dense criteria not met; not classified (C-F1) | yes |
| one_directional | false | red8_5: false | yes |
| generation_favoured_concentration | false | red8_5: false | yes |
| length_associated | false | red8_5: false | yes |

- **Disagreements: none** (`disagreements: []`).
- The D14 flag defects had no consequence for this outcome, but they **remain code-level defects in the frozen `c2_run.py`**:
  - F1: `dense_shift` is not R2-9.
  - F2: `best_component` breaks ties by first index. There is no tie here.
  - F3: float32 exclusion of the observed row in the candidate maxT p.
  - F8: flags are computed regardless of P4.
- F3 is visible in the TSV and is corrected by C-F3 (Section 7).

---

## 7. Candidates (R2-11 / C-F8 status)
- **Status (prescribed):** "list expected to be dominated by false positives; not interpreted; no candidate claims (P4 > 0.05; R2-11/C-F8)" (`iv_v_candidates.status`). **No candidate claims are made.**
- **Compact summary** (`iv_v_candidates.summary_per_representation`; 25 candidates per representation, 100 in total):

| Representation | min p* (C-F3) | n p* ≤ 0.05 | min p_grid (Amendment §2(c)) | n p_grid ≤ 0.05 |
|---|---|---|---|---|
| exact3 | 0.63 | 0 | 0.9999 | 0 |
| exact4 | 0.8429 | 0 | 0.9457 | 0 |
| red8_4 | 0.0899 | 0 | 0.8446 | 0 |
| red8_5 | 0.0335 | 1 | 0.1317 | 0 |

- In red8_5, the one p* ≤ 0.05 is the rank-1 feature. Its p* equals the red8_5:max component raw p, and its p_grid is 0.1317.
- No candidate reaches p_grid ≤ 0.05, and no candidate reaches the Bonferroni cross-check p* ≤ 0.0125.
- Because P4 > 0.05, none of these values supports any call.

---

## 8. Validity of computation
1. **Hash gate:** PASSED before the run (Section 2.2). The frozen code is still unchanged at report time (D16 re-check).
2. **Single invocation and random-only dev tries:** see Section 2.5.
3. **Post-processing applied unchanged:**
   - `postprocessing_real.json.script_sha256` = gate-recorded `1e20fbad…5674` = current file hash.
   - The post-processing input hashes equal the current primary output hashes.
4. **Self-tests:** 33/33 pass (`self_tests_all_pass: true`). They cover the R2-9 logic, leading-representation ties, the R2-8 and R2-10 logic, the p* edge cases, Clopper-Pearson edge cases, Holm, C-F5, C-F8 and the R2-1, R2-2 and R2-6 rule paths.
5. **Input integrity** (`input_integrity.all_ok: true`):
   - the npz has B+1 rows;
   - npz P4 row 0 equals `component_obs` (max absolute difference 0.0);
   - the perm seed is 20261212 as expected;
   - the label modes are consistent.
6. **Reproduction checks** (`vi_rho_Z_checks.status: ok`):
   - rep IDs match `label_vector.json`;
   - `features_kept` and `c2_columns` (129) match;
   - the first Yall rows are equal and every Yall row is balanced;
   - B0 is reproduced for all rows (max absolute difference 0.0);
   - the Z PCs are reproduced (max absolute difference 0.0).
7. **MC intervals:** the stored CIs for P4, P4adj, C2 and B0 equal the recomputed CIs (`vii_CF9_intervals.stored_intervals_verification`, all match). The Cycle 1 inputs match the stored Cycle 1 intervals.
8. **Internal arithmetic** checked by D16 by hand:
   - Holm adjustments: 4 × 0.045 = 0.18; 3 × 0.1375 = 0.4125; 2 × 0.2207 = 0.4414; P1 is carried up to 0.4414.
   - P4 equals the red8_5:max minP-adjusted p.
   - A = PP − NN and H = (PP + NN)/2 − PN reproduce the stored values.
9. **Label-free context** (`label_free`):
   - r_align (Spearman, motif-space vs incidence-2 log O/E) = −0.0194;
   - incidence-2 pairs: 114,555;
   - eligible private junctions per repertoire: median 19,492 (range 18,246-20,287);
   - features kept: exact3 7,002, exact4 59,598, red8_4 3,900, red8_5 21,417.
10. **Determinism:** multithreaded BLAS may not be bitwise reproducible (Amendment §2(d)). D16 did not rerun anything, and a rerun could differ in the last float digits.

---

## 9. Validity of interpretation

### 9.1 What the P4 null supports, and its scope (C-F7)
- **It supports:** no H2' association was detected in the preregistered statistic. Homogeneous whole-class central-k-mer signals of the simulated kind are "less likely, not excluded".
- **The simulated power that gives the null meaning rests on optimistic assumptions:**
  - one motif;
  - carried by all 50 members of one class;
  - implants forced to stay private and novel;
  - the base-null shortcut, checked against exact nulls in only 3 replicates (Amendment §3);
  - n = 30 replicates per scenario, with wide CP intervals.
- At a lower witness rate (0.008%), power was 0.30-0.70. The null says even less there.
- **The null is uninformative about:**
  - subset-prevalence (HLA-restricted-like) signals up to 1% witness;
  - multi-motif heterogeneous signals;
  - signals in shared or recurrent junctions (P4 uses private junctions only);
  - anything that depends on abundance, V/J, HLA or alpha chain, none of which are available.
- **It does not support** "no disease-associated sequence structure exists".

### 9.2 C2, B0 and ρ_Z: what they mean and what they do not mean
**What they mean.** Three label-dependent quantities outside the primary family are nominal: C2 p = 0.0152, B0 p = 0.029 and ρ_Z lower-tail p = 0.0173. Together they indicate that the repertoire labels are associated with **covariate composition**:
- flank/length composition (C2), driven by its max component;
- private fraction (B0; positive class higher by 0.0065);
- the combined Z covariate space (ρ_Z).

**These are not three independent confirmations:**
- Z contains the private fraction (the B0 variable) and 5 C2 PCs, so ρ_Z is partly a summary of B0 and C2.
- B0 reproduces a Cycle 1 post hoc observation on the same data.
- None of the three is multiplicity-adjusted.
- The random-label rehearsal produced three nominal descriptors, and the simulated N0 sentinel rates were C2 0.058 (CP 0.048-0.069) and B0 0.0555 (CP 0.046-0.066), both nominal-or-slightly-above within simulation uncertainty.

**What they do not mean.**
- They are **not evidence for H2'** (R2-6; Amendment §2(b)).
- They are **not a disease mechanism**.
- R2-5 lists the possible origins: technical (sequencing or processing batch), germline or V/J-linked flank composition, HLA, disease, or a privateness-composition shift. The data contain no covariates that could separate these.

**Not interpreted.** The nominal motif-space asymmetry A (p = 0.0044) falls under C-F8. It is not interpreted and is not added to this composition reading.

### 9.3 Why P4adj p ≈ 0.98 is uninformative here (C-F5)
- P4adj tests the same global exchangeability null as P4. It is not a test of association beyond the covariates.
- When labels align with Z, the residualised label contrast (I−H_Z)w_y is shorter than typical permuted contrasts, so P4adj is deflated and conservative. Simulation S17 gave exact P4adj p = 1.0.
- The observed ρ_Z (0.834, below the null 2.5% quantile 0.843; lower-tail p 0.0173) documents exactly this alignment. P4adj p = 0.9796 (CI 0.9766-0.9823) is qualitatively what deflation predicts, given a null P4.
- D16 did not quantify how much of P4adj's position is due to deflation.
- **Conclusions:**
  - P4adj ≈ 0.98 carries no information for or against central-region structure beyond the covariates. It is not evidence that the covariates "explain" anything.
  - The retained 5 PCs capture only 18.5% of the standardised C2 variance, so P4adj would not adjust for most C2 structure in any case.

---

## 10. Limitations
1. **Exploratory status:** previously explored data (Cycle 1 used the same 100 repertoires, and B0 originated as a Cycle 1 post hoc observation). There is no independent validation, and the holdout was excluded and not accessed. Nothing here is confirmatory (R2-12).
2. **Simulation optimism:** see Section 9.1 and C-F7. In addition, P4adj's ability to retain a central signal that co-occurs with a covariate shift was never simulated (D14 F5).
3. **Exchangeability scope:**
   - All p values test a global label-exchangeability null.
   - The private-junction universe is a transductive, label-free function of the cohort. "Private" is relative to this cohort, and class-dependent sharing alters the class-specific private sets (D14 F6).
   - The repertoire is the statistical unit, and labels are repertoire-level. No sequence-level inference is made.
4. **No antigen-specificity or mechanism claim.** junction_aa only. There is no abundance information, so no clonal-expansion inference is possible. There are no V/J, HLA, alpha-chain or batch covariates, so confounding cannot be addressed.
5. **Determinism:** BLAS is not bitwise deterministic. Last-digit differences on rerun are possible and would not affect interpretation (Amendment §2(d)).
6. **Code-level defects remain** in the frozen `c2_run.py` (D14 F1, F2, F3, F8). They were handled by manual rules and post-processing, with no consequence for this outcome.
7. **Process:**
   - This report was written by a delegation (D16) that did not run the analysis. D16 verified file hashes, mtimes and internal arithmetic, but did not recompute any statistic.
   - The post-processing script was tested on one random-label rehearsal only.
   - The report is **not yet independently reviewed**.

### Minor artifact inconsistencies (no consequence)
- **exact3 rank-3 candidate (ATL):** the TSV maxT p is 0.8126, while the tolerance-1e-6 recomputation gives 0.8127 (`n_p_star_mismatch_recomputed: 1`, `p_star_matches_recomputed: false`, lines 382-389).
  - The difference is 1/(B+1), consistent with the float32 rounding issue (D14 F3) at a non-top feature, where C-F3 does not apply. It is far from any threshold.
- **exact4 and red8_5 rank-1 candidates:** the TSV maxT p is 0.8428 and 0.0334, while p* is 0.8429 and 0.0335 (`n_tsv_p_differs_from_p_star: 1` each). These are the expected C-F3 corrections.
- **B0 field name:** `B0_private_fraction.p_two_sided` is the upper-tail p of |d|, not a doubled p (CF9 note, line 4441). This is a terminology issue only.

---

## Artifact paths
- `/workspace/results/statistics/04_cycle2_primary/cycle2_results.json`
- `/workspace/results/statistics/04_cycle2_primary/candidates_top25_per_representation.tsv`
- `/workspace/results/statistics/04_cycle2_primary/label_vector.json`
- `/workspace/results/statistics/04_cycle2_primary/permutation_statistics.npz`
- `/workspace/results/statistics/04b_cycle2_postprocessing/postprocessing_real.json`
- `/workspace/work/statistics/04_cycle2_exec/prerun_provenance.json`
- `/workspace/work/statistics/04_cycle2_exec/real_run_console_log.txt`
- `/workspace/work/statistics/04_cycle2_exec/04d_output_file_evidence.py` (D16)
- `/workspace/work/statistics/04_cycle2_exec/output_file_evidence.json` (D16)
