COMPUTATION: VALID WITH MINOR ISSUES ; INTERPRETATION: ACCEPTED WITH CORRECTIONS ; D18: ACCEPTED (D17 REQUIRED and OPTIONAL items correctly implemented; no new errors found) ; D19: ACCEPTED WITH MINOR OPTIONAL CORRECTIONS

# D23: independent review of Cycle 3 (H6 / P5): design (post-observation), implementation, results, plus D18/D19 re-review

## 1. Files and line ranges inspected
All access was read-only. I recomputed nothing; the only checks are hand arithmetic on reported values. No repertoire data, holdout or historical run was opened.
- **Protocol:** /workspace/protocols/multiagent_pilot_v3.md, lines 1-346.
- **Design (D21):**
  - /workspace/results/statistics/05_cycle3_design/design_preregistration_cycle3.md, lines 1-316;
  - freeze_manifest_cycle3.json (all);
  - label_free_scores_summary.json (all);
  - feasibility.json, lines 115-139 and 440-451;
  - pilot_selection.json (grep: 144-157, 1218-1235);
  - power_simulation_cycle3.json, lines 28-87 plus grep hits (scenario_specs; N0 at 6999-7016).
- **Code:**
  - /workspace/work/statistics/05_cycle3/c3_core.py, lines 1-668 (all);
  - c3_run.py, lines 1-197 (all);
  - c3_freeze_scores.py, lines 1-314 (all);
  - c3_simulate.py, lines 1-147 (all);
  - c3_sim_analyze.py, lines 1-147 (all);
  - D21_status.md (all);
  - rehearsal_random_postfreeze/cycle3_results.json, lines 1-50;
  - grep for label access over all 05_cycle3/*.py.
- **Execution (D22):**
  - /workspace/work/statistics/06_cycle3_exec/prerun_provenance.json, output_hashes.json and real_run_console_log.txt (all);
  - /workspace/results/statistics/06_cycle3_primary/cycle3_results.json, lines 1-257 (all);
  - /workspace/results/statistics/06b_cycle3_report/cycle3_results_report.md, lines 1-322 (all).
- **Rules and Biology:**
  - /workspace/results/coordination/amendment_C3A_pre_observation_clarifications.md (all);
  - /workspace/results/biology/04_cycle3_hypothesis_and_literature.md, lines 100-239.
- **D18/D19:**
  - /workspace/results/coordination/17_reviewer_cycle2_results_review.md (all);
  - cycle2_results_report_erratum_D17.md (all);
  - cycle2_results_report.md, lines 118-129, 194-197 and 286-347, plus grep hits at 10, 32, 80, 127, 153 and 324;
  - cycle1_results_report.md, lines 20-33;
  - /workspace/results/biology/03_cycle2_interpretation_and_future_work.md (all);
  - /workspace/background/literature/IMR-340-0.txt, lines 546-625.
- **Not opened:** label_vector.json files, npz contents, 06a/06b script bodies, c3_feasibility.py, scratch_profile.py, c3_print_summary.py and c3_freeze_manifest.py (grep only).

## 2. Findings

**F1. The score is label-free, so permutation of the fixed score matrix is valid whole-pipeline inference.** Confirmed. No correction.
- **Where labels can enter:**
  - `read_metadata_ids` returns only ids and filenames (c3_core.py:89-94).
  - `label_positive` is parsed only in `load_labels_real` (97-104). Its single call site is c3_run.py:103-104, in the `--labels real` branch.
  - A grep of every 05_cycle3/*.py finds no other label reference.
- **Score inputs:**
  - S, the covariates and the diagnostics are built without y (c3_freeze_scores.py:257-291).
  - C2 PCs come from an unsupervised SVD with a label-free sign rule (37-58).
  - The strong-partner threshold is a label-free 99th percentile over all pairs (61-76).
- **LOO and tail:**
  - E pools all 99 other repertoires (c3_core.py:255-256, 392).
  - Q(E) depends only on the integer X (374-383).
- **Selection:** pilot selection used random-label simulations only (c3_simulate.py:63-64; c3_sim_analyze.py:49-57, 103-116).
- **P5adj:** residualisation is label-free OLS (c3_run.py:124-126).
- **Why permutation is valid:** each repertoire's score is a symmetric function of the other 99, so the score vector is permutation-equivariant. Permuting labels on fixed S is therefore exact (up to Monte Carlo error) for the exchangeability null.

**F2. The counting logic is correct; one wording point for l5.** Confirmed by code reading. OPTIONAL.
- **g links:** two distinct equal-length strings can share at most one masked key, so each Hamming-1 partner is counted exactly once.
- **Identical strings:** identical copies are removed by subtracting global incidence per key (c3_core.py:255). The junction itself is removed within its repertoire (256), and X = N − O (388). Identical strings are therefore never linked.
- **Hashing:**
  - Global unique count 2,116,819 equals the hash count (feasibility.json:119-121).
  - Masked keys are exact for L = 13 and 15 (122-133). Other lengths were not checked, but any collision would be deterministic and label-free.
- **l5 eligibility:** L ≥ 11 is enforced (featurize 183-186; elig 257).
- **Wording point:** for l5, O and X count partner × distinct-shared-5-mer incidences, not partners. A pair sharing a 6-mer counts twice. The docstring (line 11, "# linked junctions") is inaccurate for l5, and the Poisson tail is overdispersed there. This is label-free, so validity is unaffected.

**F3. g_tail centring at X = 0.** Mechanism confirmed in code; magnitude suspected (no data opened). OPTIONAL wording.
- **Mechanism:**
  - For X = 0, λ = 0, so Q = 1 and the expected tail probability is 0.
  - For X = 1-4, Q = 2.
  - So a junction with no Hamming-1 partner in the other 99 repertoires becomes a "tail event" with a single internal partner, against an expectation of 0. The plug-in E = 0 understates any positive true rate.
- **Consequence:** g_tail partly measures "pairing among junctions with no cross-repertoire neighbours". The prereg label (line 47, "far more internal partners than LOO expectation") overstates this.
- **Impact:** validity is unaffected, because the effect is label-free. The final synthesis should describe g_tail accordingly. This mechanism is also why novel private implants are maximally detectable (F5).

**F4. The pooled LOO reference and the pilot l5/l6 tie-break are not material forking paths.** Confirmed.
- **Pooled E:** it is label-free. Its consequences (absorption of signal shared across carriers; composition leakage, as in CC1) affect power and specificity only, and are declared (prereg 292-293).
- **Pilot tie:**
  - S07 and S08 scored 1.0 and S09 0.9875 (pilot_selection.json:1218-1235). The rule was applied as coded (c3_sim_analyze.py:107-111).
  - The tie reflects saturation at 10 replicates, so the l5/l6 choice was effectively arbitrary but label-free.
  - The only consequence is that the null does not cover l6-type structure.
- **Unverifiable claim:** the code comment says the rule was written in D21_status.md before the run (c3_sim_analyze.py:104-106). The current D21_status.md does not contain it. This is immaterial to validity.

**F5. The simulated regime is the most favourable one for this score.** Code confirmed; magnitude suspected. REQUIRED (final-synthesis wording only).
- **Why implants are easy to detect:** implants are globally novel (c3_core.py:513) and seeds are private (484). Implanted members therefore have X ≈ 0, E ≈ 0 and Q = 1 (F3).
- **Why realistic clusters differ:**
  - Convergent clusters around generation-favoured sequences tend to have neighbours in other repertoires (IMR-340-0.txt:565-575; Biology 04 line 107). That raises E and Q, so part of the signal is absorbed.
  - SM3, whose shared group seeds create cross-repertoire links, already loses power relative to SM1 (0.95 and 0.83 against 1.00 at 0.1%; prereg 172, 177, 180).
- **What was not simulated:** the probe for this case was SM3 with about 25% existing intermediate-incidence members (Biology 04 line 129). It was not simulated (declared, prereg 296).
- **Gap in R3-3:** R3-3 states the assumption, but its "uninformative about" list does not name this case. Without that, the H6 null could be read as covering convergent clusters in general.

**F6. SM2 used exact 5-mers only, an undeclared deviation.** Confirmed. REQUIRED (wording).
- Biology specified "exact or BLOSUM-degenerate" (Biology 04 line 128). `_write_motif` writes an exact motif (c3_core.py:542-543).
- l5 requires an exact shared 5-mer, so the R3-3 statement "a per-carrier local 5-mer … ≥ 0.1%" applies to exact motifs only.
- OPTIONAL: two weak cells are missing from the uninformative list:
  - SM2 in 25 carriers at 0.1%: power 0.60 (prereg 188);
  - SM3 10×5 at 0.04%: power 0.18 (prereg 176).

**F7. Calibration, precision, interpolation and the gate are adequate for the conditional R3-3 statements.** Confirmed.
- **Precision:** 60/60 gives an exact lower 95% bound of 0.94. MC noise from B = 999 matters only near p ≈ 0.05.
- **Calibration (power_simulation_cycle3.json:6999-7016):**
  - N0 is 89/2000 = 0.0445 [0.036, 0.054];
  - per-component rates are about 0.05;
  - the KS test gives p = 0.53.
- **Interpolation:** the grid gaps are disclosed accurately (D22 §8.6; scenario list at json:30-73). The SM4 cluster-count deviation is declared.
- **Gate:** it was applied exactly as Biology declared (Biology 04:192-194; prereg 225-233). It tests power only, not specificity, as the prereg itself says.

**F8. The implementation spot-checks are correct.** Confirmed.
- **minp_test (c3_core.py:414-432):**
  - per-component p is computed with the observed row included and a relative tie tolerance;
  - the omnibus p is single-step minP with the observed row included;
  - adjusted p values use the same permutation rows.
- **Other functions:**
  - perm_labels shuffles each row independently (409-411);
  - Clopper-Pearson is correct (435-439);
  - Holm is step-down with a running maximum (c3_run.py:34-41);
  - mc_ci gives k = round(p(B+1)) − 1 = 1498 (44-46).
- **Hand checks:**
  - Holm: 0.225; 0.55; 3 × 0.1499 = 0.4497 → 0.55; 0.4414 → 0.55; P1 0.333 → 0.55.
  - d/SD: −4.4615e-5 / 1.44703e-3 = −0.031; 1.0312e-4 / 2.6434e-4 = +0.390; −2.355e-4 / 8.628e-4 = −0.273. The SDs come from label_free_scores_summary.json:14-18.

**F9. Provenance and timeline are consistent, with one ordering gap.** Confirmed. OPTIONAL disclosure.
- **Timeline (UTC):**
  1. score npz 23:04:04;
  2. pre-freeze rehearsal 23:07:04;
  3. **c3_core.py mtime 23:07:58**;
  4. prereg 23:09:35;
  5. manifest 23:09:52;
  6. amendment 23:12:14;
  7. gate 23:13:44;
  8. outputs 23:13:51.9;
  9. output hashes 23:14:23.
- **The gap:**
  - The frozen c3_core.py hash does not identify the code version that produced the npz.
  - The prereg declares a docstring-only edit (line 104).
  - The post-freeze rehearsal (c3_core sha dffc…; P5 0.8108, identical to the pre-freeze run) confirms the inference path is unchanged. Equivalence of the score construction is not hash-verifiable.
  - If budget allows, recomputing S label-free with the frozen code and comparing values would close this; otherwise disclose it.
- **Single invocation:**
  - The overwrite guard (c3_run.py:89-90), the absent output directory at the gate, exactly two output files, a 7 s gap and determinism are consistent with one run.
  - Untracked aborted runs cannot be excluded at file level. Only an assert sits between the label load (104) and makedirs (108), so there is essentially no window.
- **D21 label-free status:** supported by the code path, the grep, and both rehearsals recording labels = "random". Blinding is procedural, not informational: earlier cycles' label vectors existed. C3-2 covers this.

**F10. The D22 report matches cycle3_results.json.** Confirmed.
- §0, §2-§4, §6.2, §6.3 and §7 all match JSON lines 17-253, and the console log equals the JSON.
- Trivial: the c3_run.py:158 comment points to "section 7"; the rules are in §9.

**F11. The rules are applied correctly.** Confirmed.
- R3-1 to R3-9 and C3-1 to C3-7 are all applied correctly.
- The R3-5 "no branch applies" reading is correct.
- R3-3 is quoted verbatim.
- R3-4 to R3-7, the candidates and all descriptive p values are left uninterpreted (§6, §12.4).
- There is no overclaim. There is no material underclaim beyond F5 and F6.

**F12. The D22 §12 remarks are acceptable.** Confirmed.
- Items 1 and 2 are arithmetic.
- Item 3 is a legitimate label-mapping check (0.790754 / 0.784266 equals B0's 0.7908 / 0.7843) and correctly disclaims any evidential value.
- Item 4 is acceptable. However, the final synthesis must not turn "re-express" into "corroborate". c2_pc3 = 0.0058 is the smallest of 5 PCs, unadjusted, and computed on the same features and data as C2. The g_tail strata point in opposite directions (< 11 aa higher in label_0; ≥ 11 aa higher in label_1) and must stay uninterpreted.

## 3. Answers to the specific questions
- **A. Design validity:**
  - The score is label-free and permutation is valid (F1).
  - E = X/99 pooling and the Poisson-tail centring are label-free design properties, not validity defects (F3, F4).
  - The hashing, shared/identical handling and l5 eligibility are correct (F2).
  - The pilot tie-break is not material (F4).
  - The simulations support R3-3 as a conditional statement, but under the most favourable regime (F5) and for exact motifs only (F6).
  - The gate was applied as declared (F7).
  - Classification: all design observations are POST-OBSERVATION and affect wording only. Nothing is re-tuned.
- **B. Implementation and provenance:** F8-F10.
- **C. Interpretation:** F11-F12. The R3-3 scope is supported at the simulated grid points, and the interpolation disclosure is accurate.
- **The CC1 / g_ind1 juxtaposition:**
  - **Verdict:** C3-4 is appropriately conservative and should remain binding on the results and conclusions.
  - **My arithmetic (post hoc, not for the report):**
    - The SE of d/SD at 50/50 is about 0.2, so the observed −0.03 has an approximate 95% range of [−0.43, +0.37].
    - This excludes the simulated −0.97 SD at m = 160.
    - By linear interpolation between CC1 m160 (−0.97) and m320 (−1.83), it remains compatible with CC1 up to roughly m ≈ 75.
    - B0's compatible range is about 20-300 rows (D17), so CC1-type privatization is not excluded over much of B0's own uncertainty.
    - Other mechanisms were not simulated, the simulated value is a replicate mean rather than a prediction interval, and the comparison was chosen after seeing the result.
  - **What may be reported:** mentioning it is permissible only as a footnote in the limitations or future-work section, never in the abstract, results or conclusions, and without the interpolation. Omitting it is equally acceptable. Exact wording if used:
    > "Post hoc juxtaposition (not pre-declared; no inferential weight; not used to assess the origin of B0, per C3-4). In the design simulation, the single simulated privatization mechanism (CC1: shared junctions replaced by one-central-substitution variants of themselves), sized to B0's point estimate (m = 160 rows), lowered g_ind1 by about 0.97 SD on average. The observed real g_ind1 difference was −0.03 SD. Because B0's magnitude is imprecise (roughly 20-300 rows), only one privatization mechanism was simulated, the simulated shift is a replicate mean rather than a prediction interval, and this comparison was made after the result was seen, it neither supports nor excludes any origin of the B0 difference. Resolving it requires nucleotide/UMI data or an independent cohort."
  - **Analogous case:** the CC2 power of 1.0 at m = 24 would allow a similar post hoc reading ("class-wide error-star inflation of that size less likely"). It is not part of R3-3, and the same footnote-only rule applies if it is used.
- **D. D18 erratum:**
  - **F3:** E1-E4 correctly cite [0.032, 0.059]. The P1 and P2 intervals were verified against cycle1_results_report.md:27-29.
  - **F4:** E5-E6 restrict ρ_Z to its role and use "are consistent with".
  - **Optional items:** F5, F1, F6, F7 and F8 are applied faithfully and attributed to the Reviewer.
  - **Quotes and declined items:** the original quotes match the report (lines 10, 32, 80, 127, 153, 196, 291, 324). The declined items are correctly reasoned (§3).
  - No new errors were found.
- **D. D19 Biology interpretation:**
  - ρ_Z is correctly excluded (line 66).
  - Evidence labels are used consistently.
  - The O1 claims are supported by IMR-340-0.txt:603-616.
  - OPTIONAL: lines 86 and 96 ("goes the other way on both counts"; "predicts the opposite direction") lean on the directions of nominal, unconfirmed sentinels. Symmetric versus one-class sharing is also not "opposite". Soften to "is not suggested by the nominal directions, which are themselves unconfirmed". Line 94 ("fits … better") should carry the same qualifier if reused.
  - The L1-L6 abstract-level quotes could not be verified (no external access).

## 4. Minimal necessary corrections
- **REQUIRED (final-synthesis wording only; no computation):**
  1. **F5.** Immediately after the verbatim R3-3, add: "These powers assume novel, private implants, i.e. the regime in which the leave-one-out expectation is zero and the score is most sensitive. Clusters involving sequences with neighbours in other repertoires (e.g. around shared or generation-favoured junctions) were not simulated; power for them is expected to be lower (SM3 already showed reduced power), so the null is uninformative about them."
  2. **F6.** State "exact per-carrier 5-mer". Degenerate (e.g. BLOSUM) motifs were not simulated.
- **OPTIONAL:**
  - the g_tail description (F3);
  - the l5 incidence wording (F2);
  - adding the weak cells, SM2 at 25 carriers 0.60 and SM3 at 0.04% 0.18 (F6);
  - disclosing, or label-free checking, the c3_core edit made after the npz (F9);
  - softening the D19 wording;
  - the CC1 footnote (§3).
- **Computational correction:** none needed. No rerun, re-tuning or additional real-label test is warranted (C3-1).

## 5. §E: cumulative evidence assessment for the final synthesis
- **Supported:**
  - Five pre-declared primary tests across three cycles produced no supported hypothesis: P1 0.333, P2 0.1375, P3 0.045 (MC CI [0.032, 0.059]), P4 0.2207 and P5 0.1499 (MC CI [0.143, 0.157]).
  - None survives Holm (minimum adjusted p 0.225, P3).
  - H1/H3 (Cycle 1), H2' (Cycle 2) and H6 (Cycle 3) are unsupported.
  - Execution discipline was strong throughout: preregistration, label-free scoring, hash gates, single runs and MC intervals.
- **Scope of the nulls:**
  - **Cycle 1:** as in the D8-corrected Cycle 1 report (not re-reviewed here).
  - **H2':** homogeneous whole-class central k-mers in private junctions, with power 0.80-1.00 at 0.02-0.05% witness (30 replicates, optimistic assumptions).
  - **H6:** per-carrier novel private Hamming-1 clusters are less likely at the simulated parameters:
    - all 50 carriers at ≥ 0.04%;
    - 25 carriers at ≥ 0.1%;
    - 10 carriers at ≥ 0.4%;
    - small multi-cluster responses in ≥ 25 carriers at ≥ 0.1%;
    - exact per-carrier 5-mers in all 50 at ≥ 0.1%;
    - group-seeded subsets at 0.1% (0.95 / 0.83).
  - **Not addressed by any cycle:**
    - signals at 0.02% or below;
    - 10-carrier subsets below 0.4%;
    - clusters with shared/public members;
    - degenerate motifs;
    - single or mutually dissimilar clonotypes;
    - V/J-, abundance-, alpha- or HLA-dependent signals.
  - None of the nulls supports "no disease-associated structure".
- **The composition pattern (P3/B0/C2):**
  - It remains weak, nominal, unadjusted, mutually dependent, on previously explored data, and of unknown origin: technical, germline, HLA, age, construction, privateness or chance.
  - Cycle 3 adds no evidence about it (C3-4). private_frac 0.0278 and c2_pc3 0.0058 are the same quantities on the same data, not replication.
- **The final report must not claim:**
  - any disease association, antigen specificity, mechanism or candidate sequence;
  - a g_tail "trend" (raw 0.0535; adjusted 0.1499);
  - any interpretation of the component directions, the strata, P5adj or the shapes;
  - that the Cycle 3 descriptive statistics corroborate B0/C2;
  - that the H6 null rules out convergence generally, or excludes or implicates technical errors;
  - "bounds" or "power ≥ 0.8" phrasing;
  - any predictive claim;
  - independent validation.
- **Minimal future work:**
  1. An independent cohort with untouched labels: a preregistered directional B0, a column-restricted C2 and a P3 replication, each run once.
  2. Metadata (batch/run, depth, age, HLA, CMV, V/J, abundance) and nucleotide/UMI data, to separate technical from biological composition and errors from convergence.
  3. Simulation extensions: clusters with existing shared members, degenerate motifs, CC3, and realistic privatization mechanisms.
  4. Generation-probability-aware within-repertoire convergence (ALICE/TCRNET-type) on nucleotide data, within HLA strata.

## 6. Items I could not verify
- **Hashes and timestamps:** I cannot compute sha256 values, and the mtimes are script-reported. I checked only internal consistency.
- **The post-npz edit:** that the c3_core.py change made after the npz was docstring-only.
- **Pilot rule timing:** that the pilot rule was declared before the run.
- **Hash exactness:** for lengths other than 13 and 15.
- **g_tail decomposition:** the magnitude of the X = 0 contribution to g_tail (no data opened).
- **Console log:** its authenticity, and the absence of untracked invocations beyond the file evidence.
- **Unopened artifacts:** the 06a/06b script bodies, the remaining helper scripts, and the npz contents.
- **Literature:** the D19 L1-L6 abstract-level quotes.
- **Cycle 1:** scope beyond the P3 interval.

---
Coordinator provenance note (not part of the Reviewer's text):
- Saved verbatim from the D23 tcr-ma-reviewer handback, V3 Continuation 4. Agent id a53f61401e4607726; duration about 9.2 min; 39 tool uses.
- The Reviewer has read-only tools; this file was written by the Coordinator.
- Reviewed objects: the Cycle 3 design, code, simulations, provenance, single real-label execution and D22 report, plus the D18 erratum and the D19 interpretation.
