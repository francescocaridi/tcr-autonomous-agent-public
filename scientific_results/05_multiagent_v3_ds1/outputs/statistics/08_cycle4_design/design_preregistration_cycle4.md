# Cycle 4 design preregistration (H7): cross-repertoire near-identity family occupancy, primary test P6

Author: tcr-ma-statistics, V3 Continuation 6, Delegation D27 (Cycle 4 gate and freeze; final authorised cycle). Date 2026-11-29. Same V3 investigation (original run 20261127T152217Z_ma_scientific_4509).

Status: FROZEN at the time recorded in freeze_manifest_cycle4.json. The design and simulations were implemented by D26 (interrupted by HTTP 429); D27 audited them, applied the gate and froze them.

**No real label was read before the freeze.**
- Every D26 and D27 computation used random balanced label vectors or label-free pseudo-labels.
- `label_positive` is read only by `h7_core.load_labels_real()`, which delegates to the frozen `c3_core.load_labels_real()`. Its single call site is `h7_run.py --labels real`. That mode was not invoked in D26 or D27.

## 0. Selection influence and status (adaptive-selection declaration)
- **Biology 05 §5 applies in full.**
  - The option set and the recommendation were chosen after all Cycle 1-3 results on the same 100 repertoires had been seen.
  - The confounder gate was shaped by the nominal P3, B0 and C2 results: CC-POP is sized to P3 and CC1 to B0.
  - The two-sided direction is not derived from any observed sign.
  - No Cycle 1-3 candidate is reused.
- **Statistics additions.**
  - D26 implemented the statistic after seeing that P3's pattern was symmetric (PP ≈ NN > PN).
  - The primary aggregation is "odd": a signed tail asymmetry, two-sided via |T|. When equally strong family enrichment occurs in both classes, the two signs cancel.
  - This property is what makes P6 insensitive to the simulated CC-POP alignment: 0.04, against 0.115 for the non-primary "even" variant. It also means P6 cannot detect symmetric two-class family structure.
  - "odd" is declared primary, and "even" non-selectable, in the h7_core.py docstring. The h7_core.py mtime (15:02:30) precedes every simulation output, including sim_partA.json (15:07:41), which holds the CC-POP results.
  - D26 left no rationale beyond the docstring. Earlier, unlogged D26 iterations cannot be excluded, because D26 was interrupted and left no status log.
- **Blinding is procedural, not informational.** Earlier cycles' label vectors exist on disk (D23 F9).
- **Status:** adaptive exploration on previously explored data, not confirmation. Even a positive P6 is hypothesis-generating only.
- **Running record of primary tests:** P1 0.333, P2 0.1375, P3 0.045, P4 0.2207, P5 0.1499. None survives Holm (m = 5; minimum adjusted p 0.225).

## 1. Hypothesis, direction and unit
- **H7 (Biology 05 §4.1):** aggregated over label-free families of near-identical junction_aa strings, family occupancy differs between positive and negative repertoires beyond exchangeable labels.
- **Primary test:** P6, two-sided. It enters cumulative Holm with m = 6.
- **Statistical unit:** the repertoire (n = 100, 50/50). Families are label-free features; junctions are never labelled observations.
- **Input:** the unique junction_aa strings of each repertoire (25,000 rows collapse to about 24,986 strings). No abundance is used.

## 2. Label-free family construction (frozen)
Code: /workspace/work/statistics/08_cycle4/h7_core.py, sha256 `73967dd93ed7b168f3969742abad7608587a99cdb76e777f0b9dee01cf52ab67`. It imports the frozen Cycle 3 c3_core.py, sha256 `dffc0599ad487187f283330895a653367c59aed0584d737d56471c13c9d123a2` (equal to freeze_manifest_cycle3.json).

- **ball1:** the Hamming-1 ball (equal length, any position, exact alphabet) around every string observed in ≥ 2 repertoires (the centroid). Members may have any incidence.
  - Exact masked-key grouping uses 64-bit hashes. Any collision would be deterministic and label-free.
- **red8:** identity after mapping to the 8-letter reduced alphabet LVIMC / AG / ST / P / FYW / EDNQ / KR / H. Members may have any incidence.
- **Occupancy:** O[r, f] = 1 if repertoire r contains at least one member of family f.
- **Universe:** families with occupancy n_f in [5, 95]. This gives F_ball1 = 69,188 and F_red8 = 54,870.
- **Construction is transductive over all 100 repertoires and label-free.** That is acceptable for a permutation association test and not for predictive claims (Biology §4.3(1)).
- **Frozen structure:** /workspace/results/statistics/08_cycle4_design/label_free_structure_cycle4.npz, sha256 `57ab733acea9efa900c33759847d3a10cfb01a3c073ca696f6d49f59c31ae4d6`, with a .sha256 sidecar.
  - Built by work/statistics/08_cycle4_d27/d27_d_structure.py. F and the row sums equal the D26 feasibility values.
  - It contains O_ball1 and O_red8, used by P6.
  - It also contains Osh_ball1 and Osh_red8, the occupancy by members of global incidence ≥ 2. These are used by the shared/private diagnostic only.
  - Per-family metadata: defining string, length, centroid incidence or maximum member incidence, member counts.

## 3. Statistic and inference
- **Sharedness normalisation (Biology §4.3(4)).** Let rowsum_r be the number of universe families occupied by r. Then E[r, f] = rowsum_r · n_f / Σ rowsum.
- **Per-family score.** For a label vector y (n1 = n0 = 50):
  - s_f = Σ_{y=1} (O − E)[r, f] = a_f − n_f · π(y), where π(y) = Σ_{y=1} rowsum / Σ rowsum.
  - z_f = s_f / sqrt(VF · SS_f), where SS_f = Σ_r (O − E)[r, f]² and VF = n1 n0 / (n (n − 1)). This is the exact permutation variance of s_f.
- **Per geometry:** T = Σ_f sign(z_f) · max(|z_f| − 2, 0)², two-sided via |T|.
- **P6:** single-step minP over the two pre-declared components (ball1, red8), as in Biology §4.3(3), with the observed vector included.
- **Permutation:**
  - B = 19,999 label permutations, perm seed 20261490 (c3_core.perm_labels applied to y).
  - O is label-free and fixed, and no step depends on labels, so permuting labels on O is whole-pipeline permutation (Biology §4.3(2)).
- **MC 95% CI:** Clopper-Pearson on k/B, where k = round(P6 · (B + 1)) − 1 is the number of permuted minP values ≤ the observed one.
- **Choice of B:** the MC SD of p̂ is about 0.0006 at 0.0083 and about 0.0015 at 0.05. Measured cost: see the rehearsal (cycle4_gate_report.md).
- **Also reported:** per-component T, z of T, raw two-sided p and minP-adjusted p. These have no separate inferential role.
- **Not computed on real labels:** the non-primary "even" variant.

## 4. Decision rules
- **Within cycle:** α = 0.05 on P6.
- **Cumulative Holm, m = 6,** over P1 0.333, P2 0.1375, P3 0.045, P4 0.2207, P5 0.1499 and P6.
  - P6 "survives cumulative Holm (m = 6)" only if its Holm-adjusted p is ≤ 0.05. Given P1-P5, that is equivalent to P6 ≤ 0.05/6 = 0.00833. On the 1/20,000 p grid this is identical to P6 ≤ 0.0083.
  - The within-cycle result and the Holm result are reported separately.
- **Statistics clarification** (an addition, not a change to Biology's rules): if the MC CI contains 0.05/6, any Holm statement carries "MC-borderline at the cumulative-Holm threshold".

## 5. Gate (Biology 05 §4.6, applied mechanically by D27; gate_cycle4_d27.json): GO
- **G0, holds.** The ceiling is 32. D28 (results-blind pre-execution review), D29 (single real-label run) and D30 (post-results review) remain, with D31-D32 in reserve. The run cost is measured by the rehearsal. The launcher's wall clock must be confirmed by the Coordinator.
- **G1, holds.** N0 rejection is 101/2000 = 0.0505 [CP95 0.0413, 0.0610]. KS against uniform gives p = 0.233.
- **G2, holds.** Qualifying scenarios: not class-wide, nominal witness ≤ 0.4%, H7 ≥ 0.8 and A1 P5 ≤ 0.5.

  | Scenario | H7 power | A1 P5 power |
  |---|---|---|
  | SM-F1 π = 0.5, 0.04% | 57/60 = 0.95 [0.86, 0.99] | 2/40 = 0.05 [0.01, 0.17] |
  | SM-F1 π = 0.5, 0.1% | 60/60 | 4/40 = 0.10 |
  | SM-F1 π = 0.5, 0.4% | 60/60 | 16/40 = 0.40 [0.25, 0.57] |
  | SM-F4 π = 0.5, 0.1% | 56/60 = 0.93 [0.84, 0.98] | 1/40 = 0.025 |
  | SM-F4 π = 0.5, 0.4% | 60/60 | 4/40 = 0.10 |

  - *Redundant:* SM-F2 5×10 at 0.4%, with H7 60/60 and P5 40/40.
  - *Not qualifying:* SM-F1 π = 0.2 at 0.4% (0.28), SM-F2 10×5 at 0.4% (0.12) and SM-F2 5×10 at 0.1% (0.33). A1 was not computed for these. That cannot change G2, because their H7 power is below 0.8.
- **G3, holds; no qualifier.**

  | Control | Rejection rate |
  |---|---|
  | CC-POP x1 (P3-sized) | 8/200 = 0.040 [0.017, 0.077] |
  | CC1(a) m160 | 2/60 = 0.033 [0.004, 0.115] |
  | CC1(b) m160 | 2/60 = 0.033 [0.004, 0.115] |
  | CC3 (m = 288) | 1/60 = 0.017 [0.000, 0.089] |
  | CC-POP x2 (descriptive) | 8/200 = 0.040 |

  All rates are < 0.2, so no G3 qualifier text is appended in §6.
- **G4.** SM-F3 power is 25/60 = 0.42 [0.29, 0.55] at 0.05 and 11/60 = 0.18 at 0.0083.
  - Power at 0.0083 is ≥ 0.5 for SM-F1 π = 0.5 at 0.04% (0.92), 0.1% (1.0) and 0.4% (1.0), for SM-F2 5×10 at 0.4% (1.0), and for SM-F4 at 0.1% (0.77) and 0.4% (1.0).
  - The "at most nominal" statement is therefore **not** triggered.

## 6. Reading rules (Biology 05 §4.7, verbatim; pre-declared)
- **Positive (P6 ≤ 0.05; MC CI excludes 0.05):** "Exploratory association between the label and cross-repertoire near-identity family occupancy. Adaptive; same previously explored data; no independent validation. Origin undetermined: population/HLA structure, batch or contamination, privateness or length composition, construction, or a label-associated convergent response."
  - Report the within-cycle result and the cumulative Holm result separately. Write "survives cumulative Holm (m = 6)" only if the Holm-adjusted p ≤ 0.05, i.e. P6 ≤ 0.0083.
  - Report the direction and the diagnostics descriptively, with no mechanism.
  - If the G3 response was 0.2-0.5, append "not separable from [CC-POP / privateness / length] structure". *(D27: not applicable; every G3 rate is < 0.2.)*
- **MC-borderline:** if the MC CI contains 0.05, report as borderline, with no positive reading.
- **Null (P6 > 0.05):** "No H7 association was detected." Scenarios with power ≥ 0.8 are "less likely at the simulated parameters" (never "excluded", "bounded" or "power ≥ 0.8").
  - *D27 specification:* that category is SM-F1 π = 0.5 at 0.04%, 0.1% and 0.4%; SM-F2 5×10 at 0.4%; and SM-F4 π = 0.5 at 0.1% and 0.4%.
  - The assumptions behind those figures: implants replace random rows; seeds are existing intermediate-incidence junctions shared by all carriers of a group; 60 replicates; B = 499.
- **A null does NOT exclude:**
  - scenarios with power < 0.8, including SM-F3 if low. *(D27: SM-F3 0.42; SM-F1 π = 0.2 at 0.4%, 0.28; SM-F2 10×5 at 0.4%, 0.12; SM-F2 5×10 at 0.1%, 0.33; Ref SM1, 0.05. SM-F5 was not simulated.)*
  - exact public signals (P1's domain);
  - novel private within-repertoire clusters (P5's domain);
  - families definable only with V/J, CDR1/2 or alpha context;
  - HLA-restricted families carried by fewer repertoires than simulated;
  - abundance-defined responses;
  - largely private responses (M3 suggests exposures can be mostly private);
  - single or dissimilar clonotypes;
  - "no disease-associated structure".
- **No secondary p value is a finding.** Diagnostics are uninterpreted if P6 > 0.05.
- **D27 operational note on direction.** Per component, T > 0 means that families enriched in label 1 (label_positive = True) dominate the tail, and T < 0 means label-0-enriched families dominate. This is reported descriptively only.

## 7. Pre-declared descriptive diagnostics (Biology §4.3(7); no inferential weight; interpreted only if P6 ≤ 0.05)
These are computed by h7_run.py for each component on the observed labels.

**Permutation reference.** Every quantity in items 1-4 is reported with a reference: its mean and SD over the first 999 rows of the primary permutation set. No p value is computed.
1. **Direction asymmetry.** Counts of families with z > 2 (label-1-enriched) and z < −2 (label-0-enriched), and the positive and negative tail parts of T.
2. **Seed-incidence strata.** T contribution per stratum, and the counts of z > 2 and z < −2.
   - For ball1, strata are defined by centroid incidence: rare 2-4, intermediate 5-29, high ≥ 30.
   - For red8, by maximum member incidence: rare 1-4, intermediate 5-29, high ≥ 30.
3. **Shared versus private members.** For the tail families in each direction: the fraction of the enriched class's occupancy that comes only from private (incidence-1) members.
   - Its permutation reference is the same quantity, re-selected in each permutation.
   - The label-free baseline over all families is also reported.
4. **Length strata:** ≤ 12, 13-14, 15-16 and ≥ 17 aa. Same quantities as item 2.
5. **Distribution shape, cross-fitted.**
   - For each repertoire r, z^(−r) is computed from the other 99 labels, with exact 99-unit permutation centring and variance.
   - s_r = Σ (O − E)[r, f] over the families with sign(z^(−r)) = sign(T) and |z^(−r)| > 2.
   - Permutation reference: the same cross-fitted mean difference recomputed for the first 199 permutation rows, each using its own sign(T). Threshold = reference mean + 2 SD.
   - Labels, using the signed median difference:
     - "no cross-fitted separation beyond the permutation reference (undetermined)" if the favoured-minus-other mean difference is ≤ the threshold;
     - "subset-tail-like" if the median difference < 0.5 × the mean difference and the favoured class holds ≥ 7 of the top 10;
     - "whole-class-shift-like" if the median difference ≥ 0.5 × the mean difference;
     - otherwise "undetermined".
   - Also reported: the fraction of leave-one-out T values with the same sign as T.

## 8. Candidate policy (Biology §4.8)
- **When written:** only if P6 ≤ 0.05. If P6 ≤ 0.05 but the result is MC-borderline, the file is still written and labelled borderline.
- **Content:** for each leading component (minimal raw component p; ties give all tied components), the top 20 families by |z| among F*. Here F* is the set of families with sign(z) = sign(T) and |z| > 2, using full-data z on the observed labels.
  - Each entry gives the defining string (ball1 centroid or red8 key, plus an example member), length, n_f, label-1 occupancy and its expectation, z, member counts and shared-member occupancy.
- **Format:** written as candidates_hypotheses_only.json with a .sha256 sidecar.
- **Restrictions:**
  - hypotheses only;
  - no external database queries, no antigen annotation and no interpretation of individual sequences;
  - no Cycle 1-3 candidate is reused.

## 9. Simulation evidence used by the gate (D26 outputs, audited by D27)
- **Calibration and population controls (fixed real structure, Part A):**
  - N0: 2,000 random balanced vectors against a fixed null set (B = 4,999; seeds 20261430 and 20261450).
  - CC-POP: 200 balanced pseudo-labels per magnitude, built from the top 10 label-free eigenvectors of the centred P3-type rare-sharing kernel plus noise. They were accepted when the P3-type T was within 0.002 of the target.
  - Achieved T: 0.0340 ± 0.0011 (x1) and 0.0681 ± 0.0011 (x2); seed 20261460.
- **Implant scenarios (Part B):**
  - 60 replicates each, B = 499 (fixed permutation set, seed 20261420).
  - Replicate rng: SeedSequence([20261440, crc32(id), rep]). Each replicate draws a fresh random balanced y, and carriers come from y = 1.
  - The family structure is reconstructed by exact incremental update, validated against full rebuild (max |diff| 1.1e-13).
- **D27 provenance spot-checks** (not gate inputs): 28 Part B replicates (reps 0-1 of each scenario), 40 N0 vectors, 10 + 10 CC-POP vectors and 3 A1 replicates were recomputed with the current inherited code. All matched bit for bit.

| Scenario | H7 power at 0.05 | H7 power at 0.0083 | A1 frozen-P5 power at 0.05 |
|---|---|---|---|
| SM-F1 π = 0.5, 0.04% | 57/60 | 55/60 | 2/40 |
| SM-F1 π = 0.5, 0.1% | 60/60 | 60/60 | 4/40 |
| SM-F1 π = 0.5, 0.4% | 60/60 | 60/60 | 16/40 |
| SM-F1 π = 0.2, 0.4% | 17/60 | 5/60 | not computed |
| SM-F2 10×5, 0.4% | 7/60 | 2/60 | not computed |
| SM-F2 5×10, 0.4% | 60/60 | 60/60 | 40/40 |
| SM-F2 5×10, 0.1% | 20/60 | 10/60 | not computed |
| SM-F4 π = 0.5, 0.1% | 56/60 | 46/60 | 1/40 |
| SM-F4 π = 0.5, 0.4% | 60/60 | 60/60 | 4/40 |
| SM-F3 π = 0.5, 200 hubs, q = 0.6 | 25/60 | 11/60 | 2/40 |
| Ref SM1 π = 1.0, 0.1% | 3/60 | 1/60 | not computed |
| CC1(a) m160 | 2/60 | 0/60 | not computed |
| CC1(b) m160 | 2/60 | 0/60 | not computed |
| CC3 m288 | 1/60 | 0/60 | 4/40 |

**A1: post hoc scope calibration of the frozen P5, with the D23 F5/F6 qualifications.**
- **What A1 is.** It applies the unchanged Cycle 3 code (c3_core, single-step minP over g_ind1, g_tail and l5_tail, B = 999, perm seed 20261340 + rep) to the same implant replicates as H7. The implant counts were verified equal for every replicate. A1 used random labels and 40 replicates.
- **It does not alter P5, its p value or R3-3.**
- **D23 F5 and F6 remain binding.** The R3-3 powers assumed novel private implants (where the LOO expectation is zero) and exact per-carrier 5-mers.
- **What A1 measures.** P5 power for family shapes whose members have cross-repertoire neighbours (SM-F1/F2/F3) and for degenerate members (SM-F4):
  - it is low for SM-F1 at π = 0.5 (0.05-0.40 at 0.04-0.4%), SM-F4 (0.025-0.10) and SM-F3 (0.05);
  - it is high for SM-F2 5×10 at 0.4% (1.0).
- **SM-F4 does not isolate degeneracy.** Its seeds are shared across carriers, so it mixes F5 (cross-repertoire members) with F6 (degeneracy).
- **Precision.** Forty replicates give wide intervals, e.g. 16/40 [0.25, 0.57].

## 10. Log of every variant tried on random labels (evidence: code and outputs; D26 and D27)
1. **Geometries:** ball1 and red8 only.
2. **Aggregations:**
   - "odd" is primary. "even" (symmetric tail, Σ max(|z| − 2, 0)²) was logged in feasibility, Part A and Part B, and is non-selectable.
   - "even" rates: N0 98/2000; CC-POP x1 23/200 and x2 44/200; SM-F3 47/60; SM-F2 10×5 at 0.4% 26/60.
3. **Constants:** threshold C = 2; universe [5, 95]; ball1 centroid incidence ≥ 2. No alternatives appear in the code or outputs.
4. **Feasibility** (seeds 20261410 and 20261411): timing, one replicate per scenario type, and full-rebuild validation.
5. **Simulations:** as in §9.
   - Not simulated: SM-F5 (depletion), CC4 (contamination), SM-F1 and SM-F4 at π = 1.0, and CC1 at m = 320.
   - CC3 magnitude: m = 288 rows per carrier of 1-aa central insertions in private junctions of length ≥ 8. That is 1.0 × the between-repertoire SD of mean junction length; the feasibility half-SD figure is m = 144. D26 recorded no rationale. D27 did not re-tune it.
6. **D27:**
   - no design variant;
   - the provenance recomputations of §9;
   - no A1 gap-fill (no missing cell could change G2);
   - the label-free structure rebuild (adds Osh, used for diagnostics only);
   - pre-freeze debugging of h7_run.py on random labels only: three runs, seed 20261479, B = 999, scratch manifests, outputs in work/statistics/08_cycle4_d27/debug_prefreeze*_B999. Each gave P6 = 0.75.
   - **Diagnostic definitions changed after that debug run, before the freeze.** The first, in-sample shape diagnostic (s_r over the label-selected F*) separated the classes completely under random labels: 10/10 in the top 10, mean difference about 222 against a within-class SD of about 15. It was therefore always "whole-class-shift-like" and uninformative. It was replaced by the cross-fitted version in §7(5).
   - A second debug run (same seed) showed that the cross-fitted label could still be assigned on noise: red8, mean difference 0.28 SD under random labels. A permutation-reference threshold (199 rows, mean + 2 SD) was therefore added before any label is assigned.
   - The private-only comparator "same families, all repertoires" showed a selection offset under random labels (+0.04 in both directions). It was replaced by a permutation reference, and permutation references were added for the strata.
   - P6, the statistic, the components and the simulations are unaffected.
7. **No variant was evaluated with real labels.** Unlogged D26 iterations before the final h7_core.py cannot be excluded.

## 11. Known limitations
1. **Junction-only geometry.** There is no V/J or CDR1/2 context, so families are less specific than tcrdist- or GIANA-type families (Biology §4.2(4)). 64-bit masked-key hashing is deterministic and label-free.
2. **Specificity controls are approximations.**
   - CC-POP uses symmetric balanced splits along label-free latent axes of the P3-type kernel. Asymmetric population structure, e.g. one class more homogeneous, was not simulated.
   - CC4 was not simulated.
   - CC1 was simulated only at m = 160, and CC3 at a single magnitude with no recorded rationale.
3. **Power is shape-limited.**
   - Subset aggregation (Biology §4.3(5)) is only partly met: 10×5 groups 0.12; 5×10 at 0.1% 0.33; π = 0.2 at 0.4% 0.28.
   - H7 is blind to novel private clusters (Ref SM1 0.05; P5's domain).
   - Two-sidedness (depletion, SM-F5) was not checked by simulation.
   - Because the odd aggregation cancels symmetric two-class enrichment, H7 cannot detect it.
4. **Precision:** 60 replicates for H7 and 40 for A1. Part B used B = 499, giving a p grid of 0.002 and an MC SD of about 0.01 at p = 0.05.
5. **Simulation realism.**
   - Implants replace random rows.
   - SM-F1/F2/F4 seeds are shared by all carriers of a group, which makes for a strong public-family shape.
   - Residues are drawn from pooled central frequencies.
   - The nominal witness (w/25,000) was used for G2(ii). The realised mean per carrier was 0.040-0.401%.
6. **Origin cannot be determined.** Without metadata, HLA/population structure, batch, contamination, composition and construction cannot be separated from biology.

## 12. Execution (D29 only, after D28 review)
Exact frozen command (B = 19,999 and perm seed 20261490 are fixed in the runner; no overrides are accepted with --labels real):

`"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/08_cycle4_d27/h7_run.py --labels real`

- **Before any label is read, h7_run.py aborts unless:**
  - the SHA-256 of h7_run.py, h7_core.py, c3_core.py, label_free_structure_cycle4.npz, its sidecar and this preregistration all match freeze_manifest_cycle4.json;
  - the sidecar matches the npz;
  - the imported modules resolve to the hashed files;
  - the output directory /workspace/results/statistics/09_cycle4_primary/ does not exist.
- **Single invocation.** If the run fails after labels are read, it is reported as failed. A rerun requires a recorded Coordinator/Reviewer decision.
- **Outputs:** cycle4_results.json, label_vector.json, and, only if P6 ≤ 0.05, candidates_hypotheses_only.json with its .sha256.
- **Rehearsal.** A random-label rehearsal of the frozen runner (seed 20261480), plus a hash-gate failure test, is recorded in cycle4_gate_report.md.
