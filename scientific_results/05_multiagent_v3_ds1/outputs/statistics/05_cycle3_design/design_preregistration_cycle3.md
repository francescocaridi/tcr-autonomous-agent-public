# Cycle 3 design preregistration (H6): within-repertoire convergence, primary test P5

Author: tcr-ma-statistics, V3 Continuation 4, Delegation D21 (Cycle 3 DESIGN; final scientific cycle). Date 2026-11-29.

Status: FROZEN at the time recorded in freeze_manifest_cycle3.json.

**No real label was read before the freeze.**
- Every computation in D21 used random balanced label vectors only.
- `label_positive` is read only by `c3_core.load_labels_real()`. That function is called only by `c3_run.py --labels real`, and that mode was never invoked.

## 0. Selection influence and status (declared)
- **Adaptive choice.** H6 was chosen by Biology (04 §4) after all Cycle 1-2 results were seen (§4.7 there). These included the P1/P2/P4 nulls, P4's prevalence-bounded power, and the B0/C2/P3 sentinels.
- **Label-free tuning only.** The design choices below (link types, aggregations, component set, witness grid) were tuned on label-free simulation only. Section 4 logs every variant.
- **No reuse.** No Cycle 1-2 candidate, score or real-label output is reused.
- **Status.** Cycle 3 is **adaptive exploration on previously explored data, not confirmation**. Even a positive P5 is hypothesis-generating only.
- **Running record of primary tests:**
  - P1 0.333, P2 0.1375, P3 0.045, P4 0.2207, none of which survives Holm;
  - P5 is this document.
- Nominal sentinels: C2 0.0152 and B0 0.029.

## 1. Hypothesis and unit
- **H6:** the per-repertoire amount of within-repertoire similarity structure differs between label classes. The structure is measured as junctions linked to similar junctions inside their own repertoire, beyond a label-free leave-one-out (LOO) expectation set by the same junctions' links to the other 99 repertoires.
- **Direction:** two-sided.
- **Statistical unit:** the repertoire (n = 100, 50/50). Each repertoire gets 3 label-free numbers. Junctions are never labelled observations.
- **Input:** the unique junction_aa strings of each repertoire.
  - The 25,000 rows collapse to about 24,986 strings; the duplicates are ignored.
  - No abundance is used or inferred.

## 2. Score definition (label-free, fixed; code: work/statistics/05_cycle3/c3_core.py)
- **Scope.** All junctions are included:
  - short junctions (length < 11) and shared junctions are included;
  - non-canonical junctions (not C...F/W) are included as plain strings;
  - any non-standard character is coded as one extra "other" symbol.
- **Global link (g).** Two distinct junctions of equal length at Hamming distance 1, at any position, flanks included.
  - Counting is exact: each junction has L masked keys, grouped with 64-bit hashes.
  - Hashing was verified exact:
    - 2,116,819 full-string hashes match 2,116,819 unique strings;
    - masked-key groups match exact byte grouping for lengths 13 and 15, with 0 mismatches.
- **Local link (l5).** Two distinct junctions sharing at least one exact 5-mer inside junction[3:L-3], position- and length-free.
  - Junctions with no window (L < 11) are not eligible for l5, so l5 covers L ≥ 11 and g covers all lengths.
- **Counts per junction j in repertoire r.** Identical strings are never linked.
  - O_j is the number of link incidences inside r.
  - X_j is the number of link incidences with junction occurrences in the other 99 repertoires.
  - E_j = X_j / 99 is the LOO expectation. It is label-free and pools both classes.
- **Components (3; frozen).** Means are taken over the eligible junctions of r. Q(E) is the smallest q ≥ 1 with P(Poisson(E) ≥ q) ≤ 0.001.
  - **g_ind1** = mean 1(O_j ≥ 1) − mean (1 − exp(−E_j)) on g links. This is excess pairing, i.e. the fraction of junctions with at least one Hamming-1 partner in their own repertoire, beyond expectation.
  - **g_tail** = mean 1(O_j ≥ Q(E_j)) − mean P(Poisson(E_j) ≥ Q(E_j)) on g links. This is excess cluster membership: junctions with far more internal partners than their LOO expectation.
  - **l5_tail** = the same tail statistic on l5 links (local motif concentration).
- **Frozen real-data vector.** results/statistics/05_cycle3_design/label_free_scores.npz, sha256 `1d9080db7a99dcfca85ce5c1c3ed73e9d2b0a8eeacff1cdde920ea318e71e2a1` (with .sha256 sidecar).
  - Computed in 35.4 s; peak RSS about 3.5 GB.
  - Means ± SD over repertoires:
    - g_ind1 0.00284 ± 0.00145;
    - g_tail 0.00117 ± 0.00026;
    - l5_tail 0.00118 ± 0.00086.
  - Pairwise Spearman: g_ind1-g_tail 0.27, g_ind1-l5_tail −0.04, g_tail-l5_tail 0.02.

## 3. Statistic, permutation and secondary quantities
- **Component statistic:** d_k = mean(label 1) − mean(label 0), two-sided via |d_k|. With fixed n1 = n0 = 50 this is monotone in the pooled t.
- **P5:** a single-step minP over the 3 components, giving one omnibus p.
  - Component minP-adjusted p are used for the pattern rules (R3-4).
  - Permutation: B = 9999 repertoire-label permutations (perm seed 20261399), observed vector included.
  - Because the score is label-free, label permutation of the fixed score matrix **is** whole-pipeline permutation.
  - MC 95% CI: Clopper-Pearson on k/B, where k is the number of permuted minP ≤ observed.
- **P5adj (secondary, conditioning only).** P5 recomputed on the components residualised by label-free OLS on 8 covariates. It uses the same permutations.
  - private fraction, i.e. #private unique / #unique (incidence 1 over all 100);
  - mean junction length;
  - the top-5 PCs of the standardised C2 features, computed as in Cycle 2: 8 flank positions × 20 aa + 7 length bins over eligible private junctions (18.5% of variance);
  - strong-sharing partner count: the number of partners whose incidence-2 log((O+0.5)/(E+0.5)) is ≥ its 99th percentile over all pairs (1.552).
- **Label-free covariate correlations (Spearman, computed before the freeze; no labels).**
  - All |ρ| ≤ 0.21, except g_ind1 vs mean E_g (0.32).
  - g_ind1: private fraction −0.14, mean length −0.19, C2 PC5 −0.21.
  - g_tail: frac non-canonical 0.16, C2 PC1 0.15, mean length −0.19.
  - l5_tail: mean length 0.21, C2 PC4 0.21, frac length < 11 −0.16.
  - The scores are therefore not strongly aligned with any recorded covariate.
- **Cross-cycle Holm** over {P1, ..., P5} (m = 5). It is reported next to the within-Cycle-3 result (R2-2 style).
- **Descriptive by-class quantities (no inferential weight).** These are reported with single-quantity permutation p (same permutations) and are never a finding:
  - the 8 covariates;
  - diagnostics:
    - frac_pairs_snv_reachable, frac_pairs_flank_position, frac_star_among_ge3, frac_linked_in_ge3, n_components_ge3, n_within_pairs;
    - g_ind1 / g_tail within strata: private, shared, L < 11, L ≥ 11;
  - distribution shape: class medians, SD, skew, top-10/bottom-10 composition, and the share of the mean difference contributed by the top 10 of the higher class.
- **Pooled label-free diagnostic context.**
  - Within-repertoire Hamming-1 pairs: 60,951 (609.5 per repertoire).
  - 52.2% of within-repertoire pairs differ by a single-nucleotide-reachable substitution. The reference for a random substitution drawn from pooled central frequencies is 50.4%.
  - 1.4% of pairs differ at a flank position (first or last 3).
  - 62% of components with ≥ 3 members are stars.
  - Within-repertoire pairing therefore does **not** look error-dominated at baseline: errors would be almost all reachable and spread across positions.

## 4. Design log: every variant tried (all label-free)
1. **Link types considered:**
   - g, Hamming-1: kept;
   - Hamming ≤ 2: rejected before any computation, because it needs about 275M masked keys and exceeds 7 GB;
   - l5 and l6 local k-mer links: both computed.
2. **Aggregations:**
   - ind1, ind2 and lr were computed in feasibility.
   - After label-free inspection (l5 links are dense: 87% of junctions are linked, so l5_ind1 saturates), the Poisson-tail aggregation "tail" was added before the pilot.
3. **Pilot.** Tag pilot, seed 20261320, 10 replicates for each of 8 scenarios, B = 999, permseed 20261330.
   - 12 pre-listed component sets.
   - Rule declared before the run: maximise the mean family power over {SM1, SM2, SM3, SM4}; ties within 0.025 go to fewer components, then the lower index.
   - Result: S07 = {g_ind1, g_tail, l5_tail} and S08 = {g_ind1, g_tail, l6_tail} both scored 1.0, and S07 was selected by index.
   - Other set scores: S01 0.56, S02 0.70, S03 0.81, S04 0.95, S05 0.94, S06 0.60, S09 0.99, S10 0.65, S11 0.81, S12 0.79 (pilot_selection.json).
4. **Engine changes (logic unchanged; all made before the main simulation):**
   - the incremental update was rewritten as an exact delta update and re-validated against full recomputation (max |diff| 2.2e-14);
   - faster residue sampling;
   - implant variant generation uses 20 tries per call (speed only);
   - a docstring update after the main simulation (comment only).
5. **Witness grid.** The pilot saturated at 0.1% witness, so the main grid added 0.02% and 0.04% (simulation-only decision).
6. **No variant was evaluated with real labels.**

## 5. Feasibility (step 1)
- **One complete label-free score computation:**
  - g + l5 + l6: 36-51 s; g + l5: 35 s.
  - Peak RSS 3.3-3.5 GB on 2 CPUs / 7 GB RAM.
  - Exact masked-key grouping keeps the cost O(N·L). There is no all-pairs computation.
- **One simulation replicate:**
  - implant generation 0.1-3 s;
  - exact incremental re-scoring 1.6-3.6 s;
  - minP with B = 999 takes 4 ms.
- **Validation.** One replicate combining SM3 + CC1 + CC2 (9,800 rows replaced, including removal of shared strings) was re-scored incrementally and by full recomputation. The maximum absolute difference was 2.2e-14 (g), 2.1e-15 (l5) and 1.4e-15 (l6).
- **Throughput.** The main simulation ran 2,520 replicates in 2,428 s with 2 workers.

## 6. Simulation design (step 2; random balanced labels only)
- **Replicate generation.** Each replicate draws a fresh random balanced y. Carriers are drawn from the y = 1 class, or independently of y for N1.
- **Implants.** w rows per carrier replace randomly chosen existing rows, so every repertoire keeps 25,000 rows.
  - Members are globally novel, unique strings.
  - Witness rates: w = 5, 10, 25, 100, 250, i.e. 0.02%, 0.04%, 0.1%, 0.4% and 1%.
  - Substitution residues are drawn from pooled central aa frequencies.
- **Signal models.**
  - **SM1:** one cluster per carrier. The seed is a private canonical junction (L 12-17) of the carrier, and members carry 1-2 substitutions in [3, L−3).
  - **SM3:** G groups × k carriers (10×5, 5×10), all in one class, with a group-level seed.
  - **SM4:** many small clusters per carrier: each seed plus 1-4 variants (2-5 members). The number of clusters grows with w; see Limitations.
  - **SM2:** a per-carrier 5-mer written into w private junctions at random central windows.
  - **SM0:** one 4-mer shared by all carriers (Cycle 2 shape).
  - **SM5 (reduction):** m junctions with an internal Hamming-1 partner are replaced by 2-substitution variants of random pooled private junctions.
- **Confounder controls and calibration.**
  - **CC1 (privateness shift):** m shared rows are replaced by novel 1-central-substitution variants of themselves.
  - **CC2 (error-like stars):** m/8 parents per carrier, each with 8 single-nucleotide-reachable 1-substitution variants at any position.
  - **N1:** the SM1 shape in 50 carriers drawn independently of y.
  - **N0:** the real base scores tested with 2,000 random label vectors.
- **Replicates and tests.** 60 replicates per scenario. Each replicate p uses B = 999 permutations of its own y.
- **Seeds:**
  - main simulation 20261360, with replicate rng SeedSequence([20261360, crc32(scenario id), rep]);
  - permutations 20261340 + replicate index;
  - N0 20261350;
  - P5adj simulation 20261370;
  - feasibility 20261310;
  - hash constants 20261300.
- **Files:**
  - work/statistics/05_cycle3/sim_main.npz (stored score matrices) and sim_pilot.npz;
  - results/statistics/05_cycle3_design/power_simulation_cycle3.json, p5adj_simulation.json, pilot_selection.json, feasibility.json.

## 7. Simulation results (frozen design {g_ind1, g_tail, l5_tail}; exact Clopper-Pearson 95%)

### Calibration
- **N0:** 89/2000 = 0.0445 [0.036, 0.054]. The interval contains 0.05.
  - Rate at 0.01: 0.010; at 0.10: 0.099.
  - KS test against uniform: p = 0.53.
  - Per-component rates: 0.051, 0.0515, 0.050.
- **N1** (label-independent implants): 1/60 = 0.017 [0.000, 0.089] at w = 25, and 6/60 = 0.10 [0.04, 0.21] at w = 250. Both are consistent with α.

### Power and responses
Columns:
- P5 power is shown as x/60 with its CP interval.
- The signature is the mean (pos − neg)/SD₀ for g_ind1 / g_tail / l5_tail, where SD₀ is the real-data SD across repertoires.

| Scenario | P5 power | Signature (g_ind1 / g_tail / l5_tail) |
|---|---|---|
| SM1 100% w5 (0.02%) | 17/60 = 0.28 [0.18, 0.41] | +0.10 / +0.40 / +0.06 |
| SM1 100% w10 (0.04%) | 60/60 [0.94, 1] | +0.17 / +0.86 / +0.16 |
| SM1 100% w25 and w250 | 60/60 [0.94, 1] | (w25) +0.47 / +2.36 / +0.70 |
| SM1 50% w5 | 9/60 = 0.15 [0.07, 0.27] | +0.08 / +0.22 / +0.04 |
| SM1 50% w25 and w250 | 60/60 [0.94, 1] | (w25) +0.25 / +1.20 / +0.34 |
| SM1 20% w25 | 19/60 = 0.32 [0.20, 0.45] | +0.11 / +0.51 / +0.12 |
| SM1 20% w100 and w250 | 60/60 [0.94, 1] | (w100) +0.48 / +2.58 / +0.77 |
| SM3 10×5 w5 | 1/60 = 0.02 [0.00, 0.09] | +0.02 / +0.06 / +0.04 |
| SM3 10×5 w10 | 11/60 = 0.18 [0.10, 0.30] | +0.10 / +0.16 / +0.11 |
| SM3 10×5 w25 | 57/60 = 0.95 [0.86, 0.99] | +0.34 / +0.76 / +0.65 |
| SM3 10×5 w250 | 60/60 [0.94, 1] | +4.37 / +12.37 / +8.21 |
| SM3 5×10 w5 | 3/60 = 0.05 [0.01, 0.14] | −0.00 / +0.00 / +0.03 |
| SM3 5×10 w25 | 50/60 = 0.83 [0.72, 0.92] | +0.29 / +0.46 / +0.58 |
| SM3 5×10 w250 | 60/60 [0.94, 1] | +3.67 / +6.49 / +7.69 |
| SM4 100% w5 | 31/60 = 0.52 [0.38, 0.65] | +0.12 / +0.47 / +0.02 |
| SM4 100% w10, w25, w250 | 60/60 [0.94, 1] | (w10) +0.21 / +0.93 / +0.09 |
| SM4 50% w5 | 6/60 = 0.10 [0.04, 0.21] | +0.05 / +0.20 / −0.00 |
| SM4 50% w25, w100, w250 | 60/60 [0.94, 1] | (w25) +0.23 / +1.19 / +0.16 |
| SM2 100% w5 | 3/60 = 0.05 [0.01, 0.14] | +0.02 / +0.06 / +0.11 |
| SM2 100% w25, w250 | 60/60 [0.94, 1] | (w25) +0.03 / +0.09 / +1.15 |
| SM2 50% w25 | 36/60 = 0.60 [0.47, 0.72] | +0.02 / +0.07 / +0.58 |
| SM0 w5 / w25 | 2/60 = 0.03 [0.00, 0.12] each | ≈ 0 / 0 / 0 |
| SM0 w250 | 60/60 [0.94, 1] | +0.02 / +0.01 / +5.72 |
| SM5 m25 / m125 / m250 | 60/60 each [0.94, 1] | (m25) −1.05 / −0.24 / −0.04; (m250) −9.48 / −2.09 / −0.19 |
| **CC1 m160 / m320** | **60/60 each [0.94, 1]** | (m160) **−0.97** / +0.02 / −0.05; (m320) −1.83 / +0.01 / −0.10 |
| **CC2 m24 / m80 / m320** | **60/60 each [0.94, 1]** | (m24) +0.71 / **+3.18** / +1.04 |

### What the simulation shows
1. H6 is far more sensitive than P4 to per-carrier private clusters at full prevalence: 0.04% witness gives power 1.0 for SM1 and SM4. Biology's prediction that H6 would need higher witness rates than P4 is not borne out for these shapes.
2. Subset groups (SM3) need about 0.1% witness. SM1 at 20% prevalence needs about 0.4%.
3. Homogeneous class-wide motifs (SM0) are largely absorbed by the LOO reference, as Biology predicted (power 0.03 at 0.1%). P4's domain stays complementary.
4. **P5 is not specific.**
   - Error-like stars give power 1.0 even at 24 rows per carrier (3 stars of 8). This is a larger response than for any convergence model of the same size.
   - CC1 near-variant privatization at the B0 magnitude (m = 160, which shifts the private fraction by 0.0065) gives power 1.0.
5. **Directional signatures.**
   - Convergence (SM1/3/4) and errors (CC2) raise g_tail, and usually l5_tail.
   - Local motifs (SM2/SM0) raise l5_tail only.
   - CC1 and SM5 lower g_ind1 only.
6. **P5adj** (p5adj_simulation.json; private fraction and mean length recomputed per replicate; C2 PCs and partners held at base):

   | Scenario | P5adj power |
   |---|---|
   | CC1 m160 | 59/60 |
   | CC1 m320 | 60/60 |
   | CC2 m24 and m80 | 60/60 each |
   | SM1 100% w25 | 60/60 |
   | SM1 100% w5 | 13/60 |
   | SM1 20% w100 | 58/60 |
   | SM3 10×5 w25 | 53/60 |
   | SM3 5×10 w25 | 50/60 |
   | SM4 100% w5 | 30/60 |
   | SM2 50% w25 | 30/60 |
   | N1 w250 | 5/60 |

   **Covariate adjustment therefore does not remove the CC1 or CC2 responses.** The CC1 effect acts through cross-repertoire Hamming-1 links of near-variants, not through the private fraction as such.
   - The P5 counts in this file differ by at most 2/60 from the table above, because a different permutation seed was used (MC noise at p ≈ 0.05).

## 8. Go/no-go gate (Biology 04 §4.6.4, evaluated exactly as declared)
- **Calibration:** N0 is 0.0445 [0.036, 0.054], which contains 0.05, and N1 is consistent with α. Calibration **passes**.
- **Power at 1% witness:**
  - SM1: 1.00 at 100%, 50% and 20% prevalence;
  - SM3: 1.00 for both 10×5 and 5×10;
  - SM4: 1.00 at 100% and 50% prevalence.
  - None is below 0.5.
- **VERDICT: GO.** The real-label P5 run is prepared, not executed.
- **Caveat.** The gate does not test specificity. Section 9 makes a positive P5 "of undetermined origin" by default, because of the CC1/CC2 results.

## 9. Pre-declared reading rules for P5
Fields refer to cycle3_results.json from c3_run.py.

- **R3-1 Primary.**
  - If P5 ≤ 0.05: "repertoire labels are not exchangeable with respect to label-free within-repertoire similarity structure (H6 association, exploratory, origin undetermined)".
  - If the MC CI contains 0.05: "MC-borderline". B is not changed.
  - The direction is reported per component (`higher_in`).
- **R3-2 Cross-cycle.** If P5 ≤ 0.05 but the cross-cycle Holm-adjusted P5 (m = 5) is > 0.05: "significant within Cycle 3, not after accounting for all five primary tests across cycles".
- **R3-3 Null.** If P5 > 0.05: "No H6 association was detected." The assumptions behind the following figures are:
  - members novel and private, replacing random rows;
  - 60 replicates;
  - B = 999 per replicate.

  Under those assumptions, estimated P5 power was 1.00 (60/60; lower 95% bound 0.94) for:
  - one private cluster per carrier in all 50 members of one class at ≥ 0.04% witness;
  - the same in 25 members at ≥ 0.1%;
  - the same in 10 members at ≥ 0.4%;
  - many small (2-5 member) clusters in ≥ 25 members at ≥ 0.1%;
  - a per-carrier local 5-mer in all 50 members at ≥ 0.1%.

  It was also 0.95 (57/60; lower bound 0.86) for 10 HLA-like groups of 5 carriers at 0.1%, and 0.83 (50/60; lower bound 0.72) for 5 groups of 10 at 0.1%.
  - These shapes are "less likely at the simulated parameters", not excluded.
  - The null is uninformative about:
    - signals at 0.02% witness (power 0.02-0.52);
    - 10-carrier subsets below 0.4%;
    - homogeneous class-wide motifs below 1% (P4's domain);
    - single or mutually dissimilar clonotypes;
    - V/J-, abundance-, alpha- or HLA-dependent signals.
  - It is not evidence of "no disease-associated structure". The words "bounds" and "power ≥ 0.8" are not used.
- **R3-4 Component pattern.** Applies only if P5 ≤ 0.05; it uses the minP-adjusted component p.
  - **(a) Increase pattern.** g_tail and/or l5_tail have adjusted p ≤ 0.05, with the higher value in class X. Read as "excess within-repertoire similarity clusters in class X". This matches the convergence models (SM1/3/4 via g_tail; SM2 via l5_tail) **and** error-like stars (CC2), so it is convergence-like or error-like and undetermined.
    - l5_tail alone: "local k-mer concentration (SM2/SM0-type), not global Hamming-1 clustering".
  - **(b) g_ind1-only, lower in class X.** g_ind1 has adjusted p ≤ 0.05 and the others are > 0.05. Read as "less Hamming-1 pairing relative to the LOO expectation in class X". This matches both reduction (SM5) and near-variant privatization (CC1); it is "not separable from privateness composition". If class X also has the higher private fraction (descriptive), add "consistent with the B0/CC1 pattern".
  - **(c) g_ind1-only, higher in class X:** "more Hamming-1 pairing, low-intensity and unspecific (SM1/SM4/CC2 at low intensity)".
  - **(d) Mixed signs across significant components:** "mixed pattern; no single simulated shape".
- **R3-5 Covariate conditioning (P5adj).** As in C-F5:
  - If P5 ≤ 0.05 and P5adj > 0.05: "not shown to be separable from private fraction, length, flank/length PCs and sharing-partner count". Add that P5adj loses power when labels align with these covariates (e.g. B0 or C2 nominal).
  - If P5adj ≤ 0.05: "not reducible to these 8 covariates under linear adjustment". **Always add** that simulation showed P5adj retains the near-variant privatization (CC1, 59/60) and error-star (CC2, 60/60) responses, so neither is excluded by P5adj.
  - If P5 > 0.05 and P5adj ≤ 0.05: a secondary, hypothesis-generating observation only.
- **R3-6 Diagnostics.** These are interpreted only if P5 ≤ 0.05. They are descriptive (single-quantity permutation p) and never a finding. Class X is the higher class on the leading component (minimal raw component p; any tie is reported for each tied component).
  - **Error-like.** Class X has a higher frac_pairs_snv_reachable **and** a higher frac_pairs_flank_position, both with descriptive p ≤ 0.05: "pattern consistent with technical substitution errors". If neither holds: "not error-like by these two diagnostics (errors not excluded)". If exactly one holds: "inconclusive".
  - **Topology.** frac_star_among_ge3 higher in class X (p ≤ 0.05) is reported as "star-dominated". It does **not** discriminate errors from the seed-centred convergence models, which are also star-like.
  - **Strata.** Report in which strata (private/shared; < 11 / ≥ 11 aa) the class difference of the leading g component has descriptive p ≤ 0.05. A difference confined to shared or to < 11 aa junctions is "concentrated in shared/short junctions (generation-favoured or composition-related more plausible)".
  - **Distribution shape** (leading component):
    - "subset-tail-like" (SM3-type) if |median difference| < 0.5 × |mean difference| and class X holds ≥ 7 of the top 10 repertoires;
    - "whole-class-shift-like" if |median difference| ≥ 0.5 × |mean difference|;
    - otherwise "undetermined".
- **R3-7 Sentinel joint reading.** If B0 or C2 is nominal in the same direction as the leading pattern, the result is "possibly composition-driven". A null P5 says nothing about C2 or B0.
- **R3-8 No secondary or descriptive p is a finding (C-F8).** This includes P5adj, component p beyond R3-4, diagnostics, covariate class differences and shape indices. If P5 > 0.05, none of R3-4 to R3-7 is interpreted.
- **R3-9 Scope.** Every report states: "exploratory; same previously explored data; no independent validation". There is no claim of antigen specificity, mechanism or biological origin. Biology cannot be distinguished from technical errors or construction.

## 10. Candidates policy
- If P5 ≤ 0.05, c3_run.py writes candidates_hypotheses_only.json. It contains, for the 10 highest-scoring repertoires of class X on the leading component, the top-5 label-free within-repertoire Hamming-1 clusters (size ≥ 3, ranked by size minus LOO expectation).
- These clusters are hypotheses only: not individually tested, possibly error stars, and not queried against any external database.
- If P5 > 0.05, no list is produced or interpreted. The rehearsal used `--force_candidates` (random labels only) to exercise the code path.

## 11. Known limitations
1. **Non-specificity.** The score responds strongly to error-like substitution stars and to near-variant privatization. Without nucleotide sequence, UMIs or batch metadata these cannot be separated from convergence. The diagnostics only shift plausibility, and their responses were not simulated.
2. **The LOO reference pools both classes.** Class composition differences can leak into the score; CC1 is an example. The expectation uses a Poisson approximation on link incidences; this is label-free and affects centring only.
3. **Simulation simplifications:**
   - implants replace random rows and are novel and private;
   - SM3's variant with about 25% existing intermediate-incidence members, and CC3 (length shift), were **not simulated**;
   - SM4 uses clusters of 2-5 members whose number grows with witness, so c exceeds 10 at w ≥ 50. This deviates from Biology's c = 3-10, which cannot be met at 1% witness with 2-5 members;
   - P5adj simulation holds the C2 PCs and partner count at base values.
4. **Precision.** Power estimates rest on 60 replicates with B = 999 (MC noise of about ±2/60 near p = 0.05). The pilot used 10 replicates, and the selection was a tie broken by index.
5. **Hashing.** 64-bit hashing could in principle produce a collision, but checks found none. Any collision would be deterministic and label-free, so it cannot invalidate the permutation test.
6. **Data limits.** Duplicate rows (about 14 per repertoire) are collapsed. No abundance, V/J, HLA or alpha chain is available, and the label meaning is unknown.

## 12. Execution
Exact frozen command (B = 9999; perm seed 20261399 by default; output to results/statistics/06_cycle3_primary/, which must not exist):

`"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/05_cycle3/c3_run.py --labels real --B 9999`

Before reading labels, c3_run.py aborts unless all of the following hold:
- the sha256 values of c3_run.py, c3_core.py and label_free_scores.npz match freeze_manifest_cycle3.json;
- the .npz matches its sidecar;
- the output directory does not exist.

Clarifications, if any, must be recorded by the Coordinator before execution.

The rehearsal (random labels, seed 20261390, B = 9999) ran end to end: P5 0.8108, P5adj 0.9175. Output: work/statistics/05_cycle3/rehearsal_random/.
