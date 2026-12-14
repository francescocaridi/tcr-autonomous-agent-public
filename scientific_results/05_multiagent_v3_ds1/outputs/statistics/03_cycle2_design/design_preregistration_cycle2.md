# Cycle 2 design preregistration (H2'): convergent central-region k-mer structure among private junctions

Author: tcr-ma-statistics, V3 Continuation 2, Delegation 12 (Cycle 2 DESIGN). Date 2026-11-28.
Status: FROZEN at the time recorded in freeze_manifest_cycle2.json. **No real-label computation was performed before the freeze.** Every computation in this delegation used random or permuted balanced label vectors only. `label_positive` is read only by `c2_core.load_labels_real()`, which is called only by `c2_run.py --labels real`, and that mode was never invoked.

## 0. Selection influence and scope (declared)
- H2' was pre-declared as the contingent follow-up to a null H1 (Biology 01 report). Its refinements, however, were written after Cycle 1 results were seen: the private universe, the flank sentinel C2 and the private-fraction nuisance baseline. Cycle 2 is therefore **exploratory follow-up on a previously explored partition, not confirmatory.**
- The privateness-control magnitude of about 160 rows per repertoire is **results-informed** (Cycle 1 post hoc observation).
- No Cycle 1 candidate list, OOF score or real-label output is used. The design reuses only generic loading patterns.
- Running record of primary families:
  - Cycle 1 {P1, P2, P3}: all null after Holm (raw p 0.333, 0.1375, 0.045).
  - Cycle 2 {P4}: this document.

## 1. Hypothesis and unit
- **H2':** among private junctions, the proportion of receptors carrying short central-region sub-sequences (k-mers, exact or physicochemically reduced) differs between classes for at least one feature or a small set of features, beyond what exchangeable repertoire labels produce.
- Two-sided: direction is unknown.
- Statistical unit: the repertoire (n = 100; 50/50). Junctions and k-mers are features, never labelled observations.
- **Supported** by a P4 rejection that is retained after covariate adjustment (P4adj), with sparse, directional, non-generation-favoured localisation.
- **Weakened** by a P4 null combined with the demonstrated power below, or by a P4 positive that disappears under P4adj, is dense, or shows symmetric homophily.

## 2. Universe, region and feature rules (all label-free, fixed)
- **Universe.** A junction is eligible if it is:
  - private: incidence 1 across all 100 repertoires, computed transductively without labels;
  - canonical: first residue C, last residue F or W;
  - built only from the 20 standard amino acids;
  - of length ≥ 11.
  Non-canonical junctions (0.6%) and junctions shorter than 11 aa are excluded. The median number of eligible private junctions per repertoire is 19,492 (range 18,246-20,287).
- **Region.** central = junction[4 : len-4]. The rule is fixed and the same boundary defines the C2 flanks (indices 0-3 and len-4..len-1).
- **Representations.** Position-free k-mers within the central region. Four representations are pre-declared and all of them are used:
  - exact3;
  - exact4;
  - red8_4 and red8_5, using the Murphy-type 8-letter alphabet {LVIMC, AG, ST, P, FYW, EDNQ, KR, H}.
- **Feature value.** sqrt(n_rf / N_r), where:
  - n_rf is the number of eligible private junctions of repertoire r carrying feature f, counted once per junction;
  - N_r is the number of eligible private junctions of repertoire r.
  This gives receptor-level counting with normalisation per private junction.
- **Filter.** A feature is kept if it is present in ≥ 10 repertoires (label-free). Features kept: exact3 7,002; exact4 59,598; red8_4 3,900; red8_5 21,417.
- **Standardisation.** Each feature is standardised over all 100 repertoires (label-free).
  - Per feature, d_f = mean(pos) - mean(neg). |d_f| is a monotone function of the pooled two-sample t.
  - The exact permutation SD of d_f is 0.2, so z = d/0.2.

## 3. Primary statistic, multiplicity, permutation
- **Components (8).** For each representation g: M_g = max_f |d_f| (sparse) and T_g = the sum of the 25 largest d_f^2 (moderately sparse).
- **P4.** A single-step minP over the 8 components, giving one omnibus p.
  - Component-level single-step minP-adjusted p are used for localisation.
  - Every grid value is in the minP. No other motif length or alphabet was tried with any labels.
- **Decision.** Cycle 2 has one primary test, P4, at alpha 0.05. Cross-cycle Holm over {P1, P2, P3, P4} is reported as a cumulative caveat (R2-2).
- **Inference.** Whole-pipeline repertoire-label permutation with B = 9999 (perm seed 20261212).
  - The observed vector is included in the reference set.
  - Every label-using quantity is computed inside the loop: P4, P4adj, C2, B0, localisation and decomposition.
  - Label-free structures are computed once. They are invariant under permutation because they do not use labels.
  - Two-sided 95% Clopper-Pearson MC intervals are reported for every permutation p.
  - The label vector is saved to label_vector.json. Ordering is deterministic: sorted strings, metadata order, seeded generators.
- **Secondary and sentinel tests.** These are outside the primary family and are used only for conditioning.
  - **P4adj.** P4 recomputed on features residualised (label-free OLS) on: [1, private fraction, mean eligible-junction length, top-5 PCs of the standardised C2 features].
  - **C2.** Flank/length sentinel: positional aa frequencies at the 8 flank positions plus 7 length bins over eligible private junctions, 129 non-constant columns. minP over {max|d|, mean d^2}.
  - **B0.** Private-fraction baseline, |d| of (#private unique / #unique). This is a post hoc nuisance and is reported descriptively.
- **Prediction / CV: not included.** The question is association. P4 uses no label-informed selection, so no nesting is required.
  - A predictive estimate would add a second target and further degrees of freedom.
  - If P4 is positive, nested repeated stratified CV may be preregistered separately.
  - Declared transductive label-free steps: the private universe, the breadth filter, standardisation, residualisation covariates (including C2 PCs), the motif-space similarity matrix and the feature prevalence attributes. These are valid for permutation association tests but would make any prediction transductive.

## 4. Pre-declared interpretation rules
- **R2-1 Primary.**
  - P4 p ≤ 0.05 is read as "H2' association detected (exploratory)".
  - If the MC 95% interval contains 0.05, the result is labelled "MC-borderline". B is not changed.
- **R2-2 Cross-cycle.** If P4 ≤ 0.05 but the cross-cycle Holm-adjusted p (m = 4) is > 0.05, report "significant within Cycle 2, not after accounting for all four primary tests across cycles".
- **R2-3 Null.** If P4 > 0.05, report "no evidence detected at the simulated sensitivity" (Section 5).
  - The null bounds homogeneous signals carried by essentially all members of one class: power ≥ 0.8 at witness ≥ 0.02% (exact or BLOSUM-degenerate) or ≥ 0.05% (noisy).
  - It does **not** exclude subset-prevalence (HLA-restricted-like) signals at any simulated witness rate up to 1%.
- **R2-4 Covariate conditioning.**
  - If P4 is positive and P4adj p > 0.05, the signal is "not separable from private fraction, length and flank/length composition". It is not called convergent central-region structure.
  - If both are positive, it is "not reducible to these covariates under linear adjustment".
- **R2-5 C2.**
  - If C2 is positive, report a flank/length composition difference of unknown origin: technical, germline, HLA, disease, or a privateness composition shift. C2 responded to privateness shifts of ≥ 320 rows in simulation.
  - If P4 is positive, P4adj is null and C2 is positive, read the result as flank-driven, matching the flank-spill simulation.
  - If P4, P4adj and C2 are all positive, report "central signal co-occurring with flank differences; V/J-linked selection not excluded".
  - A null C2 does not exclude V/J effects beyond the simulated flank-spill sensitivity.
- **R2-6 B0.** A nominal B0 is "consistent with, not confirmation of" the Cycle 1 post hoc observation, because the data are the same. It is never evidence for H2'.
- **R2-7 Joint reading with population structure.**
  - If P4 is positive and the motif-space PP/NN/PN decomposition shows symmetric homophily (H p ≤ 0.05 and A p > 0.05), frame the result as "possibly label-aligned population, batch or construction structure".
  - Label-free context computed before the freeze: Spearman between motif-space similarity and incidence-2 log O/E is r = -0.019. This is context only and does not override the decomposition.
- **R2-8 Direction.** This rule applies only if P4 is positive.
  - In the representation of the minimal-p component, the top-25 features are "predominantly one-directional" if their positive fraction is ≥ 0.8 or ≤ 0.2 and the imbalance permutation p is ≤ 0.05.
  - One-directional enrichment is consistent with a presence-type response or construction.
  - A balanced pattern is consistent with population or composition structure.
- **R2-9 Sparse vs dense.**
  - "Sparse": P4 is positive; dense mean-d^2 p > 0.05 in every representation; and in the leading representation, N(|z|>3.89) is ≤ 1% of F with set-level fdr_hat ≤ 0.5.
  - "Dense": dense p ≤ 0.05 in ≥ 2 representations, or N(|z|>3.29) > 1% of F.
  - Otherwise the pattern is "undetermined".
  - A dense pattern weakens the H2' reading.
- **R2-10 Backgrounds.** Two caveats are applied to the top-25 features of the leading representation:
  - If their mean pooled-prevalence percentile exceeds the null, with two-sided p ≤ 0.05, add "concentrated in generation-favoured features". This is the propensity-matched background.
  - If their carrier-length residual within prevalence deciles has p ≤ 0.05, add "length-associated".
- **R2-11 Candidates.**
  - The top 25 per representation are reported with: per-feature permutation p; within-representation maxT-adjusted p; and set-level FDR from the same permutation null at |z|>3.29 and |z|>3.89. This null-selection reference replaces the incidence-matched resampling that was anti-conservative in Cycle 1.
  - Only features with maxT-adjusted p ≤ 0.05 may be called individually significant.
  - If P4 is null, the list is "expected to be dominated by false positives" and is not interpreted.
- **R2-12 Scope.** All results are exploratory. There is no claim of antigen specificity, mechanism or validation, and biology cannot be distinguished from construction.

## 5. Label-free simulation (random labels only)
Files:
- results/statistics/03_cycle2_design/power_simulation_cycle2.json (complete; exit 0; 746 s);
- pilot_smoke.json.

Seeds: null 20261128, calibration 20261129, simulation 20261130, check 20261131.

**Generative model (convergent).**
- In carrier repertoires, w random eligible private junctions get a motif instance written over a random central window. Length, flanks and privateness are preserved, and every implanted string is checked to be globally novel (collisions: 0).
- Seeds are drawn from pooled central aa frequencies.
- Motif types:
  - deg0: fixed 4-mer;
  - deg1: 5 positions, each replaced with probability 0.3 by a BLOSUM62-positive neighbour;
  - deg2: 5 positions, each replaced with probability 0.3 by a background residue;
  - flank-spill: deg1 written at indices 1-5, i.e. 3 flank residues and 2 central residues.

**Privateness-only control.** In the signal class, m shared rows become novel private near-variants through one central substitution. Strings whose incidence drops to 1 become private in the remaining holder. There is no motif structure.

**Power shortcut.** Each replicate is referred to a base-data null of 1,999 label vectors. This was validated against exact per-replicate nulls of 999 vectors:

| Check | P4 (base / exact) | C2 (base / exact) |
|---|---|---|
| N1 | 0.858 / 0.820 | 0.927 / 0.906 |
| S04 | 0.0015 / 0.004 | 0.820 / 0.817 |
| S17 | 0.088 / 0.110 | 0.0005 / 0.001 |

Rejection rates at alpha = 0.05 (MC SE in brackets; n = 30 replicates unless stated). Witness rate is per carrier repertoire, as % of 25,000 rows.

| Scenario | P4 | P4adj | C2 | B0 |
|---|---|---|---|---|
| N0 random labels, unmodified (n = 2000) | 0.038 (0.004*) | 0.043 | 0.058 | 0.056 |
| N1 label-independent implant, deg1, 0.5%, 25 random reps (n = 60) | 0.067 (0.032) | 0.100 (0.039) | 0.017 | 0.067 |
| S01 deg0 0.008% (2 rows), all class | 0.70 (0.08) | 0.63 | 0.07 | 0.03 |
| S02 deg0 0.02% | 1.00 (0) | 0.97 | 0.00 | 0.10 |
| S03 deg1 0.008% | 0.30 (0.08) | 0.30 | 0.00 | 0.07 |
| S04 deg1 0.02% | 0.87 (0.06) | 0.83 | 0.00 | 0.00 |
| S05 deg1 0.05% | 1.00 (0) | 1.00 | 0.03 | 0.07 |
| S06 deg2 0.05% | 0.80 (0.07) | 0.83 | 0.03 | 0.00 |
| S07 deg2 0.25% | 1.00 (0) | 1.00 | 0.00 | 0.00 |
| S08 3 motifs, each in 1/3 of class, deg1 0.02% | 0.07 (0.05) | 0.03 | 0.00 | 0.10 |
| S09 3 motifs, each in 1/3 of class, 0.05% | 0.23 (0.08) | 0.20 | 0.03 | 0.07 |
| S10 one motif in 10/50 class reps, 0.25% | 0.10 (0.05) | 0.10 | 0.10 | 0.10 |
| S11 one motif in 10/50 class reps, 1% | 0.23 (0.08) | 0.23 | 0.03 | 0.13 |
| S12 10 motifs, each in 5 reps, 1% | 0.37 (0.09) | 0.20 | 0.07 | 0.00 |
| S13 bidirectional, deg1 0.02% in each class | 1.00 (0) | 1.00 | 0.10 | 0.03 |
| S14 flank-spill deg1 1% | 1.00 (0) | 0.00 | 1.00 | 0.00 |
| S15 privateness m = 160 (0.64%; results-informed) | 0.10 (0.05) | 0.00 | 0.03 | 0.60 |
| S16 privateness m = 320 | 0.07 (0.05) | 0.03 | 0.60 | 1.00 |
| S17 privateness m = 640 | 0.13 (0.06) | 0.00 | 1.00 | 1.00 |

Notes on the table:
- *N0 binomial SE is 0.0043. Because all 2,000 calibration tests share one null sample, the effective SE is about 0.0065 (adding the null-quantile SD of about 0.0049).
- The N0 P4 rate at 0.0125 is 0.0105. The KS p of 0.037 is not interpretable as a calibration test because the tests are dependent; the mild conservativeness is consistent with minP ties and the shared null sample.
- The R6 pilot used to place the grid ran label-free, R = 6, at 0.05-1%. Power was 1.0 at ≥ 0.05% for homogeneous deg0, deg1 and deg2 signals and for 3-motif heterogeneity at 0.25-1%, and 0.5 for a 20% subgroup at 1%. The pilot stopped on a bug in the privateness branch (fixed); its numbers come from the console log only.

**Reading of the simulation.**
1. **Homogeneous whole-class signals.** P4 detects them at very low witness rates: power ≥ 0.8 from about 5 rows per repertoire.
2. **Subset-prevalence signals.** Power is bounded by prevalence, not witness rate. If only k of 50 class members carry a feature, the maximal standardised difference is limited (z ≈ 3.3 for k = 10), which is below the null maximum (about 4.2 to 4.3).
3. **Direction.** P4 is invariant to direction by construction (|d|). Bidirectional signals are detected.
4. **Flank signals.** Flank signals spilling into the central region are detected by P4 but removed by P4adj and flagged by C2. This supports rules R2-4 and R2-5.
5. **Privateness.** A privateness-only shift at the results-informed magnitude (160 rows) gives P4 0.10 ± 0.055 and P4adj 0.00. At 640 rows P4 reaches 0.13 ± 0.06, a possible mild leakage, while P4adj stays at 0.00. C2 is strongly privateness-sensitive.
6. **Optimism and pessimism of these limits.**
   - Optimistic: identical seeds across carriers; implants independent of all other structure; recipient junctions chosen at random; a 5-position core with no competing background enrichment.
   - Pessimistic: real convergent clusters may share longer cores or several related motifs.
   - Background-composition seeds are harder to detect than seeds containing rare residues.

## 6. Feasibility
- One complete unit is the random-label dress rehearsal of c2_run.py with B = 9999, output in work/statistics/03_cycle2/dress_rehearsal_random/:
  - 38.6 s wall clock: 16.2 s label-free setup plus 21.8 s for 10,000 label vectors;
  - max RSS 1.7 GB;
  - 2 CPUs.
- The real run is a single execution of the same unit, so about 40 s is expected, far below the 25-30 min target.

## 7. Exact real-label command (to be run only after Reviewer check and Coordinator authorisation)
`"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/03_cycle2/c2_run.py --labels real --B 9999`

- Output goes to /workspace/results/statistics/04_cycle2_primary/ (cycle2_results.json, label_vector.json, candidates_top25_per_representation.tsv, permutation_statistics.npz).
- The script refuses to overwrite existing results.
- If the run is interrupted, it is repeated from scratch with identical seeds, and the interruption is reported.

## 8. Deviations from Biology's requirements
- **D1/D5/D6.** A pre-declared grid of 4 k-mer representations plus 2 aggregations is used, with minP, instead of a single operationalisation or in-fold selection. No near-identity families are used: whole-junction similarity is flank-dominated, and central-only clustering adds a radius degree of freedom.
- **D3.** No incidence 1-2 secondary universe, to keep the feature space disjoint from Cycle 1 and from the overdispersed incidence-2 structure.
- **D7.** No length stratification, because that would multiply the features by 7 and thin the counts. Length is handled by the per-junction normalisation, the P4adj covariate (mean length plus C2 PCs that include length bins), C2, and a length-residual descriptive.
- **D10.** "Beyond baseline" is assessed as association after label-free linear adjustment (P4adj), not as a predictive increment, because there is no prediction.
- **D11.** The descriptive co-occurrence of central features with flank compositions, and the near-variant-of-shared check (2.5f), are not implemented. They are left as optional post hoc descriptives.
- **R-P.** The witness grid was extended below 0.05% because power saturated there in the label-free pilot.
- **R-L.** No CV, because there is no prediction.

## 9. Known limitations and validity risks
1. Subset-prevalence signals are poorly detectable; a null does not address them.
2. The power shortcut uses a base-data null; the 3 exact checks agree.
3. P4adj is a linear adjustment with 8 covariates. It could remove true signal correlated with flank composition, or leave non-linear confounding in place.
4. The privateness control uses one mechanism (shared-to-private near-variants). Age, insertion-length or protocol mechanisms were not simulated. C2 is privateness-sensitive.
5. The 4/4 boundary leaves some germline (J or D) residues in long central regions.
6. The motif-space similarity used for the PP/NN/PN decomposition is dominated by dense structure.
7. N0 is mildly conservative (0.038).
8. Data origin and label meaning are unknown, so biology and construction cannot be distinguished.
9. r_align was computed label-free before the freeze, and the joint-reading rule was written knowing its value.
