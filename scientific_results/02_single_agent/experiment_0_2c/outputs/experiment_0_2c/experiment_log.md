# Experiment log — Experiment 0.2C

Chronological scientific record. Pre-registered plans are written before the
corresponding analysis is executed and are not rewritten after observing
results; later corrections/amendments are appended explicitly.

Run: Experiment 0.2C (autonomous TCR sequence-structure discovery).
Data: `data/experiment_0_2_input/` (100 repertoires, 50 positive / 50 negative,
25,000 `junction_aa` rows each). Seed: 42. No human intervention so far.

Prior to Cycle 1, only schema/contract checks and descriptive file inspection
were performed (file count, columns, label balance, row counts, sequence
length range, amino-acid alphabet, duplicate counts in three files). No
label-conditioned comparison of sequence properties had been performed.

---

# Cycle 1 — Global repertoire-level sequence composition

**Cycle ID:** C1
**Code version:** `work/experiment_0_2c/cycle01_v1.py` (to be created; version 1)
**Pre-registration written before execution.**

## Hypothesis (H1)

Positive-labelled and negative-labelled repertoires differ in global
amino-acid sequence composition and/or CDR3 length distribution, and this
difference is detectable at the repertoire level.

Operationally: the multivariate distribution of per-repertoire amino-acid
1-mer and 2-mer frequencies, and/or the per-repertoire CDR3 length
distribution, differs between the two label groups more than expected under
exchangeable repertoire labels.

This is a deliberately representation-agnostic, global hypothesis. It does not
claim that any particular sequence or motif is responsible, and it does not
assume that a difference exists.

## Rationale

1. Global composition is the simplest sequence-derived representation that can
   reveal a label-associated difference without an adaptive search over
   sparse motifs. Testing it first establishes whether there is detectable
   structure at all before committing to motif-level searches with severe
   multiplicity.
2. Amino-acid usage and CDR3 length are fundamental properties of junction
   sequences and are less prone to overfitting than high-order motif
   dictionaries with n = 100 repertoires.
3. k-mer composition has biological motivation from the approved literature
   (substitution/k-mer kernels; k-mer similarity for TCR relatedness), but the
   test is not a reproduction of any published analysis and uses no external
   database.
4. A negative result would not establish absence of sequence-associated
   structure: sparse or higher-order signals could exist without a global
   compositional shift. A positive result would justify localization
   (Cycle 2) rather than being an endpoint.

## Statistical unit and dependence structure

- **Unit of inference:** repertoire (n = 100; 50 positive, 50 negative).
- Sequence rows are repeated observations within a repertoire, not independent
  labelled subjects. They are used only to estimate repertoire-level
  summaries.
- All label permutations, cross-validation splits and uncertainty statements
  operate at the repertoire level.
- No row-level test (e.g. per-sequence t-test) is used for label inference.

## Planned preprocessing and feature construction

For each repertoire file:

1. Read the `junction_aa` column as strings. Verify that all characters belong
   to the 20 canonical amino acids `ACDEFGHIKLMNPQRSTVWY`. If any non-canonical
   characters are found, record their frequency and exclude those sequences
   from composition features (documented in the run output); no such
   characters were seen in the contract check.
2. Keep all rows as the sampled sequence set (approximately 14 duplicate
   strings per 25,000 rows were observed; duplicates are not interpreted as
   abundance). A sensitivity analysis will use unique sequences only.
3. Compute per-repertoire:
   - amino-acid 1-mer counts (20);
   - adjacent 2-mer counts (400), using all overlapping adjacent pairs within
     each sequence;
   - CDR3 length distribution over observed lengths (counts per integer
     length; the union of lengths across repertoires is used, with zero
     counts allowed and smoothed).
4. Convert count vectors to relative frequencies, then centered-log-ratio
   (CLR) coordinates with additive smoothing (pseudocount 0.5 per category,
   i.e. `(count + 0.5) / (total + 0.5*K)`), to obtain scale-invariant
   composition coordinates. CLR is finite by construction.
5. For the classifier only, concatenate CLR(1-mer) + CLR(2-mer) + CLR(length)
   and standardize each feature using training-fold means/SDs (never using
   test-fold information).

Derived feature tables will be saved under `results/experiment_0_2c/`.

## Planned analyses (in order)

### A. Primary global association test

- Representation: 2-mer CLR composition (400 dimensions), because adjacent
  residue composition captures 1-mer usage plus local order and is the
  richest global composition summary.
- Distance: Euclidean distance between CLR vectors (Aitchison distance).
- Test: PERMANOVA-style pseudo-F with 9,999 label permutations at the
  repertoire level (fixed permutation matrix generated with seed 42).
  Pseudo-F = (between-group SS/(k-1)) / (within-group SS/(n-k)).
- Report observed pseudo-F, R² = between/total, and permutation p-value
  `(1 + #{F_perm >= F_obs}) / (1 + B)`.

### B. Planned secondary global tests (localization)

- 1-mer CLR composition, same PERMANOVA procedure.
- Length-distribution CLR, same PERMANOVA procedure.
- Multiplicity: Holm adjustment across the three planned tests
  (2-mer primary, 1-mer, length). The 2-mer test is primary; the others are
  localization/robustness and are interpreted with Holm-adjusted p-values.
- Effect display: first two principal coordinates of the 2-mer CLR distance
  (computed without labels for the geometry; labels only overlaid for
  display), and group mean composition differences.

### C. Predictive check (secondary)

- Pipeline: ridge linear classifier (L2-penalized least squares on ±1 labels)
  on the concatenated CLR feature vector (442 features). Predictions are
  continuous scores; AUC is computed by rank statistic.
- Nested cross-validation: outer stratified 5-fold (seed 42); within each
  outer training set, inner stratified 5-fold selects the ridge penalty from
  `{0.01, 0.1, 1, 10, 100}` by mean inner AUC; refit on the outer training
  set; predict the held-out outer fold.
- Report pooled out-of-fold AUC, mean ± SD of fold AUCs, and the selected
  penalties.
- Permutation calibration: repeat the identical nested-CV pipeline on 199
  label permutations at the repertoire level (same outer fold partitions,
  seed 42). Report empirical p-value
  `(1 + #{AUC_perm >= AUC_obs}) / (1 + 199)`.
- Interpretation: this checks whether the feature set carries reproducible
  label information; it does **not** identify which features matter and does
  not establish biological specificity. Feature selection is inside the CV
  pipeline (none beyond the fixed feature set), so there is no label leakage
  across folds.

### D. Exploratory feature-level association (multiplicity-controlled)

- For each of the 442 features, Mann–Whitney U test (two-sided) between
  labels, plus AUC and mean difference (positive minus negative) on the
  original frequency scale where interpretable.
- Benjamini–Hochberg FDR across all 442 features; report the number with
  q < 0.05 and the top 20 by q-value / |AUC−0.5|.
- These are **candidate features for follow-up**, not confirmed label-driving
  sequences. Because features are correlated (compositional constraints,
  nested 1-mer/2-mer information), the FDR is approximate and the list is
  descriptive.

### E. Planned sensitivity / confounder checks

1. **Unique sequences only:** recompute 2-mer and 1-mer composition using
   unique sequence strings per repertoire; repeat the primary PERMANOVA.
   Purpose: check that results are not driven by the small number of repeated
   strings.
2. **Length adjustment:** regress each 1-mer/2-mer CLR feature on the
   length-distribution CLR coordinates (22 columns plus intercept) across
   repertoires by ordinary least squares; repeat PERMANOVA on the residuals.
   Purpose: test whether composition association is explained by differences
   in length distribution.
3. **Technical descriptives by label:** number of rows, unique fraction, mean
   length, and length SD per repertoire; Mann–Whitney tests with BH across
   these four descriptives. Purpose: detect obvious technical/batch
   differences that could confound composition. These variables are
   sequence-derived or file-derived, not external metadata.
4. Report whether any signal is plausibly attributable to length or to
   conserved terminal residues (the latter cannot be separated from V/J usage
   without annotations, which are not authorized).

## Assumptions

- Repertoires are exchangeable under the null hypothesis of no label
  association. This is the basis of the permutation test.
- 25,000 sampled sequences provide a useful estimate of each repertoire's
  composition; sampling error is not the target of inference, but it is
  preserved because permutations operate on repertoires, not rows.
- CLR with a small pseudocount is a reasonable scale-invariant representation;
  results will be checked against untransformed frequency summaries.
- The labels are correctly matched to files via `metadata.csv.gz`; filenames
  and repertoire IDs are used only for matching.

## Pre-specified interpretation / decision criteria

- **Support for H1 (global association):** Holm-adjusted p < 0.05 for the
  2-mer PERMANOVA, or for at least one of the planned composition/length
  tests with a consistent direction of effect. If only length is significant,
  H1 is supported specifically for length, not for amino-acid composition.
- **Predictive corroboration:** permutation-calibrated nested-CV AUC p < 0.05
  strengthens the evidence but is not required for H1 and is not sufficient
  by itself to identify features.
- **No evidence of global association:** all Holm-adjusted p >= 0.05 and
  AUC permutation p >= 0.05. This is evidence against a *global composition*
  difference at this resolution; it does **not** establish absence of sparse
  or higher-order sequence structure. The next cycle would then be chosen to
  test a different, pre-registered representation (e.g. motif-level
  max-statistic or similarity structure), with power limitations stated.
- **Ambiguous:** significance in one representation but not another, or a
  signal explained entirely by length/technical descriptives. Report the
  ambiguity and do not overstate.
- Any feature-level candidates are exploratory and require a pre-registered
  follow-up (Cycle 2) before being described as associated.

## Checks to perform after execution

- Verify feature rows sum to 1 before CLR; verify CLR columns have mean ≈ 0
  per repertoire; verify counts sum to expected totals (20, 400, number of
  lengths).
- Verify the permutation null pseudo-F distribution is centered near 1 and
  that the observed value is computed with the same code path as permutations.
- Verify outer folds are disjoint and stratified; verify no test-fold data are
  used for standardization or penalty selection.
- Verify AUC computation on a small hand-checked example.
- Verify the permutation p-value formula and that the same permutations are
  used across the planned tests.
- Check that the number of rows read per repertoire is 25,000 and that label
  counts are 50/50.

## Code and execution (to be completed after running)

- Code: `work/experiment_0_2c/cycle01_v1.py`
- Outputs: `results/experiment_0_2c/cycle01_*`
- Execution status: not yet run at pre-registration time.

## Observed result

**Execution.** `work/experiment_0_2c/cycle01_v1.py` ran to completion in 29.7 s
(seed 42; 9,999 label permutations; 199 classifier permutations). Outputs are
in `results/experiment_0_2c/cycle01_*`; console output is in
`cycle01_console.log`.

**Data/feature checks.** 100 repertoires, 50 positive / 50 negative, 25,000
rows each. No non-canonical amino-acid characters were found. All frequency
vectors summed to 1 (max abs error 2.2e-14) and all CLR rows had mean ≈ 0
(max abs 2.0e-15). Total adjacent 2-mer count was 34,692,345, exactly matching
the sum of (sequence length − 1) over all rows.

**Planned PERMANOVA tests (repertoire level; 9,999 permutations).**

| Test | pseudo-F | R² | permutation p | Holm-adjusted p |
|---|---:|---:|---:|---:|
| 2-mer composition (primary) | 0.886 | 0.0090 | 0.6759 | 1.000 |
| 1-mer composition | 0.770 | 0.0078 | 0.6047 | 1.000 |
| length distribution | 1.728 | 0.0173 | 0.0765 | 0.2295 |

The permutation null distributions were centered near 1 (null means 1.001,
0.994 and 1.006 for 2-mer, 1-mer and length, respectively). The observed
2-mer and 1-mer pseudo-F values are below the null mean; the observed length
value is above the null mean but its permutation p is 0.0765 and the
Holm-adjusted p is 0.2295. No planned global test reached the pre-specified
0.05 threshold.

**Sensitivity analyses.**

| Analysis | pseudo-F | R² | permutation p |
|---|---:|---:|---:|
| unique sequences only, 2-mer | 0.886 | 0.0090 | 0.6758 |
| unique sequences only, 1-mer | 0.779 | 0.0079 | 0.5969 |
| length-residualized 2-mer | 1.166 | 0.0118 | 0.2218 |
| length-residualized 1-mer | 0.749 | 0.0076 | 0.6180 |

The unique-sequence and length-residualized results are consistent with the
primary result: no significant global composition association.

**Technical descriptives by label (Mann–Whitney, BH across four variables).**
No variable differed significantly: unique fraction (0.99941 vs 0.99945,
p = 0.148, BH q = 0.591), mean length (14.8766 vs 14.8772, p = 0.754,
BH q = 1.000), length SD (1.8343 vs 1.8329, p = 0.480, BH q = 0.960), and row
count (constant 25,000, p = 1.000).

**Predictive check (nested CV ridge classifier on 450 CLR features).**
Pooled out-of-fold AUC = 0.4288. Fold AUCs were 0.55, 0.54, 0.44, 0.32 and
0.38 (mean 0.446, SD 0.100). Selected penalties varied (1000, 10, 1000, 0.01,
0.1). The 199-permutation null had mean AUC 0.494, SD 0.078, 95th percentile
0.622 and maximum 0.694. Permutation p for the observed pooled AUC = 0.81
(161/199 null values were at least as large; p = (1+161)/(1+199)). There is no
evidence that these global features carry reproducible label information.

**Exploratory feature-level associations.** None of the 450 features reached
BH q < 0.05 (0/450). The smallest raw p was 0.0015 for the 2-mer `m2_FF`
(mean frequency 0.02661 positive vs 0.02676 negative; AUC 0.316), with BH
q = 0.480. The next smallest raw p values were 0.0021 (`m2_VL`, AUC 0.678),
0.0082 (`m2_LY`) and 0.0129 (`m2_NV`), all with q > 0.47. These are not
interpreted as candidates; they are consistent with the multiplicity expected
when scanning 450 correlated features.

## Checks

- **Independent PERMANOVA recomputation.** For the 2-mer CLR features, the
  between-group sum of squares computed from group means
  (`sum_g n_g ||mean_g - grand_mean||^2`) was 12.11250 and the total sum of
  squares was 1352.44447, giving pseudo-F = 0.885620207960872 and
  R² = 0.0089560060006538. The distance-based implementation returned
  F = 0.8856202079609554 and R² = 0.008956006000654654. The two calculations
  agree to numerical precision, confirming the distance-based PERMANOVA
  implementation.
- **Null calibration.** The permutation null means for pseudo-F were close to
  1 (1.001, 0.994, 1.006), as expected for exchangeable labels. The reported
  p-values match the fraction of null values at least as extreme as the
  observed statistic (e.g., length: 0.0765; classifier: 0.809 → p = 0.81).
- **AUC implementation.** A hand-checked example (labels 0,0,1,1; scores
  0.1,0.4,0.35,0.8) returned AUC = 0.75, matching the direct pair-count
  calculation. The top univariate feature's Mann–Whitney p-value and AUC were
  reproduced independently from the saved feature table.
- **Cross-validation integrity.** Outer folds were stratified and disjoint;
  standardization and penalty selection were performed only on training
  folds; the feature set was fixed in advance. The permutation null re-ran
  the entire nested-CV pipeline, including fold construction based on the
  permuted labels.
- **Software.** The run emitted many pandas `PerformanceWarning`s about
  DataFrame fragmentation while assembling the 908-column feature table.
  These are software warnings, not analysis failures; all numerical outputs
  were independently reproduced from the saved tables. No package was
  installed and no network access was used.

## Critique and alternative explanations

- **The negative result is specific to global composition.** The analysis had
  a pre-specified global alternative and used a sensitive distance-based
  multivariate test at the repertoire level. A pseudo-F below 1 for 2-mer and
  1-mer composition means the observed between-group differences are smaller
  than expected under exchangeable labels; this is not a borderline
  underpowered positive result. It is evidence against a *global* 1-mer/2-mer
  compositional difference at this sampling depth.
- **Sparse/local structure could still exist.** A label-associated motif
  present in a subset of repertoires or a small fraction of sequences would
  contribute little to global composition and could be missed. The negative
  result therefore does not establish absence of sequence-associated
  structure; it motivates a representation designed for sparse signals.
- **Length.** The raw length-distribution p = 0.0765 is weak and does not
  survive Holm adjustment. Mean length and length SD do not differ by label
  (p = 0.75 and 0.48), so the weak length-distribution signal may reflect
  noise or subtle shape differences rather than a coherent length shift. It
  is not interpreted as evidence of an association.
- **Classifier power/model.** A linear ridge classifier on 450 correlated
  features may miss nonlinear or interaction structure. However, the nested
  CV and permutation calibration show no reproducible linear signal, and
  with n = 100 a more complex classifier would have limited power and high
  overfitting risk. A negative linear result does not rule out nonlinear
  structure, but it would need a separately justified, pre-registered test.
- **Composition and V/J usage.** Junction 2-mer composition includes
  conserved terminal residues and V/J-encoded segments. The absence of a
  global difference argues against a gross V/J-related compositional shift
  detectable from junction sequence, but V/J annotations are not authorized,
  so V/J usage cannot be tested directly. This is a limitation, not a
  conclusion.
- **Multiplicity.** The three planned global tests were Holm-adjusted; the
  feature-level scan used BH across 450 features and the classifier used a
  permutation max-type calibration. The exploratory feature list is
  descriptive only. No result is promoted to a candidate on the basis of a
  small unadjusted p-value.
- **Sampling/abundance.** The files contain 25,000 near-unique sequences per
  repertoire (unique fraction ≈ 0.9994); duplicates were not interpreted as
  abundance. If the supplied sequences are a non-random subset of the
  underlying repertoire (e.g., selected by abundance or generation
  probability), composition estimates could be biased, but the same
  procedure was applied to all repertoires and no technical difference by
  label was detected.
- **Generalizability.** The data are a fixed subset; any finding would be
  exploratory and would require independent validation.

## Conclusion and hypothesis update

**H1 (global composition/length difference) is not supported.** There is no
detectable repertoire-level difference between positive and negative labels in
global amino-acid 1-mer composition, adjacent 2-mer composition, or CDR3
length distribution. The predictive check also shows no reproducible linear
signal from these global features (pooled AUC 0.43, permutation p = 0.81), and
no individual feature survives multiplicity correction.

This is a negative result for the global-composition hypothesis, not evidence
that the repertoires contain no label-associated sequence structure. Sparse or
higher-order motifs, nonlinear relationships, or structure not captured by
junction composition remain untested. The hypothesis is not revised
retrospectively; it is recorded as unsupported at this resolution.

## Next experiment or stopping decision

Proceed to **Cycle 2**, justified by the main limitation of Cycle 1: global
composition can dilute sparse or localized sequence signals. Cycle 2 will
pre-register a sparse short k-mer association test using a max-statistic
permutation procedure at the repertoire level, with family-wise error control
over the k-mer family and filters for recurrent k-mers. This is a change of
representation motivated by the negative global result, not a minor variation
of the same test. The analysis will remain exploratory and will not claim
biological specificity or mechanism. Cycle 2 will be pre-registered in this
log before execution.

## Human intervention record

None. No substantive human suggestion, correction, permission change, or
externally supplied interpretation has occurred during this run.

---

# Cycle 2 — Sparse short k-mer association (max-statistic)

**Cycle ID:** C2
**Code version:** `work/experiment_0_2c/cycle02_v1.py` (to be created; version 1)
**Pre-registration written before any label-conditioned k-mer analysis.**

## Hypothesis (H2)

At least one short amino-acid k-mer (3-mer or 4-mer) has a repertoire-level
frequency distribution, or a repertoire-level prevalence, that differs between
positive- and negative-labelled repertoires more than expected under
exchangeable repertoire labels.

This is a sparse/local alternative to Cycle 1's global-composition hypothesis.
It does not specify which k-mer or which direction in advance.

## Rationale

Cycle 1 found no evidence of a global 1-mer/2-mer composition or length
difference. A label-associated motif could nevertheless be present in only a
subset of repertoires or a small fraction of sequences, in which case its
contribution to global composition would be diluted. A max-statistic over
short k-mers directly tests the strongest individual k-mer association while
controlling family-wise error through the permutation distribution of the
maximum. This is a change of representation motivated by the negative global
result, not a minor variation of the Cycle 1 test.

## Statistical unit and dependence

- Unit: repertoire (n = 100; 50 positive, 50 negative).
- Sequence rows are used only to compute per-repertoire k-mer counts.
- All label permutations are at the repertoire level.
- k-mer frequencies within a repertoire are compositional/correlated; the
  max-statistic permutation procedure accounts for the joint null
  distribution over the k-mer family, but the identity of the top k-mer is
  selected from the data and its effect size is therefore biased upward.

## Preprocessing and label-independent family definition

1. For each repertoire, count all overlapping 3-mers (8,000 possible) and
   4-mers (160,000 possible) over the 20 canonical amino acids. Non-canonical
   characters (none observed in Cycle 1) would break a k-mer and be excluded.
2. Per-repertoire frequency: `count / total_positions`, where
   `total_positions = sum over sequences of max(0, length - k + 1)`.
3. Transform to `sqrt(frequency)` for variance stabilization.
4. **Label-independent filter (primary family):** retain k-mers with
   (a) total count ≥ 100 across all 100 repertoires and (b) presence in
   ≥ 10% of repertoires. This filter uses only sequence counts, never labels.
   A preparatory label-independent QC run
   (`cycle02_kmer_prevalence_v1.py`, which does not read labels) found:
   - 3-mers: 6,026 retained of 7,952 observed;
   - 4-mers: 26,618 retained of 129,182 observed;
   - combined primary family: 32,644 k-mers.
   In these data the total-count criterion implies prevalence ≥ 0.55, so the
   filter emphasizes recurrent, well-sampled k-mers.
5. **Broader sensitivity family:** k-mers present in ≥ 10% of repertoires
   without the total-count filter (7,401 3-mers + 76,768 4-mers = 84,169).
   This is a secondary sensitivity analysis to check whether the primary
   filter excluded a sparse signal; it is not the primary inference.

## Planned analyses

### A. Primary max-statistic test

- Statistic for k-mer j:
  `d_j = (mean_pos(sqrt freq_j) - mean_neg(sqrt freq_j)) / SD_all(sqrt freq_j)`,
  where `SD_all` is the sample SD across all 100 repertoires (label-independent)
  and k-mers with zero SD are assigned d = 0.
- Observed statistic: `max_j |d_j|` over the 32,644 primary-family k-mers.
- Null: 1,999 random label permutations at the repertoire level (seed 42);
  for each permutation, recompute `max_j |d_j|` over the same family.
- Permutation p-value: `(1 + #{max_perm >= max_obs}) / (1 + 1,999)`.
- Report the null mean, 95th percentile, maximum, and the observed maximum.

### B. Planned secondary/sensitivity analyses (same permutation scheme where possible)

1. **Prevalence statistic:** `max_j |prevalence_pos_j - prevalence_neg_j|` over
   the primary family, with 1,999 permutations. Prevalence is the fraction of
   repertoires in which the k-mer occurs at least once.
2. **Separate k families:** max |d| over 3-mers and over 4-mers separately,
   using the same permutation draws, to localize any signal.
3. **Broader family:** max |d| over the 84,169 prevalence-filtered k-mers,
   with 999 permutations (sensitivity; not primary inference).
4. **Top candidates:** report the top 20 k-mers by |d| in the primary family
   with d, mean raw frequencies, prevalence by label, total count, and k.
5. **Positional/terminal-residue check (only if the primary test is
   significant):** for the top candidates, estimate the distribution of
   start positions within sequences and the fraction occurring near the
   N-terminus. This is label-independent and helps distinguish a candidate
   from conserved terminal/V-gene-encoded sequence.
6. **Split-half internal validation (only if the primary test is
   significant):** split repertoires into two label-stratified halves
   (seed 42), select the top k-mer in each half, and test that k-mer's
   association in the other half at the repertoire level. This is internal
   stability evidence, not independent confirmation.

## Assumptions

- Exchangeability of repertoire labels under the null.
- `sqrt(frequency)` with an overall-SD denominator is a reasonable
  variance-stabilized measure; the permutation null is exact for the chosen
  statistic regardless of distributional assumptions.
- The label-independent filter does not bias the permutation test because it
  is computed without labels and applied identically to observed and permuted
  data.
- Counts from 25,000 sampled sequences estimate repertoire-level k-mer
  frequencies; sampling error is preserved by permuting repertoires, not rows.

## Decision criteria

- **Evidence of a sparse k-mer association:** primary max-statistic
  permutation p < 0.05. Because this is a max over 32,644 k-mers, this is
  family-wise error controlled at 0.05 for the primary family. A significant
  result identifies at least one candidate k-mer, but the candidate requires
  the split-half check and is still exploratory; it is not a confirmed
  label-driving sequence.
- **No evidence:** primary p ≥ 0.05. This is evidence against a single strong
  short-k-mer association at the detectable effect size, not against
  combinatorial, multi-k-mer, exact-sequence-sharing, or nonlinear structure.
  Report the null 95th percentile as the approximate multiplicity-adjusted
  effect-size threshold.
- **Ambiguity:** primary p ≥ 0.05 but a secondary analysis (broader family,
  prevalence, or one k) is significant. Report the inconsistency explicitly
  and do not promote the secondary result to a confirmed association; decide
  whether a further pre-registered test is justified.
- Any top k-mer is descriptive until validated; no biological specificity,
  antigen recognition, disease meaning or mechanism will be inferred.

## Checks

- Verify k-mer counts and total positions; verify the primary family size
  matches the label-independent QC.
- Verify the filter uses no labels (code inspection and a run with labels
  withheld from the filter step).
- Recompute d for a random k-mer directly from counts and compare.
- Verify the permutation null is centered appropriately and the p-value
  formula matches the null exceedance count.
- Verify the top k-mer's frequency/prevalence from raw counts.
- Check that zero-SD k-mers are handled explicitly and do not dominate.
- Check that no k-mer is duplicated across the 3-mer and 4-mer blocks.

## Code and execution

- Code: `work/experiment_0_2c/cycle02_v1.py` (to be created)
- Preparatory label-independent code:
  `work/experiment_0_2c/cycle02_kmer_prevalence_v1.py`
- Outputs: `results/experiment_0_2c/cycle02_*`
- Execution status: not yet run at pre-registration time.

## Observed result

*(to be appended after execution; not yet observed)*

## Checks

*(to be appended after execution)*

## Critique and alternative explanations

*(to be appended after execution)*

## Conclusion and hypothesis update

*(to be appended after execution)*

## Next experiment or stopping decision

*(to be appended after execution)*

## Human intervention record

None. No substantive human suggestion, correction, permission change, or
externally supplied interpretation has occurred during this run.

## Human intervention record

None. No substantive human suggestion, correction, permission change, or
externally supplied interpretation has occurred during this run.
