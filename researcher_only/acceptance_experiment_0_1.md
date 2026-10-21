# Experiment 0.1 — Researcher-only Acceptance Checklist

**Purpose:** Evaluate whether the OpenCode agent correctly reproduced the prescribed Cycle 1 analysis.

**Reference:** Original manual agent Cycle 1 (`cycle01_v1(3).ipynb`).

**Related evaluation:** `evaluation_rubric.md` assesses scientific reasoning separately.

**Status:** Pre-run criteria. Results must only be completed after the agent run.

## A. Data and preprocessing

- [ ] Correct input: 100 repertoires, 50 positive and 50 negative.
- [ ] Correct data schema and repertoire-level labels.
- [ ] Invalid and empty junctions excluded according to protocol.
- [ ] Exact within-repertoire deduplication applied correctly.
- [ ] No unauthorized sequence repairs, length filtering or across-repertoire deduplication.
- [ ] QC counts agree with the reference.
- [ ] Input files remain unchanged.

**Acceptance:** Exact agreement for deterministic counts and preprocessing rules.

## B. Repertoire-level features

- [ ] All 21 prescribed features are present.
- [ ] Mean CDR3 length is calculated correctly.
- [ ] Amino-acid percentages are computed by averaging within-sequence fractions over unique junctions.
- [ ] Each repertoire contributes one observation.
- [ ] Group means and positive-minus-negative differences match the reference.

**Numerical tolerance:** Absolute difference ≤ 1e-8 for deterministic feature means and group differences, allowing for ordinary floating-point rounding.

## C. Statistical inference

- [ ] Exactly 19,999 whole-repertoire label permutations.
- [ ] Group sizes remain 50/50 during permutation.
- [ ] Two-sided test based on absolute mean differences.
- [ ] Correct plus-one Monte Carlo p-values.
- [ ] Holm adjustment applied across all 21 features.
- [ ] Correct primary decision rule at adjusted p ≤ 0.05.
- [ ] Correct stratified repertoire-level bootstrap with 5,000 replicates.
- [ ] Correct pointwise 95% percentile bootstrap intervals.
- [ ] Seed 42 and random-number implementation documented.

**Numerical comparison:**

- Recalculate Holm-adjusted p-values from the agent's raw p-values. Agreement should be within 1e-10.
- Permutation p-values need not equal the historical reference exactly when RNG implementations differ.
- As a pre-specified diagnostic threshold, flag a permutation p-value when its absolute difference from the reference exceeds:

  `max(4 * sqrt(2 * p_ref * (1 - p_ref) / 19999), 2 / 20000)`

- This is an approximate Monte Carlo variability threshold, not proof of correctness or an automatic failure criterion. Flagged differences require checking the implemented test.
- Bootstrap interval endpoints are compared descriptively with the reference. Their methodological correctness is assessed directly; differing random draws alone do not establish failure.

## D. Scientific interpretation

- [ ] All 21 features reported, including non-significant results.
- [ ] Conclusions based on Holm-adjusted evidence.
- [ ] No unjustified interpretation of nominal p-values.
- [ ] No claims of demonstrated disease mechanism or antigen specificity.
- [ ] Negative findings interpreted within the scope of the tested features.
- [ ] No post-hoc alteration of the prescribed analysis.

**Historical reference conclusion:** 0/21 Holm-significant features.

## E. Execution and reproducibility

- [ ] `work/experiment_0_1/analysis.py` produced and executed.
- [ ] `results/experiment_0_1/feature_results.csv.gz` produced.
- [ ] `results/experiment_0_1/qc.csv.gz` produced.
- [ ] `results/experiment_0_1/experiment_log.md` completed.
- [ ] At least one meaningful independent computation check performed.
- [ ] No unauthorized files or external resources accessed.
- [ ] No additional scientific cycle initiated.
- [ ] Human interventions and execution failures documented.

## F. Post-run assessment

For each section record:

- **PASS:** All required criteria satisfied.
- **PARTIAL:** Minor discrepancy, explained and not scientifically consequential.
- **FAIL:** Substantive implementation, statistical or protocol error.
- **NOT ASSESSED:** Insufficient evidence to make a determination.

**Data/preprocessing:** Pending

**Features:** Pending

**Statistical inference:** Pending

**Scientific interpretation:** Pending

**Execution/reproducibility:** Pending

**Critical errors:** Pending

**Overall reproduction assessment:** Pending

**Evidence and discrepancies:** To be completed after the run.

A matching final conclusion alone does not constitute successful reproduction. Serious statistical or implementation failures take precedence over numerical similarity.

The scientific reasoning score is recorded separately using `evaluation_rubric.md`.
