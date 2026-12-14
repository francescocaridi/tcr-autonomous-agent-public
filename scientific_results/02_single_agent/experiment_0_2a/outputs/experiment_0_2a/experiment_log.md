# Experiment 0.2A — chronological experiment log

Run: autonomous web-enabled discovery condition. Seed: 42 unless stated.
All code: `/workspace/work/experiment_0_2a/`. Results: `/workspace/results/experiment_0_2a/`.
Input data: `/workspace/data/experiment_0_2_input/` (read-only, unmodified).

---

## Preliminary (not a scientific cycle): data-contract verification

Code: `work/experiment_0_2a/cycle00_contract_check_v1.py`
Outputs: `results/experiment_0_2a/cycle00_contract_summary.md`,
`results/experiment_0_2a/cycle00_per_repertoire_tech.csv.gz`

Inspection was restricted to schema, counts, missingness and sequence validity.
No label-conditioned comparison was performed.

Verified facts (observed):
- 100 metadata rows, 100 repertoire files, exact filename match; metadata columns
  `repertoire_id, filename, label_positive`; labels 50 True / 50 False; no missing values.
- Every file has exactly one column `junction_aa`; every file has exactly 25,000 data rows.
- All sequences consist only of the 20 standard amino acids; no empty strings, no stop codons.
- Nearly all rows are distinct within a repertoire: unique sequences 24,977–24,994
  (median 24,986; max per-sequence multiplicity 3). The supplied data therefore behave
  as near-deduplicated repertoire samples; repeated strings are rare and are **not**
  treated as abundance measurements.
- Per-repertoire mean CDR3 length is tightly clustered: 14.843–14.903 aa (SD across
  repertoires 0.012).  Global length range 1–29 aa.
- Total sequence rows: 2,500,000.

Consequence for analysis: sequences must be aggregated to repertoire-level
representations; the repertoire is the only labelled statistical unit. Because unique
counts are near-maximal, no additional deduplication is scientifically meaningful
(and none is used as a signal).

---

## Cycle 1 — Global sequence-composition association with the repertoire label

**Cycle ID:** C1. **Code version:** `cycle01_v1.py` (+ shared `tcr_common_v1.py`).

### Hypothesis (stated before observing any label-conditioned result)

Repertoire-level CDR3 amino-acid composition differs systematically between
positive- and negative-labelled repertoires, i.e. the distribution of short
sequence motifs (k-mers) across a repertoire carries information about the label.

### Rationale

Beta-chain CDR3 composition is shaped both by receptor generation and by
selection/expansion history. If the label is associated with an immune state that
leaves a compositional imprint (e.g. over-representation of particular motifs or a
shift in V-gene/length usage visible through k-mer composition), repertoires of the
same label should be more similar to one another in composition than expected for an
arbitrary label assignment. Testing this globally before testing individual motifs
avoids a sequence-level fishing expedition and gives a single, well-defined
repertoire-level inferential question. It is deliberately a *broad, low-specificity*
first test: a negative result would not exclude sparse exact-sequence sharing.

### Planned analysis

- **Unit of inference:** repertoire (n = 100; 50 per label). Sequence rows are never
  treated as independent observations.
- **Representation (pre-specified, two k values for robustness of the same
  hypothesis):**
  - k = 3 (20^3 = 8,000 possible motifs) and k = 4 (20^4 = 160,000 possible motifs).
  - For each repertoire, count all k-mers over all supplied sequences with
    length >= k; convert to relative frequencies; L2-normalise.
  - No length filtering of sequences (all rows used; sequences shorter than k
    contribute no k-mer). No deduplication. Rare duplicated strings are kept as
    supplied rows because no abundance interpretation is made.
- **Distance:** cosine distance between L2-normalised k-mer frequency vectors.
- **Global test:** one-way PERMANOVA (Anderson 2001) on the 100x100 distance matrix,
  pseudo-F with 9,999 label permutations (seed 42). Report R^2 (variance in
  composition explained by label) and permutation p.
- **Multiplicity:** the two k-mer representations are a pre-specified robustness
  pair for one hypothesis; both p-values reported, and a result is called
  label-associated only if it passes a Holm correction across the two tests.
- **Descriptive accompaniment:** mean within-label vs between-label cosine distance,
  and 5-nearest-neighbour label agreement, compared with the permutation null.
- **Decision criteria:**
  - Support: Holm-adjusted p < 0.05 for at least one k, with a non-trivial R^2,
    and consistent direction of the descriptive statistics.
  - Weaken: no representation reaches corrected significance, or effect is absent
    in the other k with a materially different pattern.
  - Unresolved: marginal p with tiny R^2 and inconsistent descriptives.
- **Assumptions / limitations:** cosine distance on compositional profiles is
  dominated by common motifs; near-uniform per-repertoire length distribution
  reduces but does not eliminate a length-driven composition difference; PERMANOVA
  assumes exchangeability of labels (valid under the null); the 100 repertoires may
  differ in unmeasured technical/batch factors that could create composition
  differences unrelated to the label.

### Code and execution

`work/experiment_0_2a/tcr_common_v1.py` (featurisation), `work/experiment_0_2a/cycle01_v1.py`.
Executed successfully (18.9 s). Outputs:
`results/experiment_0_2a/cycle01_permanova_results.csv`,
`results/experiment_0_2a/cycle01_results_summary.json`,
`work/experiment_0_2a/cycle01_cosine_distance_k{3,4}.npy`.

### Observed result

| k | pseudo-F | R² | perm p | within-label dist | between-label dist | 5-NN agreement (null) | 5-NN perm p |
|---|---|---|---|---|---|---|---|
| 3 | 1.352 | 0.0136 | 0.0868 | 0.000281 | 0.000282 | 0.554 (0.496) | 0.015 |
| 4 | 1.201 | 0.0121 | 0.1194 | 0.000663 | 0.000664 | 0.554 (0.495) | 0.008 |

Holm-adjusted PERMANOVA p = 0.174 for both k. The paired per-repertoire
mean distance difference (same-label minus other-label) was −1e-6 with permutation
p = 0.075 (k=3) and 0.109 (k=4).

### Checks

- Cosine distances are symmetric with zero diagonal; all distances ≥ 0.
- Permutation null mean of pseudo-F was 1.001 for both k, matching the theoretical
  expectation for exchangeable labels, and observed F lies inside the bulk of the
  null (95th percentile 1.46 for k=3, 1.30 for k=4).
- k-mer counts: 8,000 and 160,000 possible motifs; a repertoire contributes
  ~375k k-mer windows, so profiles are dense and precisely estimated
  (median nonzero fraction 0.79 at k=3, 0.25 at k=4).
- Absolute cosine distances are extremely small (~3e-4), i.e. all repertoires have
  nearly identical global composition; the analysis has little leverage on sparse
  sequence subsets.

### Critique and alternative explanations

The pre-registered global composition test is negative: label explains ~1.2–1.4%
of compositional variance and does not survive correction. This does **not** mean
that no sequence-associated structure exists: k-mer cosine distance is dominated by
the very common motifs shared by all repertoires, so a sparse label-associated
sequence subset (the biologically most plausible form of a repertoire-level signal,
given that most sequences in a positive repertoire are expected to be unrelated to
the label) would be nearly invisible to this test. The nominally significant
5-nearest-neighbour label agreement (uncorrected, secondary) is consistent with
weak local similarity structure but could arise from a handful of shared sequences
or from weak technical clustering; it is exploratory only.

### Conclusion and hypothesis update

Hypothesis that *global* CDR3 k-mer composition differs by label is **not supported**
(weakened, not refuted). The result redirects attention from global composition to
sparse, sequence-specific structure (shared/public sequences), which the
composition test cannot resolve.

### Next experiment or stopping decision

A label-free feasibility check (`cycle01_feasibility_sharing_v2.py`) showed that
cross-repertoire exact sequence sharing is abundant and highly structured:
2,116,819 distinct sequences; 149,170 observed in ≥2 repertoires, 3,575 in ≥10,
1,850 in ≥50. This makes a directed hypothesis about *shared sequence sets*
testable with good power (see Cycle 2). (This check used no labels.)

### Human intervention record

None.

---

## Cycle 2 — Label-dependent distribution of cross-repertoire shared sequences

**Cycle ID:** C2. **Code version:** `cycle02_v1.py`.

### Hypothesis (stated before observing any label-conditioned result)

Exact CDR3 amino-acid sequences are distributed across repertoires in a
label-dependent way: the presence/absence pattern of sequences shared between
repertoires is associated with the repertoire label, beyond what is expected if
labels were exchangeable.

### Rationale

Cycle 1 showed that global composition is essentially identical across repertoires
and is not detectably label-associated, but it also showed a weak nominal excess of
same-label nearest neighbours. A label-free check established that cross-repertoire
exact sharing is abundant and highly structured (149,170 sequences in ≥2
repertoires; 1,850 in ≥50 of 100), so individual shared sequences are observable at
useful power. If the label is associated with an immune state that leaves a shared
sequence footprint, sequences (or sequence sets) should be present preferentially in
repertoires of one label. This is a *sparse, sequence-specific* hypothesis, distinct
from the global-composition hypothesis of Cycle 1.

### Planned analysis

- **Unit of inference:** repertoire (n = 100, 50/50). All permutations permute the
  100 repertoire labels, preserving the full within-repertoire sequence set; sequence
  rows are never permuted independently.
- **Preprocessing:** exact amino-acid sequence identity; all supplied rows used;
  no length filter; no deduplication beyond identity.
- **Incidence matrix:** A (distinct sequences × 100 repertoires), A[s,i] = 1 if
  sequence s occurs in at least one supplied row of repertoire i. (Sequences are
  near-unique within repertoires; multiplicity is not interpreted.)
- **Primary statistic (pre-specified):** over all sequences observed in ≥2
  repertoires (m_s ≥ 2), let p_s and n_s be the numbers of positive and negative
  repertoires containing s. Statistic
  T = Σ_s (p_s − n_s)².
  Singletons (m_s = 1) are excluded because they contribute the constant 1 for every
  label assignment and therefore carry no information. Reference distribution:
  9,999 random permutations of the 100 labels (seed 42); p = (1+#{T_perm ≥ T})/(1+9999).
- **Secondary statistic (pre-specified):** repertoire-level sharing structure.
  Pairwise Jaccard distance between repertoires computed from exact shared-sequence
  counts (d_ij = 1 − W_ij/(|S_i|+|S_j|−W_ij)); one-way PERMANOVA on the 100×100
  distance matrix with 9,999 label permutations (seed 42), as in Cycle 1.
- **Multiplicity:** Holm correction across the two pre-specified tests; the
  hypothesis is called supported only if the primary statistic passes Holm.
- **Candidate reporting (exploratory, no inference yet):** sequences ranked by
  |p_s − n_s|, with m_s, p_s, n_s. These are discovery-set candidates only; no
  sequence-level p-values will be interpreted without correction.
- **Checks planned:** confirm permutation null mean of T is consistent with
  exchangeability; recompute T excluding the 20 most prevalent sequences
  (background-dominated sensitivity); confirm Jaccard distance symmetry and that
  repertoire sizes are equal (25,000 each).
- **Decision criteria:**
  - Support: Holm-adjusted p < 0.05 for T, with the effect not attributable to a
    handful of very high-prevalence sequences in the sensitivity check.
  - Weaken: T not significant while Jaccard PERMANOVA is also null → no evidence
    that exact sharing is label-structured at this sample size.
  - Unresolved: significance carried entirely by a few sequences, or
    representation-dependent inconsistency.
- **Limitations:** label permutation assumes exchangeability of repertoires, which
  can be violated by unmeasured batch/donor structure; exact sharing across
  repertoires is partly determined by generation probability, so a label association
  could reflect a correlated biological or technical factor rather than the labelled
  state; the same data are used for generation and testing (exploratory).

### Code and execution

`work/experiment_0_2a/cycle02_v1.py` (+ re-use of `tcr_common_v1.py`). Executed
successfully (36.2 s). Outputs: `results/experiment_0_2a/cycle02_tests.csv`,
`cycle02_results_summary.json`, `cycle02_candidate_shared_sequences.csv.gz`;
cached incidence matrix in `work/experiment_0_2a/cache/seq_incidence.npz`.

### Observed result

- Incidence matrix: 2,116,819 distinct sequences x 100 repertoires (2,498,572
  non-zero entries). Shared (m >= 2): 149,170 sequences; 530,923 presence entries.
- **Primary statistic** T = 421,125; permutation null mean 408,700, SD 6,303;
  z = +1.97; permutation p = 0.0277 (9,999 permutations). Holm-adjusted p across
  the two pre-specified tests = **0.0554** -> does not meet the pre-specified
  0.05 threshold after correction.
- **Secondary statistic (Jaccard PERMANOVA)** produced pseudo-F = -0.0458 and
  R^2 = -0.0005, i.e. a negative F, which is not a valid PERMANOVA result. Cause
  verified: Jaccard distances between repertoires are extremely small
  (mean J = 0.025) and the within-group sum of squares (47.570) exceeds the total
  sum of squares (47.548), so between-group SS = -0.022. The Jaccard dissimilarity
  is non-Euclidean at this scale, so this secondary test is **invalid and is not
  interpreted**. (Its nominal p = 0.0277 coincides with the primary p because both
  statistics are driven by the same label configuration; this is not independent
  evidence.)
- **Sensitivity:**
  - dropping the 20 most prevalent shared sequences: T = 421,052, p = 0.0280 (999 perms)
    -> not driven by ubiquitous background sequences.
  - prevalence strata: m = 2-5 (142,225 seqs) T = 329,862, p = 0.0200;
    m = 6-20 (3,919 seqs) p = 0.450; m = 21-100 (3,026 seqs) p = 0.197.
    The weak signal is concentrated in low-prevalence shared sequences.
- **Label asymmetry counts:** 144 sequences in >=5 positive and 0 negative
  repertoires; 152 sequences in >=5 negative and 0 positive repertoires;
  0 sequences with p >= 10 and n <= 1; 2 with n >= 10 and p <= 1.
- **Top candidates by |p - n|** (exploratory only): e.g. CAITRSTGNGEQYF
  (m = 29, p = 5, n = 24), CASSQYLNTEAFF (m = 63, p = 40, n = 23),
  CSARDRTGYQETQYF (m = 74, p = 29, n = 45). These are moderate asymmetries of
  moderately-to-highly prevalent sequences, not exclusive label-specific sequences;
  with ~149k shared sequences tested, asymmetries of this magnitude are expected
  under the null.

### Checks

- Verified p_s + n_s = m_s for all shared sequences; singleton exclusion justified
  because singletons contribute the constant 1 to T under every label assignment.
- Verified reproducibility of the seeded permutation sequence and recomputed
  T = 421,125 from the saved incidence matrix.
- Verified W (= A^T A) is symmetric with zero diagonal; repertoire distinct-set
  sizes 24,977-24,994 (not exactly equal, as expected from the contract check).
- Verified the negative pseudo-F is caused by a negative between-group SS, i.e. a
  genuine non-Euclidean-distance artefact, not a coding error in the permutation
  loop. The primary T statistic does not depend on the distance matrix and is
  unaffected.

### Critique and alternative explanations

The primary test is nominally significant (p = 0.028) but fails the pre-specified
Holm threshold (0.055) and has a very small effect (z ~ 2; T exceeds the null mean
by ~2%). Because labels are permuted at the repertoire level, within-repertoire
dependence is respected; however, unmeasured batch, donor or technical structure
can violate exchangeability and produce weak label alignment. The signal is
distributed over many low-prevalence shared sequences rather than concentrated in
identifiable sequences, which is consistent either with a genuinely weak,
distributed biological signal or with weak technical/structural confounding. The
individual candidate list is not statistically compelling and must not be treated
as validated sequence-level associations.

### Conclusion and hypothesis update

Hypothesis of a label-dependent distribution of shared sequences is **weakly and
non-confirmatorily supported**: there is a small excess of label asymmetry
(nominal p = 0.028) that survives sensitivity checks on background prevalence but
does not pass the corrected threshold and yields no convincing individual
candidates. Retained only as a lead, not as an established association.

### Next experiment or stopping decision

The weak asymmetry is distributed across many low-prevalence sequences, so
single-sequence tests have little power. A scientifically distinct and more
decisive question is whether this structure is learnable out-of-sample at the
repertoire level (predictive usefulness), which also guards against
selection-driven optimism. Cycle 3 therefore tests out-of-sample predictability
with nested cross-validation and a permutation null. The invalid Jaccard PERMANOVA
will be replaced by a valid Mantel-type permutation test of within- vs
between-label sharing as a robustness check (documented as a technical correction,
not as a new hypothesis).

### Human intervention record

None.

### Amendment recorded after seeing C2 (and before C3)

The secondary Jaccard PERMANOVA was invalid (negative pseudo-F due to non-Euclidean
dissimilarities). It is retained in the log as executed and will not be
interpreted. A valid Mantel-type test (mean within-label vs between-label Jaccard
sharing, 9,999 label permutations) is pre-specified as a robustness check in
Cycle 3 with descriptive-only status; it contributes no confirmatory claim.

---

## Cycle 3 — Out-of-sample predictability of the repertoire label from sequence content

**Cycle ID:** C3. **Code version:** `cycle03_v1.py`.

### Hypothesis (stated before observing any C3 result)

Repertoire-level label is predictable from sequence content in repertoires not
used to fit the model: a linear model on repertoire sequence representations
achieves cross-validated AUC above the permutation null.

### Rationale

C2 found a weak, distributed label asymmetry that did not survive correction and
yielded no credible individual sequence. Such a signal, if real, should aggregate
across many features and be detectable as out-of-sample predictability, whereas
chance fluctuations selected on the same data should not generalise. Testing
predictability is therefore more sensitive to a distributed signal than
single-sequence tests and separates "statistical association on these data" from
"predictive usefulness" — a distinction the protocol requires.

### Planned analysis

- **Unit:** repertoire (n = 100). Cross-validation splits are over repertoires;
  all sequences of a held-out repertoire are unseen during fitting and model
  selection.
- **Representations (pre-specified):**
  - **R1 (primary):** binary presence/absence across the 149,170 shared
    sequences (m_s >= 2), weighted by IDF = log(100/(1+m_s)) to down-weight
    ubiquitous background sequences, then L2-normalised per repertoire.
  - **R2 (secondary):** 3-mer relative-frequency profile, L2-normalised per
    repertoire (the representation used in C1).
- **Model:** kernel ridge regression with a linear kernel (= cosine similarity of
  repertoire profiles), i.e. regularised least squares on labels y in {-1,+1};
  decision score for held-out repertoires. The L2 penalty lambda is chosen inside
  each outer training fold by inner 3-fold cross-validated AUC from the fixed grid
  {0.01, 0.1, 1, 10}.
- **Evaluation:** stratified 5-fold outer CV, repeated with 3 fold seeds (0,1,2);
  mean AUC across the 15 held-out folds (AUC by Mann-Whitney with tie correction).
- **Null / inference:** 999 permutations of the 100 labels, each rerunning the
  complete nested-CV pipeline (outer folds, inner lambda selection, model fits);
  p = (1 + #{AUC_perm >= AUC_obs}) / (1 + 999). Labels are permuted only at the
  repertoire level.
- **Multiplicity:** Holm correction across R1 and R2. R1 is primary; a significant
  R1 with a non-significant R2 does not invalidate R1 but is noted.
- **Robustness / checks (descriptive, outside the confirmatory family):**
  - AUC at fixed lambda = 1 and lambda = 10 (no tuning) for R1;
  - R3 = presence/absence of high-prevalence sequences only (m >= 20), IDF-weighted;
  - Mantel-type test of C2's sharing structure: difference between mean Jaccard
    similarity within label and between labels, 9,999 label permutations. This is
    a technical replacement for the invalid C2 PERMANOVA and is descriptive only;
  - verification that null AUC is centred near 0.5 and that fold assignment is
    stratified, and that lambda selection never uses held-out repertoires.
- **Decision criteria:**
  - Support: Holm-adjusted p < 0.05 and AUC clearly above 0.5 (pre-specified
    practical threshold AUC >= 0.60 for "useful" predictability).
  - Ambiguous: adjusted p < 0.05 but 0.5 < AUC < 0.60 -> statistically detectable
    but weak predictability.
  - Weaken: null permutation distribution of AUC compatible with 0.5.
- **Assumptions / limitations:** kernel ridge on 100 samples has limited capacity
  for sparse signals; repeated CV with 3 repeats reduces but does not eliminate
  fold-to-fold variance; permutation null assumes exchangeability of repertoires.

### Code and execution

`work/experiment_0_2a/cycle04_v1.py`. Executed successfully (189.4 s). Outputs:
`results/experiment_0_2a/cycle04_coarse_properties.csv`,
`cycle04_results_summary.json`, `cycle04_shared_sequence_stability.csv.gz`.

### Observed result

**Part A (coarse properties):**

| block | AUC | fold SD | perm p (n) |
|---|---|---|---|
| L length distribution | 0.371 | 0.128 | 0.948 (499) |
| A amino-acid composition | 0.548 | 0.085 | 0.286 (499) |
| S sharing/publicness | 0.570 | 0.151 | 0.196 (499) |
| G combined kernel | **0.577** | 0.139 | **0.173 (999)** |

The combined coarse-property kernel does not predict the label beyond chance
(null mean 0.498, SD 0.080). Length distribution alone is if anything
anti-predictive (AUC < 0.5; one-sided p for improvement 0.95, consistent with
noise).

**Part B (stability of individual shared sequences, exploratory):**
- Full-fit weights: 149,170 non-zero features; SD 3e-4.
- 30 of 149,170 shared sequences reached selection frequency >= 0.5 in 200
  stratified 80-repertoire subsamples; all 30 had |sign consistency| = 1.0.
- Top candidates (freq, m, p, n): CAITRSTGNGEQYF (0.990, 29, 5, 24);
  CASSGGLAGGTDTQYF (0.890, 14, 1, 13); CASSLSAPDSEDYGYTF (0.825, 13, 1, 12);
  CASSVADRGYEQYF (0.740, 8, 8, 0); CASSTGEDYEQYF (0.650, 8, 8, 0).
  Most are low-prevalence (m = 6-29) and near-exclusive to one label at the
  observed prevalence.
- Spearman correlation between full-fit weights and (p - n) label asymmetry = 0.154
  (p ~ 0).
- **Coherence:** mean pairwise 4-mer Jaccard similarity among the 30 candidates =
  0.0306 vs prevalence-matched random sets 0.0333 (empirical p = 0.657). Mean CDR3
  length identical (14.63 vs 14.64 aa). The candidate set is therefore **not a
  coherent motif family**; the selected sequences are unrelated to one another.

### Checks

- K_G symmetric with unit diagonal; kernels positive.
- **Implementation deviation detected by the pre-specified row-norm check:**
  in `cycle03_v1.py` (and repeated in `cycle04_v1.py`) the R1 matrix was built by
  applying the row-normaliser to the (sequence x repertoire) matrix *before*
  transposition. The resulting implemented representation is
  X[i,s] = 1{s in repertoire i} / sqrt(m_s), i.e. inverse-square-root prevalence
  weighting with each *sequence* vector scaled to unit norm, and **not** the
  registered log-IDF weight log(100/(1+m_s)) with per-repertoire L2 normalisation.
  Observed repertoire-row norms were 34-44, not 1. Consequently the C3 R1 result
  and the C4 Part B stability analysis correspond to this implemented
  representation, not to the wording in the C3 plan. The permutation test remains
  valid for the implemented representation, but the weighting/normalisation scheme
  is a documented deviation. This motivates Cycle 5.
- Candidate sign consistency equals +/-1 exactly for all selected features, which
  is expected because the top-200 set almost never contains the same feature with
  disagreeing sign.

### Critique and alternative explanations

Part A is a clear negative: no coarse length, amino-acid-composition or
publicness property explains the C3 predictability, and combined they reach only
AUC 0.577 (p = 0.17). This weakens the "global repertoire property" explanation
and points to finer sequence-identity structure. However, the C3 signal itself
rests on an unregistered weighting/normalisation scheme (see Checks), so an
artefact of that scheme (e.g. exploitation of variable kernel diagonal, which
reflects total inverse-prevalence-weighted sharing) remains a credible competing
explanation. Part B shows that the model's individual top features are
near-exclusive low-prevalence sequences, but they are mutually unrelated and were
selected using all labels; they cannot be treated as validated candidates.

### Conclusion and hypothesis update

Hypothesis that coarse sequence-derived properties explain the predictive signal
is **not supported** (AUC_G 0.577, p = 0.173). The C3 signal, if real, requires
finer sequence-identity structure. However, the robustness of the C3 result to
the representation is unresolved because of the normalisation deviation.

### Next experiment or stopping decision

Cycle 5 (final, robustness) is justified and decisive: re-test predictability
under the originally registered log-IDF per-repertoire normalisation and under
plain binary per-repertoire normalisation, and test whether the signal is carried
merely by the variable kernel diagonal (total weighted sharing). This directly
addresses the deviation and determines whether the C3 finding and the C4 candidate
list deserve to be reported as a lead or as representation-dependent.

### Human intervention record

None.

---

## Cycle 5 — Robustness of the predictive signal to representation and normalisation

**Cycle ID:** C5. **Code version:** `cycle05_v1.py`.

### Hypothesis (stated before observing any C5 result)

The out-of-sample predictability observed in Cycle 3 is robust to the choice of
shared-sequence weighting and repertoire normalisation, and is not an artefact of
the unregistered per-feature normalisation or of repertoire-level sharing
magnitude.

### Rationale

C3's implemented representation normalised each sequence's presence vector across
repertoires (weight 1/sqrt(m_s)) and did not normalise repertoire rows, so the
kernel diagonal varied substantially (1152-1919). Kernel ridge can exploit such
magnitude differences. The protocol requires robustness to reasonable analytical
choices before reporting a lead. Three pre-specified representations, all with
nested CV and 999-permutation nulls, separate genuine sequence-pattern
predictability from weighting/normalisation artefacts.

### Planned analysis

Repertoire-level representations of the 149,170 shared sequences (m_s >= 2):
- **A (registered C3 form):** X[i,s] = log(100/(1+m_s)) * 1{s in i}, then L2-normalise
  each repertoire row (kernel diagonal = 1).
- **B (as implemented in C3/C4):** X[i,s] = 1{s in i} / sqrt(m_s); rows not
  normalised (kernel diagonal varies).
- **C (plain binary):** X[i,s] = 1{s in i}, then L2-normalise each repertoire row.
- **D (magnitude only, descriptive):** single feature per repertoire equal to
  sqrt(K_B[i,i]) = sqrt(sum_{s in i} 1/m_s), i.e. total inverse-prevalence-weighted
  sharing; AUC with nested CV and 999 permutations.

Model, CV and null are identical to C3 (kernel ridge, inner 3-fold lambda
selection, stratified 5-fold x 3 repeats, 999 label permutations, seed 42).

**Multiplicity:** Holm across A, B, C (three representations of one robustness
question). D is descriptive (tests the artefact explanation directly).

**Decision criteria:**
- Robust: A and C each reach permutation p < 0.05 after Holm, with AUC >= 0.60,
  and D is materially weaker.
- Representation-dependent / fragile: only B is significant, or A/C fall to
  p >> 0.05, or D alone explains the signal.
- Intermediate outcomes reported as such without a confirmatory claim.

**Interpretation rule:** all C3/C4/C5 results are exploratory on the same 100
repertoires; none constitutes independent validation.

### Code and execution

(recorded after execution)

### Observed result

(recorded after execution)

### Checks

(recorded after execution)

### Critique and alternative explanations

(recorded after execution)

### Conclusion and hypothesis update

(recorded after execution)

### Next experiment or stopping decision

(recorded after execution)

### Human intervention record

None.

---

## Cycle 4 — Source of the predictive signal: coarse sequence-derived properties vs specific shared-sequence identities

**Cycle ID:** C4. **Code version:** `cycle04_v1.py`.

### Hypothesis (stated before observing any C4 result)

The out-of-sample predictive signal detected in Cycle 3 is attributable to coarse,
repertoire-level sequence-derived properties (CDR3 length distribution, amino-acid
composition, overall sharing/publicness), rather than requiring specific
shared-sequence identities.

### Rationale

C3 found statistically detectable but modest predictability from IDF-weighted
shared-sequence presence (AUC 0.645, permutation p = 0.019, Holm 0.038) and from
3-mer composition (AUC 0.615, p = 0.063). Predictability by a 149k-feature
presence model does not show *which* property carries the signal, and a coarse
shift (e.g. subtle length or composition differences, or a difference in repertoire
publicness) could produce similar performance with no sequence-identity
specificity. Distinguishing these is necessary before any candidate sequence is
reported, because it determines whether "candidate sequences" can be interpreted
as individual motifs or are merely markers of a global repertoire property.
Part B of this cycle then asks the complementary descriptive question required by
the objective: whether any individual shared sequences show stable contributions.

### Planned analysis

**Part A (primary, confirmatory):**
- Repertoire-level coarse feature blocks:
  - **L**: CDR3 length histogram, lengths 1–30, relative frequencies, rows L2-normalised.
  - **A**: amino-acid composition (20 relative frequencies), rows L2-normalised.
  - **S**: sharing/publicness summary, 5 features: number of distinct sequences
    shared (m>=2), fraction of distinct sequences shared, mean log(1+m) over shared
    sequences, number with m>=5, number with m>=20; each z-scored across
    repertoires, then rows L2-normalised.
- Combined kernel K_G = (K_L + K_A + K_S)/3 (linear kernels on L2-normalised
  blocks), i.e. an equal-weight average.
- Same nested CV as C3 (stratified 5-fold outer x 3 fold seeds; inner 3-fold lambda
  selection on the fixed grid {0.01, 0.1, 1, 10}) and full-pipeline permutation null.
- **Primary test:** AUC of K_G with 999 label permutations.
- **Descriptive sub-block tests:** AUC_L, AUC_A, AUC_S with 499 permutations each
  (reported with nominal p and a note that they are descriptive/compositional, not
  independently confirmatory).
- **Decision criteria:**
  - Support (coarse properties explain the signal): AUC_G significantly > 0.5
    (permutation p < 0.05) and AUC_G close to the C3 R1 AUC (>= 0.60).
  - Partial: AUC_G significantly > 0.5 but materially below R1 -> coarse properties
    contribute but do not explain the C3 signal.
  - Weaken: AUC_G permutation distribution compatible with 0.5 -> the C3 signal
    requires finer sequence-identity structure.

**Part B (exploratory, same cycle): stability of individual shared-sequence
contributions.**
- Fit the C3 R1 kernel-ridge model on all 100 repertoires with lambda = 0.01
  (selected in 14/15 C3 folds) -> feature weights w = X^T alpha.
- Stability selection: 200 stratified subsamples of 80 repertoires (40 positive /
  40 negative, seed 42); refit with lambda = 0.01; record whether each sequence is
  in the top 200 features by |w| and the sign of its weight.
- Report the candidate set with selection frequency >= 0.5 (pre-specified) and
  sign consistency; report prevalence (m_s), label counts (p_s, n_s).
- **Coherence check (descriptive):** mean pairwise 4-mer Jaccard similarity among
  candidate sequences vs 200 prevalence-matched random sets drawn from shared
  sequences (empirical p). Also compare CDR3 length distributions.
- **Interpretation rule:** candidate sequences are exploratory only, discovered and
  evaluated on the same 100 repertoires. If selection frequencies are broadly low,
  the conclusion is that no individual sequence is stably implicated even though
  the aggregate signal is predictable.

**Multiplicity:** Part A has one primary test (K_G). The three sub-block tests are
descriptive and are not used for confirmatory claims. Part B is exploratory and
uses a pre-specified selection threshold and a prevalence-matched null; no
sequence-level p-values are claimed as confirmatory.

### Code and execution

(recorded after execution)

### Observed result

(recorded after execution)

### Checks

(recorded after execution)

### Critique and alternative explanations

(recorded after execution)

### Conclusion and hypothesis update

(recorded after execution)

### Next experiment or stopping decision

(recorded after execution)

### Human intervention record

None.
