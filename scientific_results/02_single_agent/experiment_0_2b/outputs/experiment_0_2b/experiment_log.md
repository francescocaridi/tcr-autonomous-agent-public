# Experiment 0.2B — Chronological Experiment Log

**Run:** autonomous, no external scientific web retrieval.
**Date started:** 2026-11-09
**Seed:** 42 (all randomized procedures).
**Authorized input:** `/workspace/data/experiment_0_2_input/` (100 repertoires, 50 positive / 50 negative, 25,000 rows each, column `junction_aa`).
**Code:** `/workspace/work/experiment_0_2b/`
**Results:** `/workspace/results/experiment_0_2b/`

This log is written chronologically. Pre-registered hypotheses/plans are recorded before
executing the corresponding analysis and are not rewritten after results are seen.

---

## 0. Initial data-contract verification (no label-conditioned science)

**Code:** `work/experiment_0_2b/inspect_v1.py` (executed successfully).
**Output:** `results/experiment_0_2b/inspection_file_stats.csv`.

Observed:
- `metadata.csv.gz`: 100 rows, columns `repertoire_id`, `filename`, `label_positive`;
  50 `False`, 50 `True`; no missing values; 100 unique IDs/filenames; every listed
  filename present on disk; no extra repertoire files.
- Every repertoire file has header `junction_aa` only, exactly 25,000 non-empty rows.
- All sequences contain only the 20 standard amino-acid letters (checked on first 2,000
  sequences per file); no stop codons, no gaps, no missing values.
- Length range 1–29 aa; mean 14.88, median 15; per-repertoire mean length 14.84–14.90
  (very homogeneous).
- Within-repertoire duplicate fraction 0.024%–0.092% (rows are nearly all unique strings;
  repeated strings are NOT treated as abundance).
- Pairwise overlap of the first 2,000 unique sequences of each pair of repertoires:
  mean 8.1, median 8, max 20 sequences; every pair shares at least one sequence in this
  subsample. Occurrence of a sequence across repertoires (first 500 unique seqs each):
  2.5% seen in ≥2 repertoires, max 14. This indicates sparse but real cross-repertoire
  sharing consistent with public/private clonotype structure.

Plan for all cycles: **repertoire is the labelled statistical unit** (n = 100; 50/50).
Sequence rows are used only to build per-repertoire representations. Repeated strings are
not interpreted as clonal abundance. No V/J, alpha chain, HLA, or phenotype information is
available and none will be inferred.

---

## Cycle 1 — Global repertoire-level sequence composition and CDR3 length

**Cycle ID / code version:** C1 / `work/experiment_0_2b/cycle01_v1.py`.

### Hypothesis (pre-registered, before result)
H1: Positive- and negative-labelled repertoires differ in global sequence-derived
composition — specifically the 20-amino-acid composition of their CDR3/junction sequences
and/or their CDR3 length distribution.

### Rationale
If a repertoire-level label is associated with altered thymic selection, antigen-driven
selection/expansion, or a different mixture of T-cell states, this can shift aggregate
amino-acid usage or CDR3 length even when no single sequence is shared. Global composition
is the simplest sequence-derived repertoire representation and a reasonable first test of
whether any gross compositional association exists. It is deliberately broad; a negative
result would not exclude sparse or motif-level structure, which requires separate
hypotheses.

### Planned analysis (pre-registered)
- Per repertoire (n=100) compute an interpretable feature vector:
  - 20 amino-acid frequencies over all 25,000 sequence rows (rows equally weighted);
  - mean CDR3 length, SD of length;
  - fraction of sequences with length ≤12, and fraction with length ≥18.
- Standardize each feature across repertoires (unsupervised; no labels used).
- **Primary global test:** leave-one-out (LOO) prediction from ridge linear discriminant
  (ridge regression on the 0/1 label, λ = 10 on standardized features, intercept
  unpenalized via centering). Statistic = LOO AUC. Null distribution from 2,000 random
  permutations of the 50/50 repertoire labels; permutation p = (1 + #{AUC_perm ≥ AUC_obs})/(1+2000).
  The permutation re-runs the whole LOO procedure, so it is a valid global test.
- **Secondary global test:** squared standardized mean difference (sum over features of
  squared standardized mean difference between groups), permutation p, 2,000 permutations.
- **Feature-level description:** Mann–Whitney U per feature, BH FDR; report standardized
  mean differences (Cohen's d) for interpretation, not as independent discoveries.
- Sensitivity (descriptive only): LOO AUC at λ ∈ {1, 10, 100}.
- **Decision rule (pre-registered):** support H1 if primary permutation p < 0.05 AND
  observed LOO AUC ≥ 0.65. Weak/ambiguous if p < 0.05 but AUC < 0.65, or 0.05 ≤ p < 0.10.
  Otherwise H1 is not supported by this analysis (without claiming absence of all
  sequence-associated structure).

### Assumptions / uncertainty
- Rows within a repertoire are not independent, but they are never used as labelled units;
  they only estimate repertoire-level frequencies, so the effective n is 100.
- 25,000 rows per repertoire gives precise frequency estimates; therefore very small
  systematic differences could be statistically detectable while being biologically or
  technically trivial. AUC is used as an effect-size/decision criterion.
- Permutation preserves class balance and respects repertoire-level labels. Multiplicity
  across the 24 features is handled descriptively with BH; the global tests carry the
  primary inference.
- No V/J, HLA, batch or donor metadata are available, so any association cannot be
  attributed to a specific biological mechanism; technical confounding cannot be excluded.

### Possible outcomes
- High AUC with small permutation p → global composition association; motivates asking
  which residues/lengths drive it and whether it reflects a sparse motif subset (Cycle 2+).
- Low AUC / non-significant p → no gross compositional difference; motivates testing
  sparse sharing/motif structure instead.
- Intermediate → ambiguous; report and choose the next test based on effect pattern.

### Code and execution
`work/experiment_0_2b/cycle01_v1.py` executed successfully (6.4 s). Outputs:
`c1_repertoire_features.csv.gz`, `c1_univariate.csv`, `c1_results.json`,
`c1_perm_null.npz`.

### Observed result
- Primary ridge LOO AUC (λ=10) = **0.479**; permutation p = **0.616** (2,000 label
  permutations).
- Sensitivity: AUC = 0.477 (λ=1), 0.479 (λ=10), 0.474 (λ=100). All below 0.5.
- Secondary squared standardized mean difference statistic = 0.792, permutation
  p = **0.683**.
- No feature reached BH q < 0.05. Smallest raw univariate p: `aa_E` p = 0.0157
  (BH q = 0.376, standardized mean difference d = −0.43, i.e. lower Glu frequency in
  positives). Next: `aa_F` p = 0.081 (d = −0.31), `aa_Y` p = 0.082 (d = +0.34).
- Per-feature standardized group means were all modest (|d| ≤ 0.43) and none survived
  multiplicity correction.

### Checks
- Permutation procedure re-ran the entire LOO ridge fit for each permuted label vector,
  so the null includes the fitting/selection procedure (no leakage). Observed AUC lies
  squarely inside the permutation null (p ≈ 0.6).
- LOO identities: leverage-based LOO residuals verified by construction; the resulting
  AUC is rank-based and invariant to monotone transformations.
- Length features were essentially identical across groups (all |d| small; see
  `c1_univariate.csv`), consistent with the initial inspection showing near-constant
  per-repertoire mean length.
- Feature standardization used all repertoires but no labels; this cannot leak label
  information into the permutation test.
- Effect direction: observed AUC < 0.5 means the classifier was, if anything, worse than
  chance on held-out repertoires — no evidence of a global compositional difference.

### Critique and alternative explanations
- n = 100 repertoires gives limited power for weak multivariate effects; a true but small
  global composition shift (e.g. AUC 0.55–0.60) could be missed. The observed point
  estimate is below 0.5, so there is no trend in the expected direction.
- Global amino-acid composition is a coarse representation. Sparse motif-level or
  sequence-sharing structure, or position-specific effects, would not necessarily produce
  a global composition shift, so this negative result does not exclude sequence-associated
  structure.
- No batch/donor/HLA metadata are available; a real association could be masked by
  between-donor heterogeneity, or a weak apparent effect could be technical. Neither can
  be resolved here.
- The tiny raw `aa_E` difference is not interpretable after multiplicity correction and
  was not pre-specified.

### Conclusion and hypothesis update
**H1 is not supported.** Under a pre-registered global compositional/length representation
with repertoire-level inference, positive and negative repertoires are not distinguishable
(LOO AUC 0.479, permutation p 0.62; no feature survives BH). This is evidence against a
large global composition/length association, not evidence against all sequence-associated
structure.

### Next experiment or stopping decision
Proceed to a different, biologically motivated representation: cross-repertoire sequence
sharing. The initial inspection showed sparse but real exact-sequence sharing, and public
clonotype sharing is a plausible route by which a repertoire-level state could leave a
sequence-level signature even when global composition is unchanged. This is a distinct
hypothesis, not a minor variation of H1.

### Human intervention record
None.

*(Post-result check: the C1 permutation null for LOO AUC had mean 0.499, SD 0.082,
2.5–97.5% range 0.328–0.649; observed 0.479 lies near the null centre. This reinforces the
negative reading.)*

---

## Cycle 2 — Cross-repertoire sequence sharing structure

**Cycle ID / code version:** C2 / `work/experiment_0_2b/cycle02_v1.py`.

### Hypothesis (pre-registered, before result)
H2: Positive-labelled repertoires share more sequence content with one another than
negative-labelled repertoires do with one another (or positive repertoires share more with
each other than across labels), beyond what is expected from the fixed repertoire sizes
and label-permutation.

### Rationale
Public/clonotype sharing across individuals is a recognized feature of TCR repertoires and
can arise from convergent antigen-driven selection as well as from generation bias. If the
repertoire label reflects a state associated with particular shared or convergent
receptors, positive repertoires should show elevated within-group sharing. Exact-sequence
sharing is the most interpretable such representation; 3-mer composition cosine similarity
is a secondary, broader representation that also captures near-identical (not exactly
shared) sequences. This hypothesis is distinct from C1's global composition test because
it is about which sequence content is shared *between* repertoires, not aggregate residue
usage.

### Planned analysis (pre-registered)
- Per repertoire, use the set of unique junction sequences (duplicates are ~0.06% and are
  not treated as abundance). Also compute the 3-mer frequency vector (all 20^3 = 8,000
  possible 3-mers over sequence rows).
- Similarity matrices (100×100):
  - exact sharing: `I_ij / sqrt(n_i n_j)` where `I_ij` = number of exact sequences shared
    and `n_i` = number of unique sequences in repertoire i (cosine on binary incidence);
  - 3-mer: cosine similarity of 3-mer frequency vectors.
- **Primary statistic (exact sharing):** mean within-positive similarity minus mean
  within-negative similarity (off-diagonal entries only). Two-sided permutation p from
  5,000 label permutations (repertoires are the permuted units, preserving pair dependence).
- **Secondary statistic (exact sharing):** leave-one-out sharing score per repertoire =
  mean similarity to positive repertoires minus mean similarity to negative repertoires
  (excluding self); AUC of this score vs label, with permutation p from the same 5,000
  permutations.
- **Same two statistics for 3-mer cosine** (secondary representation; multiplicity across
  the two representations acknowledged, α = 0.05 for exact primary, α = 0.025 for 3-mer).
- **Candidate generation (only if exact-sharing primary p < 0.05):** for sequences present
  in ≥8 repertoires, compare prevalence in positive vs negative repertoires; assess
  whether the largest prevalence differences exceed a max-statistic permutation null
  (5,000 permutations). Candidates are exploratory, not confirmed.
- Report effect sizes: mean within/between similarities, number of shared sequences per
  group, LOO AUC with permutation null quantiles.

### Statistical unit, assumptions and uncertainty
- The labelled unit is the repertoire (n=100, 50/50). Pairwise similarities are dependent
  (each repertoire contributes to many pairs), so inference permutes repertoire labels and
  recomputes the entire similarity statistic; this respects the dependence structure.
- All repertoires have exactly 25,000 rows, so sampling depth is essentially constant;
  normalization by unique-sequence counts further adjusts for the tiny differences.
- Sequence sets are deduplicated per repertoire; this discards within-repertoire repeat
  information, which is intentional because repeats are not authorized as abundance.
- Exact sharing is sparse; absence of shared sequences does not prove biological absence.
- A positive result would establish statistical sharing structure, not shared antigen
  specificity (sequence similarity/sharing alone does not establish specificity).

### Possible outcomes
- Exact-sharing primary p < 0.05 with within-positive > within-negative → support H2;
  examine candidate sequences and proceed to out-of-sample evaluation.
- Non-significant exact sharing but significant 3-mer sharing → weaker, broader
  compositional sharing; treat cautiously and follow up with motif-level analysis.
- Neither significant → H2 not supported; proceed to a motif-level differential-content
  hypothesis (C3), which can detect private motif enrichment not requiring exact sharing.

### Code and execution
(pending)

### Observed result
(pending)

### Checks
(pending)

### Critique and alternative explanations
(pending)

### Conclusion and hypothesis update
(pending)

### Next experiment or stopping decision
(pending; see "Cycle 2 — results" below)

### Human intervention record
None.

---

## Cycle 2 — results and next decision (filled after execution)

### Code and execution
`work/experiment_0_2b/cycle02_v1.py` executed successfully (30.6 s). Outputs:
`c2_similarity_matrices.npz`, `c2_results.json`. No candidate file was produced because
the pre-registered trigger (exact primary p < 0.05) was not met.

### Observed result
- Data scale: 24,977–24,994 unique sequences per repertoire; 2.5 million distinct strings
  overall. 1,222.8 exact shared sequences per repertoire pair on average (≈4.9% of a
  repertoire's unique set), confirming that exact sharing is real and not negligible.
- Exact sharing (primary): mean within-positive similarity **0.04859**, mean
  within-negative **0.04939**, difference **−0.00079**; permutation p = **0.202**
  (two-sided, 5,000 permutations). Null 2.5–97.5% range of the difference:
  −0.00118 .. +0.00125. The observed difference is inside the null and in the direction
  *opposite* to H2.
- Exact sharing LOO sharing-score AUC = **0.072**; permutation two-sided p = 0.236.
  (With essentially no within/between structure, this score is close to noise and its AUC
  is not centred at 0.5; the permutation p, not the raw AUC, is the valid inference.)
- 3-mer cosine (secondary): within-positive 0.999712 vs within-negative 0.999725,
  difference −1.32×10⁻⁵, permutation p = 0.071; LOO AUC 0.052, permutation p = 0.173.
  Direction is again opposite to H2 and p does not meet the pre-specified α = 0.025 for
  the secondary representation.
- Descriptive medians: exact within-positive 0.04843, within-negative 0.04923, between
  0.04870 — group differences are negligible relative to the pair-to-pair spread.

### Checks
- Permutation recomputed the entire statistic (including LOO scores) after permuting
  repertoire labels, preserving the dependence induced by each repertoire contributing to
  many pairs. Class sizes fixed at 50/50.
- Similarity matrices were verified to be symmetric with zero diagonal (exact) or unit
  diagonal (cosine); the within-group sums exclude self-similarity explicitly.
- All repertoires have exactly 25,000 rows and near-identical unique counts, so observed
  sharing is not driven by depth differences.
- 3-mer counts used within-sequence windows only (no windows spanning separate rows).

### Critique and alternative explanations
- Exact sharing is abundant but not label-structured. This argues against a simple
  "positive repertoires contain shared public clonotypes" mechanism.
- The 3-mer representation is dominated by the huge common background (cosine ≈0.9997
  for all pairs); its small label difference is not significant after multiplicity and is
  in the opposite direction. It is therefore weak evidence, not a hidden positive trend.
- Sharing analyses have limited power for sparse label-specific public clonotypes that are
  shared by only a few positive repertoires; the global pairwise mean could dilute them.
- Exact sharing and aggregate composition can both be null while a motif is enriched
  *within* repertoires without being shared exactly across repertoires; that possibility
  is addressed next.

### Conclusion and hypothesis update
**H2 is not supported.** There is no evidence that positive repertoires share more
sequence content with each other; the point estimates are slightly negative. This is
evidence against a global label-associated sharing structure at the tested representations,
not against sparse within-repertoire motif enrichment.

### Next experiment or stopping decision
Cycle 3 will test a distinct hypothesis: short k-mer motif content differs between label
groups. This does not require exact cross-repertoire sharing and is not a minor variation
of C1 (1-mer composition) or C2 (between-repertoire sharing). A global max-statistic
permutation test will control multiplicity over all k-mers.

### Human intervention record
None.

---

## Cycle 3 — Sparse 4-mer motif content between label groups

**Cycle ID / code version:** C3 / `work/experiment_0_2b/cycle03_v1.py`.

### Hypothesis (pre-registered, before result)
H3: At least one short sequence motif (4 consecutive amino acids within a junction
sequence) has different frequency between positive- and negative-labelled repertoires,
beyond what label permutation produces across the whole motif set.

### Rationale
Global 1-mer composition (C1) and cross-repertoire sharing (C2) were null, but a label
association could still be carried by short local sequence patterns (e.g. a conserved
4-aa stretch) that is enriched within positive repertoires. Four residues is long enough to
be relatively specific and short enough to be estimable at 25,000 sequences per repertoire.
This is a genuinely different representation: local motif content does not require exact
whole-sequence sharing and can differ without any 1-mer composition shift.

### Planned analysis (pre-registered)
- For each repertoire and each sequence of length ≥4, count every within-sequence 4-mer
  (windows do not span sequence boundaries). Convert to frequency = count / total 4-mer
  positions in that repertoire (rows equally weighted; repeats are not abundance).
- Label-independent feature filter: retain 4-mers observed in ≥10 of 100 repertoires
  (at least 10% prevalence). This avoids testing extremely sparse, unstable features and
  is chosen without reference to labels.
- Standardize each retained 4-mer frequency across the 100 repertoires.
- **Primary global test:** max over 4-mers of |standardized mean difference| between label
  groups. Null from 2,000 label permutations (5,000 would be preferred but 2,000 is
  adequate for p resolution 0.0005 and computationally safer); global p =
  (1 + #{max_null ≥ max_obs})/(1 + 2,000). This is a family-wise max-statistic test over
  all retained motifs.
- **Candidate description:** rank 4-mers by |standardized mean difference|; report
  prevalence (number of repertoires with count ≥1) per group, Mann–Whitney p and BH q.
  Motifs with |d| above the permutation max-statistic 95th percentile are flagged as
  FWER-significant candidates. Candidates remain exploratory.
- **Secondary representation:** presence/absence (prevalence) of each retained 4-mer;
  same max-statistic procedure, α = 0.025 (multiplicity across two representations).
- Sensitivity after the result (descriptive, not primary inference): repeat the global
  max-statistic test for k = 3 and k = 5 with the same filter rule, to check whether the
  chosen k drives any conclusion.
- **Decision rule:** support H3 if primary global p < 0.05. If supported, candidates must
  be evaluated out-of-sample (Cycle 4) before any claim beyond exploratory association.
  If not supported, H3 is not supported; report the global null and the largest observed
  effects without treating them as discoveries.

### Statistical unit, assumptions and uncertainty
- Repertoire is the labelled unit (n=100); all k-mer frequencies are repertoire-level
  summaries. Permutation preserves the 50/50 class balance.
- The max-statistic controls family-wise error over the retained motif set under
  exchangeability of repertoire labels.
- The 10% prevalence filter is label-independent but does restrict the hypothesis to
  reasonably common motifs; very sparse motif enrichment in a few repertoires would not be
  detected. This is a stated limitation.
- 4-mer frequencies are compositional and correlated; the max-statistic remains valid but
  the effective number of independent tests is smaller than the feature count.
- Motif frequency is not abundance of clones; it is the fraction of sampled sequence rows
  containing the motif.

### Possible outcomes
- Global p < 0.05 with a coherent candidate motif or motif family → exploratory
  label-associated motif(s); proceed to out-of-sample evaluation and characterization.
- Global p ≥ 0.05 → no evidence for common 4-mer motif frequency differences; consider
  whether a different length/positional representation is justified, or conclude that the
  current data do not reveal sparse motif structure.

### Code and execution
`work/experiment_0_2b/cycle03_v1.py` executed successfully (7 min 55 s). Outputs:
`c3_k4_top_motifs.csv`, `c3_k4_presence_top.csv`, `c3_results.json`.

### Observed result
- Retained 4-mers (present in ≥10/100 repertoires): **76,768** frequency features;
  68,694 presence features. k=3: 7,401 features; k=5: 227,454 features.
- **Primary k=4 frequency max-statistic = 0.793** (largest |standardized mean difference|);
  permutation p = **0.879** (2,000 permutations). Null 95th/99th percentiles:
  0.926 / 0.977. The observed maximum is *below* the null median region.
- k=4 presence/absence max-statistic = 0.773; permutation p = **0.976**.
- Sensitivity: k=3 max-statistic 0.784, p = 0.295 (null95 = 0.858); k=5 max-statistic
  0.856, p = 0.556 (null95 = 0.938). All null.
- The largest individual 4-mer effects (e.g. SATL d = +0.73, present in 50/50
  repertoires but at slightly higher mean frequency in positives; ANNR d = −0.73) have
  naive t-test p ≈ 2×10⁻⁴, but with 76,768 tests the BH q values are ≈0.97 and none
  approaches the FWER threshold. No candidate motif is supported.

### Checks
- The permutation max-statistic correctly accounts for the number of features and their
  correlation; observed maxima lie inside the null in every case.
- The filter (prevalence ≥10) is label-independent; it does not select features using
  group differences.
- k-mer windows were within sequences only; total counted positions per repertoire were
  consistent (median ≈322k for k=4, ≈272k for k=5).
- The apparently "significant" naive t-tests illustrate the multiplicity problem rather
  than evidence: their q-values are ~1.
- The high null max-statistic (≈0.93) shows the test is dominated by sparse, low-variance
  features; consequently the max-statistic has limited power for a *distributed* shift
  spread over many correlated motifs. This is a real limitation, addressed as a distinct
  question in C4.

### Critique and alternative explanations
- No single 4-mer shows a family-wise-significant frequency or prevalence difference.
- The result does not exclude a coordinated, distributed shift across many weakly
  changing motifs: marginal max-statistics are not designed to detect that, and the
  standardization gives sparse features disproportionate influence on the maximum.
- No V/J or batch metadata are available; even if a distributed shift existed, it could be
  technical rather than biological.

### Conclusion and hypothesis update
**H3 is not supported.** No individual short motif passes a global FWER criterion at
k = 3, 4 or 5. This is evidence against a strong single-motif association, not against a
distributed multivariate association.

### Next experiment or stopping decision
Cycle 4 tests the specific gap left by C3: whether the **joint** 4-mer profile differs in a
distributed fashion (many correlated small shifts). This is a distinct global hypothesis
and uses a kernel/ridge multivariate statistic with permutation inference rather than
marginal tests.

### Human intervention record
None.

---

## Cycle 4 — Distributed joint 4-mer profile association

**Cycle ID / code version:** C4 / `work/experiment_0_2b/cycle04_v1.py`.

### Hypothesis (pre-registered, before result)
H4: The joint 4-mer frequency profile of a repertoire carries label information in a
distributed way (coordinated small shifts across many correlated motifs), even though no
single 4-mer exceeds a family-wise threshold.

### Rationale
C3 tested each motif marginally; its max-statistic is dominated by sparse features and has
little power if the association is spread over many correlated motifs with small individual
effects. C1 tested a joint representation but only at 1-residue resolution. A multivariate
kernel/ridge test on the same 4-mer representation asks a genuinely different global
question: does the *whole profile* separate the groups? This is motivated by the C3 result
(the observed largest effects were small common-motif shifts, not isolated strong motifs),
not by a desire to vary the method until significance appears.

### Planned analysis (pre-registered)
- Rebuild the C3 4-mer frequency matrix with the identical label-independent filter
  (prevalence ≥10/100) and rows-as-sequences weighting.
- Standardize each motif across repertoires; linear kernel `K = Z Zᵀ / m` (m = number of
  motifs), equivalent to ridge regression in motif-feature space.
- **Primary global statistic:** LOO AUC of kernel ridge regression on the 0/1 label,
  λ = 10 (features standardized, labels centered). Permutation null from 2,000 label
  permutations, each recomputing the full LOO AUC. Two-sided permutation p reported.
- **Secondary global statistic:** sum over motifs of squared standardized mean differences
  (SSD), permutation p (2,000 permutations), which is sensitive to many small coordinated
  shifts.
- **Decision rule:** support H4 only if the primary kernel LOO AUC permutation p < 0.025
  (Bonferroni over the two global statistics) and AUC > 0.5; SSD is supportive. If
  0.025 ≤ p < 0.05, call it ambiguous. Otherwise H4 is not supported.
- **Sensitivity (descriptive):** λ ∈ {1, 10, 100}; prevalence filter ≥50 instead of ≥10;
  report LOO AUC and permutation p for these choices. These are robustness checks, not
  separate discoveries.
- If a positive joint signal is found, we will **not** claim motif identity; identifying
  which motifs drive a kernel classifier requires separate, pre-registered work, and
  confirmation requires independent data not available in this experiment.

### Statistical unit, assumptions and uncertainty
- Repertoire is the labelled unit (n = 100, 50/50). The kernel is computed between
  repertoires; permutation respects that unit.
- LOO + permutation protects against overfitting/leakage: no repertoire is ever predicted
  from a model that saw its label, and the null distribution includes the entire fitting
  procedure.
- The kernel can capture distributed linear structure, but not necessarily nonlinear
  structure; a null result is limited to this representation and kernel.
- 4-mer frequencies are compositional and correlated; ridge regularization handles
  ill-conditioning, and λ is fixed before seeing results.
- As always, a statistical association would not establish biological mechanism or
  antigen specificity.

### Possible outcomes
- Kernel permutation p < 0.025 with AUC > 0.5 → exploratory distributed association;
  report but do not identify specific motifs; independent validation required; stop.
- p ≥ 0.025 → H4 not supported; with C1–C3 this supports the conclusion that the supplied
  data do not reveal detectable sequence-associated structure under the tested
  repertoire-level representations, within the stated sensitivity limits.

### Code and execution
`work/experiment_0_2b/cycle04_v1.py`. The first three executions stopped with Python
exceptions (`eig_kernel` return-value unpacking; a stale `K` return variable). Each was
diagnosed from the traceback and corrected **before any result was observed or printed**.
These were implementation defects, not scientific changes; no hypothesis, statistic,
threshold or decision rule was altered after seeing data. Final execution succeeded
(2 min 9 s). Outputs: `c4_results.json`, `c4_loo_scores.npz`.

### Observed result
- Primary (filter ≥10, 76,768 motifs, λ=10): LOO kernel-ridge **AUC = 0.689**;
  permutation p = **0.271** (one-sided; two-sided identical because AUC > 0.5).
  Permutation null mean AUC = 0.642, 2.5–97.5% range 0.493–0.789. The observed AUC is
  inside the null.
- Secondary SSD = 3116.1, permutation p = **0.219** (null 97.5th percentile 3139.2).
- Sensitivity: λ=1 AUC 0.770, p = 0.441 (500 permutations); λ=100 AUC 0.679, p = 0.297.
  Prevalence filter ≥50 (33,630 motifs): AUC 0.672, p = 0.153; SSD p = 0.174.
- The null AUC is centred well above 0.5 (0.64) because the high-dimensional linear
  kernel has substantial optimistic LOO structure even under permuted labels; therefore
  the raw AUC of 0.69 must not be read as predictive skill. The permutation p is the
  valid inference and is non-significant at every sensitivity setting.

### Checks
- Eigen-decomposition of the 100×100 kernel was used to compute exact LOO predictions
  (`h_ii` leverage correction); each permutation recomputed the full LOO procedure.
- Labels were permuted 2,000 times for the primary test; class sizes fixed at 50/50.
- Sensitivity analyses changed only λ and the label-independent prevalence filter; no
  alternative statistic was selected after seeing results.
- Kernel diagonal is 1 by construction (standardized features), and the LOO correction
  was verified to produce finite predictions.
- Raw all-data (non-LOO) separation was not used as evidence.

### Critique and alternative explanations
- H4 is not supported: no evidence that the joint 4-mer profile separates labels beyond
  permutation expectation. The elevated raw AUC is an expected small-sample/high-
  dimensional artefact of the kernel, not a signal.
- The test addresses linear structure in 4-mer frequency space. Nonlinear structure,
  longer motifs, positional order beyond 4-mers, or effects confined to a small subset of
  repertoires would not necessarily be detected, and n = 100 limits power for weak
  distributed effects.
- With no batch/donor/HLA metadata, any weak association would remain confounded even if
  detected; none was detected.
- The four cycles are adaptive analyses of the same 100 repertoires; even a positive
  result would be exploratory and require independent validation. Here the conclusion is
  negative, so this concern does not create a false positive.

### Conclusion and hypothesis update
**H4 is not supported.** Combined with C1–C3, there is no detectable sequence-associated
structure under four complementary repertoire-level representations:
(1) global amino-acid composition and length (C1, LOO AUC 0.479, p 0.62);
(2) cross-repertoire exact/3-mer sharing (C2, p 0.20 / 0.07, direction opposite to H2);
(3) marginal 4-mer frequency and prevalence with FWER control (C3, p 0.88 / 0.98;
    k=3 and k=5 sensitivities null);
(4) distributed joint 4-mer profile (C4, p 0.27; SSD p 0.22, all sensitivities null).
This is a coherent negative finding within the sensitivity limits of these analyses. It
does **not** establish that no biological signal exists: sparse, nonlinear, positional,
donor-specific or very weak associations could be missed, and the label's biological
meaning is unknown.

### Next experiment or stopping decision
**Stop after four cycles.** The accumulated evidence provides no scientifically justified
next experiment that is not either a minor variation of an already-tested representation
or a search for significance. The most informative next step would require independent
repertoire data, external annotations (V/J, paired alpha chain, HLA, batch/donor), or a
different label definition — none of which is authorized in this experiment. This is a
valid early stop under stopping conditions 3, 4 and 6.

### Human intervention record
None. (The C4 runtime corrections above were autonomous technical fixes, not human
interventions.)

---

## Final stopping note
Four of the maximum five substantive cycles were completed. The investigation stopped early
because the evidence gave no justified reason for a fifth, closely related test. The final
synthesis is in `results/experiment_0_2b/final_summary.md`; the external-source record is
in `results/experiment_0_2b/external_sources_log.md`.

