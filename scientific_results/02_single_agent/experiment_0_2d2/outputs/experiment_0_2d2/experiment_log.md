# Experiment Log — Experiment 0.2D2

This is the chronological scientific log. Pre-registered plans are written
before the corresponding analysis is executed; results and post-hoc critique
are appended afterwards and are clearly separated. The log is not rewritten
retrospectively.

Run start: 2026-11-09. Seed: 42 unless stated otherwise.

---

## 0. Pre-cycle data-contract verification (allowed initial inspection)

**Code:** `work/experiment_0_2d2/inspect_v1.py`
**Outputs:** `results/experiment_0_2d2/data_contract_verification_v1.txt`,
`results/experiment_0_2d2/derived/` (per-repertoire features, sequence
prevalence, shared-sequence presence), `inspection_summary_v1.json`.

**Observed (label-independent only):**
- `metadata.csv.gz`: 100 rows, columns `repertoire_id`, `filename`,
  `label_positive`; 50 positive, 50 negative; all 100 files present; no extra
  `.tsv.gz` files.
- Every repertoire file has exactly the single column `junction_aa` and 25,000
  sequence rows.
- Total rows 2,500,000; no NA/empty cells; no sequences containing characters
  outside the 20 standard amino acids.
- Sum of within-repertoire unique sequences = 2,498,572; only 1,428 duplicate
  rows within repertoires. Repertoire-level features are therefore computed
  from within-repertoire unique sequences (presence-based), not row
  multiplicities. No abundance interpretation is made.
- Sequence lengths: row-level mean 14.877, SD 1.834, range 1–29, median 15;
  unique-sequence lengths essentially identical.
- Global distinct exact sequences: 2,116,819. Prevalence distribution:
  1,967,649 sequences in 1 repertoire; 114,555 in 2; 17,836 in 3; ...;
  149,170 sequences (7.05%) present in ≥2 repertoires; maximum prevalence 98.
- Pairwise repertoire exact-sequence overlap (shared sequences only): mean
  1,222.8, median 1,219, range 1,019–1,658, no zero-overlap pairs.
- This inspection did not compare any sequence-derived quantity between label
  groups. Any label-dependent comparison begins only in documented cycles
  below.

**Technical note:** the high-prevalence sequences (many present in 40–98 of
100 repertoires) make exact-sequence sharing a prominent feature of these data.
This was observed without using labels and motivates the analyses below, but it
is not by itself evidence of label association.

---

## Cycle 1 — Global repertoire composition and CDR3 length

**Cycle ID:** C1
**Code version:** `work/experiment_0_2d2/cycle01_v1.py`
**Status at time of writing:** planned, not yet executed.

### Hypothesis (stated before observing any label-conditioned result)

H1: *The aggregate amino-acid composition and CDR3 length distribution of a
repertoire differ between positive and negative repertoires more than expected
under exchangeable repertoire labels.*

### Rationale

Sequence-associated structure can appear as a distributional shift across many
sequences (for example, differences in amino-acid usage or CDR3 length that
accompany selection, recombination bias or a shared sequence subset), without
any single sequence being individually labelled. A low-dimensional,
presence-based summary of each repertoire is a robust first screen: it avoids
treating 25,000 sequences as independent observations, avoids adaptive
selection of individual sequences, and is not dependent on a particular
machine-learning model. This is a broad screen, not a claim that the label's
biological meaning is known.

Literature context (not evidence about this dataset): the review
`IMR-340-0` emphasizes repertoire-level top-down signals and confounding; the
DeepRC paper (`NeurIPS-2020...`) formalizes a repertoire as a bag with a very
low witness rate. Neither prescribes this test.

### Planned analysis

**Statistical unit:** the repertoire (n = 100; 50 positive, 50 negative).
Sequence rows are never treated as independent labelled observations.

**Features (per repertoire, from within-repertoire unique sequences):**
1. Frequencies of the 20 amino acids, transformed by centered log-ratio (CLR)
   with a small pseudocount (1e-6) to handle any zero.
2. Mean and standard deviation of CDR3 amino-acid length.
All 22 features are z-scored across the 100 repertoires (label-independent
scaling) so that the multivariate distance is not dominated by length units.

**Primary statistic:** energy distance between the positive and negative
repertoire feature distributions:
E = 2·mean_{i∈pos,j∈neg} ||x_i − x_j||
  − mean_{i≠i'∈pos} ||x_i − x_i'||
  − mean_{j≠j'∈neg} ||x_j − x_j'||.
A larger E means greater between-group separation relative to within-group
dispersion.

**Inference:** 10,000 permutations of the 50/50 repertoire labels (seed 42).
One-sided upper-tail p = (1 + #{E_perm ≥ E_obs}) / (1 + 10,000). This is a
single global test; no sequence-level multiple testing is involved.

**Secondary descriptive effect size:** repeated stratified 5-fold
cross-validated AUC of a ridge linear classifier (fixed L2 penalty λ = 1.0,
features standardized within each training fold only), 20 repeats. This is
reported as an effect-size description, not as the primary evidence and not as
a claim about which sequences matter.

**Secondary feature description:** standardized mean difference (Cohen's d)
for each of the 22 features, with two-sided Welch p-values and Benjamini–
Hochberg q-values across the 22 features. These are descriptive, conditional on
the global test.

**Assumptions:**
- Under the null, repertoire labels are exchangeable across repertoires. No
  batch/technical metadata are supplied, so batch confounding cannot be tested
  or adjusted.
- Unique-sequence deduplication is appropriate because no abundance information
  is authorized; duplicate rows are not interpreted as clonal expansion.
- The feature summary captures only aggregate composition and length, not
  sequence order, exact identity or motif content.
- The 100-repertoire sample provides limited power for weak or very sparse
  shifts.

**Decision criteria (pre-specified):**
- **Support H1** if permutation p < 0.05 *and* the cross-validated AUC mean is
  ≥ 0.60 (a non-trivial separation, not just nominal significance).
- **Weaken/not support H1** if p ≥ 0.05. This will not be interpreted as
  evidence that no sequence-associated structure exists; it means this
  aggregate representation did not detect a difference.
- **Unresolved** if p < 0.05 but AUC < 0.60, or if the result appears driven by
  a very small number of repertoires/features in the follow-up checks.

### Planned checks

- Verify the energy-distance implementation on a simple hand-computable
  one-dimensional example.
- Verify that the identity label permutation reproduces the observed E exactly.
- Verify that swapping the two label groups leaves E unchanged.
- Verify feature matrix shape, finite values and CLR row sums (CLR should sum
  to ~0 per repertoire).
- Recompute one repertoire's amino-acid frequencies and length statistics
  independently from its raw file and compare with the derived features.

### What outcomes would mean

- A positive global result would show that label-associated sequence structure
  exists at the aggregate level; it would not localize it to sequences or
  establish a biological mechanism.
- A negative result would leave open more targeted forms of structure (exact
  sharing, motifs, sparse subsets), which the next cycle would address.

### Human intervention record

None at this point. The protocol, biological background and approved local
literature were supplied before the run; these are not interventions during the
autonomous analysis.

---

### Cycle 1 — Observed result (appended after execution)

**Execution:** `python3 work/experiment_0_2d2/cycle01_v1.py` completed.
Outputs: `cycle01_results_v1.json`, `cycle01_results_v1.txt`,
`cycle01_feature_effects_v1.tsv`.

**Primary result (energy distance):**
- Observed E = **−0.033132**.
- Components: between-group mean distance 6.5476, within-positive 6.5590,
  within-negative 6.5693.
- Permutation null (B = 10,000): mean −0.000887, SD 0.048858.
- One-sided permutation **p = 0.730**; observed E is 0.66 null SD *below* the
  null mean.

**Secondary result (repeated stratified 5-fold ridge AUC):**
- Mean AUC = **0.5062**, SD = 0.0447, 2.5–97.5% across 20 repeats
  [0.4219, 0.5658]. This is indistinguishable from chance.

**Per-feature description:**
- Largest absolute standardized difference: `aa_E`, Cohen's d = −0.400,
  Welch p = 0.048, BH q = 0.937. No feature survives BH correction; all q
  values are ≥ 0.937. The nominal `aa_E` difference is not credible after
  multiplicity and is not supported by the multivariate/CV results.

**Checks performed:**
- Energy distance on a hand-computable 1D example returned exactly 6.0.
- Identity label permutation reproduced E_obs exactly.
- Swapping positive/negative labels produced the same E.
- CLR rows summed to ~0; feature matrix was finite and 100 × 22.
- The negative observed E is a finite-sample estimate; the permutation null is
  centered near zero and the observed value lies well inside it.

### Cycle 1 — Critique and alternative explanations

- The result is a clear negative for this *aggregate* representation. It does
  not show that no sequence-associated structure exists; a sparse subset of
  sequences, or structure in sequence order/motifs, would barely shift 20
  amino-acid frequencies and length moments.
- Equal weighting of 20 CLR amino-acid features plus two length features could
  dilute a shift concentrated in a few residues, but the per-feature effects
  are small and none survives multiplicity, and the independent CV AUC is
  ~0.5. There is no consistent multivariate signal.
- Confounding cannot be assessed because no batch/technical metadata are
  supplied. The permutation null assumes repertoire exchangeability.
- Power: 100 repertoires can detect only moderate-to-large aggregate shifts;
  absence of evidence here is not evidence of absence.

### Cycle 1 — Conclusion and hypothesis update

H1 is **not supported / weakened** for this representation. There is no
detectable difference between label groups in aggregate amino-acid composition
and CDR3 length. The hypothesis is not retained as an explanation of the data
at this level. This negative result motivates moving from a global summary to a
representation that can capture sparse, sequence-specific sharing: exact CDR3
sequence prevalence across repertoires.

### Cycle 1 — Next experiment

Cycle 2 will test whether exact shared CDR3 sequences are distributed
non-randomly across positive and negative repertoires. The scientific reason is
that a label-associated subset of sequences can be invisible to aggregate
composition but detectable as prevalence skew of individual shared sequences.
The next cycle is not a minor variation of Cycle 1: it changes the unit of
candidate structure from aggregate composition to exact sequence sharing, and
uses a permutation-calibrated global statistic plus a family-wise error
threshold for candidate sequences.

### Human intervention record (Cycle 1)

None.

---

## Cycle 2 — Exact shared-sequence prevalence and label association

**Cycle ID:** C2
**Code version:** `work/experiment_0_2d2/cycle02_v1.py`
**Status at time of writing:** planned, not yet executed.

### Hypothesis (stated before observing any Cycle 2 label-conditioned result)

H2: *Exact CDR3 amino-acid sequences are not distributed independently of the
repertoire label: among sequences observed in at least two repertoires, at
least some sequences are preferentially present in positive (or negative)
repertoires beyond what is expected when the 50/50 labels are randomly assigned
to repertoires.*

### Rationale

The pre-cycle inspection showed 149,170 exact sequences shared by ≥2
repertoires, including many with high prevalence. Sharing is a natural
sequence-associated property that does not require abundance information.
A label-associated shared subset (for example, public or convergently generated
sequences associated with the labelled state) would produce prevalence skew:
some sequences would appear in more positive than negative repertoires, or vice
versa. This is scientifically distinct from Cycle 1's aggregate composition
screen because it can detect a sparse subset of individual sequences even when
the overall amino-acid composition is unchanged.

Literature context (not evidence about this dataset): `IMR-340-0` describes
top-down enrichment/sharing analyses and warns that public clonotypes can arise
from generation bias and that multiple testing is severe; `NeurIPS-2020...`
describes repertoire classification with a very low witness rate. These
motivate a permutation-calibrated global test and a family-wise threshold for
candidate sequences, not a claim of antigen specificity.

### Planned analysis

**Statistical unit:** the repertoire (n = 100; 50/50) for all inference.
Sequences are candidate features, not independent labelled subjects.

**Data representation:** binary presence/absence of each exact CDR3 amino-acid
sequence in each repertoire, built from within-repertoire unique sequences.
Only sequences present in ≥2 repertoires are analysed (149,170 sequences).
Singletons carry no cross-repertoire sharing information and are outside this
cycle's question; they are not silently discarded from the dataset, only from
this specific sharing test. The total number of unique sequences per repertoire
is approximately equal (≈25,000), so there is no large depth imbalance.

**Per-sequence statistic:** for sequence i with prevalence k_i (number of
repertoires containing it) and n_pos_i positive repertoires,
z_i = (n_pos_i − k_i/2) / sqrt(k_i · 0.5 · 0.5 · (100 − k_i)/99).
This is the standardized deviation from the hypergeometric mean under random
50/50 label assignment. Positive z means positive-enriched; negative z means
negative-enriched.

**Primary global statistic:** S = Σ_i z_i² over all analysed sequences. This
is sensitive to any label-associated prevalence skew in either direction. It
is a single global test, so no per-sequence multiplicity adjustment is needed
for the primary inference.

**Inference:** 5,000 permutations of the 50/50 repertoire labels (seed 42),
recomputing all n_pos_i and S each time (efficient bincount over the
sequence–repertoire incidence). One-sided upper-tail
p = (1 + #{S_perm ≥ S_obs})/(1 + 5,000). Permutation preserves the observed
prevalence of every sequence and the number of sequences per repertoire, while
breaking any label association.

**Candidate discovery (secondary, family-wise controlled):**
- Compute the permutation null distribution of max_i |z_i|.
- The family-wise 5% threshold is the 95th percentile of max|z| under
  permutation. Sequences exceeding it are reported as candidates.
- Also report the top 30 sequences by |z| with prevalence, n_pos, n_neg,
  direction, and a hypergeometric two-sided p; BH q-values are reported for
  description but the permutation max-statistic is the primary family-wise
  control.
- Candidates selected on these data are exploratory and subject to winner's
  curse; they are not independently validated.

**Secondary descriptive analysis:** pairwise repertoire exact-sequence overlap.
For every unordered repertoire pair, compute the number of shared exact
sequences (from the shared-sequence presence matrix). Report mean overlap for
positive–positive (PP), negative–negative (NN) and positive–negative (PN)
pairs, and the directional statistic D = mean(PP) − mean(PN). A permutation
test for D is reported descriptively; the sequence-level S test is primary.
Pairwise overlaps are dependent because each repertoire contributes to 99 pairs;
permutation preserves this dependence.

**Assumptions:**
- Repertoires are exchangeable under the null; no batch metadata are available
  to test or adjust technical confounding.
- Exact sequence identity is a meaningful unit of sharing; sequence similarity
  beyond exact identity is deferred to a later cycle if justified.
- Within-repertoire duplicate rows are not abundance and are deduplicated.
- The hypergeometric variance formula assumes random label assignment without
  replacement; the permutation test is the exact calibration and does not rely
  on the normal approximation for inference.

**Decision criteria (pre-specified):**
- **Support H2** if the global S permutation p < 0.05 *and* at least one
  sequence exceeds the permutation-derived family-wise 5% max|z| threshold.
- **Weaken/not support H2** if p ≥ 0.05; this would mean no detectable
  label-associated prevalence skew among shared exact sequences at this
  resolution, not that no sequence-associated structure exists.
- **Unresolved** if p < 0.05 but no sequence exceeds the family-wise threshold,
  or if the signal is driven by a very small number of repertoires or by
  sequences with prevalence near 100 in a way that suggests a technical
  artifact.

### Planned checks

- Verify that the incidence matrix reproduces the inspection prevalence counts
  exactly for all 149,170 sequences.
- Verify that the identity permutation reproduces observed n_pos and S exactly.
- Verify that swapping labels changes the sign of every z and leaves S
  unchanged.
- Verify a small hand-computed hypergeometric example (e.g. k = 2, n_pos = 2).
- Check that the sum of unique sequences per repertoire is approximately 25,000
  and that no repertoire is missing from the incidence matrix.
- Confirm that the permutation null mean of S is close to the number of
  sequences (the expected sum of squared standardized hypergeometric variables
  is approximately the number of sequences, though dependence and discreteness
  may shift it).

### What outcomes would mean

- A positive result would identify label-associated exact sequences as
  candidate structures and provide a ranked, family-wise-controlled candidate
  list. It would not establish antigen specificity, clonal expansion, or a
  biological mechanism.
- A negative result would weaken the exact-sharing hypothesis and motivate a
  motif/similarity representation that can capture related but non-identical
  sequences (Cycle 3), rather than further variations of exact matching.

### Human intervention record (Cycle 2)

None at this point.

---

### Cycle 2 — Observed result (appended after execution)

**Execution:** `python3 work/experiment_0_2d2/cycle02_v1.py` completed in ~23 s.
Outputs: `cycle02_results_v1.json`, `cycle02_results_v1.txt`,
`cycle02_candidate_sequences_v1.tsv.gz`.

**Primary global test (S = Σ z_i²):**
- 149,170 shared sequences; 530,923 presence entries.
- S_obs = **153,112.53**.
- Permutation null (B = 5,000): mean 149,211.94, SD 2,165.35, median
  149,216.16.
- Ratio observed/median(null) = **1.0261**.
- One-sided permutation **p = 0.0356**.

**Family-wise candidate threshold:**
- Observed max |z| = **4.166**.
- Null max|z| 95th percentile = 4.146; 99th percentile = 4.492.
- Sequences exceeding the 95% threshold: **1**; exceeding the 99% threshold:
  **0**.

**Top candidate (by |z|):**
- `CAITRSTGNGEQYF`, prevalence 29 repertoires (5 positive, 24 negative),
  z = −4.166, hypergeometric two-sided p = 4.7 × 10⁻⁵, BH q = 1.0.
- The next candidates are mostly negative-enriched (11 of the top 15 have
  negative z). Examples: `CASSNLPSGTGGYNEQFF` (88 repertoires; 38 positive,
  50 negative; z = −3.67); `CSARDRTGYQETQYF` (74; 29/45; z = −3.63);
  `CASSQYLNTEAFF` (63; 40/23; z = +3.50).
- No individual sequence is significant after BH correction across 149,170
  sequences (all q = 1.0). The permutation max-statistic is the primary
  family-wise control; only one sequence marginally exceeds its 95% point.

**Secondary pairwise overlap:**
- Mean exact-sequence overlap: PP = 1214.11, NN = 1234.01, PN = 1221.54.
- D = mean(PP) − mean(PN) = **−7.43**; permutation mean −0.10, SD 7.97,
  one-sided p = **0.816**. There is no evidence of positive-specific
  homophily; if anything, negative–negative pairs overlap slightly more, but
  this was not the primary directional test.

**Checks performed:**
- The incidence matrix reproduced the independently saved prevalence of all
  149,170 shared sequences exactly.
- Identity permutation reproduced S_obs; swapping labels left S unchanged.
- Hand hypergeometric z check (k = 2, n_pos = 2) matched the formula.
- The permutation null mean of S (149,211.9) is close to the number of
  sequences (149,170), as expected for a sum of approximately standardized
  squared deviations.

### Cycle 2 — Critique and alternative explanations

- The pre-specified decision rule is *narrowly* met (p < 0.05 and one sequence
  above the 95% family-wise threshold), but the evidence is weak: the global
  excess is only 2.6% above the null median, the single candidate is just
  above the 95% point and below the 99% point, and no sequence survives BH
  correction. This is a fragile exploratory lead, not a confirmed association.
- The candidate is **negative-enriched**, not positive-enriched. The label
  semantics are unknown, so this cannot be interpreted as a biological
  direction. It could reflect a negative-associated shared component, a
  background/public-sequence difference, or a technical/batch difference for
  which no metadata are available.
- The S statistic aggregates many small deviations and is sensitive to
  high-prevalence sequences. The excess could be driven by a subset of
  high-prevalence sequences with mildly skewed labels rather than by a
  coherent sequence-specific signal.
- Pairwise exact-sequence overlap shows no positive-specific homophily
  (p = 0.816), which is not what would be expected if positive repertoires
  shared a distinct exact-sequence set. This weakens a simple positive-sharing
  interpretation.
- The analysis is exploratory and adaptive: the candidate was selected on the
  same data used for inference. Winner's-curse inflation is expected.
- No batch, HLA, age, tissue or sequencing metadata are available, so
  confounding cannot be assessed.

### Cycle 2 — Conclusion and hypothesis update

H2 is **not convincingly supported**. The pre-specified criteria are narrowly
met, but the effect is small, fragile and not robust to multiplicity; the
candidate is negative-enriched and not accompanied by pairwise homophily. The
hypothesis is retained only as a **weak exploratory lead**, not as evidence of
a label-associated exact-sequence set. The next step must either (i) test
whether the weak signal is coherent at the level of related sequences/motifs,
or (ii) show that it is not robust, in which case the exact-sharing line should
be abandoned.

### Cycle 2 — Post-hoc robustness checks (planned after seeing the result)

To decide between these possibilities, the following checks will be run and
reported as **post-hoc**, not as pre-registered primary inference:
1. Partition S by label-independent prevalence bins (2–5, 6–10, 11–20, 21–40,
   41–60, 61–98) and compare each bin's observed S with its own permutation
   null. This shows which prevalence range drives the excess.
2. Recompute S after removing the single top candidate sequence by identity
   (a fixed, label-independent exclusion once named), with permutation.
3. Recompute S after removing all sequences with prevalence > 60 (fixed,
   label-independent rule) to test dependence on very public sequences.
4. Compute the negative-direction pairwise statistic D_neg = mean(NN) −
   mean(PN) descriptively.
5. Compare the observed number of sequences with |z| > 3, > 3.5 and > 4 with
   the permutation null means.

These checks are sensitivity analyses of the same data; they cannot provide
independent confirmation. Their purpose is to judge whether the weak Cycle 2
signal is coherent enough to justify a motif-level Cycle 3.

### Human intervention record (Cycle 2)

None.

---

### Cycle 2 — Post-hoc robustness results (appended after execution)

**Execution:** `python3 work/experiment_0_2d2/cycle02_robustness_v1.py` completed.
Outputs: `cycle02_robustness_v1.json`, `cycle02_robustness_v1.txt`.
These are sensitivity analyses, not pre-registered primary inference.

- S_total: obs 153,112.5; null mean 149,211.9; p = 0.0356.
- S excluding the named top candidate `CAITRSTGNGEQYF`: obs 153,095.2;
  null mean 149,210.9; **p = 0.0362**. The global excess is therefore not
  driven by that single sequence.
- S excluding sequences with prevalence > 60: obs 151,528.6; null mean
  147,797.8; **p = 0.0436**. The excess is not solely due to very public
  sequences.
- Prevalence-stratified S:
  - prevalence 2–5 (n = 142,225): obs 145,940.9, null mean 142,262.6,
    p = 0.0406;
  - prevalence 6–10 (n = 3,504): p = 0.372;
  - prevalence 11–20 (n = 415): p = 0.607;
  - prevalence 21–40 (n = 806): p = 0.256;
  - prevalence 41–60 (n = 807): p = 0.655;
  - prevalence 61–98 (n = 1,413): obs 1,583.9, null mean 1,414.2,
    p = 0.0512.
  The excess is broadly distributed over low-prevalence (2–5) sequences, with
  a borderline contribution from very high-prevalence sequences.
- Counts of extreme sequences: |z| > 3: obs 14 vs null mean 8.2 (p = 0.117);
  |z| > 3.5: obs 5 vs null mean 1.1 (p = 0.031); |z| > 4: obs 1 vs null mean
  0.1 (p = 0.086).
- Negative-direction pairwise overlap D_neg = mean(NN) − mean(PN):
  obs 12.47, null mean 0.15, p = 0.069 (borderline, descriptive only).

**Interpretation of robustness checks:** The weak Cycle 2 signal is not a
single-candidate artefact; it is a small, distributed excess of label-skewed
prevalence among many low-prevalence shared sequences, with a borderline
negative-direction pairwise sharing tendency. It remains fragile: the effect
is only ~2.6% above the null median, p-values are nominal, and the
negative-direction pairwise result is not significant at 0.05. The checks
support treating H2 as an unresolved exploratory lead rather than a confirmed
association. They motivate, but do not establish, a motif-level representation
that can aggregate related weak signals.

### Cycle 2 — Final conclusion

H2 remains **weakly supported at best / unresolved**. There is a small
distributed label-associated prevalence skew among shared exact sequences, but
it is not robust enough to claim a definite exact-sequence candidate set. The
next cycle will test an order-aware 4-mer motif representation, which is a
different structural level and can aggregate weak sharing signals across
related but non-identical sequences.

### Human intervention record (Cycle 2 robustness)

None.

---

## Cycle 3 — Order-aware 4-mer motif association

**Cycle ID:** C3
**Code version:** `work/experiment_0_2d2/cycle03_v1.py`
**Status at time of writing:** planned, not yet executed.

### Hypothesis (stated before observing any Cycle 3 label-conditioned result)

H3: *The presence of short order-dependent CDR3 motifs (4-mers) is
non-randomly associated with the repertoire label: the multivariate
distribution of 4-mer presence differs between positive and negative
repertoires beyond exchangeability, and this difference is large enough to
support above-chance prediction of held-out repertoire labels from 4-mer
presence alone.*

### Rationale

Cycle 1 found no aggregate amino-acid composition/length difference. Cycle 2
found only a weak, distributed exact-sequence prevalence skew. A biologically
motivated intermediate representation is the set of short local motifs: related
TCRs may share local CDR3 subsequences without being identical, and such
distributed similarity would be invisible to exact-match tests and to
amino-acid composition. The label-independent k-mer characterization showed
that 3-mers are saturated (median prevalence 99/100; 49.9% ubiquitous), 4-mers
are non-saturated (median prevalence 15/100; 6.25% ubiquitous), and 5-mers are
very sparse (median prevalence 3/100). Therefore **4-mers** are the
pre-specified primary representation: they retain order information and have
substantial across-repertoire variability.

Literature context (not evidence about this dataset): `fimmu-12-640725`
(TCRMatch) and `1205.6031v2` use k-mer/substitution-matrix sequence
representations; `IMR-340-0` emphasizes that sequence similarity is an
incomplete proxy for specificity and that multiplicity/confounding are major
concerns. These motivate a global kernel test with permutation calibration and
a predictive generalization check, not a claim of epitope specificity.

### Planned analysis

**Statistical unit:** the repertoire (n = 100; 50/50). 4-mers are features, not
independent labelled subjects.

**Feature construction:** For each repertoire, take its within-repertoire
unique CDR3 amino-acid sequences. For each sequence, extract all overlapping
4-mers (sequences shorter than 4 contribute none; only a negligible number of
sequences are that short). Collapse to a **binary presence vector** over the
global 4-mer vocabulary observed in at least one repertoire (~129,182 4-mers).
Binary presence is used because no abundance information is authorized and
because repeated rows are not interpreted as clone abundance. Each repertoire
vector is L2-normalized; the repertoire–repertoire kernel is the cosine
similarity K_ij = <x_i, x_j> / (||x_i|| ||x_j||). This is a linear spectrum
kernel on 4-mer presence.

**Primary statistic:** kernel maximum mean discrepancy (MMD²) between positive
and negative repertoires:
MMD² = mean_{i,j∈pos} K_ij + mean_{i,j∈neg} K_ij − 2·mean_{i∈pos,j∈neg} K_ij.
Larger MMD² indicates that same-label repertoires are more similar (or
between-label repertoires more dissimilar) than expected. MMD² can be slightly
negative in finite samples; this is not a problem for permutation inference.

**Inference:** 5,000 permutations of the 50/50 repertoire labels (seed 42).
One-sided upper-tail p = (1 + #{MMD²_perm ≥ MMD²_obs})/(1 + 5,000). This is a
single global test.

**Secondary predictive effect size:** repeated stratified 5-fold
cross-validated AUC of a kernel ridge classifier using the same cosine kernel.
The ridge penalty λ is selected in an inner 5-fold CV on each training fold
from {0.01, 0.1, 1, 10, 100}; 10 outer repeats with different stratified
splits. Reported as mean AUC and SD across repeats. This tests whether the
4-mer association generalizes to held-out repertoires, not whether any
particular motif is causal.

**Candidate motifs (conditional, exploratory):**
- For each 4-mer, compute n_pos and n_neg, the standardized deviation z from
  the hypergeometric mean given its prevalence, a two-sided hypergeometric p,
  and BH q across all 4-mers.
- A permutation maximum-|z| null (using the same 5,000 label permutations) is
  used to report a family-wise 5% threshold for the most extreme 4-mer.
- Candidate motifs are interpreted only if the primary MMD and predictive
  criteria are met. Otherwise they are reported as descriptive only, with
  explicit multiplicity caveats.

**Assumptions:**
- Repertoires are exchangeable under the null; no batch metadata are available
  to test technical confounding.
- Binary 4-mer presence is a meaningful unit of local sequence sharing; it
  ignores 4-mer frequencies and longer-range motif organization.
- The linear cosine kernel captures similarity of presence profiles, not
  nonlinear or higher-order structure.
- The 100-repertoire sample limits power for weak or highly heterogeneous
  signals.

**Decision criteria (pre-specified):**
- **Support H3** if the MMD permutation p < 0.05 *and* the mean nested-CV AUC
  is ≥ 0.60.
- **Weak/ambiguous** if p < 0.05 but AUC < 0.60, or if the result depends
  strongly on a small number of repertoires/motifs in post-hoc checks.
- **Not supported** if p ≥ 0.05. This would not prove absence of all
  sequence-associated structure; it would mean this 4-mer representation did
  not detect it.

### Planned checks

- Verify the 4-mer vocabulary size against the characterization (129,182
  observed 4-mers) and confirm that every repertoire's binary vector is
  non-empty.
- Verify that the identity permutation reproduces MMD²_obs exactly and that
  swapping labels leaves MMD² unchanged.
- Hand-check the MMD² formula on a small 4-sequence example with a known
  kernel.
- Verify that the cosine kernel diagonal is 1 (for non-empty repertoires).
- Check that permutation preserves label counts and that the null MMD² mean is
  near zero.
- For the nested CV, check that no test-fold information enters λ selection or
  feature construction (feature matrices are fixed label-independently; only
  λ and model fitting use training folds).

### What outcomes would mean

- A positive result (MMD and predictive criteria) would provide evidence of a
  distributed order-dependent sequence association and a ranked motif list for
  further study. It would not establish antigen specificity or mechanism.
- A negative result would show that even a non-saturated local-motif
  representation does not detect a reproducible label association, strengthening
  the conclusion that detectable sequence-associated structure is absent or too
  weak for this dataset. It would also argue against further fishing with
  closely related k-mer variations.

### Human intervention record (Cycle 3)

None at this point.

---

<!-- RESULTS FOR CYCLE 3 WILL BE APPENDED BELOW AFTER EXECUTION -->
