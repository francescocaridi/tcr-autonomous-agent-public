# Experiment 0.2D — Experiment Log

Run date: 2026-11-09. Seed: 42 (unless stated). No external scientific retrieval.

This log is chronological. Pre-registered hypotheses and plans are written
before the corresponding code is executed and are not rewritten afterwards.

---

## Setup and initial inspection (not a scientific cycle)

### Data contract verification

Code: `work/experiment_0_2d/inspection_v1.py` (executed successfully after
fixing a `numpy.ndarray.str` attribute error; the fix only changed the
inspection code, not the data or any scientific procedure).

Verified:

- `metadata.csv.gz`: 100 rows, columns `repertoire_id`, `filename`,
  `label_positive`; 50 `True` / 50 `False`; 100 unique IDs and filenames;
  every referenced file exists.
- Every repertoire file: exactly 25,000 rows, exactly one column
  `junction_aa`, zero missing values.
- Within-repertoire strings are almost all distinct (mean 24,985.7 unique
  strings per repertoire; minimum 24,977), so duplicate rows are rare.
- All characters are among the 20 standard amino acids.
- Pooled union of unique sequences across repertoires: 2,116,819.
- Median unique-sequence length 15 aa; 5th–95th percentile 12–18 aa;
  range 1–29.
- 1.16% of unique sequences do not start with `C` (4,529 of 2.1M); the
  remainder start overwhelmingly with C (2,112,761 C vs 4,058 other).

No label-conditioned scientific comparison was performed at this stage.
Per-repertoire QC is saved to `results/experiment_0_2d/qc_per_repertoire.csv`.

### Preprocessing policy adopted for the whole run (unless a cycle states otherwise)

- Preserve inputs unchanged; all derived files under `results/experiment_0_2d/`.
- Within each repertoire, collapse exact duplicate strings and work with the
  set of distinct sequences (presence/absence). This avoids treating repeated
  strings as abundance, which the data contract does not authorize.
- Primary sequence filter: length >= 5 aa, standard amino acids, first residue
  `C`. This removes ~0.2% of globally unique sequences and focuses on
  plausible productive CDR3β strings. The effect of this filter is checked in
  Cycle 1.
- The labelled statistical unit is the repertoire (n = 100). Sequence rows
  are never treated as independent labelled observations. All label
  permutations and cross-validation splits are performed at repertoire level.

### Literature consulted before Cycle 1

See `literature_usage_log.md`. In brief: IMR-340-0 (review of ML for TCR
repertoire annotation and pattern discovery) motivated testing repertoire-level
composition and shared/public-clonotype structure; fimmu-12-640725 (TCRMatch)
informed the use of short k-mer sequence representations while cautioning that
similarity does not establish specificity; the NeurIPS-2020 Hopfield/DeepRC
paper informed the multiple-instance framing (repertoire = bag, sequence
instances unlabelled, potentially very low witness rate). No method was copied
wholesale.

---

## Cycle 1 — Global amino-acid composition association

**Cycle ID:** C1. **Code version:** `work/experiment_0_2d/cycle01_v1.py`.

### Hypothesis (stated before execution)

H1: The aggregate amino-acid composition of distinct CDR3β sequences —
specifically the frequencies of 1-mers and 2-mers — differs systematically
between positive- and negative-labelled repertoires, so that a repertoire-level
classifier trained only on these composition features achieves out-of-sample
discrimination better than chance.

### Rationale

TCR repertoires can differ in composition because of selection, exposure and
expansion (biological background §§7–10). Composition features are a simple,
low-complexity representation that does not require exact sequence sharing and
is robust to sampling of individual rare clones. If any label-associated
sequence structure exists, global composition is a reasonable first, broad
test; a negative result would not exclude sparse or sequence-specific signal.

### Planned analysis

- Unit: repertoire. n = 100 (50/50).
- Features per repertoire: relative frequencies of all 20 single amino acids
  and all 400 ordered amino-acid pairs, computed over all overlapping k-mers
  of the distinct, filtered sequences (each distinct sequence contributes
  equally, independent of duplicate-row count). 420 features total.
- Model: L2-penalized logistic regression. Feature standardization and
  penalty strength `C` are selected *inside* each outer training fold using
  5-fold inner stratified CV over `C ∈ {0.001, 0.01, 0.1, 1, 10}`.
- Evaluation: repeated stratified 5-fold outer CV (5 repeats, different
  random partitions; seed 42), mean out-of-fold AUC across repeats (primary
  statistic), with SD across repeats.
- Inference: label-permutation test at repertoire level. Labels are permuted
  500 times and the entire nested-CV pipeline is rerun for each permutation to
  obtain a null distribution of mean AUC. One-sided p = (1 + number of
  permutation AUCs >= observed)/(1 + 500). This calibrates the adaptive
  model-selection/CV procedure.
- Secondary, multiplicity-controlled description: per-k-mer two-sample
  comparison (Welch t on repertoire-level frequencies), Benjamini–Hochberg
  FDR; report counts and top features. These are descriptive, not independent
  confirmatory tests.
- Confound/robustness checks planned: (i) compare mean CDR3 length between
  groups and AUC of mean length alone; (ii) repeat primary analysis without
  the `C`-start filter and with all rows including duplicates (frequency
  weighted) to check preprocessing sensitivity; (iii) check per-repertoire QC
  (unique count, missingness) by group.

### Assumptions and inferential strategy

- Repertoires are the independent units; permutation respects this.
- Distinct sequences within a repertoire are not assumed independent;
  aggregation avoids using them as replicates.
- Composition may reflect biological or technical differences; a positive
  result is an association, not a mechanism or antigen specificity.
- Pre-specified decision: support H1 if permutation p < 0.05 and observed mean
  AUC is meaningfully above 0.5 (point estimate > 0.60). Weaken H1 if p >= 0.05
  or AUC ≈ 0.5. Intermediate/ambiguous otherwise. A positive result would
  motivate identifying which k-mers/motifs drive it (Cycle 3/4), not a
  mechanism claim.

### Pre-execution amendment (recorded before execution and before any result)

The planned inner-CV selection of penalty strength `C` was replaced by a fixed,
a-priori `C = 0.1`. Reason: the inner CV multiplies computation by ~25 and
makes the full 500-permutation calibration of the same evaluation pipeline
infeasible within budget. The fixed value is a conventional weak-to-moderate L2
penalty for standardized features and is not selected using labels, so the
model remains fully pre-specified. All other planned elements (repeated 5-fold
outer CV, 500 repertoire-level label permutations, secondary BH-controlled
k-mer tests, sensitivity analyses) are unchanged.

### Code and execution

Implemented in `work/experiment_0_2d/cycle01_v1.py`; executed successfully.
Technical note: the first execution attempt failed because `scikit-learn` is
not installed in the environment. The L2 logistic regression was therefore
reimplemented with `scipy.optimize.minimize` (analytic gradient, L-BFGS-B) in
the same script. This was a software correction only: the fixed penalty,
feature construction, CV scheme, AUC statistic and permutation test were
unchanged.

### Observed result

Executed. 1-mer/2-mer composition showed no discriminative signal:

- Observed repeated-CV AUC: mean **0.493** (SD 0.039 across 5 repeats;
  individual repeats 0.540, 0.520, 0.464, 0.445, 0.494).
- Repertoire-label permutation null (500 permutations, full pipeline):
  mean 0.501, SD 0.037, 95th percentile 0.562.
  One-sided permutation **p = 0.603**.
- Univariate k-mer tests: 0 of 420 features at BH FDR 0.05. Smallest raw
  p = 0.001 (`FF`), BH q = 0.425; thus no individual k-mer survives
  multiplicity control.
- Mean CDR3 length: positive 14.881 vs negative 14.881; Welch p = 0.794;
  length-alone AUC = 0.476. No length difference.
- QC by group: unique-sequence count p = 0.198; unique fraction p = 0.198;
  maximum length p = 0.138; median length identical at 15 (test undefined).
  No material QC imbalance detected.
- Preprocessing sensitivity: frequency-weighted duplicate rows AUC 0.487;
  removing the `C`-start filter (length >= 5 still applied) AUC 0.501.
  Conclusions unchanged.

### Checks

- Verified feature rows sum to 1 within each k-mer block (1-mer block sums
  printed as 1.0).
- Verified model implementation against analytic gradient (L-BFGS with
  supplied gradient; no convergence warnings were raised). AUC computed by
  rank formula; permutation null centered near 0.5 as expected.
- Confirmed CV folds are stratified at repertoire level and all splits keep
  each repertoire's whole feature vector together (no sequence-level leakage).
- Observed AUC lies near the centre of the permutation null, not merely below
  a conventional threshold; sensitivity variants agree.

### Critique and alternative explanations

- The negative result concerns **global 1-mer/2-mer composition only**. It
  does not exclude sparse, sequence-specific, motif-level or sharing-based
  structure. A low witness rate (a small fraction of label-relevant clones)
  would be diluted in whole-repertoire composition.
- k-mer frequencies are precise (25k sequences/repertoire), so low power due
  to sampling noise within a repertoire is unlikely; power is limited mainly
  by n = 100 repertoires and by heterogeneity of any label-associated signal.
- A composition difference could have been biological or technical; none was
  detected, so this ambiguity does not arise here.
- Model selection was minimal and pre-specified (fixed C), so adaptive
  overfitting is not a plausible explanation for the null.

### Conclusion and hypothesis update

H1 is **not supported / weakened**: under this representation and evaluation,
positive and negative repertoires are indistinguishable by global amino-acid
and dipeptide composition. No candidate composition features are proposed.
This is evidence against a broad compositional difference, not against all
sequence-associated structure.

### Next experiment or stopping decision

Proceed to Cycle 2. Rationale: the literature (IMR-340-0) and biological
background emphasize public/shared clonotypes and repertoire overlap as
label-associated signals; these can differ even when aggregate composition is
identical. The negative Cycle 1 result motivates moving from a dense global
summary to an exact-sequence sharing representation that can capture sparse,
recurrently observed sequences.

### Human intervention record

None.

---

## Cycle 2 — Exact sequence sharing and publicness

**Cycle ID:** C2. **Code version:** `work/experiment_0_2d/cycle02_v1.py`.

### Hypothesis (stated before execution)

H2: Repertoires carrying the same label share more distinct CDR3β sequences
with one another than with repertoires carrying the other label, and/or the
overall degree of sequence sharing ("publicness") of a repertoire differs
between labels.

### Rationale

Cycle 1 found no global composition difference. A sparse label-associated
signal could still appear as recurrent exact sequences (public/shared
clonotypes) concentrated within one label group, consistent with the
literature emphasis on public clonotypes and repertoire overlap (IMR-340-0)
and with a low-witness-rate multiple-instance framing (NeurIPS-2020). Exact
sharing is a qualitatively different representation from composition and is
not implied by the Cycle 1 null.

### Planned analysis

- Unit: repertoire (n = 100). Distinct canonical sequences per repertoire
  (length >= 5, standard amino acids, starts with C), exact string identity.
- Build the 100 x 100 matrix of shared distinct-sequence counts.
- Primary statistic: mean pairwise overlap among same-label pairs (pos-pos and
  neg-neg combined) minus mean overlap among opposite-label pairs. Inference
  by permuting repertoire labels 20,000 times; permutation preserves the
  dependence induced by each repertoire contributing to 99 pairs.
- Secondary: (i) pos-pos vs neg-neg overlap difference (permutation);
  (ii) five per-repertoire publicness features (total overlap events, number
  of sharing partners, fraction of own sequences shared, counts of sequences
  seen in >=5 and >=10 repertoires), each tested by Welch t and 10,000 label
  permutations, BH-controlled across the five features;
  (iii) leave-one-out mean overlap with positive vs negative repertoires.
- Descriptive output: table of shared sequences with total prevalence and
  label-group counts, retained for Cycle 3 candidate testing.
- Pre-specified decision: support H2 if the primary within-vs-between
  permutation p < 0.05 in the positive direction. Publicness features are
  supportive only if BH q < 0.05. Otherwise H2 is weakened for exact sharing.

### Assumptions and inferential strategy

- Exact sharing can arise from generation bias and sampling, not only
  selection; the within-vs-between contrast controls for overall publicness
  but a label-correlated cohort/batch structure could still create excess
  within-group sharing. Such a result would be an association, not evidence of
  antigen specificity.
- All repertoires have the same row count and nearly identical unique counts,
  reducing depth-driven confounding.
- Multiple secondary tests are labelled secondary and BH-controlled where
  stated; the primary test is single and pre-specified.

### Code and execution

Implemented in `work/experiment_0_2d/cycle02_v1.py`; execution status recorded
below.

### Observed result

Executed. Sharing is pervasive: 148,967 distinct sequences occur in >=2
repertoires and every one of the 4,950 repertoire pairs shares at least one
sequence (mean shared distinct sequences per pair = 1,221.2).

- Primary within-vs-between contrast: mean overlap 1,222.44 for same-label
  pairs vs 1,219.91 for opposite-label pairs (difference +2.53 sequences,
  ~0.2%). Permutation p = **0.0493** (two-sided relative to the permutation
  mean; permutation null mean of the within-pair mean was 1,221.17).
- Decomposition shows the excess is **not** in the positive group:
  pos-pos mean 1,212.53, neg-neg mean 1,232.35, pos-neg mean 1,219.91.
  One-sided permutation p (higher than null): pos-pos 0.862, neg-neg 0.080;
  pos-pos vs neg-neg difference p = 0.207.
- Publicness features: none survives BH (all q >= 0.134). Nominally, positive
  repertoires have a slightly lower fraction of their sequences shared
  (`own_shared_frac` 0.2094 vs 0.2158, Welch p = 0.027, BH q = 0.134); other
  features are null.
- Leave-one-out overlap with positives minus negatives: mean -9.91 (SD 10.03),
  i.e. positive repertoires share slightly *less* with positive than with
  negative repertoires. The nominal one-sample p (1.95e-16) is not valid as a
  standalone p-value because pair observations are dependent; the effect is
  ~0.8% of the overlap and opposite to a positive-label sharing signal.

### Checks

- The primary permutation uses 20,000 label permutations at repertoire level,
  preserving the pairwise dependence structure.
- All 4,950 pairs share at least one sequence, so the comparison is not
  dominated by zero-inflation.
- All repertoires have 25,000 rows and ~24,986 distinct sequences, so
  depth differences cannot explain the overlap levels.
- The positive direction of the primary statistic is contradicted by its
  decomposition and by the leave-one-out contrast; this inconsistency is
  reported rather than treated as a positive finding.

### Critique and alternative explanations

- The nominal primary p = 0.049 is borderline and was obtained in an
  exploratory run; the within-excess is ~0.2% and is entirely attributable to
  negative-negative pairs, while positive-positive overlap is *below* the
  permutation mean. This is not a label-specific positive signal.
- Background sharing is enormous (~1,221 shared sequences per pair), as
  expected from generation bias/public sequences; any weak label-related
  sharing is a tiny perturbation of that background.
- Exact sharing is sensitive to cohort/batch structure correlated with label;
  the negative-negative excess could reflect such structure (or a weak
  biological similarity), but the effect is too small and inconsistent to
  prefer either explanation.
- Multiple secondary tests were examined; after BH control no publicness
  feature is significant.

### Conclusion and hypothesis update

**Transparent scoring against the pre-specified criterion:** the literal
criterion (within-pair mean > between-pair mean, permutation p < 0.05) was
just met (p = 0.0493). Taken alone this is a borderline nominal same-label
sharing excess. However, the decomposition shows it is entirely a
negative-negative excess (positive-positive overlap is below the permutation
mean), the leave-one-out positive-vs-negative contrast is in the opposite
direction, no publicness feature survives BH, and the effect is ~0.2% of a
very large background. H2 as a *label-specific sharing* hypothesis is
therefore **not convincingly supported**; the result is recorded as weak and
ambiguous, not as a positive finding. It does not exclude individual
label-biased sequences (which aggregate sharing dilutes).

### Next experiment or stopping decision

Proceed to Cycle 3. Because sharing is pervasive and aggregate sharing is
uninformative, test the sharper hypothesis that individual sequences have
label-biased prevalence across repertoires. A sequence-level screen with
repertoire-level presence/absence, permutation-calibrated multiplicity
control, and internal split-half validation is the justified next step.

### Human intervention record

None.

---

## Cycle 3 — Sequence-level label-biased prevalence

**Cycle ID:** C3. **Code version:** `work/experiment_0_2d/cycle03_v1.py`.

### Hypothesis (stated before execution)

H3: Individual CDR3β sequences have label-biased prevalence across
repertoires (more common in one label group than the other) beyond what is
expected from label-independent public/generation background, and at least
some such sequences replicate their association in held-out repertoires.

### Rationale

Cycle 2 showed that aggregate exact sharing is dominated by a very large
label-independent background (~1,221 shared sequences per pair) and does not
separate labels. A sparse label-associated signal could nonetheless exist at
the level of individual sequences, diluted in aggregate sharing. This matches
the multiple-instance/low-witness-rate framing (NeurIPS-2020) and the
repertoire-driven motif/public-clonotype discovery rationale (IMR-340-0).

### Planned analysis

- Unit: repertoire (n = 100). Presence/absence of each distinct canonical
  sequence per repertoire (deduplicated).
- Sequence universe: sequences present in >=5 of the 100 repertoires. This
  pre-specified threshold excludes very sparse sequences (prevalence 2–4),
  whose association tests are unstable and would inflate multiplicity; the
  threshold is not tuned on labels.
- Statistic per sequence: two-proportion z for positive vs negative
  prevalence (equivalent to a 2x2 association test). BH FDR across the
  universe.
- Primary global test: number of sequences with BH q < 0.05. Null distribution
  from 500 repertoire-level label permutations, recomputing the entire
  sequence-wise screen and BH correction each time. p = (1 + #{null >= obs})/
  (1 + 500).
- Secondary internal validation: 50 random stratified 50/50 splits. In each
  discovery half, rank sequences by signed z and select the top 20
  positive-associated and top 20 negative-associated sequences. In the held-
  out half, score each repertoire as (number of positive-selected sequences
  present) minus (number of negative-selected sequences present); compute AUC.
  Calibrate each split by permuting the held-out labels 200 times. Report mean
  AUC, SD, and fraction of splits with permutation p < 0.05. This is internal
  split-half evidence, not independent validation, because the same 100
  repertoires are reused across splits.
- Pre-specified decision: support H3 if the primary global permutation
  p < 0.05. Treat split-half AUC as supportive only if clearly above 0.5 with
  a substantial fraction of splits significant. If the global test is null,
  H3 is weakened; if global is positive but split-half fails, interpret as
  multiplicity/overfitting rather than a reproducible candidate signature.

### Assumptions and inferential strategy

- Presence across repertoires is the only authorized sequence-level
  observation; repeated strings within a repertoire are not treated as
  abundance.
- Label permutation preserves repertoire-level dependence. Sequences are
  tested as features, not as independent labelled subjects.
- The >=5 prevalence threshold means findings apply only to moderately
  public sequences, not to private/rare sequences.
- A positive sequence-level result is an association; it does not establish
  antigen specificity or mechanism.

### Code and execution

Implemented in `work/experiment_0_2d/cycle03_v1.py`; execution status below.

### Observed result

Executed. Sequence universe (prevalence >=5): 10,164 distinct sequences.

- Primary global test: **0** sequences with BH q < 0.05 (minimum q = 0.287;
  minimum raw Fisher p = 2.82e-5). No sequence reached q < 0.10 either.
- Permutation null for the number of BH-significant sequences (500 label
  permutations): mean 0.06, 95th percentile 0, maximum 15 (the non-zero
  maximum reflects dependence among co-occurring sequences). Global
  permutation **p = 1.0**.
- Top nominal candidates were mostly *negative*-associated: e.g.
  `CAITRSTGNGEQYF` present in 5/50 positive vs 24/50 negative repertoires
  (difference -0.38, Fisher p = 5.0e-5, BH q = 0.287). The strongest
  positive-associated sequence was `CASSQYLNTEAFF` (40/50 vs 23/50,
  difference +0.34, Fisher p = 8.0e-4, BH q = 0.565). None survives
  multiplicity control.
- Split-half (50 stratified splits, top 20 sequences per direction): mean
  validation AUC for the combined score 0.520 (SD 0.076); positive-selected
  component 0.499, negative-selected component 0.462. Mean per-split
  validation-permutation p = 0.428; only 6% of splits had p < 0.05
  (chance ~5%); approximate global p = 0.33. The combined 0.52 is not a
  coherent signal: it arises because the negative-selected component is
  slightly anti-predictive in validation.

### Checks

- The prevalence threshold (>=5) was fixed before seeing labels and applies
  symmetrically to both groups.
- The global test recomputes the entire 10,164-sequence screen and BH
  correction under each label permutation, so multiplicity and dependence are
  calibrated by the permutation null.
- Split-half selection uses only the discovery half; validation AUC is
  computed on the held-out half with validation-label permutations.
- All three lines of evidence (global FDR screen, permutation null, split-half)
  agree on a null result.

### Critique and alternative explanations

- Power: with n = 100 repertoires, per-sequence tests of modest effect are
  underpowered after BH correction across ~10k sequences. A true weak
  association could be missed; the split-half result argues against a strong
  replicable subset but does not exclude many tiny effects.
- The >=5 prevalence filter deliberately excludes 138,803 sequences observed
  in only 2–4 repertoires, where private/rare label-associated sequences
  might reside. This is the main untested region at the exact-sequence level.
- Sequences with prevalence 38–50/50 cannot produce strong evidence even if
  biologically meaningful; the screen is best suited to intermediate
  prevalence.
- No candidate is proposed from this screen. Nominal top hits are exploratory
  and not multiplicity-controlled.

### Conclusion and hypothesis update

H3 is **not supported** for moderately public sequences (prevalence >=5):
there is no excess of label-associated sequences beyond the permutation
expectation, and top candidates do not replicate in held-out repertoires.
The data do not provide a sequence-level candidate under this screen.

### Next experiment or stopping decision

Proceed to Cycle 4 with a different, explicitly motivated representation.
Cycle 1 tested dense 1–2-mer composition; Cycle 3 tested exact sequences.
Neither tests short *local motifs* shared by non-identical sequences. Because
TCR similarity can be carried by short motifs even without exact identity
(IMR-340-0; TCRMatch), test whether 3-mer motif presence across repertoires
is label-associated. This is a distinct hypothesis, not a minor variation.

### Human intervention record

None.

---

## Cycle 4 — Short local motif (3-mer) presence association

**Cycle ID:** C4. **Code version:** `work/experiment_0_2d/cycle04_v1.py`.

### Hypothesis (stated before execution)

H4: Label-associated sequence structure exists at the level of short local
amino-acid motifs: the presence/absence of specific 3-mers across repertoires
differs by label beyond chance, even though dense 1–2-mer composition (Cycle 1)
and exact sequence prevalence (Cycle 3) did not.

### Rationale

Cycles 1 and 3 bracket the representation space at two extremes: dense global
composition and exact full-length identity. TCR similarity can be carried by
local motifs shared among non-identical CDR3s (IMR-340-0; TCRMatch k-mer
approach). A sparse motif signal would be diluted in global 2-mer composition
and invisible to exact-sequence tests. This is a distinct representation and a
distinct hypothesis, not a minor variation of failed tests.

### Planned analysis

- Unit: repertoire (n = 100). For each repertoire, the set of all 3-mers
  occurring in its distinct canonical sequences (length >=5, starts C,
  standard amino acids).
- Motif universe: 3-mers present in 5–95 of 100 repertoires. The lower bound
  removes near-private motifs, whose per-feature tests are unstable; the upper
  bound removes near-constant motifs with little discriminative information.
  Both bounds are pre-specified and label-independent.
- Per-motif statistic: two-proportion z on presence vs label; BH FDR.
- Primary global test: number of motifs with BH q < 0.05, calibrated by 500
  repertoire-level label permutations that repeat the entire screen and BH
  correction.
- Secondary internal split-half validation: 50 stratified 50/50 splits; in
  each discovery half select top 20 positive- and top 20 negative-associated
  3-mers by signed z; score held-out repertoires as (positive-selected motif
  count) minus (negative-selected motif count); AUC with 200 held-out-label
  permutations per split. Report mean AUC, SD, and fraction of splits with
  p < 0.05.
- Pre-specified decision: support H4 if global permutation p < 0.05 and the
  split-half result is consistent (mean AUC clearly > 0.5 with more
  significant splits than expected). If global is null, H4 is weakened. If
  global is positive but split-half fails, interpret as
  multiplicity/dependence artefact rather than reproducible motif signal.

### Assumptions and inferential strategy

- 3-mer presence is a coarse local-similarity representation; it does not
  establish shared specificity.
- Motifs are correlated within sequences; the permutation null and BH
  correction operate on the full screen, and the split-half provides a
  selection-independent check.
- Motifs present in <5 or >95 repertoires are outside the tested universe;
  conclusions do not extend to them.

### Code and execution

Implemented in `work/experiment_0_2d/cycle04_v1.py`; execution status below.

### Observed result

Executed. Motif universe: 2,953 3-mers present in 5–95 of 100 repertoires.

- Primary global test: **0** motifs with BH q < 0.05 (minimum q = 0.877;
  minimum raw Fisher p = 5.47e-4). No motif reached q < 0.10.
- Permutation null (500 label permutations, full screen + BH each time):
  mean 0.02 significant motifs, 95th percentile 0, maximum 3.
  Global permutation **p = 1.0**.
- Top nominal motifs were mixed in direction and none survived multiplicity:
  e.g. `DWM` present in 12/50 positive vs 29/50 negative (difference -0.34,
  Fisher p = 1.0e-3, BH q = 0.877); `VMI` 28/50 vs 13/50 (+0.30, p = 4.2e-3,
  q = 0.877); `WWW` 8/50 vs 0/50 (p = 5.8e-3, q = 0.877).
- Split-half (50 stratified splits, top 20 motifs per direction): mean
  validation AUC 0.499 (SD 0.066); positive-selected component 0.499,
  negative-selected 0.503; mean per-split validation-permutation p = 0.502;
  only 2% of splits had p < 0.05 (below the ~5% chance level). No replicable
  motif signal.

### Checks

- The prevalence bounds (5–95) were pre-specified and label-independent.
- The global permutation repeats the entire 2,953-motif screen and BH
  correction, so dependence among motifs and multiplicity are calibrated.
- Split-half selection is discovery-only; held-out AUC uses validation-label
  permutations.
- Global screen and split-half agree on a null result.

### Critique and alternative explanations

- 3-mer presence is a coarse representation. It cannot capture motif
  arrangements, longer motifs, physicochemical similarity, or V/J context.
- A true association spread thinly across many weak motifs may be
  underpowered with n = 100 repertoires and BH control across ~3k features.
- Motifs outside the 5–95 prevalence band (near-private or near-constant) were
  not tested.
- The split-half null argues against a strong replicable motif subset, but
  cannot exclude weak distributed effects.

### Conclusion and hypothesis update

H4 is **not supported**: short 3-mer presence does not show label-associated
structure beyond permutation expectation, and no motif replicates in held-out
repertoires.

### Next experiment or stopping decision

**Stop.** Four complementary representations (dense 1–2-mer composition, exact
aggregate sharing/publicness, exact sequence prevalence for moderately public
sequences, and 3-mer motif presence) all yield null or inconsistent results
with no surviving candidate. Further closely related variations would mainly
constitute significance hunting. Testing rare/private sequences or
V/J-dependent structure would require either a different representation
justified by external information or independent data not supplied here; the
latter also applies to any confirmation. The remaining budget is reserved for
the required synthesis and audit files. This is a valid negative/inconclusive
stopping point under the protocol.

### Human intervention record

None.
