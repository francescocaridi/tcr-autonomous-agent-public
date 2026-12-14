# Pre-registered analysis plan (written before inspecting any data values)

Author: ML/Statistics Specialist
Date: 2026-11-16
Status: exploratory; subset previously explored; no holdout used.

## H0/H1

**Question Q1 (binding, from `work/coordination/decisions.md` D3).**
Is the repertoire label associated with out-of-sample-predictable structure in the
composition of junctional CDR3beta short sub-sequences (k-mers), beyond (a) global CDR3
length / amino-acid composition and (b) depth/duplicate proxies?

**H1 (primary).** Among repertoires, the label is associated with the relative frequency of a
*m minority* of junctional k-mers (k=3,4), such that a motif set estimated on training
repertoires yields held-out repertoire scores that separate labels better than (i) chance,
and (ii) the B3 baseline.

Rationale: TCR-pMHC contact is mediated by short CDR3 stretches; antigen-driven convergence
can produce sub-sequence-level sharing without clonotype identity. H1 is nested over H2
(global composition is k=1 + length) and H4 (depth proxies), so a null or "H2/H4 explains
it" outcome is informative.

**Falsifiers (pre-specified).** Any of:
(a) pooled out-of-fold AUC not beyond the repertoire-level permutation null;
(b) no incremental value of junctional k-mers over B3 (delta AUC CI includes 0, permutation
    p for the paired difference not small);
(c) effect carried by anchor-spanning k-mers only (V/J-usage proxy), with junctional-only
    endpoint at null.

## Design

- **Statistical unit:** repertoire (n=100; 50/50). One row per repertoire. Labels never
  propagated to sequences. All splits and permutations grouped at repertoire level
  (a repertoire appears in exactly one fold; permutation permutes labels across
  repertoires).
- **Primary weighting:** distinct `junction_aa` counted once (unique sequences).
  Declared sensitivity: row-weighted (repeated strings = row multiplicity, NOT abundance),
  and equal-unique-count subsampling.
- **Anchor split (hypotheses.md §1).** Per sequence: strip a leading `C` if the first
  residue is C; strip a trailing `F` or `W` if present. Definition, fixed a priori:
  - *junctional k-mer*: window entirely inside the trimmed interior `seq[start:end]`.
  - *anchor-spanning k-mer*: window that includes at least one trimmed position.
  The two sets are disjoint and their union is the set of all k-mers of the full string.
- **Fixed base transform (no fold dependence):** per repertoire, k-mer counts over unique
  sequences -> relative frequency `f` (sum to 1 over that feature set) -> `x = sqrt(f)`
  (Hellinger). No label use.

## Endpoints (pre-specified; primary first)

| id | features | role |
|---|---|---|
| P_JNC34 | junctional k=3 + k=4 | primary |
| P_JNC3, P_JNC4 | junctional k=3 / k=4 separately | secondary (multiplicity) |
| P_ANC34 | anchor-spanning k=3 + k=4 | secondary, V/J-usage-like only |
| B1 | unique-seq length moments/quantiles + 20 AA frequencies of trimmed interior | mandatory baseline (H2) |
| B2 | unique count, duplicate fraction, multiplicity moments, singleton fraction, log k=4 richness x2, Shannon entropy | mandatory baseline (H4) |
| B3 | B1 + B2 | mandatory comparator for Q1 |
| F_JNC34 | B3 + P_JNC34 jointly (screening over the union) | incremental-value model |
| F_DENSE | all junctional k-mers, no screening | sensitivity (dense, not sparse) |

## Estimator (identical machinery for all endpoints; cheap enough to re-run in every permutation)

- Screening: inside training data only, standardized mean difference
  `d_f = (mean_pos - mean_neg) / sd_f`; keep the top `M` features by `|d_f|`.
  `M` in {50, 200, 1000} (plus "all" for F_DENSE).
- Predictor: L2-penalized linear least squares on y in {-1,+1} (ridge; solved in the dual
  when p > n), scores used for ranking. `lambda = c * mean(diag(X X^T))`, `c` in
  {1e-4, 1e-3, 1e-2, 0.1, 1}.
- Inner 5-fold CV *within* the outer training set selects (M, c) by mean inner AUC.
  Feature standardization (mean/SD) is fit on the outer training set and reused for the
  inner folds (documented approximation; no outer-test information used anywhere).
- Outer: stratified 5-fold at repertoire level, repeated with 5 fixed seeds; the *pooled
  out-of-fold* predictions of each repeat give one AUC.

## Inference

1. **Permutation null (primary):** repertoire-level label permutation; the *entire*
   pipeline (screening + inner-CV selection + standardization + fit + scoring) is re-run
   inside each permutation. Planned N = 500 permutations (subject to a benchmark; reduced
   N is reported). Monte-Carlo p = (1 + #{null >= obs}) / (N + 1); resolution stated.
2. **Effect size + uncertainty:** AUC with 95% percentile bootstrap CI over repertoires
   (2000 resamples of the 100 repertoires, pooled OOF scores of the canonical repeat),
   plus mean score difference (positive - negative) with CI. 5 repeat seeds give a
   split-stability spread.
3. **Incremental value:** delta AUC = AUC(F_JNC34) - AUC(B3) on identical folds/repeats,
   bootstrap CI of the paired difference, and a permutation null of the *difference*
   computed from the same permutations.
4. **Multiplicity:** the primary endpoint is single and pre-specified. BH-FDR across the
   secondary endpoints' permutation p-values is reported.

## Robustness (budget-limited, pre-specified)

- 5 repeated CV seeds (split stability).
- Row-weighted features (declared sensitivity, not primary).
- Equal-unique-count subsampling (5000 unique sequences/repertoire, fixed seed).
- Influence: remove the 5 repertoires with the largest |score| departure and recompute AUC.
- Dense (all-feature) junctional model vs sparse screening.

## Feasibility

Stream per file (no 2.5M-row frame). k=4 vocabulary 26^4 = 456,976; dense uint32
100 x 456,976 ~ 183 MB per feature set, dropped to observed columns before saving.
Target wall clock <= 35 min, memory <= 2 GiB. Benchmark on 3 files before the full run;
if the benchmark exceeds the budget, M-permutation count and repeats are reduced and this
is recorded in the run log.

## Wording boundary

Report (a) repertoire-level statistical association, (b) within-subset out-of-sample
predictive usefulness. Anything about contributing k-mers is a hypothesis, not an
identified label-associated sequence. No mechanism, antigen specificity, donor
independence or clinical meaning. Anchor features may reflect V/J usage.
