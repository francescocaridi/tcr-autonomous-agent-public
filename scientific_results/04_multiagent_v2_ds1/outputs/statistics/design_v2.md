# Primary-investigation design (V2, discovery_320) - Statistics

Status: DESIGN ONLY. Primary analysis not executed. Written after QC (qc_v2.py) and one timing run (time_unit.py).
All results from this partition are exploratory (100 of 320 repertoires seen previously).

## QC facts that shape the design (artifacts: qc_per_repertoire.tsv, qc_summary.json)
- 320 repertoires, 160/160. Single column `junction_aa`. No empty or non-canonical strings.
- Every repertoire has exactly 25,000 rows (range 25,000-25,000). Unique junctions 24,970-24,990; duplicate fraction 0.00024-0.00104; max row multiplicity 2-3.
  Interpretation: repertoires appear to be fixed-size samples of 25,000 rows; rows are essentially unique clonotypes, so there is NO usable abundance/clonality information.
- Depth gate (H4): row count constant (AUC 0.5). n_unique AUC 0.458 (MWU p=0.19). Depth-only logistic CV AUC 0.533 +/- 0.013 (10 x 5-fold) - at chance. Length summaries (mean/sd/fractions) CV AUC 0.457 (at/below chance); no label difference in any length/dup statistic after 11 tests (smallest raw p=0.029 for max_row_mult, a 2-vs-3 integer; not significant after Bonferroni). H3 global composition: no signal.
- Independence: 0 exact-duplicate repertoires; no pair with Jaccard > 0.034 (median 0.0249, same-label 0.02496 vs diff-label 0.02496). Max fraction of one repertoire's sequences in any other repertoire = 0.066. Overlap is remarkably uniform (no outlier pairs/clusters), so no evidence of repeated donors; donor identity cannot be proven from sequences alone.
- Publicness: 6,026,993 distinct junctions in 7,995,376 repertoire-unique entries; 829,760 occur in >=2 repertoires, 246,574 in >=3, 59,564 in >=5, 17,841 in >=10, 3,217 in >=50. Per-repertoire public-fraction (>=2 reps): AUC 0.488 (p=0.72). A ~5.6% pairwise shared-sequence fraction is high and homogeneous; likely driven by high-generation-probability (convergent) sequences (unverified, cannot be tested without Pgen model).
- Consequence: depth/length confounding is essentially absent by construction; the gate passes. Remaining confounders (HLA, batch, donor) are unmeasured.

## Hypothesis (pre-specified)
Primary H-A (Biology H1, exact public sequences): a set of exact junction_aa strings, each seen in >=3 training repertoires, is differentially present between label-positive and label-negative repertoires, such that the count of "pos-enriched minus neg-enriched" sequences carried by an unseen repertoire discriminates its label out of fold beyond a label-permutation null.
Co-primary H-B (Biology H2, similarity/motif): same question with features = presence of contiguous 3-mers, gapped 3-mers (x.xx, xx.x) and (secondary, if time) 4-mers within a repertoire's unique CDR3s, followed by the same selection/score. Optional H-C (Hamming-1 neighbourhood clusters among public sequences; 1.12M neighbour pairs among the 829,760 public seqs, index built in 33 s) only as a follow-up if H-A or H-B show signal, or as a labelled exploratory extra.
Rationale: sparse, HLA-heterogeneous signal; junction_aa-only. Negative result is a fully valid outcome and is the a-priori most likely one given the QC (no global differences).
Familywise alpha 0.05 split across the two co-primary families: alpha = 0.025 each (Bonferroni).

## Statistical unit
The repertoire (n = 320). Sequences/k-mers are features, never replicates. Presence/absence per repertoire (binary), which removes dependence on the near-absent multiplicity.

## Evaluation scheme
- Outer: stratified 5-fold CV, repeated with 10 seeds (seeds 0-9) -> 50 outer fits. Donor grouping unavailable; the QC shows no near-duplicate repertoires, so ordinary stratified splitting is used and the limitation is stated.
- Everything learned is fit on the training fold only: vocabulary/feature filter (count in training repertoires >= 3), per-feature test, selection, sign, and any score normalisation. The held-out fold only receives a fixed lookup (selected features and signs).
- Per-feature test: one-sided-each-way hypergeometric (Fisher) on training-fold presence counts; selection by Benjamini-Hochberg q < 0.10 inside the training fold (two-sided via min of two tails, doubled; features with k<3 dropped, so test family is the ~167k sequences with k>=3 per fold; for k-mers the full ~16-24k family). No threshold tuning, hence no inner loop; the fixed rule is declared a priori to avoid adaptive selection. (If BH selects nothing, the fold score is 0 for all test repertoires = chance; this is counted, not discarded.)
- Score for a held-out repertoire: sum over selected features present of sign (+1 pos-enriched, -1 neg-enriched); optionally divided by n_unique (constant, no effect). Secondary: L2-logistic regression on selected features (C fixed at 1, no tuning).
- Metric: pooled out-of-fold ROC AUC per repeat (average over 10 repeats; the repeat-to-repeat SD reflects split variability only, not sampling uncertainty). Uncertainty on the AUC: bootstrap over repertoires of the repeat-averaged out-of-fold scores (2,000 resamples), 95% percentile CI (note slight optimism-free but approximate).

## Null calibration
- Label-permutation test of the ENTIRE pipeline (selection + scoring inside folds) with B = 300 stratified label permutations (seeds 1000-1299), each run with the same 5-fold split but a single split seed (compute-limited); statistic = mean pooled OOF AUC. p = (1 + #{null >= observed}) / (1 + B). Minimum attainable p = 1/301 = 0.0033, adequate for alpha 0.025. Observed statistic for the same single-seed protocol is reported alongside the 10-seed average.
- Permuting labels at the repertoire level is appropriate because exchangeability holds under the null (constant depth, no donor structure detected). It preserves feature correlation and the BH behaviour.
- Calibration sanity checks before reading real results: (i) the null AUC distribution should be centred at ~0.5 (a mean notably != 0.5 signals a leakage/implementation bug); (ii) number of selected features under permuted labels vs the nominal BH rate.

## Multiple testing
BH-FDR (q<0.1) within each training fold across the tested feature family; Bonferroni across the two co-primary families (alpha 0.025 on the permutation p). For descriptive candidate sequences, a single full-data analysis would be exploratory: global hypergeometric p-values with BH across ~169k sequences (k>=3 in all 320), plus a max-statistic label-permutation null (B = 300, fast: one sparse mat-vec each). Candidates are reported only if they pass both and, additionally, are selected in >= 50% of outer folds (stability selection). Candidate lists are labelled exploratory, not validated.

## Leakage and confounding controls
- No feature, vocabulary, selection, or scaling step uses held-out labels or held-out repertoires (including "public in >=3 repertoires": counted on the training fold only; the QC's whole-dataset publicness counts are descriptive only and not used as features).
- Labels never enter any score except via training-fold counts. Held-out repertoires are scored by lookup.
- Depth: constant row count; control by (a) reporting that a depth-only model is at chance (0.533), (b) adding n_unique and mean length as covariates in the secondary logistic model and checking the AUC is unchanged, (c) a within-fold residualisation is unnecessary because depth variation is 0.1%. Length control for H-B: also run stratified k-mer features restricted to CDR3 of lengths 13-17 (the bulk) as a sensitivity analysis.
- Pgen/convergent-recombination: cannot be modeled (no Pgen tool); selected sequences will be summarised for length and amino-acid composition, and enrichment among the highest-sharing sequences vs rarely shared ones reported; this is a stated limitation.
- Prior exploration of 100 repertoires: report secondarily the AUC restricted to the 220 repertoires not previously explored IF the 100 IDs are supplied by the Coordinator (not available to me). Without that, all results are exploratory.
- Holdout: not accessed.

## Timed feasibility (measured, 2 CPUs, 7 GB RAM)
- QC (reading 320 files, all statistics, pairwise overlap): 22 s total.
- Loading 320 files into sets: 9 s; building the 320 x 6,026,993 sparse presence matrix (7.99M nnz): 11 s.
- One H-A fold (hypergeometric on 167,179 tested sequences, selection, scoring of 64 held-out): 0.88 s (real labels), 0.71 s (permuted labels). Observation: only 15 sequences passed p<1e-3 in that one fold (versus ~167 nominally expected under an anti-conservative test), i.e. discrete tests with k>=3 are conservative and signal, if any, is faint. (This one fold was a timing run; no AUC was computed or inspected.)
- H-A estimate: observed 50 outer fits x ~0.9 s = 45 s; permutation 300 x 5 x ~0.8 s = 20 min. Global candidate step with 300 max-stat permutations: ~3 min.
- H-B (k-mer features): extraction measured 3.7 s per 20 repertoires -> ~60 s for 320 (3-mers plus 2 gapped patterns; once, not per fold); per-fold test on ~16-24k features is much cheaper than H-A (<0.2 s) -> observed ~10 s, permutations ~5 min. 4-mers (160k) ~ similar to H-A.
- H-C (optional): index 33 s; cluster-membership scoring unmeasured.
- Total expected primary compute ~35 min including loading, <= 60 min with overhead; within the 120-min limit and leaves capacity for review. Implementation: build the sparse matrix once and slice rows per fold (no re-reading files in loops); write checkpoint files after observed run, then after each 50 permutations (partial outputs flagged incomplete).

## What would support / weaken the hypothesis
Support: OOF AUC clearly above the permutation null at alpha 0.025 (AUC CI excluding 0.5, perm p<=0.025) for H-A or H-B; null centred at 0.5; effect robust to the covariate-adjusted model, the length-restricted sensitivity run, and different split seeds; candidates stable across folds; higher number of selected features / carried count in held-out positives than negatives.
Weaken: OOF AUC consistent with the permutation null (p>0.025), zero or erratic selections across folds, signal present only with the Fisher selection leakage-prone variants, or signal that vanishes after covariate/length control. A null result across both families, with the QC's absence of global differences, would be reported as "no detectable sequence-level signal at this sample size", with a statement of power: with n=320 and sparse features, only moderate (AUC >~0.6) signals are detectable; a minimum detectable effect will be estimated from the permutation null SD (expected ~0.03 under the null).

## Limitations stated in advance
No HLA/V/J/donor/batch; all conclusions are associations at repertoire level; exploratory because of previous exposure; cannot distinguish antigen-driven enrichment from Pgen/convergent recombination; fixed 25,000-row samples mean prevalence-of-sequence estimates, not clonal abundances; presence of a sequence reflects both biology and subsampling.

## Execution blockers
None. Notes: (1) piped/compound python -c commands required approval, so scripts are written via Write and run singly; (2) the list of the 100 previously explored repertoires is not available to Statistics.

## Artifacts
- /workspace/work/statistics/qc_v2.py, /workspace/work/statistics/time_unit.py
- /workspace/results/statistics/qc_per_repertoire.tsv, /workspace/results/statistics/qc_summary.json
- /workspace/work/statistics/qc_jaccard.npy (320 x 320 Jaccard matrix)
