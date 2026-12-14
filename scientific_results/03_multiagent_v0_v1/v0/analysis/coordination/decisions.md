# Coordination decisions — Cycle 1

Date: 2026-11-16

## D1. Data contract fixed before hypothesis generation
Verified contract recorded in `work/coordination/data_contract.md` and communicated to
Biology before any executable hypothesis was requested. No abundance, V/J, HLA, paired
chain, or clinical covariates assumed.

## D2. Hypothesis portfolio received (Biology)
4 competing hypotheses (H1 sparse junctional k-mer structure; H2 global
composition/physicochemical shift; H3 inter-repertoire similarity/public component;
H4 technical depth/duplicate artefact). H1 recommended as primary because it (i) has
direct literature precedent for a disease label recoverable from unpaired TCRβ
sub-sequences, (ii) nests H2/H4 as internal baselines, (iii) yields one repertoire-level
statistic (n=100), (iv) fits the compute envelope.

## D3. Selected primary scientific question
**Q1:** Is repertoire label associated with out-of-sample-predictable structure in the
composition of junctional CDR3β short sub-sequences (k-mers), beyond what is explained by
(a) global CDR3 length/amino-acid composition and (b) available depth/duplicate proxies?

Rationale: tests repertoire-level association with leakage-safe evaluation and explicit
competing explanations, while keeping the sequence-level claim at "candidate contributing
features" status.

## D4. Pre-specified inferential requirements for Statistics
1. Repertoire is the unit; all splits/permutations grouped at repertoire level.
2. Vocabulary construction, feature selection, normalization, tuning fit inside training
   folds only (nested CV for any out-of-sample estimate).
3. Permutation null at repertoire level and must re-run selection per permutation.
4. Report effect size + uncertainty, not only p-values; control multiplicity.
5. Primary feature weighting on unique sequences; row-weighting only as declared sensitivity.
6. H2-only (length + AA composition) and H4 depth-proxy baselines mandatory.
7. Feasibility: stream per-file; do not concatenate 2.5M rows; <= 2 GiB; target <= 35 min.
8. Save intermediate matrix, predictions, metrics, run log; exact paths in report.

## D5. Interpretation boundary
Only (a) repertoire-level statistical association and (b) within-subset out-of-sample
predictive usefulness can be claimed. Contributing k-mers are hypotheses, not identified
label-associated sequences. No mechanism, antigen specificity, donor independence, or
clinical meaning. Exploratory because subset previously explored; no holdout used.
