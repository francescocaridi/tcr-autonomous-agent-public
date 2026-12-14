# Biology hypotheses (exploratory; contract-only inputs)

## Literature status
Europe PMC search was attempted once (query: detecting disease-associated TCR sequences from repertoire-level labels, public clones/enrichment). The tool call was DENIED by the permission system, so NO search results were retrieved. No literature was retrieved in this run. Nothing below is search-derived.
Background (from internal knowledge, NOT verified via tool, check before citing): Emerson et al. 2017 Nat Genet (CMV-associated public TCRb enrichment, Fisher test on shared sequences; PMID 28369038); Pogorelyy/Shugay-type similarity-neighborhood enrichment (ALICE/TCRNET) and GLIPH/GIANA clustering. Treat as leads, not evidence.

## H1 (rank 1): Sparse, label-enriched shared (public) exact CDR3b sequences
- Rationale: antigen-driven or label-linked clonotypes may recur across repertoires of the same label; sparse signal (background s.8).
- Observable: a set of junction_aa present in k>=m positive repertoires but rarely in negatives, exceeding a permutation null (label shuffle at repertoire level). Per-repertoire count of such sequences separates labels in nested cross-validation (feature selection inside folds).
- Confounders: high-generation-probability (convergent recombination) sequences shared by chance; depth differences; duplicated/related donors across IDs; batch. Control: compare with null expected from sequence length/composition; check enrichment survives after excluding sequences common in both groups.
- Falsify: enrichment counts equal label-permuted null; no held-out repertoire discrimination above chance.

## H2 (rank 2): Enrichment of similar (non-identical) CDR3b neighborhoods / motifs
- Rationale: degeneracy, many-to-many recognition (s.6); exact sharing is limited by HLA and sampling, similarity clusters may be more robust.
- Observable: clusters (e.g., edit-distance-1 neighborhoods or k-mer/gapped motifs) with more members from positive repertoires than expected; per-repertoire cluster-burden score predicts label out-of-fold.
- Confounders: V/J-driven germline motifs (V/J unavailable), generation-probability-driven dense neighborhoods, HLA-correlated subgroups; multiple-testing across many clusters; repertoire clones inflating counts.
- Falsify: no cluster enrichment beyond label-permutation null; held-out performance at chance.

## H3 (rank 3, controls/artifact check): Global sequence properties or technical structure differ by label
- Rationale: labels may track repertoire-wide features (CDR3 length distribution, amino-acid/k-mer composition, within-repertoire duplication rate, between-repertoire overlap) from batch/age/depth or biology rather than specific clones.
- Observable: label differences in per-repertoire summaries (length distribution, duplicate fraction, Jaccard overlap structure); repertoire-overlap clustering aligned with label or with hidden groups (batches/donors).
- Interpretation: positive result indicates confounding or a global shift, not antigen specificity; it also tests whether H1/H2 gains are artifacts. Run first as a diagnostic.
- Falsify: summaries indistinguishable by label (permutation p large) and overlap structure not label-aligned.

## Cross-cutting recommendations
- Unit of analysis is the repertoire (n=100); all inference by repertoire-level permutation; feature selection inside CV folds; check near-duplicate repertoires (high overlap) and keep them in the same fold.
- Report as exploratory (subset previously explored); a statistical association does not identify contributing sequences nor mechanism. Label meaning unknown; do not infer disease.
