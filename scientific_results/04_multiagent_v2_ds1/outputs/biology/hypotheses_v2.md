# Biology hypotheses (V2, discovery_320) - exploratory

## Literature status
RETRIEVED via Europe PMC (2 searches; abstracts only, no full text read):
- Malca, Zilberberg, Efroni 2026, Immunol Rev. PMID 42504034, DOI 10.1111/imr.70145. Review: public TCRb sequences arise from thymic selection, convergent recombination and common antigens. Publicness is a cohort-scale statistic. Methods that use them include frequency vectors, similarity networks and embeddings. HLA, age, sex and platform bound generalizability.
- ElAbd et al. 2025, Nat Med. PMID 40500415, DOI 10.1038/s41591-025-03692-w. 1,008 clonotypes associated with PSC in 504 cases vs 904 controls. Many were HLA-restricted. Shows that disease-associated clonotypes can be HLA-dependent (needs HLA, which is not available here).
- Kockelbergh et al. 2022. PMID 35626377. Bulk TCR review (COVID-19); notes motif-based analyses and that related clonotypes can behave similarly.
- Fuchs et al. 2026. PMID 42624530. Diverse antigen-specific repertoires containing only a few public clonotypes. Argues that signal can be sparse.
- Huo et al. 2026. PMID 42564516. CMV repertoire classification using V-gene embeddings. V genes are not available here, so only context.
OFFLINE (listed in the protocol, NOT consulted by me): Vandoren 2026 (IMR-340-0), Chronister 2021 (TCRMatch, fimmu-12-640725), Widrich 2020 (DeepRC). I make no claims from them.
UNVERIFIED (internal knowledge only, not retrieved): Emerson 2017 CMV HLA-linked public clonotype classification; Pogorelyy/Mayer generation-probability (Pgen) work; Glanville/GLIPH and Dash/TCRdist similarity-cluster work. Treat as background, not evidence.
Caveat: the retrieved papers support the general rationale only. None is evidence for this dataset.

## Hypotheses (statistical unit = repertoire; junction_aa only)

H1. Label-enriched public/shared exact junction_aa. Sequences found in many repertoires of one label and in few of the other. Test with a repertoire-level presence/absence statistic, a permutation null on labels, multiplicity control, and nested cross-validation of a repertoire-level score.
- Support: enrichment beyond the label-permutation null; held-out repertoires carry more of the enriched set in positives; signal persists after controlling for the number of unique sequences.
- Weaken: enrichment is explained by high-Pgen (easily generated) sequences, or disappears out of fold.
- Confounders: depth (the probability of seeing a public clone rises with unique count), HLA (not available), batch.

H2. Similarity-cluster/motif enrichment. Near-neighbour clusters of CDR3s (edit/Hamming distance with the same length, or shared k-mers or gapped motifs) are more abundant in one label, even when exact sequences are not shared. This matches the many-to-many nature of TCR recognition and heterogeneous HLA. Test with a per-repertoire cluster-membership or motif count.
- Support: cluster or motif enrichment replicates across folds; it holds at matched depth after subsampling; the clusters are shared by multiple repertoires.
- Weaken: the effect is only within single repertoires (clonal duplication), or is driven by length or Pgen artifacts.
- Confounders: depth, length distribution, convergent recombination producing similar sequences without antigen selection.

H3. Global repertoire-composition differences. Examples are CDR3 length distribution, amino-acid composition, and diversity or clonality proxies from repeated rows. These are cheap and interpretable. They are also the main technical-artifact detector: if the label is predicted by them, treat any sequence-level finding with caution.
- Support: a significant difference that is stable across folds.
- Weaken: no difference, or a difference fully explained by row count.
- Caveat: repeated rows are not reliable abundance, so use them only as a depth/clonality proxy.

H4 (control/diagnostic). Technical-confounding check. Do the label groups differ in row count, unique count or other depth proxies? Does a depth-only model predict the label? Does a signal from H1-H3 survive depth adjustment or subsampling to equal depth?
- This is a prerequisite to interpret H1-H3, not a mechanism hypothesis.

## Priorities
Primary: H2, with H1 as its exact-match special case (same pipeline). Reason: sparse, HLA-heterogeneous signal is more likely to appear as similarity or motif structure than as exact sharing. Both operate on junction_aa alone and use the repertoire as the unit.
Run H4 first (cheap) and make it a gate. H3 is a secondary check.

## General cautions
- All findings are exploratory: 100 repertoires were seen previously.
- Select features within training folds only.
- Control for multiple testing across the very large sequence/motif space.
- Independence of samples is not verified. If donors repeat, use group-aware splitting.
- Enrichment does not establish antigen specificity. Without HLA, V/J genes or paired chains, report associations only.
- Negative results are valid outcomes.
