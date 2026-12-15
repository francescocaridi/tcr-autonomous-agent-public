# Biological Background for the TCR Manual Agent Pilot

## Purpose of this document

This document provides the biological context needed to reason about T-cell receptor (TCR) repertoire data in the current exploratory project. It is intentionally limited to domain knowledge and biological/statistical interpretation. It does **not** prescribe a particular computational analysis, reveal the signal-generation mechanism of the benchmark data, or recommend a specific model, distance metric, clustering method, enrichment test, or feature representation.

The goal is to give the agent enough immunological context to formulate and evaluate its own hypotheses while preserving the exploratory nature of the task.

---

## 1. T cells and adaptive immune recognition

T cells are central components of the adaptive immune system. Their activity depends on recognition of antigen-derived peptides presented on the surface of cells by major histocompatibility complex (MHC) molecules. In humans, MHC molecules are encoded by highly polymorphic human leukocyte antigen (HLA) genes.

TCR recognition is therefore context-dependent: a receptor does not recognize a peptide in isolation, but rather a peptide presented in a particular MHC/HLA context. Different individuals carry different HLA alleles, which affects which peptides can be presented and can influence the composition of their TCR repertoires.

T cells can respond to antigens derived from pathogens, tumors, and self proteins. Antigen recognition may lead to activation, expansion, persistence, and memory formation of particular T-cell clones.

---

## 2. Structure of the conventional alpha-beta T-cell receptor

Most conventional T cells express a heterodimeric receptor composed of an alpha chain and a beta chain. Both chains contribute to antigen recognition.

Each chain contains complementarity-determining regions (CDRs). CDR1 and CDR2 are largely germline encoded and contribute strongly to interactions with the MHC molecule. CDR3 is the most variable region and is especially important for contacts with the presented peptide.

The beta-chain CDR3 sequence therefore contains substantial information relevant to antigen recognition, but it is not a complete description of receptor specificity. Specificity also depends on the paired alpha chain, other receptor regions, the presented peptide, and the MHC/HLA context.

Consequently, a beta-chain CDR3 sequence alone should not be interpreted as sufficient proof of antigen specificity.

---

## 3. Generation of TCR diversity

TCR diversity is generated during T-cell development through somatic gene-segment rearrangement.

- The alpha chain is assembled primarily from variable (V) and joining (J) gene segments.
- The beta chain is assembled from variable (V), diversity (D), and joining (J) gene segments.

Additional diversity is created by nucleotide insertions and deletions at the junctions between rearranged gene segments. These processes make the CDR3 region highly variable.

After receptor generation, thymic selection further shapes the mature T-cell repertoire by removing many nonfunctional or strongly self-reactive cells while retaining receptors compatible with functional immune recognition.

The theoretical diversity of possible TCR sequences is enormous, far larger than the number of T cells that can exist in one individual. Every observed repertoire is therefore only a tiny sample of the space of possible receptors.

---

## 4. What a TCR repertoire represents

A TCR repertoire is the collection of TCRs present in a biological source such as blood or tissue at a given time.

Repertoire sequencing provides only a sample of that underlying biological repertoire. Even deep sequencing captures only part of the total receptor diversity present in the organism.

This has several important consequences:

1. Failure to observe a sequence does not prove that the sequence is biologically absent.
2. Apparent sharing or non-sharing of receptors between individuals depends partly on sampling depth.
3. Differences in repertoire size and sequencing depth can affect the probability of observing rare receptors.
4. Repertoire measurements are snapshots of a dynamic immune system and may change over time.

The repertoire therefore contains both biological signal and substantial sampling variability.

---

## 5. Public and private TCRs

Some receptor sequences are observed in more than one individual, whereas others are observed only in a single sampled individual.

Sequences observed across multiple individuals are often called **public clonotypes**, while sequences observed only in one sampled individual are often called **private clonotypes**.

However, these terms describe observed sharing, not an absolute biological property. Whether a receptor appears public or private depends on cohort size, sequencing depth, the population being studied, and the probability that the receptor is generated.

Some receptor sequences may occur more frequently because the recombination process generates them relatively easily. Therefore, repeated observation of a receptor across individuals does not by itself prove shared antigen-driven selection.

---

## 6. Cross-reactivity and degeneracy of TCR recognition

TCR recognition is not one-to-one.

A single TCR can recognize more than one peptide-MHC target, a phenomenon known as cross-reactivity. Conversely, the same epitope can be recognized by multiple distinct TCRs.

This many-to-many relationship means that exact sequence identity is not required for related immune recognition. Distinct receptors may participate in similar immune responses even when their amino-acid sequences are not identical.

At the same time, sequence similarity does not prove shared antigen specificity. Similar receptors may have different functional targets, and dissimilar receptors may sometimes recognize the same epitope.

Sequence patterns can therefore provide evidence of biological association, but mechanistic claims require additional evidence.

---

## 7. Clonal expansion and repertoire composition

Following antigen exposure, T cells carrying relevant receptors may undergo clonal expansion. This can alter repertoire composition and make certain clones more abundant.

Clonal expansion can therefore be biologically informative, but its interpretation depends on whether quantitative abundance information is actually available.

In the current pilot dataset, only amino-acid sequence rows are supplied and no explicit clone-abundance measurements are provided. Repeated sequence strings must therefore not automatically be interpreted as direct measurements of in-vivo clonal expansion.

---

## 8. Sparse and heterogeneous immune signals

Only a small fraction of receptors in a repertoire may be related to a particular immune state. Most sequences in a positive-labelled repertoire may be unrelated to the label of interest.

Different individuals with the same immune state may also express different receptor sequences because of differences in HLA genotype, exposure history, receptor-generation stochasticity, sampling, and biological heterogeneity.

As a result, biologically relevant structure may be weak, sparse, distributed, or heterogeneous across repertoires. A negative result from one particular analysis does not by itself demonstrate that no biological signal exists.

---

## 9. Repertoire-level labels versus sequence-level interpretation

A central feature of repertoire studies is that labels are usually assigned to entire repertoires or individuals, while the biological relevance of individual receptor sequences is unknown.

A positive repertoire may contain tens of thousands of receptor sequences, only a small and unknown subset of which might be related to the labelled immune state.

Therefore:

- a sequence occurring in a positive repertoire is **not automatically a positive sequence**;
- sequences within the same repertoire are not independent labelled observations;
- the repertoire/sample is the natural independent unit for comparisons involving the supplied label;
- sequence-level candidates inferred from repertoire-level labels remain hypotheses unless independently validated.

This distinction is essential for avoiding pseudoreplication and overinterpretation.

---

## 10. Biological and technical confounding

TCR repertoires can vary for reasons unrelated to the phenotype or label under investigation.

Important biological sources of variation include:

- HLA genotype;
- age;
- previous or persistent infections;
- immune exposure history;
- geographic or population background;
- differences in T-cell subsets and tissue source;
- thymic and peripheral selection.

Important technical sources of variation can include:

- library preparation;
- amplification strategy;
- sequencing platform;
- sequencing run or batch;
- repertoire sampling depth;
- preprocessing and sequence filtering.

A pattern associated with a repertoire label may therefore reflect the target biology, a correlated biological factor, a technical artifact, or a combination of these.

Association should not be interpreted as mechanism without evidence that plausible alternatives have been considered.

---

## 11. Limits of biological interpretation from repertoire sequence data

Repertoire sequencing can identify statistical structure associated with immune states, but repertoire sequence data alone do not directly establish which antigen a receptor recognizes.

In particular:

- enrichment of a receptor in one group does not prove disease-specific antigen recognition;
- similarity between receptors does not guarantee identical specificity;
- a predictive model can exploit real or artifactual correlations without identifying a biological mechanism;
- an observed sequence-level association is not equivalent to a causal mechanism;
- biological validation may eventually require external receptor annotations, paired-chain data, HLA information, functional assays, or independent cohorts.

The strongest defensible interpretation depends on the evidence available from the current analysis.

---

## 12. Biological constraints specific to the current pilot

The current pilot provides TCR beta-chain CDR3/junction amino-acid sequences together with repertoire-level positive/negative labels.

For this pilot:

- only beta-chain junction amino-acid sequences are available;
- paired alpha-chain information is unavailable;
- full receptor sequence context is unavailable;
- individual receptor sequences do not have labels;
- explicit clone-abundance information is unavailable;
- the biological meaning of the positive/negative label is not established in the supplied information;
- V/J annotations are not available to the agent for analysis.

These limitations should constrain the strength of any biological claim.

The appropriate goal is therefore to investigate whether reproducible sequence-associated structure differs between labelled repertoires, while clearly separating:

1. statistical association;
2. predictive usefulness;
3. biological plausibility;
4. demonstrated antigen specificity or mechanism.

Only the first two can be established directly from the current pilot data. Biological plausibility can be discussed cautiously. Antigen specificity and mechanism require evidence beyond the supplied repertoire labels and beta-chain junction sequences.

---

## 13. Guidance for scientific reasoning

Use this document as domain knowledge, not as a prescribed analysis plan.

Do not assume that a particular type of sequence pattern must be present. Do not assume that any published computational strategy is appropriate for this dataset. Form hypotheses from the biological problem and the evidence observed in the supplied data.

When interpreting results:

- distinguish observation from explanation;
- consider alternative biological and technical explanations;
- account for incomplete sampling and repertoire heterogeneity;
- avoid treating repertoire membership as an individual-sequence label;
- do not infer antigen specificity from sequence association alone;
- treat weak, negative, and inconclusive findings as scientifically valid outcomes when supported by the evidence.

---

## Source basis

This background was curated from biological and interpretive material in:

- Vandoren R. et al., *Machine Learning for TCR Repertoire Epitope Annotation and Pattern Discovery*, Immunological Reviews (2026).
- Chronister W.D. et al., *TCRMatch: Predicting T-Cell Receptor Specificity Based on Sequence Similarity to Previously Characterized Receptors*, Frontiers in Immunology (2021).

Method-specific sections, benchmark signal-generation details, competition solutions, and explicit descriptions of the hidden or synthetic signal structure were intentionally excluded from this document.
