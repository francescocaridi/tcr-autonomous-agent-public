# Literature Usage Log — Experiment 0.2D

All publications are from the approved local corpus
`/workspace/background/literature_v1/`. No online retrieval was used.
Entries are recorded as consultations occurred. TXT extraction was used;
PDFs were not independently re-checked, so extracted text is the
representation actually consulted (stated limitation).

---

## Consultation 1 — `IMR-340-0`

- **File:** `background/literature_v1/text/IMR-340-0.txt`
- **Identified work:** Vandoren et al., "Machine Learning for TCR Repertoire
  Epitope Annotation and Pattern Discovery", Immunological Reviews (review).
- **When:** before Cycle 1 planning.
- **Question motivating consultation:** What kinds of sequence-derived
  representations and repertoire-level patterns have been used to search for
  label-associated TCR structure, and what caveats apply?
- **Claims/ideas obtained (literature claims, not data evidence):**
  - Repertoire-driven ("top-down") approaches analyse unannotated repertoires
    from cohorts to identify enriched clusters, motifs and public clonotypes
    (abstract/introduction, e.g. lines ~117–130, ~446–476).
  - Sequence similarity, public clonotypes and repertoire overlap have been
    used to identify disease- or exposure-associated TCRs (lines ~65–66).
  - Representation choices include local sequence motifs, physicochemical
    properties and similarity-based grouping (lines ~212–271, ~482).
  - The review stresses that sequence similarity does not necessarily
    translate into similar TCR specificity (lines ~348–349).
- **Influence:** Motivated (i) a first broad test of repertoire-level
  amino-acid composition and (ii) later planned tests of exact/shared
  sequence structure. Did not prescribe a specific model or threshold.

## Consultation 2 — `fimmu-12-640725`

- **File:** `background/literature_v1/text/fimmu-12-640725.txt`
- **Identified work:** Chronister et al., "TCRMatch: Predicting T-Cell
  Receptor Specificity Based on Sequence Similarity to Previously
  Characterized Receptors", Frontiers in Immunology (2021).
- **When:** before Cycle 1 planning.
- **Question motivating consultation:** Are short k-mer representations a
  reasonable way to summarize CDR3 similarity, and what are their limits?
- **Claims/ideas obtained:**
  - The paper compares seven sequence-similarity metrics and reports that a
    comprehensive k-mer matching approach performed best for its task
    (abstract, lines ~39–43; Table 1, lines ~178–184).
  - CDR3β sequence similarity to known receptors is used as a prediction
    device; similarity is a statistical/algorithmic construct (lines ~194–209).
- **Influence:** Supported using short k-mer composition as a simple,
  interpretable representation in Cycle 1. It was *not* assumed that k-mer
  similarity establishes antigen specificity, and no TCRMatch model was
  applied.

## Consultation 3 — `NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper`

- **File:** `background/literature_v1/text/NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper.txt`
- **Identified work:** Widrich et al., "Modern Hopfield Networks and Attention
  for Immune Repertoire Classification" (NeurIPS 2020).
- **When:** before Cycle 1 planning.
- **Question motivating consultation:** How should the repertoire/sequence
  relationship be framed statistically when only repertoire-level labels are
  available?
- **Claims/ideas obtained:**
  - Immune repertoire classification is a multiple-instance learning problem:
    a bag (repertoire) is labelled, instances (receptor sequences) are
    unlabelled (lines ~51–53, ~109–124).
  - Witness rates (fraction of label-relevant instances) can be extremely low
    (down to ~0.01%) (lines ~111–114).
- **Influence:** Reinforced the protocol-mandated rule that the repertoire is
  the statistical unit and that sequence-level candidates inferred from
  repertoire labels are hypotheses. Motivated explicit attention to low
  witness rate / sparse signal in later candidate-discovery design. No DeepRC
  code or pretrained model was used.

No other publication from the corpus was consulted before or during the run
(unless later entries are added below).
