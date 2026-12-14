# Literature Usage Log — Experiment 0.2D2

This log records consultations of the approved local corpus
(`background/literature_v1/`). It is maintained during the run. No external
scientific literature or web resource was consulted.

Notation: "consulted" means the extracted TXT was actually read in the stated
section; page numbers are from the manifest or the printed article where
identifiable; TXT line ranges are approximate.

---

## Entry L0 — Mandatory initial familiarization (before Cycle 1)

**Date:** 2026-11-09

**Publications consulted:**
1. `1205.6031v2` — Shen et al., "Towards a Mathematical Foundation of
   Immunology and Amino Acid Chains".
2. `1906.04881v1` — Tu et al., "Multiple Instance Learning with Graph Neural
   Networks".
3. `2609.19644v1` — Nam et al., "ScientistTwo: Pioneering the Human Knowledge
   Frontier with Autonomous AI".
4. `IMR-340-0` — Vandoren et al., "Machine Learning for TCR Repertoire Epitope
   Annotation and Pattern Discovery".
5. `NIPS-2017-inductive-representation-learning-on-large-graphs-Paper` —
   Hamilton et al., "Inductive Representation Learning on Large Graphs".
6. `NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper`
   — Widrich et al., "Modern Hopfield Networks and Attention for Immune
   Repertoire Classification".
7. `fimmu-12-640725` — Chronister et al., "TCRMatch: Predicting T-Cell Receptor
   Specificity Based on Sequence Similarity to Previously Characterized
   Receptors".

**Sections examined:** recorded paper-by-paper in
`literature_familiarization.md`, including TXT line ranges, methods, results,
limitations and unread material.

**Scientific questions motivating the consultation:**
- What sequence representations and similarity concepts have been proposed for
  TCR/CDR3 data?
- How have repertoire-level (bag-level) labels been handled statistically?
- What confounders, multiplicity problems and interpretation limits are
  recognized in the field?
- Are there methodological cautions relevant to a small (100-repertoire)
  labelled dataset with only CDR3β amino-acid sequences?

**Claims/ideas obtained and influence:**
- *From `IMR-340-0`*: top-down repertoire analyses can use enrichment,
  sharing/clustering or convergence; signals may be sparse; sequence similarity
  alone does not establish specificity; technical/batch and biological
  confounding can dominate; multiple testing is severe. → Motivated using the
  repertoire as the statistical unit, permutation-based global inference, and
  cautious interpretation.
- *From `NeurIPS-2020...`*: repertoire classification is a multiple-instance
  problem with very low witness rate; attention/pooling can succeed while only
  a small subset of sequences drives the label; predictive performance does not
  localize the signal. → Motivated separating a global composition test from
  sequence-level candidate discovery.
- *From `1205.6031v2` and `fimmu-12-640725`*: alignment-free k-mer and
  substitution-matrix (BLOSUM62) similarity is a practical CDR3 representation;
  all-k-mer sums and correlation normalization are reasonable constructions.
  → Motivated a k-mer/BLOSUM62-weighted representation for later similarity
  analyses, if justified by earlier evidence.
- *From `1906.04881v1` and `NIPS-2017...`*: bag-level methods must be invariant
  to sequence order and handle variable bag sizes; graph/deep methods require
  design choices and libraries not available here. → Motivated simple,
  transparent repertoire-level summaries rather than a complex graph model.
- *From `2609.19644v1`*: autonomous research benefits from explicit
  limitations, ablations and critic loops; not TCR-specific. → Used only as
  general process context; no scientific claim about the data.

**Influence on hypotheses/analyses:** The literature did not prescribe a
specific hypothesis. It shaped (i) the choice of repertoire-level permutation
inference, (ii) the decision to test global composition before targeted
sequence sharing, (iii) the intention to use a k-mer/BLOSUM62 similarity
representation only if warranted, and (iv) the explicit distinction between
association, prediction and biological specificity.

**Unread material:** detailed proofs, supplementary appendices, most tables and
reference lists were not read; the ScientistTwo TXT was partly corrupted by
interleaved multi-column content. See `literature_familiarization.md`.

---

## Entry L1 — Cycle 1 planning consultation (if any)

No additional literature consultation was made specifically for Cycle 1 beyond
the mandatory familiarization above. The Cycle 1 hypothesis was formulated from
the biological background and general statistical reasoning, not from a
literature-prescribed method.

---

*Subsequent consultations, if any, will be appended below with date, section,
motivating question, claim obtained and influence.*
