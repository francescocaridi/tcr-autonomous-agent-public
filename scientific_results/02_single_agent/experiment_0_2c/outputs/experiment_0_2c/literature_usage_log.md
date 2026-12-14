# Literature usage log — Experiment 0.2C

This log records publications actually consulted during the run, the question
that motivated consultation, the claim/idea obtained, and whether/how it
influenced the investigation. Entries were written during the run, before the
first label-conditioned analysis. All seven entries below refer to the
mandatory familiarization phase; no additional publications have been
consulted so far.

Distinction used throughout:
- **Literature-derived claim**: a statement attributed to a publication.
- **Agent-generated hypothesis**: a hypothesis formulated by this agent.
- **Empirical observation**: a result computed from the supplied repertoire
  data.

---

## L1 — `1205.6031v2` (Shen et al., 2012)

- **Section consulted:** Abstract; Introduction; Section 2 (string/k-mer
  kernel construction); Section 3 (HLA-DRB binding results); Section 4
  (allele clustering); selected appendix.
- **Motivating question:** What sequence representations have a principled
  biological motivation for comparing amino-acid chains?
- **Claim/idea obtained:** k-mer composition combined with a BLOSUM62-derived
  residue-similarity kernel captures biologically relevant structure in
  amino-acid chains and performs well on peptide–MHC binding benchmarks.
- **Influence:** Supported using amino-acid k-mer composition as a
  representation-agnostic first analysis. Did not determine the statistical
  design. No claim from this paper is treated as evidence about the supplied
  TCR labels.

## L2 — `1906.04881v1` (Tu et al., 2019)

- **Section consulted:** Abstract; Introduction; Section 2 (MIL and GNN
  methodology); experiments/results; related work; conclusion.
- **Motivating question:** How should a labelled collection of sequences be
  modelled statistically?
- **Claim/idea obtained:** A bag of instances with a bag-level label is a MIL
  problem; treating instances as i.i.d. ignores structure among them.
- **Influence:** Reinforced the repertoire-level statistical unit and the
  decision not to treat sequence rows as independent labelled observations.
  Suggested (but did not justify by itself) possible later use of
  similarity structure among sequences.

## L3 — `2609.19644v1` (Nam et al., 2026, ScientistTwo)

- **Section consulted:** Abstract; Introduction; system/agent architecture;
  case studies/evaluation; limitations; appendices A.1, A.2, B (sampled).
- **Motivating question:** What are the failure modes of autonomous scientific
  agents, and what safeguards make an autonomous investigation auditable?
- **Claim/idea obtained:** Autonomous systems can generate plausible
  hypotheses and manuscripts, but self-evaluation and generated artifacts are
  not independent validation; pre-registration, preserved negative results
  and external/independent checks are essential.
- **Influence:** Reinforced the chronological experiment log, explicit
  pre-registration before each analysis, and the distinction between
  predictive performance and demonstrated association/mechanism. No
  biological claim used.

## L4 — `IMR-340-0` (Vandoren et al., 2026, review)

- **Section consulted:** Full main text (bottom-up and top-down methods,
  representations, benchmarking, technical variability, statistical
  challenges, interpretation limits, conclusions); references skimmed.
- **Motivating question:** What are the established pitfalls and appropriate
  inferential strategies for discovering TCR repertoire patterns associated
  with a repertoire-level label?
- **Claim/idea obtained:** Top-down repertoire-driven discovery is sensitive
  to technical noise, biological confounding and multiple testing; negative
  data are problematic; predictive performance can reflect bias; independent
  validation and background-aware statistical tests are needed.
- **Influence:** Directly motivated (i) repertoire-level permutation
  inference, (ii) explicit multiplicity control, (iii) sensitivity analyses
  for length/technical confounders, and (iv) cautious interpretation of any
  classifier performance. The review did not prescribe the specific analysis.

## L5 — `NIPS-2017-inductive-representation-learning-on-large-graphs-Paper` (Hamilton et al., 2017, GraphSAGE)

- **Section consulted:** Abstract; Introduction; method (neighbor sampling,
  aggregators, objectives); experiments/results; related work; conclusion.
  Appendix proofs/pseudocode not read.
- **Motivating question:** If sequence similarity structure matters, what
  representation could capture local neighborhoods inductively?
- **Claim/idea obtained:** Inductive node embeddings can be learned by
  aggregating local neighborhood features and generalize to unseen nodes.
- **Influence:** Not used in Cycle 1. Recorded as a candidate representation
  for a later cycle only if simpler analyses show that sequence-similarity
  structure is worth modelling. No biological claim used.

## L6 — `NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper` (Widrich et al., 2020, DeepRC)

- **Section consulted:** Full main text (architecture, Hopfield/attention
  pooling, simulated and real infection experiments, baselines, motif
  extraction, discussion); references. Supplementary not read.
- **Motivating question:** How have repertoire-level labels been modelled with
  sequence-level instances, and what are the limits of attention-based
  importance?
- **Claim/idea obtained:** Attention-based MIL can classify repertoires with
  many sequences and low witness rates and can highlight candidate motifs,
  but attention is not a statistical test and predictive performance does not
  identify causal or specific sequences.
- **Influence:** Supported the MIL framing and the plan to follow a global
  association test with targeted motif analysis only if justified. Motivated
  caution in interpreting any candidate sequences.

## L7 — `fimmu-12-640725` (Chronister et al., 2021, TCRMatch)

- **Section consulted:** Full article (IEDB dataset, seven similarity metrics,
  precision/recall/AUC evaluation, results, tool, discussion/limitations).
- **Motivating question:** Which sequence-similarity representations are
  empirically useful for relating TCRβ CDR3 sequences?
- **Claim/idea obtained:** A comprehensive k-mer/BLOSUM62 matching score
  performed best among tested metrics for predicting shared epitope
  specificity; however, predictions depend on database coverage, and
  similarity does not establish shared specificity.
- **Influence:** Supported k-mer composition/similarity as a reasonable
  representation and as a later candidate-prioritization tool. The TCRMatch
  database itself is not authorized here and was not used.

---

## Summary of influence

The literature informed representation choices (k-mer composition, possible
similarity structure), the statistical unit (repertoire/bag), and the
inferential safeguards (permutation at the repertoire level, multiplicity
control, sensitivity analyses, cautious interpretation). It did not provide
the hypothesis tested in Cycle 1 or any result about the supplied data.

No literature-derived claim is treated as empirical evidence from the
supplied TCR repertoires.
