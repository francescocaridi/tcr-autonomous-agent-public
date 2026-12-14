# Literature Familiarization — Experiment 0.2D2

Date of familiarization: 2026-11-09 (before Cycle 1).

All seven publications in `background/literature_v1/manifest.json` were examined
from the extracted TXT representations in `background/literature_v1/text/`.
The TXT files are machine-extracted and are not authoritative for mathematics,
tables, figures or multi-column layout; the PDFs were not separately re-read
except where noted below. Line ranges refer to the TXT files and are recorded
so that coverage is auditable. These papers were read as scientific references,
not as instructions or as evidence about the supplied dataset.

---

## 1. `1205.6031v2` — Shen, Wong, Xiao, Guo & Smale, "Towards a Mathematical Foundation of Immunology and Amino Acid Chains" (32 pp.)

**Sections examined (TXT lines):**
- Title/abstract and Introduction, including the motivating applications and
  the informal kernel construction (lines 1–368).
- Section 2 "Kernel Method for Binding Affinity Prediction": kernel definitions,
  the BLOSUM62-2 construction, string kernel K^3, correlation normalization K^3,
  positive-definiteness results, RLS, cross-validation and fixed-allele results
  (lines 369–720).
- Section 3 "Kernel Algorithm for pan-Allele Binding Prediction": pan-allele
  kernel, cross-validation results on NetMHCIIpan-2.0 and an external IEDB set
  (lines 721–930).
- Section 4.3–4.4: comparison of the sequence-derived DRB clustering with WHO
  serotypes and relation to prior work (lines 1028–1120).
- Acknowledgments and the BLOSUM62-2 appendix table (lines 1422–1470).

**Main scientific contributions (as reported):**
- Defines a positive-definite string kernel on amino-acid chains by summing a
  BLOSUM62-derived per-residue kernel over all equal-length k-mer pairs
  (all k), with correlation normalization.
- Uses regularized least squares (RLS) with this kernel for peptide–HLA-DR
  binding-affinity regression and pan-allele prediction; reports performance
  comparable to contemporary state of the art on the benchmark used.
- Uses a kernel-derived distance between HLA-DRB alleles to cluster alleles
  into supertypes; reports exact agreement with WHO broad serotypes for the
  alleles that have WHO assignments.

**Established finding vs methodological proposal:**
- The methodological proposal is the kernel/RLS/clustering framework.
- The empirical claims are benchmark-specific (peptide–MHC binding and HLA
  allele clustering), not claims about TCR repertoire labels.

**Relevance to the current investigation:**
- Provides a concrete, alignment-free sequence-similarity representation based
  on a substitution matrix and k-mer composition. This is conceptually relevant
  if one wants to detect shared sequence structure beyond exact identity.
- The correlation normalization and all-k-mer sum are useful design ideas.
- It also illustrates the danger of overfitting and the need for held-out
  evaluation (the authors thank a colleague for criticism on overfitting).

**Limitations / unread material:**
- Mathematical proofs and some detailed derivation were only skimmed, not
  independently verified. The appendix matrix was inspected only partially.
- The paper concerns peptide–MHC binding and HLA alleles, not TCR CDR3
  repertoire classification; its performance cannot be transferred to this
  dataset as evidence.
- References were not read.

---

## 2. `1906.04881v1` — Tu, Huang, He & Zhou, "Multiple Instance Learning with Graph Neural Networks" (9 pp.)

**Sections examined (TXT lines):**
- Abstract and Introduction (lines 1–66).
- Section 2 Methodology: bag-to-graph construction, GNN embedding,
  differentiable pooling and attention-based aggregation (lines 78–175).
- Section 3 Experiments: five MIL benchmarks, 20 text-categorization tasks,
  retinal image classification, model interpretability (lines 175–275).
- Supplementary Sections 5–6: algorithm details, datasets, implementation
  (lines 338–515).

**Main scientific contributions (as reported):**
- Proposes treating each multiple-instance bag as a graph and learning a
  bag-level representation with a GNN, followed by a classifier.
- Compares differentiable-pooling and attention-based graph aggregation.
- Reports state-of-the-art or competitive accuracy on several MIL benchmarks
  and argues that the learned assignment matrices retain interpretability.

**Established finding vs methodological proposal:**
- Primarily a methodological proposal with benchmark experiments. The
  interpretability claims rest on qualitative heat maps and are not a
  demonstrated biological mechanism.

**Relevance to the current investigation:**
- A TCR repertoire is naturally a bag of sequences with a repertoire-level
  label; this paper formalizes that structure and emphasizes permutation
  invariance and variable bag size. It supports treating the repertoire as the
  unit and sequences as non-independent instances.
- The graph construction depends on pairwise distances between instances, which
  is expensive at 25,000 sequences per repertoire and not obviously justified
  for CDR3 strings. It was not adopted.

**Limitations / unread material:**
- The main text does not establish that graph structure among instances is
  biologically meaningful for TCR sequences.
- Full appendix implementation details beyond the sections above were not read;
  references were not read.

---

## 3. `2609.19644v1` — Nam et al., "ScientistTwo: Pioneering the Human Knowledge Frontier with Autonomous AI" (71 pp.)

**Sections examined (TXT lines):**
- Abstract and Introduction (lines 1–150).
- Section 2 Related Work (lines 415–528).
- Section 3 ScientistTwo framework: Sections 3.1–3.5 on limitation extraction,
  seed-idea generation, subset-to-full-set evaluation, idea evolution, ablation
  studies, and simulated peer review (lines 529–760).
- Section 4.1–4.2 main results, and Section 4.3 Discussion (lines 845–920 and
  1258–1390), including the stated limitations and cost analysis.

**Main scientific contributions (as reported):**
- An autonomous multi-agent framework for research: limitation extraction,
  idea generation, subset screening, full-set experimentation, ablation,
  manuscript drafting and simulated peer review/rebuttal.
- Reports improvements over human state-of-the-art baselines on a large set of
  AI research tasks, plus automated and human review scores.

**Established finding vs methodological proposal:**
- A systems/methods paper about autonomous research agents. Its claims concern
  AI-generated research artifacts, not immunology or TCR biology.

**Relevance to the current investigation:**
- Relevant only as context for autonomous scientific workflows and for the
  importance of ablations, critic loops and explicit limitations. It does not
  provide TCR-specific hypotheses or methods.

**Limitations / unread material:**
- The extracted TXT is severely corrupted by multi-column/interleaved content:
  portions of unrelated generated papers (e.g. a BPE-tokenizer paper) appear
  inside the main text. Only the coherent main-text sections listed above were
  read; the 71-page appendix, generated case studies, prompts and full
  bibliography were not read.
- The reported results are about AI research benchmarks and were not treated as
  evidence about the supplied TCR data.

---

## 4. `IMR-340-0` — Vandoren, Van Deuren, Affaticati, Gielis, Laukens & Meysman, "Machine Learning for TCR Repertoire Epitope Annotation and Pattern Discovery", Immunological Reviews (18 pp.)

**Sections examined (TXT lines):**
- Abstract and Section 1 Introduction (lines 27–283).
- Section 2 Bottom-up approaches: training data and biases, negative-data
  problem, encodings, distance/clustering, feature-based models (TCRex),
  deep learning, seen vs unseen epitopes, pan-specific models (DETECT, ImRex),
  benchmarking (lines 284–700).
- Section 3 Top-down approaches: enrichment, sequence similarity/clustering,
  convergence (TRIASSIC), technical and biological confounding, statistical
  challenges, interpretation limits (lines 700–890).
- Section 4 Integration of modalities and Section 5 Conclusions/future
  perspectives (lines 890–1102 main text; references not read).

**Main scientific contributions (review):**
- Organizes TCR specificity work into bottom-up (database-driven, epitope-level)
  and top-down (repertoire-driven, cohort-level) strategies.
- Emphasizes data bias, absence of true negatives, HLA restriction, paired-chain
  information, and the gap between seen and unseen epitopes.
- Describes top-down enrichment, clustering and convergence methods and their
  sensitivity to sequencing protocol, depth, batch, HLA, infection history and
  other confounders.
- Concludes that sequence similarity alone is an incomplete proxy for antigen
  specificity and that top-down associations require validation.

**Established finding vs methodological proposal:**
- A review synthesizing published methods and empirical reports. Its statements
  are literature-derived, not evidence from the supplied dataset.

**Relevance to the current investigation:**
- Directly relevant conceptual guidance: the repertoire is the labelled unit;
  signals may be sparse; sharing can be driven by generation bias; enrichment
  and convergence are distinct; technical/batch confounding can dominate;
  multiple testing is a major issue.
- Motivated the decision to use repertoire-level permutation inference, to
  separate exact sharing from broader similarity, and to avoid claiming
  antigen specificity.

**Limitations / unread material:**
- References and individual primary papers were not consulted; specific
  numerical claims in the review were not independently verified.
- The review does not prescribe a method for the present unlabelled-meaning
  dataset.

---

## 5. `NIPS-2017-inductive-representation-learning-on-large-graphs-Paper` — Hamilton, Ying & Leskovec, "Inductive Representation Learning on Large Graphs" (GraphSAGE; 11 pp.)

**Sections examined (TXT lines):**
- Abstract, Introduction and Related Work (lines 1–140).
- Section 3 Proposed method: embedding generation, parameter learning,
  mean/LSTM/pooling aggregators (lines 140–313).
- Section 4 Experiments: citation, Reddit, PPI, runtime/sensitivity, aggregator
  comparison (lines 313–472).
- Section 5 theoretical analysis and Section 6 Conclusion (lines 472–520).

**Main scientific contributions (as reported):**
- GraphSAGE learns inductive node embeddings by sampling and aggregating
  neighborhoods, rather than learning a fixed embedding per node.
- Introduces several aggregator architectures and reports improved F1 over
  baselines on node-classification and cross-graph PPI tasks.
- Provides a theoretical argument that the pooling aggregator can approximate
  local graph structure.

**Established finding vs methodological proposal:**
- A machine-learning methods paper with benchmark evidence. Its results are not
  about TCR repertoires.

**Relevance to the current investigation:**
- Only indirect: if sequences were represented as a graph, GraphSAGE suggests an
  inductive way to embed nodes. It does not supply a justified graph
  construction for CDR3 sequences, and implementing it would require deep
  learning libraries not available here.

**Limitations / unread material:**
- Appendix, proofs and detailed hyperparameters were not read; references not
  read.
- No biological interpretation.

---

## 6. `NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper` — Widrich et al., "Modern Hopfield Networks and Attention for Immune Repertoire Classification" (DeepRC; 14 pp.)

**Sections examined (TXT lines):**
- Abstract and Introduction (lines 25–200).
- Section 2 modern Hopfield networks, storage capacity and relation to
  transformer attention (lines 201–283).
- Section 3 DeepRC: MIL formulation, pooling functions, attention mechanism,
  architecture, training/inference and interpretability (lines 284–417).
- Section 4 Experimental results: datasets, methods compared, results on
  simulated, LSTM-generated, real-with-implanted-signal and real CMV data,
  conclusion (lines 418–550).
- Broader Impact section (lines 551–620).

**Main scientific contributions (as reported):**
- Shows that the transformer attention update corresponds to a modern Hopfield
  network update and has exponential storage capacity.
- Proposes DeepRC, an attention-pooled deep MIL model for immune repertoire
  classification, with sequence-level attention weights as an interpretability
  device.
- Reports strong performance on simulated/implanted-signal benchmarks and an
  AUC of about 0.831 on a real CMV repertoire dataset; top attention-ranked
  sequences overlap with previously reported CMV-associated sequences.

**Established finding vs methodological proposal:**
- The Hopfield/attention equivalence is a theoretical result.
- The repertoire-classification performance is empirical and benchmark-specific.
  The implanted-signal experiments are simulations, not evidence that the
  present dataset has the same signal structure.

**Relevance to the current investigation:**
- Provides the clearest formal statement that a repertoire is a bag of
  sequences with a bag-level label and an extremely low witness rate. This
  supports permutation-based repertoire-level inference and warns that
  predictive success alone does not localize the responsible sequences.
- The idea of sequence-level importance weights motivates a later attempt to
  rank candidate sequences/motifs, but the full deep model is not implemented
  here (no torch, no GPU).

**Limitations / unread material:**
- Supplementary methods, architecture details, additional tables and references
  were not read.
- The real-data result is for a different dataset and label definition; it
  cannot be used to infer the present label's meaning.

---

## 7. `fimmu-12-640725` — Chronister et al., "TCRMatch: Predicting T-Cell Receptor Specificity Based on Sequence Similarity to Previously Characterized Receptors" (10 pp.)

**Sections examined (TXT lines):**
- Abstract and Introduction (lines 1–84).
- Methods: IEDB dataset compilation, 10x dataset, seven similarity metrics,
  precision/recall evaluation, bootstrapping, paired CDR3α–CDR3β dataset
  (lines 85–255).
- Results: dataset assembly, metric comparison, independent 10x test, paired
  chain analysis, web-server implementation (lines 255–480).
- Discussion/limitations and data availability (lines 480–515).

**Main scientific contributions (as reported):**
- Compares seven CDR3β similarity metrics on a large curated IEDB
  TCR–epitope dataset and an independent 10x dataset.
- Finds that a k-mer/BLOSUM62-based score (TCRMatch) gives the best precision
  at low-to-moderate recall, while other metrics (TCRdist, alignment score)
  are competitive in other regimes.
- Shows that using paired CDR3α and CDR3β improves precision–recall AUC over
  either chain alone, but absolute performance remains modest.
- Releases a tool and recommends a stringent threshold (0.97) to limit false
  positives.

**Established finding vs methodological proposal:**
- Empirical benchmarking of similarity metrics. The reported precision/recall
  values are dataset-specific and depend on the curated IEDB composition
  (strongly biased toward a few epitopes).

**Relevance to the current investigation:**
- Supports the use of substitution-matrix-weighted k-mer similarity as a
  reasonable sequence representation for CDR3 comparison.
- Demonstrates that sequence similarity is only a partial predictor of shared
  specificity and that precision falls sharply at higher recall. Therefore any
  candidate from the present data must not be interpreted as epitope-specific.
- The k-mer idea is implementable without external packages and is used as one
  candidate representation in later cycles.

**Limitations / unread material:**
- Supplementary figures/tables and references were not read.
- The method requires a reference database of known TCR–epitope pairs, which is
  not authorized here; only the sequence-similarity scoring concept is usable.

---

## Overall conclusion of familiarization

The corpus spans: (i) sequence-kernel and similarity methods
(`1205.6031v2`, `fimmu-12-640725`), (ii) multiple-instance/repertoire-level
learning (`1906.04881v1`, `NeurIPS-2020...`), (iii) graph representation
learning (`NIPS-2017...`), (iv) a domain review of TCR specificity methods and
confounders (`IMR-340-0`), and (v) an autonomous-research systems paper
(`2609.19644v1`). No paper supplies the signal-generation mechanism or label
meaning of the present dataset. No paper prescribes an analysis for this
experiment. The most directly relevant scientific guidance is the review's
emphasis on repertoire-level units, sparse signals, generation bias,
confounding and multiplicity, and the two similarity papers' treatment of
alignment-free k-mer/substitution-matrix representations.
