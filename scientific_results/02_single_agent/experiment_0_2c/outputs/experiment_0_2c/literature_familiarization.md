# Literature familiarization — Experiment 0.2C

Mandatory familiarization with the seven approved local publications in
`background/literature_v1/`. All seven were examined before the first
scientific hypothesis was formulated. Reading was performed on the extracted
TXT files; PDFs were not systematically cross-checked page by page, so
mathematical notation, tables, figures and multi-column layout may be
distorted. Coverage and unread material are stated honestly for each paper.

The corpus is reference material. It did not prescribe the hypotheses or the
analysis plan used in this experiment.

---

## 1. `1205.6031v2` — Shen, Wong, Xiao, Guo & Smale (2012), "Towards a Mathematical Foundation of Immunology and Amino Acid Chains"

**Research question / aim.** Build a mathematical/kernel framework for
comparing amino-acid chains and test whether a string kernel based on an amino
acid substitution matrix can predict peptide–MHC binding and recover MHC allele
relationships.

**Coverage examined.** Abstract; Introduction; Section 2 (construction of the
kernel: BLOSUM62-derived amino-acid kernel, k-mer kernels, correlation
normalization); Section 3 (HLA-DRB peptide-binding prediction with regularized
least squares, fixed-allele and pan-allele benchmarks, results tables);
Section 4 (distance on HLA-DRB alleles and clustering versus WHO serotypes);
selected appendix material (BLOSUM62-2 matrix); references. Mathematical
proofs and some appendix derivations were not studied in detail.

**Main contributions.** (i) A string kernel on amino-acid chains that combines
k-mer composition with a BLOSUM62-derived similarity between residues;
(ii) state-of-the-art peptide–HLA-DR binding prediction on the benchmarks used;
(iii) a kernel-induced allele distance whose clustering recovers serotype
groups. The paper argues that a good residue-substitution kernel plus a
sequence representation captures biologically relevant structure.

**Established findings vs methodological proposals.** The benchmark
performance and serotype clustering are empirical results. The broader claim
that this kernel is a general "mathematical foundation of immunology" is a
methodological/philosophical proposal, not an established biological fact.

**Relevance to this experiment.** Supports the use of short k-mer composition
and substitution-aware similarity as biologically motivated sequence
representations. It also illustrates that sequence-derived features can carry
information about a biological property without identifying a mechanism.

**Limitations for our purposes.** The task is peptide–MHC binding, not
repertoire-level classification; labels are at the peptide level and the
kernel is tuned to HLA; there is no repertoire sampling framework and no
inference at the level of sampled repertoires. It provides representation
ideas, not a validated analysis plan for our data.

**Unread / extraction limitations.** Proofs and parts of the appendices were
not read in detail; the PDF was not used to verify equations or tables.

---

## 2. `1906.04881v1` — Tu, Huang, He & Zhou (2019), "Multiple Instance Learning with Graph Neural Networks"

**Research question / aim.** Improve multiple-instance learning (MIL), where a
bag of instances carries one label, by modelling structural relationships among
instances rather than treating them as i.i.d.

**Coverage examined.** Abstract; Introduction; Section 2 (MIL formulation,
graph construction from a bag, GNN aggregation, graph-level pooling,
classifier); experimental setup, datasets, results and ablation discussion;
related work; conclusion. Supplementary material was not available/read.

**Main contributions.** Treats each bag as a graph and learns a bag embedding
with a graph neural network; reports improved bag-level classification over
i.i.d. MIL baselines on several benchmark datasets; retains a degree of
instance-level interpretability via the graph/pooling structure. The central
methodological proposal is that instance correlations inside a bag matter.

**Established findings vs methodological proposals.** The empirical gains on
the chosen MIL benchmarks are reported results; the general claim that GNN-MIL
is superior across settings is a proposal supported by those benchmarks, not a
universal finding.

**Relevance to this experiment.** The repertoire is a bag of sequences with a
repertoire-level label, so MIL is the correct conceptual framing. This paper
reinforces that sequence rows must not be treated as independent labelled
observations, and suggests that relationships among sequences (similarity
structure) could be informative beyond marginal composition.

**Limitations for our purposes.** It is a generic ML paper with no immunology
or TCR content; bags in the benchmarks are far smaller and less heterogeneous
than repertoires; graph construction is a design choice with no biological
justification here; no statistical inference or calibration for
repertoire-level sampling.

**Unread / extraction limitations.** Supplementary material not read.

---

## 3. `2609.19644v1` — Nam et al. (2026), "ScientistTwo: Pioneering the Human Knowledge Frontier with Autonomous AI"

**Research question / aim.** Describe and demonstrate an autonomous multi-agent
AI system intended to conduct end-to-end scientific research: identify
knowledge gaps, generate hypotheses, run experiments, analyse results and
write manuscripts.

**Coverage examined.** Abstract; Introduction; system/agent architecture;
representative case studies and evaluation discussion; limitations/failure
modes; selected appendices (A.1, A.2, B). A large fraction of the 71-page
document consists of generated-paper artifacts and appendices; these were
sampled rather than read in full.

**Main contributions.** A system description and demonstrations of autonomous
literature-grounded hypothesis generation, experiment orchestration and
manuscript production; discussion of expert evaluation and of failure modes
such as shallow novelty, unreliable self-evaluation and the difficulty of
validating generated claims. The paper is primarily a systems/AI contribution.

**Established findings vs methodological proposals.** The architecture and
demonstrations are proposals/demonstrations. Claims about the quality of
autonomously generated science are not independent biological findings.

**Relevance to this experiment.** Provides a methodological mirror for this
run: the value of an autonomous agent depends on pre-registration, explicit
statistical units, preservation of negative results and independent
validation, not on the volume or fluency of generated analyses. It reinforced
the decision to keep a chronological, auditable log and to treat generated
interpretations as hypotheses rather than evidence.

**Limitations for our purposes.** No TCR or immunology content; generated
papers are not independent evidence; evaluation is not a substitute for
domain-specific statistical validation.

**Unread / extraction limitations.** Most generated-paper appendices and much
of the 71-page artifact collection were not read in full; only the main
scientific/system narrative and sampled appendices were examined.

---

## 4. `IMR-340-0` — Vandoren, Van Deuren, Affaticati, Gielis, Laukens & Meysman (2026), "Machine Learning for TCR Repertoire Epitope Annotation and Pattern Discovery"

**Research question / aim.** Review the state of machine learning for
annotating TCR–epitope relationships and for discovering antigen-associated
patterns in TCR repertoires.

**Coverage examined.** Full main text: Introduction; bottom-up (epitope-driven)
approaches including distance/clustering, feature-based models such as TCRex,
and deep learning; top-down (repertoire-driven) approaches including
enrichment, sequence similarity/clustering and convergence; benchmarking;
technical variability and sequencing bias; statistical challenges and false
discovery; interpretation/specificity limitations; multimodal integration;
Conclusions and future perspectives. References were skimmed rather than read
in full.

**Main contributions.** A structured taxonomy distinguishing bottom-up
epitope-specific prediction from top-down repertoire-driven pattern discovery;
a critical account of representations (k-mers/motifs, V/J usage,
physicochemical properties, learned embeddings); discussion of the negative-data
problem (random vs shuffled negatives can create false negatives); emphasis on
biased reference databases and poor generalization to unseen epitopes;
discussion of technical/biological confounding, multiple testing and the need
for background models, independent cohorts and consistent benchmarks
(e.g. IMMREP).

**Established findings vs methodological proposals.** The review synthesizes
published empirical results and benchmarks. Its recommendations (background
correction, independent validation, careful negative construction) are
methodological proposals, not guarantees.

**Relevance to this experiment.** Directly frames the present problem:
repertoire-level labels, top-down discovery, the danger of treating sequences
as independent labelled examples, and the need to distinguish predictive
performance from biologically meaningful association. It motivated a
repertoire-level permutation design, explicit multiplicity control, and
sensitivity analyses for technical confounders such as length.

**Limitations for our purposes.** It is a review, not a new empirical study;
it focuses on epitope annotation and does not prescribe an analysis for
unlabelled-meaning positive/negative repertoire labels; the literature it
cites was not independently consulted here.

**Unread / extraction limitations.** Reference list not read in full; figures
and tables may be distorted in the TXT extraction.

---

## 5. `NIPS-2017-inductive-representation-learning-on-large-graphs-Paper` — Hamilton, Ying & Leskovec (2017), "Inductive Representation Learning on Large Graphs" (GraphSAGE)

**Research question / aim.** Learn node embeddings that generalize to unseen
nodes in large graphs, avoiding transductive methods that require all nodes at
training time.

**Coverage examined.** Abstract; Introduction; method (neighbor sampling,
aggregator functions, supervised and unsupervised objectives, minibatch
procedure); experiments on citation, Reddit and protein–protein interaction
graphs; results and ablations; related work; conclusion. Appendix proofs and
detailed minibatch pseudocode were not read.

**Main contributions.** GraphSAGE: an inductive framework that generates a node
embedding by sampling and aggregating features from a node's local
neighborhood; several aggregator choices (mean, LSTM, pooling); strong
performance on the benchmark graphs and generalization to unseen nodes.

**Established findings vs methodological proposals.** Empirical benchmark
results support the method; the general claim of broad superiority is a
proposal. The paper is a generic graph-ML contribution.

**Relevance to this experiment.** If sequences are connected by similarity,
GraphSAGE-type inductive embeddings are one principled way to represent local
sequence neighborhoods. More importantly, it formalizes the idea that
structure among instances can be used without treating them as independent
samples. This is a possible later-cycle representation, not used in Cycle 1.

**Limitations for our purposes.** No immunology; graph construction and
similarity thresholds are arbitrary for TCR sequences; no statistical
inference at the repertoire level; embeddings can obscure interpretability.

**Unread / extraction limitations.** Appendix proofs and minibatch pseudocode
not read.

---

## 6. `NeurIPS-2020-modern-hopfield-networks-and-attention-for-immune-repertoire-classification-Paper` — Widrich et al. (2020), "Modern Hopfield Networks and Attention for Immune Repertoire Classification" (DeepRC)

**Research question / aim.** Classify immune repertoires (bags of many receptor
sequences) with a method that can handle massive bags, very low witness rates
and still yield interpretable sequence-level attention.

**Coverage examined.** Full main text: Abstract; Introduction; modern Hopfield
network/attention background; DeepRC architecture and pooling; simulated and
real-world virus infection experiments; comparison with baselines; motif
extraction/interpretability; discussion; references. Supplementary material
was not read.

**Main contributions.** Integrates transformer-like attention (equivalent to
the update rule of modern continuous Hopfield networks) into a deep MIL
architecture for repertoire classification; handles bags orders of magnitude
larger than standard MIL; reports improved predictive performance on simulated
and real infection data; uses attention to extract class-associated sequence
motifs.

**Established findings vs methodological proposals.** The benchmark
improvements and motif examples are reported empirical results in the paper's
settings. The interpretation that attention-selected motifs are causal or
specific is a proposal; attention is not a statistical test and can reflect
dataset artifacts.

**Relevance to this experiment.** The closest methodological precedent:
repertoire-level labels, sequences as instances, and the goal of identifying
label-associated sequence patterns. It supports the MIL framing and motivates
later, targeted motif analysis. It also warns that high predictive performance
alone does not establish which sequences matter.

**Limitations for our purposes.** Requires large labelled cohorts and can
overfit with small n; simulated data may not reflect real repertoire
complexity; witness rate and bag size differ from our 25,000-sequence
repertoires; no repertoire-level permutation inference; attention weights are
not calibrated measures of importance.

**Unread / extraction limitations.** Supplementary material not read.

---

## 7. `fimmu-12-640725` — Chronister et al. (2021), "TCRMatch: Predicting T-Cell Receptor Specificity Based on Sequence Similarity to Previously Characterized Receptors"

**Research question / aim.** Determine which sequence-similarity metric best
predicts whether two TCRβ CDR3 sequences share epitope specificity, and provide
a tool that matches query TCRs to known specificities.

**Coverage examined.** Full article: Introduction; methods (IEDB-derived
dataset of 24,678 CDR3β sequences, seven similarity metrics including identity,
alignment score, Levenshtein, TCRdist and a comprehensive k-mer/BLOSUM62
matching score; precision/recall/AUC evaluation with simulated sequences);
results comparing metrics; tool description; discussion and limitations.

**Main contributions.** A systematic comparison showing that a comprehensive
k-mer matching approach using a BLOSUM62-derived similarity matrix performed
best among the tested metrics; implementation of TCRMatch, which reports the
specificity of database matches for an input CDR3β. The work supports k-mer
similarity as a useful representation of TCR sequence relatedness.

**Established findings vs methodological proposals.** The metric comparison is
an empirical result on the IEDB-derived dataset; the tool's predictions are
database-dependent proposals about specificity, not demonstrated mechanisms.

**Relevance to this experiment.** Supports k-mer/BLOSUM62 similarity as a
biologically motivated representation and as a way to prioritize candidate
sequences in later cycles. It also makes clear that similarity to a known
sequence does not establish shared specificity and that database coverage
strongly limits inference. Because external databases are not authorized here,
TCRMatch itself cannot be applied; only its representation lesson is used.

**Limitations for our purposes.** Requires a curated reference database;
performance is evaluated on simulated queries from the same database; CDR3β
alone ignores the paired α chain and MHC context; no repertoire-level
statistical framework.

**Unread / extraction limitations.** None substantive; the article was read in
full. Figures/tables may be distorted by TXT extraction.

---

## Cross-paper synthesis relevant to this experiment

- The correct statistical object is the repertoire (a bag), not the sequence
  row; MIL framing (Tu et al.; DeepRC) and the review's discussion of top-down
  discovery both support repertoire-level inference.
- Short k-mer composition and substitution-aware similarity are biologically
  motivated representations (Shen et al.; TCRMatch), but similarity and
  predictive accuracy do not establish specificity or mechanism.
- The review and DeepRC caution that technical/biological confounding,
  negative-data construction and multiple testing can generate apparently
  strong but non-generalizing signals.
- Graph-based representations (GraphSAGE) and attention-based MIL (DeepRC) are
  possible later-cycle tools if simpler global analyses reveal structure
  worth localizing.
- No paper supplies a validated answer for these labels; the hypotheses and
  analysis plan below are agent-generated.
