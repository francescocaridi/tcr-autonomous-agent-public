# 01 Hypotheses and literature: Biology, V3 Delegation 2, Cycle 1

Author role: tcr-ma-biology. Date: 2026-11-27.
Inputs read: protocol v3, biological_background_v1.md, statistics 00_data_audit report
and rare_sharing_structure.json (both label-free). No holdout and no historical artifacts
were accessed. No sequences, sample identifiers or dataset results were sent to Europe PMC.

Evidence labels used in this document:
- [EPMC] = retrieved through Europe PMC in this investigation (identifiers as returned).
- [OFFLINE] = read from /workspace/background/literature/ (named sections only).
- [BK-unverified] = background knowledge, NOT retrieved here, identifiers not verified. These are used only for orientation and not as evidence.
- [AUDIT] = observation from the verified label-free data audit.
- [HYP] = hypothesis / Biology reasoning.

---------------------------------------------------------------------------------------------

## 1. Literature search log

| # | Query (verbatim) | Status | Contribution |
|---|---|---|---|
| 1 | `public TCR beta clonotypes immune exposure history HLA repertoire classification` | HTTP 502 Bad Gateway | none |
| 2 | `T cell receptor occurrence patterns immune history genetic background` | OK, 9,886 hits | 5 returned records were all irrelevant (2026 clinical papers: cough-variant asthma, thyroid autoimmunity editorial, drug-induced ILD, PD-L1 lung adenocarcinoma, TB polymorphisms). Ranking seemed to favour recency over relevance. Nothing used. |
| 3a | field-restricted title query (5 phrases) | Rejected client-side ("Query length must be 5-160 characters"), never sent to the service | none |
| 3b | `(TITLE:"occurrence patterns encode" OR TITLE:"TCR repertoire sharing" OR TITLE:"repertoire snapshots" OR TITLE:"cytomegalovirus exposure history") AND SRC:MED` | OK, 5 hits | All 5 relevant (Section 2.1) |

Three queries reached the service (1 failed, 2 succeeded), which is within the cap of three.
The 502 errors were not consecutive, so the retry rule was not triggered.
Because query 2 showed recency-dominated ranking, query 3 used title-field restriction. Its purpose was to
retrieve and verify the primary studies most relevant to four problems in this dataset:
exposure-associated public TCRbeta, HLA-driven co-occurrence, generation-driven sharing, and
neighbour enrichment against a generation baseline.
Limitation: this strategy verifies targeted literature rather than broadly surveying recent work.

## 2. References

### 2.1 Retrieved via Europe PMC (query 3b)
The tool returned a null journal field for all records. Journals below are identified from the DOI prefix.

E1. Emerson RO, DeWitt WS, Vignali M, Gravley J, Hu JK, Osborne EJ, Desmarais C, Klinger M,
Carlson CS, Hansen JA, Rieder M, Robins HS (2017). Immunosequencing identifies signatures of
cytomegalovirus exposure history and HLA-mediated effects on the T cell repertoire. Nature Genetics.
PMID 28369038; DOI 10.1038/ng.3822.
- Abstract-level content: 666 subjects with known CMV serostatus. A statistical classification framework built on a
  catalogue of public TCRbeta sequences diagnosed CMV status with high specificity and sensitivity in the original
  cohort and in a validation cohort of 120 subjects. Three CMV-associated TCRbeta molecules were confirmed to bind CMV in vitro.
  The same kind of data predicted HLA-A and HLA-B alleles for most subjects.
- Relevance: the precedent that exposure history can be read from exact, shared TCRbeta sequences (H1).
  It also shows that HLA genotype leaves a readable imprint on the same kind of features, which makes HLA a confounder.
- Limitations for us: about 7 times more subjects and probably much deeper repertoires. Feature definitions beyond the abstract were not checked.

E2. DeWitt WS, Smith A, Schoch G, Hansen JA, Matsen FA, Bradley P (2018). Human T cell receptor
occurrence patterns encode immune history, genetic background, and receptor specificity. eLife.
PMID 30152754; PMCID PMC6162092; DOI 10.7554/elife.38358.
- Abstract-level content: repertoire perturbation by an immune challenge is "conditioned on genetic background
  via MHC polymorphism". The authors found "clusters of co-occurring TCRs that may represent markers of shared immune
  exposures" and substantial variation in TCR-MHC association strength across MHC loci.
- Relevance: the main reference for interpreting the rare-sharing structure (Section 3) and for H3.
- Limitations: the authors had high-resolution HLA typing. We have none, so HLA cannot be tested here, only discussed.

E3. Elhanati Y, Sethna Z, Callan CG, Mora T, Walczak AM (2018). Predicting the spectrum of TCR
repertoire sharing with a data-driven model of recombination. Immunological Reviews.
PMID 29944757; PMCID PMC6033145; DOI 10.1111/imr.12665.
- Abstract-level content: the observed degree of TCR sharing between individuals is well predicted by a
  generation model plus a simple selection model. Publicness depends on cohort size, sampling depth and
  the sequence itself. The authors propose a Pgen-based public/private classifier.
- Relevance: high-incidence ("public") sequences are not evidence of antigen selection by default.
  This is the generation-probability confounder for H1 and H2.
- Limitation: no generation model (e.g., OLGA/IGoR) is available in this environment, and V/J genes are absent, so Pgen cannot be computed here.

E4. Pogorelyy MV, Minervina AA, Shugay M, Chudakov DM, Lebedev YB, Mora T, Walczak AM (2019).
Detecting T cell receptors involved in immune responses from single repertoire snapshots. PLoS Biology.
PMID 31194732; PMCID PMC6592544; DOI 10.1371/journal.pbio.3000314.
- Abstract-level content: ALICE identifies TCRs in ongoing responses by clustering expanded sequences
  against a statistical expectation. It was applied to ankylosing spondylitis, cancer immunotherapy and yellow fever vaccination, and validated with independent assays.
  The Vandoren review [OFFLINE] describes the null as recombination/generation-based.
- Relevance: near-neighbour (sequence-family) enrichment is meaningful only relative to generation-driven
  neighbour density (H2).
- Limitations: ALICE uses abundance, V/J and a Pgen null, none of which are available here.
  An analogue in this dataset would have to use the between-label comparison as its baseline.

E5. Zhou K, Huo J, Gao C, Wang X, Xu P, Hou J, Guo W, Sun T, Da L (2023). Applying T-classifier,
binary classifiers, upon high-throughput TCR sequencing output to identify cytomegalovirus exposure
history. Scientific Reports. PMID 36977685; PMCID PMC10043529; DOI 10.1038/s41598-023-31013-z.
- Abstract-level content: Fisher's exact test of TCRbeta sequences against CMV status in 640 subjects, followed by counts of
  correlated sequences used as classifier input, with a second cohort. Performance depended on the Fisher threshold
  (e.g., logistic regression at 1e-5: sensitivity 87.5%, specificity 96.88%).
- Relevance: an independent-population application of the exact-sequence incidence approach (H1).
- Caution: from the abstract alone it is unclear whether thresholds were selected independently of the evaluation data.

### 2.2 Offline references consulted (sections actually read)
O1. Vandoren R, Van Deuren V, Affaticati F, Gielis S, Laukens K, Meysman P (2026). Machine Learning
for TCR Repertoire Epitope Annotation and Pattern Discovery. Immunological Reviews 340:e70143.
DOI 10.1111/imr.70143. Read: abstract; Sections 3.1-3.4.3 (enrichment, clustering, convergence,
technical/biological confounding, statistical challenges).
- Used for the following points:
  - Top-down enrichment depends on large, well-controlled cohorts and is sensitive to protocol, depth and batch.
  - Public clonotypes can arise from recombination or thymic-selection bias.
  - HLA is a central confounder.
  - V-gene usage differences across studies were dominated by technical protocol (TRBV12-3/12-4, 10x vs 5' RACE) and exceeded CD4 vs CD8 differences.
  - Batch effects occur even between sequencing runs within one protocol.
  - Enrichment should consider generation probability.
  - Large-scale testing on sparse data raises false-discovery risk.

O2. Chronister WD, Crinklaw A, Mahajan S, et al. (2021). TCRMatch: Predicting T-Cell Receptor
Specificity Based on Sequence Similarity to Previously Characterized Receptors. Frontiers in
Immunology 12:640725. DOI 10.3389/fimmu.2021.640725. Read: abstract; Results (IEDB comparison).
- Used for the following points:
  - CDR3beta similarity predicts shared epitope specificity better than random (baseline precision 0.084).
  - The relationship is far from deterministic: at TCRMatch cutoff 0.94, recall 0.213 and precision 0.532.
  - Short-to-long near-perfect alignments ("Identity Short") were poorly predictive (precision 0.124 or lower).

O3. Widrich M, Schaefl B, Pavlovic M, et al. (2020). Modern Hopfield Networks and Attention for Immune
Repertoire Classification. NeurIPS 2020 (34th Conference). Read: abstract, introduction, datasets,
Table 1 and results.
- Used for the following points:
  - Repertoire classification is framed as multiple-instance learning with witness rates down to 0.01%.
  - On real CMV data (Emerson cohort, 5-fold CV), AUCs were 0.515-0.831 (DeepRC 0.831, SVM-MinMax 0.825, burden test 0.699).
  - Benchmark designs in the literature include implanted-motif datasets, one category using 10,000 sequences per repertoire.
  - The introduction cites Dash et al. 2017 and Glanville et al. 2017 for the claim that sub-sequences of the CDR3 determine binding. These are secondary citations only.

### 2.3 Background knowledge, NOT retrieved (orientation only; not used as evidence)
- Dash et al. 2017 (Nature; TCRdist) and Glanville et al. 2017 (Nature; GLIPH): epitope-specific TCRs share CDR3 motifs. These are known here only as cited in O3.
- Pogorelyy et al. 2018 (PLoS Comput Biol): low-insertion, "fetal-like" clonotypes are over-represented in public sharing and change with age.
- Russell et al. 2022 (eLife): germline genetic variation influences V(D)J recombination statistics.
- Stadinski et al. 2016 (Nat Immunol): CDR3 hydrophobicity is associated with self-reactivity.

---------------------------------------------------------------------------------------------

## 3. Biological interpretation of the audit's rare-sharing structure

### 3.1 What was observed [AUDIT]
- Pairs share incidence-2 sequences with degree-corrected Pearson dispersion 29.3. The degree-preserving shuffle null gives about 1.00 (max 1.04).
- Excess sharing is concentrated in a minority of pairs: median O/E 0.50, 50% of pairs have O/E < 0.5 and 16% have O/E > 2.
  Every repertoire has 11-21 strong (O/E > 2) partners.
- The strong-sharing graph is not clustered: transitivity 0.149 vs density 0.163.
  Average-linkage clusters are weak (k=2 within/between O/E 1.10/0.88).
- The residual spectrum has a top eigenvalue of 105.5 and a bottom eigenvalue of -99.8.
  The audit counts 38 eigenvalues above the unit-variance null maximum (20.3). The same JSON also reports
  `semicircle_edge_scaled_by_dispersion` = 108.2.
- Leading eigenvectors from the incidence-2 and incidence-2-5 matrices correlate at |r| = 0.97.
- One pair is a mild overlap outlier (robust z 6.48). There are no duplicate repertoires.

Biology reading (Statistics should verify): the top eigenvalue does not exceed the edge expected for
iid residuals at the observed dispersion, and the spectrum is roughly symmetric. Together with
transitivity close to density and a narrow partner-count range (11-21, close to the binomial spread
expected at p = 0.163), this suggests something specific. The excess sharing behaves like many weak,
pair-specific affinities. It does not look like a few discrete groups or a few dominant axes. "38 latent dimensions"
should therefore be read as "high-dimensional excess sharing", not as 38 interpretable factors.

### 3.2 Candidate generative explanations [HYP], with the signature each predicts

| Explanation | Literature | Predicted signature | Fit to audit |
|---|---|---|---|
| Shared HLA alleles (thymic selection and HLA-restricted responses) | E1, E2, O1 | Overlapping multi-membership communities (about 12 class I+II alleles per person). Common alleles (e.g., one carried by ~half the population) should create a separable leading component and heterogeneous partner counts. Triangles modestly enriched. | Partial. A dominant common allele is not obvious. Many alleles each with weak effects, especially at class II, could approximate the near-random-graph pattern. Cannot be tested without HLA. |
| Shared exposure history (CMV/EBV-like persistent responses) | E1, E2 | Excess sharing concentrated in specific co-occurring sequence modules, typically at intermediate incidence | Testable label-free via sequence co-occurrence modules at incidence 3-50. Not yet examined. |
| Germline differences in recombination (TRB haplotypes, insertion/trimming) | E3 (sharing follows generation statistics); [BK-unverified] Russell 2022 | Smooth, low-dimensional gradients (e.g., insertion profile). Pairs with similar generation parameters share more. Strong transitivity. | Weak fit (no low-rank, transitive structure). Cannot exclude small contributions. |
| Age / thymic output (low-insertion public clonotypes) | [BK-unverified] Pogorelyy 2018 | One-dimensional gradient. Young-young pairs share more, with the effect concentrated in short, low-insertion junctions. | Weak fit for the same reason. Testable label-free: does pair O/E correlate with the pair's short-junction fraction? |
| Technical: shared batch/lane, cross-sample contamination, shared preprocessing | O1 | Batch creates transitive blocks. Contamination creates pair-specific, non-transitive excess that can concentrate on a few partner pairs. | Pair-specific excess is compatible with contamination. Batch blocks are not evident. The non-canonical boundary pattern (terminal V; first residue R) could serve as a batch marker. |
| Construction effect (if the data are subsampled or synthetic; origin not established) | O3 (benchmarks with implanted signals and fixed coverage exist) | Repertoires drawn from overlapping source pools of many components produce approximately independent pair affinities | Compatible. Fixed depth of 25,000 and negligible duplication are consistent with subsampling of unique clonotypes or simulation, but establish neither. |
| Related donors / repeat samples | (background §10) | A few extreme pairs | Only one mild outlier. Not a dominant explanation. |

Present data cannot discriminate between HLA-like multi-membership, exposure modules, contamination and
construction effects. One useful label-free diagnostic follows DeWitt 2018 (E2): check whether the excess
sharing is carried by co-occurrence modules, meaning sequence sets that recur in a consistent subset of
repertoires. Such modules would indicate HLA-like or exposure-like biology. Pair excess spread over unrelated
sequences without module structure would indicate source-pool or technical effects.

### 3.3 How the structure should affect hypothesis testing
The structure plays three roles at once:
1. Nuisance (always). Repertoires and sequences are not exchangeable as independent units.
   Per-sequence hypergeometric p-values are each valid under label exchangeability, but their
   counts and aggregates have inflated variance. Global claims must therefore use repertoire-label permutation of the whole
   pipeline, which preserves the sharing structure.
   Low-dimensional adjustment (a few PCs or clusters) is unlikely to remove a high-dimensional structure.
2. Potential confounder. If the label is correlated with HLA, ancestry, exposure or batch, then
   label-aligned sharing and any classifier built on shared sequences will show "signal" that is not
   disease-specific. With the available data this cannot be separated from disease biology. It can only be
   described (e.g., diffuse vs concentrated, see H3).
3. Potential signal carrier. If label-associated sequences are shared among positives, they contribute
   to the sharing structure. Removing the structure would then remove the signal. Do not regress out sharing structure
   before testing labels. Test its label alignment directly (H3).
The structure has not been tested against labels (audit). Its label alignment is an open empirical question.

---------------------------------------------------------------------------------------------

## 4. Hypotheses

General premises:
- Labels are repertoire-level. The repertoire (n = 100; 50/50) is the statistical unit for all label inference. Sequences are candidate features, never labelled observations (background §9).
- The meaning of "positive" is unknown, so a signal could reside in either class. All tests should be two-sided, with directional asymmetry reported rather than assumed.
- Sampling depth is 25,000 sequences, so absence is not biological absence (background §4). Negative results bound detectable effects. They do not exclude signal.

### H1. Sparse exact-sequence signal: label-differential incidence of shared junctions (recommended PRIMARY)
Statement: a set of exact junction_aa sequences occurs in more repertoires of one class than expected under
exchangeable labels. The repertoire-level burden of training-derived class-enriched sequences then predicts held-out labels.

Biological rationale:
- Antigen exposure can leave recurrent, exact TCRbeta sequences across individuals that discriminate exposure status (E1, E5; O1 §3.1).
- Exposure-associated co-occurring TCR clusters exist (E2).
- In real cohorts, signal has been extracted at very low witness rates (O3; burden-test AUC 0.70 on CMV with large n).

Statistical unit: repertoire. Features: presence/absence of each sequence (incidence matrix; about 1.5e5 sequences have incidence of 2 or more).

Data required: junction_aa incidence plus labels only. Abundance is not needed. If the 25,000 rows were sampled
proportionally to clone size, presence would partly reflect expansion; this is unknown.

Where signal could plausibly sit:
- Intermediate incidence (about 3-50 repertoires).
- Not the >50 stratum, whose 1,809 near-ubiquitous sequences are best explained by generation bias (E3).
- Incidence-2 sequences carry little per-sequence evidence.

Power orientation (Biology calculation, no data used):
- With 50/50 labels, a perfect 10/0 split has one-sided hypergeometric P of about 5.9e-4, and an 8/0 split about 2.9e-3.
- Surviving Bonferroni across about 1.5e5 sequences (threshold about 3e-7) requires near-perfect splits at incidence of about 20 or more.
- Primary inference should therefore be aggregate, through an out-of-fold burden score and/or a count of class-skewed sequences against the permutation null. Per-sequence candidates should be descriptive.

Would support:
- Out-of-fold discrimination above the whole-pipeline label-permutation null, with selection nested inside training folds.
- An aggregate excess of class-skewed sequences over the permutation distribution.
- Some selected sequences recurring across folds and resamples.
- Signal not confined to the >50 public stratum.

Would weaken:
- Performance within the permutation null.
- No excess of skewed sequences.
- Unstable selections.
- Skew symmetric between classes at the level expected by chance.

Confounders and alternatives:
- (i) HLA/ancestry/exposure/batch correlated with label. These are indistinguishable here (E1 shows that HLA is readable from public TCRbeta).
- (ii) Generation probability. Under label permutation, Fisher-type statistics condition on incidence, so Pgen alone does not create label association. It does govern which sequences are testable and how candidates are interpreted (E3). It creates false association only if generation or selection processes differ by group (age, germline, protocol), which H4 partly checks.
- (iii) The overdispersed sharing structure (Section 3.3).
- (iv) Technical artefacts: candidates should be checked for over-representation of non-canonical junctions (terminal V, start R) and for an unusual length distribution.

Could establish:
- Statistical association between label and a sequence set.
- Within-partition predictive discrimination (exploratory, because the partition was previously explored).
- Candidate sequences, as hypotheses.

Cannot establish:
- Antigen specificity or mechanism.
- Disease-specificity as opposed to label-correlated HLA/batch.
- Generalization to other cohorts.

### H2. Private but convergent signal: near-identical sequence families or CDR3 motifs (recommended first follow-up)
Statement: label-associated structure is carried by families of similar but non-identical junctions, or by shared
CDR3 sub-sequence motifs, that recur across one class more than the other. This can hold even when the individual exact sequences are private.

Biological rationale:
- One epitope is recognized by many TCRs with conserved CDR3 features (background §6; Dash 2017 and Glanville 2017 as cited in O3; O1 §3.2).
- CDR3beta similarity enriches for shared specificity (O2; precision 0.53 vs 0.084 random at stringent similarity).
- Neighbour enrichment relative to a generation baseline marks responding clonotypes (E4; O1 §3.3).
- With 93% of sequences seen in only one repertoire, exact identity may miss most of a heterogeneous response.

Statistical unit: repertoire. Features: per-repertoire presence or count of family/motif members.

Data required: junction_aa only. Note that V/J genes are absent. Similarity in germline-encoded flanks (V-derived
start, J-derived end) can produce "families" that reflect V/J usage rather than antigen, and V/J usage is strongly
protocol-sensitive (O1 §3.4.1). Emphasizing the central, non-templated region is a biologically motivated design
consideration, not a requirement. Comparisons between sequences of very different lengths are poorly specificity-predictive (O2).

Would support:
- Families or motifs with class-skewed repertoire membership beyond permutation.
- Out-of-fold discrimination exceeding the matched exact-sequence (H1) pipeline.
- Signal carried by members that are individually private, so that it is not reducible to one public member.

Would weaken:
- No gain over H1.
- Family signal fully explained by a single public member.
- Symmetric skew.

Confounders:
- Neighbour density is strongly generation-dependent (E4). Family enrichment must therefore be judged between classes (label permutation), not against absolute density.
- V/J usage and length-distribution shifts (technical or germline).
- The sharing structure (Section 3).

Could establish: association and prediction at family/motif level, and candidate motifs.

Cannot establish: specificity. Even in curated data, similarity-based specificity transfer has precision of about 0.5 (O2), and pairing with alpha and HLA context is missing.

Additional consideration: the data origin is unknown. If the repertoires are semi-synthetic with motif-type signals (a
design used in the literature, O3), signal would sit in motifs within private sequences, which favours H2 over H1.
If they are real exposure data, exact public sequences (H1) have precedent. H1 and H2 together cover both regimes.

### H3. Label alignment of the latent rare-sharing structure (recommended same-cycle companion; seconds of compute)
Statement: the overdispersed pairwise sharing is partly label-aligned. Positive-positive and/or negative-negative
pairs share more rare or intermediate-incidence sequences than cross-label pairs.

Biological rationale:
- Occurrence patterns encode immune history and MHC background (E2).
- HLA is readable from shared TCRbeta (E1).
- Shared exposures produce co-occurring TCR clusters (E2).

Statistical unit: repertoire (network node). Statistics are computed over pairs, but inference must come from node-label
permutation, which keeps the whole dependence structure intact.

Data required: the existing label-free O/E matrices (incidence 2; 2-5 weighted), plus analogous 6-10 and 11-50 strata.
Within-PP, within-NN and PN contrasts should be pre-specified, with a small number of strata and multiplicity control.

Would support: within-class excess beyond permutation. It is more informative if concentrated at intermediate incidence.

Would weaken: no alignment. Note that H3 has low sensitivity to sparse signals, since a few dozen label-associated sequences are
negligible against 114,555 incidence-2 sequences. A null H3 does not refute H1 or H2.

Interpretation and diagnostics:
- A positive H3 shows that label and sharing structure are associated. On its own it cannot distinguish disease-driven sharing from label-correlated HLA, ancestry or batch.
- Concentration diagnostic: does the alignment disappear when a small number of training-selected class-enriched sequences are removed? If so, the signal is sparse and sequence-specific. If the alignment persists diffusely across the bulk of rare sequences, it is more consistent with population or technical structure.

Could establish: global association of the label with sharing structure.

Cannot establish: which sequences are involved, or mechanism.

### H4. Dense repertoire-level composition shift (confounder sentinel / alternative explanation)
Statement: the classes differ in global distributional features of the junction population. Examples: the shape of the length
distribution beyond its mean, amino-acid or physicochemical composition of the central region, the k-mer spectrum, and the fraction of short
"germline-like" junctions.

Rationale:
- Global composition reflects generation and selection statistics (E3), technical protocol (O1 §3.4.1), HLA, and age (Pogorelyy 2018 [BK-unverified]).
- Disease could shift composition broadly only through large expansions or systemic changes. Without abundance, and with about 25,000 unique clonotypes, such shifts would be muted.
- Under a sparse-witness model (witness rates of 0.01-1% in O3), global composition should not discriminate.

Unit: repertoire. Features: low-dimensional summaries. The audit already shows no difference in mean length, unique count or non-canonical fraction, with AUCs of 0.42-0.58 and CIs including 0.5.

Would support: cross-validated discrimination from low-dimensional summaries.

Would weaken: none.

Role: if H4 is positive, any H1 or H2 result must be weighed against a dense, possibly technical or demographic shift. If H4 is null, the case that H1 or H2 signals are not global-composition artefacts is strengthened.

Could establish: global association. Cannot establish: sequences or mechanism.

### H5. Heterogeneous, subgroup-restricted signal (conditional refinement, only if H1 or H2 is positive)
Statement: different positive repertoires carry different label-associated sequence sets, for example because HLA-restricted responses
to the same exposure differ by genotype (E2: TCR-MHC association; E1).

Testable implications:
- Out-of-fold scores within the signal-bearing class are heterogeneous (sensitivity plateaus at high specificity).
- Class-enriched candidates form co-occurrence modules that each cover subsets of that class.

Cannot establish: HLA causation, because HLA data are absent.

---------------------------------------------------------------------------------------------

## 5. Requirements for Statistics (design requirements, not methods)
1. Unit and inference:
   - The repertoire is the unit.
   - Global claims rest on repertoire-label permutation of the complete pipeline, including any feature selection, in a number adequate for the reported p-values.
   - Per-sequence p-values must not be treated as independent evidence.
2. Selection nesting:
   - All label-informed selection, thresholds and tuning stay inside training folds.
   - Use repeated stratified CV because n = 100, and report variance across repeats.
3. Pre-specification:
   - Fix a small set of primary statistics and thresholds, or select them in an inner loop.
   - Log every variant tried, to account for adaptive selection.
4. Direction: report both directions of enrichment and their asymmetry, because label semantics are unknown.
5. Stratification: report where in the incidence spectrum (2, 3-5, 6-10, 11-50, >50) the evidence sits.
6. Artefact checks on any candidates:
   - Non-canonical boundary fraction.
   - Length distribution.
   - Whether they come from strong-sharing partner pairs only.
7. Sharing-structure checks:
   - The H3 test.
   - Optionally, sensitivity of H1 predictions to removing a test repertoire's strongest sharing partners from training. A collapse in performance means prediction rests on partner-specific sharing, which is compatible with both biology and confounding and must be reported as such.
8. Candidates: report selection stability. Describe candidates as hypotheses. No external database annotation is possible here (no offline VDJdb/IEDB), and sequences must not be sent to external services.
9. Interpretation of negatives: report detectable-effect limits given n = 100 and depth 25,000. Do not report "absence of signal".

## 6. Recommendation

Primary for Cycle 1: H1 (exact-sequence differential incidence), with H3 run in the same cycle as a
pre-specified global test. H3 needs no label-informed selection and costs seconds.

Justification:
- Scientific value: H1 is the most direct literature-precedented route by which exposure-type labels manifest in TCRbeta-only repertoires (E1, E5, E2).
- One design yields three distinct evidence types: aggregate association, within-partition prediction, and candidate sequences.
- Testability with n = 100: exact identity has few researcher degrees of freedom (no distance or motif-length choices). The sparse incidence matrix (about 2.5M non-zeros) makes hundreds of whole-pipeline permutations cheap.
- Robustness: label permutation conditions on incidence, which neutralizes simple Pgen-driven publicness (E3). Permutation also absorbs the overdispersed dependence. Residual confounding (HLA/batch aligned with label) cannot be removed by any method here; H3 plus the concentration diagnostic at least characterizes it.
- Known weakness: H1 is blind to private, motif-level signal.

Follow-ups:
1. H2 in Cycle 2:
   - If H1 is null or weak, H2 tests whether signal exists at family or motif resolution.
   - If H1 is positive, H2 tests whether H1 candidates sit in wider convergent families.
   - In either case the H2 design must use between-class comparison to control generation-driven neighbour density (E4).
2. H4 as a low-cost alternative-explanation check. It can run alongside H1 if budget allows; it is mandatory context if H1 or H2 is positive.
3. H5 only if H1 or H2 yields robust signal.
4. Label-free diagnostic of the sharing structure (co-occurrence modules at incidence 3-50; correlation of pair O/E with short-junction or non-canonical fractions). This aids interpretation but is not required for label inference.

What would change this recommendation:
- If Statistics finds that sequences with incidence of 3 or more are too few or too weakly class-skewed to give H1 any feasible power even in aggregate, H2 should become primary.
- If H3 shows strong diffuse label alignment, the Cycle 1 report must frame any H1 prediction as possibly reflecting population or batch structure.

## 7. Key uncertainties
- Data origin (real subsampled vs simulated or semi-synthetic) is not established. This changes which confounders are biologically meaningful.
- Label meaning is unknown, and no HLA, V/J, age, batch or abundance data exist. Confounding by label-correlated background cannot be tested, only characterized.
- All 100 repertoires were explored previously. Every result here is exploratory and does not constitute independent validation.
- The literature evidence (E1-E5, O1-O3) concerns other cohorts, mostly with richer data. It motivates hypotheses but establishes nothing about this dataset.
