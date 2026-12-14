# 02 Cycle 1 interpretation and Cycle 2 hypothesis: Biology, V3 Delegation 9

Author role: tcr-ma-biology. Date: 2026-11-27. Continuation of parent run 20261127T152217Z_ma_scientific_4509.

Inputs read:
- protocol v3;
- biological_background_v1.md;
- my earlier report 01_hypotheses_and_literature.md (H1-H5; E1-E5; O1-O3);
- data_audit_report.md (label-free);
- design_preregistration.md Section 6 (power simulation);
- amendment_A1_pre_observation_interpretation_rules.md;
- cycle1_results_report.md (all sections).

Not accessed: holdout, historical runs, hidden evaluation material. Nothing was sent to Europe PMC except the two general queries logged in Section 5. No sequences, identifiers or results were sent.

Status caveat: the Reviewer's critique of the Cycle 1 results is running in parallel. Every [CYCLE1] number below is "not yet independently reviewed". If the Reviewer finds errors, the interpretation in Section 1 must be revisited.

Evidence labels:
- [EPMC]: retrieved through Europe PMC in this investigation. E1-E5 come from Delegation 2; E6-E12 come from this delegation.
- [OFFLINE]: read from /workspace/background/literature/. Only the named sections were read.
- [BK-unverified]: background knowledge, not retrieved, identifiers unverified. Used for orientation only.
- [AUDIT]: label-free data audit.
- [CYCLE1]: Cycle 1 statistics report (not yet reviewed).
- [HYP]: Biology reasoning or hypothesis.

---------------------------------------------------------------------------------------------

## 1. Biological interpretation of the Cycle 1 outcome

### 1.1 What Cycle 1 actually examined
Cycle 1 asked whether exact junction_aa strings recur in one class more than the other.

Where each repertoire's 25,000 rows sit in the incidence spectrum (class means pooled, from S2) [CYCLE1/AUDIT]:

| Incidence stratum | Share of rows | Rows per repertoire | H1 power |
|---|---|---|---|
| Private (incidence 1) | about 78.8% | about 19,700 | none by construction: a string seen once cannot be class-skewed |
| 2 | about 9.2% | about 2,300 | at most 0.2, even for 3,000 signal sequences |
| 3-5 | about 3.8% | about 960 | essentially none |
| 6-50 | about 3.0% | about 735 | the only zone where H1 was well powered |
| >50 | about 5.3% | about 1,320 | generation-dominated (E3) |

[HYP] Practical consequence: H1 had useful sensitivity only for the roughly 3-8% of each repertoire that recurs at incidence 6 or more, and much of that is near-ubiquitous, generation-favoured sequence. For at least 88% of each repertoire's content, Cycle 1 is uninformative.

### 1.2 What the null does imply [CYCLE1 + HYP]
- **Large exact public signals are not supported.** There is no evidence for a set of roughly 30-100 class-exclusive exact sequences at about 16% within-class prevalence. That corresponds to about 5-16 witness rows per signal-class repertoire, or 0.02-0.06% of rows. There is also no evidence for about 100 near-ubiquitous sequences with a large prevalence shift (0.85 vs 0.65).
- **The observed AUC is far below the detectable level.** The observed OOF AUC was 0.522. The minimal detectable AUC was about 0.62, and the null SD was 0.059.
- **The candidate list is noise-level.** Its set-level FDR is 0.89, so no individual exact sequence should be carried forward as a biological candidate. Cycle 2 should not reuse it (Section 2.6).

### 1.3 What the null does NOT imply
1. **Absence of label-associated biology.** Each item below is literature-supported context; how it applies to this dataset is [HYP].
   - **Real exposure signals are weak even with far more data.** The paradigmatic real exposure signal (CMV, E1) gave a burden-test AUC of only 0.699 in DeepRC's benchmark [OFFLINE O3, Table 1]. Across O3's datasets, cohorts ranged from 785 to 5,000 repertoires, averaging about 300,000 sequences each outside the low-coverage category. The exact CMV n was not checked.
   - Here n_train is 80 and depth is 25,000, an order of magnitude less on both axes. Per-sequence detection probability falls with sampling depth (background §4), so a CMV-like public signal could plausibly sit below the Cycle 1 limits. This is an extrapolation, not a calculation.
   - Exact-sequence classifiers (E1, E5) were built in cohorts of 600 or more subjects.
2. **Absence of convergent but private signal.**
   - Epitope-specific TCRs share conserved CDR3 motifs and global similarity without identity. Specificity groups span individuals, and the motifs are often peptide-contact points (E6 Glanville 2017).
   - Epitope-specific repertoires consist of a clustered core of similar receptors plus dispersed outliers (E7 Dash 2017).
   - Groups of biochemically similar TCRs ("meta-clonotypes") were detected more often in bulk repertoires than exact amino-acid matches (E10 Mayer-Blackwell 2021).
   - If a label-associated response is carried this way, its members would mostly be private strings at 25,000-row depth. H1 cannot see them by construction.
3. **Absence of heterogeneous (HLA-restricted) signal.**
   - Specificity groups "typically shared HLA alleles" (E6).
   - 59.7% of SARS-CoV-2 meta-clonotypes were more abundant in carriers of the putative restricting allele (E10).
   - A response restricted to HLA subgroups is spread over class subsets, which lowers per-sequence prevalence. The Cycle 1 limits were explicitly called optimistic for such signals (design Section 6).
4. **Absence of signal in data we do not have.** Several successful precedents used information unavailable here:
   - abundance or expansion (E4 ALICE; E8 Ostmeyer, whose 4-mer representation included abundance);
   - V-gene-encoded CDR1/CDR2 (tcrdist-based meta-clonotypes, E10);
   - paired alpha chains (E7).
   A null on junction_aa presence cannot address signals in those layers.
5. **Anything specific about the label.** The label meaning and the data origin are unknown, and the two regimes predict a null H1 for different reasons:
   - **Real bulk data:** exact public signals are expected to be sparse at this n and depth (point 1).
   - **Semi-synthetic data with signal in modified or added sequences:** in the benchmark designs of O3 (motifs implanted at witness rates of 0.01-10%) and E12 (signal in as few as 1 in 50,000 sequences), the signal sits in sequences that are mostly private, so H1 would be null by design.
   - The H1 null therefore does not discriminate between data-origin regimes. It shifts the burden to representations that can aggregate private sequences.

### 1.4 The nominal H3 result (P3 raw 0.045, Holm 0.135; MC interval straddles 0.05)
- **Not support** under R1. The decomposition is symmetric: PP and NN each exceed PN by about 0.034 in mean log O/E. Aggregate O/E is tiny: 1.020 within classes vs 0.981 between.
- **How the possible mechanisms would differ** [HYP]:
  - A presence-type response confined to one class (an exposure shared among positives) should mainly raise PP sharing: PP > NN ≈ PN.
  - Symmetric homophily (PP ≈ NN > PN) is the pattern expected if the two classes are drawn from partially distinct source populations, for example HLA/ancestry composition, collection batch or source pool (E2; O1 §3.4).
  - So if the nominal pattern were real, it would point more towards label-aligned population or technical structure than towards a class-specific response.
- **It is not significant, so this is a reading of a direction, not a finding.** Its relevance for Cycle 2: the motif-level features must be checked for inheriting this structure (Section 2.5c).

### 1.5 The post hoc patterns (observed after results; cannot be confirmed on these data)
**Observation** [CYCLE1]:
- Positives are slightly more private: private fraction 0.7908 vs 0.7843, about +160 rows per repertoire. Descriptive p 0.031; the incidence-2 delta has minP-adjusted p 0.10.
- Exact-sequence selection tilts toward negative-enriched sequences (stable set 78 positive-enriched vs 128 negative-enriched; K(0.01) 4 vs 19).
- The OOF score correlates negatively with the >50 public fraction (-0.27).
- These are **one** mutually dependent pattern, not several pieces of evidence.

**Reading** [HYP]: if positives carry slightly fewer shared background sequences, those shared sequences will look "negative-enriched". The negative-direction candidates are therefore most simply read as the shared background being diluted in positives, not as negative-class biology.

**Candidate explanations.** None can be distinguished with these data.

| Explanation | Basis | Prediction (not testable here without circularity) |
|---|---|---|
| Age / thymic output | Low-insertion public clonotypes decline with age [BK-unverified, Pogorelyy 2018] | The more private class has longer, higher-insertion private junctions |
| Clonal expansion / memory inflation in one class | Background §7. Only acts if row sampling were clone-size-weighted, which is unknown; duplication is negligible [AUDIT] | Private excess carried by expanded clones; unobservable without abundance |
| Sequencing/PCR error or processing differences (batch) | O1 §3.4.1 | Excess private strings are near-variants of other sequences in the same repertoire |
| HLA/ancestry diversity | E1, E2 | Diffuse; overlaps with the H3 symmetric pattern |
| Added or modified private sequences in one class (construction, or a real private response) | O3, E12 benchmark designs; E6/E10 biology | Excess private strings share sub-sequence structure (this is H2') |

Quantitative caveat:
- A uniform replacement of a fixed fraction of rows by novel private strings would lower every shared stratum in proportion.
- The observed deficit sits mostly at incidence 2 (-0.0050), with -0.0004 at >50.
- With per-stratum SDs of about 0.011 (incidence 2) and about 0.002 (>50), proportional and non-proportional deficits cannot be distinguished.

**Use in Cycle 2.** The private-fraction difference was found after looking at the results, and the same 100 repertoires cannot confirm it. Biology therefore does **not** propose it as a hypothesis. It must be used as a **nuisance baseline**: any Cycle 2 signal has to be shown not to reduce to "positives have slightly more private sequences" (Section 2.5e).

**Other post hoc items carry no biological information:**
- The +0.71 aa length excess of negative-enriched candidates: the null-selection reference p is 0.07, and random-label runs produce similar differences.
- The partner-removal drop: reproduced by class-matched removal (S1).

### 1.6 Net position after Cycle 1
- "No evidence detected at the stated sensitivity" is the correct summary.
- What remains untested:
  - (a) Private and rare sequences at sub-sequence or similarity resolution. This is the largest blind spot by far.
  - (b) Germline-flank (V/J-proxy) composition. Cycle 1's H4 tested length and central amino-acid composition, not flank composition.
  - (c) Heterogeneous subgroup signals (H5).
  - (d) Small exact public signals below the limits. These cannot be pursued further at n = 100.

---------------------------------------------------------------------------------------------

## 2. Cycle 2 hypothesis

### 2.1 Options considered

| Option | Verdict | Reason |
|---|---|---|
| H2 as originally stated (families OR motifs, all sequences) | Refine | Two representations times all universes gives too many design degrees of freedom. Including shared strings would partly re-test H1's feature space and import the overdispersed exact-sharing structure. |
| **H2' (refined H2): convergent central-region sub-sequence structure among private junctions** | **PRIMARY** | Targets the largest Cycle 1 blind spot (about 79% of rows). It was pre-declared as the follow-up to a null H1 (01 report, Section 6), so the choice is not driven by label-specific results. Strongest literature basis (E6, E7, E10, E8/E9, O1 §3.2-3.3). Feature space is disjoint from H1. |
| Germline-flank and length sentinel (V/J-usage proxy) | **COMPANION** | The main untested confounder for H2' given absent V/J. It also has biological content of its own. Cheap. |
| Publicness / private-fraction shift | Nuisance baseline only | Observed post hoc; circular on the same data (Section 1.5). |
| H3 follow-up (rare-sharing homophily) | Defer | Nominal only. Any follow-up is informed by the results. Symmetric pattern with low biological specificity. |
| Co-occurrence modules of exact sequences (incidence 3-50; E2) | Defer | Stays in exact-sequence space (about 7% of rows), largely within H1's reach. |
| Within-repertoire convergence excess (ALICE-like, independent of motif identity; E4, O1 §3.3) | Defer (candidate for Cycle 3) | Attractive for heterogeneous HLA-restricted responses. However, with no nucleotide sequences, abundance or Pgen model, it is confounded by sequencing-error near-variants and by generation-driven neighbour density, and these cannot be separated here. |
| H4 dense composition | Not primary | All four Cycle 1 sentinel variants were null (AUC 0.39-0.58). Only the untested flank component is carried into the companion. |
| H5 | Conditional | Only if H2' or a later analysis is positive. |

### 2.2 PRIMARY H2': convergent sub-sequence structure among private junctions

**Statement.** Among junctions that are private (seen in exactly one of the 100 repertoires), short shared sub-sequence structure in the non-templated central region of CDR3β is carried by a different proportion of receptors in one class than in the other. "Short shared sub-sequence structure" means a motif or a near-identity family core. The class difference exceeds what exchangeable labels produce, even though no individual junction recurs.

**Biological rationale:**
- **Specificity is carried by motifs and similarity, not identity.** TCRs recognising one pMHC share conserved CDR3 motifs and global similarity across individuals. GLIPH motifs were often peptide-contact residues, and mutagenesis showed them to be "critical and sufficient" for shared recognition (E6). Epitope-specific repertoires have a clustered core with shared motifs (E7). Similarity-based specificity transfer works, but imperfectly (O2: precision 0.53 at stringent similarity vs 0.084 baseline).
- **Aggregating similar receptors increases power.** Clustering is used top-down for exactly this reason: "to overcome the sparsity of exact sequence matches ... clustering-based methods increase statistical power" (O1 §3.2). Meta-clonotypes were detected in bulk repertoires more often than exact matches (E10).
- **Motif-level repertoire classification has precedent:**
  - a biophysicochemical CDR3β 4-mer motif distinguished tumour-infiltrating from healthy-tissue repertoires (E8);
  - a related motif generalised to a blinded ovarian-cancer cohort, though with a drop from 95% CV accuracy to 80% (E9);
  - motif-implanted benchmarks show detectability down to low witness rates when cohorts are large (O3; E12).
- **Why the central region.** CDR3β contacts with peptide are concentrated in the central, largely non-templated loop [BK-unverified, structural literature; consistent with E6's "contact points"]. The V-encoded start and J-encoded end mainly reflect gene usage (Section 2.3).
- **Why private junctions.** About 79% of each repertoire is private [AUDIT]. Cycle 1 is completely blind there. Private strings do not contribute to the overdispersed exact pairwise sharing (Section 2.5c). Defining the universe needs no labels.

**Statistical unit and features (junction_aa only):**
- Unit: the repertoire (n = 100; 50/50). Sequences and motifs are features, never labelled observations.
- Features: per-repertoire measures of how many private junctions carry each central-region motif or family core.
  - The receptor is the counting unit: a junction counts once per feature, however many overlapping occurrences it has.
  - Measures are normalised to the number of private junctions in that repertoire, because the classes may differ slightly in private count (Section 1.5).
- Data required: junction_aa strings and labels only. Incidence across the 100 repertoires is used label-free, to define "private".

**Where signal could plausibly sit** [HYP, informed by the literature]:
- **Witness rate.**
  - In bulk blood, antigen-specific receptors are a small minority (background §8). Literature benchmarks span witness rates of 0.01-10% (O3) and as low as 0.002% (E12, synthetic).
  - At 25,000 rows, 0.1% is about 25 receptors per repertoire and 1% about 250.
  - For scale only: the post hoc private excess in positives (about 160 rows, 0.65%) falls in this range. It is non-specific and post hoc, and it is not evidence for H2'.
- **Breadth.** Each class-skewed feature should be carried by many **distinct** junctions across many repertoires of one class. That is the operational meaning of convergence.
- **Heterogeneity.** If the response is HLA-restricted (E6, E10), different features may each cover only part of the class.
- **Direction.**
  - Unknown, so tests are two-sided.
  - A predominantly one-directional enrichment fits a presence-type response or construction.
  - Symmetric skew fits population structure.
  - Conditional expectation, stated because the Cycle 1 pattern was seen [HYP]: if the post hoc privateness reflects added label-associated private receptors, enrichment would be positive-directional. This is NOT a preregistered directional hypothesis.
- **Not expected.** Signal confined to germline flanks (that is the companion's domain) or to the most generation-favoured sequence features (Section 2.5b).

**Expected power, honestly stated** [HYP from OFFLINE/EPMC]:
- DeepRC's low-coverage category used real sequences with implanted noisy motifs at 10,000 sequences per repertoire (O3, Table 1). Datasets in that paper had 785-5,000 repertoires; the per-category n was not checked, but it is far above 100.
  - Single motif at 1% witness rate: simple methods reached AUC 1.0.
  - Single motif at 0.1%: only DeepRC stayed high (0.98). Burden test 0.64, SVM 0.58, logistic regression 0.59.
  - Multiple motifs at 0.1%: burden test 0.89.
- GLIPH found only 16 of 141 groups spanning multiple individuals, even in antigen-reactive sorted cells from 22 donors (E6). Cross-individual convergence in unsorted bulk repertoires will be much sparser.
- At n = 100, H2' will probably detect only signals near the 1% end, or highly homogeneous ones. A label-free power simulation is therefore a design requirement (Section 2.6, R-P), so that a null is interpretable.

### 2.3 COMPANION C2: germline-flank and length sentinel (V/J-usage proxy)

**Statement.** The classes differ in the composition of the germline-templated N-terminal and C-terminal portions of the junction, or in the junction-length distribution. These are proxies for TRBV/TRBJ usage and trimming or insertion profile.

**Rationale.** V/J information is absent, but junction_aa begins with V-encoded and ends with J-encoded residues, so flank composition is a partial V/J readout [HYP]. V/J usage shifts arise from several sources:
- Sequencing protocol. TRBV12-3/12-4 separated samples by 10x vs 5' RACE more strongly than CD4 vs CD8 did (O1 §3.4.1).
- Germline haplotypes [BK-unverified, Russell 2022].
- HLA-driven selection, and T-cell subset composition (O1).
- Genuine disease-linked usage, for example a TRBV9-associated cluster in HLA-B27 arthritis (O1 §3.3).

Cycle 1's H4 covered length and central amino-acid composition but not flank composition [CYCLE1].

**Role.**
- If C2 is positive, any H2' signal must be shown not to be explained by flank or length differences, and a positive C2 is itself a V/J-level association. Its origin (technical, germline, HLA or disease) cannot be determined.
- If C2 is null, it must NOT be read as excluding V/J effects unless its power has been shown (lesson of R7).

**Unit/features.** Repertoire-level, low-dimensional flank-composition and length-distribution summaries, using the same region boundary rule as H2' (Section 2.6, D2).

### 2.4 What would support or weaken H2'

**Support**, in increasing strength:
1. The pre-specified primary statistic(s) exceed the whole-pipeline label-permutation null under the pre-declared multiplicity rule.
2. The signal is carried by central-region features of private junctions and is not reproduced by C2.
3. It adds discrimination beyond the private-fraction and length/flank baselines.
4. It is sparse in feature space: few features, each carried by many distinct junctions across many repertoires, with stable selection across folds and repeats.
5. Class-skewed features are not concentrated among the most generation-favoured features relative to matched backgrounds.
6. It is predominantly one-directional, or at least not a symmetric homophily pattern.
7. Related features cohere, for example overlapping or substitution-related cores.

**Weaken:**
- A null result **in combination with** demonstrated power in the label-free convergent-signal simulation. A null without demonstrated power is uninformative.
- Signal reproduced by flank/length composition or by the private fraction alone.
- Dense, diffuse shifts across many features: this suggests composition, generation or technical differences, not convergence.
- Signal carried mostly by a few repertoires or by sequence-dense feature regions.
- Motif-space similarity that mirrors the exact-sharing O/E structure with a symmetric PP ≈ NN > PN pattern.

### 2.5 Confounders and alternative explanations, with design requirements

**(a) Germline-encoded flanks standing in for V/J usage.**
- Whole-junction motifs or near-identity families will be dominated by shared V-start and J-end residues. Two junctions with the same V, J and length differ mainly in the centre.
- Requirements:
  - The primary feature region must exclude the templated ends by a fixed, label-free, pre-declared rule.
  - The boundary may be derived label-free from pooled positional diversity, by length, if Statistics wishes.
  - Flank content is analysed only in C2.
  - Descriptively, report whether class-skewed central features co-occur with particular flank compositions (V/J-linked selection).
  - Residual coupling remains: trimming links central residues to the V/J genes. D-encoded residues (e.g., Gly-rich cores) are also germline and generation-favoured.

**(b) Generation-driven feature and neighbour density.**
- Some cores, especially short, low-insertion or D-encoded ones, occur in many receptors in every repertoire purely through recombination (E3, E4; O1 §3.3).
- Label permutation conditions on this, so density alone does not create association. Density can create association if the classes differ in generation statistics (age, germline, protocol).
- No Pgen model is available.
- Requirements:
  - Use label-free pooled feature frequency across all 100 repertoires as an empirical generation-propensity proxy.
  - Compare class-skewed features against propensity-matched backgrounds, as was done for incidence in Cycle 1 (A1 C1).
  - Judge enrichment only between classes, never against absolute density.

**(c) The overdispersed sharing structure and possible label-aligned population structure.**
- Private junctions do not enter exact sharing. Near-identity and motif co-occurrence, however, may carry the same latent structure (HLA, ancestry, batch, source pool).
- Requirements:
  - Inference by whole-pipeline repertoire-label permutation, which preserves all between-repertoire dependence.
  - A label-free diagnostic: how strongly repertoire-pair similarity in H2' feature space aligns with the incidence-2 O/E matrix.
  - For any positive result, a PP / NN / PN-type directional decomposition, read as in Section 1.4.

**(d) Length distribution.**
- Longer junctions contain more sub-sequences and more chances to carry any feature. Position-anchored features depend on length. Neighbour density depends strongly on length.
- Requirements:
  - Features are length-normalised or length-stratified by a pre-declared rule.
  - Signal-carrying junctions are compared with length-matched backgrounds.
  - C2 includes the length distribution.
  - Cycle 1's length8 sentinel was null (AUC 0.393), which does not exclude subtle shifts.

**(e) Class difference in private fraction (post hoc nuisance).**
- Requirements:
  - Features are normalised per private junction.
  - The design reports whether H2' discriminates beyond a repertoire-level private-fraction baseline.
  - A label-free simulation checks that a pure privateness shift without motif structure does not register as H2' signal. Use a range of magnitudes that includes the post hoc value, and state that this magnitude is results-informed.

**(f) Technical: sequencing error and non-canonical junctions.**
- Error-derived single-substitution variants are private and similar to a parent sequence.
- Non-canonical junctions (0.6%; the terminal-V and initial-R patterns) may be processing artefacts [AUDIT].
- Requirements:
  - A pre-declared rule for non-canonical and very short junctions; 857 junctions are shorter than 8 aa and have essentially no central region.
  - Optionally, a descriptive check of whether signal-carrying private junctions are unusually often near-variants of shared junctions.

**(g) Construction effects.**
- If the data are semi-synthetic, a positive H2' is a valid statistical association but not biology.
- This cannot be distinguished from a real private response with these data. It must be stated as an alternative explanation.

### 2.6 Design requirements and degrees of freedom to fix before any real-label computation
Biology gives requirements; method choice belongs to Statistics.

| ID | Degree of freedom | Requirement / biological consideration |
|---|---|---|
| D1 | Representation | Choose ONE primary operationalisation of "convergence", either sub-sequence motifs or near-identity family cores, plus at most one pre-declared secondary. **Biology's weak preference:** central-region sub-sequence features. Without V/J, whole-junction similarity is dominated by germline flanks, and motif features scale trivially. Families restricted to the central region are equally acceptable. |
| D2 | Central-region rule | Fixed, label-free, the same for H2' and C2. Declare the handling of short junctions. Optionally one sensitivity variant. |
| D3 | Sequence universe | Primary: private junctions (incidence 1 across all 100 repertoires, label-free). Declare that this is computed transductively without labels. Optional secondary: incidence 1-2. Shared junctions are excluded from the primary because H1 covered them. |
| D4 | Position handling | Position-free or anchored relative to junction ends. Fix in advance. |
| D5 | Alphabet / degeneracy | Exact residues, or substitution-tolerant (physicochemical classes; cf. E8's biophysicochemical motifs, E10's "biochemically similar"). Fix in advance or select in an inner loop; log all variants. |
| D6 | Motif length / similarity radius | Not prescribed. Either a single pre-declared value or a small grid selected within training folds only. Every value tried is logged and counted in adaptive-selection accounting. |
| D7 | Feature value | Receptor-level counting; per-repertoire normalisation by private-junction count; length handling (2.5d). |
| D8 | Feature-universe filter | Label-free only, e.g., minimum breadth in distinct junctions or repertoires. Fixed in advance. Label-free steps may be computed once and shared across permutations, which makes whole-pipeline permutation feasible at 2.5M rows. |
| D9 | Primary statistic(s) | One or two, two-sided, with a pre-declared multiplicity rule and pre-declared interpretation rules (as A1 R1-R10 did for Cycle 1). Report predictive discrimination and statistical association separately. |
| D10 | Baselines / sentinels | C2 (flank/length), and the repertoire private-fraction baseline. Pre-declare how their outcomes condition the reading of H2'. |
| D11 | Localisation and descriptive outputs | Sparse vs dense, breadth per feature, direction, propensity- and length-matched backgrounds, motif-space vs exact-sharing alignment, stability. Candidate motifs are reported with a set-level FDR and as hypotheses only. |
| D12 | Independence from Cycle 1 outputs | H2' must not be seeded with, filtered by, or tuned on Cycle 1 candidates or post hoc patterns. The private-fraction baseline is the single declared exception, used as a nuisance control only. |
| R-P | Power / interpretability | Before the real-label run, run a label-free simulation implanting **convergent** (not exact) signals into private junctions. Scenarios should span: witness rate (about 0.05-1% of rows), motif degeneracy, prevalence within the class (all vs subsets, to mimic H5/HLA), direction, and central vs flank location. Add the privateness-only negative control (2.5e). This defines detectable limits for interpreting a null. |
| R-L | Leakage and scope | All label-informed steps are nested in training folds. Repeated stratified CV. Whole-pipeline permutation with B adequate for the Holm thresholds. Results are exploratory (previously explored partition; Cycle 2 design chosen after a Cycle 1 null). |

### 2.7 What H2' could and could not establish
**Could establish** (exploratory, within this partition):
- a statistical association between the label and convergent central-region sub-sequence content of individually private receptors;
- within-partition predictive discrimination;
- localisation: central vs flank, private vs shared, sparse vs dense, direction;
- candidate motifs as hypotheses for external validation.

**Could not establish:**
- antigen specificity. Even curated similarity transfer has precision of about 0.5 (O2), and alpha chain, CDR1/2 and HLA context are missing;
- disease mechanism or disease-specificity as opposed to label-correlated HLA, ancestry, age or batch;
- whether the signal is biological or a construction effect;
- generalisation. CV estimates of motif classifiers can be optimistic (E9: 95% CV vs 80% blinded test);
- confirmation of any Cycle 1 post hoc pattern.

**A null H2' with demonstrated power** would bound homogeneous, central-region convergent signals at the simulated witness rates. It would still not exclude heterogeneous, low-witness-rate or abundance-, V-gene- or alpha-dependent signals.

---------------------------------------------------------------------------------------------

## 3. Recommended follow-up sequence
1. Statistics designs H2' + C2 against Section 2.6, including the R-P simulation. The Reviewer pre-checks the design if the Coordinator judges it material.
2. Real-label run once, frozen.
3. Contingent next steps:
   - **If H2' is positive:** check robustness against C2, the private-fraction baseline and propensity-matched backgrounds, and inspect whether the class-skewed features split into subgroup-specific modules (H5). Biology then interprets candidate motifs cautiously; no external database is available offline.
   - **If H2' is null with adequate power:** consider within-repertoire convergence (Section 2.1), with its confounders stated, or stop with a bounded negative conclusion.
   - **If H2' is null without adequate power:** report it as uninformative. Do not add variants to chase significance.

---------------------------------------------------------------------------------------------

## 4. Key uncertainties
- The data origin (real subsampled vs semi-synthetic) and the label meaning are unknown. This determines whether a positive H2' would be biology or construction, and it cannot be resolved here.
- The Cycle 1 numbers have not yet been independently reviewed.
- The H2' design is chosen after a Cycle 1 null on the same 100 repertoires. It was pre-declared as the contingent follow-up, but the refinement (private universe, flank sentinel, privateness baseline) was written with knowledge of Cycle 1 descriptive results. The Coordinator and Reviewer should treat this as a potential selection influence.
- Power at n = 100 for realistic (≤ 0.1%) witness rates is expected to be low (O3 Table 1; E6). The R-P simulation is essential.

---------------------------------------------------------------------------------------------

## 5. Literature: queries, retrieved sources and contribution

### 5.1 Search log (this delegation; cap of two)
| # | Query (verbatim) | Status | Contribution |
|---|---|---|---|
| 1 | `(TITLE:"meta-clonotypes" OR TITLE:"specificity groups in the T cell receptor repertoire" OR TITLE:"Biophysicochemical motifs in T-cell receptor") AND SRC:MED` | OK, 5 hits | E6, E8, E9, E10 used; E11 retrieved, not used |
| 2 | `(TITLE:"limits of machine learning models for adaptive immune receptor" OR TITLE:"quantifiable predictive features define epitope-specific") AND SRC:MED` | OK, 2 hits | E7, E12 used |

- No HTTP 502 or gateway failures occurred, and no searches from Delegation 2 were repeated.
- Each query answered a specific emerging question:
  - Query 1: is there evidence that phenotype-relevant TCRβ information lives in convergent or motif-level features beyond exact clonotypes, and are such features HLA-restricted?
  - Query 2: what is the structure of epitope-specific repertoires, and what limits apply to repertoire classification at low witness rates?
- Title-field restriction was used because Delegation 2 showed recency-dominated ranking. This strategy verifies targeted literature and is not a broad survey.
- The tool returned null journal fields. Journals are inferred from DOI prefixes.
- Only abstracts were read for E6-E12.

### 5.2 New references [EPMC] (abstract-level)
- **E6.** Glanville J, Huang H, Nau A, et al., Davis MM (2017). Identifying specificity groups in the T cell receptor repertoire. Nature. PMID 28636589; PMCID PMC5794212; DOI 10.1038/nature22976.
  - Findings: GLIPH clusters TCRs by conserved CDR3 motifs and global similarity. The motifs are often peptide-contact points, and mutagenesis showed them critical and sufficient. In 5,711 TCRβ from reactive CD4 T cells of 22 donors there were 141 groups, 16 spanning multiple individuals, and groups typically shared HLA alleles.
  - Use: core rationale for H2'; HLA-heterogeneity caveat; expected sparsity of cross-individual convergence.
  - Limitation: antigen-reactive sorted cells, not bulk repertoires.
- **E7.** Dash P, Fiore-Gartland AJ, Hertz T, et al., Thomas PG (2017). Quantifiable predictive features define epitope-specific T cell receptor repertoires. Nature. PMID 28636592; PMCID PMC5616171; DOI 10.1038/nature22383.
  - Findings: ten epitope-specific repertoires (paired αβ, 110 subjects) each contain a clustered core with shared motifs plus dispersed outliers.
  - Use: motif-level features capture only part of a response.
  - Limitation: paired chains, tetramer-sorted.
- **E8.** Ostmeyer J, Christley S, Toby IT, Cowell LG (2019). Biophysicochemical motifs in T-cell receptor sequences distinguish repertoires from tumor-infiltrating lymphocyte and adjacent healthy tissue. Cancer Research. PMID 30622114; PMCID PMC6445742; DOI 10.1158/0008-5472.can-18-2292.
  - Findings: biophysicochemical CDR3β 4-mer motif with an abundance-informed logistic model; patient-holdout CV accuracy 93% and 94%.
  - Use: precedent for motif-level repertoire classification and degenerate alphabets.
  - Limitations: tumour vs adjacent tissue (enriched); abundance used.
  - In O3's benchmark this 4-mer MIL approach was weak on several datasets (Table 1) [OFFLINE].
- **E9.** Ostmeyer J, Lucas E, Christley S, et al., Cowell LG (2020). Biophysicochemical motifs in T cell receptor sequences as a potential biomarker for high-grade serous ovarian carcinoma. PLoS ONE. PMID 32134923; PMCID PMC7058380; DOI 10.1371/journal.pone.0229569.
  - Findings: CV accuracy 95%, blinded independent test 80%.
  - Use: motif signals can generalise, and CV estimates are optimistic.
- **E10.** Mayer-Blackwell K, Schattgen S, Cohen-Lavi L, et al., Fiore-Gartland A (2021). TCR meta-clonotypes for biomarker discovery with tcrdist3 enabled identification of public, HLA-restricted clusters of SARS-CoV-2 TCRs. eLife. PMID 34845983; PMCID PMC8631793; DOI 10.7554/elife.68605.
  - Findings: groups of biochemically similar TCRs were detected in bulk repertoires more often than exact amino-acid matches; 59.7% (1,093 of 1,831) were more abundant in carriers of the putative restricting HLA allele (FDR < 0.01).
  - Use: family-level aggregation increases detection; convergent features are HLA-restricted, which brings both heterogeneity and a confounder.
  - Limitations: seeded with antigen-associated TCRs (bottom-up); tcrdist uses V-gene CDR loops, which are unavailable here.
- **E11.** James CA, et al. (2022). Durable expansion of TCR-δ meta-clonotypes after BCG revaccination in humans. Front Immunol. PMID 35432299; PMCID PMC9005636; DOI 10.3389/fimmu.2022.834757.
  - Retrieved; not used (TCR-δ, off-target).
- **E12.** Kanduri C, Pavlović M, Scheffer L, et al., Sandve GK (2022). Profiling the baseline performance and limits of machine learning models for adaptive immune receptor repertoire classification. GigaScience. PMID 35639633; PMCID PMC9154052; DOI 10.1093/gigascience/giac046.
  - Findings: about 1,000 synthetic datasets with about 250,000 AIRRs in total; L1-penalised logistic regression reached high accuracy even with signal in 1 of 50,000 sequences.
  - Use: in synthetic benchmarks, low-witness-rate sequence-pattern signals can be detectable by baseline methods; performance depends on dataset properties.
  - Limitations: the abstract does not give the per-dataset sample sizes or features behind that result, and those were not checked. Synthetic data. Not evidence about this dataset.

### 5.3 Offline references re-consulted (sections read this delegation)
- O1 Vandoren 2026, §3.2 (clustering), §3.3 (convergence, TRIASSIC, TRBV9 example) and §3.4.1 (protocol effects on V usage). Lines 540-650 of the text file were re-read.
- O3 Widrich 2020: related-work paragraph on Ostmeyer's 4-mer MIL; the datasets paragraph (four categories, witness rates 0.01-10%, low-coverage category with 10,000 sequences per repertoire, 785-5,000 repertoires per dataset); Table 1.
- O2 Chronister 2021: not re-read. Figures are cited from the 01 report.

### 5.4 Earlier references used here (from 01 report)
- E1 Emerson 2017 (PMID 28369038).
- E2 DeWitt 2018 (PMID 30152754).
- E3 Elhanati 2018 (PMID 29944757).
- E4 Pogorelyy 2019 (PMID 31194732).
- E5 Zhou 2023 (PMID 36977685).
- [BK-unverified] Pogorelyy 2018 (age and low-insertion publicness); Russell 2022 (germline effects on recombination).
