# D08 — Biology: interpretation of the cycle-1 negative result and ranked cycle-2 hypotheses

Agent: tcr-ma-biology · Delegation D08 · Investigation 20261203T170926Z_ma_scientific_2265
(continuation run 20261203T222045Z_ma_scientific_4968) · Cycle 1 interpretation → cycle 2 proposal.

Read: protocol (/workspace/protocols/multiagent_pilot_v3_ds8.md); D01 (own);
D02 (/workspace/results/statistics/D02_profile_and_design.md);
D05 (/workspace/results/statistics/D05_primary_results.md);
D06 (/workspace/work/coordination/D06_reviewer_preaudit.md);
coordination state record (session 2). D07 was running in parallel and is **not** reflected here;
its findings may qualify D05 and therefore also parts of §1.

No computation was performed in this delegation. No participant-level rows, sequences or identifiers
are reproduced. No sequences, identifiers, metadata or results were sent to Europe PMC.

---

## 1. What the D05 negative result does and does not imply

### 1.1 The precise scope of the tested claim

D05 executed one frozen, pre-specified design: **presence/absence of exact public TCRβ
junction_aa clonotypes** (global incidence ≥ 5), with in-fold Fisher (marginal) or CMH
(conditional, 108 age × HLA-risk × depth cells) selection, scored as a depth-calibrated
observed/expected burden per repertoire.

The statistical unit is the repertoire. The verdict WEAKENS therefore supports exactly one
negative statement:

> In this cohort, at this depth, a burden of exactly-matching public TCRβ junction_aa clonotypes
> selected by marginal or cell-stratified enrichment does not discriminate T1D repertoires from
> negative repertoires, either marginally (AUC 0.524, p 0.25) or within age × HLA-risk × depth
> cells (sAUC 0.489, p 0.65), and adds nothing measurable to the covariate model (OR/SD ≈ 0.98).

Four features of the result make it a reasonably strong negative *for this representation*:
- the marginal readout is also null, so it is not merely a case of over-conditioning;
- the T1D–CTRL contrast (the comparison least diluted by familial/HLA sharing) is null as well
  (sAUC 0.435, i.e. if anything below chance);
- the depth-subsampled (S1), HLA-informative-only (S3), family-pruned (S4) and batch-pruned (S5)
  variants are all null, so the main technical candidate explanations for a *masked* signal
  (depth, detectable relatedness, the non-canonical batch proxy) are individually unsupported;
- no single clonotype survives multiplicity correction, and fold-to-fold selection is unstable
  (max 24/25 for Arm M, no clonotype ever selected in all folds), which is the pattern expected
  when selection is driven by noise rather than by a reproducible feature set.

### 1.2 What the result explicitly does **not** imply

- **It is not evidence that T1D leaves no imprint on the TCRβ repertoire.** The design's own power
  statement bounds detectability at roughly ≥ 0.06 sAUC; anything smaller is invisible here.
  In multiple-instance terms the relevant quantity is the witness rate — the fraction of sequences
  in a repertoire that carry class information. The offline DeepRC paper documents repertoire
  classification tasks with witness rates down to 0.01 % and shows that a burden test (the method
  class used in D05) degrades sharply relative to attention-based models exactly in the
  low-witness-rate, noisy-motif regime (offline: Widrich et al. 2020, Table 1: burden test AUC
  0.640 vs DeepRC 0.984 at a 0.1 % single-motif witness rate; 0.891 vs 0.938 for multiple motifs).
  A null burden test is therefore weak evidence about low-witness-rate or motif-distributed signal.
- **It says nothing about antigen specificity**, in either direction. Exact-match publicness is not
  a specificity assay (see §4).
- **It does not establish that the covariate-driven structure is artefactual.** Age, depth/clonality
  and risk-HLA differences between groups are real and large (covariate-only CV AUC 0.834, age alone
  0.762). The negative result concerns *additional* information in exact public clonotypes, not the
  existence of repertoire-level differences.
- **It does not transfer to other representations**: similarity/motif families, V/J context,
  abundance weighting, length or composition spectra, or CDR3 generation-probability-aware features
  were all excluded by design (V/J because ~22 % of rows are ambiguous or family-level).

### 1.3 Competing explanations, and which the current data can and cannot separate

I rank these by how much the existing evidence constrains them.

**(a) Representation mismatch — exact matching vs convergent/similar CDR3 families.**
*Status: NOT distinguished by the current data; the leading remaining explanation.*
Biologically, TCRs recognising the same pMHC frequently share a motif rather than a full junction;
the offline TCRMatch benchmark quantifies this directly — among IEDB CDR3β with known epitopes,
and after explicitly removing identical sequences, k-mer/BLOSUM similarity recovered same-epitope
partners with recall ≈ 0.21 at precision ≈ 0.53, i.e. a large share of same-specificity receptors
are *similar but not identical* (offline: Chronister et al. 2021, DOI 10.3389/fimmu.2021.640725).
The offline review makes the same methodological point: clustering/convergence approaches exist
precisely because exact matching is too sparse, and they increase statistical power by aggregating
related receptors (offline: Vandoren et al. 2026, §3.2–3.3). D05 collapsed every near-neighbour
family into unrelated features, so any signal carried by a motif shared across non-identical
junctions was distributed across thousands of individually sub-threshold features. This is the
single most plausible reason a true effect could be missed, and the current analysis cannot
exclude it.

**(b) Low frequency and privacy of disease-relevant clones in blood.**
*Status: NOT distinguished; biologically well motivated.*
Two independent arguments. First, the global index shows 84 % of unique canonical junctions are
private (seen in exactly one repertoire) and the primary design only ever examined the
~2.1 M clonotypes with incidence ≥ 5 — roughly 4 % of the unique-junction space. If disease-relevant
receptors are mostly private at this sequencing depth, they were structurally outside the candidate
set. Second, published work indicates islet-antigen-reactive TCRβ chains are detectable in blood
but at frequencies requiring targeted enrichment rather than bulk sampling: V-gene-targeted TCR
sequencing was developed specifically to quantify public islet-reactive clonotypes in peripheral
blood (Europe PMC: Landry et al. 2026, PMID 41411061, DOI 10.1172/jci.insight.186004), and
autoantigen-specific clonotypes have been characterised mainly by sorting/antigen-specific
enrichment rather than bulk repertoire screens (Europe PMC: Eugster et al. 2024, PMID 39472557,
DOI 10.1038/s41467-024-53255-9). Importantly, the same literature also warns that mere presence is
not disease-discriminating: GAD65-reactive naive and memory T cells are present in healthy donors
at similar ratios, with differences appearing in clonal size and phenotype rather than in
presence/absence (PMID 39472557). A presence-only representation is poorly matched to a
quantitative, clone-size-level difference.
*Note:* within-repertoire junction uniqueness means `templates` is the only abundance proxy, and
the protocol flags its biological interpretation as unverified.

**(c) Compartment mismatch.**
*Status: NOT testable with the available fields.*
Bulk peripheral blood mixes naive, memory, CD4, CD8 and regulatory subsets; the offline review
emphasises that bulk repertoires are composite mixtures, so a subset-restricted effect is diluted
by the dominant naive compartment (offline: Vandoren et al. 2026, §3.4.2; and D01's
PMID 42695455). Autoimmune effector populations of interest are enriched in tissue — in T1D,
islets and the pancreas-draining lymph node — and tissue-resident memory populations do not
recirculate freely (Europe PMC: Tabatabaei & Bromley 2026, PMID 42769928,
DOI 10.3389/fimmu.2026.1903750). No subset, sorting or tissue information exists in ds8, so
dilution cannot be measured, only acknowledged.

**(d) Comparator heterogeneity.**
*Status: PARTIALLY excluded.*
A priori, 433/610 negatives being first-degree relatives is a serious dilution concern: FDR share
~50 % of the genome, often risk haplotypes, household exposures, and an unknown fraction have
pre-clinical autoimmunity (no autoantibody data). If the signal were genetic-background- or
exposure-driven, T1D-vs-FDR would be attenuated. D05 reports T1D–FDR sAUC 0.497 **and**
T1D–CTRL sAUC 0.435 — i.e. the less-diluted comparison is not better. This argues against
comparator dilution as the sole explanation for *this* representation's failure. Caveat: the
T1D–CTRL cell-matched comparison rests on only 276 within-cell pairs and CTRL are much older,
so the matched subset is small and its own power is poor; the reviewer (D06, I-7) additionally
notes within-cell T1D–FDR pairs are probably enriched for siblings (overmatching, biasing toward
the null). So comparator heterogeneity is *disfavoured as a complete explanation* but not excluded
as a contributing one.

**(e) Power.**
*Status: QUANTIFIED, and the dominant formal limitation.*
Null SD ≈ 0.035 in sAUC means only effects ≳ 0.06–0.07 were reliably detectable; the observed
point estimate is −0.013. With 298 cases and 73 informative cells, this design is sensitive only
to a moderately strong, concentrated conditional effect. A real effect of 0.02–0.04 sAUC — which
would still be scientifically interesting — is entirely compatible with these data. The exploratory
sequence level is even more power-limited: BH over 2.1 M candidates needs p ≈ 2.4e-8 for the first
discovery, and the minimum observed p was 3.5e-7, i.e. roughly an order of magnitude away.
This is not a close call that extra features would fix; it is a structural property of
single-sequence testing at this cohort size.

**(f) Age and HLA structure.**
*Status: PARTIALLY distinguished; important for interpreting the secondary positive.*
The one nominally positive secondary readout — marginal AUC 0.602 at α = 1e-3, outside all 100
unrestricted-null runs — disappears under covariate conditioning (C1-analog p 0.42, C2 p 0.42),
and the excess number of marginally selected clonotypes under real labels is largely reproduced
by *covariate-preserving* within-cell permutations. The coherent reading is that marginal
clonotype–label associations in this cohort are mostly carried by age, HLA and depth rather than
by disease status. Two cautions: (i) this is an unadjusted secondary observation at a
non-primary threshold; (ii) D06's I-1 is relevant in the opposite direction here — conditioning
used only coarse DR/DQ strata plus a spline in age, with no class I, DP, allele subtypes, or
CMV/EBV status, so "vanishes under conditioning" does not prove the marginal signal was
*entirely* HLA/age-driven, only that it is not separable from them with the available conditioning.
Conversely, because HLA risk is causally upstream of T1D, conditioning on HLA removes
disease-relevant mediated structure by construction; the conditional null is a statement about
*structure beyond HLA*, not about *no structure*.

### 1.4 The missing piece that would make the negative interpretable

The decisive gap is **assay sensitivity**: nothing in cycle 1 shows that this pipeline can detect
a repertoire-level TCRβ signal of *any* kind in *this* dataset at *this* depth. Published work
indicates that HLA genotype is strongly readable from bulk TCRβ repertoires (D01's TCR2HLA:
PMID 41544105), which supplies a known-strong, label-free positive control already available in
the ds8 metadata. Without it, "we found nothing" and "the instrument reads nothing" are
indistinguishable. This motivates H-A below and is, in my judgement, the highest-value next step
regardless of which substantive hypothesis is pursued.

---

## 2. Literature retrieval in this delegation

### 2.1 Europe PMC queries actually run (3, the stated ceiling)

Generic topic terms only. No gateway failures occurred, so the two-consecutive-502 stop rule
(protocol, "V3 investigation completion") was not triggered.

| # | Query (generic terms only) | Outcome |
|---|---|---|
| 1 | islet-reactive CD8 T cell frequencies pancreas blood healthy donors type 1 diabetes | SUCCESS (482 hits; top 5 returned) |
| 2 | T cell receptor beta-chains display abnormal shortening and repertoire sharing in type 1 diabetes | SUCCESS (186 hits; top 5 returned) |
| 3 | dynamics of individual T cell repertoires from cord blood to centenarians public clonotypes aging diversity | SUCCESS (3 hits; top 3 returned) |

Query 3 returned almost nothing on-topic (3 hits), which is itself informative: this phrasing is
too specific for the index. Its one useful return is cited below.

### 2.2 Europe PMC-retrieved references (new in D08; claims from returned abstracts only)

- **Landry LG, Wells KL, Anderson AM, et al. (2026).** "Quantitative V gene-targeted T cell receptor
  sequencing as a biomarker in type 1 diabetes." *JCI Insight.* PMID **41411061**,
  PMCID PMC12893103, DOI 10.1172/jci.insight.186004.
  Abstract reports public TCR clonotypes shared across NOD mice and human organ donors, a subset
  expressed exclusively by islet-antigen-reactive T cells in T1D; detection in peripheral blood
  required **V-gene-targeted** sequencing; in human islets, public clonotypes identical to
  preproinsulin-specific clones were found exclusively in T1D donors.
  *Contribution:* supports explanation (b) — disease-relevant public clonotypes exist but are
  reported at frequencies addressed by targeted enrichment, not bulk screening. Also supports the
  idea that V-gene context carries information, which D05 deliberately discarded.
  *Limitation:* largely NOD-mouse and organ-donor islet material; does not predict detectability
  in bulk peripheral TCRβ from a case/relative cohort.
- **Eugster A, Lorenc A, Kotrulev M, et al. (2024).** "Physiological and pathogenic T cell
  autoreactivity converge in type 1 diabetes." *Nat Commun.* PMID **39472557**, PMCID PMC11522472,
  DOI 10.1038/s41467-024-53255-9.
  Abstract reports GAD65-specific true naive cells present in both health and disease, with
  **similar effector/memory ratios in healthy donors and patients**, and differences appearing in
  TCR repertoire features such as **lower clonal sizes of healthy-donor-derived clonotypes in
  patients**.
  *Contribution:* this is the most directly relevant new reference. It predicts that
  **presence/absence of autoreactive-capable receptors is a poor discriminator**, while
  clone-size/expansion-level features are where differences appear. D05 tested presence only.
  *Limitation:* one autoantigen, antigen-specific sorting, small cohorts; does not establish that a
  bulk clone-size feature would be discriminative.
- **Tabatabaei FS, Bromley SK (2026).** "Evolving role of CD8+ tissue-resident memory T cells in
  autoimmune and immune mediated inflammatory diseases." *Front Immunol.* PMID **42769928**,
  PMCID PMC13591607, DOI 10.3389/fimmu.2026.1903750.
  Review: T_RM persist long-term in peripheral tissues and are not freely recirculating, whereas
  circulating memory cells recirculate through blood and lymphoid tissue.
  *Contribution:* motivates explanation (c), compartment mismatch, as a mechanism for dilution of
  autoimmune effector signal in blood. *Limitation:* review, not T1D-specific quantification; not
  testable in ds8.
- **Gaimann MU, Nguyen M, Desponds J, Mayer A (2020).** "Early life imprints the hierarchy of
  T cell clone sizes." *eLife.* PMID **33345776**, PMCID PMC7870140, DOI 10.7554/elife.61639.
  Abstract reports that perinatal clonal expansions leave a long-lasting imprint on the human
  T-cell clone-size hierarchy, only slowly reshaped during adult life.
  *Contribution:* supplies a mechanistic reason why the clone-size distribution — i.e. the
  clonality/diversity axis on which T1D repertoires already differ (more unique junctions, lower
  clonality; D02) — is **strongly age-structured by construction**. Any cycle-2 hypothesis built on
  abundance or clonality must treat age as a structural covariate, not a nuisance to be
  partly adjusted. *Limitation:* modelling plus healthy-cohort data; no disease comparison.
- Also returned, noted as context but not load-bearing: PMID 42487245 (hybrid insulin peptides as
  CD4 antigens; reports HIP-reactive T cells elevated in PBMC of newly diagnosed and at-risk
  subjects — relevant only as an existence argument for blood-detectable autoreactivity);
  PMID 42974164 and PMID 42382750 (reviews of T-cell mechanisms / single-cell repertoire methods
  in autoimmunity).

### 2.3 Offline references consulted in this delegation (distinct from Europe PMC)

- `/workspace/background/literature/fimmu-12-640725.txt` — Chronister et al. 2021, TCRMatch,
  DOI 10.3389/fimmu.2021.640725. Read Results on the IEDB benchmark: after removing identical
  CDR3s, k-mer/BLOSUM62 similarity (TCRMatch) was the best metric over recall 0.02–0.45
  (e.g. recall 0.213 / precision 0.532 at cutoff 0.94; random baseline precision 0.084), beating
  TCRdist, Levenshtein, alignment score and identity metrics in that range.
  *Contribution:* direct quantitative support for explanation (a), and the basis of H-B.
  *Limitation:* the paper itself frames output as *predicted*, not proven, specificity.
- `/workspace/background/literature/IMR-340-0.txt` — Vandoren et al. 2026. Read §3.1–3.4.
  Used for: exact-match sparsity and the power rationale for clustering (§3.2); convergence
  against a generation-probability background as a less biased antigen-driven signature
  (§3.3, citing Pogorelyy and Murugan work); and §3.4.1–3.4.3 on technical variability
  (TRBV12-3/12-4 and protocol effects dominating V/J usage), HLA as a central biological
  confounder (HLA-B27/TRBV9 arthritis example), CMV/EBV imprints, and large-scale sparse-testing
  false-discovery problems.
- `/workspace/background/literature/NeurIPS-2020-...DeepRC...txt` — Widrich et al. 2020.
  Read the MIL framing and Table 1. Used for the witness-rate argument in §1.2, including the
  burden test's specific weakness at low witness rate and with noisy/multiple motifs.

**Boundary statement.** None of the above establishes any association in ds8. The Eugster and
Landry findings make certain *cycle-2 representations* more promising a priori; they do not
predict a positive result, and a second negative cycle would remain a valid outcome.

---

## 3. Candidate hypotheses for cycle 2 (ranked)

Ranking criterion: scientific value × feasibility with the AVAILABLE fields × robustness to
confounding. Statistical unit is the **repertoire** throughout. Implementation and inference design
are left to Statistics; I specify only what defines each hypothesis and what would count as
evidence.

---

### H-A (rank 1) — Assay-sensitivity control: does this family of representations detect a known strong repertoire-level signal in *this* dataset?

**This is a calibration hypothesis, not a disease hypothesis, and it is what makes cycle 1
interpretable.**

- **Biological rationale.** TCR recognition is MHC-restricted, so HLA genotype shapes which
  receptors survive thymic selection and expand. This produces HLA-associated public TCRβ features
  that are, by published report, strongly readable from bulk repertoires (D01's TCR2HLA,
  PMID 41544105, reports balanced accuracy > 0.9 for all 11 tested DRB1 alleles). The offline
  review independently treats HLA as the dominant biological structure in repertoire comparisons
  (Vandoren et al. 2026, §3.4.2). If a strong HLA signal is *also* undetectable with the cycle-1
  pipeline at ds8's depth and sample size, the T1D null is largely uninformative about biology.
  If HLA *is* detected, the T1D null becomes a substantive negative statement about effect size.
- **Testable repertoire-level prediction.** Using the **same** representation and selection
  machinery as cycle 1 but with a non-T1D, metadata-derived target (e.g. carriage of a common
  well-populated allele, or DR4-DQ8 / DR3-DQ2 carriage), held-out discrimination should be clearly
  above its own permutation null. The T1D label is not used.
- **Supporting evidence.** Clear, stable out-of-fold discrimination of allele carriage, with
  stable selected feature sets, and preferably a monotone decline in detectability as the target
  allele's carrier frequency falls (an empirical sensitivity curve).
- **Weakening evidence.** HLA carriage is also undetectable → the cycle-1 negative is reclassified
  as uninformative/underpowered rather than as evidence against T1D-associated exact-clonotype
  burden, and the final report must say so.
- **Confounders.** Age and depth are correlated with the T1D label but not strongly with HLA
  carriage, so this control is comparatively clean. Watch: (i) allele carriage correlates with
  label, so the control must not be allowed to become a backdoor T1D analysis (it should be
  evaluated against the HLA target only, and its selected features should not be reused as T1D
  features without fresh selection); (ii) familial relatedness inflates apparent HLA
  predictability because relatives share haplotypes *and* clonotypes — the pseudo-family grouping
  from D02 §2.4 and the probable duplicate pair matter here more than they did in cycle 1;
  (iii) linkage disequilibrium means a "DQB1 signal" may really be a DRB1 signal.
- **Why rank 1.** Low cost (machinery exists), label-free with respect to T1D, and it changes the
  interpretation of the entire cycle-1 result either way. No other candidate has that property.

---

### H-B (rank 2) — Similarity-defined CDR3β families, not exact clonotypes, carry the T1D-associated repertoire signal

- **Biological rationale.** Receptors recognising a common pMHC usually share a motif rather than
  an identical junction; the offline TCRMatch benchmark quantifies that same-epitope partners are
  recoverable from *non-identical* CDR3β at precision well above random (recall 0.213 /
  precision 0.532 vs baseline 0.084 — Chronister et al. 2021). Convergent recombination plus
  HLA-restricted selection means an antigen-driven response appears in different individuals as a
  *family* of near-identical receptors, which exact matching shatters into unrelated features;
  clustering is the standard remedy and increases power (offline: Vandoren et al. 2026 §3.2–3.3).
  Published T1D work reports disease-associated TCR *subsequence motifs* rather than single
  clonotypes (D01's PMID 41686902).
- **Testable repertoire-level prediction.** Per-repertoire occupancy of similarity-defined CDR3β
  families (near-neighbour clusters or short-motif/length-anchored groups) discriminates T1D from
  negatives above its permutation null, and does so within age × HLA × depth strata. Crucially, the
  prediction is *gain over cycle 1*: the family-level effect should exceed the exact-match effect
  on the same cohort and folds.
- **Supporting evidence.** Conditional effect exceeding the detectability floor; stability of the
  selected families across folds and repeats (in explicit contrast to cycle 1's instability);
  coherent internal structure of the implicated families (shared motif, consistent length, and —
  where V calls are unambiguous — consistent V usage); survival of depth-subsampling and
  family-pruning.
- **Weakening evidence.** Null again, with an effect bound now below the cycle-1 bound; or an
  apparent effect that (i) disappears within HLA strata, (ii) tracks the total number of
  near-neighbour relations a repertoire has (a diversity/architecture property — see H-C and
  D06's I-2), or (iii) is not reproduced against a generation-probability- or
  incidence-matched background, which would indicate recombination bias rather than selection
  (offline: Vandoren et al. 2026 §3.3).
- **Confounders.** (1) **Architecture confounding is the critical one**: a repertoire with more
  unique junctions has more near-neighbours mechanically, and T1D repertoires *do* have more
  unique junctions and lower clonality (D02). A label-free, incidence/size-matched negative-control
  feature set is essential, exactly as the reviewer argued for cycle 1 (D06, I-2). (2) HLA, since
  similarity families are the natural unit of HLA-restricted public responses — HLA conditioning is
  non-optional, and D06's I-1 (coarse DR/DQ only) still applies. (3) Depth, which changes both
  cluster detection and cluster size. (4) Relatives, who can share whole families, not just single
  clonotypes, making undetected pedigree structure a *larger* threat than in cycle 1. (5)
  Multiplicity over a much larger, highly correlated feature space — correlated features reduce the
  effective number of tests but also make naive FDR control unreliable. (6) V/J ambiguity (~22 %)
  bars V-conditioned family definitions from being primary.
- **Why rank 2 and not rank 1.** Highest scientific value of the substantive hypotheses and it
  directly addresses the best-supported explanation of the cycle-1 null — but it is the most
  expensive, the most confounder-exposed, and its interpretation depends on H-A. Ideally H-A and
  H-B are decided together, with H-A first or concurrent.

---

### H-C (rank 3) — The T1D-associated repertoire difference resides in clone-size/architecture structure rather than in clonotype identity

- **Biological rationale.** Two converging lines. (i) In antigen-specific T1D work, autoreactive
  receptors are present in health and disease at similar presence-level ratios; the reported
  differences are in **clonal size** and phenotype (Europe PMC: Eugster et al. 2024,
  PMID 39472557). A presence-only representation is blind to this by construction. (ii) The
  clone-size hierarchy is itself a biologically structured, slowly-changing property imprinted in
  early life (Europe PMC: Gaimann et al. 2020, PMID 33345776), and ds8 already shows label-aligned
  architecture differences (T1D: more unique junctions, lower clonality; templates-per-row
  univariate AUC 0.359 — D02 §2.5). The scientific question is whether the architecture difference
  is explained by age/depth or carries additional label information, and whether it is global or
  concentrated in public/shared portions of the repertoire.
- **Testable repertoire-level prediction.** Architecture/abundance descriptors — clone-size
  distribution shape beyond a single clonality index, the share of total abundance in public vs
  private junctions, length and composition spectra — carry label information *after* adjustment
  for age, sex, depth and HLA. A sharper and more interesting form: the association is
  **concentrated in the shared/public fraction** rather than uniform across the repertoire, which
  would distinguish selection-driven expansion from a global diversity shift.
- **Supporting evidence.** A label association that survives continuous age and depth adjustment
  and depth-subsampling to a common sequencing depth; consistent direction across age bands
  (i.e. not an artefact of the T1D group being younger); differential behaviour between public and
  private fractions.
- **Weakening evidence.** The association is fully explained by age plus depth (the a priori most
  likely outcome, and it should be stated as such in advance); or it reverses/vanishes under
  depth-matching; or it is confined to the batch-proxy-flagged subset.
- **Confounders.** Severe and partly irreducible. **Age** is both a strong label correlate
  (AUC 0.762) and a direct determinant of clone-size structure (PMID 33345776), so age and the
  outcome are mechanistically entangled — this is close to a ceiling on interpretability.
  **Depth/sampling** drives every diversity statistic (offline: Vandoren et al. 2026 §3.4.1).
  **`templates` interpretation is unverified** by the data contract, so any abundance-weighted claim
  needs a presence-based or rank-based companion analysis. **Treatment/metabolic state**
  (insulin therapy, glycaemic control, time since onset) is entirely unavailable and could drive
  blood lymphocyte composition. **Prior inspection:** D02 §2.6 explicitly records that clonality,
  mean CDR3 length and the templates-per-row statistic have already been examined with labels, so
  these specific readouts can no longer be presented as untouched confirmatory tests; any cycle-2
  use must be declared exploratory or restricted to genuinely new descriptors.
- **Why rank 3.** Cheap, directly motivated by new literature, and it tests a representation
  orthogonal to cycle 1 — but it is the least robust to the dataset's dominant confounders and
  partly pre-inspected. Its honest ceiling is "age/depth-adjusted description", not mechanism.

---

### H-D (rank 4) — Public-clonotype sharing structure reflects genetic/familial relatedness and HLA rather than disease state

- **Biological rationale.** Public clonotypes arise from convergent recombination and
  HLA-restricted thymic selection as much as from shared antigen (offline: Vandoren et al. 2026
  §3.3, citing the Quigley-type argument). ds8 contains an unusual natural experiment: 433 FDR and
  46 SDR, i.e. a graded relatedness structure, plus 11-locus HLA. The cycle-1 secondary pattern —
  real labels yielding an excess of marginally enriched clonotypes that is largely reproduced by
  covariate-preserving permutations — is precisely what this hypothesis predicts.
- **Testable repertoire-level prediction.** Pairwise public-clonotype sharing (beyond the rare-sharing
  diagnostic already built label-free in D02 §2.4) is graded by HLA allele sharing and by inferred
  relatedness, and **study group adds little once those are accounted for**. Equivalently, apparent
  "disease-associated" sharing is explained by genetic sharing. Note that study group may enter only
  descriptively, never as a feature (protocol §3).
- **Supporting evidence.** A monotone sharing gradient with HLA-allele-sharing count and with
  pseudo-relatedness tiers; near-zero incremental association of label given those; reproduction of
  the cycle-1 selection-count excess.
- **Weakening evidence.** Case–case sharing exceeding relatedness/HLA-matched expectation — which
  would be a positive finding supporting disease-associated convergence and would re-open H-B.
- **Confounders.** Pair-level statistics are not independent observations (each repertoire appears
  in many pairs), so inference needs care; family identifiers are unavailable so relatedness is
  inferred, not known; the probable same-donor duplicate and the contamination-like pairs (D02 §2.4)
  must be handled explicitly since they are extreme outliers in exactly this statistic; LD means
  HLA-sharing counts are not independent across loci; depth affects every sharing count.
- **Why rank 4.** Scientifically clarifying and it uses ds8's distinctive relatedness structure —
  but it mainly explains a *secondary* cycle-1 observation, its statistical unit (pairs) sits
  awkwardly with the repertoire-level framing, and a negative T1D answer is already the working
  assumption. Best value as a compact diagnostic alongside H-A/H-B rather than as a primary cycle.

---

### Recommended cycle-2 shape (my judgement; the Coordinator decides)

Pair **H-A** (sensitivity calibration, label-free w.r.t. T1D, cheap) with **one** substantive
hypothesis, preferring **H-B** if compute permits, because it addresses the best-supported
explanation of the cycle-1 null and requires a genuinely new pre-specified design with its own
permutation null and its own incidence/size-matched negative control. H-C is a reasonable
lower-cost substitute if H-B proves infeasible, provided its age/depth ceiling and the
prior-inspection record are stated up front. H-D is best folded in as a diagnostic.

Pre-specification discipline from cycle 1 should carry over: fixed representation, fixed selection
rule, fixed decision criteria and a declared detectability floor *before* any real-label readout,
plus an explicit label-free architecture/incidence-matched control feature set (the gap D06
flagged as I-2).

---

## 4. Limits — what these data cannot establish, regardless of result

1. **Antigen specificity.** ds8 has β chains only, no α pairing, no pMHC or tetramer data, no
   antigen annotations and no nucleotide sequences. CDR3β similarity can at best *predict* shared
   specificity — the TCRMatch benchmark itself reports precision ≈ 0.53 at recall ≈ 0.21 on
   curated IEDB data and frames its output as predicted specificity (offline: Chronister et al.
   2021). Database annotation of any candidate sequence would be a hypothesis, never evidence of
   islet reactivity.
2. **Mechanism and causality.** Samples are cross-sectional and (for cases) post-onset, with no
   disease duration, autoantibody status or treatment data. Cause, consequence of established
   disease, and consequence of therapy or metabolic state are not separable.
3. **HLA-independent disease signal.** Only coarse DR/DQ strata plus a limited allele block were
   conditioned on; class I, DP, finer subtypes and phase are not fully controlled, and HLA is
   unphased. HLA is also a *mediator* of T1D, so "beyond HLA" and "HLA-independent" are different
   claims and neither is cleanly estimable here (D06, I-1).
4. **Infection history.** No CMV/EBV serology. Chronic-infection imprints are among the strongest
   known sources of public TCRβ structure (offline: Vandoren et al. 2026 §3.4.2) and are
   unmeasured.
5. **Compartment.** Bulk blood only: no subset, no tissue, no pancreas-draining lymph node.
   Tissue-restricted effector populations are not expected to be faithfully represented
   (Europe PMC: PMID 42769928).
6. **Family structure and independence.** No family IDs. Detected clusters cover only part of the
   true pedigree structure, so permutation p-values and CV independence remain approximate, and
   FDR are not guaranteed disease-free (no autoantibody data) — label noise in the negative class
   biases effects toward zero.
7. **Abundance.** `templates` is not a verified abundance measure per the data contract; any
   quantitative clone-size claim requires a presence/rank-based companion analysis.
8. **No independent validation.** All analyses use the single discovery dataset. Repeated cycles
   are exploratory. Published T1D repertoire work may overlap this cohort's design (D01,
   PMID 41686902), so neither a positive nor a negative result here is independent of that
   literature.
9. **Scope of the cycle-1 negative.** It applies to exact public TCRβ clonotype burden at this
   depth, cohort size and conditioning — not to TCR-level T1D signal in general.

---

## 5. Claim-type ledger

- **Literature-supported (external, not about ds8):** exact matching misses a substantial share of
  same-epitope receptors (offline Chronister 2021); clustering/convergence exist to recover power
  lost by exact matching, and HLA/infection/technical factors dominate repertoire comparisons
  (offline Vandoren 2026); burden tests degrade at low witness rate (offline Widrich 2020);
  islet-reactive public clonotypes in blood are addressed with targeted sequencing
  (PMID 41411061); autoreactive receptors are present in health, with differences in clonal size
  (PMID 39472557); clone-size hierarchy is age-imprinted (PMID 33345776); tissue-resident memory
  is not freely recirculating (PMID 42769928).
- **Observations from ds8 computations (D02/D05, not mine):** covariate-only CV AUC 0.834,
  age alone 0.762; T1D younger, more unique junctions, lower clonality; FDR intermediate on every
  HLA risk marker; 84 % of unique junctions private; exact public-clonotype burden null marginally
  and conditionally, with all pre-specified sensitivity variants null; 0 clonotypes at q < 0.05;
  α = 1e-3 marginal AUC 0.602 vanishing under conditioning.
- **My hypotheses (unproven):** H-A, H-B, H-C, H-D and the explanation ranking in §1.3.
- **Unresolved uncertainties:** whether the pipeline has any sensitivity at this scale (H-A);
  whether representation mismatch or clone-size blindness is the larger contributor to the null;
  the true magnitude of residual within-cell confounding (D06, I-1); the extent of undetected
  pedigree structure; whether D07 will qualify any D05 number used above.
