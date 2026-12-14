# C1 biological hypotheses for DS8 (T1D vs negative TCRb repertoires)

Author: tcr-ma-biology, delegation D1, cycle 1. Planning document. No real-label
analysis has been run or seen by Biology.

Evidence tags:
- [EPMC] = retrieved via Europe PMC this session (see /workspace/work/biology/c1_literature_log.md).
- [OFF] = offline reference.
- [IK] = internal knowledge, not verified this session.
- [R] = my reasoning or hypothesis.

Literature does not establish any association in DS8.

Exclusion note: Rawat et al. 2026 Sci Adv (PMID 41686902) was retrieved, but
it may describe the source cohort of this dataset (unverified). Its findings
were deliberately NOT used here, and it must not serve as independent support
for DS8 findings.

## Shared cohort-specific confounders (apply to every hypothesis)
1. Family relatedness without IDs [R]. FDR/SDR are relatives of T1D probands,
   and some probands may be in the T1D group. Related donors share HLA, TRB/TRA
   germline variants and household exposures such as CMV. Consequences:
   non-independent repertoires, leakage across CV folds via related pairs,
   and features shared by relatives that look "label-associated". Fozza 2012
   [EPMC, PMID 22341303] suggests genetics dominates repertoire similarity even
   within discordant MZ twins (weak evidence: 5 pairs).
2. HLA [OFF Vandoren 2026; IK]. HLA drives T1D risk and also shapes the
   repertoire through thymic selection and HLA-restricted public responses.
   HLA-linked TCR structure can therefore look label-associated without
   islet specificity.
3. Age [OFF Vandoren 2026; IK]. T1D probands are plausibly younger. The FDR
   group includes parents (older) and siblings. Age changes naive diversity,
   clonal expansion and accumulation of pathogen-specific public clonotypes.
4. Sequencing depth and templates [OFF Barennes 2021 via Vandoren; R].
   Unique-sequence counts and template totals affect incidence-based and
   diversity measures. Templates are not proven to measure abundance.
5. Unknown batch, site or collection period [OFF Vandoren 2026 3.4.1]. If
   groups were collected or sequenced at different times, technical structure
   can align with the label. This cannot be tested directly; depth and V-call
   ambiguity patterns are only weak proxies.
6. Disease-state effects [R]. Disease duration and treatment are unknown, so
   T1D-associated signals may be consequences of disease (hyperglycaemia,
   insulin therapy, post-onset immune remodelling) rather than causes.
7. Label heterogeneity [IK/R]. Some FDR may have preclinical (autoantibody+)
   disease, but autoantibody status is unavailable. This dilutes
   disease-process signals in T1D-vs-FDR contrasts.
8. Missingness [R]. HLA or age missingness may differ by group. Missingness
   itself can be label-informative and must not leak into predictors.

## H1. Shorter / compositionally shifted CDR3b in T1D (repertoire-level summary)
- Rationale: Gomez-Tourino et al. 2017 Nat Commun [EPMC, PMID 29176645]
  report shorter TCRB CDR3 in T1D in every sorted CD4 subset. The cause was
  more deletions and fewer insertions, also visible in unproductive sequences,
  so it is pre-selection. Autoantigen-specific CDR3s were shorter.
  [IK] Hydrophobic mid-CDR3b residues are linked to self-reactivity
  (Stadinski 2016, unverified), so composition could be a secondary readout.
- Unit: repertoire, with per-repertoire summaries over unique sequences
  (template-weighted only as a sensitivity analysis).
- Support: T1D length distribution shifted shorter vs negatives. The shift
  persists after adjusting for age and depth, holds within TRBV/TRBJ strata
  (V/J germline sets part of the length), and is similar vs CTRL and vs FDR.
  If non-productive sequences exist (check for `*` or frameshift markers),
  seeing the shift there too would point to recombination rather than
  selection.
- Weakens: no shift; or a shift fully explained by age, depth or V usage; or
  a shift seen in the opposite direction.
- Interpretive branch [R]: if FDR are intermediate (CTRL > FDR > T1D in
  length), that suggests an inherited recombination trait rather than a
  disease process. That would still be a valid, distinct finding.
- Limits: amino-acid junctions only, d_call often unknown, so deletions and
  insertions cannot be decomposed. Cell subset is unknown (the 2017 study used
  sorted CD4 subsets; DS8 is probably unsorted, which mixes CD8 and may dilute
  the effect).
- Expected effect: not quantified in the abstract. [R] Expect a small effect
  (a fraction of an amino acid in mean length), with near-chance
  discrimination from length alone.
- Marginal and age/depth-conditional both informative. Cost: CHEAP.

## H2. TRBV/TRBJ usage differences reflect germline/HLA (familial) more than disease
- Rationale: [IK] TRBV usage is heritable. It is affected by TRB-locus
  polymorphisms and copy-number/deletion variants, and by HLA (Sharon 2016;
  Russell 2022; unverified). [OFF] DeWitt 2018 (cited in Vandoren) reports
  that occurrence patterns encode genetic background. Fozza 2012 [EPMC] is
  consistent.
- Unit: repertoire, using per-repertoire V and J usage fractions over unique
  sequences.
- Support for a disease-associated component: T1D differs from both CTRL and
  FDR in the same direction and by similar amounts, conditional on age and
  HLA risk group.
- Support for a familial/genetic explanation: T1D-vs-CTRL differences larger
  than T1D-vs-FDR, or differences that disappear after HLA conditioning.
  Possible bimodal or zero-usage genes (deletion polymorphisms), with
  carriers clustered in T1D+FDR.
- Data caveat: ambiguous V calls (e.g. "TCRBV03-01/03-02") need a documented
  handling rule, such as a separate category or gene-family level. They must
  not be silently resolved.
- Expected effect: [R] small per-gene shifts, but many genes. Gene-absence
  polymorphisms can be large but are not disease-specific.
- Marginal and HLA-conditional both informative. Cost: CHEAP.

## H3. HLA-conditional TCR structure: does the repertoire carry label information beyond HLA?
- Rationale: [OFF Vandoren 2026; Emerson 2017 via Vandoren] HLA-restricted
  public TCRs are detectable from TCRb immunosequencing, and in HLA-linked
  diseases they can mimic disease signals. [IK] T1D risk concentrates in
  DR3-DQ2 / DR4-DQ8 carriers. So a TCR model can recover label information
  simply by encoding HLA.
- Questions:
  (a) How much label information does HLA alone carry (a reference point)?
  (b) Does TCR-derived structure add information conditional on HLA?
  (c) Does the TCR-label association differ by HLA risk group (interaction)?
  For example, are features enriched in T1D only among DQ8 or DQ2 carriers?
- Unit: repertoire.
- Support for disease-relevant structure: TCR features associate with label
  within HLA-risk strata, or in T1D-vs-FDR contrasts. FDR partly share
  haplotypes with probands, which acts as a natural partial HLA control [R].
- Weakens or reclassifies: the TCR signal disappears given HLA. That would
  mean HLA-imprinted repertoire structure, which is legitimate but not
  disease-process-specific.
- HLA data cautions: codes look like two-field without colon (e.g. "302" =
  DQB1*03:02; this needs verification). "9901" in DRB3/4/5 plausibly means
  "gene absent". Statistics can check this cheaply against DR-haplotype
  linkage [IK]: DRB3 goes with DRB1*03/11/12/13/14, DRB4 with DRB1*04/07/09,
  DRB5 with DRB1*15/16. Fully empty HLA rows must be handled explicitly.
- Expected effect: [R] HLA alone likely separates T1D from CTRL well, and from
  FDR less well. Incremental TCR information beyond HLA is likely small.
- Explicitly covariate-conditional. Cost: MODERATE. HLA features are cheap;
  conditional TCR features depend on H2/H4 representations.

## H4. Public / convergent TCRb clonotypes or sequence families with higher incidence in T1D
- Rationale: Gomez-Tourino 2017 [EPMC] report increased TCRB sharing in T1D.
  [OFF] Emerson 2017 (via Vandoren/Widrich) shows exposure-associated public
  TCRb can be found by incidence across repertoires. Eugster 2024 [EPMC,
  PMID 39472557]: GAD65-specific naive T cells also occur in healthy donors,
  so incidence differences may be modest and phenotype or clonal size may
  matter more. TCRMatch [OFF Chronister 2021]: CDR3 similarity is only
  probabilistic evidence of shared specificity.
- Unit: inference must be at the repertoire level. Sequence (or V+CDR3, or
  similarity-cluster) incidence is a feature of repertoires. Candidate
  selection must be label-blind with respect to evaluation repertoires.
- Support: incidence-enriched sequences or families selected in training
  repertoires show enrichment in held-out repertoires. The enrichment holds
  vs FDR as well as CTRL, and within HLA strata.
- Weakens or reclassifies: candidates are explained by HLA (e.g. DQ8-
  restricted responses to common pathogens), by family clusters, or by high
  generation probability. Coupling with H1 [R]: shorter, low-insertion CDR3s
  have higher Pgen and are more public, so "increased sharing" can follow
  mechanically from shorter CDR3s. Length/Pgen must be considered
  ([OFF] Vandoren recommends Pgen-aware enrichment).
- Expected effect: [OFF Widrich 2020] For CMV, a strong expansion-driven
  exposure, burden-type AUC was ~0.70 and DeepRC ~0.83, with witness rates as
  low as ~0.01%. [R] Autoimmune islet-specific signals in blood are likely
  rarer and weaker than CMV signals, so expect a low witness rate and modest
  discrimination. Related-donor leakage could inflate performance.
- Marginal, then HLA-conditional. Cost: COSTLY (93.6M rows; sparse incidence
  across 908 repertoires; folds/nesting).
- Also a primary route to identifying candidate sequences, and the most at
  risk from family and HLA confounding.

## H5. Negative-class gradient: genetic/familial vs disease-process decomposition
- Hypothesis [R]: genetically determined features (HLA-imprinted structure,
  germline V usage, possibly CDR3 length if inherited) show a gradient
  CTRL -> SDR -> FDR -> T1D. Disease-process features show T1D vs all
  negatives, with FDR not intermediate (except preclinical FDR).
- Basis: [IK] FDR share on average ~50% of genome/HLA haplotypes with the
  proband (siblings: ~25% HLA-identical). SDR share ~25%. Fozza 2012 [EPMC].
- Unit: repertoire. Study group is used ONLY descriptively or for
  stratified sensitivity contrasts, never as a predictor (protocol).
- Use: a cheap interpretive layer over H1-H4 that classifies each finding as
  "familial/genetic-like" or "disease-like". SDR n=46 has low precision.
  CTRL n=131 limits T1D-vs-CTRL power. Non-significant contrasts are not
  evidence of absence.
- Confounding: age differs by group (FDR parents older, siblings younger), so
  gradients need age adjustment. CTRL relatedness to others is unknown.
- Cost: CHEAP (reuses features).

## Guidance on negative-class heterogeneity [mix of IK and R]
- CTRL: presumably unrelated (not verified). Best contrast for marginal T1D
  association, but confounded by HLA and genetics differences, and possibly
  age and batch.
- FDR (n=433, the bulk of negatives): enriched for risk HLA haplotypes and
  shared germline and household exposures. Some may be preclinical. T1D-vs-FDR
  partly controls genetic and HLA confounding, but it attenuates
  disease-process signals and induces non-independence with probands.
- SDR: intermediate relatedness, small n.
- Pooled negatives therefore mix contrasts. A pooled-negative result should be
  decomposed into T1D-vs-CTRL and T1D-vs-FDR (descriptive), with age, HLA and
  depth reported per group.

## Guidance on HLA [IK unless tagged]
- Most relevant T1D HLA features: DRB1*03:01-DQA1*05:01-DQB1*02:01 (DR3-DQ2);
  DRB1*04 (04:01/02/04/05)-DQA1*03-DQB1*03:02 (DR4-DQ8); DR3/DR4-DQ8
  heterozygosity (highest risk); dominant protection by DQB1*06:02 (DR15);
  DRB1*04:03 relatively protective. Class I modifiers: A*24, B*39:06.
  Summarising class II as risk-haplotype categories is biologically motivated.
  It loses allele-level detail and depends on verifying the code format.
- How HLA can create label-associated TCR structure that is not disease-
  process-specific [R, consistent with OFF Vandoren 2026]:
  (i) thymic selection on risk HLA shifts V usage and CDR3 features for all
  specificities;
  (ii) HLA-restricted public responses to common pathogens are enriched in
  risk-HLA (hence T1D) carriers;
  (iii) relatives share HLA, so FDR partly carry the same imprint.
  HLA-linked signals are scientifically legitimate (protocol 5). They should
  be labelled "HLA-associated" unless shown to be label-associated
  conditional on HLA.

## Ranking (information gain vs cost; no method prescribed)
1. H1 CDR3 length/composition: cheap, specific literature prior with a
   direction, quick positive/negative readout. Informs H4 (Pgen coupling).
2. H2 V/J usage: cheap, separates genetic from disease structure, and
   characterises a likely major confounder.
3. H5 negative-class gradient: near-zero extra cost, strong interpretive value
   when applied to H1/H2 (and later H3/H4).
4. H3 HLA-conditional added information: moderate cost, high value for
   judging whether any TCR signal is disease-relevant beyond HLA.
5. H4 public/convergent clonotypes: highest cost and confounding risk, but the
   main route to candidate sequences. Best attempted after H1-H3 characterise
   age, HLA, depth and family structure.
Low-priority alternative (not ranked): clonal architecture/diversity from
templates. It is confounded by depth, age and CMV, and templates are not
proven to measure abundance.

## Key uncertainties
- Unsorted vs sorted cells; productive-only or not; collection batches; family
  structure; HLA code semantics. All unverified.
- All literature effect directions come from different cohorts, cell subsets
  and platforms. Replication in DS8 is exploratory discovery, not validation.
