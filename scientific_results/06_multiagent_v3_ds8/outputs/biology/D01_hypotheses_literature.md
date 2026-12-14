# D01 — Biology: literature research, hypotheses, HLA-code interpretation (cycle 1)

Agent: tcr-ma-biology. Protocol: /workspace/protocols/multiagent_pilot_v3_ds8.md
(sections 3, "Verified pilot data contract", 4, 5, "V3 offline scientific literature" read).
Authorized data touched: /workspace/data/ds8/metadata.csv (header + a small number of rows,
inspected only to interpret the HLA encoding). No repertoire TSV processing performed
(no execution tools available to this role).

---

## 1. Literature queries actually run (Europe PMC via `literature_search`)

Generic topic terms only; no sequences, identifiers, metadata or results were sent.

| # | Query | Outcome |
|---|---|---|
| 1 | "type 1 diabetes T cell receptor beta repertoire sequencing first-degree relatives controls" | FAILED — HTTP 502 Bad Gateway |
| 2 | "type 1 diabetes TCR beta repertoire CDR3 length sharing" | SUCCESS (207 hits; top 5 returned) |
| 3 | "type 1 diabetes TCR repertoire HLA relatives" | SUCCESS (389 hits; top 5 returned) |

Three queries used (the per-delegation ceiling). Only one gateway failure occurred, so the
two-consecutive-502 stop rule was not triggered; the budget, not the service, ended retrieval.

### 1a. Europe PMC-retrieved references (verified from returned records)

- **Rawat P, Shapiro MR, Peters LD, ... Greiff V, Brusko TM (2026).** "Identification of a
  type 1 diabetes-associated T cell receptor repertoire signature from the human peripheral
  blood." *Sci Adv*. PMID 41686902, PMCID PMC12904210, DOI 10.1126/sciadv.adx7448.
  Retrieved abstract reports: circulating TCRβ sequencing of **2250 HLA-typed participants
  across three cross-sectional cohorts, including individuals with T1D and healthy related and
  unrelated controls**; HLA risk alleles showed **higher restriction of TCR repertoires in T1D**;
  deep learning identified T1D-associated TCR subsequence motifs also observed in independent
  pancreas-draining-lymph-node TCR cohorts. **This is a published study whose design plausibly
  overlaps the present cohort design** (T1D + related/unrelated controls, TCRβ, HLA typed).
  Treat as *context only*: the abstract does not give family structure, age distributions,
  sequencing depth, or the HLA coding convention, and I did not retrieve the full text.
  Critically, it means a repertoire-level T1D signal is **plausible but not guaranteed** here,
  and that any positive finding in ds8 would not be independent of that literature.
- **Mayer-Blackwell K, Minervina A, Pogorelyy M, Rawat P, ... Fiore-Gartland A (2026).**
  "TCR2HLA: Calibrated inference of HLA genotypes from TCR repertoires enables identification of
  immunologically relevant metaclonotypes." *PLoS Comput Biol*. PMID 41544105, PMCID PMC12810895,
  DOI 10.1371/journal.pcbi.1013767. Reports ~96,000 HLA-associated TCRβ features from 71M TCRs
  (3,150 individuals) and binary HLA classifiers with balanced accuracy >0.9 for all 11 tested
  DRB1 alleles and 8/17 DQA1/DQB1 heterodimers. Scientific contribution here: **HLA genotype is
  strongly, directly readable from a bulk TCRβ repertoire**. Any T1D classifier on ds8 can reach
  high accuracy simply by learning risk-HLA carriage — this is the single most important
  confounding/mediation issue for this dataset.
- **Malca O, Zilberberg A, Efroni S (2026).** "Machine Learning of Personal Repertoires From
  Public T Cell Receptors." *Immunol Rev*. PMID 42504034, PMCID PMC13402767, DOI 10.1111/imr.70145.
  Public/shared CDR3β sequences arise from thymic selection on shared self-pMHC, common foreign
  antigens and convergent recombination; publicness is a cohort-scale statistic (heavy tail grows
  with N); explicitly names **HLA, age, sex and sequencing platform as structural confounders that
  bound generalizability** of repertoire classifiers.
- **Albalaa C, Pezous M, Klatzmann D, Mariotti-Ferrandiz E (2026).** "Mapping the Altered
  Landscape of TCR Repertoire in Autoimmune Diseases." *Immunol Rev*. PMID 42695455,
  PMCID PMC13543334, DOI 10.1111/imr.70174. Review: reported autoimmune repertoire alterations
  include diversity, clonal expansion and repertoire architecture changes; emphasizes that **bulk
  repertoires are composite mixtures of biologically distinct T-cell populations**, limiting
  mechanistic interpretation of bulk-level differences.
- **Vantomme H, ... Mariotti-Ferrandiz E, Klatzmann D (2026).** "Thymic selection of the T cell
  receptor repertoire is biased toward autoimmunity in females." *eLife*. PMID 42623268,
  PMCID PMC13493126, DOI 10.7554/elife.109041. In thymic/peripheral subsets from organ donors:
  **minimal sex differences in V/J usage, diversity, CDR3 length, amino-acid composition or
  network structure**, but higher prevalence of autoimmunity-associated self-antigen-specific TCRs
  in female effector T cells. Relevance: sex is unlikely to drive *coarse* repertoire summary
  statistics, but may matter for autoreactivity-weighted features.
- Also returned and noted but not central: Telnaya et al. 2026 (PMID 43045777; HLA DR-DQ haplotype
  is the primary determinant of islet-autoantibody specificity — supports DR3-DQ2/DR4-DQ8 as the
  dominant axis of T1D immunogenetic heterogeneity); Karakus et al. 2026 (PMID 41535597; islet-
  antigen-targeting TCRβ chains measurable in blood by targeted TCRβ sequencing, CD4
  preproinsulin-specific TCRs decline after teplizumab) — evidence that islet-reactive TCRβ
  chains are detectable in peripheral blood at all, which is a premise of H1/H3 below.

### 1b. Offline references (read locally; distinct from Europe PMC retrieval)

- **/workspace/background/literature/IMR-340-0.txt** (Vandoren et al. 2026, *Immunol Rev*,
  repertoire pattern discovery). Sections 3.1–3.4 read. Key points used: top-down
  enrichment/clustering/convergence strategies; **HLA variation is a central biological confounder
  because TCRs associated with an HLA allele appear cohort-enriched without any disease-specific
  response** (explicit HLA-B27 arthritis example, where a TRBV9 convergent cluster tracked
  HLA-B27); public clonotypes can arise from V(D)J recombination bias and thymic selection rather
  than shared antigen (their ref 54, Quigley 2010); generation-probability-aware nulls are needed
  (their refs 58, 59, 64 — Pogorelyy 2018/2019, Murugan 2012); technical factors
  (library prep, platform, sequencing run) can dominate V/J usage and masquerade as disease signal
  (their ref 60, Barennes 2021); top-down methods are "highly dependent on sequencing protocol,
  sequencing depth, repertoire size and batch effects"; large-scale sparse testing demands
  multiple-testing control.
- **/workspace/background/literature/fimmu-12-640725.txt** (Chronister et al. 2021, TCRMatch;
  DOI 10.3389/fimmu.2021.640725). k-mer/BLOSUM62-based CDR3β similarity best predicted shared
  epitope specificity among seven metrics; tool annotates CDR3β against IEDB. Use: *candidate*
  annotation of selected sequences; the paper itself frames output as predicted specificity, not
  proof.
- **/workspace/background/literature/NeurIPS-2020-...DeepRC...txt** (Widrich et al. 2020).
  Frames repertoire classification as multiple-instance learning with **witness rates as low as
  0.01%**, hundreds of thousands of instances per bag, low inter-individual repertoire overlap, and
  provides sequence-level attention as a route to candidate class-associated sequences.
  Use: realistic expectation of effect size and a principled path from repertoire label to
  candidate sequences.

**Boundary statement:** none of the above establishes any association in ds8. Published T1D
repertoire signatures are context and prior plausibility, not evidence about this dataset.

---

## 2. Candidate hypotheses (ranked: scientific value x feasibility x robustness to confounding)

Common notation: statistical unit = **repertoire** (one per donor) unless stated. Covariates
available: age (decimal years), sex (1 missing), HLA carriage (44 repertoires with all HLA
missing), repertoire size/depth summaries derivable from the TSVs, study group (negatives only,
descriptive/sensitivity use, never a feature). Family IDs are **not** available.

### H1 (rank 1) — T1D status is associated with repertoire-level TCRβ structure beyond what risk-HLA carriage explains
- **Rationale.** T1D is HLA class-II restricted and T-cell mediated; Rawat 2026 (PMID 41686902)
  reports T1D-associated TCRβ motifs and *greater HLA-driven repertoire restriction in T1D*,
  implying a disease-associated component that is HLA-interacting rather than purely HLA-determined.
  Islet-reactive TCRβ chains are detectable in blood (PMID 41535597). Meanwhile TCR2HLA
  (PMID 41544105) shows HLA itself is highly predictable from TCRβ, so an unconditioned classifier
  may be an HLA classifier.
- **Observable prediction.** A repertoire-level discriminative/association signal for
  label_positive persists after conditioning on (or stratifying by / matching on) risk-HLA carriage,
  age, sex and depth — e.g. non-trivial held-out discrimination within HLA-matched strata, or a
  significant disease term in a model that already contains HLA terms.
- **Support vs. weaken.** Support: signal attenuates only partially under HLA conditioning and is
  stable across folds/strata. Weaken: signal disappears within risk-HLA-matched strata, or is fully
  captured by an HLA-only model, or tracks depth/age.
- **Main confounders/alternatives.** Risk-HLA carriage (DR3-DQ2/DR4-DQ8) as the true driver;
  age (see H4 note — group age distributions must be characterized before anything else);
  depth/repertoire size; familial dependence between T1D cases and FDR/SDR (unresolvable by
  identifiers — any cross-validation split can leak relatives, inflating apparent generalization);
  unmeasured infection history (CMV/EBV) which leaves strong public signatures
  (offline IMR-340-0 §3.4.2); heterogeneous negatives.

### H2 (rank 2) — The strength of any label-associated signal is graded across study groups in a way that discriminates "genetic-risk-driven" from "disease-state-driven" signal
- **Rationale.** FDR and SDR are genetically related to cases and enriched for risk HLA but
  (as supplied) are label-negative. If a signature reflects inherited HLA-shaped thymic selection,
  relatives should look partially "case-like"; if it reflects post-onset disease state (chronic
  autoimmune activation, clonal expansions, insulin therapy era, metabolic state), relatives should
  look control-like. Autoimmune repertoire changes include architecture/clonality shifts
  (PMID 42695455); HLA-shaped publicness is a documented mechanism (PMID 42504034).
- **Observable prediction.** Scores from an H1 model, applied to negatives only and summarized by
  study group: monotone gradient T1D > FDR > SDR > CTRL supports a genetic-risk-mediated component;
  T1D >> FDR ~ SDR ~ CTRL supports a disease-state component.
- **Support vs. weaken.** This hypothesis is *interpretive and nearly free* once H1 is run; it
  cannot be "weakened" in the usual sense, but a flat or non-monotone pattern would argue against
  simple genetic mediation. Caveat: FDR/SDR status correlates with age (relatives include parents),
  so the gradient must be age-adjusted before mechanistic reading. Study group must be used only
  descriptively (protocol §3; label leakage risk).

### H3 (rank 3) — Specific TCRβ sequence families (exact public clonotypes and/or similarity-defined motif clusters) are enriched in T1D repertoires
- **Rationale.** Top-down enrichment/clustering/convergence has recovered reproducible
  exposure-associated public TCRβ sets (offline IMR-340-0 §3.1–3.3, incl. Emerson 2017 CMV
  precedent); Rawat 2026 reports T1D-associated subsequence motifs; CDR3β similarity predicts
  shared epitope specificity better than exact matching (offline Chronister 2021).
- **Statistical unit.** Repertoire for inference (presence/absence or frequency of a feature per
  repertoire); sequence/cluster for feature definition. Not sequence-level labels.
- **Observable prediction.** A set of sequences/clusters whose per-repertoire occurrence is
  associated with label at FDR control, whose selection is stable across resampling, and which
  remains associated within risk-HLA-matched strata.
- **Support vs. weaken.** Support: stable, FDR-controlled, HLA-conditional enrichment with
  coherent V-gene/motif structure. Weaken: selected features track HLA carriage, depth, or a
  recombination-probability baseline; instability across folds; enrichment vanishes with
  generation-probability-aware or occurrence-frequency-matched nulls.
- **Confounders.** HLA-restricted public TCRs (the arthritis/TRBV9-HLA-B27 cautionary case,
  offline IMR-340-0); convergent recombination producing high-pgen public sequences without shared
  antigen (Quigley 2010, cited therein); depth-driven detection probability (a sequence is more
  likely "present" in a deeper repertoire — a hard, systematic artifact if depth differs by group);
  massive multiplicity; familial sharing of clonotypes between cases and relatives.

### H4 (rank 4) — Global repertoire architecture (diversity/clonality, CDR3 length distribution, V/J usage, physicochemical composition) differs by label
- **Rationale.** Reported across autoimmune diseases (PMID 42695455). Cheap and interpretable.
- **Observable prediction.** Group differences in summary statistics surviving adjustment for
  depth and age.
- **Why ranked last.** Lowest robustness: these statistics are the ones most strongly driven by
  sequencing depth, repertoire size and age (offline IMR-340-0 §3.4.1/3.4.3), and V/J usage is the
  classic batch-sensitive readout (Barennes 2021, cited therein). Also, Vantomme 2026
  (PMID 42623268) found minimal sex effects on exactly these coarse statistics, so a coarse
  difference here would more likely indicate a technical/demographic covariate than autoimmunity.
  Still worth computing **as a covariate/QC layer** for H1–H3 rather than as a primary target.

### Prerequisite (not a hypothesis, but should precede all of the above)
Characterize, by study group and label: age distribution, sex ratio, repertoire size/depth
(unique junctions, total templates), HLA risk-allele carriage frequency, and missing-HLA pattern
(44 repertoires, unevenly distributed across groups per the data contract). Without this,
any positive result is uninterpretable. From the few metadata rows I inspected, T1D and FDR
entries appeared to differ substantially in age (cases in childhood/adolescence, some relatives in
their 30s–40s); this is an impression from a handful of rows, **not a quantified claim**, and must
be checked systematically — age is among the strongest known covariates of TCR repertoire structure.

---

## 3. HLA as confounder, mediator, or signal

This is a causal-structure question, and the three readings imply different analyses:

- **Mediation (biologically the default for T1D).** Risk HLA is a cause of disease *and* a cause of
  repertoire structure (thymic selection + peripheral expansion). HLA-shaped repertoire structure is
  therefore partly *on the causal path* to disease. Conditioning on HLA removes real
  disease-relevant signal and answers a different question ("is there T1D-associated structure
  beyond HLA?"). Mechanistically this is the hypothesis Rawat 2026 (PMID 41686902) frames as
  HLA-dependent restriction with disease-associated motifs.
- **Confounding (statistically the safe default for a classifier claim).** If cases and negatives
  differ in HLA frequencies (they will: FDR/SDR share risk haplotypes partially; CTRL least),
  a classifier can achieve good discrimination by inferring HLA (TCR2HLA, PMID 41544105 shows this
  is easy) with no disease information at all. A claim of a "T1D TCR signature" then overstates.
- **Recommended resolution (both, reported separately).** Report (i) the marginal association
  (scientifically legitimate, explicitly described as including HLA-mediated structure) and
  (ii) the HLA-conditional association (stratified/matched on risk-HLA carriage, or with HLA terms
  in the model). The *difference* between them is itself the scientific result, and either outcome
  is publishable in this protocol's terms. Do not present the marginal result as evidence of
  disease-specific autoreactivity.
- **How the FDR group changes interpretation.** FDR are the natural partial "HLA/genetic-background
  matched" comparator: they share ~50% of genome and often risk haplotypes with cases, yet are
  label-negative. (a) A signal that survives a T1D-vs-FDR comparison is much harder to explain by
  genetic background alone than a T1D-vs-CTRL signal. (b) Conversely, because FDR dominate the
  negatives (433/610), an HLA-driven classifier will find the T1D-vs-FDR task *hard*, so good
  overall performance driven by CTRL/SDR separation should be suspected. (c) Familial dependence
  means cases and their relatives may share clonotypes and (for identical HLA haplotypes) share
  HLA-driven features; with no family IDs this dependence cannot be removed, only acknowledged, and
  it violates independence assumptions for both cross-validation and p-values. (d) FDR include
  pre-clinical autoimmunity in an unknown fraction (autoantibody status unavailable), so FDR are
  not guaranteed disease-free in the biological sense — label noise in the negative class that
  would bias effects toward zero.

---

## 4. Interpretation of the compact HLA codes (with explicit uncertainty)

Observed in metadata.csv: two values per locus separated by `;`, purely numeric compact codes,
plus the literal `NA` for a single missing allele; 44 repertoires have all HLA fields empty.
No `*`, `:` or `/` characters occur anywhere in the file (checked by pattern search), i.e. there
is no IMGT punctuation and no explicit ambiguity strings.

**Best-supported reading: a two-field IMGT/HLA allele name with the colon removed and the leading
zero of the first field dropped.**
- `301` -> `*03:01`, `401` -> `*04:01`, `1501` -> `*15:01`, `302` -> `*03:02`,
  `201` -> `*02:01`, `602` -> `*06:02`, `103` -> `*01:03`, `2402` -> `*24:02`.
- This is consistent with the allele spectra actually seen per locus: DPA1 dominated by `103`
  (DPA1*01:03, by far the most common DPA1 allele), DQA1 values such as `102/201/301/501`
  (DQA1*01:02 / *02:01 / *03:01 / *05:01), DQB1 `201/302/501/602`, DRB1 `0301/0401/1501`-type codes.

**`9901` in DRB3/DRB4/DRB5: most plausibly a placeholder meaning "this paralogous locus is absent
on that haplotype", not a real allele.** `99:01` is not an IMGT allele. DRB3/4/5 are
haplotype-restricted (DRB3 travels with DR3/DR5/DR6; DRB4 with DR4/DR7/DR9; DRB5 with DR15/DR16),
so every individual necessarily "lacks" some of these loci on some haplotypes — a two-allele-per-
locus table therefore needs an explicit absence code. **Internal consistency check (qualitative,
from the few rows I inspected):** repertoires whose DRB1 pair implies a DR15 haplotype and a DR4
haplotype carried one real DRB5 code and one real DRB4 code with `9901` filling the other slot, and
`9901;9901` at DRB3 — exactly the pattern predicted by the absence-code interpretation. I did not
verify this across all 908 rows (no execution tools); **Statistics should verify it systematically**
(expected: DRB4 real allele present iff DRB1 in 04/07/09; DRB3 iff DRB1 in 03/11/12/13/14;
DRB5 iff DRB1 in 15/16). If that rule holds dataset-wide, the interpretation is effectively
confirmed; if it fails, `9901` must be treated as unknown rather than absent.

**`NA` as one of two alleles:** missing/unresolved for that single allele (homozygosity should be
encoded as a repeated code, which does occur). Do **not** silently impute `NA` to homozygous
(protocol §5 forbids silent recoding); treat `NA` as missing and `9901` as structural absence only
if the consistency check passes.

**Deriving T1D high-risk genotypes (recommended, with caveats).**
- DR3-DQ2 haplotype: DRB1*03:01 with DQA1*05:01-DQB1*02:01 (codes `301`, `501`, `201`).
- DR4-DQ8 haplotype: DRB1*04:xx (04:01/04:02/04:04/04:05/04:08 are the risk-relevant ones;
  04:03 is protective) with DQA1*03:0x-DQB1*03:02 (codes `4xx`, `301`-type DQA1, `302`).
- Strongest risk genotype: DR3/DR4 heterozygote (DQ2/DQ8). Protective:
  DRB1*15:01-DQA1*01:02-DQB1*06:02 (`1501`,`102`,`602`) and DQB1*03:01/DRB1*04:03/DPB1*04:02-type
  effects reported variably.
- DR-DQ haplotypes are the dominant axis of T1D immunogenetic heterogeneity, including of
  autoantibody specificity (Europe PMC: PMID 43045777).
- **Uncertainties to flag, not paper over:** (i) the metadata are *unphased* genotypes, so cis/trans
  assignment of DQA1-DQB1 to DRB1 is inferred, not observed — DQ8 strictly requires
  DQA1*03-DQB1*03:02 *in cis*, which cannot be proven from this table; common-haplotype heuristics
  resolve most but not all genotypes, and ambiguous ones must be flagged rather than forced.
  (ii) The compact encoding is lossy for alleles whose second field has three digits
  (e.g. a hypothetical `*02:101` would collide with `*21:01`), so rare codes should be treated as
  uncertain. (iii) Two-field resolution cannot distinguish some functionally relevant subtypes.
  (iv) 44 repertoires have no HLA at all and must be handled as an explicit missing-data stratum,
  not dropped silently, since missingness is unevenly distributed across groups.
- **Safer primary encoding for analysis:** per-locus *allele carriage indicators* for the
  well-populated risk/protective alleles (DRB1*03:01, DRB1*04:xx, DQB1*02:01, DQB1*03:02,
  DQB1*06:02, DQA1*05:01, DQA1*03:0x), plus a derived, explicitly-flagged DR3-DQ2 / DR4-DQ8 /
  DR3-DQ2+DR4-DQ8 / protective-DQB1*06:02 genotype class with an "ambiguous phase" category.
  This avoids over-committing to haplotype phase while still capturing the dominant risk axis.

---

## 5. From repertoire-level association to contributing sequences

A repertoire-level association does **not** identify disease-associated sequences. To move there,
the following would be needed (all feasible in principle within ds8, none sufficient for a
specificity claim):
1. **Instance-level attribution with held-out stability** — e.g. attention/weights over sequences
   (offline Widrich 2020) or per-sequence enrichment statistics, with the key requirement that the
   same sequences/clusters are selected across independent resamples and folds, selection being
   performed without evaluation labels.
2. **Appropriate nulls** — generation-probability- or occurrence-frequency-matched backgrounds, not
   naive sharing counts (offline IMR-340-0 §3.3/3.4.3; Pogorelyy/Murugan cited therein).
3. **HLA-conditional replication of the selected features** — within risk-HLA-matched strata, to
   separate HLA-restricted public TCRs from disease-associated ones.
4. **Depth/size robustness** — show the feature's per-repertoire detection is not a function of
   sequencing depth; subsample to a common depth as a sensitivity analysis.
5. **Candidate annotation, clearly labelled as hypothesis** — e.g. TCRMatch-style CDR3β similarity
   to IEDB-characterized receptors (offline Chronister 2021), or V-gene/motif coherence. This can
   *suggest* antigen classes; it cannot establish specificity from β-chain alone (no alpha chain,
   no pMHC data in ds8).
6. **Honest statement of the ceiling.** With no external cohort (protocol: discovery input only),
   no alpha chains, no antigen annotation and no family IDs, the strongest defensible claim from
   ds8 is "repertoire-level association, with candidate contributing sequence families that are
   internally stable and HLA-conditionally robust" — not "T1D-specific autoreactive TCRs".

---

## 6. Assumptions, uncertainties, and what I am *not* claiming

- I have performed no computation on ds8; everything above is hypothesis and interpretation.
- Published T1D TCR signatures (PMID 41686902) make a positive finding plausible but do not
  predict one here; a null result in ds8 remains a valid scientific outcome.
- `templates` is not assumed to be a validated abundance measure (protocol §3); frequency-weighted
  features should be accompanied by presence/absence sensitivity analyses.
- Non-canonical junction_aa (e.g. not starting with C) and ambiguous/family-level V calls
  (e.g. "TCRBV12-03/12-04", "TCRBV06") mean V-gene-dependent features need an explicit
  ambiguity policy; the offline literature specifically flags TRBV12-3/12-4 as a technically
  unstable pair.
- Family/pedigree structure is unresolvable; all inference assuming independent donors is
  approximate and this must appear in the final limitations.
- Study group may never be a feature or target proxy.

## 7. Recommended next scientific steps (for Coordinator / Statistics)

1. Covariate characterization first (age, sex, depth, HLA carriage, missing-HLA pattern) by label
   and study group, plus systematic verification of the `9901` = locus-absent rule.
2. H1 with both marginal and HLA-conditional read-outs, and a design that acknowledges familial
   dependence (report it as an unresolvable limitation; consider depth-matched and HLA-matched
   sensitivity analyses).
3. H2 as an essentially free interpretive overlay on H1 scores (negatives stratified by study group,
   age-adjusted, descriptive only).
4. H3 only if H1 shows signal worth attributing, with FDR control, stability selection and
   generation-probability-aware nulls.
5. H4 computed as QC/covariates rather than as a primary disease hypothesis.
