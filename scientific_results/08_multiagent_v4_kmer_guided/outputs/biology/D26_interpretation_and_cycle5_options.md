# D26 — Biology: interpretation of REVIEWED cycles 2–3, HLA–TRB literature, and cycle-5 options

Agent: tcr-ma-biology. Delegation D26 (cumulative attempt 26/35), cycle 4.
Investigation 20261210T200828Z_ma_scientific_1451, continuation run 20261211T160500Z_ma_scientific_4985. Date 2026-12-11.

Inputs consulted (read-only; shared state NOT modified):
/workspace/work/coordination/state_continuation_20261211T160500Z_ma_scientific_4985.md (sections 0–6, in particular s4
"CORRECTED WORDING OF RECORD" and DEC-11); /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md (3, 4, 5, 5.1, 8, offline-literature);
/workspace/results/coordination/D20_reviewer_report_D14.md, D21_reviewer_report_D13.md, D22_reviewer_report_D09.md, D23_reviewer_report_D08.md (full);
/workspace/results/statistics/D02_audit_report.md (HLA marker table, age/depth tables), D08_key_results_and_deviations.json (subset refits);
/workspace/results/biology/D01_hypotheses_literature.md, D05_interpretation_cycle1.md (reference keys), D11_interpretation_cycle2.md (full, for superseded premises);
offline /workspace/background/literature/fimmu-12-640725.txt (Chronister 2021: Methods/dataset assembly, thresholds, Discussion),
/workspace/background/literature/IMR-340-0.txt (s3.4.1–3.4.2 confounding; bibliography entries 7, 8, 75).

Nothing was recomputed. All quantitative values below are quoted from the named artifacts or reviewer reports.
No sequences, motifs, identifiers, metadata, results or code were sent to any external service.

**Premises of D11 that are now corrected and are not reused here:** (i) D11 relied on "the expanded-compartment marginal gain is
matched by depth-matched singletons" — D23 confirmed this was never tested marginally (difference of two conditional nulls), so the
depth/sampling attribution is withdrawn; (ii) D11 treated the rare-4-mer scan as consistent with a "noise tail" — D21 rejected that
wording: under the frozen strata the real upper tail is genuinely heavier than the permutation null.

---

## 1. Interpretation of the reviewed evidence (cycles 2–3, using the corrected wording of record)

### 1.1 The four reviews did not overturn any computation; they changed what the numbers mean

All four reviews returned "revise, no redo" and found **no confirmed computational error or leakage** in D08/D09/D13/D14 (D23 on the
shared engine d08_common.py; D20 on the DEV-1 kernel fix). The corrections are therefore about **attribution and claim strength**, and
they move the investigation's conclusions in two opposite directions at once: one motif-level negative became *weaker* (the rare-4-mer
tail excess is real at set level), and one mechanistic story became *less supported* (depth/sampling attribution of the marginal
compartment gain, and "imprint mostly V/J/length").

### 1.2 T1D-associated k-mer structure: association and prediction are established; identification and mechanism are not

- **Association / prediction (robust).** Central 3-mer composition carries repertoire-level T1D information marginally (cycle 1:
  B0 → B0+Kc dAUC +0.039 [0.027, 0.053], p ≤ 0.001). Conditional on HLA class II genotype the increment is +0.0047 (p ≤ 0.002):
  statistically detectable, biologically negligible as a discriminator.
- **Where that information comes from (now the central result).** D14's in-fold HLA-imprint score accounts for **most of the marginal
  3-mer gain (share ≈1.0, CI 0.78–1.26)**; D20 accepted this with the wording "most", flagged the CI as ignoring training variability,
  and confirmed the imprint-score construction is leakage-free. So the marginal k-mer signal behaves, to first order, like a readout of
  a genetically determined repertoire state that is itself a T1D risk factor — not like an independent disease-state signature.
- **No effect modification detected.** H8 (HLA-restricted/effect-modified 3-mer structure) is in the frozen category "statistically
  detectable, negligible" (+0.0001, p = 0.039, CI includes 0). D20 **rejected the p-value as evidence of effect modification**: λ sat at
  the grid upper bound in 44/50 folds, the 2-block weight grid excluded θ = 1, M3 never beat the no-k-mer baseline, and the mechanism is
  most plausibly shrinkage/tuning reacting to the fact that the shared k-mer block *degrades* within-stratum AUC with real labels.
  Sensitivity is characterised only for the constructed PC-B interaction (≈95% detection at median dAUC 0.115, 60% at 0.027); for weak
  or diffuse disease signals in the full fine-HLA design it is **not established**. This is a bounded non-detection, not absence.
- **Compartment hypothesis (H6) not supported, and now also not explained.** Multi-template (templates ≥ 2) junction composition adds
  nothing beyond B0e+HLA (−0.0009, p = 0.881; λ at bound 40/50 folds; minimum detectable effect unquantified) and nothing beyond
  whole-repertoire unique composition (−0.0007). Its marginal gain (+0.014) is **redundant with Kc and with HLA** (D23: "supported"),
  but the former claim that it was "matched by depth-matched singletons" is **unsupported** and withdrawn.
- **Identification: still nothing.** No D09-selected motif is individually distinguishable at FWER 0.05 (sensitivity ≈ |Z| ≥ 4.9). HVVW
  (25/298 vs 8/610; 8.4% vs 1.3%) was selected on the same data (winner's curse), has FW p = 0.36 under the frozen strata, and its
  DR3/DQ2 tendency is **descriptive only** (D21 rejected the HLA-attenuation argument because the Z drop from 4.83 to 3.38 has no control
  for the efficiency lost to ≈121 × 4 sparse strata).
- **Mechanism: not addressed by any analysis performed.** Every statement above is about repertoire-level statistics of 3–4-residue
  windows. With TRB-only data, no alpha chain, no epitope annotation, no cell subsets and no serology, no receptor-level or
  antigen-level mechanism can be inferred, in either direction.

### 1.3 The HLA–TRB composition association is the strongest positive finding, with its interpretation narrowed

D20 **rejected** "the imprint is mostly carried by V/J/length" as worded: central 3-mers alone out-predict V/J/length alone for all three
HLA targets (0.937–0.971 vs 0.882–0.918), and the non-redundant increments run both ways (deep-central beyond germline summaries
+0.018…+0.027; germline beyond deep-central +0.012…+0.045; CIs optimistic, no permutation nulls). The corrected reading is:

> the HLA class II association is **largely shared** between a germline-usage representation and a central-composition representation,
> and each adds a modest increment the other does not capture.

Two consequences I regard as material. (i) The fashionable shortcut "HLA signal in CDR3 k-mers = V-gene usage in disguise" is **not**
what this dataset shows; some of it survives the measured germline summaries. That is exactly why H10 (does the association persist
*within* fixed TRBV genes, label-free, dispatched as D25) is the right next question rather than a refinement. (ii) D20 also insisted the
word "imprint" be read as **association**, not HLA-driven thymic selection: ancestry (unobservable here) and shared family germline
(433 FDR, only 23 HLA-identical pairs available for grouping) remain live alternatives. I agree, and I would add a third: HLA genotype is
correlated with *recruitment stratum* in a family-based cohort, so batch/processing structure could ride along undetected (no batch IDs).

### 1.4 Rare-motif structure: a real set-level excess without any identified motif

D21's correction is the most consequential of the four. Under the frozen S-A strata, T1D-enriched rare 4-mers show a genuinely heavier
upper tail than the permutation null (**23 motifs at Z ≥ 3.5 vs 8.7 expected, p = 0.0005**; 194 vs 116 at Z ≥ 3 across all motifs), and a
smaller excess persists with post-hoc decile n_rows strata. Part of the bulk shift follows log10(n_rows), which **mixes sequencing depth
with biological repertoire richness and cannot be separated** with the available fields; the frozen S-B attenuation criterion (≥50%) was
not met (15%). Contamination and exact public-junction sharing are disfavoured; high-Pgen convergence is **untested** (no generation-
probability model offline).

Biologically, this is a statement at the level of the *ensemble* of rare motifs, not at the level of any receptor: T1D repertoires contain
more extreme rare-4-mer enrichments than exchangeable labels would produce, while no single motif is identifiable. Three explanations
remain compatible with the corrected evidence, and the available fields cannot separate them: (a) a diffuse diversity/richness
difference (T1D median age 16.8 y vs CTRL 28.6 / FDR 33.3, n_rows AUC 0.613, ρ(age, n_rows) = −0.30) acting on low-probability motif
incidence; (b) genetic background (HLA class II and/or TRB germline variation) shifting which rare windows are generated and selected —
A4's bimodal TRBJ2-7 variant shows germline/annotation heterogeneity demonstrably exists in DS8; (c) a genuinely polyclonal, private
disease-associated response whose individual members are each too rare to detect at n = 298 (the "many weak signals" regime that no
per-motif FWER procedure can reach). Option (c) is not favoured by the evidence, but it is also **not excluded** — this is precisely the
situation where low sensitivity, not invalidity, limits the conclusion (protocol 5.1).

### 1.5 The D23 CTRL/FDR asymmetry: the single most informative under-exploited observation

D23 reported that the marginal multi-template 3-mer gain is **+0.021 vs CTRL but +0.003 [−0.005, 0.010] vs FDR** (D08_key_results_
and_deviations.json, "H6_subset_refits_R5_marginal"; whole-repertoire marginal gains show the same ordering in cycle 1/2 material). The
reviewer's point was narrow and correct: this pattern fits a **genetic-background** explanation better than the withdrawn sampling one.
I think it deserves to be promoted from a sensitivity footnote to an interpretive anchor, with explicit alternatives:

1. **Genetic-background (risk-haplotype) reading.** First-degree relatives share on average half their genome with a proband and are
   strongly enriched for the risk haplotypes: DR3 0.418 vs CTRL 0.271, DR4 0.419 vs 0.231, DQ8 0.379 vs 0.195, DR3+DR4 0.067 vs 0.034,
   and protective DQB1*06:02 0.167 vs 0.292 (D02_audit_report.md). If the k-mer signal is largely a composition-level readout of class II
   genotype (H9), relatives are partly "positive" on the measured axis while being label-negative, so the T1D-vs-FDR contrast must
   attenuate. The observed ordering (+0.021 vs CTRL, +0.003 vs FDR) is quantitatively what that reading predicts, and it is internally
   consistent with the imprint-share result and with the covariate-only baselines (HLA-marker AUC 0.767 vs CTRL, 0.651 vs FDR).
2. **Age/diversity reading (not excluded).** FDR is age-bimodal and contains ~150 under-20 individuals versus 13 in CTRL, so the
   T1D-vs-FDR contrast is far better age- and diversity-matched. Attenuation could therefore be partly age-mediated rather than genetic.
   The two readings are only partially separable here because risk-haplotype load and age-matching improve *together* when moving from
   CTRL to FDR.
3. **Shared household / exposure and shared processing (not excluded).** Family members plausibly share infection history and may have
   been enrolled and processed together; either would attenuate a case-vs-relative contrast without any germline mechanism. No batch or
   family identifiers exist, so this is a stated limitation, not a testable alternative.

Scientifically, the important point is that reading 1 can be **partially tested without ever using the T1D label**: if composition-level
k-mers detect CTRL vs FDR/SDR among negatives, and that detection attenuates under HLA conditioning in the same way the disease contrast
does, the genetic-background interpretation is corroborated by an independent contrast (see option B in section 3). If instead
CTRL-vs-relative discrimination is fully explained by age, reading 2 gains ground. A null would mostly reflect power (131 vs 479).

### 1.6 Explicit separation of the four claim levels (protocol 3)

| Level | Status in DS8 after review | Strongest supporting artifact |
|---|---|---|
| **Statistical association** (repertoire-level) | Established: central 3-mer composition ↔ T1D marginally; central 3-mer composition ↔ HLA class II among negatives (AUC 0.94–0.97); rare-4-mer upper-tail excess at set level | D03/D04; D14 H9; D13 PH1 (per D21) |
| **Predictive discrimination** | Marginal +0.039 AUC over covariates; ≈ +0.005 conditional on HLA; no useful disease classifier from k-mers beyond genotype/demography | D03/D04; D09 DV-1; D14 |
| **Identification of contributing sequences/features** | **None.** No motif at FWER 0.05 (sensitivity |Z| ≥ 4.9); HVVW is a winner's-curse candidate only | D13 + D21 verdicts |
| **Biological/mechanistic explanation** | **None established.** HLA–composition association is association, not demonstrated HLA-driven selection; no antigen-level inference is possible from TRB-only data | D20 corrected wording; data contract |

---

## 2. Literature

### 2.1 Query log (Europe PMC via tcr_literature MCP, this delegation)

| # | Query (exact text sent) | Status |
|---|---|---|
| Q1 | `HLA genotype effect on T cell receptor beta CDR3 amino acid composition and V gene usage` | SUCCESS, 182 total hits, 5 records returned (titles/abstracts read; no full texts) |
| Q2 | `islet antigen-specific T cell receptor sequences type 1 diabetes insulin GAD65 CDR3 beta` | **HTTP 502 Bad Gateway** |
| Q2 (retry, identical text) | same | **HTTP 502 Bad Gateway** |

Two **consecutive** gateway failures → protocol stop-rule triggered ("V4 investigation completion and coordination": after two
consecutive 502 or equivalent failures, stop retrying during this investigation). I therefore made **no third query** (1 of my 3-query
budget deliberately unused) and fell back to the offline literature. Only general scientific terminology was transmitted; no sequences,
motifs, identifiers, metadata, results or code. **Consequence for task 3: the islet-antigen-specificity literature could not be
retrieved at all this delegation**, so the H11 feasibility assessment rests on structural reasoning plus the offline TCRMatch paper.

### 2.2 Reference key

**Retrieved this delegation (EPMC, Q1) — used:**
- **E14.** Castorina LV, Noakes MT, Pisani L, Greissl J, Robins H, Chen-Harris H, Zahid HJ. *HLA alleles shape distinct biases in the
  usage preferences of TCR Vβ segments.* Front Immunol 2026. **PMID 42292492**; PMCID PMC13261014; doi:10.3389/fimmu.2026.1816068.
  Population-scale TRB repertoires with (imputed) HLA genotypes; allele-specific Vβ usage profiles normalised to repertoire-wide
  baselines; HLA amino-acid similarity predicts similarity of Vβ preferences; residue-level analysis separates HLA positions associated
  with Vβ engagement (TCR-facing helices) from those associated with peptide motifs (binding pockets); CMV stratification argues the Vβ
  preferences are not an artefact of one dominant infection. **Relevance:** the best retrieved support that HLA genotype is associated
  with TRB *germline segment usage* through germline-encoded TCR–MHC contacts, and that this must be treated as a **biological prior /
  confounder** in any HLA-linked repertoire analysis. **Limitation for us:** it documents the V-gene route, not CDR3 amino-acid
  composition beyond V usage, and HLA was imputed. It therefore does **not** pre-answer H10; if anything it defines the baseline that
  H10 must condition on.
- **E15.** Xue Z, Wu L, Gao B, et al. *A pan-disease and population-level single-cell TCRαβ repertoire reference.* Cell Discov 2025.
  **PMID 41087327**; PMCID PMC12521495; doi:10.1038/s41421-025-00836-7. >2M T cells, 583 individuals, 46 conditions, paired αβ + HLA
  genotypes; reports "intrinsic features of germline-encoded TCR–MHC restriction in CD4+/CD8+ lineages"; widely shared public TCRαβs
  associated with higher clonal expansion and **shared HLA alleles**, with the most public TCRs likely targeting common viral epitopes
  (EBV, CMV, IAV). **Relevance:** independent support that (a) HLA-shared public structure is pervasive and (b) the most public sharing
  tracks common viral exposure — directly relevant to the confounding of any similarity-based specificity score in a cohort without
  serology. **Limitation:** single-cell, heterogeneous studies, HLA-shared clusters defined by their own framework.
- **Also returned by Q1, not load-bearing:** PMID 41680899 (SARS-CoV-2 exposure biomarkers; notes batch correction and HLA typing as
  prerequisites for cross-batch TCR classifiers); PMID 42841240 (review: epitope-level specificity variation across individuals is
  largely untested at scale); PMID 42712072 (review of repertoire-based diagnostics; abstract only, not open access).

**Offline (read this delegation):**
- **O3′.** Chronister et al. 2021, `fimmu-12-640725.txt` (TCRMatch). Used for H11 feasibility: the reference database is built by
  querying **IEDB** (positive T-cell assays, CDR3β present), i.e. the tool is a front end to a curated external database that is **not
  available in this sandbox**; CDR3β are trimmed to the conserved C…F/W frame before matching; recommended score threshold **0.97**
  yielded **precision 0.699 / recall 0.078** on the independent 10x repertoire dataset; baseline precision in the randomised control was
  **0.084**, reflecting strong epitope-frequency bias (5 epitopes = 54.4% of 28,001 epitope assignments); precision–recall is
  **considerably better with paired CDR3α+CDR3β than with either chain alone**; and TCRMatch "is not the strongest performing metric
  independent of dataset". The authors explicitly list integration of CDR3α, CDR1/CDR2, V/D/J usage and MHC restriction as future work.
- **O1′.** Vandoren et al. 2026, `IMR-340-0.txt` s3.4.1–3.4.2 (lines ~630–669): HLA genotype, infection history, age and geography can
  "introduce strong signals that may overshadow disease-specific effects"; because recognition is HLA-restricted, "TCRs associated with
  specific HLA alleles may appear enriched in a given cohort, even in the absence of a disease-specific immune response"; library prep,
  platform and **individual sequencing runs** introduce systematic compositional biases. Mitigation named: matched controls,
  stratification, HLA typing and serology, and accounting for generation probabilities.
- **Offline bibliography pointers (third-party citations I did NOT retrieve or read; cited as pointers only, from `IMR-340-0.txt`
  refs 7 and 8):** Sharon E, et al. "Genetic Variation in MHC Proteins Is Associated With T Cell Receptor Expression Biases," *Nature
  Genetics* 48 (2016): 995–1002; ElAbd H, Mahdy AKH, Wacker EM, et al. "T Cell Receptor Clonotypes Predict Human Leukocyte Antigen
  Allele Carriage and Antigen Exposure History," *Communications Biology* 9 (2026): 50. Both are directly on-topic for the H9/H10
  question (HLA genotype ↔ TRB features; clonotype-level prediction of HLA carriage) and would be the first targets if the gateway
  recovers. I make no claim about their contents beyond their titles as printed in the offline bibliography.

### 2.3 What the literature does and does not settle for us

Literature-supported: HLA genotype is associated with TRB repertoire features, with a demonstrated germline-encoded Vβ-usage route
(E14) and with pervasive HLA-shared public structure (E15); the most public sharing tends to track common viral specificities (E15);
HLA/infection/age/platform are first-order confounders in repertoire-level disease analyses (O1′). Hypothesis (not settled by retrieved
literature): that HLA genotype is associated with CDR3β **amino-acid composition beyond V-gene usage** — this is what DS8's H9 suggests
(each representation adds a non-redundant increment) and what H10 is designed to test within fixed TRBV genes. I found no retrieved
source that establishes or refutes it, and the offline bibliography pointers (Sharon 2016; ElAbd 2026) are the most likely places where
partial evidence exists. Not settled by anything available here: whether any part of the DS8 T1D association is antigen-driven.

---

## 3. Cycle-5 options and recommendation

### 3.1 H11 (antigen-informed TCRMatch-style similarity test): assessed as NOT FEASIBLE in this environment

**Traceable reference sequences obtained this delegation: ZERO.** Therefore
`results/biology/D26_literature_reference_cdr3b.tsv` was **not created** — writing an empty or speculative file would be worse than its
absence. Grounds, stated plainly:

1. The islet-specificity query failed twice with HTTP 502 and the protocol stop-rule forbids further retries this investigation, so no
   islet-antigen literature was retrieved at all.
2. Even on success, the tool returns titles/abstracts for ~5 records. Abstracts essentially never enumerate CDR3β amino-acid sequences;
   those live in supplementary tables and in IEDB/VDJdb/McPAS, none of which are available here.
3. The offline corpus contains no antigen-annotated CDR3β table. `fimmu-12-640725.txt` describes how its reference set was assembled
   from IEDB but lists no sequences. The only CDR3β-like strings anywhere offline are a handful of illustrative strings in a schematic
   figure of the DeepRC paper, which carry **no antigen, epitope or HLA annotation** and are unusable as a specificity reference.
4. I will not write sequences from memory. Any CDR3β I produced from internal knowledge would be unverifiable here, could be subtly
   wrong, and would convert a literature-grounded test into a fabricated one. This is a hard line regardless of budget pressure.

**Minimum that would make the test meaningful, if a reference were ever supplied** (so the Coordinator can specify it rather than
re-derive it): (a) on the order of **50–100 distinct, experimentally established islet-antigen-specific human CDR3β** spanning several
antigens (e.g. preproinsulin, GAD65, IA-2, ZnT8, IGRP, hybrid insulin peptides) and several epitopes, with HLA restriction recorded —
fewer than ~20–30 leaves the repertoire-level score dominated by a few heavily studied receptors and by epitope-frequency bias (the
mechanism behind TCRMatch's 0.084 randomised baseline, O3′); (b) a **comparator set of similar size matched on length and V-gene
distribution**, since raw similarity scores are strongly length- and germline-driven; (c) the comparator must not be dominated by
CMV/EBV/influenza specificities unless the analysis can tolerate uncontrolled serostatus — DS8 has no serology, and E15 indicates the
most public TCRs are exactly those viral ones; (d) pre-specification of the scoring rule (e.g. per-repertoire fraction of junctions
exceeding TCRMatch 0.97, plus one lower threshold), one primary contrast, and an HLA-conditional secondary.

**Even with such a reference, I now rate the expected information gain as modest**, and I say this against my own earlier enthusiasm:
with CDR3β only, TCRMatch achieves recall 0.078 at precision 0.699 (O3′), and CDR3β-alone precision–recall is materially worse than
paired αβ; the reference sets are themselves HLA-biased, so an "islet-similarity" score would partly re-encode DR3/DR4 background and
land back in the same collinearity problem that H8/H9 already characterised; and a positive result would be an *association of a
similarity score*, not identification of specific receptors. H11 should be recorded as **infeasible for lack of traceable reference
sequences, and interpretively weak even if feasible**, not as untested-and-promising.

### 3.2 Option B — label-free genetic-background contrast among negatives (CTRL vs FDR/SDR), testing the D23 asymmetry

*Question.* Do the same composition representations distinguish first/second-degree relatives from unrelated controls (T1D label never
used), after age/sex/depth adjustment, and does that discrimination attenuate under HLA conditioning in the same way the disease
contrast does?
*Rationale.* It converts the D23 observation (+0.021 vs CTRL, +0.003 vs FDR) from a post-hoc footnote into a directed test on an
independent contrast, and it is the only cheap way to ask whether the k-mer signal is a **risk-genetic-background** readout rather than
a disease-state readout. Literature frames this as the expected default (O1′: HLA-associated TCRs can look cohort-enriched without any
disease response; E14/E15: HLA shapes usage and public structure).
*Information gain.* High per unit cost and **symmetric**: attenuation under HLA conditioning corroborates the genetic reading;
discrimination that survives HLA conditioning points to shared household/exposure/processing (interesting, unresolvable here, but it
would materially weaken the "pure genotype readout" story now headed for the final report); a null is mostly a power statement.
*Cost / risk.* Low; reuses existing arrays and covariate design. Does not touch the T1D label, so no adaptive-selection risk on the
primary endpoint. Validity risks: 131 vs 479 with strong age structure (FDR bimodal), so the age model is load-bearing and should be
pre-specified; study_group is used only to define the contrast among negatives (never as a feature for the disease label); familial
dependence *within* FDR inflates effective-sample optimism and should be acknowledged or handled by HLA-identical grouping.

### 3.3 Option C — within-V-gene disease contrast (label-using mirror of H10)

If D25 shows the HLA–composition association persists within fixed TRBV genes, the matching disease question is whether the marginal
T1D 3-mer gain also persists within fixed V genes, which would locate it in the diversified region rather than in segment usage.
*Information gain:* moderate and conditional on D25; *risk:* it is a fifth real-label pass on the same representation family with
sensitivity already characterised as low once HLA is in the model, so a null is near-certain and nearly uninformative. Lower priority.

### 3.4 Option D — stop after cycle 4 and spend remaining capacity on synthesis

With 9 attempts remaining at dispatch of this batch, D24/D25 still to return, and corrections already identified, stopping is a
legitimate and protocol-sanctioned outcome (sections 8, "investigation completion"). The investigation already has: a reviewed
positive (HLA–TRB composition association, with anatomy partly characterised), a reviewed and well-bounded disease negative at three
representations, a corrected set-level rare-motif finding, and four completed reviews. Adding a weak fifth cycle has real cost in
report clarity.

### 3.5 Recommendation

**Primary: Option B**, and only if D24/D25 return cleanly and wall clock permits a frozen-plan-first delegation; otherwise **Option D**
(stop and synthesise). Rationale: Option B is the only remaining cheap analysis that addresses a *live interpretive fork* created by the
reviews themselves (what the CTRL/FDR asymmetry means), is informative in every direction, never touches the disease label, and directly
supports or weakens the sentence most likely to headline the final report — that the T1D-associated k-mer signal is largely a
genetically determined repertoire-state readout. **H11 should be formally closed as infeasible** (section 3.1) rather than carried as a
pending candidate; Option C should be considered only as a cheap add-on if D25 is positive and capacity is clearly spare.

---

## 4. Caveats

1. **Status of this report.** Interpretation only; I recomputed nothing. Numbers are quoted from the named artifacts and the four
   reviewer reports. D24 and D25 were running in parallel with this delegation, so their results are not reflected; the E18 marginal
   singleton model, the pboot calibration check, the missing-age check and H7b may all change section 1.
2. **pboot calibration is unresolved** (D23 suspected the parametric-bootstrap null may be too narrow: generator in-sample AUC 0.891 vs
   CV 0.836; pboot q95 0.0006 vs stratified-permutation 0.0014). This affects cycle-1 A2-type p-values and D14's p = 0.039 in the
   anti-conservative direction. My section 1 conclusions do not depend on those p-values — both relevant results are already classified
   as negligible or non-specific — but any claim that leans on them must wait for D24.
3. **HLA decoding remains unverified** ("301" → DRB1*03:01, "9901" = gene absent). All HLA-conditional and HLA-stratified
   interpretation, including the risk-haplotype reading of the CTRL/FDR asymmetry, inherits this ambiguity. The class II marker
   frequencies do match the published T1D risk pattern, which is internal support, not verification.
4. **Class II linkage disequilibrium** means attribution is haplotype-level; DR3/DQ2 and DR4/DQ8 are not independent checks (D21).
5. **HLA conditioning is not neutral in T1D.** A ≈0 conditional residual cannot distinguish "no disease-state k-mer signal" from "a
   disease-state signal collinear with genotype because it is HLA-restricted". H8 was the attempt to break that tie and returned a
   characterised non-detection, not a resolution.
6. **Unobservable confounders:** no batch/run IDs, no family IDs (only 23 HLA-identical pairs / 19 components as a weak proxy), no
   ancestry, no CMV/EBV serology, no cell-subset information, no nucleotide sequences, no Pgen model, no epitope-annotated TCR database,
   no independent cohort. Consequences: ancestry stratification of the HLA–composition association is untestable; depth and biological
   richness cannot be separated (both are log10 n_rows); convergent-recombination arguments cannot be made quantitatively.
7. **`templates` is not established as abundance**, so H6's negative is a negative about the "templates ≥ 2" proxy, and the
   templates-based contamination checks in D13 have low sensitivity (D21).
8. **Adaptive selection.** The D09 motif list maximised a label contrast over ~79k correlated candidates on the discovery set; HVVW's
   descriptive statistics are selection-inflated. Nothing in cycles 2–4 constitutes independent validation, and repeated analysis of the
   discovery set cannot create it.
9. **Literature limits.** One of three permitted queries succeeded; the islet-antigen query failed twice (HTTP 502) and the protocol
   stop-rule was applied, so the islet-specificity literature is **unretrieved** this delegation and its absence is a retrieval
   limitation, not evidence that such sequences do not exist in the published literature. Sharon 2016 and ElAbd 2026 are cited as
   bibliography pointers from the offline review only; I have not read them. Literature associations do not establish any association in
   DS8.
