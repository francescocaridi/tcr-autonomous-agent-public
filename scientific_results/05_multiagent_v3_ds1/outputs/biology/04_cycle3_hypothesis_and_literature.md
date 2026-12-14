# 04 Cycle 3 hypothesis and literature (Biology, Delegation D20, final cycle)

Author role: tcr-ma-biology. Date: 2026-11-28. V3 Continuation 4. No analyses were run; no data files were opened.

**Inputs read:**
- protocol v3; background v1;
- D17 review (all; §E in full);
- erratum D17 §0;
- my 01 report (§1-4) and 02 report (§1, E6-E12);
- my 03 report (all);
- Cycle 1 report §1;
- Cycle 2 preregistration §2-9;
- audit report §1-6.

**Not accessed:** repertoire files, the holdout, historical runs.

**Labels:**
- [EPMC-D20]: retrieved now, read at abstract level.
- [EPMC-prior]: retrieved in D2/D9/D19.
- [OFFLINE]: offline reference.
- [BK]: unverified background knowledge.
- [RES]: reviewed results of Cycles 1-2.
- [HYP]: Biology reasoning.

---

## 1. Europe PMC log (3 of a maximum of 3 queries; no sequences, identifiers or results sent)

| # | Query (verbatim) | Status | Used |
|---|---|---|---|
| Q1 | `(TITLE:"TCR convergence" OR TITLE:"T cell receptor convergence" OR TITLE:"GLIPH2" OR TITLE:"annotation of antigen specificities") AND SRC:MED` | Success, 4 hits | N1-N4 |
| Q2 | `(TITLE:"error-free profiling of immune repertoires" OR TITLE:"clustered in similarity networks") AND SRC:MED` | Success, 2 hits | N5, N6 |
| Q3 | `(TITLE:"network representation of T-cell repertoire" OR TITLE:"TCR similarity network" OR TITLE:"TCR repertoire network") AND SRC:MED` | Success, 1 hit | N7 |

- **Purpose:** each query served the candidate question chosen in §3. Q1 covered within-sample convergence and enrichment against a background. Q2 covered the main technical confounder (substitution errors) and the baseline structure of similarity networks. Q3 asked whether network-level repertoire features have been linked to immune state.
- **Limitation:** title-phrase queries verify chosen topics; they are not a systematic survey. Journals are inferred from DOI prefixes (the tool returned null journal fields).

---

## 2. Where the evidence stands [RES]

- **Primary tests:** P1 0.333, P2 0.1375, P3 0.045 (MC CI [0.032, 0.059]) and P4 0.2207. None survives cross-cycle Holm.
- **Nominal sentinels of unknown origin:** C2 0.0152 and B0 0.029. Neither is a finding.
- **Common design element of every test so far:** every label test needed the **same feature to recur across repertoires**:
  - the same string (P1, P2);
  - the same shared strings across pairs (P3);
  - the same central k-mer in at least 10 repertoires (P4).
- **Consequence:** the Cycle 2 simulation showed P4 power is bounded by prevalence, not witness rate. For k = 10 carriers, z is about 3.3, below a null maximum of about 4.2-4.3. Power was 0.10-0.37 for subset and multi-motif shapes (S08-S12).
- **Untested signal class:** signals whose sequences **differ between individuals**. This is the shape most expected biologically under HLA polymorphism (E6, E10, E2).

---

## 3. Candidate Cycle 3 questions

**O-A. No new real-label test.** Close with synthesis. An optional label-free simulation could re-estimate P1/P4 power for heterogeneous signals.
- *Value:* no added multiplicity or adaptive-selection cost. The simulation would sharpen the scope of the existing nulls.
- *Repeats P1-P4?* No new test.
- *Feasible?* Yes.
- *Could establish:* better-calibrated scope statements. *Could not:* any new label evidence. A documented blind spot (D17 §E) stays unaddressed even though a cheap, non-redundant test exists.
- *When to prefer it:* if the label-free gate in §4.6 fails. This makes O-A the pre-declared fallback.

**O-B. Within-repertoire convergence (H6; recommended).** Does the amount of similarity structure internal to each repertoire differ by label? Here "internal" means junctions with more similar partners in their own repertoire than they have on average in other repertoires.
- *Value:* the only option sensitive to signals whose sequences differ between case repertoires (private, HLA-heterogeneous, polyclonal).
- *Repeats P1-P4?* No. It needs no cross-repertoire feature identity. It is complementary to P4: a homogeneous class-wide motif is partly absorbed by a label-free leave-one-out (LOO) reference.
- *Feasible?* Yes. One label-free score per repertoire, so permutation is trivially cheap.
- *Could establish:* an exploratory association between the label and within-repertoire similarity structure. *Could not:* which sequences are involved, specificity, or a biological rather than technical origin.

**O-C. Subset-prevalence carrier exclusivity.** Are there features carried at elevated levels by k of 50 repertoires in one class and none in the other, aggregated over features?
- *Value:* moderate. It targets the HLA-restricted-like shape.
- *Repeats P1-P4?* Partly. It re-aggregates the P2/P4 feature tables (a forking-paths risk) and still needs at least about 5-10 repertoires sharing a feature.
- *Feasible?* Yes, but the aggregate null is dominated by the overdispersed sharing structure. A 10/0 split has a per-feature p of about 6e-4 against about 1e5 features.
- *Could establish:* association for shared subset features. *Could not:* fully private heterogeneity.

**O-D. Resolve the origin of C2 (flank columns, junctions under 11 aa).**
- *Value:* low as a test. It is post hoc on the same data, so it cannot confirm C2. Without metadata it also cannot separate technical, germline and HLA origins (03 §2).
- *Repeats P1-P4?* It re-mines C2.
- *Feasible?* Yes.
- *Could establish:* a description only. Better left as non-inferential future work (F1/F2).

**O-E. Other motif geometries (gapped, anchored, longer, physicochemical).**
- *Value:* low marginal value. It keeps P4's assumption of a shared feature across the class and adds degrees of freedom.
- *Repeats P1-P4?* Largely a P4 variant.
- *Feasible?* Yes.
- *Could establish:* the same kind of evidence as P4, for other geometries.

**O-F. Class-specific dispersion.** Are positives more heterogeneous among themselves?
- *Value:* low to moderate. It is highly sensitive to composition and sharing structure. P3 already showed PP ≈ NN for exact sharing.
- *Repeats P1-P4?* Overlaps P3.
- *Could establish:* a global heterogeneity difference without localisation.

---

## 4. Recommended primary: H6, within-repertoire convergence

### 4.1 Statement
**Statement:** the per-repertoire amount of within-repertoire convergence differs between positive and negative repertoires. Within-repertoire convergence means junctions that belong to groups of similar junctions inside their own repertoire beyond the label-free expectation set by the same junctions' similarity to the other repertoires.
- **Unit:** the repertoire (n = 100; 50/50). Each repertoire gets one label-free score, or a small pre-declared set of score components (at most about 2-4).
- **Direction: two-sided.**
  - Antigen-driven convergence predicts more internal similarity (N1, N3, E4, N2).
  - Immunization, checkpoint blockade and ageing *reduced* similarity-network clustering in Madi et al. (N6).
  - The label's meaning is unknown.
- **Primary test label:** P5 (one test; reported in cross-cycle Holm over P1-P5).

### 4.2 Biological rationale
1. **Responses produce related clonotypes within one person.** Epitope-specific repertoires contain a clustered core of similar receptors plus dispersed outliers (E7). Specificity groups are defined by shared CDR3 motifs or global similarity (E6). GLIPH2 grouped 19,044 unique TCRβ from 58 Mtb-infected individuals by predicted specificity (N4) [EPMC].
2. **Enrichment must be judged against a background.**
   - Even unperturbed repertoires have a "non-trivial structure of the TCR similarity network", created by VDJ-rearrangement biases and public clonotypes.
   - ALICE and TCRNET detect "groups of homologous TCRs that are enriched in samples of interest" while controlling for these biases (N2; E4).
   - Here no generation model or Pgen is available (E3), so the expectation must be empirical. Using the other repertoires, label-free, is the analogue [HYP].
3. **Convergence as a repertoire-level state marker.**
   - TCR convergence was linked to antigen specificity more strongly than expansion and predicted immunotherapy response (N1).
   - Convergence and clonality independently predicted response to anti-CTLA-4 (N3).
   - Network features separated transgenic from control and pre-cancer from cancer mice (N7).
   - *Limitations:* N1 and N3 define convergence partly or wholly at nucleotide level (same amino acid, different DNA), which junction_aa cannot see. N6 and N7 use abundance and/or mice. These are precedents, not evidence for this dataset.
4. **HLA heterogeneity favours a statistic with no shared feature.**
   - Specificity groups typically share HLA alleles (E6).
   - 59.7% of SARS-CoV-2 meta-clonotypes were enriched in carriers of the restricting allele (E10).
   - Responses are MHC-conditioned (E2).
   - Case repertoires may therefore converge on *different* sequences. Only a within-repertoire, feature-agnostic score aggregates such signals.
5. **What H6 cannot see** [HYP]: label-associated clonotypes that are single per repertoire and unrelated to each other (E7 "dispersed outliers"). Without cross-repertoire identity, no n = 100 design can detect them.

### 4.3 Signal models Statistics should be able to simulate (shape only; methods are Statistics' choice)
Witness rate means the number of signal rows per carrier as a percentage of 25,000. Members may be novel private strings or, where stated, overlap existing shared strings. The grid should span 0.02-1% (5-250 rows); semi-synthetic benchmarks use 0.01-10% (O3, E12).

| ID | Shape | Prevalence across signal class | Geometry | Shared / private |
|---|---|---|---|---|
| SM1 | One repertoire-specific cluster per carrier (each carrier has its own seed) | 100%, 50%, 20% | global: same length, 1-2 central substitutions from the seed | private |
| SM2 | One repertoire-specific local motif per carrier | 100%, 50% | a central 4-5-mer at variable windows and lengths, exact or BLOSUM-degenerate (Cycle 2 implant shape, but with per-carrier seeds) | private |
| SM3 | HLA-restricted-like subset groups | G groups × k carriers (e.g., 5 × 10 and 10 × 5), all in one class | SM1 or SM2 shape with a group-level seed | private; variant with about 25% of members being existing intermediate-incidence strings near the seed |
| SM4 | Polyclonal multi-cluster response | 100%, 50% | c = 3-10 small clusters (2-5 members) per carrier at fixed total witness | private |
| SM5 | Reduction (two-sidedness check) | 100% | members of natural within-repertoire neighbour groups are replaced by unrelated pooled-background junctions (m rows) | any |
| SM0 | Reference: homogeneous whole-class motif (Cycle 2 S02/S04) | 100%, same seed | Cycle 2 shape | private |

**Confounder controls (no signal; they test what the score responds to):**
- **CC1:** the privateness shift of S15/S16 (m = 160, 320).
- **CC2:** error-like variants. Single-nucleotide-reachable 1-substitution variants of a repertoire's own junctions, at any position including the flanks, in star patterns around a few parents, m = 50-320 rows.
- **CC3:** a length/insertion shift in one class.
- **N0/N1 calibration:** random labels, and implants placed independently of the labels.

**Expected sensitivity profile** [HYP, for Statistics to quantify]:
- H6 should be relatively *more* sensitive than P4 to SM1, SM3 and SM4, and *less* sensitive to SM0.
- Because within-repertoire clusters need several members per carrier, H6 probably needs higher witness rates than P4's 0.02%.

### 4.4 Readings
- **Support (exploratory):** P5 ≤ 0.05 two-sided under whole-pipeline repertoire-label permutation. Direction is reported, not assumed.
  - "Within Cycle 3" and "after cross-cycle Holm" are reported separately (as in R2-2).
  - The result reads as an association between the label and within-repertoire similarity structure **of undetermined origin** unless the diagnostics in §4.5 point away from errors and composition. Even then it is not a claim of specificity or mechanism.
- **Weakens:** P5 > 0.05 where simulated power is at least 0.8 for a given SM scenario. That shape is then "less likely at the simulated parameters", in the same C-F7-type limited sense as before.
- **A null does NOT exclude:**
  - homogeneous class-wide signals (P4's domain);
  - single-witness or mutually dissimilar signal clonotypes;
  - clusters smaller than the simulated witness range;
  - V/J-, abundance-, alpha- or HLA-dependent signals;
  - "no disease-associated structure".
- **Diagnostics (pre-declared, descriptive, no inferential weight; interpreted only if P5 is positive):**
  - *Substitution spectrum:* the fraction of within-repertoire neighbour pairs whose differing residues are single-nucleotide-reachable. Errors are almost all reachable [BK, codon table].
  - *Position:* flank versus central differences. Errors are positionally unbiased; antigen-contact variation is concentrated centrally (E6).
  - *Topology:* star versus mesh.
  - *Strata:* private versus shared; under versus over 11 aa.
  - *Distribution shape:* a shift of the whole class versus a heavy tail in a subset of repertoires (a subset tail fits SM3).

### 4.5 Confounders and alternative explanations
1. **Technical substitution errors.**
   - Sequencing errors "may create artifacts resembling TCR convergence", and convergence frequency differed by platform (N3). PCR and sequencing errors compromise repertoire profiling (N5).
   - A label-aligned batch or platform would yield P5 > 0 with no biology. Nothing in junction_aa can exclude this; the §4.4 diagnostics can only make it less or more plausible.
   - The negligible duplication [AUDIT] says nothing about upstream error correction.
2. **Generation-driven neighbour density and publicness.**
   - Public, high-Pgen sequences are network hubs (N6; E3; N2). The LOO expectation controls for this at the level of each junction.
   - *Residual risk:* the LOO reference pools both classes. If the classes differ in composition (C2, B0), the expectation is slightly mis-set in opposite directions for each class, so composition can leak into the score. CC1 and CC3 quantify this leakage.
3. **Composition sentinels.**
   - **B0:** positives are about 0.0065 more private. Novel private signal members would *also* raise the private fraction, so B0 is both a possible consequence and a possible confounder. It must not act as a veto.
   - **C2:** flank/length composition. It would act through flank-position neighbours, which the positional diagnostic shows.
   - **P3:** symmetric homophily. Strong sharing partners raise a repertoire's expected neighbour counts.
   - *Requirement:* report the label-free correlations of the score with private fraction, mean length, the C2 PCs and the number of strong partners. Any covariate-adjusted P5 only conditions the reading. The C-F5 lesson applies: label-covariate alignment deflates adjusted tests.
4. **Age, thymic output, HLA and germline.**
   - Network clustering is reduced with ageing and promoted by MHC-mediated selection (N6).
   - Diversity changes with age (L1).
   - MHC genotype biases TCR usage (L6).
   - A label aligned with age or HLA would produce a real but non-disease-specific association.
5. **Clonal expansion.** It matters only if rows were sampled in proportion to clone size, which is unknown. Expansion plus errors produces star clusters (CC2).
6. **Construction.** If the data are semi-synthetic, signals shared across the class are partly absorbed by the LOO reference and per-carrier signals are seen. H6 therefore says something about the *shape* of any implanted signal, not about whether it is biological.
7. **Chance and adaptive selection** (§4.7).

### 4.6 Design requirements (not methods)
1. **Label-free score.** The score must use no label at any step: neighbour definition, radius or k, thresholds, LOO reference, aggregation.
   - Label permutation of the fixed score vector then *is* whole-pipeline permutation.
   - Never use a class-specific reference; that would make the score label-dependent.
2. **Freeze before labels.** All choices are fixed and code-frozen before real labels are touched. Tuning uses label-free simulation or random labels only, and every variant tried is logged.
3. **Components.** At most about 2-4 pre-declared components; the two GLIPH-type geometries, global and local (E6), are the biologically motivated pair.
   - Use a single-step minP.
   - The test is two-sided.
4. **Go/no-go gate (decided before real labels).** If either condition below holds, do not run the real-label test and fall back to O-A, reporting the simulation as a characterisation of the blind spot:
   - calibration fails (N0 rejection rate outside MC error); or
   - power stays below about 0.5 for SM1, SM3 and SM4 even at 1% witness.
5. **Scope.** Include junctions under 11 aa and both private and shared junctions; these were blind spots before. The handling of non-canonical junctions is pre-declared. Any stratification is descriptive only.
6. **Pre-declared reading rules** for:
   - P5 alone;
   - P5 with strong covariate correlation ("not separable from privateness/flank-length composition");
   - each diagnostic pattern.
   No secondary p value is a finding (C-F8).
7. **Candidates.** No sequence list is interpreted unless P5 ≤ 0.05; even then, candidates are hypotheses only, with no external database queries.
8. **Cost.** Statistics times one complete label-free unit plus one simulation replicate before committing. Neighbour counting over 2.5M rows is expected to take minutes [HYP]. Permutation of 100 labels is negligible.
9. **Reporting.** Report P5 with its MC CI, cross-cycle Holm over P1-P5, the Cycle 3 adaptive-selection declaration, and the explicit statement "exploratory; same previously explored data; no independent validation".

### 4.7 Declaration: how Cycles 1-2 influenced this choice
- **The hypothesis class was chosen after seeing all Cycle 1-2 results.** Specifically:
  - the P1, P2 and P4 nulls;
  - P4's prevalence-bounded power for subset signals (S08-S12);
  - the D17 §E blind-spot list;
  - my D19 blind-spot table.
- **The confounder design (CC1-CC3, covariate reporting) was shaped by P3, B0 and C2.**
- **The two-sided direction is not derived from any observed sign.**
- **No Cycle 1-2 candidate feature or sequence is reused.**
- **Not checkable:** the available record contains no within-repertoire similarity analysis (audit, Cycle 1-2 reports). However, the protocol states all 100 repertoires were explored previously, so it is not known whether similar analyses were done historically.
- **Status:** H6 is adaptive exploration on the same data. Even a positive P5 is hypothesis-generating only.

### 4.8 Companion
**None is essential.** The §4.4 diagnostics are descriptive and carry no test. An extra real-label test (for example O-C) would add multiplicity for overlapping coverage.

---

## 5. Uncertainties
- **Realistic witness rates are unknown.** It is not known whether real within-person clusters reach the simulated detectable range at 25,000 unique rows without abundance [HYP]. The convergence precedents (N1, N3, N6) rely on nucleotide data or abundance.
- **Errors cannot be separated from convergence.** Without nucleotide sequence, UMIs or batch metadata, technical errors versus convergence cannot be resolved; the diagnostics are suggestive only.
- **The LOO reference is imperfect.** It is an empirical stand-in for a generation model and pools both classes (§4.5.2).
- **The label and data origin are unknown (R2-12).**

---

## 6. References

### [EPMC-D20] Retrieved in this delegation (abstract level)
- **N1.** Pan M, Li B (2022). T cell receptor convergence is an indicator of antigen-specific T cell response in cancer immunotherapies. eLife. PMID 36350695; PMCID PMC9683788; DOI 10.7554/elife.81952.
  - Finding: convergence (same amino acid, different DNA) is more strongly linked to antigen specificity than expansion, and predicts response.
  - Use: rationale for convergence as a state marker.
  - Caveat: nucleotide-based definition.
- **N2.** Pogorelyy MV, Shugay M (2019). A framework for annotation of antigen specificities in high-throughput T-cell repertoire sequencing studies. Front Immunol. PMID 31616409; PMCID PMC6775185; DOI 10.3389/fimmu.2019.02159.
  - Finding: there is a non-trivial similarity-network structure from VDJ biases. ALICE and TCRNET detect homologous groups enriched in samples. The paper discusses HLA restriction and the shortcomings of clustering.
  - Use: background-referenced enrichment; confounder 2.
- **N3.** Looney TJ, Topacio-Hall D, Lowman G, et al., Zhang L (2019). TCR convergence in individuals treated with immune checkpoint inhibition for cancer. Front Immunol. PMID 31993050; PMCID PMC6962348; DOI 10.3389/fimmu.2019.02985.
  - Finding: substitution errors mimic convergence, and convergence differs by platform; convergence and clonality independently predicted response.
  - Use: confounder 1 and state-marker precedent.
- **N4.** Huang H, Wang C, Rubelt F, Scriba TJ, Davis MM (2020). Analyzing the Mycobacterium tuberculosis immune response by T-cell receptor clustering with GLIPH2 and genome-wide antigen screening. Nat Biotechnol. PMID 32341563; PMCID PMC7541396; DOI 10.1038/s41587-020-0505-4.
  - Finding: specificity clustering of 19,044 TCRβ from 58 individuals.
  - Use: rationale point 1.
- **N5.** Shugay M, Britanova OV, Merzlyak EM, et al., Chudakov DM (2014). Towards error-free profiling of immune repertoires. Nat Methods. PMID 24793455; DOI 10.1038/nmeth.2960.
  - Finding: PCR and sequencing errors substantially compromise repertoire profiling (MIGEC).
  - Use: confounder 1.
- **N6.** Madi A, Poran A, Shifrut E, et al., Friedman N (2017). T cell receptor repertoires of mice and humans are clustered in similarity networks around conserved public CDR3 sequences. eLife. PMID 28731407; PMCID PMC5553937; DOI 10.7554/elife.22057.
  - Finding: abundant CDR3β cluster in similarity networks and public sequences are central. Networks are promoted by MHC selection and reduced after immunization, checkpoint blockade or ageing.
  - Use: two-sidedness; confounders 2 and 4.
- **N7.** Priel A, Gordin M, Philip H, Zilberberg A, Efroni S (2018). Network representation of T-cell repertoire: a novel tool to analyze immune response to cancer formation. Front Immunol. PMID 30619277; PMCID PMC6297828; DOI 10.3389/fimmu.2018.02913.
  - Finding: edit-distance network features separated mouse phenotypes.
  - Use: weak precedent only (mouse, small study, validation unclear).

### [EPMC-prior] Retrieved earlier (identifiers as recorded in 01/02/03; not re-retrieved)
- E2 DeWitt 2018, PMID 30152754.
- E3 Elhanati 2018, PMID 29944757.
- E4 Pogorelyy 2019, PMID 31194732.
- E6 Glanville 2017, PMID 28636589.
- E7 Dash 2017, PMID 28636592.
- E10 Mayer-Blackwell 2021, PMID 34845983.
- E12 Kanduri 2022, PMID 35639633.
- L1 Britanova 2014, PMID 24510963.
- L6 Sharon 2016, PMID 27479906.

### [OFFLINE]
- O3 Widrich et al. 2020: witness-rate designs. Cited as read in D2/D9; not re-read.

### [BK] Unverified
- Single-nucleotide reachability of amino-acid substitutions as an error signature.
- The detailed TCRNET/ALICE statistics beyond the N2/E4 abstracts.
- The GLIPH "local/global" terminology beyond E6's abstract-level description.
