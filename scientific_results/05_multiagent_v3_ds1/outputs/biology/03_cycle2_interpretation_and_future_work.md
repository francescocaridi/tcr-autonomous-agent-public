# 03 Cycle 2 interpretation and future work (Biology, Delegation D19)

Author role: tcr-ma-biology. Date: 2026-11-28. Input to the final synthesis. No analyses were run or requested.

**Inputs read:**
- protocol v3 and background v1;
- the D17 review (all);
- Cycle 2 report §3-5 and §9;
- Cycle 2 preregistration §2-3 and R2-5;
- my 02 report;
- O1 lines 546-625.

**Not accessed:** data, holdout, historical runs.

**Evidence labels:**
- [RES]: reviewed Cycle 1/2 results.
- [EPMC-D19]: retrieved in this delegation, read at abstract level.
- [EPMC-prior]: retrieved earlier in this investigation (D2/D9), abstract level.
- [OFFLINE]: offline reference.
- [BK]: background knowledge, not retrieved, unverified.
- [HYP]: Biology hypothesis.

---

## 1. Biological reading of the H2' null

**What the null makes less likely** [RES]
- P4 = 0.2207.
- Simulated power was 0.80-1.00 only for one specific signal shape:
  - one contiguous, position-free central 3-5-mer (exact or degenerate);
  - carried by all 50 members of one class;
  - at 0.02-0.05% witness rate;
  - in junctions forced to stay private.
- At 0.008% witness, power was 0.30-0.70.
- [HYP] This makes a homogeneous "one motif in every case" signal less likely. Most natural antigen-driven TCRβ responses are not expected to have that shape.

**Plausible signal classes the design could not see** [HYP; basis cited]

| Signal class | Biological basis | Design blind spot |
|---|---|---|
| HLA-restricted subset signals | Specificity groups typically share HLA alleles (E6). 59.7% of SARS-CoV-2 meta-clonotypes were enriched in carriers of the restricting allele (E10). Exposure imprints are MHC-conditioned (E2). | Power was simulated for whole-class prevalence only. k-mers present in fewer than 10 repertoires were filtered out. |
| Polyclonal multi-motif responses | Epitope-specific repertoires are a clustered core plus dispersed outliers (E7). Diseases typically involve several epitopes. | The max and top-25 statistics were never shown to aggregate many weak motifs. |
| Signals in shared junctions | Exposure-associated public TCRβ sets, e.g. CMV (E1) | P4 used private junctions only. Cycle 1 exact tests had little power at incidence 2-5. |
| V/J-, CDR1/2- or alpha-dependent signals | CDR1/2 are V-encoded MHC contacts (background §2). MHC polymorphisms bias TRBV usage via contact residues (L6). Meta-clonotypes use V-gene loops (E10). Paired-chain features (E7). | No V/J or alpha data. The central-region rule removed the V/J-encoded flanks by design. |
| Abundance-dependent signals | Expanded convergent clusters mark ongoing responses (E4). Large clones persist for years (L3). | No usable abundance. |
| Other motif geometries | Gapped, position-anchored, longer or physicochemical-profile motifs; junctions shorter than 11 aa | Only position-free contiguous k-mers in junctions of at least 11 aa were tested. |

**Consequence** [HYP]
- The H2' null is compatible with a disease-associated β-chain signal that is HLA-heterogeneous, polyclonal, carried by shared or expanded clones, or dependent on V-gene or alpha context.
- It is equally compatible with no such signal. These data cannot separate the two.
- The null does not support "no disease-associated TCR structure".
- Descriptive note: the only nominal sequence-composition sentinel (C2) lies in the region P4 excluded by design. That region (flanks and length) is where germline, HLA and technical V/J effects act.

---

## 2. The nominal composition pattern: competing hypotheses only

**Status** [RES]. Three components, all unadjusted, mutually dependent, and computed on previously explored data. None is a finding.

| Component | Result | Note |
|---|---|---|
| P3 rare-sharing homophily | p 0.045, MC CI [0.032, 0.059] | Symmetric: PP ≈ NN > PN |
| B0 private fraction | +0.0065 in positives, p 0.029 | Compatible range is roughly 20-300 of 25,000 rows |
| C2 flank/length | p 0.0152 | Carried by one unidentified column |

ρ_Z is not used here (Reviewer Finding 4).

**Explanation 0: chance.** It remains on the list.
- The random-label rehearsal produced three nominal descriptors.
- The null sentinel rates were 0.055-0.058.
- No joint null probability of this pattern was computed.

**Junction anatomy behind all explanations** [BK; E3]
- junction_aa starts at the V-encoded conserved Cys. The next residues are mostly V-encoded, modified by trimming and N/P additions.
- The last roughly 4 residues, ending in Phe/Trp, are mostly J-encoded.
- The 8 C2 flank positions are therefore largely a TRBV/TRBJ usage-and-trimming readout.
- Length reflects TdT insertions, trimming and J choice.
- Generation probability falls with insertion load, and publicness tracks generation probability (E3).
- Consequently, any process that shifts insertion load or V/J usage couples privateness to flank/length composition.

| Explanation | Mechanism / literature | Predicted privateness | Predicted flank/length | Predicted sharing |
|---|---|---|---|---|
| Germline TRB variation | Undocumented TRBV polymorphisms. A TRBD2 SNP is associated with "dramatic changes in the expressed repertoire" (L5). | Indirect, via V/J/D-specific generation probability | A few V- or J-proxy columns, possibly bimodal across repertoires (genotype groups) | Symmetric homophily if genotype or ancestry is label-aligned |
| HLA background | MHC variants bias TRBV usage, and several are autoimmune-linked (L6). HLA leaves an imprint on shared TCRβ (E1, E2). | Ambiguous | V-proxy columns | Symmetric homophily among HLA-similar donors; compatible with P3's direction |
| Age / thymic output | Diversity, naive fraction and public-clonotype abundance decline with age (L1). Low-insertion fetal clones underlie the public repertoire and decay slowly (L2). Repertoires diverge during life (L3). | Older class more private | Longer junctions; fewer germline-intact flank residues | Loss of low-insertion shared sequences in the older class |
| CMV / exposure as the label | CMV-associated public TCRβ (E1). CMV/EBV clones persist lifelong (L3). | If anything, more one-class sharing, not more privateness | Small | PP > NN ≈ PN. The observed pattern goes the other way on both counts. |
| CMV as an unbalanced confounder | Memory inflation [BK] | Unclear under unique-row sampling | Memory-type CDR3 features [BK] | Unclear |
| Clonal expansion vs naive diversity | Expansions reduce diversity (L1) | Duplication is negligible, so expansion is invisible unless upstream sampling was clone-size-weighted (unknown). Only a naive/memory composition shift could act. | Subset-dependent [BK] | Non-specific |
| Technical batch / processing | Nine TCR-seq methods on one sample showed large systematic biases. RACE and multiplex PCR diverged, low input distorted repertoires, and rare-clone sensitivity differed (L4). Protocol dominated V/J variation, and run-level shifts persisted despite QC (O1). | Error-derived private variants; differences in depth or filtering | Primer-driven V/J (flank) shifts | Symmetric homophily if batches are label-aligned. Within-run cross-sample contamination could create overdispersed incidence-2 sharing [HYP]. |
| Non-independent samples | Repeat or related donors share more sequences [BK] | None | None | Overdispersed pairwise sharing; homophily if pairs share a label |
| Dataset construction | Implant benchmarks use 0.01-10% witness rates (O3, E12) | Added novel sequences raise privateness | Shift if the implant generator differs from the background in length or V/J | Implants alone do not predict homophily. Different class source pools would. |

**Coherence with the observed directions** [HYP; a reading, not evidence]
- Symmetric homophily plus a flank shift fits label-aligned population, genetic or technical structure better than a one-class exposure. Population/genetic means HLA or germline; technical means batch or source pool.
- More-private positives fit several explanations: age, an error-prone or deeper batch, added novel sequences, or higher-diversity repertoires.
- A simple CMV-as-label reading predicts the opposite direction.
- The one simulated privateness mechanism (a central substitution) barely moved C2. Insertion, V/J, age or processing mechanisms would couple the two far more strongly (Reviewer §C). A privateness origin for C2 is therefore neither supported nor excluded.

**What junction_aa alone cannot distinguish**
- None of these explanations can be separated from the others, chance included.
- Every one predicts a small, label-aligned flank/length shift with some privateness or sharing change, and the data contain no covariates.
- In-data checks could make some explanations less plausible but could not confirm any:
  - which C2 column carries the max (V-proxy, J-proxy or length);
  - whether the excess private junctions are one-substitution neighbours of shared ones;
  - whether flank features are bimodal across repertoires.

  These would be post hoc on the same data, so they are listed as future work, not requested.

**Data that would distinguish the explanations**

| Explanation | Data needed |
|---|---|
| Germline | V/J calls and nucleotide reads for genotype inference (L5); ancestry |
| HLA | HLA typing |
| Age | Age; nucleotide CDR3 for insertion counts and Pgen |
| CMV | CMV serostatus |
| Expansion | UMI/template abundance; sorted naive/memory subsets |
| Batch | Run, protocol, depth and pipeline metadata |
| Independence | Donor and timepoint identity |
| Construction | Provenance documentation |

---

## 3. Future investigations (not executed here)

**F1. Independent confirmation**
- Design: preregister a directional B0 (positives more private) and a C2 restricted to pre-declared V-proxy, J-proxy and length column families. Run once on an independent cohort, or under a new holdout-specific protocol.
- Reading:
  - Failure to replicate makes chance the leading explanation.
  - Replication establishes a composition-level difference, but not its origin (go to F2).

**F2. Covariate-resolved analysis**
- Data: batch/run, protocol, depth, age, sex, CMV, HLA and V/J calls.
- Design: batch-stratified permutation plus covariate adjustment.
- Reading:
  - Pattern vanishes within batch: technical.
  - Pattern absorbed by age or insertion load: thymic/age.
  - Pattern tracks HLA or TRB genotype regardless of label: genetic background. That is a real association but not disease-specific TCR biology.
  - Pattern persists in every stratum and concentrates in specific V/J usage replicated across batches: a candidate disease-associated V/J usage, still requiring F4.

**F3. Mechanistic decomposition of privateness**
- Design: with nucleotide CDR3 and V/J, compute Pgen (E3) and insertion counts. Ask whether one class's excess private sequences are:
  1. globally lower-Pgen and higher-insertion (age/TdT; composition-level);
  2. near-variants of shared sequences (error; technical);
  3. atypical under the cohort's own generation model (construction or added sequences);
  4. concentrated in V/J- or motif-defined convergent groups (selection; disease-compatible).
- Pair this with simulations of these realistic privateness mechanisms (Reviewer E.3), so that C2/B0-type sentinels become mechanistically interpretable.

**F4. Designs powered for heterogeneous, HLA-restricted signals**
- Design: larger HLA-typed cohorts with abundance and V genes, ideally paired chains. Within HLA strata, apply generation-aware convergence (E4; TRIASSIC-type, O1) and V-aware meta-clonotypes (E10).
- Reading:
  - Disease-specific: case-enriched convergent clusters within HLA strata, replicated, and absent in HLA-matched controls.
  - Composition-level: differences that track HLA or V usage regardless of case status.

---

## 4. Uncertainties
- The label meaning and data origin are unknown, so biology cannot be separated from construction (R2-12).
- L1-L3 rest on deep, UMI-normalised, abundance-based sequencing in healthy donors. Extrapolating them to 25,000 unique rows without abundance is [HYP].
- All literature was read at abstract level.
- The title-phrase searches verify chosen topics. They are not a systematic survey and may miss contradictory evidence.

---

## 5. Literature log

| # | Query (verbatim) | Status | Used |
|---|---|---|---|
| 1 | `(TITLE:"persisting fetal clonotypes" OR TITLE:"from cord blood to centenarians" OR TITLE:"age-related decrease in TCR repertoire diversity") AND SRC:MED` | Success, 3 hits | 3 (L1-L3) |
| 2a | `(TITLE:"MHC proteins is associated with T cell receptor expression biases" OR TITLE:"benchmarking of T cell receptor repertoire profiling methods" OR TITLE:"T cell receptor beta germline variability" OR TITLE:"infer genetic loci determining V(D)J recombination probabilities") AND SRC:MED` | Rejected by the tool's input validation (longer than 160 characters). Not executed; not a gateway failure. | 0 |
| 2b | `(TITLE:"T cell receptor expression biases" OR TITLE:"repertoire profiling methods reveals" OR TITLE:"beta germline variability") AND SRC:MED` | Success, 3 hits | 3 (L4-L6) |

- No sequences, identifiers or results were sent.
- The tool returned null journal fields. The journals below are inferred from DOI prefixes.

### References

**[EPMC-D19] Retrieved in this delegation**
- **L1.** Britanova OV, Putintseva EV, Shugay M, et al., Chudakov DM (2014). Age-related decrease in TCR repertoire diversity measured with deep and normalized sequence profiling. J Immunol. PMID 24510963; DOI 10.4049/jimmunol.1302064.
- **L2.** Pogorelyy MV, Elhanati Y, Marcou Q, et al., Walczak AM (2017). Persisting fetal clonotypes influence the structure and overlap of adult human T cell receptor repertoires. PLoS Comput Biol. PMID 28683116; PMCID PMC5500008; DOI 10.1371/journal.pcbi.1005572. This corrects the unverified "Pogorelyy 2018" citation in my 02 report.
- **L3.** Britanova OV, Shugay M, Merzlyak EM, et al., Chudakov DM (2016). Dynamics of individual T cell repertoires: from cord blood to centenarians. J Immunol. PMID 27183615; DOI 10.4049/jimmunol.1600005.
- **L4.** Barennes P, Quiniou V, Shugay M, et al., Mariotti-Ferrandiz E (2021). Benchmarking of T cell receptor repertoire profiling methods reveals large systematic biases. Nat Biotechnol. PMID 32895550; DOI 10.1038/s41587-020-0656-3.
- **L5.** Omer A, Peres A, Rodriguez OL, et al., Yaari G (2022). T cell receptor beta germline variability is revealed by inference from repertoire data. Genome Med. PMID 34991709; PMCID PMC8740489; DOI 10.1186/s13073-021-01008-4.
- **L6.** Sharon E, Sibener LV, Battle A, Fraser HB, Garcia KC, Pritchard JK (2016). Genetic variation in MHC proteins is associated with T cell receptor expression biases. Nat Genet. PMID 27479906; PMCID PMC5010864; DOI 10.1038/ng.3625.

**[EPMC-prior] Retrieved earlier in this investigation (D2/D9); not re-retrieved**
- E1. Emerson 2017, Nat Genet, PMID 28369038.
- E2. DeWitt 2018, eLife, PMID 30152754.
- E3. Elhanati 2018, Immunol Rev, PMID 29944757.
- E4. Pogorelyy 2019, PLoS Biol, PMID 31194732.
- E6. Glanville 2017, Nature, PMID 28636589.
- E7. Dash 2017, Nature, PMID 28636592.
- E10. Mayer-Blackwell 2021, eLife, PMID 34845983.
- E12. Kanduri 2022, GigaScience, PMID 35639633.

**[OFFLINE]**
- O1. Vandoren et al. (2026), Immunol Rev. §3.3 and the protocol/batch paragraph (lines 546-625) were re-read here.
- O3. Widrich et al. (2020), NeurIPS. Witness-rate design as read in D9; not re-read.

**[BK] Not retrieved; unverified**
- Residue-level V/D/J anatomy of the junction.
- Russell et al. (2022), germline loci and recombination.
- Memory inflation and memory-type CDR3 features.
- Sequence sharing in related or repeat donors.
- Cross-sample contamination.
