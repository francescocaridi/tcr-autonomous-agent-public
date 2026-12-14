# 05 Cycle 4 hypothesis and literature (Biology, Delegation D25, V3 Continuation 5; final authorised cycle)

Author role: tcr-ma-biology. Date: 2026-11-29. Same ongoing V3 investigation (original run 20261127T152217Z_ma_scientific_4509). No analyses were run and no data files were opened.

**Inputs read:**
- protocol v3; background v1;
- D23 review (all; §2 F3, F5, F6 and §5 in detail);
- the researcher's Cycle 3 closure note (researcher-supplied, not an agent output);
- the Cycle 3 results report (all, including §0, §3, §5.3, §8 and §11);
- my 01 report (§4), 02 report (§1-2.5), 03 report (all) and 04 report (all);
- D17 review §4 and §E;
- data audit report (grep for the rare-sharing structure lines only).

**Not accessed:** repertoire files, label vectors, the reserved holdout, other historical run directories. No sequences, identifiers or results were sent to any external service.

**Evidence labels:**
- [EPMC-D25]: retrieved in this delegation, read at abstract level only.
- [EPMC-prior]: retrieved earlier in this investigation (D2/D9/D19/D20), not re-read.
- [OFFLINE]: offline reference.
- [BK]: unverified background knowledge.
- [RES]: reviewed results of Cycles 1-3.
- [RES-ext]: the researcher's F9 decomposition (external, descriptive, unreviewed).
- [HYP]: Biology reasoning.

---

## 1. Literature log (3 of a maximum of 3 queries; all succeeded; no gateway failures)

| # | Query (verbatim) | Motivating question | Status | Used |
|---|---|---|---|---|
| Q1 | `(TITLE:"TCR clustering" OR TITLE:"TCR clusters" OR TITLE:"meta-clonotypes") AND (TITLE:"disease" OR TITLE:"classification" OR TITLE:"biomarker")` | Does pooling near-identical TCRs across individuals (families or meta-clonotypes) detect exposure or disease structure that exact matching misses? This bears on D23's "shared-member clusters" blind spot. | Success, 4 hits (2 are a correction and a preprint) | M1, M2 |
| Q2 | `(TITLE:"HLA" OR TITLE:"MHC") AND TITLE:"T cell receptor" AND (TITLE:"hypervariable" OR TITLE:"sharing" OR TITLE:"repertoire overlap")` | Is pairwise TCRβ sharing between unrelated people structured by HLA, age or exposure? If so, any cross-repertoire test inherits population structure, and the P3/B0 directions need re-reading. | Success, 2 hits (1 preprint duplicate) | M3 |
| Q3 | `(TITLE:"restrict the hypervariable region" OR (TITLE:"HLA" AND TITLE:"CDR3")) AND SRC:MED` | Does HLA background shift CDR3 amino-acid composition and length? If so, one population axis could link sharing structure to C2-type composition. | Success, 6 hits | M4, M5 (others not relevant) |

**Limitations:**
- Title-phrase queries check chosen topics; they are not a systematic survey and may miss contradictory work.
- The tool returned null journal fields, so journals are inferred from DOI prefixes.
- The offline references were not re-read. O1 lines 565-575 are cited only as D23 quoted them.

**What the literature contributed** (details and caveats in §7):
- **M1/M2.** Family-level features detect cross-individual signal more often than exact matches. This motivates option O4-B.
- **M3-M5.** HLA shapes pairwise sharing, CDR3 composition and CDR3 length, and exposure (CMV) *reduced* sharing. This shapes the confounder gate in §4.6. It also corrects my D19 reading of the P3/B0 directions (§3, O4-F).

---

## 2. Evidence state: what the five nulls cover [RES]

| Test (p; Holm m=5) | Question / feature space | Shapes with simulated power (as reviewed) | Explicitly not covered |
|---|---|---|---|
| P1 (0.333) | Exact strings; class-differential incidence; out-of-fold burden | About 30-100 class-exclusive exact sequences at about 16% within-class prevalence (0.02-0.06% witness), and large prevalence shifts of near-ubiquitous strings | Private strings (about 79% of rows); incidence 2-5; near-variants |
| P2 (0.1375) | The same exact-string space, aggregated by truncated product | As P1 | As P1 |
| P3 (0.045; MC CI [0.032, 0.059]) | Pairwise exact rare-sharing homophily; symmetric, PP ≈ NN > PN | Global label alignment of the sharing structure | Sparse signals; which sequences are involved; origin |
| P4 (0.2207) | Class-wide central 3-5-mers (exact and reduced alphabet) in private junctions of at least 11 aa; max/top-25 statistic | A homogeneous whole-class motif: 0.80-1.00 at 0.02-0.05% witness (30 replicates, optimistic) | 0.008% witness (0.30-0.70); subset and multi-motif signals (0.10-0.37); shared junctions; junctions under 11 aa; flanks; gapped motifs |
| P5 (0.1499) | Within-repertoire Hamming-1 and exact 5-mer link excess against a pooled LOO expectation | Novel **private** per-carrier clusters: 50 carriers at ≥ 0.04%, 25 at ≥ 0.1%, 10 at ≥ 0.4%; multi-cluster signals in ≥ 25 carriers at ≥ 0.1%; exact per-carrier 5-mer in 50 carriers at ≥ 0.1%; group-seeded subsets 0.95 / 0.83 | ≤ 0.02% witness; 10 carriers below 0.4%; **clusters with cross-repertoire neighbours (F5)**; **degenerate motifs (F6)**; SM2 in 25 carriers (0.60); SM3 10×5 at 0.04% (0.18) |
| Sentinels | Cycle 1 H4 (dense composition): null. C2 flank/length 0.0152 and B0 private fraction +0.0065 (0.029): nominal, unadjusted, mutually dependent | – | Origin unknown. The same data cannot confirm them. |

**Not covered by any cycle:**
- cross-individual near-identity families that include shared or public members, at subset prevalence;
- degenerate per-carrier motifs;
- signals at ≤ 0.02% witness;
- single or mutually dissimilar clonotypes;
- V/J-, abundance-, alpha- or HLA-dependent signals;
- other motif geometries and flank-region signals.

**[RES-ext], descriptive only:**
- Essentially all of mean g_tail came from junctions with no Hamming-1 neighbour in any other repertoire (X = 0). This is consistent with D23 F3/F5: P5's g components were effectively blind to junctions that have cross-repertoire neighbours.
- l5_tail came about 98% from X > 0, but those junctions were scored against a pooled LOO expectation that absorbs structure shared across carriers.
- I use this only to locate the blind spot, never for direction.

---

## 3. Candidate Cycle 4 options

**Multiplicity applying to every new test:** any new primary P6 joins cumulative Holm with m = 6. Because P3 × 6 = 0.27, a rejection anywhere in the family now requires **P6 ≤ 0.05/6 ≈ 0.0083**. A P6 between 0.0083 and 0.05 would be one more nominal, within-cycle result on explored data. That reduces the value of a positive outcome; the value of a null is unchanged, since nulls are read within cycle at α = 0.05 as for P4/P5.

### O4-A. No new real-label test: label-free characterisation only
**A1, core: post-observation scope calibration of the frozen P5.** Estimate the power of the frozen Cycle 3 code, unchanged and run on random labels only, under the shapes D23 F5/F6 named as unsimulated (the SM-F1-F4 scenarios and CC3 in §4.4).
- *Rationale:* D23 F5/F6 and §5 future-work item 3. Power is a property of the test under stated alternatives and needs no labels. It can turn "uninformative about" into measured power, or into a confirmed blind spot.
- *Label:* post hoc. It does not alter P5 or R3-3.

**A2, optional: label-free description of the latent sharing structure.**
- *Questions:* is it discrete (block- or batch-like) or continuous? Do its axes co-vary with composition summaries (length, flank PCs, private fraction)?
- *Rationale:* HLA sharing increases pairwise TCRβ overlap (M3). HLA alleles shift CDR3 amino-acid composition (M4) and length profiles (M5). A single population axis linking sharing and composition is therefore plausible [HYP].
- *Restriction:* A2 must **not** be cross-tabulated with labels in this experiment, because that would re-mine P3/C2/B0.

**Assessment:**
- *Non-redundancy:* no label test. A1 adds information about the existing nulls.
- *Confounders:* not applicable.
- *Multiplicity:* none; Holm stays at m = 5 (minimum adjusted p 0.225).
- *Feasibility:* high; reuses frozen, hash-verified code (F9 closed by the researcher).
- *Could not:* add label evidence.

### O4-B. H7: cross-repertoire near-identity family occupancy, shared members included (recommended as a *gated* primary; §4)
**Question:** aggregated over label-free families of near-identical junctions, are families occupied unequally by the two classes? A family may contain private, rare and public strings.

**Rationale:**
- Meta-clonotypes (groups of biochemically similar TCRs) were "more frequently detected in bulk repertoires compared to exact amino acid matches" (M1).
- Cluster-level querying separated disease cohorts (M2).
- Convergent responses around generation-favoured sequences have members in other repertoires (D23 F5, citing O1). This is precisely the shape P5's LOO expectation absorbs.
- HLA restriction (M1: 59.7% of meta-clonotypes were enriched in carriers of the restricting allele) implies subset prevalence. So the aggregation must pool families each present in only part of one class.
- This is the never-tested "families" arm of my Cycle 1 H2. Cycle 2 kept only the private-motif arm (H2').

**Non-redundancy:**
- *P1/P2:* those require identity. H7 pools near-variants and adds detection only for convergent families.
- *P4:* that was private-only, class-wide, local k-mers. H7 includes shared members, uses global geometry and allows subset prevalence.
- *P5:* that was within-repertoire, and cross-repertoire neighbours were absorbed. H7 is the complement by construction.
- *P3:* both depend on cross-repertoire structure, so overlap through population structure is expected. The CC-POP gate (§4.6) addresses this.
- *C2/B0:* H7 is not a composition summary, but it can respond to composition. The CC1/CC3 gate addresses this.

**Expected signal shapes:** families seeded on existing intermediate- or high-incidence junctions, occupied in a fraction or subset of one class; or depletion of occupancy in one class.

**Principal confounders:**
1. **Population structure.** Label-aligned HLA, ancestry or batch structure (M3-M5; audit dispersion 29.3, 38 residual eigenvalues; nominal P3).
2. **Privateness.** B0 means fewer shared rows in positives, which tilts occupancy towards negatives.
3. **Length/insertion composition.**
4. **Generation-favoured hubs.** These are near-ubiquitous and noisy.
5. **Cross-sample contamination within label-aligned runs** [HYP].
6. **Construction.**

**Multiplicity:** P6 at m = 6.

**Feasibility:** likely. The Hamming-1 masked-key index from Cycle 3 already yields cross-repertoire neighbour counts (X). If the statistic uses a fixed occupancy matrix, permutation reduces to sparse products [HYP]. Statistics must time this.

**Prior expectation [HYP]:** modest power at n = 100. Specificity against population structure is the main risk (§4.6).

### O4-C. Degenerate within-repertoire convergence (P5 with substitution-class neighbourhoods)
- *Rationale:* F6; GLIPH-type motifs tolerate conservative substitutions (E6 [EPMC-prior]).
- *Non-redundancy:* low. It belongs to the same score family as P5, with the same LOO absorption; it is essentially a metric change, i.e. the "superficial parameter change" the brief warns against.
- *Confounders:* substitution-class neighbourhoods raise background density, and they track amino-acid composition, so they are more exposed to C2-type shifts [HYP].
- *Multiplicity:* P6.
- *Verdict:* not primary. A1 answers the prior question: does the frozen P5 already detect degenerate per-carrier motifs (SM-F4)?

### O4-D. Subset carrier-exclusivity on exact or k-mer features (my earlier O-C)
- *Assessment:* it re-aggregates the P1/P2/P4 feature tables, which is a forking-paths risk. Power is prevalence-bounded: a 10/0 split gives a per-feature p of about 6e-4 against roughly 1e5 features. The aggregate null is dominated by overdispersed sharing.
- *Verdict:* reject.

### O4-E. Other motif geometries (gapped, position-anchored, junctions under 11 aa)
- *Assessment:* a P4 variant that keeps the shared-feature assumption and adds degrees of freedom. Reduced-alphabet 3-5-mers already partly capture single-gap motifs, at diluted per-feature witness [HYP].
- *Verdict:* reject.

### O4-F. Re-mining the composition pattern
This covers a C2 column hunt, B0 decomposition, the g_tail strata and c2_pc3, and the label alignment of latent structure (a P3 redo).
- **It cannot confirm a nominal sentinel on the same data** (D23 §5).
- **Origin is not resolvable without metadata.** M3-M5 show that HLA, germline, age and exposure all act on sharing, composition and length.
- **Correction to my D19 reading:**
  - Johnson et al. found that shared CMV exposure led to *fewer* shared TCRβ clones, even after controlling for HLA, and that age reduced overall sharing (M3).
  - My 03 statement that a CMV-as-label reading "predicts the opposite direction" to the observed pattern is therefore not supported. A one-class exposure could plausibly coexist with more privateness in the exposed class.
  - Caveat: M3 used abundance-weighted deep sequencing, and the mechanism may not transfer to about 25,000 near-unique rows [HYP].
  - B0's origin is even less identifiable than stated.
- *Verdict:* reject as a test. Only an independent cohort can confirm the pattern (D23 §5 future work 1).

---

## 4. Recommendation

**Primary: P6 = H7, run only if a pre-declared label-free gate passes (§4.6). If the gate fails, there is no new real-label test (O4-A).**

**A1 is run in both branches and comes first.** It shares the simulation engine with the H7 gate, and the gate's complementarity criterion needs A1's frozen-P5 power figures.

**Priority if the budget is short:** A1 alone, then stop. No real-label test.

**My expectation [HYP]:** the specificity gate is more likely to fail than pass, so the most probable endpoint is O4-A. I recommend the gate rather than a direct "no test" for two reasons:
- H7 is the only remaining reachable shape of high biological centrality: HLA-restricted, partially public families (M1, E1, E2, E10).
- The gate makes the go/no-go decision label-free and mechanical.

### 4.1 Hypothesis statement
**H7:** aggregated over label-free families of near-identical junction_aa strings, family occupancy differs between positive and negative repertoires beyond exchangeable labels.
- **Families:** members within a small, pre-declared similarity radius. Private, rare and shared strings are all eligible.
- **Occupancy:** presence of at least one member, or the member count; this choice is Statistics'.
- **Statistical unit:** the repertoire (n = 100; 50/50).
- **Direction:** two-sided. The label meaning is unknown. M3 shows exposure may manifest as reduced rather than increased sharing, so depletion (SM-F5) is as plausible as enrichment.
- **Primary label:** P6. It enters cumulative Holm with m = 6.

### 4.2 Biological rationale
1. **Convergent families.**
   - Epitope-specific repertoires form clustered cores of similar receptors (E7). Specificity groups span individuals (E6).
   - Family-level features detect cross-individual signal more often than exact matches (M1). Cluster-level querying separated disease cohorts (M2).
2. **HLA restriction implies subset prevalence.**
   - Meta-clonotypes were enriched in carriers of the restricting allele (M1; E10).
   - HLA sharing increases pairwise overlap (M3).
   - Without HLA, any label-associated family is expected in only part of one class, so the aggregation must pool many weakly prevalent families.
3. **The complement of P5.** Families with members in other repertoires are exactly what P5's LOO centring absorbed (D23 F5; [RES-ext]).
4. **Limits.**
   - M1 and M2 built families with external antigen-associated or reference data and, I believe, V-gene context (tcrdist uses V-encoded CDR loops [BK]; GIANA inputs [BK]).
   - None of this is available here, so junction-only families are less specific.
   - These are precedents, not evidence about this dataset.

### 4.3 Design requirements (methods are Statistics' choice)
1. **Label-free universe.** Family geometry, radius, length handling, minimum occupancy and inclusion of shared strings are all fixed without labels. Transductive label-free construction on all 100 repertoires is acceptable for a permutation association test, not for predictive claims.
2. **Whole-pipeline permutation.** Every label-dependent step (selecting skewed families, weights, any out-of-fold burden) is repeated inside each permutation.
3. **At most 2 pre-declared components** (e.g., two geometries or two aggregations), combined by single-step minP, two-sided.
4. **Sharedness normalisation.** The statistic must not respond merely to per-repertoire differences in the number of non-private junctions (the B0 type). This is verified by CC1.
5. **Subset aggregation.** The statistic must be able to accumulate families occupied by about 5-20 repertoires of one class. This is verified by SM-F2.
6. **Freeze before labels.** Freeze code, parameters, B and seed; hash gate; a single real-label invocation; MC CI; cumulative Holm at m = 6.
   - Log every variant tried on random labels.
   - Blinding is procedural, not informational: earlier label vectors exist (D23 F9).
7. **Pre-declared descriptive diagnostics** (no inferential weight; interpreted only if P6 ≤ 0.05):
   - the direction asymmetry (counts of P-enriched versus N-enriched families);
   - the contribution by seed-incidence stratum (rare, intermediate, high);
   - shared versus private member contribution;
   - length strata;
   - distribution shape (whole-class shift versus subset tail).
8. **Cost.** Time one label-free construction and one simulation replicate before committing. Use about 60 replicates for gated scenarios, as in Cycle 3, and at least 200 for the N0 calibration, or justify fewer.

### 4.4 Signal models for power (shape only; witness = signal rows per carrier as % of 25,000)
These models are used by both A1 (frozen P5) and the H7 gate.

| ID | Shape | Carriers | Members | Favourability |
|---|---|---|---|---|
| SM-F1 | F families seeded on **existing intermediate-incidence junctions** (label-free choice); 1-3 members per carrier = the seed or 1-2 central-substitution variants | π = 1.0, 0.5, 0.2 of one class | Mixed shared and private; total witness 0.04-0.4% | Moderate |
| SM-F2 | HLA-like subset groups: each group has its own family set | 10 × 5 and 5 × 10 carriers, all in one class | As SM-F1 | Moderate to low |
| **SM-F3** | **Prevalence shift at generation-favoured hubs:** seeds are high-incidence junctions (present in about 30-60% of repertoires at baseline); signal raises occupancy by about 10-20 points in one class; members may coincide with existing strings | π = 0.5 | Non-novel | **Not favourable** (the F5 lesson); the background absorbs much of the signal |
| SM-F4 | **Degenerate members:** 1-2 conservative (substitution-matrix) central substitutions from the seed, not all Hamming-1 to each other | π = 1.0, 0.5 | Private or shared | Tests F6 for P5 and H7 |
| SM-F5 | **Depletion:** occupancy of selected existing families reduced in one class (cf. M3, where exposure reduced sharing) | π = 1.0 | Existing members removed and replaced by background | Two-sidedness check |
| Ref | SM1 from Cycle 3 (novel private per-carrier clusters) | as before | – | Maximal for P5; places H7 relative to P5 |

### 4.5 Confounder controls (no signal; they measure what the statistic responds to)
- **CC-POP:** pseudo-labels aligned with the label-free latent sharing structure, sized so that within-minus-between rare-sharing log O/E matches the reviewed P3 magnitude (about 0.034 [RES, 02 §1.4]), and at twice that magnitude. This uses a reviewed summary magnitude only, never the label vector.
- **CC1:** B0-sized privatisation, m = 160 and 320, using two mechanisms:
  - (a) the Cycle 2/3 central-substitution variants;
  - (b) replacement of shared junctions by unrelated novel private junctions (dilution), because only one mechanism has been simulated so far (D17 §4).
- **CC3:** a length/insertion shift in one class (never simulated so far).
- **CC4 (optional):** contamination-like exact copies shared within label-aligned blocks of repertoires.
- **N0:** random labels.

### 4.6 Pre-declared label-free go/no-go gate (decided and recorded before real labels are loaded for P6)
**GO only if every condition below holds:**
- **G0, operations.** The budget allows the real-label run **and** a post-results Reviewer assessment. Otherwise NO-GO; see §6 on the protocol's 25-delegation ceiling.
- **G1, calibration.** The N0 rejection rate at α = 0.05 has a Clopper-Pearson 95% interval containing 0.05.
- **G2, informative and complementary power.** H7 power is ≥ 0.8 at α = 0.05 in at least one scenario from SM-F1, SM-F2 or SM-F4 that meets all three conditions:
  - (i) it is not class-wide (π ≤ 0.5, or subset groups);
  - (ii) total witness is ≤ 0.4%;
  - (iii) frozen-P5 power from A1 is ≤ 0.5 in that same scenario.

  If H7 reaches 0.8 only where P5 already did, NO-GO (redundant).
- **G3, specificity.** Rejection is < 0.5 under CC-POP at the P3-sized alignment, under both CC1 mechanisms at m = 160, and under CC3.
  - Any rate ≥ 0.5 means NO-GO: a positive would most parsimoniously re-express the known nominal pattern.
  - Rates of 0.2-0.5 mean GO, but carry a pre-declared qualifier in the reading (§4.7).
- **G4, reported without threshold.** Power at SM-F3 and power at α = 0.0083 for every scenario.
  - If power at α = 0.0083 is below 0.5 in every scenario, it is pre-declared that a positive P6 can at most be nominal under cumulative Holm.

**Fallback (NO-GO):** O4-A. Report:
- A1 as post hoc scope calibration of P5;
- the H7 simulation profile as a characterisation of the blind spot ("a cross-repertoire family test at n = 100 has power X and confounder response Y");
- no real-label test.

### 4.7 Reading rules (pre-declared)
- **Positive (P6 ≤ 0.05; MC CI excludes 0.05):** "Exploratory association between the label and cross-repertoire near-identity family occupancy. Adaptive; same previously explored data; no independent validation. Origin undetermined: population/HLA structure, batch or contamination, privateness or length composition, construction, or a label-associated convergent response."
  - Report the within-cycle result and the cumulative Holm result separately. Write "survives cumulative Holm (m = 6)" only if the Holm-adjusted p ≤ 0.05, i.e. P6 ≤ 0.0083.
  - Report the direction and the diagnostics descriptively, with no mechanism.
  - If the G3 response was 0.2-0.5, append "not separable from [CC-POP / privateness / length] structure".
- **MC-borderline:** if the MC CI contains 0.05, report as borderline, with no positive reading.
- **Null (P6 > 0.05):** "No H7 association was detected." Scenarios with power ≥ 0.8 are "less likely at the simulated parameters" (never "excluded", "bounded" or "power ≥ 0.8").
- **A null does NOT exclude:**
  - scenarios with power < 0.8, including SM-F3 if low;
  - exact public signals (P1's domain);
  - novel private within-repertoire clusters (P5's domain);
  - families definable only with V/J, CDR1/2 or alpha context;
  - HLA-restricted families carried by fewer repertoires than simulated;
  - abundance-defined responses;
  - largely private responses (M3 suggests exposures can be mostly private);
  - single or dissimilar clonotypes;
  - "no disease-associated structure".
- **No secondary p value is a finding.** Diagnostics are uninterpreted if P6 > 0.05.

### 4.8 Candidate policy
- Candidate families are written only if P6 ≤ 0.05, as **hypotheses only**. They are frozen with hashes for possible independent testing.
- No external database queries (antigen or epitope databases), no antigen annotation, and no interpretation of individual sequences.
- No Cycle 1-3 candidate is reused.

---

## 5. Adaptive-selection declaration
- **The option set and the recommendation were chosen after seeing all Cycle 1-3 results on the same 100 repertoires**, specifically:
  - the P1/P2 nulls (exact identity);
  - the P4 null and its prevalence-bounded subset power;
  - the P5 null with D23 F5 (shared-member clusters absorbed) and F6 (exact motifs only);
  - the [RES-ext] F9 decomposition, used only to locate the blind spot.
- **The confounder gate was shaped by the nominal P3, B0 and C2 results.** CC-POP is sized to the P3 magnitude and CC1 to B0. Literature M3-M5 was retrieved *because* of these results.
- **The two-sided direction is not derived from any observed sign.** I deliberately do not use the nominal directions, which are unconfirmed (D23 D19 note), and M3 undermines my earlier directional reading of them.
- **Prior deprioritisation, stated openly.** In Cycle 2 I deprioritised cross-repertoire families because they import the overdispersed sharing structure (02 §2.1). That concern stands. What changed is that P5 has now closed the within-repertoire complement, and the G3 gate aborts H7 if the confound dominates.
- **No candidate sequence or feature from Cycles 1-3 is reused.** Whether similar analyses were run historically on these repertoires is unknown (protocol: all 100 were explored previously).
- **Status:** even a positive P6 is hypothesis-generating only.

---

## 6. Uncertainties and unresolved issues
1. **Delegation ceiling.** Protocol §8 allows at most 25 specialist delegations, and this is labelled D25. I cannot verify how D-numbers map to the ceiling (D24 ran externally). Whether the researcher's authorisation of Cycle 4 extends the ceiling is a decision for the Coordinator and the researcher. If execution plus post-results review cannot both be completed, G0 fails, and running O4-A (or nothing) is preferable to an unreviewed real-label test.
2. **Power at n = 100 is unknown.** Junction-only families lack the V-gene context and external reference data used by M1/M2.
3. **Population structure is the dominant risk.** HLA effects on sharing, composition and length (M3-M5) mean that even a gate-passing positive could reflect HLA, ancestry or batch alignment.
4. **The literature transfers poorly.** M3 rests on abundance-weighted deep sequencing of healthy donors, and its sharing effects are small (about 0.01% per shared HLA allele). M4/M5 concern specific alleles and positions (M5 is a small, spectratyping-era study). Extrapolation to 25,000 near-unique rows is [HYP].
5. **CC-POP is an approximation.** Its construction depends on a label-free proxy for latent structure, which may not represent how a real label aligns with it.
6. **Label meaning and data origin are unknown.** Construction cannot be separated from biology.
7. **All retrieved literature was read at abstract level only.**

---

## 7. References

### [EPMC-D25] Retrieved in this delegation (abstract level)
- **M1.** Mayer-Blackwell K, Schattgen S, Cohen-Lavi L, et al., Fiore-Gartland A (2021). TCR meta-clonotypes for biomarker discovery with tcrdist3 enabled identification of public, HLA-restricted clusters of SARS-CoV-2 TCRs. eLife. PMID 34845983; PMCID PMC8631793; DOI 10.7554/elife.68605. This is the same paper as E10, re-retrieved.
  - *Findings:* meta-clonotypes were more frequently detected in bulk repertoires than exact matches, and 59.7% were enriched in carriers of the restricting HLA allele.
  - *Use:* O4-B rationale; subset prevalence.
  - *Caveats:* built from antigen-associated TCRs; V-gene context [BK].
- **M2.** Zhang H, Zhan X, Li B (2021). GIANA allows computationally-efficient TCR clustering and multi-disease repertoire classification by isometric transformation. Nat Commun. PMID 34349111; PMCID PMC8339063; DOI 10.1038/s41467-021-25006-7.
  - *Findings:* clustering with TCRdist-level specificity; querying samples against a reference differentiated cancer, infectious and autoimmune cohorts.
  - *Use:* precedent for cluster-level classification.
  - *Caveats:* large external reference cohorts; not junction-only at n = 100 [BK].
- **M3.** Johnson SA, Seale SL, Gittelman RM, Rytlewski JA, Robins HS, Fields PA (2021). Impact of HLA type, age and chronic viral infection on peripheral T-cell receptor sharing between unrelated individuals. PLoS One. PMID 34460826; PMCID PMC8405014; DOI 10.1371/journal.pone.0249484.
  - *Findings (426 donors):* under 1% of TCRβ clones were shared; HLA allele sharing correlated with more shared clones (about 0.01% per allele); shared CMV exposure gave *fewer* shared clones after HLA control; age reduced overall sharing but increased sharing among the lowest-frequency clones.
  - *Use:* CC-POP; the correction to my D19 direction reading; age as an alternative explanation.
  - *Caveat:* abundance-weighted data.
- **M4.** Ishigaki K, Lagattuta KA, Luo Y, James EA, Buckner JH, Raychaudhuri S (2022). HLA autoimmune risk alleles restrict the hypervariable region of T cell receptors. Nat Genet. PMID 35332318; PMCID PMC9010379; DOI 10.1038/s41588-022-01032-z.
  - *Findings:* strong HLA-CDR3 amino-acid associations, strongest at HLA-DRB1 position 13; risk-allele-promoted CDR3 features were enriched in candidate pathogenic TCRs.
  - *Use:* HLA background can shift CDR3 composition. Composition differences are therefore ambiguous: they could reflect population structure or a disease-relevant, HLA-mediated effect.
- **M5.** Kayser C, Waase I, Weyand CM, Goronzy JJ (1996). T cell receptor germline gene segments and HLA haplotypes control the length of the CDR3 of human T cell receptor beta chains. Cell Immunol. PMID 8640870; DOI 10.1006/cimm.1996.0071.
  - *Findings:* CDR3β length depends partly on BV/BJ usage; donors have individual length patterns; length-profile sharing among relatives tracked HLA-DR haplotypes.
  - *Use:* germline and HLA determinants of the length/flank composition behind C2.
  - *Caveats:* small; CD4 only; spectratyping-era.
- **Retrieved but not used** (not relevant to the decision): Serana 2009 (PMID 19317896), Gan 2018 (PMID 29967390), Onda 1996 (PMID 8633209), and the GIANA correction (PMID 34480025).

### [EPMC-prior] Retrieved earlier (identifiers as recorded in 01-04; not re-read)
- E1 Emerson 2017, PMID 28369038.
- E2 DeWitt 2018, PMID 30152754.
- E6 Glanville 2017, PMID 28636589.
- E7 Dash 2017, PMID 28636592.
- E10 Mayer-Blackwell 2021, PMID 34845983 (= M1).

### [OFFLINE]
- O1 Vandoren et al. 2026, lines 565-575: cited only via D23 F5; not re-read here.

### [BK] Unverified
- The input features of tcrdist3 and GIANA (V-gene and CDR loop use).
- Contamination between samples within runs as a source of incidence-2 sharing.
