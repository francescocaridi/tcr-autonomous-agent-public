# D18 — Biology: is the cycle-3 calibrated grid biologically meaningful? T1D TCRβ signal architecture

Agent: tcr-ma-biology · Delegation D18 (attempt 18) · Investigation 20261203T170926Z_ma_scientific_2265
· run 20261204T194049Z_ma_scientific_16707 · cycle-3 interpretation.

Read: protocol; own D01, D08; `D14_cycle3_frozen_design.md` §7; `D14_cycle3_calibration_and_gate.md` §5, §8, §9.
No computation. Nothing was sent to Europe PMC except generic topic terms.
**No T1D readout of the family representation exists; nothing here is evidence about T1D in ds8.**

## 1. Literature retrieval in this delegation

| # | Query (generic terms) | Status |
|---|---|---|
| 1 | islet antigen specific CD4 T cell frequency peripheral blood tetramer type 1 diabetes healthy donors | **FAILED — HTTP 502** |
| 2 | shared CDR3 motif clusters type 1 diabetes T cell receptor repertoire enrichment patients controls | **SUCCESS** (144 hits, top 5) |
| 3 | frequency of islet autoantigen reactive T cells in peripheral blood per million CD4 proportion of type 1 diabetes patients carrying public clonotypes | **FAILED — HTTP 502** |

Failures were non-consecutive, but the 3-query ceiling is reached. **Consequence: quantitative
autoreactive-frequency data could not be retrieved**; witness-rate statements rest on D01/D08
references, offline papers, and flagged internal knowledge.

**New (query 2, abstracts only).**
- **Chan JE et al. 2026**, PMID **42262895**, DOI 10.1172/jci.insight.195354: 3.13 M TCRβ from
  circulating **memory CD4**, 33 IBD + 14 controls, HLA-DRB1 typed; GLIPH2 reduced 468,441 candidates to
  **440 specificity groups enriched among HLA-DRB1 sharers**, of which **only 5 were IBD-enriched**
  (≈88:1 in favour of HLA). Closest quantitative analogue to "how many disease-enriched families exist in
  blood". *Limits:* different disease, sorted CD4 not bulk, small n — 5 is a power-limited lower bound.
- **Chapin CA et al. 2026**, PMID **42703783**, DOI 10.1002/jpn3.70573: GLIPH2 on **liver tissue** gave
  **158** HLA-associated disease-enriched convergence groups. Large family counts appear as a *tissue*,
  not blood, phenotype. *Limits:* CD8-dominated acute disease, comparator is another disease.
- **Jones CM et al. 2026**, PMID **42826196**, DOI 10.1126/sciadv.aei3175: in the closest analogue to
  T1D (HLA-DQ2.5-restricted CD4), specificity is carried by **core multi-position TCR motifs** that
  predict specificity from unassigned TCRs; cells were tetramer-sorted from blood after challenge.

**Reused (D01/D08, not re-searched):** Rawat 2026 PMID 41686902 (T1D TCRβ signature from blood, 2250
HLA-typed participants, deep-learning **subsequence motifs**, greater HLA-driven restriction in T1D);
PMID 41544105 (HLA strongly readable from bulk TCRβ); PMID 41411061 and PMID 41535597 (blood detection
of islet-reactive clonotypes required V-gene-targeted/targeted sequencing; preproinsulin-matching public
clonotypes only in T1D islets); PMID 39472557 (autoreactive receptors present in health and disease;
difference in **clonal size**); PMID 42504034 (publicness driven by HLA/thymic selection/convergent
recombination); PMID 42695455; PMID 42769928 (T_RM do not recirculate).
**Offline:** Chronister 2021, DOI 10.3389/fimmu.2021.640725 (same-epitope recovery from non-identical
CDR3β: recall 0.213 at precision 0.532); Vandoren 2026 `IMR-340-0.txt` §3.1–3.4 (CMV enrichment
precedent — their ref 19, Emerson 2017 *Nat Genet* 49:659–665; clustering as the power remedy; HLA the
central confounder); Widrich 2020 DeepRC Table 1 (**burden test AUC 0.699 ± 0.041 on the real CMV
task** vs DeepRC 0.831; 0.640 at a 0.1 % single-motif witness rate).

## 2. Published architecture of disease-associated TCRβ signals

1. Disease-enriched similarity families in blood are **few**, and vastly outnumbered by HLA-associated
   ones (5 vs 440; PMID 42262895). Hundreds of families is a tissue finding (PMID 42703783).
2. The reported **T1D blood signal is motif-level, not cluster-level**, and was found by a pooled
   deep-learning model over 2250 participants, together with greater HLA-driven restriction in T1D
   (PMID 41686902).
3. Autoreactive receptors are **rare in bulk blood**: detection needed targeted sequencing or
   tetramer sorting (PMID 41411061, PMID 41535597, PMID 42826196, PMID 39472557). *Internal knowledge,
   unretrieved here:* islet-specific CD4 frequencies in blood are of order 1–50 per million CD4.
4. **Presence may be the wrong quantity**: GAD65-reactive cells occur in health and disease with similar
   presence ratios; differences are in clonal size (PMID 39472557).
5. Even the best-case public-TCR exposure signature (CMV) gives a **burden-type AUC ≈ 0.70 marginally**
   (offline Widrich 2020). T1D beyond HLA should be expected weaker.
6. Publicness is largely HLA- and recombination-driven, not antigen-driven (offline Vandoren §3.3;
   PMID 42504034; PMID 41544105).

## 3. Mapping the (k, ρ, q0, D) grid onto biology

At mean depth, design §7 gives negative witness rate q0 = 0.02 (≈12/610); positive rate
π₁ = 1 − (1−q0)^ρ ≈ 0.059 (ρ=3) or **0.096** (ρ=5), i.e. ≈18 or ≈30 of 298 patients; per-family
**OR ≈ 3.1 or 5.1**; D = 16 members each held by ≈2–3 witnesses (near-private by construction).
So L2/L4 describe families **simultaneously moderately public in patients (≈10 %) and near-absent in
age-, DR/DQ- and depth-matched negatives (2 %)**.

| Region | Plausibility |
|---|---|
| ρ ≈ 5, π₁ ≈ 10 % (**L2, L4**) | **Optimistic→implausible.** A CMV-like architecture: common in patients yet ~absent in HLA-matched relatives. T1D blood signals are not reported this way (PMID 41686902; PMID 41411061). |
| k = 30 at ρ = 5 (**L4**) | **Implausible for blood beyond HLA**: exceeds the 5 disease-enriched groups of a sorted-CD4 design (PMID 42262895); 158-group counts are from tissue (PMID 42703783). |
| k = 10 at ρ = 5 (**L2, gate**) | Already the optimistic edge → **G2 was a demanding gate, not a lenient one**. |
| ρ ≈ 3 (**L1, L3**) | **Upper end of the plausible range** — and both instruments measured null-level power there. |
| ρ ≈ 1.2–2.5, k ≈ 50–500, π₁ ≈ 1–5 % | **Most plausible region** (heterogeneous epitopes/HLA contexts, epitope spreading, HLA-matched comparators). Each family then has ≈3–15 patient carriers, **below the design's own selectability floor (~9 training carriers at α = 1e-4)**: structurally invisible to select-then-burden. |
| Very high ρ, π₁ ≈ 1–3 % (disease-restricted) | Plausible (cf. preproinsulin-matching clonotypes exclusive to T1D islets, PMID 41411061) but **also below the selectability floor**. |
| q0 ≫ 0.02 with ρ ≈ 1 plus abundance shift | Plausible (PMID 39472557) and **invisible to a presence-only representation**. |
| D = 4 (**L5**) | Plausible, and invisible to *both* instruments (family presence 0.19; power 3/48). |

**Inference:** the grid brackets the *optimistic* half of the space. The plausible region lies at or below
L1/L3, where power was null-level. The gate failure therefore reads as a limit of the
**select-then-burden class at n = 908**, not as a defect peculiar to the sub-public family
representation — which did beat exact matching (G3 PASS; McNemar p = 0.006).

### 3.1 The acknowledged blind spots are the biologically expected shapes

- **Multi-position motifs (most important).** Both T1D (PMID 41686902) and the DQ2.5-restricted celiac
  analogue (PMID 42826196) describe motifs; same-epitope CDR3β differ at more than one position (offline
  Chronister 2021). A real family splits across several single-position star keys, each with lower
  incidence, and many fall below the family-incidence ≥12 filter.
- **Skewed member usage — a specific, severe interaction.** Convergent clusters should have
  **hub-and-spoke generation-probability structure**: high-pgen hubs recur across people, rare spokes do
  not (offline Vandoren §3.3; PMID 42504034). The sub-public rule (member incidence < 5) **removes
  exactly the hub members**, while spokes alone may not reach family incidence ≥12; the hubs sat in the
  cycle-1 exact index (null). **Cycles 1 and 3 jointly dissect real convergent clusters and neither
  instrument sees a whole cluster.** This is a design-level limitation not covered by the grid.
- **Near-public members.** Same mechanism; L5 quantifies the consequence.

## 4. What a calibrated negative at L4-like sensitivity would mean

Only this: within the 108 age × DR/DQ-risk × depth cells, ds8 lacks ≳30 single-position,
near-privately-dispersed CDR3β star families each present in ≈10 % of patients at ≈5× the matched
negative rate — concluded at ≈50 % power (0.52, CI 0.37–0.67).

It would **not** bear on HLA-mediated T1D structure (removed by the conditioning, which is where
PMID 42262895 and PMID 41544105 place most detectable cluster structure), multi-position motif signal
(PMID 41686902), many-small-family architectures, abundance/clone-size differences (PMID 39472557),
tissue-restricted responses (PMID 42769928, PMID 41411061), or anything needing antigen-specific
enrichment in blood. Biologically it is a narrow exclusion of a CMV-like public-convergence architecture
for T1D in bulk blood — worth stating because it is calibrated, but not "no similarity-family signal".

## 5. Relatives: how the FDR-dominated comparator shapes expectations

1. **HLA-restricted families should be shared with relatives.** Class-II-restricted responses need the
   risk heterodimer; FDR are enriched for it; HLA is strongly imprinted on bulk TCRβ (PMID 41544105) and
   most similarity groups are HLA- rather than disease-associated (PMID 42262895). Within a DR/DQ-matched
   cell, **ρ → 1 for the HLA-mediated component by construction.**
2. **Relatives also share germline TRB haplotypes and recombination biases**, raising baseline sharing
   (q0) with no disease involvement (offline Vandoren §3.3; PMID 42504034).
3. **Pre-clinical autoimmunity is unmeasured label noise** (no autoantibodies, no pedigree IDs).
   *Inference, stated assumption:* if a fraction f of negatives are case-like and carry families at the
   positive rate, ρ_obs = ρ/(1 + f(ρ−1)). For ρ = 5: f = 0.07 → 3.9; f = 0.15 → 3.2; f = 0.30 → 2.6.
   *(Internal knowledge, unretrieved: islet-autoantibody positivity in FDR is a small but non-trivial
   percentage; FDR lifetime risk is an order of magnitude above population risk.)*
4. **Net:** mechanisms 1–3 push a true L2/L4 architecture into the L1/L3 region where power was
   null-level. The FDR-dominated design is strong for *attributing* a signal (a T1D-vs-FDR effect is hard
   to explain by genetic background) and weak for *detecting* one. T1D–CTRL is less diluted but was
   already underpowered in cycle 1 (276 within-cell pairs; CTRL much older).

## 6. Options for the remaining ≤2 cycles (rationale only; method choice is collaborative)

- **A — keep the representation, change the aggregation level: a pooled, selection-free
  similarity-structure statistic, re-gated on the same planting machinery, with the grid extended into
  the plausible region** (large k, π₁ ≈ 1–5 %, ρ ≈ 1.5–3, plus a multi-position-motif planting variant).
  *Rationale:* the measured bottleneck is per-family selection (13 % of planted families selected,
  competing with ≈65 null-selected families), and the plausible architecture is many families each below
  the selectability floor; the published T1D blood signal was found by pooling over motif space
  (PMID 41686902), and burden-type statistics are specifically weak at low witness rate (offline Widrich
  2020). *Honest risk:* the likely outcome is that **no instrument of this class has power in the
  plausible region at n = 908** — itself a defensible calibrated detectability bound. *Cost:* low;
  infrastructure exists.
- **B — repair the hub/spoke split** so public hubs and sub-public spokes share one feature (§3.1).
  *Risk:* re-uses the cycle-1 exact index (prior real-label exposure → explicit disclosure needed) and
  inherits the selection bottleneck unless combined with A.
- **C — a different level: HLA-conditional repertoire restriction.** PMID 41686902 reports *greater
  HLA-driven restriction of TCR repertoires in T1D* — a repertoire-level quantity, complementary to
  everything tried, and the cycle-2 work showed the pipeline reads strong HLA-like signals. *Risk:*
  circularity (HLA-associated feature sets must be derived without label-correlated HLA structure), and
  the 108-cell conditioning partly blocks the quantity of interest → needs a new design, not a variant.
- **D — stop and report the calibrated sensitivity curve** as the cycle-3 result: a quantitative
  detectability bound with an explicit list of untested architectures. I prefer A before D, because A is
  cheap and extends the bound to cover the plausible region.
- **Not recommended:** presence/abundance proxies now (templates unverified, age-entangled, partly
  pre-inspected — D08 H-C); any readout of the current frozen design (gate failed; design §9.6).

## 7. Claim-type ledger

**Literature-supported (external; not about ds8):** 5 disease-enriched vs 440 HLA-associated blood CD4
specificity groups (PMID 42262895); 158 disease-enriched tissue groups (PMID 42703783); gliadin
specificity via core multi-position motifs from sorted blood cells (PMID 42826196); T1D blood signal as
deep-learning subsequence motifs with greater HLA-driven restriction, 2250 participants (PMID 41686902);
blood detection of islet-reactive clonotypes required targeted sequencing (PMID 41411061, PMID 41535597);
autoreactivity present in health, difference in clonal size (PMID 39472557); HLA readable from bulk TCRβ
(PMID 41544105); publicness driven by HLA/convergent recombination (PMID 42504034; offline Vandoren
§3.3); burden-test AUC 0.699 on real CMV and 0.640 at 0.1 % witness rate (offline Widrich 2020 Table 1);
same-epitope recovery recall 0.213/precision 0.532 from non-identical CDR3β (offline Chronister 2021);
T_RM non-recirculation (PMID 42769928).

**Inference (mine):** grid → OR ≈ 3.1/5.1 and π₁ ≈ 6 %/10 %; L2/L4 occupy the optimistic-to-implausible
corner; the plausible region sits at or below L1/L3 where power is null-level; the hub/spoke argument
that cycles 1 and 3 split real convergent clusters; ρ_obs = ρ/(1 + f(ρ−1)); select-then-burden at
n = 908 — not the representation — is the limiting factor.

**Speculation / internal knowledge not verified by retrieval here** (both witness-rate queries 502'd):
islet-specific CD4 frequencies of order 1–50 per million in blood; FDR autoantibody prevalence and risk
magnitudes; the number of CMV-associated TCRβ sequences reported by Emerson 2017.

**Unresolved:** true k, π₁, ρ for T1D in bulk blood beyond HLA are unknown — no retrieved source
quantifies them. Whether any pooled statistic has power in the plausible region at n = 908 is untested.
Whether `templates` could support an abundance analogue of PMID 39472557 is unverified. Whether published
T1D cohorts overlap ds8 is unknown, so no result here would be independent of PMID 41686902.
