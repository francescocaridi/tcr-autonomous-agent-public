# C2 biological interpretation (V4 DS8, tcr-ma-biology, delegation D6, cumulative)

Scope: biological interpretation of the D2 audit, the c1x repertoire-summary readouts and the
c2 public-exact-sequence screen; competing explanations with discriminating predictions **in this
dataset**; cycle-3 candidates. No new computation was performed by Biology.

Evidence tags: [EPMC] retrieved via Europe PMC this session; [OFF] offline reference read this
session; [IK] internal knowledge, NOT verified this session; [R] my reasoning; [OBS] observation
copied from a Statistics artifact.
Literature never establishes an association in DS8. Rawat et al. 2026 Sci Adv (PMID 41686902) is
excluded from all support and calibration (possible source cohort; D1 decision retained).
Literature service status: 1 successful query, then 2 consecutive HTTP 502 -> stopped (protocol).
See /workspace/work/biology/c2_literature_log.md.

## 1. Summary of my reading

Across three readouts the organising axes of this dataset are **age, HLA and repertoire
size/clonality**, not disease. One conditional repertoire-level association survives: an
**aromatic (F/W/Y) enrichment in the central CDR3b region of T1D repertoires**. I regard it as
statistically legitimate and worth reporting, and I do **not** currently accept any of the
mechanistic stories offered for it, including self-reactivity. The most likely explanations are
mundane and, importantly, mostly still untested. The public-sequence null is biologically
unsurprising. The one FWER-significant clonotype is an HLA-restriction phenomenon and is best used
as a **positive control** that calibrates the sensitivity of the sequence-level screen.

## 2. The central-CDR3 aromatic / glycine composition shift

### 2.1 What the numbers actually say [OBS, c1x_assoc.log, c1x_assoc.tsv, c1x_group_display.tsv]
- `aromatic_frac_central`: M0 +0.669 SD (q 2.5e-21) -> M1 (age spline, sex, depth, batch) +0.334
  (q 7.8e-08) -> M2 (+HLA) +0.215 SD (q 0.0073). Raw group means CTRL 0.0809 / SDR 0.0794 /
  FDR 0.0814 / T1D 0.0842, i.e. about **+4% relative**, roughly +0.003 in fraction units.
- Components at M2: aa_F +0.212 (q 0.029), aa_W +0.205 (q 0.033), aa_Y +0.159 (q 0.029).
- **Correction to the brief I was given**: glycine does *not* survive full adjustment.
  aa_G is -0.625 (M0, q 2e-19), -0.208 (M1, q 0.0096), **-0.129 (M2, q 0.27)**. The G depletion is
  an M0/M1 finding; only the aromatic features clear BH at M2.
- Robustness [OBS]: same direction vs CTRL (M2 +0.222) and vs FDR (M2 +0.246); within age strata at
  M1, <18 +0.272 and >=18 +0.383; non-batch subset M2 +0.211; HLA-complete M2 +0.224; dropping an
  anomalous-pair member M2 +0.215. Interactions label x HLA-highrisk and label x age<18 are null
  (0/78 q<0.05). The AA block is the only block still associated given the extended covariate set
  (COVX) at Bonferroni p = 0.024.
- **Hydrophobicity is not shifted.** `kd_hydrophobicity_central` M1 +0.053 (q 0.74), M2 +0.150
  (q 0.22), and the adjusted sign is *negative* vs CTRL (-0.157) and positive vs FDR (+0.092)
  — classified "inconsistent". Raw means are nearly identical (T1D -0.8912 vs CTRL -0.8902).
  So this is an **aromatic/bulky-residue** signal, not a hydrophobicity signal. [R]

### 2.2 The full amino-acid pattern is more informative than the aromatic summary [R]
Marginal (M0) direction: **up** F, W, Y, I, L, V, H, C, E; **down** G, A, T, Q (K down at M1).
- The depleted set (G, A, T, Q, with S non-significant) is close to the set of residues contributed
  by the **TRBD germline segments** and by **TdT N-nucleotide addition**, which is GC-biased.
  [IK, not verified this session] TRBD1 (GGGACAGGGGGC) reads as G-T-G-G / G-Q-G / D-R-G in its three
  frames; TRBD2 (GGGACTAGCGGGGGGG) as G-T-S-G-G / G-L-A-G-G. Both are glycine-rich.
- Independent observable already in the audit pointing the same way [OBS]: `frac_D_unknown` is
  **higher** in T1D (SMD +0.20). An "unknown" d_call arises when too few D nucleotides survive
  trimming, so this is consistent with **more D trimming / smaller retained D contribution** in T1D.
- So a single coherent hypothesis covers the whole pattern: a **reduced junctional (D + N)
  contribution to the central CDR3**, with the residual composition weighted towards V/J-proximal
  and non-GC junctional residues. This is a recombination-level (pre-selection) trait, **not**
  evidence of antigen-driven selection.
- Partial literature direction, different cohort/subsets: Gomez-Tourino et al. 2017 Nat Commun
  [EPMC D1, PMID 29176645, PMCID PMC5702608] report more deletions and fewer insertions in T1D
  CDR3b in sorted CD4 subsets, visible also in unproductive sequences. DS8 contains no unproductive
  sequences (0 `*`, 0 `X` [OBS]), so the decisive pre/post-selection test is unavailable here. Their
  length direction (shorter in T1D) is also *not* reproduced: DS8 marginal length is slightly longer
  and null after adjustment.
- Unavoidable degeneracy [R]: D/N-derived residues are GC-rich, so a group difference in
  amplification/sequencing GC bias would produce a very similar amino-acid pattern. DS8 provides no
  nucleotide sequences, so the "junctional contribution" and "codon GC" axes **cannot be separated**
  in this dataset. This must be stated in any report.

### 2.3 Competing explanations and what would discriminate them in DS8

| # | Explanation | Discriminating prediction in DS8 | Status |
|---|---|---|---|
| E1 | **V/J usage + window definition artefact.** "Central" = positions [4, L-4) at a fixed offset, so residual V- and J-germline residues remain inside the window and their amount depends on length and on which J is used. [IK] several TRBJ germline suffixes carry F/Y (J1-1 NTEAFF, J2-1 NEQFF, J2-3 STDTQYF, J2-7 SYEQYF). 16 V/J features were marginally associated at M0 [OBS]. | Shift shrinks towards zero after conditioning on V-family x J-gene usage and on the length distribution, or when composition is measured in germline-anchored coordinates. A V/J-adjusted analogue exists for length (`mean_len_pl_VJadj`) but **was never computed for composition**. | **Untested. My top-ranked alternative.** |
| E2 | **Recombination-level junctional-contribution difference** (more D trimming / fewer or different N-additions). | Shift localises to the non-germline core; co-varies across repertoires with `frac_D_unknown` and with D-attributable segment length; equal in singleton and expanded strata and in public and private strata; not concentrated in any V/J. | Consistent with the full AA pattern and with `frac_D_unknown`; not directly tested. |
| E3 | **Self-reactivity / hydrophobic CDR3 features.** [IK, unverified this session] Stadinski et al. 2016 Nat Immunol reported doublet hydrophobic residues at CDR3b positions 6-7 promoting self-reactive T-cell development; EPMC retrieval failed, so this is internal knowledge only. | Positionally focal effect (specific positions relative to the conserved C) **and** hydrophobicity-driven, with aliphatic I/L/V moving with F/W/Y conditionally. | **Weakened in its simple form**: central hydrophobicity is null and sign-inconsistent at M1/M2. I/L/V are same-sign but non-significant at M2 (+0.10/+0.15/+0.17), so a broader aromatic/positional version is not excluded. Also: DS8 is unsorted bulk blood, so a thymic-selection mechanism would have to be visible repertoire-wide. |
| E4 | **Cell-subset composition** (CD4/CD8, naive/memory, Treg). | A memory/expansion-driven mechanism predicts T1D repertoires to be *more* clonal. [OBS] T1D have **more** unique sequences but **lower** mean templates/row (SMD -0.48) and lower max templates (-0.45), i.e. flatter. Decisive cheap test: within-repertoire contrast of composition between singleton and expanded strata. | Predicts the wrong direction on clonality for a memory story; a naive-skew version remains possible. [OFF Vandoren 2026, p.11] in 242 arthritis repertoires, V/J usage variation was dominated by technical factors and **exceeded CD4+ vs CD8+ differences**, so subset composition need not dominate usage-level signals. |
| E5 | **Age / thymic-output residual.** Age is the largest imbalance (median 16.8 vs 31.6; age-only OOF AUC 0.77) and N-addition and naive fraction change with age [IK]. | If residual, effect should weaken in finely age-matched comparisons and show a strong monotone age gradient within negatives alone. | Partly addressed: M1 uses a 4-df age spline; the effect is present in both age strata and is *larger* in >=18; the age interaction is null. Not fully resolved — T1D are still younger within strata. Cheap fix: age-caliper-matched subcohort. |
| E6 | **HLA-driven thymic selection.** HLA adjustment removes ~35% of the M1 effect (+0.334 -> +0.215). | Decisive and **label-free**: among negatives only, DQ8/DQ2 (or DQ6.2) carriers should themselves differ in central aromatic fraction, in the right direction and by enough to account for the attenuation. | Explains part at most; effect persists at M2, in HLA-complete cases, and without an HLA interaction. The M1->M2 attenuation could equally be collinearity (HLA is a strong label proxy). |
| E7 | **Technical / processing differences between case and control collections.** | If protocol-driven, the composition shift should track the measured pipeline proxies within label and attenuate when they are adjusted for. [OBS] several proxies differ by label at SMD 0.2-0.3 — the *same order as the effect itself*: `frac V slash` -0.24, `n distinct V` +0.26, `frac V unknown` +0.26, `frac D unknown` +0.20. | **Partially addressed**: shift survives excluding the 128-repertoire batch cluster, and the AA block survives COVX (which contains the proxies). But the aromatic feature itself at COVX was not reported, and unmeasured protocol/chemistry/collection-period effects cannot be probed — no batch IDs exist. [OFF Vandoren 2026, p.11] protocol and sequencing-run batch effects cause subtle, reproducible composition shifts that persist despite standard QC. **Unresolvable limitation.** |
| E8 | **Disease-state effects** (hyperglycaemia, insulin, recent onset, activation). | No testable handle: disease duration, autoantibodies, treatment and HbA1c are all unavailable. Weak indirect argument: activation would predict more clonal expansion, and T1D repertoires are flatter. | **Untestable in DS8.** Must stay on the list, not be dismissed. |

### 2.4 My ranking of explanations
E1 (V/J + window artefact) > E2 (junctional contribution) > E7 (technical) > E6 (HLA) > E5 (age
residual) > E4 (subset) > E3 (self-reactivity) > E8 (disease state, untestable).

Note on acceptance [R]: ranking these alternatives is **not** a reason to withhold the finding. A
+0.2 SD repertoire-level association that survives age, sex, depth, batch and HLA adjustment at
BH q < 0.05, with the same direction against both CTRL and FDR and in both age strata, is a valid
statistical association. It should be reported as such, with the mechanism explicitly open and with
E1/E7 flagged as the specific unaddressed threats.

## 3. "TCR summaries add no discrimination over covariates" [OBS, c1x_cv_full.log]
- Association without incremental discrimination is internally coherent [R]. A ~0.2 SD shift in one
  summary cannot add appreciable AUC to a covariate model already at 0.811 whose covariates (age
  spline AUC 0.771, HLA 0.678) are directly measured and are the dominant axes. Correspondingly the
  H12 block retains an *association* given COV (Bonferroni p = 0.0077) while dAUC(COV+T_H12 - COV)
  = -0.0084 [-0.0296, +0.0121].
- T_AA alone is the best single TCR block (OOF AUC 0.729, 10-repeat mean 0.731) but is largely a
  noisy re-encoding of age/HLA/depth. The 100-permutation null (mean 0.501) rules out leakage.
- **Caution I want on record**: dAUC(COVX+T_H12 - COVX) = +0.0114 [-0.0033, +0.0271] and is positive
  in 10/10 seeds (mean +0.0126). This should *not* be read as independent TCR information: COVX
  alone is slightly worse than COV (0.8102 vs 0.8111), so the gain plausibly reflects a
  baseline-noise / regularisation interaction against a weaker baseline, and COV was the
  pre-specified baseline. Statistics should confirm or refute this reading.
- Biological reading [R]: in unsorted peripheral-blood TCRb, repertoire-level summaries are
  dominated by host and technical factors. That is exactly what is expected if the disease-relevant
  cells are rare.

## 4. The public exact-sequence null [OBS, c2_results.md]
- The size artefact is a sufficient explanation of the marginal excess (T1D ~11% more unique
  sequences; thinning removes the excess; P1/P2 conditional tests unsupported).
- Why a genuine islet-reactive public signal would be very hard to detect here [R, order of
  magnitude only]: ~1e5 unique junctions per repertoire; islet-antigen-specific CD4 T cells
  circulate at roughly 1e-5 to 1e-6 of CD4 T cells [IK]; their CDR3b are highly diverse; and exact
  amino-acid identity across donors is the strictest possible matching criterion. For scale, a
  chronic massively expanded exposure (CMV) in a cohort of comparable design reached burden AUC
  0.699 and DeepRC 0.831 with witness rates down to ~0.01% [OFF Widrich et al. 2020, NeurIPS,
  Table 1]. An islet-autoimmune blood signal should be far weaker than that benchmark.
- Convergent published caution: Eugster et al. 2024 Nat Commun [EPMC D1, PMID 39472557, PMCID
  PMC11522472, DOI 10.1038/s41467-024-53255-9] found GAD65-specific truly naive T cells in healthy
  donors as well as patients with similar effector/memory ratios; the reported difference was in
  clonal size, not presence. Presence/absence of islet-reactive-like sequences is therefore expected
  to be a poor discriminator.
- [OFF Vandoren 2026, sec. 3.3 and 3.4.3] public clonotypes can arise from V(D)J recombination bias
  and thymic selection without shared antigen exposure, and enrichment methods that ignore
  generation probability may misattribute them to antigen-driven selection. Any future sequence- or
  cluster-level screen should use a Pgen-aware or convergence-based null (Pogorelyy frameworks,
  refs 58-59 therein; cited secondarily, not retrieved).
- Honest limitation: non-significance is not absence. Power at plausible witness rates is low and
  the size-equalising sensitivity analysis discards ~50% of occurrences.
- Note on coupling to section 2 [R]: shorter / low-insertion CDR3s have higher generation
  probability and are more public, so a junctional-contribution difference (E2) and publicness are
  mechanically linked. The c2 characterisation found no length or V-family shift in candidates vs
  incidence-matched background, which argues against a strong coupling here.

## 5. The DQ6.2-linked NEG-enriched clonotype [OBS, c2_results.md sec. 6]
- Reading: a genuine **HLA-restricted public TCRb**. Group incidence (T1D 2/298, CTRL 16/131, SDR
  5/46, FDR 43/433) parallels DQB1*06:02 carriage (0.03 / 0.29 / 0.26 / 0.17), the HLA association
  within negatives is extreme, and significance is lost under age/size/HLA conditioning. Its label
  association is attributable to depletion of the protective DR15-DQ6.2 haplotype in T1D
  ([IK] for DQB1*06:02 being dominantly protective in T1D; the carriage frequencies are DS8 [OBS]).
- Three reasons this is scientifically useful [R]:
  1. **Positive control / sensitivity calibration.** The screen demonstrably reaches FWER
     significance for an HLA-scale public-TCR effect in this dataset. The absence of any
     FWER-significant T1D-enriched sequence therefore places an informal upper bound: if
     disease-specific public sequences exist here, their repertoire-level effects are smaller than
     this HLA effect.
  2. **It identifies the dominant axis.** HLA, not disease, organises public TCRb incidence in DS8;
     the A_dn set as a whole behaves the same way (ratio burden AUC 0.789 in DQ6.2 carriers).
  3. **Mirror image on the other side.** T1D-enriched candidates being age-linked and partly
     DR4-linked is the same phenomenon with the label signs reversed.
- Limits on mechanism: the restricting element cannot be resolved, because
  DRB1*15:01-DRB5*01:01-DQA1*01:02-DQB1*06:02 is a tightly linked haplotype [IK]; DR15, DR51 or
  DQ6.2 are all candidates. TRB (chr7) and HLA (chr6) are not in LD, so germline linkage between the
  TCR and HLA is not an explanation; HLA restriction (or a haplotype-linked non-HLA gene) is the
  natural reading.
- **Alternative not excluded**: ancestry stratification. DR15-DQ6.2 frequency varies between
  populations, and ancestry also shapes TRB germline and public-clonotype frequencies. Ancestry is
  unavailable in DS8, so part of such an association could be population-genetic rather than
  restriction-driven.

## 6. Cycle-3 candidates (ranked; methods are Statistics' choice)

### C3-A. Germline-anchored decomposition of the composition shift — rank 1, cheap/moderate
- **Rationale.** This is the fork that decides whether the one surviving conditional finding is a
  V/J-usage-plus-window artefact (E1), a recombination-level germline trait (E2) or a
  selection-like positional signal (E3). Composition should be measured relative to the **called V
  and J germline contributions** rather than at a fixed offset, and conditional on V-family x J-gene
  usage and on the length distribution. The V/J-adjusted analogue was computed for length but never
  for composition.
- **Unit.** Repertoire. Germline attribution is a representation step; sequences are never units of
  inference.
- **Supports E2** if the shift survives V/J and length conditioning, localises to the non-germline
  core, and co-varies with `frac_D_unknown` / D-attributable segment length.
  **Supports E1** if it collapses under V/J + length conditioning or localises to
  germline-attributable positions. **Supports E3** if it is positionally focal and extends to
  aliphatic hydrophobics.
- **Key confounders.** Ambiguous v_call (15.6% family-only, 6.2% slash) and 22% unknown d_call;
  germline prefixes/suffixes must be derived label-free (e.g. dataset-wide consensus per gene) and
  documented; 0.14% junctions not starting C and 0.39% not ending F/W; the GC-bias degeneracy of
  section 2.2 remains unresolvable.
- **Cost.** Cheap to moderate: one streaming pass; some features already cached.

### C3-B. Within-repertoire self-controlled contrasts (expanded vs singleton; public vs private) — rank 2, cheap
- **Rationale.** Donor-level technical, depth and demographic factors are shared by two strata of
  the *same* repertoire, so a difference-in-differences cancels them. A selection/antigen-driven
  shift should concentrate in the expanded and/or public stratum; a recombination-level or
  protocol-level shift should be uniform across strata. This is the cheapest available design that
  attacks E4 and E7 simultaneously.
- **Unit.** Repertoire; outcome is the within-repertoire between-strata difference.
- **Supports selection** if the label effect on the within-repertoire difference is non-zero and
  larger in the expanded/public stratum. **Weakens selection** if the within-repertoire difference
  shows no label effect while the overall level does — that would mark the effect as a uniform,
  donor-level property.
- **Key confounders.** Templates are not established as abundance (data contract), so "expanded" is
  a proxy only; publicness is transductive and depth-dependent, so strata must be label-free and
  depth-matched; the two strata differ compositionally at baseline.
- **Cost.** Cheap; can reuse the c2 incidence checkpoint for publicness.

### C3-C. HLA-anchored expectation model fitted in negatives only, tested on T1D — rank 3, moderate
- **Rationale.** Reframes HLA from nuisance to anchor, which the protocol explicitly permits. Fit
  feature ~ HLA (+ age, sex, depth) using **negatives only** — never seeing a positive label — then
  ask whether T1D repertoires deviate from their HLA-predicted expectation. This also delivers the
  decisive label-free test for E6: does risk HLA by itself shift central aromatic content?
- **Unit.** Repertoire; outcome is the residual from the negative-trained expectation.
- **Supports a disease-associated component** if T1D residuals are shifted while the HLA->feature
  map is itself well estimated, and if the residual shift is similar in DQ8+, DQ2+ and DQ-neutral
  T1D. **Reclassifies as HLA-imprinted** if the negative-trained map reproduces the T1D shift.
- **Key confounders.** Negatives are not population controls — 433 FDR are relatives of probands and
  are HLA-enriched, so the negative-trained map is partly an "at-risk" map, and some FDR may be
  preclinical; HLA coding assumptions A1-A3; 44 untyped repertoires; ancestry unavailable.
- **Cost.** Moderate.

### C3-D. Similarity-neighbourhood / convergent-family representation — rank 4, costly
- **Rationale.** Distinct from both the summary-composition family and exact-sequence incidence.
  Exact amino-acid identity is the strictest criterion and is precisely the representation already
  shown to be uninformative here; convergent recognition usually appears as groups of *similar*
  CDR3b. [OFF Vandoren 2026, sec. 3.2-3.3] clustering aggregates similar TCRs to raise statistical
  power, and combining it with a recombination-aware convergence null separates antigen-driven
  selection from generation bias. [OFF Chronister et al. 2021, Front Immunol 12:640725,
  DOI 10.3389/fimmu.2021.640725] bounds the inference: at a TCRMatch cutoff of 0.94, recall 0.213
  and precision 0.532 for shared epitope — informative but roughly a coin flip per match, so
  clusters are **candidate families, not specificity calls**.
- **Unit.** Repertoire (occupancy of label-free-defined clusters). Cluster definition must be
  label-free; any label-aware selection only inside training folds.
- **Supports** if cluster-level incidence shows age/size/HLA-conditional enrichment that exact
  sequences did not, recurring across folds, not explained by HLA markers among negatives.
  **Weakens** if cluster enrichment behaves exactly like the exact-sequence result (size-driven,
  vanishing under conditioning) — an informative negative that closes the "only exact matching was
  tried" objection.
- **Key confounders.** Neighbourhood density is strongly depth-dependent, so size equalisation is
  essential; near-neighbour counts are inflated by short, low-insertion, high-Pgen CDR3s, which
  couples this directly to C3-A; unrecoverable family relatedness; 51.9M distinct junctions means
  the candidate space must be restricted label-free (incidence >=2 or >=5: 8.15M / 2.12M) and
  length/V-blocked.
- **Cost.** Costly. Commit only if C3-A/B complete quickly and a feasibility estimate is produced
  first; otherwise prefer the cheaper candidates.

**Cheap add-on, not a separate candidate**: an age-caliper-matched subcohort re-test of the
surviving composition endpoints, plus the within-negatives age gradient of central aromatic
fraction (addresses E5 directly).

## 7. What I would not prioritise
- Further threshold or variant tuning within exact-sequence incidence (c2's own recommendation 3
  agrees).
- Any claim of islet-antigen specificity, cell subset or mechanism from CDR3b alone
  ([OFF Chronister 2021]; [OFF Vandoren 2026 sec. 3.4.4]: top-down methods do not measure antigen
  specificity, and clustering suggests shared structural features without guaranteeing shared
  specificity).
- Templates-derived clonality as a primary endpoint (not established as abundance).

## 8. Assumptions, uncertainties and boundaries
- Unverified this session and labelled [IK] throughout: TRBD/TRBJ germline sequences; the
  hydrophobic-CDR3 self-reactivity literature; DQB1*06:02 protection and DR15 haplotype linkage;
  islet-specific T-cell frequencies in blood; age effects on N-addition.
- Unresolvable in DS8: batch/protocol identity, family structure, ancestry, cell subset, disease
  duration/treatment, nucleotide sequences (hence GC-bias vs junctional-contribution degeneracy),
  productive-only status.
- All results interpreted here are in-sample discovery on a single dataset. Internal CV and
  permutation nulls are not independent validation, and literature agreement is not validation.
