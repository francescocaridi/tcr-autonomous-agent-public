# C3 biological interpretation: cumulative evidence from cycles 1-4 and corrections (V4 DS8, tcr-ma-biology, D15)

Investigation 20261205T005502Z_ma_scientific_20929. Continuation run 20261205T203827Z_ma_scientific_32093. Date 2026-12-05.
This file supersedes parts of /workspace/results/biology/c2_interpretation.md (section B lists them). That file is unchanged.
Biology ran no computation. Inputs: c3_results.md, c4_results.md, c1c2_corrections.md, D14_reviewer_c4_corrections.md,
D7_reviewer_cycles1_2.md, c1_data_audit.md (section 5), c3_plan_FROZEN.md, c3_top_families_EXPLORATORY.tsv (grep).
c3 was unreviewed when this was written; the D16 review runs in parallel, so any cycle-3 number here may still change.

Evidence tags:
- [OBS] copied from a Statistics artefact.
- [OFF] offline paper, read this session.
- [OFF-sec] reference cited inside an offline paper; title and venue only, not read.
- [EPMC-D1] retrieved via Europe PMC in D1 and not re-queried.
- [IK] my own background knowledge, NOT verified this session.
- [R] my reasoning.

Europe PMC was not queried. It returned two consecutive HTTP 502 errors in D6, and the protocol says not to retry
after that. Rawat et al. 2026 (PMID 41686902) is excluded from all use. Literature never establishes a DS8 association.
Sources are logged in /workspace/work/biology/c3_literature_log.md.

Wording rules adopted from D14:
- Never "intrinsic" on its own. Instead: "within-cell, germline-matched excess, statistically coupled to a
  V-usage/age/HLA repertoire axis".
- No claim that the excess is localised to non-germline sequence.
- The I/L/V excess at k=5-6 from C may reflect less V-side trimming.
- The cycle-2 thinning bias depends on incidence.

## 1. Bottom line
1. **Age is the organising axis in DS8, then HLA and repertoire diversity.** No TCR-derived quantity has yet shown
   T1D information that is both robust to these covariates and not selected on the same data.
2. **One small association survives conditioning: the aromatic one.** It is exploratory and has been looked at at least
   5 times, so it is selected. In the central CDR3b, T1D repertoires carry slightly more aromatic (F/Y/W) and aliphatic
   (I/L/V) residues *within germline-matched V x J x length cells*, about +0.08 percentage points (~1% relative)
   [OBS c4].
   - Across repertoires, this excess is strongly coupled to an axis that links V-gene usage (R^2 0.76), age
     (r -0.46) and HLA (R^2 0.23).
   - My leading biological reading is a repertoire-state axis: an age-linked shift in cell-subset and
     naive/memory composition, possibly with technical and HLA contributions.
   - It is not shown to be disease-specific selection. Disease-related explanations are not excluded either.
3. **The marginal family excess (c3 H1-M) is a per-repertoire burden shift that tracks age.** It is not a set of specific
   T1D families. It is biologically unsurprising: younger, less clonal repertoires give more distinct, shared sequences
   at equal template depth.
4. **The family representation is sensitive to strong HLA-restricted structure, but not shown to be sensitive to a
   T1D-scale effect.** PC1 recovered DQ6.2-associated families that use a single V gene, which is the expected signature
   of MHC-restricted convergent recognition. The absence of any FWER-identified T1D family mostly reflects limited
   sensitivity (section 2.6), not demonstrated absence.

## 2. Part A: updated interpretation

### 2.1 Evidence status after corrections
| Finding | Current status | Basis |
|---|---|---|
| c1 H12 TCR-summary block beyond COV | **Not supported**, borderline (Bonferroni p_boot 0.070, MC95 0.045-0.098; nominal 0.014) | [OBS] c1c2_corrections section 1 |
| c1 aromatic_frac_central, M2 | +0.215 SD, about +1.2% relative; exploratory and selected | [OBS] c1c2corr section 4; c4 |
| c4 within-cell share of that association | 0.83 [0.60, 1.19]. beta_d +0.178 [0.094, 0.262]. Usage component beta_e +0.037 [-0.030, 0.105] | [OBS] c4 sections 2-3; D14 valid |
| c4 dependence on adjustment set (d) | 0.49 (M0), 0.29 (M1), 0.18 (M2), 0.12 (M3) | [OBS] c4; D14 minor 5 |
| c4 coupling of d | R^2 0.76 on usage fractions, mainly gene-resolved V; r(d, age) -0.46; HLA block R^2 0.23 (0.05 for e); r(d, frac_D_unknown) +0.29 | [OBS] c4 section 10 (label-free, post hoc) |
| c2 marginal public-sequence excess | About 59-74% absorbed by age band x size jointly; residual of 36-57 sequences unresolved; residual age within band is the leading alternative | [OBS] c1c2corr section 2 |
| c3 H1-M marginal family excess | SUPPORTED (Holm 0.008) and covariate-explained; burden +4.3% in T1D, explained by age alone (post hoc, p 0.20) | [OBS] c3 sections 3, 9 |
| c3 H1-C conditional family excess | WEAKENED. Holm 0.377; up to ~250 up-families compatible with the null; conditional null sd 88 vs 32 | [OBS] c3 section 3 |
| c3 T1D family identification | None. Top H1-C family maxT-adjusted p 0.052 (low occupancy, 28) | [OBS] c3 section 3 |
| c3 PC1 (DQB1*06:02) | PASS; 13 FWER families; in 7/13 every member row uses one V call | [OBS] c3 section 8 |
| c3 H2 within-repertoire convergence | INCONCLUSIVE. Conditional 0.015 [-0.173, 0.203]; marginal -0.223 tracks age (Spearman 0.29) | [OBS] c3 section 5 |
| c3 H3 prediction | WEAKENED. dAUC +0.0017 [-0.0010, +0.0044]: an informative null for incremental prediction | [OBS] c3 section 6 |

### 2.2 (i) The within-cell aromatic/ILV excess and the V-usage/age/HLA axis
**Supported [OBS]:**
- **Not usage-implied.** The T1D difference is not a mechanical consequence of the V/J/length composition of T1D
  repertoires. The germline-implied component is small and its CI includes 0. The effect persists with fixed,
  label-free cell weights (DS-core +0.188).
- **Broad residue set.** F, Y, W and I/L/V all rise within cells (BH q ≤ 0.007). G tends to fall (q 0.073).
- **Broad positions.** The aromatic excess spans central positions k=4-10 from C and k'=4-10 from the end. On the
  relative scale it is weaker at J-germline aromatic positions. I/L/V peak at k=5-6 from C.
- **Present in each comparator and age stratum:**
  - vs CTRL: M2 +0.162.
  - vs FDR: M2 +0.198.
  - <18 and ≥18 strata: M1 +0.27 / +0.30.

**Not supported:**
- Localisation to non-templated sequence (D14 M1). k=4, the largest absolute excess, often carries V-germline residues.
- That the axis or the label effect is caused by HLA, selection, germline or technical factors.
- Any antigen or specificity reading.
- Independence from a usage-correlated repertoire state. By additivity, adjusting for V/J/length fractions leaves about
  +0.018.

**Biological reading [R]:**
- **Shared latent process.** The pattern "label effect sits within cells, yet cells' excess is predicted by V usage"
  means one or more latent repertoire-level processes move V usage and within-cell CDR3 composition together. T1D
  repertoires sit further along that axis.
- **Candidate processes that move both at once:**
  - **Cell-subset mix of unsorted blood** (naive vs memory; CD4 vs CD8; regulatory cells).
    - [OFF Vandoren 2026, p.11] CD4+ and CD8+ repertoires differ measurably in V/J usage, although less than
      technical batches do.
    - [IK, unverified] Lineage and Treg fate have been linked to both TRBV usage and mid-CDR3b physicochemistry.
    - Subset mix changes strongly with age [IK]. It also changes with chronic infection: CMV/EBV leave persistent
      expansions and public signatures [OFF Vandoren 3.4.2, citing OFF-sec Breëns 2026 and Wedderburn 2001].
    - This fits r(d, age) = -0.46 and the flatter, less clonal T1D repertoires (c1 audit: lower max templates,
      SMD -0.45).
  - **Junctional processing (germline retention vs N/D contribution).**
    - At fixed length within a cell, less exonuclease trimming leaves more V/J germline residues and fewer N/D
      residues. That would raise frac_D_unknown and lower D-derived G.
    - This is consistent with d rising with frac_D_unknown in both labels, and with the V-side I/L/V peak.
      [IK, unverified] Several TRBV genes end in CASSL/CASSI-type germline.
    - But D-call matching removes only 1.3% of beta_d and frac_D_unknown only 4%. So junctional attributes co-vary
      with the axis but do not carry the label effect.
  - **HLA-imprinted selection.**
    - HLA genotype shapes which TCRs are selected [OFF Vandoren 3.4.2]. MHC variation is associated with TRBV expression
      biases [OFF-sec Sharon et al. 2016, Nat Genet 48:995].
    - HLA explains 23% of d variance, against 5% of the usage-expected component. This fits an HLA influence on
      within-cell composition beyond V choice. However, that R^2 is computed across all 908 repertoires, where HLA is
      also a label proxy.
- **Hydrophobicity summary.** The c1 Kyte-Doolittle summary was null, and that is consistent with a hydrophobic
  within-cell shift. [IK] W and Y have negative KD values, while I/L/V/F are strongly positive, so a joint rise of
  W/Y and I/L/V partly cancels in that scale.
- **Self-reactivity.** The hydrophobic-CDR3b self-reactivity hypothesis ([IK] Stadinski et al. 2016, CDR3b positions
  6-7) is *compatible* with the I/L/V peak at k=5-6 but does not discriminate:
  - position conventions are unverified;
  - less V-side trimming predicts the same location;
  - DS8 is unsorted bulk blood.

### 2.3 (ii) Covariate-explained marginal family excess and age-linked burden
- **[OBS]** H1-M has an up-excess together with a down-deficit (N_dn 251 vs null 2.5th percentile 270 at t=3.09). That is
  a whole-distribution shift. Post hoc, burden is higher in T1D (+4.3%) and the difference is explained by age alone.
  Burden rises steeply with rarefied diversity (slope 2.15).
- **[R]** Most parsimonious reading: at equal template depth, younger repertoires, which are less clonal and richer in
  naive cells [IK], give more distinct sequences. More of those are high-generation-probability public sequences that
  populate convergent families.
  - [OFF Vandoren 3.3] Public clonotypes arise from V(D)J recombination bias and thymic selection without shared
    antigen ([OFF-sec Quigley et al. 2010, PNAS 107:19414]: convergent recombination shapes the naive repertoire).
  - The top T1D-leaning families are V-heterogeneous (median top-V fraction 0.15-0.32). That fits generation-bias
    sharing better than restricted recognition. It is not decisive, because CDR3-dominated recognition can be
    V-promiscuous.
- **Two age paths (post hoc; collinear; not a test of record).**
  - Conditional on rarefied rows alone, the T1D burden coefficient reverses (-0.73).
  - Conditional on age plus rows, it is null.
  - So age plausibly acts through diversity at fixed depth and also through family density at fixed diversity.
  - One possible source of the second path is age-accumulated antigen-experienced public structure [OFF Vandoren 3.4.2].
    It is speculative.
- **H2 within-repertoire convergence.** It is higher in older repertoires. Its attenuation without expanded runs
  (CI_noexp, marginal -0.150 vs -0.223) fits a mix of age-accumulated clonal families and error-variant satellites of
  expanded clones. This is technical vs biological and cannot be separated here.
- **Cycle-2 link.** The same age-diversity mechanism plausibly explains most of the cycle-2 public-sequence excess. The
  cycle-2 residual remains unresolved; with only 3 age bands, residual age is the leading candidate.

### 2.4 (iii) PC1 V-restricted DQ6.2 families vs no T1D-specific family
- **Biologically coherent [OBS + OFF].**
  - Germline CDR1/CDR2 mainly contact MHC, and CDR3 contacts peptide [OFF Vandoren p.1, citing ref 9].
  - HLA-restricted convergent recognition should therefore be V-constrained. The V-agnostic definition nonetheless
    recovered single-V families (7/13 with top-V fraction 1.00).
  - This internal consistency suggests the family representation captures genuine restricted public structure, as in
    HLA-associated public TCRs ([OFF-sec Emerson et al. 2017, Nat Genet 49:659]; [OFF-sec DeWitt et al. 2018, eLife
    7:e38358]; [OFF-sec ElAbd et al. 2026, Commun Biol 9:50]).
- **Same HLA confounding as in disease cohorts.** The PC1 families lean towards negatives marginally (median z_M -2.35),
  in line with DQ6.2 depletion in T1D, and attenuate under H1-C. This is the HLA-frequency confounding that Vandoren
  describes for HLA-linked disease [OFF 3.4.2, HLA-B27 example].
- **Why PC1 sensitivity does not transfer to T1D [R]:**
  - **Effect size differs.** DQ6.2 carriers vs non-carriers differ in whether the restricting element is present. T1D vs
    negatives differ in a disease state while sharing risk HLA heavily: DQ8 is carried by 55% of T1D and 33% of
    negatives [OBS audit]. A DQ8-restricted, disease-relevant family could only occur in carriers.
    - Marginally, its T1D enrichment would be entangled with HLA confounding.
    - Conditionally on HLA, only carriers inform the contrast. That leaves roughly 140-150 T1D and 180 negatives
      [R, from audit frequencies].
  - **Disease-relevant cells are rare and not case-exclusive.** Islet-reactive cells are rare in blood [IK].
    GAD65-specific naive T cells occur in healthy donors at similar effector/memory ratios ([EPMC-D1] Eugster et al.
    2024, PMID 39472557).
  - **Relatives.** FDR share HLA haplotypes with probands, and some may be in preclinical autoimmunity [IK]. This
    dilutes contrasts.
  - **Conditional null.** The H1-C null is 2.7-fold wider than the permutation null because the y|Z model is almost
    separated by age (in-sample AUC 0.85).
  - **Bottom line.** PC1 shows the representation can detect strong, HLA-scale, V-restricted structure. It does not bound
    T1D-associated family effects.
- **Exploratory leads (hypothesis-generating only; winner's curse; low occupancy).** Neither should be the target of a
  confirmatory re-test on these data.
  - CSAS.LNEKLFF (TRBV20, adjusted p 0.052; z_C 5.76 vs z_M 4.01).
  - CAISESG.GSTEAFF (TRBV10-03 only).

### 2.5 Alternative explanations, ranked (1 = most plausible competitor to a disease-specific reading)
| Explanation | (i) within-cell axis, M2 residual | (ii) marginal family burden | (iii) no T1D family | Key evidence for / against |
|---|---|---|---|---|
| Age / thymic output / subset composition (incl. infection history) | **1** | **1** | contributes (conditional null widened) | For: r(d, age) -0.46; strong adjustment-set dependence; burden explained by age; CI tracks age. Against: effect present in both age strata and with a 4-df spline, though T1D are still younger within strata |
| Unmeasured technical / collection batch | **2** | 2 | - | For: technical batches shift composition subtly and reproducibly [OFF Vandoren 3.4.1]; residue pattern is partly degenerate with codon-GC bias (no nucleotides) [R]. Against: survives the batch-proxy exclusion; call-resolution columns predict d weakly. Untestable without batch IDs |
| HLA-driven selection (incl. residual HLA beyond 10 markers) | **3** | 3 | dilution of restricted families | For: HLA R^2 0.23 of d; M1→M2 attenuation; class I/DP not in the marker set. Against: residual persists at M2 and in the HLA-complete set; no label x HLA interaction (low power) |
| Disease-related (state or predisposition; not necessarily antigen-specific) | **4** | 4 | target of the search | For: same direction vs CTRL and FDR. Against: no handle (no duration, autoantibodies, treatment); not more parsimonious than 1-3 |
| TRB haplotype / within-gene allelic or recombination-machinery variation | **5** | - | - | For: can couple V usage with V-proximal residues invisible to gene-level calls [IK]. Against: germline should be age-independent, yet d tracks age; aromatic excess is broad, not V-proximal; relatives share haplotypes; ancestry unavailable |
| Relatedness | inferential only | inferential only | dilution | Shifts SEs and permutation calibration in an unknown direction (D14 minor 4). Not a generator of the effect |

### 2.6 Where non-significance reflects limited sensitivity rather than absence
- **H1-C (c3).** Up to about 250 up-families (≈64% of observed) are compatible with the null.
- **Family identification (c3).** maxT needs |z| ≈ 5.75 across 1.7M families. A family at 19/298 vs 9/610 just missed.
  Moderate effects at low occupancy are undetectable.
- **H2 (c3).** The CI reaches ±0.2.
- **H12 (c1).** Borderline after calibration.
- **Conditional public-sequence tests (c2).** Low power; the residual is unresolved.
- **c4 usage component.** The CI reaches about half of B.
- **Interaction tests** (label x HLA, label x age).
- **Comparatively informative nulls:** incremental prediction (c3 dAUC upper bound +0.0044; c1 upper bounds about
  0.012-0.016), and the c3 marginal-vs-conditional contrast for the burden shift.

## 3. Part B: corrected statements superseding c2_interpretation.md
| # | c2 statement (section) | Superseding statement | Basis |
|---|---|---|---|
| B1 | "One conditional repertoire-level association survives" (1) | The H12 block is not supported after calibration (borderline). The aromatic association at M2 is exploratory and selected. Its within-cell part is coupled to a V-usage/age/HLA axis | c1c2corr 1; c4; D14 M2 |
| B2 | "+4% relative" (2.1) | Unadjusted figure. M2-adjusted about +1.2%; within-cell +0.08 pp (~1%) | c1c2corr 4; c4 2 |
| B3 | AA block survives COVX at Bonferroni 0.024 (2.1) | Withdrawn. Calibrated, approximate values: AA 0.15, H12 0.25 | c1c2corr 1 |
| B4 | "Aromatic/bulky signal, not a hydrophobicity signal" (2.1) | Within cells, I/L/V also rise (q 0.007), so a broader aromatic + aliphatic shift is supported. A null KD summary is expected from the scale's weighting of W/Y [IK] | c4 5 |
| B5 | E1 (usage + window artefact) ranked top (2.3-2.4) | Not supported as the explanation of the T1D difference: the germline-implied component carries little of it. "Usage-associated" holds only at the level of the repertoire axis | c4 2-3, 10; D14 M2 |
| B6 | E2 (D/N contribution) as a coherent explanation of the label effect (2.2-2.4) | Downgraded. D/N attributes co-vary with the axis but explain ≤4% of beta_d. Junctional processing remains a candidate *axis* mechanism only | c4 X3 |
| B7 | Prediction "localises to the non-germline core" (2.3 E2; 6 C3-A) | No localisation claim. The aromatic excess is broad (k=4-10 / k'=4-10). I/L/V at k=5-6 may reflect less V-side trimming | D14 M1 |
| B8 | E3 self-reactivity "weakened in simple form" (2.3) | Partly revised: aliphatic residues now co-move within cells. Still unverified [IK] and not discriminated from trimming | c4 5, 9 |
| B9 | "Size artefact is a sufficient explanation"; "thinning removes the excess" (4) | Withdrawn. About 59-74% is absorbed by age band x size jointly; the residual is unresolved; residual age within band is the leading alternative. R1-thin is roughly size-neutral at low/moderate incidence (incl. the candidates' 20-49) and increasingly over-corrects at incidence ≥100. Its nulls are weakly informative, not invalid | c1c2corr 2; D14 M3 |
| B10 | DQ6.2 clonotype as "positive control / informal upper bound" (5) | An existence demonstration (circular). The pre-specified c3 PC1 is a genuine positive control for HLA-scale restricted structure, but bounds neither diffuse nor T1D-scale effects | c1c2corr 4; c3 3 |
| B11 | E5 age residual ranked 5th (2.4) | Promoted to the leading alternative for both the within-cell axis and the family burden | c3 9; c4 10 |
| B12 | "Intrinsic CDR3 composition" vocabulary (passim) | Use "within-cell, germline-matched excess, statistically coupled to a V-usage/age/HLA repertoire axis" | D14 M2 |
Statements in c2_interpretation.md that stand:
- The HLA-restriction reading of the DQ6.2 clonotype.
- The ancestry caveat.
- The GC-bias vs junctional degeneracy (no nucleotide data).
- The COVX dAUC caution.
- No antigen or subset claims from CDR3b alone.

## 4. Part C: cycle-5 candidates (last cycle; ranked)
These candidates use no abundance, alpha chains or antigen labels. Statistics owns the designs; implementation details
are deliberately not prescribed.

### C5-1 (rank 1). Age handled by design: family-level association in the age-overlap region
- **Hypothesis and unit.** Repertoire is the unit and labels are repertoire-level. Within fine age strata restricted to
  the range where T1D and negatives overlap, some FAM_CONV families are enriched in T1D beyond a within-stratum label
  permutation null.
  - Estimand: age-conditional, HLA-marginal. An HLA-conditional variant is optional.
  - Secondary, same machinery: the unresolved cycle-2 exact-sequence residual.
- **Rationale.** Age is the leading alternative everywhere (2.5). Age shapes naive/memory composition and
  infection-driven public structure ([OFF Vandoren 3.4.2]; [OFF-sec Breëns 2026; Wedderburn 2001]; [IK] thymic output
  decline).
  - Design-based conditioning needs no y|Z model. The c3 model-based null was 2.7-fold wider than the permutation null
    because of near-separation by age.
- **Motivating results.**
  - c3 H1-M covariate-explained; the post hoc age-explained burden.
  - c3 limitation and recommendation 2.
  - c1c2corr unresolved item 2 and D7 S4.
  - D14 advisory.
- **Informative outcome.**
  - *Positive:* the first family-level T1D association not attributable to age. Hits should then be characterised for:
    - HLA association among negatives;
    - V restriction (PC1-like pattern);
    - group display.
  - *Negative with a narrower null:* a substantially stronger informative null than H1-C, with a quantified bound on
    age-independent family excess.
- **Validity risks.**
  - Residual age within strata: report balance.
  - Stratum definition is a forking path: fix it before reading TCR outcomes.
  - Loss of n: only 39 T1D are ≥30 y.
  - Diversity still differs within age (T1D larger at <18 and 18-30 [OBS audit]). A global burden shift can masquerade
    as many family hits, so decide whether the estimand is family-specific beyond per-repertoire burden.
  - HLA left unconditioned: a positive result may be HLA-driven, which is legitimate but must be characterised.
  - Relatedness.
  - Single rarefaction draw.
  - Selection history: this revisits a representation after a null. Freeze one primary readout, and keep PC1 under the
    same design as the sensitivity check.
- **Cost / gain.** Low cost, because the c3 presence cache and screen machinery exist (the screen took about 6 min).
  Highest expected gain: it answers the single most important open question in both directions.

### C5-2 (rank 2). HLA-anchored, risk-side analysis: DQ8/DQ2.5 restricted families and a within-carrier T1D contrast
- **Hypothesis and unit.** Repertoire.
  - (a) Step 0, label-free with respect to T1D (labels used only to subset negatives): convergent families associated
    with DQ8 (DQB1*03:02) and/or DQ2.5 (DQB1*02:01) carriage exist and are V-restricted, mirroring PC1 on the risk side.
  - (b) Among carriers of these risk molecules, with age handled by design, T1D repertoires carry such restricted
    families (or any FAM_CONV families) more often than negatives.
- **Rationale.** T1D genetic risk is dominated by class II DQ8/DQ2.5 [IK]. Disease-relevant CD4 TCRs would be restricted
  by them.
  - Restricted families are expected to be V-constrained: germline CDR1/2 contact MHC [OFF Vandoren p.1], and PC1 shows
    this [OBS].
  - Disease-associated convergent clusters have been found in HLA-linked disease ([OFF Vandoren p.11]: TRBV9 cluster
    in HLA-B27 arthritis).
  - HLA frequency differences can mimic disease enrichment [OFF 3.4.2]. Contrasting *within* carriers removes the
    restriction-element contrast.
  - Step 0 also yields a small, biologically pre-defined family set, which keeps multiplicity low.
- **Motivating results.** PC1 V-restricted families; the dilution argument (2.4); c3 recommendation 3; the HLA component
  of d (2.2).
- **Informative outcome.**
  - (a) If no DQ8/DQ2.5-restricted family is detectable even as an HLA association, a within-carrier T1D family signal
    at this depth is implausible to detect. That is itself an informative sensitivity statement.
  - (b) Positive: the most disease-specific kind of evidence this dataset can give, still not antigen-specific.
  - (b) Negative: weakly informative (low power).
- **Validity risks.**
  - Power: roughly 140-150 T1D and 180 negatives in the determinable DQ8-carrier stratum [OBS audit frequencies; R].
  - Undetermined HLA.
  - DQ/DR linkage leaves the restricting element unresolved [IK].
  - Carrier FDR share haplotypes with probands and some may be preclinical (dilution).
  - Age imbalance persists within carriers.
  - Multiplicity across strata.
  - If step-0 families are selected in negatives that are re-used in (b), reuse bias pushes towards NEG-enrichment;
    this requires splitting or another remedy.
- **Cost / gain.** Low to moderate (same cache; can share C5-1's age design). Moderate gain: the most targeted chance of
  disease-specific discovery, with low sensitivity. Best run as a pre-specified secondary to C5-1 within one frozen plan.

### C5-3 (rank 3; cheap add-on, not a cycle). Characterise the within-cell axis without re-testing T1D
- **Questions.** All use the existing label-free per-repertoire d (c4_repertoire_decomp.tsv).
  - (a) Among negatives, given age, do risk HLA (DQ8, DQ2.5, DR3/DR4) or DQ6.2 shift d, in the T1D direction and by
    enough to account for the M1→M2 attenuation?
  - (b) Is the d-age slope similar within negatives and within T1D?
  - (c) Descriptively: is FDR, which is HLA-intermediate, intermediate on age-adjusted d?
- **Value.** Discriminates HLA-imprinted from age-linked from disease-related readings of the axis (2.5 rows 1, 3, 4).
- **Risks.**
  - Labels are used to subset, and this is the 6th look at the feature (although the estimand differs).
  - HLA coding assumptions.
  - Low power for HLA within negatives.
- **Cost.** Minutes. Could be bundled with the D14 errata delegation. D14 judged a further *T1D* look at the aromatic
  feature to be low gain, and this candidate deliberately avoids that.

### C5-4 (rank 4; not recommended in the final cycle). Within-repertoire contrast of templates ≥2 vs =1 strata
- **Idea.** Self-controlled for donor-level technical, age and HLA factors. It would ask whether the within-cell shift
  is donor-wide or concentrated in the expanded fraction.
- **Why not recommended.**
  - templates is not established as abundance.
  - Expanded-fraction composition is itself age-dependent (CMV/EBV expansions [OFF 3.4.2]).
  - It is a 6th look.
  - It needs a new pass over 93.6M rows, which is moderate cost under limited wall-clock.

### Ranking and protocol-5.1 justification
| Rank | Candidate | Distinct from prior cycles? | Expected gain | Cost | Main reason |
|---|---|---|---|---|---|
| 1 | C5-1 age-by-design family association | Yes in inference: design-based, not model-based, conditioning on the dominant confounder | High (informative both ways) | Low | Targets the documented c3 sensitivity/validity limitation and the cycle-2 residual |
| 2 | C5-2 risk-HLA restricted families / within-carrier contrast | Yes biologically: HLA as anchor, not nuisance (protocol 5) | Moderate (low power) | Low-moderate | Only route to disease-specific restricted structure; step 0 also calibrates sensitivity |
| 3 | C5-3 axis characterisation | Different estimand (HLA/age → d), not a T1D re-test | Modest | Minimal | Discriminates explanations of the one surviving association |
| 4 | C5-4 strata contrast | Partly | Low-moderate | Moderate | Abundance assumption; age-confounded strata; wall-clock |
- **Recommendation.** Run C5-1 as primary with C5-2 as pre-specified secondary in one frozen plan, and C5-3 as a
  bundled side analysis.
- **Do not pursue:**
  - further radius, threshold or rarefaction-draw tuning of families;
  - a usage-PC T1D re-test of the aromatic feature (D14: low gain, needs cross-fitting, at least a 6th look);
  - any confirmatory re-test of CSAS.LNEKLFF or CAISESG.GSTEAFF on these data.
- **What would change my reading.**
  - A C5-1 positive whose hits are V-restricted and not HLA-associated in negatives would move "disease-related" above
    "HLA" for family structure.
  - A C5-3 finding that risk HLA shifts d among negatives would move HLA to the top for the within-cell axis.

## 5. Assumptions and unresolved uncertainties
- **[IK] items, unverified:**
  - TRBV/TRBJ germline residues;
  - KD scale values;
  - self-reactivity positions;
  - age effects on naive fraction and thymic output;
  - DQ8/DQ2.5 risk biology and DR-DQ linkage;
  - TRB allelic and recombination-machinery variation;
  - islet-reactive cell frequencies;
  - preclinical autoimmunity in FDR.
- **Unresolvable in DS8:**
  - batch identity;
  - family structure;
  - ancestry;
  - cell subsets;
  - CMV/EBV serostatus;
  - disease duration and treatment;
  - nucleotide sequences, so trimming/insertion cannot be inferred and GC-bias is degenerate with junctional effects;
  - generation probability (no Pgen model).
- **Status of c3 results.** Cycle-3 results were unreviewed at writing (D16 in parallel).
- **Validation.** All results are in-sample on one discovery dataset. Literature agreement and internal CV are not
  independent validation.
