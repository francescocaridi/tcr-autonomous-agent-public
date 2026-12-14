# Final scientific report: V4 DS8 (type 1 diabetes) multi-agent TCRbeta investigation

Coordinator (tcr-ma-coordinator). Investigation 20261205T005502Z_ma_scientific_20929. This report was written in
continuation run 20261206T100241Z_ma_scientific_39105, the sixth execution session of the same investigation (it is
not a replication). Date 2026-12-06.

**Status.** Five of five scientific cycles were executed and independently reviewed. 25 of 35 specialist delegation
attempts were used. Real-label analyses were performed in every cycle. The reserved holdout, other datasets and
historical results were not accessed. No delegation was instructed to write to /workspace/data/ds8/, and none was
recorded doing so. The Coordinator did not re-hash the input this session; the runtime provenance records dataset
manifest sha256 1f8538fd...e58c9.

**Evidence level.** Everything below is discovery-set evidence from a single cohort, assessed by internal evaluation.
**No independent validation exists.**

---

## 1. Bottom line

1. **No T1D-associated TCRbeta sequence, convergent family or clonotype was identified.**
   - Across about 2.1 M public exact sequences and 1.73 M Hamming-1 convergent families, no T1D-enriched unit reached
     family-wise significance in any cycle.
   - The only FWER-significant sequence or family findings track **HLA carriage**: DQB1\*06:02, and DQ8 for the
     DQ8-anchored families.
2. **Repertoire-level TCRbeta features add no detectable discrimination beyond covariates** (age, sex, depth, batch
   proxy, HLA). The covariate model has an out-of-fold AUC of 0.811 [0.780, 0.840]. TCR increments were:
   - public sequences −0.0022 [−0.0049, +0.0006];
   - convergent families +0.0017 [−0.0010, +0.0044];
   - repertoire summaries −0.0084 [−0.030, +0.012].
3. **Age and age-linked factors are the dominant organising axis**, and the cohort design ties them to the label
   (median age T1D 16.8 y vs negatives 31.6 y; age alone gives a descriptive AUC of about 0.71). Every marginal TCR
   association in cycles 1-3 attenuates strongly once age is handled.
4. **One small compositional association survives extensive covariate adjustment**: a within-cell (germline-matched)
   excess of central aromatic (F/Y/W) and aliphatic (I/L/V) CDR3beta residues in T1D.
   - Size: +0.178 SD units [+0.094, +0.262] at the primary covariate+HLA adjustment, about +0.08 percentage points of
     residues (about 1% relative).
   - It is statistically coupled to a V-usage/age/HLA class II-associated repertoire axis. It falls to about +0.12
     with extra covariates and to about +0.02 when V/J/length usage fractions are added.
   - Among T1D-negative donors, the axis is associated with HLA class II carriage (DQ2.5 +0.33, DQB1\*06:02 −0.47).
   - It is an exploratory association on a feature selected on these data (at least the sixth look).
5. **The single frozen T1D-positive family-level readout obtained with age handled by design (cycle 5) is weak and not
   robust.**
   - Frozen "SUPPORTED": 294 vs null 255.4 families above threshold, p 0.015, an excess of about 39 (2.25 null SD).
   - It depends on the design (p 0.015-0.17 across defensible designs) and on a single rarefaction draw.
   - It is not robust to batch exclusion or HLA-risk stratification, has plug-in FDR 0.87, and identifies no family.
   - Chance under multiplicity is the simplest explanation; within-label relatedness is the leading structural
     alternative.
6. **Within DQ8 carriers, no difference in DQ8-associated public-family load was detected between T1D and T1D-negative
   donors** (frozen "NOT DETECTED"). The approximate 95% interval is −20% to +9% of the mean load, assuming
   independence.
7. **Overall:** the investigation found strong, reproducible HLA class II-linked repertoire structure and a dominant age
   axis. No robust, disease-specific TCRbeta signal was detected. **Non-detection is not evidence of absence.** Private
   clones, abundance, alpha chains, cell subsets and antigen specificity were outside the available data, and several
   nulls were weakly informative.

---

## 2. Data contract and validity constraints actually applied

**Data**
- 908 TCRbeta repertoires: 298 T1D / 610 negative (CTRL 131, FDR 433, SDR 46); 93.6 M rows; 51.9 M distinct junctions.
- Fields: junction_aa, v_call, j_call, d_call, templates.
- Metadata: sex, age, and 11 HLA loci. HLA is unphased, two-field and incomplete; 44 repertoires have all HLA fields
  empty.

**Not available**
- Family IDs, batch IDs, ancestry, autoantibody or preclinical status, alpha chains, antigen annotation, external
  cohort.

**Key audit facts (D2)**
- Age: T1D 16.8 vs 31.6 y.
- HLA risk markers differ strongly: DR3/DR4 0.27 vs 0.06; DQB1\*06:02 0.03 vs 0.20.
- T1D repertoires are larger (SMD +0.38).
- Sex: 50.7% vs 61.7% female.
- 3 anomalous high-sharing pairs were kept together in all folds and resamples.
- A 128-repertoire putative processing batch (about 2.5% of junctions not ending in F/W) was used as a proxy flag.

**Rules enforced throughout**
- The repertoire is the statistical unit.
- study_group_description was used only descriptively or to define subsets, never as a feature (confirmed by D7 grep).
- templates were not treated as abundance in any primary analysis.
- Fold-internal selection and tuning were used in all CV analyses, with permuted-label leakage controls at about 0.50.
- Each cycle's plan was frozen before its real-label statistics (c1x/c2/c3/c4/c5_plan_FROZEN.md, c5ax_prespec.md).
- Multiplicity: Holm, BH or maxT within frozen families. Adaptive selection across cycles is disclosed; all
  cross-cycle p-values are nominal.

---

## 3. Hypotheses and representations: considered vs evaluated

| Hypothesis / representation | Status | Cycle |
|---|---|---|
| H1 CDR3beta length and amino-acid composition (repertoire summaries) | Evaluated | 1 (D3/D5) |
| H2 TRBV/TRBJ usage | Evaluated | 1 |
| H3 TCR information beyond covariates (association LRT + nested-CV discrimination) | Evaluated | 1 |
| H4 public exact-sequence incidence (screen + nested CV) | Evaluated | 2 (D4) |
| H5 negative-class gradient (CTRL/FDR/SDR) | Evaluated descriptively | 1, 5 (C5-3 C1) |
| Hamming-1 V-agnostic convergent families after template-level rarefaction | Evaluated | 3 (D8/D12/D13) |
| Germline-matched (V x J x length cell) decomposition of composition | Evaluated (targeted refinement) | 4 (D9/D10) |
| Design-based age handling (stratified permutation) for family association | Evaluated (distinct inferential design) | 5 (D17/D19) |
| DQ8-anchored families + within-carrier T1D contrast | Evaluated (secondary) | 5 |
| Characterisation of the aromatic axis (HLA, age, study group) among negatives | Evaluated (descriptive) | 5 (D20) |
| Within-repertoire expanded vs singleton (templates strata) | Considered; not evaluated (abundance assumption, new pass, age-dependent strata) | C3/C7 decisions |
| HLA-anchored expectation model | Considered; deferred (largely a reframing of existing analyses) | C3 decision |
| k-mer/motif representation | Considered; not selected for the last cycle (same confounding as families; lower expected gain than design-based age handling) | C7 decision |
| Further aromatic T1D re-test | Rejected (low gain, at least the 6th look) | C7 decision |
| Second rarefaction draw for C5-1; C1 on common age support | Declined (valid, but a 7th look with no frozen combination rule; would not change the conclusion) | C10 decision |
| Pgen-aware nulls, V-conditioned families, deep MIL classifiers, paired-chain or specificity analyses | Not evaluated (no generative model run; V-resolution heterogeneity; prediction not the objective; data absent) | — |

---

## 4. Analyses executed, by cycle (frozen readouts → reviewed and corrected readings)

### Cycle 1: repertoire summaries, usage, TCR beyond covariates (D3, completed by D5; reviewed D7; corrected D11, reviewed D14)
- **H1 length: INCONCLUSIVE.** The marginal +0.195 SD disappears after age/depth adjustment (M1 −0.025
  [−0.182, +0.131]).
- **H1 composition: frozen "exploratory SUPPORT".** aromatic_frac_central +0.215 SD [+0.102, +0.327], q 0.007, at M2
  (covariates + HLA). F, W and Y are each at q < 0.05, with the same sign vs CTRL and vs FDR.
  - Post hoc, linear V/J/length usage adjustment attenuates this to +0.018 [−0.039, +0.075].
  - Across representations the attenuation is about 55-100% (D7 S2). Reviewed reading: usage-*associated*, not shown to
    be usage-*mediated*.
- **H2 usage:** marginal association only (16/41 at q < 0.05 at M0; 0/41 at M2).
- **H3 discrimination: WEAKENED.** dAUC −0.0084 [−0.0296, +0.0121]; differential-penalty sensitivity +0.0023
  [−0.0106, +0.0157].
- **H3 block LRT: correction changed the readout.**
  - Original: asymptotic Bonferroni p 0.0077, frozen "SUPPORTED (association)".
  - D7 suspected anti-conservatism. D11's parametric bootstrap confirmed inflation (the real size of the nominal 5% test
    is about 18%).
  - Corrected: Bonferroni p_boot 0.070, i.e. **"not supported"** (borderline; nominal calibrated p 0.014).
  - The "beyond COVX" claims were withdrawn.

### Cycle 2: public exact-sequence incidence (D4; reviewed D7; corrected D11, reviewed D14)
- **Prediction:** covariates + sequences vs covariates, dAUC −0.0022 [−0.0049, +0.0006]. Sequence-only AUC is 0.627,
  against permuted controls of 0.47 and 0.50.
- **Marginal excess of T1D-enriched public sequences:** Holm p 0.012.
- **Conditional tests P1/P2 (within age x size x HLA-DQ strata):** not supported (Holm 0.22 / 1.0).
- **Correction (D7 E1 → D11 → D14):** the size-equalising thinning instrument (R1-thin) was withdrawn as positive
  evidence of a size artefact. It is roughly size-neutral at moderate incidence, over-corrects at high incidence, and
  is low-powered.
  - Corrected reading: age band x size strata absorb about 59-74% of the marginal excess. The residual is unresolved;
    residual within-band age is the leading alternative.
- **Only FWER sequence:** CAWSRDSGSGNTIYF (TRBV30-01/TRBJ1-3), NEG-enriched (p 7.8e-10) and tracking DQB1\*06:02
  carriage. It does not survive age/size/HLA conditioning. It is an existence demonstration of a strong HLA-linked
  public clonotype, not a bound on T1D effects (D7 S5).

### Cycle 3: Hamming-1 convergent families (D8 → D12 → D13; reviewed D16; errata D18/D20, reviewed D22)
1,729,964 convergent families were built after one label-independent template-level rarefaction draw.
- **H1-M marginal excess:** frozen "SUPPORTED (up)" (569 vs null 328.5, Holm 0.008), frozen label
  "covariate-explained". Gloss: not detectable conditionally; not separable from age and diversity.
- **H1-C conditional excess:** frozen "WEAKENED (informative null)" (389 vs 279.4, Holm 0.377).
  - Gloss: weakly informative. The conditional null is about 2.75x wider, partly because of a replicate-wide
    dispersion shock in the Bernoulli bootstrap. D16 suspected this; D20 confirmed the residual-norm mechanism (about
    44%), with low-p draws contributing about 12%.
- **PC1 (DQB1\*06:02):** PASS, 13 FWER families, largely V-restricted.
- **H2 within-repertoire convergence:** INCONCLUSIVE.
- **H3 CV:** dAUC +0.0017 [−0.0010, +0.0044], WEAKENED.
- **POST HOC burden:** the +4.3% marginal burden is attenuated about 72% by age; conditioning on diversity reverses its
  sign. "Explained by age alone" was corrected to "attenuation, not full explanation" (D16).

### Cycle 4: germline-matched decomposition of the aromatic association (D9 → D10; reviewed D14; errata D18, reviewed D22)
- **Frozen category "INTRINSIC".** Read as: *within-cell (germline-matched) excess, statistically coupled to a
  V-usage/age/HLA repertoire axis.*
  - beta_d +0.178 [+0.094, +0.262] at M2; usage-expected component beta_e +0.037 [−0.030, +0.105] (mostly J2-7).
  - Within-cell share 0.83 [0.60, 1.19]. The fixed-weight (direct standardisation) sensitivity analysis agrees.
- **Adjustment trajectory of beta_d:** M0 0.49 → M1 0.29 → M2 0.18 → M3 0.12. The arithmetic implication after M3 +
  V/J/length fractions is about +0.02.
  - Across repertoires, d is linearly predicted by V-gene + J + length usage fractions (R² 0.76; the gene-resolved V
    block alone gives 0.57; label-free).
- **Residues and positions:** F, Y, W and I/L/V are all higher within cells (BH q ≤ 0.007), broadly across central
  positions k = 4-10. The excess is not localised to non-templated sequence; less V-side trimming is an untested
  alternative for I/L/V at k = 5-6.

### Cycle 5: age handled by design (D17 → D19, D20; reviewed D21, D22; errata D23, reviewed D25)
- **C5-1 primary: frozen "SUPPORTED"** (cells = 2-year age stratum x burden half; within-cell permutations,
  B = 2000).
  - N_up 294 vs null 255.4 [223, 289], p 0.0150; 0 FWER families (top family adjusted p 0.10).
  - Reviewed reading: weak and not robust.
    - The excess of about 39 is not a count of true families. Plug-in FDR 0.87.
    - Other thresholds and the dense statistic give p 0.06-0.27.
    - S3 (age-only design) gives p 0.076/0.17. S2 (batch-excluded) gives p 0.50, weakly informative; a batch
      contribution is not excluded, and the batch share sits near the top of its null range.
    - S4 (HLA-risk cells), p 0.64, is *not* HLA-specific evidence: its observed count equals S3's and its null is
      higher. HLA mediation is neither shown nor excluded.
    - S1 (pair-drop): p 0.008.
    - The result is conditional on one rarefaction draw; hit ranks are draw-sensitive.
    - Age stratification removes most of the cycle-3 marginal excess count (point estimate about 85%, imprecise,
      roughly 65-100%), i.e. age and age-linked factors.
- **PC1 in the same design:** PASS (12 FWER families). The design retains sensitivity to strong HLA-linked structure
  only.
- **C5-2 secondary (DQ8-anchored):**
  - Label-free step A: strong DQ8 structure (9 FWER families, V-restricted, mostly TRBV20, motif
    CSAR..(D)RG.YGYTF/YEQYF).
  - Within-carrier T1D vs NEG load: z −0.73, p 0.46 → **"NOT DETECTED"**; approximate 95% interval −20% to +9% of
    mean load.
  - Step-A selection pooled both labels, which biases toward a positive result, so the null is not an artefact of
    pooling.
  - Comparator carriers are mostly FDR relatives, so attenuation is possible. The load aggregates 10 families.
- **C5-3 descriptive axis characterisation (pre-specified):**
  - A1, among T1D-negative donors: DQ2.5 +0.33 [+0.22, +0.44] and DQB1\*06:02 −0.47 [−0.57, −0.37] s_f units (joint
    Holm p 7e-24). This characterises an association already seen in cycle 4; it does not confirm it.
  - A2: NEG-only HLA-d associations reproduce the cycle-4 M1 → M2 attenuation.
    - A_NEG 0.142 vs A_obs 0.113. A_NEG is identified: D23's outcome-free rank check found the NEG design full rank.
    - Identified compact reference: R_c 1.33 [1.10, 1.77].
    - The attenuation is 39% of the M1 effect; 61% remains after HLA adjustment.
    - A_T1D is not uniquely identified (aliased indicator columns). Its practical range is 0.133-0.138 (D25 arithmetic),
      so it is not cited.
    - R > 1 has no substantive meaning.
  - B1: the d-age slope difference is indeterminate.
  - C1:
    - FDR lies between CTRL and T1D (FDR−CTRL +0.171; T1D−FDR +0.241, a re-look at the T1D contrast).
    - HLA adjustment statistically removes FDR−CTRL (−0.012 [−0.115, +0.091]; compatible with about half to all of it).
    - CTRL childhood support is sparse (5th percentile 17.5 y; 8/131 under 18 y).

---

## 5. Integrated evidence by category

| Category | What was obtained |
|---|---|
| Predictive discrimination | Covariates alone: AUC 0.81. No TCR representation tested adds detectable discrimination. Primary increments are bounded near 0 (upper CI ≤ +0.016). The cycle-1 extended-covariate (COVX) sensitivity was +0.0114 [−0.0033, +0.0271], with 10/10 repeats > 0 (INCONCLUSIVE). CIs are conditional on the fitted fold models and optimistic |
| Statistical association, marginal | Several (public-sequence excess, family excess, burden, composition, usage); all strongly age-attenuated |
| Statistical association, conditional | (i) Within-cell aromatic/aliphatic excess at M2: small, coupled to the usage/age/HLA axis, about +0.02 after usage adjustment. (ii) C5-1 residual family excess: weak and not robust |
| Robustness / generalisation | Internal only. C5-1 fails several robustness checks. The aromatic excess is robust across covariate sets short of usage adjustment. No external cohort |
| Identification of sequences/features | HLA-associated families and clonotypes (DQ6.2, DQ8) identified at FWER. **No T1D-attributable sequence or family** |
| Biological mechanism | None established. HLA-associated V-restricted public families are compatible with HLA-dependent selection (thymic or peripheral) acting on V usage and/or CDR3beta; not tested |

On HLA: genotype precedes the repertoire, so HLA is upstream of both the repertoire axis and T1D. The marginal (M1)
and HLA-conditional (M2) estimates answer different questions; neither is a "correct" adjustment in itself. The data
show that the HLA-axis link does not run only through disease. They cannot distinguish a common cause from HLA →
axis → T1D.

---

## 6. Candidate sequences or features

- **T1D-associated candidates: none are supported.** The top cycle-3/5 families (e.g. CSAS.LNEKLFF, CAISESG.GSTEAFF)
  are **not** carried forward:
  - plug-in FDR 0.87; maxT adjusted p ≥ 0.10;
  - ranks are draw-dependent (D20 S2.4: the top family had a favourable draw);
  - re-topping the same list on the same data is not confirmation.
- **HLA-associated (not T1D) features with FWER support:**
  - CAWSRDSGSGNTIYF (TRBV30-01), DQB1\*06:02-linked;
  - 12-13 DQ6.2-associated convergent families;
  - 9 DQ8-associated families (TRBV20-dominated).
  These are internal positive controls for HLA-scale structure. They bound neither diffuse nor T1D-scale effects.
- **Repertoire feature:** the within-cell central aromatic/aliphatic excess. It is a hypothesis for independent
  testing, not a biomarker.

---

## 7. Reviewer coverage and corrections

| Review | Scope | Verdict | Corrections | Status |
|---|---|---|---|---|
| D7 | Cycles 1-2 | Revise (minor-moderate) | E1 thinning bias (material); S1 LRT inflation (material); S2 aromatic wording | Implemented D11; reviewed D14 (accepted); errata D18 |
| D14 | Cycle 4 + D11 corrections | Minor revision, wording | "intrinsic" vocabulary, positional claims, thinning scope | Written D18; reviewed D22 |
| D16 | Cycle 3 | Accept with moderate wording | "covariate-explained" gloss, "explained by age alone", PC1 scope; S1/S2 checks | Written D18 + D20; reviewed D22 |
| D21 | Cycle 5 C5-1/C5-2 | Accept with moderate wording; categories verified as applied | Single-draw and design dependence, S2/S4 readings, C5-2 pooling bias, named families | Written D23; reviewed D25 (accepted) |
| D22 | C5-3, D18 errata, D20 addendum | Accept with wording | HLA framing, "fully accounted", re-look labelling, BH16 range | Written D23; reviewed D25 (accepted) |
| D25 | D23 errata + rank check; D24 Biology | D23 accept; D24 accept with minor revisions; **no material items** | D24-1…12, D23-1…3 (wording) | Applied by the Coordinator below; **not independently re-reviewed** |

**Corrected findings vs original results.** Only one frozen readout changed category after review: the cycle-1 H12
block LRT, "SUPPORTED (association)" → "not supported" (D11). Every other correction was interpretive wording. The
original frozen categories are preserved verbatim in the statistics reports, glossed in the errata files.

**Coordinator-applied D25 corrections to results/biology/final_interpretation.md.** The file is not edited; this
report supersedes it on these points.
- D24-1: "76% predicted by V usage" → R² 0.76 on V+J+length fractions; V alone 0.57.
- D24-2: "CTRL has no donors under ~17.5 y" → CTRL childhood support sparse (5th percentile 17.5 y; 8/131 under 18 y).
- D24-3: "reproduce the whole attenuation" → "reproduce the attenuation" (A_NEG identified; R_c 1.33; attenuation 39%
  of M1).
- D24-4: "carry similar loads" / "non-diabetic" → "no difference detected" / "T1D-negative".
- D24-5: batch share "at the top" → "near the top".
- D24-6/7: the technical-variability evidence is from a cross-study meta-analysis of rheumatic-disease repertoires
  [OFF Vandoren 2026, s3.4.1], not a "242-repertoire" study. The confounder-overshadowing quote is s3.4.2.
- D24-8: "nothing T1D-related reaches identification"; the HLA-associated families were identified for the HLA
  contrasts. The cycle-2 NEG-enriched FWER clonotype tracks DQB1\*06:02 and does not survive conditioning.
- D24-9: for the C5-1 residual, chance/multiplicity is rated high. For the aromatic residual, the about +0.02 after
  usage adjustment is the key fact against a disease-specific reading. Infection history (e.g. CMV/EBV; unavailable)
  is an additional unmeasured competitor.
- D24-10: the confirmatory independent T1D cohort was added as the first next step (section 10).
- D24-12: A2 supports only that the HLA-d link is not solely via disease.
- D23-1/2/3 cosmetic notes are recorded in D25_reviewer_final.md.

---

## 8. Incomplete, partial or unverified analyses

- **Cycle 1:** 4 of 10 differential-penalty CV repeats were not run (judged low value; WEAKENED is robust). Some
  cycle-1 post hoc numbers exist only in the interrupted c1x_posthoc.log, transcribed verbatim by D5.
- **Cycle 3:** c3r_verify_build.py was not run (RAM); the S4 exact re-scan reproduced 51/51 families. The C3 S2
  sensitivity used replicates 1-200.
- **C1/C2 COVX LRT calibrations:** approximate (non-convergent fits).
- **Interrupted delegations:** D3, D8, D9, D12, D17 and D18 were interrupted and completed by later delegations. D6
  and D15 (Biology) hit turn limits with their deliverables present. D4, D10 and D11 artifacts were verified, but
  their handbacks were never received.
- **Never computed:** Pgen, a second rarefaction draw, family/kinship structure, ancestry.
- **Reviewers are read-only:** no reviewer reproduced any computation. Numbers rest on executed logs and outputs that
  were spot-checked against artifacts (D7, D14, D16, D21, D22, D25).
- **Literature:** Europe PMC worked for D1 (3 queries) and for one D6 query, then returned two consecutive HTTP 502
  errors. Per protocol it was stopped for the whole investigation; offline papers were used afterwards. Some
  secondary references ([OFF-sec], [unverified]) are labelled and do not support key claims. Rawat et al. 2026
  (PMID 41686902), flagged as a possible source-cohort paper, was excluded from all use.

---

## 9. Alternative explanations and limitations

1. **Age and age-linked repertoire state** (naive/memory mix, clonality, diversity at fixed depth). This is the dominant
   explanation of the marginal associations.
2. **Within-label relatedness.** 479 FDR/SDR relatives and no family IDs. Within-label sibships make permutation and
   HC3 inference anti-conservative, while cross-label pairs attenuate. The net direction cannot be signed.
   Relatedness is ranked first among structural competitors for the C5-1 residual. Neither it nor batch is
   demonstrated or excluded.
3. **Chance and adaptive selection:** at least 6 looks at the composition axis and the family representation; all
   cross-cycle p-values are nominal.
4. **HLA haplotype structure beyond the typed markers:** class I LD on extended haplotypes, unphased DQ coding, DR3 vs
   DQ2.5 inseparable.
5. **Ancestry:** unavailable; it can confound both HLA and V usage.
6. **Preclinical autoimmunity among FDR negatives:** unavailable; it attenuates contrasts.
7. **Technical factors:** batch proxy only, and S2 is not robust. V-call resolution is row-specific, not a
   repertoire-level label marker (0.879 vs 0.880).
8. **Infection history** (e.g. CMV/EBV) and other exposures: unavailable.
9. **Representation:** one rarefaction draw; V-agnostic families with occupancy ≥ 10; no Pgen; templates unused;
   TCRbeta only; unsorted bulk.
10. **Sex imbalance:** −5.2 percentage points female within C5-1 cells; not adjusted; judged minor.

---

## 10. Scientifically motivated next investigations (all need independent or new data)

1. **Confirmatory cohort.** A pre-registered, age-matched, HLA-typed independent T1D case-control cohort with
   consistent V-calling, testing:
   - (a) the M2 within-cell aromatic residual, with and without usage adjustment;
   - (b) a C5-1-type design-based family-level test.
2. **The axis in healthy cohorts.** Replicate the aromatic axis and its HLA class II association in HLA-typed healthy
   cohorts, then test whether HLA relates to within-cell CDR3beta content beyond V usage.
3. **Non-productive rearrangements.** Productive vs out-of-frame rearrangements, to separate recombination/trimming
   bias from selection.
4. **Kinship.** Pedigree or genotype-based kinship with kinship-aware inference, to address relatedness.
5. **Ancestry.** Ancestry PCs; full-resolution, phased class I+II typing.
6. **Preclinical staging.** Autoantibody-positive vs negative FDRs vs probands.
7. **Cell subsets.** Sorted naive/memory or CD4/CD8 repertoires in an age-matched design.
8. **Specificity of HLA-associated families.** Paired-chain and specificity data for the HLA-associated V-restricted
   families (e.g. the TRBV20 DQ8 set).
9. **Pgen-aware nulls.** Use them for any future public or convergent screen.
10. **Batch metadata.** True batch and run identifiers.

**Not recommended:** further looks at DS8 presented as validation.

---

## 11. Rationale for allocating effort (protocol 5.1)

- **Early breadth (cycles 1-2, in parallel).** Two distinct families were run after the data audit and literature-based
  hypotheses: repertoire summaries/usage, and exact public incidence. The design risks were already characterised by
  the audit, so no pre-review was used.
- **Cycle 3.** After review, a distinct representation was chosen: similarity/convergent families. It was the only
  untested route to family-level discovery and directly addressed "only exact matching was tried".
- **Cycle 4.** A cheap, decisive targeted refinement of the one surviving conditional association, asking whether it
  is germline-implied or within-cell.
- **Cycle 5, the last.** A distinct *inferential* design: design-based age handling instead of model-based conditioning.
  It targeted the dominant documented limitation, namely age confounding and an inflated conditional null. It was
  preferred over another aromatic look (low gain), a k-mer representation (same confounding) and templates strata
  (abundance assumption).
- **Calibration kept proportionate.** One parametric bootstrap (where review showed it was material), positive controls
  inside the frozen designs, and no simulation gates.
- **Review emphasis.** Review went to completed real-label results (6 reviews) rather than pre-execution design.
  Corrections were delegated and re-reviewed.
- **Stopping.** Five of five cycles were used; extension requires researcher authorisation. The remaining optional
  analyses (second rarefaction draw, further looks at d) had low information gain relative to accumulated
  multiplicity, and every remaining discriminating question needs new data. 10 delegation attempts were left unused.

---

## 12. Real-label analyses vs label-free, design-only or simulation work

| Kind | Analyses |
|---|---|
| Real-label | c1x CV/association/post hoc; c2 prediction/screen/characterisation; c3 screen + readouts; c4 full mode; c5 screen/post/post hoc; c5ax (C5-3); D20 S2 cross-tabs |
| Label x metadata only (no TCR outcome) | D2 audit covariate tables; c5 pre-freeze design tables |
| Label-free | c1x/c4 feature passes; c2 incidence build; c3 build/diagnostics; R1-thin size check (negatives or all, label-free); c4 label-free reconciliation; D23 A2 design rank check (outcome-free) |
| Simulation / methodological | D11 parametric-bootstrap LRT calibration (labels simulated under the fitted null); D20 S1 regeneration of bootstrap replicates; c3/c5 synthetic timing benchmarks |

---

## 13. Delegation ledger (cumulative; 25 of 35 attempts)

| Role | Delegations |
|---|---|
| Biology (4) | D1 hypotheses + Europe PMC; D6 cycle 1-2 interpretation (partial); D15 cycle 3-4 interpretation + cycle-5 candidates (partial); D24 final interpretation |
| Statistics (15) | D2 audit; D3 c1 (interrupted); D4 c2; D5 c1 completion; D8 c3 (interrupted); D9 c4 (interrupted); D10 c4 completion; D11 D7 corrections; D12 c3 resumption (interrupted); D13 c3 completion; D17 c5 (interrupted); D18 errata (partial); D19 c5 completion; D20 S1/S2 + C5-3; D23 c5 errata + rank check |
| Reviewer (6) | D7 c1-2; D14 c4 + corrections; D16 c3; D21 c5; D22 C5-3/errata/addendum; D25 final |

Session coordination records: work/coordination/state.md, state_continuation_{25442, 28181, 32093, 35916, 39105}.md.

---

## 14. Principal artifacts

**Statistics results** (/workspace/results/statistics/):
- Audit: c1_data_audit.md.
- Cycle reports: c1x_results.md, c2_results.md, c3_results.md, c4_results.md, c5_results.md, c5_axis_results.md.
- Corrections and errata: c1c2_corrections.md, c1c4_errata_D14_D16.md, c1c4_errata_addendum_S1S2.md,
  c5_errata_D21_D22.md.
- Supporting JSON/TSV files.

**Frozen plans** (/workspace/work/statistics/): c1x_, c2_, c3_, c4_, c5_plan_FROZEN.md; c4_addendum_PRE_FULL.md;
c5ax_prespec.md. Scripts and logs are in the same directory.

**Biology** (/workspace/results/biology/): c1_hypotheses.md, c2_interpretation.md, c3_interpretation.md (superseded in
part), final_interpretation.md (superseded on the D25 points, section 7). Literature logs:
/workspace/work/biology/c1_literature_log.md and c2_literature_log.md.

**Reviews** (/workspace/work/coordination/): D7_reviewer_cycles1_2.md, D14_reviewer_c4_corrections.md,
D16_reviewer_c3.md, D21_reviewer_c5.md, D22_reviewer_c5ax_errata.md, D25_reviewer_final.md.
