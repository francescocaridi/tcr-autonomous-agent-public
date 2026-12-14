# Final cumulative biological interpretation (V4 DS8, cycles 1-5)

tcr-ma-biology, delegation D24 (cumulative). Investigation 20261205T005502Z_ma_scientific_20929,
continuation run 20261206T100241Z_ma_scientific_39105. Date 2026-12-06.

This file is the final biological interpretation. It **supersedes** the statements listed in section 5 of
/workspace/results/biology/c1_hypotheses.md, c2_interpretation.md and c3_interpretation.md. Those files are
unchanged, as required.

Biology ran no computation. Inputs read this session: c5_results.md (sections 0, 4-5, 8-9, 13-14),
D21_reviewer_c5.md (sections 2, 4-6, 8), c5_axis_results.md (whole), D22_reviewer_c5ax_errata.md (section 5-7),
c1c4_errata_D14_D16.md (section 0 and tables), my own c3_interpretation.md, c2_interpretation.md (sections 4-5),
c1_hypotheses.md (H3-H5), and background/literature/IMR-340-0.txt section 3.4/3.4.1 (lines 630-669).

**Authority rule used here.** Where c5_results.md or c5_axis_results.md wording differs from the review files
D21/D22, the reviews' corrected wording is used. Frozen readouts are quoted verbatim; no frozen category is
renamed.

**Literature status.** Europe PMC was NOT queried in this session or since D6 (two consecutive HTTP 502s; the
protocol requires stopping the service for the whole investigation). Only one offline paper was re-read
(Vandoren et al. 2026, section 3.4). Everything else is cited from the traceable logs
/workspace/work/biology/c1_literature_log.md and c2_literature_log.md. Provenance labels: [OFF] offline paper
read, with section; [OFF-sec] reference cited inside an offline paper (title/venue only, not read);
[EPMC-logged] retrieved via Europe PMC in D1/D2 and logged there, not re-queried; [unverified] prior knowledge,
not used to support key claims. Rawat et al. 2026 (PMID 41686902) is excluded from all use. **Literature never
establishes an association in this dataset.**

Evidence tags: [OBS] copied from a Statistics artefact; [REV] reviewer-corrected reading; [R] my reasoning.

---

## 1. Bottom line

1. **Age is the dominant organising axis of these repertoires, and it is confounded with the label by design of
   the cohort** (T1D median 16.8 y vs negatives 31.6 y) [OBS]. Every TCRbeta quantity that showed a marginal
   T1D association in cycles 1-3 attenuates strongly once age (and age-linked diversity/clonality) is handled,
   whether by adjustment (cycle 1, 3, 4) or by stratified design (cycle 5).
2. **No T1D-associated TCRbeta sequence, family or clonotype was identified.** Across 1.73M convergent families,
   no family reached FWER significance in any cycle; the cycle-5 plug-in FDR at the primary threshold is 0.87,
   so no individual hit is credible [OBS c5 s4, s0]. Repertoire-level labels do not point to individual
   sequences, and nothing here does either.
3. **What is reproducible and strong is HLA class II-linked structure, not disease-linked structure.** Two
   label-free positive controls (DQB1*06:02 carriage; DQ8 carriage) recovered many FWER-significant public
   families, mostly V-restricted (TRBV20 for the DQ8 set) [OBS c5 s6, s9]. This is the expected signature of
   HLA-dependent selection acting on V usage, and it demonstrates that the representation can detect structure
   of that size.
4. **The one repertoire-level association that survives extensive conditioning is small, compositional and not
   disease-specific as far as these data can tell**: a within-cell (germline-matched) excess of aromatic (F/Y/W)
   and aliphatic (I/L/V) residues in central CDR3beta positions, about +0.08 pp (~1% relative) at M2 [OBS c4].
   Cycle 5's characterisation shows the axis carrying it is associated with HLA class II carriage **among
   T1D-negative donors** (DQ2.5 +0.33, DQB1*06:02 -0.47 s_f units; joint Wald Holm p 7e-24) [OBS c5ax A1], and
   that these negative-only HLA-d associations reproduce the whole cycle-4 M1->M2 attenuation [OBS c5ax A2;
   [REV] D22 s5: read as "NEG-only HLA-d associations reproduce the attenuation", not "HLA explains most of the
   T1D-d association" - 61% of the M1 effect remains after HLA adjustment].
5. **The cycle-5 primary family-level test is frozen SUPPORTED but weak and not robust.** With age and burden
   handled by cell design, 294 vs null 255.4 families exceed z = 3.719 (p 0.0150), i.e. an excess of about 39
   families; it is threshold-specific, design-dependent (p 0.015-0.17 across defensible designs), conditional on
   a single rarefaction draw, and not robust to batch exclusion (S2 p 0.50) or HLA-risk stratification (S4
   p 0.64) [OBS c5 s0, s4, s7; [REV] D21 s4a, s6]. Age stratification removes most of the cycle-3 marginal
   excess count (point estimate about 85%, imprecise, and attributable to age *and age-linked factors*)
   [[REV] D21 s4d].
6. **Within DQ8 carriers, T1D and T1D-negative carriers carry similar loads of DQ8-associated public families**
   (CMH difference -0.14 families on a mean load of 2.45; approximate 95% interval -20% to +9% of the mean,
   assuming independence; aggregate of 10 families only) [OBS c5 s9; [REV] D21 s4g]. Frozen category: NOT
   DETECTED. Because carrier negatives are mostly first-degree relatives who share haplotypes and may include
   preclinical individuals, attenuation toward the null is plausible, and the family selection pooled both
   labels in a direction that favoured a positive result - so the null is not an artefact of that selection
   [[REV] D21 s4g].
7. **"Not detected" is not "absent".** Private and rare clones, abundance/expansion-based signals,
   V-conditioned signals, paired alpha chains, antigen specificity, cell subsets and any independent cohort
   were all outside the available data. Several nulls here are explicitly low-powered (section 6).
8. **No mechanism is established anywhere in this investigation.** No thymic vs peripheral selection claim, no
   antigen-specificity claim, and no causal claim about HLA, is supported by these data.

---

## 2. Evidence-status table across cycles 1-5

Strength ladder: **association** (a statistical relation at repertoire level) < **prediction** (incremental
out-of-sample discrimination) < **identification** (a named sequence/family attributable to the label) <
**mechanism** (a demonstrated biological process). Nothing in this investigation reaches identification or
mechanism.

| # | Finding | Frozen readout [OBS] | Reviewed/corrected reading [REV] | Strength |
|---|---|---|---|---|
| 1 | C1 H12: TCR-summary block beyond covariates | not supported (Bonferroni p_boot 0.070; nominal 0.014) | Borderline, not supported after calibration; the earlier "survives COVX" was withdrawn | no association established |
| 2 | C1 aromatic_frac_central, M2 | +0.215 SD (~+1.2% relative); exploratory, selected on these data | Stands as an exploratory association; vocabulary must be "within-cell excess coupled to a V-usage/age/HLA axis" (D18 s0) | association (exploratory) |
| 3 | C2 public exact-sequence excess | marginal excess; conditional tests not supported | About 59-74% absorbed by age band x size jointly; residual 36-57 sequences unresolved; residual age within band is the leading alternative. A size artefact is **not** established as sufficient (CC-M3b) | association, partly explained; not resolved |
| 4 | C2 DQB1*06:02-linked NEG-enriched clonotype | FWER-significant marginally; lost under age/size/HLA conditioning | Genuine HLA-associated public clonotype. Its use as a "positive control / informal upper bound" was circular; the pre-specified C3 PC1 is the legitimate control, and it bounds nothing about T1D-scale effects (B10) | association (HLA), existence demonstration |
| 5 | C3 H1-M marginal family excess | SUPPORTED (up), frozen label "covariate-explained" | Glossed: not detectable conditionally; not separable from age and diversity. H1-C point excess is still ~46% of the marginal excess against a 2.75x wider null, so disappearance is not shown (C3-M1b/c) | association, not separable |
| 6 | C3 burden (+4.3% in T1D) | marginal p 1.6e-8; conditional on age p 0.20 | Age RCS attenuates it by ~72% - **attenuation, not full explanation**; conditioning on log rarefied rows alone reverses the sign; burden mostly measures diversity at fixed depth (C3-M2a) | association with age-linked covariates |
| 7 | C3 H1-C conditional family excess | WEAKENED (frozen name "informative null") | Weakly informative: PC1 validates marginal sensitivity only; the Bernoulli-bootstrap null is inflated by replicate-level common shocks (C3-S1, C3-M3b/d) | no conditional association detected (low sensitivity) |
| 8 | C3 family identification | none (top maxT adj p 0.052) | Unchanged; winner's curse; low occupancy | no identification |
| 9 | C3 PC1 (DQB1*06:02) | PASS, 13 FWER families, 7/13 single-V | Pattern expected for HLA-restricted **selection** (convergent, V-restricted public families); recognition/antigen specificity **not** implied (C3-m1). V-heterogeneity of other families is relative to PC1 only (C3-m2) | association (HLA) + identification of HLA-associated families |
| 10 | C3 H3 incremental prediction | WEAKENED; dAUC +0.0017 [-0.0010, +0.0044] | Comparatively informative null; CI is conditional on fitted fold models and optimistic (C3-c2) | prediction: none detected, with a tight bound |
| 11 | C4 primary decomposition of d | frozen category INTRINSIC, qualifier robust | Read as "within-cell (germline-matched) excess, statistically coupled to a V-usage/age/HLA axis". beta_d trajectory 0.49 (M0) -> 0.29 (M1) -> 0.18 (M2) -> 0.12 (M3); ~+0.018 implied after V/J/length fractions (arithmetic) | association (small, adjustment-sensitive) |
| 12 | C4 positional/residue pattern | F/Y/W and I/L/V all up (BH q <= 0.007) | Broad across central positions k = 4-10 / k' = 4-10; **not** localised to non-templated sequence; less V-side trimming is an untested alternative for the I/L/V peak at k = 5-6 (C4-M1a-d) | association; location unresolved |
| 13 | C5-1 primary family test (age+burden by design) | **SUPPORTED** (294 vs 255.4, p 0.0150); 0 FWER families | Weak and not robust: design-dependent, single-draw conditional, S2/S4 not robust, plug-in FDR 0.87, excess ~39 is not a count of true families; within-label relatedness could account for an excess of this size (D21 s4a, s6) | weak association; no identification |
| 14 | C5-1 qualifier S4 (HLA-risk cells) | "possibly HLA-mediated / not robust to HLA-risk stratification" | Keep verbatim, but S4 is **not** HLA-specific evidence: its observed count equals S3_adj's (279) and its null mean rises to 285; 23/25 top hits keep z >= 3.719. HLA mediation is neither shown nor excluded (D21 s4c) | uninformative on HLA mediation |
| 15 | C5 HLA characterisation of the 294 hits | descriptive; DQ8 z 1.04 vs null hit-sets 0.23 [-1.42, 1.31] | No detectable DQ8/DQ2/DQ6.2 signature among negatives beyond random hit-sets; **low power**; does not conflict with S4 (D21 s4c, s5.5) | no association detected (low power) |
| 16 | C5 PC-DQ8 (label-free) | N_up 384 vs 165.5, p 0.002; 9 FWER families; 7/10 top-V >= 90%, mostly TRBV20 | Strong DQ8-haplotype-associated structure exists and is V-restricted. "Not T1D-contaminated" is overstated; selection pooled both labels (D21 s4g, s5.6) | association (HLA) + identification of HLA-associated families |
| 17 | C5-2 within-DQ8-carrier T1D contrast | **NOT DETECTED**; z -0.73, p 0.46; CMH -0.14 families | Bound: approximate 95% interval -20% to +9% of mean load, assuming independence; comparator negatives mostly FDR (attenuation possible); 10 families only; "large differences excluded" softened (D21 s4g) | no association detected, with a bound |
| 18 | C5-2 interaction (carrier vs non-carrier) | not carrier-specific (z diff -1.36, p 0.34) | Tests the joint null; z-difference mixes effect and precision; cosmetic (D21 s4g) | not informative |
| 19 | C5-3 (a) HLA and d among negatives | **detectable** (joint Wald Holm p 7e-24); DQ2.5 +0.33, DQB1*06:02 -0.47; DQ8 +0.06 ns; DR3/DR4 +0.05 ns | Valid as an association, **not** a confirmation (cycle 4 had already shown HLA R^2 0.23 for d in a 67%-NEG sample). Say "associated with HLA class II carriage among T1D-negative donors (71% FDR; preclinical status unknown)". Class I LD on extended haplotypes and ancestry are not separable (D22 s5) | association (robust, but a re-look) |
| 20 | C5-3 (a) A2 attenuation accounting | "accounts for most"; A_NEG 0.142 vs A_obs 0.113, R 1.25 | Narrow reading only: "NEG-only HLA-d associations reproduce the M1->M2 attenuation", so HLA is not acting only as a disease proxy. The plain reading is tautological; **do not** cite "the CI excludes 1"; 61% of the M1 effect remains after HLA adjustment (D22 s5) | association; supports HLA being upstream |
| 21 | C5-3 (b) d-age slope, NEG vs T1D | **indeterminate** (diff +0.028 [-0.037, +0.093]) | Point estimates close; equivalence **not** established; T1D poorly informed above ~40 y (D22 s5) | not resolved |
| 22 | C5-3 (c) FDR intermediate on age-adjusted d | **intermediate (supported)**: FDR-CTRL +0.171, T1D-FDR +0.241, rho 0.42 | Valid, descriptive. T1D-FDR and T1D-CTRL are **re-looks at the T1D contrast**, not new evidence. FDR's intermediacy is **statistically removed** by HLA adjustment (-0.012 [-0.115, +0.091]; compatible with about half to all). CTRL has no donors under ~17.5 y, so FDR-CTRL relies on the shared age spline (D22 s5) | association (descriptive); consistent with HLA/relatedness gradient |

---

## 3. Biological interpretation of the reproducible structure

### 3.1 Age is the dominant organising axis, and it is entangled with the label

The cohort's age distributions differ strongly (median 16.8 vs 31.6 y) [OBS]. Age-linked repertoire properties -
naive/memory composition, clonality and diversity at fixed depth, accumulated antigen-experienced public
structure - are therefore partly collinear with the label in every marginal analysis. The evidence for this
being the dominant axis is internal and quantitative, not merely assumed: r(d, age) = -0.46 [OBS c4];
d declines by about 0.12-0.15 s_f per decade in both labels [OBS c5ax B1]; the FAM_CONV burden difference is
attenuated ~72% by an age spline and reverses under diversity adjustment [OBS, C3-M2a]; and handling age by
stratified design removes most of the cycle-3 marginal family excess count [OBS c5 s5; [REV] D21 s4d].

Two cautions on this reading [R]. First, age stratification is not a clean "age-only" operation: 2-year age
strata also align study-group mix (childhood cells are almost exclusively FDR/SDR relatives), clonality and
plausibly collection era [[REV] D21 s4d]. Second, excess counts above a threshold under different nulls do not
decompose additively, so "85%" is a point estimate with a wide implied range (roughly 65-100%) [[REV] D21 s4d].
Age is therefore better described as "age and age-linked factors".

This matches a general published caution (not evidence about this dataset): repertoires are shaped by HLA
genotype, infection history, age and geographic background, which "can introduce strong signals that may
overshadow disease-specific effects" [OFF Vandoren et al. 2026, Immunol Rev, section 3.4, lines 631-654].

### 3.2 HLA class II-linked, V-restricted public families: the strongest structure present

Two label-free positive controls behaved as HLA-restricted selection predicts [OBS]:

- **DQB1*06:02 carriage (PC1, cycles 3 and 5).** 12-13 FWER families; in cycle 3, 7/13 had every member row on
  a single V call [OBS c3 s8]; in cycle 5 the same design gives N_up 1688 vs 1166, p 0.002 [OBS c5 s6].
- **DQ8/DQB1*03:02 carriage (PC-DQ8, cycle 5).** N_up 384 vs 165.5, p 0.002; 9 FWER families; 7 of the top 10
  have a top-V fraction >= 0.90 against 11/100 occupancy-matched baseline families; mostly TRBV20 with a
  CSAR..(D)RG.YGYTF/YEQYF-type motif [OBS c5 s9].

Biological reading [R]: germline-encoded CDR1/CDR2 contact MHC while CDR3 mainly contacts peptide
[OFF Vandoren 2026, p.1 and line 76], so HLA-dependent selection is expected to constrain V choice, and V-agnostic
family definitions recovering single-V families is an internal-consistency check that the representation captures
real restricted public structure. HLA-associated public TCRs are an established phenomenon [OFF-sec Emerson et
al. 2017, Nat Genet 49:659; OFF-sec DeWitt et al. 2018, eLife 7:e38358; OFF-sec ElAbd et al. 2026, Commun Biol
9:50 - all cited inside the offline review, not retrieved].

Three limits must travel with this [R; [REV] D21/D22]:
- These are **HLA-carriage-associated** families, not antigen-specific families. Top-down methods do not measure
  antigen specificity [OFF Vandoren 2026, section 3.4.4].
- V-heterogeneity does **not** diagnose the absence of HLA association: 3 of the 10 DQ8 families are
  V-heterogeneous, and the cycle-5 primary top hit CASRLAG.ETQYF is V-heterogeneous yet has z_DQ8 3.65
  [[REV] D21 s5.1]. So the observation that the top T1D-leaning families look like occupancy-matched random
  families in V composition is **not** evidence that they are "generation-driven rather than HLA-restricted".
  What is supported is only: "V composition resembles occupancy-matched random families".
- DQ8 status implies DR4 linkage, and DQ2.5/DQ8 are coded from DQB1 only, unphased; class I alleles on extended
  haplotypes are not separable. These are haplotype-associated, not allele-attributable, families [OBS c5 s13;
  [REV] D22 s5].

**Why this sensitivity does not transfer to T1D** [R]. PC1/PC-DQ8 contrast donors who do or do not possess a
restricting element - a genotype contrast with an expected large, systematic effect on which TCRs are selected.
The T1D contrast compares donors who largely share risk HLA (DQ8 55% vs 33%; DQ2.5 55% vs 35%) and differ in a
disease state whose relevant T cells are rare in blood. Conditioning on HLA leaves only carriers informative
(~146 T1D vs 178 NEG for DQ8) [OBS c5 s9]. The positive controls therefore show the representation can detect
HLA-scale, V-restricted structure; they **do not** bound T1D-associated effects.

### 3.3 The within-cell aromatic/aliphatic axis

The cycle-4 finding should be framed as: **a within-cell (germline-matched) CDR3beta aromatic/aliphatic excess on
a V-usage/age/HLA class II-associated axis, with a residual HLA-adjusted T1D excess of about 0.17-0.18 s_f
(~1% relative), which attenuates further to about 0.12 at M3 and to about +0.02 after V-gene + J + length
fractions (arithmetic implication)** [[REV] D22 s5; D18 s0, C4-M2a/b].

What cycle 5 added, and how to read it:
- Among T1D-negative donors (n = 488 complete-case; 71% FDR, preclinical status unknown), DQ2.5 carriage is
  associated with higher d (+0.33 s_f) and DQB1*06:02 carriage with lower d (-0.47 s_f), mutually adjusted and
  age/sex/depth/batch-adjusted [OBS c5ax A1]. The two detectable effects point in the T1D direction, since DQ2.5
  is enriched and DQB1*06:02 depleted in T1D [OBS]. DQ8 (+0.06) and DR3/DR4 (+0.05) are **not detected** when
  mutually adjusted, with MDE80 0.15 and 0.30 s_f respectively - that is limited sensitivity, not absence
  [OBS c5ax A1; s6].
- Those negative-only coefficients reproduce the entire cycle-4 M1->M2 attenuation (A_NEG 0.142 vs A_obs 0.113)
  [OBS c5ax A2]. The scientific content is narrow but real: the attenuation does **not** depend on HLA-d
  associations that exist only in T1D, so HLA is not acting purely as a disease proxy [[REV] D22 s5].
- DR3/DR4's marginal effect (+0.41) vanishes when DQ2.5 is in the model, consistent with DR3-DQ2.5 linkage; the
  data cannot attribute it to DR3 versus DQ2.5 [OBS c5ax A1].

Interpretation [R], with the reviewers' vocabulary:
- The axis is **associated with HLA class II haplotype carriage among T1D-negative donors**
  (age/sex/depth/batch-adjusted). Genotype precedes the repertoire, so reverse causation is excluded; ancestry,
  relatedness and haplotype LD are **not** addressed [[REV] D22 s5].
- This is **compatible with HLA-dependent selection (thymic or peripheral) acting on V usage and/or CDR3beta;
  not tested.** The compartment (thymus vs periphery) and the target (V usage vs CDR3 composition) are both
  unresolved: d is 76% linearly predicted by V-gene usage across repertoires, and whether HLA relates to
  within-cell content beyond V usage was never examined [[REV] D22 s5; OBS c4 s10].
- **HLA is upstream of both the axis and T1D risk; M1 and M2 answer different questions.** The data rule out an
  HLA-d link running only through disease, but cannot distinguish a common-cause structure from
  HLA -> axis -> T1D. Protocol section 5 warns against automatically treating HLA-linked structure as nuisance;
  calling the M2 adjustment "confounder control" presupposes the common-cause reading [[REV] D22 s5].
- The FDR gradient (CTRL < FDR < T1D on age-adjusted d, rho 0.42) is exactly what a genotype-linked repertoire
  trait predicts, and HLA adjustment statistically removes the FDR-CTRL part (compatible with about half to all)
  while leaving a T1D excess of +0.17 over FDR - closely matching the cycle-4 M2 beta_d [OBS c5ax C1;
  [REV] D22 s5]. But (i) T1D-FDR and T1D-CTRL are re-looks at the T1D contrast, not independent evidence; (ii)
  HLA carriage also tags genetic relatedness to probands, so "HLA" here partly means "relatedness"; (iii) some
  FDRs may be preclinical.
- Residue-level reading [R]: F/Y/W and I/L/V both rise, broadly over central positions, and the excess is
  **not** localised to non-templated sequence. A plausible non-selection alternative is **less V-side
  exonuclease trimming** (retention of germline residues), which predicts the same I/L/V position at k = 5-6
  from C; it was not tested [C4-M1a-d]. The hydrophobic-CDR3beta self-reactivity hypothesis
  ([unverified] Stadinski et al. 2016) is *compatible* but does not discriminate: position conventions are
  unverified, trimming predicts the same location, and DS8 is unsorted bulk blood. The one published directional
  prior for a recombination-level junctional difference in T1D ([EPMC-logged] Gomez-Tourino et al. 2017; see
  section 8) cannot be tested here: DS8 does not reproduce the length direction and has no unproductive
  sequences.

### 3.4 The weak residual family excess (C5-1) and the C5-2 null

**C5-1.** After age and burden were handled by cell design, a residual excess of about 39 families above
z = 3.719 remained (p 0.0150; frozen SUPPORTED) [OBS]. My reading [R]: this is a genuine frozen readout and
should be reported as such, but it is not evidence of disease-specific TCR structure, for reasons that are all
internal to the data rather than mechanistic preferences:
- The excess is 2.25 null SDs; nominal significance moves across 0.05 under reasonable alternative cell designs
  (S3 p 0.076-0.17) and it is conditional on one rarefaction draw whose hit ranks are known to be draw-sensitive
  [[REV] D21 s4a, s4e].
- Plug-in FDR 0.87: no single family is credible, and "39" is not an estimate of the number of truly associated
  families [[REV] D21 s6].
- Batch-flagged repertoires contribute 0.172 of the summed hit statistic against a null median 0.134
  [0.105, 0.179] - at the top of its range, so a batch contribution is not excluded [OBS c5 s10; [REV] D21 s4a].
- **Within-label relatedness could account for an excess of this size** [[REV] D21 s4a, s6]. Childhood cells hold
  FDR/SDR negatives almost exclusively; sibships within the negative label create within-label clusters that make
  a permutation test anti-conservative, while proband-sibling pairs across labels attenuate. Without family IDs
  the net direction cannot be determined.
- S4 and the HLA characterisation of the hits are both uninformative about whether the residual is HLA-mediated
  [[REV] D21 s4c].

I therefore read C5-1 as: **a weak, non-robust residual repertoire-level association of convergent-family
occupancy with the label after age-by-design, of unknown origin, requiring independent data.** No named family
should be carried forward from it; in particular CSAS.LNEKLFF and CAISESG.GSTEAFF should not be offered as
candidates (draw-sensitive, plug-in FDR 0.87, and re-topping the same list on the same draw is not even partial
confirmation) [[REV] D21 s5.3, s6].

**C5-2.** Within DQ8 carriers, the load of DQ8-haplotype-associated public families does not differ detectably
between T1D and T1D-negative carriers (NOT DETECTED; CMH -0.14 families on mean 2.45; approximate 95% interval
-20% to +9%, assuming independence) [OBS]. Biologically this is the most targeted disease-vs-genotype question
the dataset allowed, and it came out null in the direction *against* the selection-induced bias [[REV] D21 s4g].
Interpretive limits: the comparator carriers are mostly FDR relatives (shared haplotypes, possible preclinical
autoimmunity -> attenuation); the estimand is an aggregate of only 10 families; and the bound is a Wald-type
interval assuming independence that relatedness could widen. The scientifically defensible statement is that
**large differences in DQ8-associated public-family load between diabetic and non-diabetic DQ8 carriers are not
supported, and small differences remain entirely possible.**

---

## 4. Ranked alternative explanations

Ranked as competitors to a disease-specific reading of the surviving signals (1 = most plausible). Columns:
(i) the within-cell aromatic axis residual at M2; (ii) the marginal/burden family excess; (iii) the C5-1 residual
excess after age-by-design.

| Rank | Alternative | (i) | (ii) | (iii) | Evidence for / against; what would discriminate |
|---|---|---|---|---|---|
| 1 | **Age and age-linked repertoire state** (thymic output, naive/memory mix, clonality, diversity at fixed depth, accumulated public structure) | high | **dominant** | partly removed by design | For: r(d, age) -0.46; M0->M3 trajectory; burden attenuated ~72% by age spline and sign-reversed by diversity; design removes most of the marginal excess. Against (for (i)/(iii)): effect persists within 2-year strata and with a 4-df spline. Residual within-stratum age is +0.028 y, so residual *age itself* is unlikely in (iii); age-*linked* factors are not excluded |
| 2 | **Relatedness / within-label clustering** (433 FDR + 46 SDR; no family IDs) | moderate | moderate | **high** | For: childhood cells are nearly all relatives; within-label sibships make permutation/HC3 inference anti-conservative; an excess of 2.25 SD is within reach of modest unmodelled dependence. Against: cross-label pairs attenuate instead. Only 3 known pairs addressed (S1, p 0.008). Discriminating requires pedigree IDs or genotype-based kinship |
| 3 | **Ancestry / population structure** (unavailable) | moderate | low-moderate | moderate | For: ancestry confounds both HLA frequencies and V-gene usage, and the axis is V-usage-coupled; HLA carriage differs by group. Against: nothing - it is simply untestable here [[REV] D22 s5]. Discriminating requires genotype PCs or self-reported ancestry |
| 4 | **HLA class II/I haplotype structure beyond the 11 typed loci** (class I LD on extended haplotypes; DP; unphased two-field DQ coding) | **high for the axis** | low | possible | For: large negative-only DQ2.5/DQ6.2 effects on d; DR3/DR4 marginal effect absorbed by DQ2.5 (LD); class I not separable. Against: a residual T1D excess persists at M2 and in HLA-complete cases. Discriminating requires phased, full-resolution class I+II typing |
| 5 | **Preclinical autoimmunity among FDR negatives** (autoantibody status unavailable) | plausible, attenuating | plausible | plausible, attenuating | This acts mainly to *attenuate* T1D-vs-negative contrasts, so it works against detection rather than creating signal; it also makes C5-2's null easier to obtain. Discriminating requires autoantibody/preclinical staging |
| 6 | **Technical: V-call resolution, library/run batch, collection era** | moderate | moderate | moderate | For: technical factors dominated V/J usage variation in a 242-repertoire cross-study re-analysis and exceeded CD4 vs CD8 differences [OFF Vandoren 2026, section 3.4.1]; batch share of C5-1 hits sits at the top of its null range; S2 (batch-flag exclusion) is not robust. Against: V-call *resolution* is **not** supported as a repertoire-level pipeline marker (T1D 0.879 vs NEG 0.880) [[REV] D21 s4f], so that specific mechanism is withdrawn; batch proxy is balanced within cells (+0.005). Discriminating requires true batch/run IDs |
| 7 | **Disease state or predisposition (not necessarily antigen-specific)** | 4th-ranked candidate | possible | the target of the search | For: same direction vs CTRL and vs FDR; HLA-adjusted T1D-FDR excess +0.174 matches the M2 beta_d. Against: no disease duration, treatment, autoantibody or age-at-onset metadata; not more parsimonious than 1-6; nothing reaches identification |
| 8 | **Single rarefaction draw / representation choice** | n/a (different representation) | moderate | **moderate-high for the borderline p** | A label-independent draw keeps the permutation test exact conditional on it, so validity is unaffected; robustness is not. ~45% of rows kept, most rows have 1 template, so presence of low-occupancy families (where most top hits live) is largely re-randomised per draw [[REV] D21 s4e] |
| 9 | **Multiplicity and selection across >= 6 looks** | yes | yes | yes | The aromatic axis and the family representation were both selected on these data; the HLA questions were chosen after seeing cycle 4; the cycle-5 threshold/direction repeat cycle 3. All p-values are nominal across cycles. Only an independent cohort discriminates |
| 10 | **Sex imbalance** (-5.2 pp female in T1D within cells, unadjusted) | low | low | low | Not adjusted in C5-1; judged unlikely to matter at this magnitude [[REV] D21 s4a]. Cheap to check in any future dataset |
| 11 | **TRB germline haplotype / allelic variation** | low-moderate | low | low | Could couple V usage with V-proximal residues invisible to gene-level calls. Against: germline should be age-independent, yet d tracks age strongly; the aromatic excess is broad, not V-proximal. Discriminating requires TRB genotype/allele-level inference |

---

## 5. Superseded statements from my earlier Biology files

The earlier files are **not** edited. Each row below replaces the listed statement for all downstream use.

| # | Source statement (file, section) | Replacement wording |
|---|---|---|
| S1 | "HLA-imprinted repertoire structure" / "HLA-imprinted selection" / "reclassifies as HLA-imprinted" (c1_hypotheses.md H3, H5; c2_interpretation.md section on HLA; c3_interpretation.md 2.2) | **"associated with HLA class II haplotype carriage among T1D-negative donors (age/sex/depth/batch-adjusted)"**. "Imprinted" implies causal developmental imprinting and is not supported. Genotype precedes the repertoire, so reverse causation is excluded, but ancestry, relatedness and haplotype LD remain unaddressed [[REV] D22 s5] |
| S2 | "the expected signature of MHC-restricted convergent recognition" (c3_interpretation.md 1.4); "HLA-restricted convergent recognition should therefore be V-constrained" (2.4) | **"the pattern expected for HLA-restricted selection (convergent, V-restricted public families); recognition or antigen specificity is not implied"** [C3-m1]. Shared sequence or V restriction does not establish shared antigen recognition |
| S3 | "This fits HLA-shaped thymic selection of CDR3b composition" and any "thymic selection of CDR3 composition" claim (c3_interpretation.md 2.2; carried from c5_axis_results.md section 5) | **"compatible with HLA-dependent selection (thymic or peripheral) acting on V usage and/or CDR3beta; not tested"** [[REV] D22 s5]. The axis is 76% predicted by V usage, and whether HLA acts on within-cell content beyond V usage was not examined |
| S4 | "the difference is explained by age alone (conditional p 0.20)" (c3_interpretation.md 2.1 table, 2.3) | **"conditioning on an age spline attenuates the marginal burden difference by about 72% (0.45 -> 0.13, p 0.20): attenuation, not full explanation. Conditioning on log rarefied unique rows alone reverses the sign (-0.73), and burden mostly measures diversity at fixed depth"** [C3-M2a] |
| S5 | "Age is the organising axis ... no TCR-derived quantity has shown T1D information robust to these covariates" phrased as if age fully explains the family excess (c3_interpretation.md 1.1, 1.3) | **"age and age-linked factors (study-group mix, clonality, collection era) are the dominant axis; stratified design removes most (point estimate about 85%, imprecise, roughly 65-100%) of the marginal family excess count. A weak residual remains (C5-1, frozen SUPPORTED, p 0.0150), which is not robust"** [[REV] D21 s4d] |
| S6 | "The size artefact is a sufficient explanation of the marginal excess ... thinning removes the excess" (c2_interpretation.md section 4) | **Withdrawn as positive evidence.** About 59-74% of the cycle-2 excess is absorbed by age band x size jointly; the residual of 36-57 sequences is unresolved, with residual age within band the leading alternative. R1-thin is roughly size-neutral at low/moderate incidence (including the candidates' 20-49) and increasingly over-corrects from incidence 100; at 47.8% retention its nulls are weakly informative, so loss of significance is confounded with loss of power [CC-M3a-d] |
| S7 | DQ6.2-linked clonotype as "positive control / sensitivity calibration ... places an informal upper bound: if disease-specific public sequences exist here, their effects are smaller than this HLA effect" (c2_interpretation.md section 5) | **Withdrawn as a bound.** It is an existence demonstration, and using a post hoc discovered hit as its own control is circular. The pre-specified C3 PC1 / C5 PC-DQ8 are genuine positive controls for HLA-scale V-restricted structure, but they **bound neither diffuse nor T1D-scale effects**: they test a genotype contrast with a large expected effect, in donors who differ in whether a restricting element is present at all [B10; C3-M3b/d] |
| S8 | "The absence of any FWER-identified T1D family mostly reflects limited sensitivity ... not demonstrated absence" (c3_interpretation.md 1.4) - the word "absence" | Use **"not detected"** throughout. **"No T1D-associated family was detected or identified; this is not evidence of absence"** [[REV] D21 s5.8] |
| S9 | "The top T1D-leaning families are V-heterogeneous ... fits generation-bias sharing better than restricted recognition" (c3_interpretation.md 2.3); and any reading of the cycle-5 V display as "generation-driven rather than HLA-restricted" | **"V composition of the top T1D-leaning families resembles occupancy-matched random families (median top-V fraction 0.22 vs 0.27)."** No Pgen was computed, and V-heterogeneity does not diagnose HLA association: 3 of 10 DQ8 families are V-heterogeneous and the top primary hit CASRLAG.ETQYF has z_DQ8 3.65 [[REV] D21 s5.1] |
| S10 | "V-call resolution, a possible pipeline-version marker" as a confounder (inherited into my reading of the cycle-5 cross-tab) | **Withdrawn at repertoire level.** Repertoire-level TRBV20 resolution is 0.879 in T1D vs 0.880 in negatives (0.878 vs 0.880 by batch); resolution is row/junction-specific, not a repertoire-level pipeline marker. Unmeasured technical factors remain possible as a general limitation [[REV] D21 s4f] |
| S11 | "HLA explains part of the aromatic association, so HLA adjustment is confounder control" (c2_interpretation.md E6; c3_interpretation.md 2.2) | **"HLA is upstream of both the axis and T1D; M1 and M2 answer different questions."** NEG-only HLA-d associations reproduce the M1->M2 attenuation, which rules out an HLA-d link running only through disease, but cannot distinguish a common cause from HLA -> axis -> T1D. Also: the attenuation is 39% of the M1 effect, so HLA must **not** be said to explain most of the T1D-d association [[REV] D22 s5] |
| S12 | "FDR's intermediate position is fully accounted for by HLA" (reading carried from c5_axis_results.md section 4) | **"statistically removed by HLA adjustment (-0.012 [-0.115, +0.091]; compatible with about half to all)"**. Also note CTRL has no donors below ~17.5 y, so FDR-CTRL relies on the shared age spline [[REV] D22 s5] |
| S13 | "The d-age slope is of similar magnitude in both labels" (reading carried from c5_axis_results.md section 5) | **"point estimates close; equivalence not established"** (difference +0.028 [-0.037, +0.093] exceeds the pre-set similarity margin) [[REV] D22 s5] |
| S14 | "Intrinsic CDR3 composition" / bare "intrinsic" / "non-germline core" (c2_interpretation.md passim; c1_hypotheses.md H1) | **"within-cell (germline-matched) excess, statistically coupled to a V-usage/age/HLA repertoire axis"**; for position, **"broad across central positions k = 4-10 from C / k' = 4-10 from the end"**. "INTRINSIC" only as the frozen cycle-4 category name, always with that gloss [D18 s0] |
| S15 | C5-2 framing as "large differences excluded" and "the S families are not T1D-contaminated" (my cycle-5 candidate text, c3_interpretation.md 4 C5-2) | **"NOT DETECTED; approximate 95% interval -20% to +9% of the mean load, assuming independence; an aggregate of 10 families; comparator carriers are mostly FDR relatives, so attenuation is possible."** Step-A selection pooled both labels, which biases toward a positive T1D result, so the null is not an artefact of selection but the bound is, if anything, generous [[REV] D21 s4g, s5.6] |
| S16 | Naming CSAS.LNEKLFF and CAISESG.GSTEAFF as exploratory follow-up leads (c3_interpretation.md 2.4; cycle-5 candidate text) | **Do not carry named families forward.** Plug-in FDR 0.87, draw-sensitive ranks, and re-topping the same list on the same draw is not partial confirmation [[REV] D21 s5.3, s6] |

Statements in my earlier files that **stand**: the HLA-association reading of the DQB1*06:02-linked clonotype
(as association, not recognition); the ancestry caveat; the GC-bias vs junctional degeneracy caveat (no
nucleotide data); the COVX dAUC caution; the rule that no antigen or cell-subset claim can be made from CDR3beta
alone; the negative-class heterogeneity guidance (CTRL/FDR/SDR mix different contrasts); and the
order-of-magnitude argument for why an exact-public-sequence islet signal would be very hard to detect here.

---

## 6. Where non-significance reflects limited sensitivity rather than absence

| Null result | Why it is weakly informative | What it does bound |
|---|---|---|
| C3 H1-C conditional family excess (Holm 0.377) | Point excess is still ~46% of the marginal excess against a 2.75x wider null; the Bernoulli-bootstrap null carries replicate-level common shocks [C3-M1b, C3-S1]. Up to ~250 up-families are compatible with the null | Little |
| Family identification (all cycles) | maxT needs abs(z) of about 5.7 across 1.73M families; a family at 19/298 vs 9/610 just misses. Moderate effects at low occupancy are undetectable | Only very large, high-occupancy family effects |
| C5-1 S2 (batch-excluded) p 0.50 | 86% of repertoires retained, null SD 17; a halved signal (+20) is indistinguishable from none. The supporting "median z falls by exactly sqrt(n_sub/n)" argument is non-diagnostic, since that holds under signal and under pure noise [[REV] D21 s4b] | Nothing about whether the residual is batch-driven |
| C5-1 S4 (HLA-risk cells) p 0.64 | Observed count equals S3_adj's (279); the loss of significance comes from a higher null mean, and S4 also drops the burden halves. 23/25 top hits keep z >= 3.719 [[REV] D21 s4c] | Nothing specific about HLA mediation |
| HLA characterisation of the 294 hits (DQ8 z 1.04) | Null hit-set range -1.42 to 1.31 among negatives only; low power [[REV] D21 s4c] | Only a large DQ8 signature in the hit set |
| C5-2 within-carrier contrast (p 0.46) | Aggregate of 10 families; comparator mostly FDR; Wald interval assumes independence | Differences beyond about -20% to +9% of mean load |
| C5-3 DQ8 and DR3/DR4 effects on d (ns when mutually adjusted) | MDE80 0.15 s_f (DQ8) and 0.30 s_f (DR3/DR4, only 31 NEG carriers) [OBS c5ax s6] | Only effects larger than those MDEs |
| C5-3 d-age slope difference (p 0.40) | CI width ~0.13 per decade, about 90% of slope_NEG; T1D unsupported above ~40 y | Nothing; explicitly indeterminate |
| C1 H12 block (p_boot 0.070) | Borderline after calibration | Weakly: a large repertoire-summary block effect |
| C2 conditional public-sequence tests | Low power; the size-equalising instrument retains only 47.8% of occurrences | Little; residual unresolved |
| C4 usage-expected component (beta_e +0.037 [-0.030, +0.105]) | CI reaches about half of the total effect | Excludes the effect being mostly germline-implied |
| All label x HLA and label x age interactions | Low power throughout | Nothing |
| **Comparatively informative nulls** | C3 incremental prediction dAUC +0.0017 [-0.0010, +0.0044] (tight, though conditional on fitted fold models and optimistic); C1 upper bounds ~0.012-0.016; the C3 marginal-vs-conditional contrast for the burden shift; the C5-2 bound | These do meaningfully constrain incremental repertoire-level predictive information from the representations tested |

---

## 7. Scientifically motivated next investigations

All of these require **independent data or new data types**. None is a further look at this discovery set; this
dataset has been looked at at least six times and every remaining p-value is nominal across cycles. I explicitly
do **not** propose re-testing the aromatic axis, the convergent families, or any named family on DS8.

| # | Investigation | New data required | What it would discriminate |
|---|---|---|---|
| N1 | Replicate the within-cell aromatic/aliphatic axis and its HLA class II association in an independent, age-stratified, HLA-typed bulk TCRbeta cohort **without** T1D | Independent cohort; HLA typing; age | Whether the axis is a general HLA/age-associated repertoire trait (predicted) or something specific to this cohort's design, batch or ancestry. Alternatives 3, 4, 6, 9 |
| N2 | Test whether HLA class II carriage is associated with within-cell CDR3beta composition **beyond V-gene usage** | Any HLA-typed repertoire cohort (could be healthy only) | Whether HLA-dependent selection acts on CDR3beta content itself or only via V usage - currently unresolved and the key open mechanistic branch of section 3.3 |
| N3 | Separate germline retention from selection: compare productive vs **non-productive (out-of-frame)** rearrangements for the same aromatic/aliphatic positional pattern | Repertoire data including unproductive sequences (absent in DS8) | Recombination/trimming bias (visible in unproductive sequences) vs post-selection shaping. Directly addresses the V-side trimming alternative and the Gomez-Tourino 2017 [EPMC-logged] prior |
| N4 | Pedigree-resolved analysis: estimate within-label relatedness and re-run the family-level test with kinship-aware inference | Family/pedigree IDs or genotype-based kinship | Alternative 2, the leading competitor for the C5-1 residual. Also fixes the SE direction problem that currently cannot be signed |
| N5 | Ancestry-adjusted HLA-repertoire analysis | Genotype PCs or ancestry metadata | Alternative 3; whether HLA-V-usage associations are partly population structure |
| N6 | Preclinical staging: contrast autoantibody-positive FDRs, autoantibody-negative FDRs and probands on the same axis | Autoantibody/preclinical status | Whether the residual HLA-adjusted T1D excess tracks disease state or the overt-disease/treatment state; also quantifies the attenuation that currently weakens C5-2 |
| N7 | Subset- or phenotype-resolved repertoires (sorted naive/memory, CD4/CD8) in an age-matched design | Sorted or single-cell data | Whether the axis is cell-subset composition (the leading age-linked mechanism) rather than a per-cell compositional shift. DS8 is unsorted bulk blood, so this is untestable here |
| N8 | Paired alpha-beta and antigen-annotated data for the HLA-associated V-restricted families (e.g. the TRBV20 DQ8 set) | Paired-chain and/or specificity data | Whether these HLA-carriage-associated public families reflect shared antigen recognition at all - currently an open question, since V restriction alone does not establish it [OFF Vandoren 2026, section 3.4.4] |
| N9 | Pgen-aware / convergence-based nulls for any future public-sequence or cluster screen | New cohort + generative model | Whether family or sequence sharing exceeds what recombination bias alone predicts [OFF Vandoren 2026, section 3.3 and 3.4; OFF-sec Pogorelyy frameworks, their refs 58-59] |
| N10 | Explicit batch/run modelling | True batch and run IDs, library protocol metadata | Alternative 6; DS8 has only a batch proxy, and S2 is not robust |

---

## 8. References, with provenance

Read or re-read **this session**:
- **Vandoren et al. 2026, Immunological Reviews** [OFF] (/workspace/background/literature/IMR-340-0.txt).
  Re-read this session: sections 3.4 / 3.4.1 (lines 630-669) - repertoires are shaped by HLA genotype, infection
  history, age and geographic background, which "can introduce strong signals that may overshadow
  disease-specific effects"; HLA-allele frequency differences make TCRs appear enriched "even in the absence of a
  disease-specific immune response" (HLA-B27 arthritis example); technical variability (library prep, platform,
  individual sequencing runs) causes systematic composition shifts, exceeding CD4 vs CD8 differences in a
  cross-study re-analysis. Carried from the logged earlier readings of the same file: section 3.3 (public
  clonotypes from V(D)J recombination bias and thymic selection without shared antigen; Pgen-aware nulls
  recommended); section 3.4.4 (top-down methods do not measure antigen specificity); p.1 / line 76 (germline
  CDR1/CDR2 contact MHC, CDR3 contacts peptide). **Contribution:** supports ranking HLA, age and technical
  factors as leading non-disease explanations; supports the V-restriction expectation for HLA-associated
  families; bounds all specificity claims.

Cited from the traceable logs /workspace/work/biology/c1_literature_log.md and c2_literature_log.md (not
re-retrieved this session):
- **Gomez-Tourino I, Kamra Y, Baptista R, Lorenc A, Peakman M. 2017. Nat Commun.** [EPMC-logged] PMID 29176645;
  PMCID PMC5702608; DOI 10.1038/s41467-017-01925-2. Shorter TCRB CDR3 in sorted CD4 subsets in T1D, from more
  deletions and fewer insertions, also in unproductive sequences. **Contribution:** the only published
  directional prior for a recombination-level junctional difference in T1D; motivates N3. **Limitation/contrary
  evidence:** DS8 does not reproduce the length direction and contains no unproductive sequences, so the
  decisive test is unavailable; sorted subsets vs unsorted bulk are not comparable designs.
- **Eugster A, ..., Peakman M, Gomez-Tourino I. 2024. Nat Commun.** [EPMC-logged] PMID 39472557;
  PMCID PMC11522472; DOI 10.1038/s41467-024-53255-9. GAD65-specific truly naive T cells present in healthy
  donors and patients with similar effector/memory ratios; the reported difference was in clonal size, not
  presence. **Contribution:** makes the exact-public-sequence null biologically unsurprising and argues that
  presence/absence is a poor discriminator for islet-reactive-like sequences; supports N6/N7.
- **Fozza C et al. 2012. Immunobiology.** [EPMC-logged] PMID 22341303; DOI 10.1016/j.imbio.2012.01.002.
  **Contribution:** standing familial-confounding caution only (n = 5 twin pairs; weak evidence); relevant to
  alternative 2 and N4.
- **Proffer et al. 2026, Immunol Rev.** [EPMC-logged] PMID 42841219; DOI 10.1111/imr.70183. Background only; it
  warns that apparent repertoire signatures may reflect cohort composition. Not used to support any claim here.
- **Chronister et al. 2021, Front Immunol 12:640725** [OFF] (fimmu-12-640725.txt; DOI
  10.3389/fimmu.2021.640725; no PMID in the offline file, so none is asserted). At TCRMatch similarity 0.94,
  recall 0.213 / precision 0.532 for same-epitope recognition. **Contribution:** quantitative bound on how
  weakly CDR3 similarity implies shared specificity; underpins S2 and N8.
- **Widrich et al. 2020, NeurIPS (DeepRC)** [OFF] (offline file, Table 1 only). On the real CMV cohort, AUC 0.831
  (DeepRC) vs 0.699 (burden test), witness rates down to ~0.01%. **Contribution:** scale benchmark for a strong,
  chronic, expansion-driven exposure, against which an islet-autoimmune blood signal should be expected to be far
  weaker; supports section 6.
- Secondary citations inside the offline review, **not retrieved**, title/venue only [OFF-sec]: Emerson et al.
  2017, Nat Genet 49:659; DeWitt et al. 2018, eLife 7:e38358; ElAbd et al. 2026, Commun Biol 9:50 (HLA-associated
  public TCRs); Quigley et al. 2010, PNAS 107:19414 (convergent recombination); Sharon et al. 2016, Nat Genet
  48:995 (MHC variation and TRBV expression bias); Breëns 2026 and Wedderburn 2001 (CMV/EBV imprints);
  Pogorelyy frameworks (Pgen-aware enrichment).
- **[unverified]** (prior knowledge, not used to support key claims): Stadinski et al. 2016 on hydrophobic
  CDR3beta positions and self-reactivity; the dominant protection of DQB1*06:02 and the risk ranking of
  DR3-DQ2/DR4-DQ8 haplotypes in T1D; the tight LD of the DRB1*15:01-DRB5*01:01-DQA1*01:02-DQB1*06:02 haplotype;
  age-related changes in naive/memory composition and thymic output; the rarity of islet-reactive T cells in
  blood.

**Europe PMC status:** not queried in this session or at any point since D6, where two consecutive HTTP 502
errors occurred; per protocol the service was stopped for the whole investigation. No new literature search was
performed, and none is claimed. **Excluded by standing decision:** Rawat et al. 2026, Sci Adv, PMID 41686902,
DOI 10.1126/sciadv.adx7448 (and its 2024 preprint) - not opened and not used as prior, support, calibration or
validation, because it may describe the source cohort and would risk circularity.

---

## 9. Agreement with the reviewers

I accept all D21 and D22 corrections that bear on biological wording, including the replacement of
"HLA-imprinted", the removal of "thymic selection of CDR3 composition", the "not detected" vocabulary, the
withdrawal of the "generation-driven rather than HLA-restricted" reading, and the removal of V-call resolution as
a repertoire-level technical marker. I have no substantive disagreement.

Two points of emphasis rather than disagreement:
1. **On "HLA is upstream of both; M1 and M2 answer different questions"** [[REV] D22 s5]: I agree the data cannot
   separate a common cause from HLA -> axis -> T1D, and I add why this is hard in principle from repertoire data
   alone: the same HLA molecules both select the repertoire and present the autoantigen, so an HLA-associated
   repertoire trait and HLA-conferred risk are expected to co-occur whether or not the trait is on the causal
   path. Deciding between them needs intermediate phenotypes (N2, N6, N7), not more adjustment.
2. **On the C5-1 residual** [[REV] D21 s4a]: I agree with "frozen SUPPORTED but weak and not robust", and I make
   the ranking explicit: **within-label relatedness**, not batch, is the leading non-disease competitor, because
   the excess is only 2.25 null SDs, childhood cells are almost entirely relatives, and within-label clustering
   biases the permutation test anti-conservatively. This is consistent with D21's own statement that relatedness
   could account for an excess of this size.
