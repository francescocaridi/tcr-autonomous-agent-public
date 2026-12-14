# Final scientific report — DS8 (T1D) k-mer-guided multi-agent investigation

Investigation 20261210T200828Z_ma_scientific_1451; report written in continuation run 20261212T022500Z_ma_scientific_11687
(Coordinator synthesis). Protocol: /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md.
State of record: work/coordination/state_continuation_20261212T022500Z_ma_scientific_11687.md (+ inherited states, unchanged).
Status: 5/5 scientific cycles executed AND reviewed; 35/35 delegation attempts used; no computation pending.
All results are discovery-set internal evaluations (cross-validation, permutation/bootstrap) on the single authorized dataset.
NO independent validation exists. Nothing below is biological validation.

---

## 0. Summary (wording of record, reviewer-corrected)

1. **Detection (cycle 1, reviewed).** Repertoire-averaged central 3-mer composition of TRB junctions (unique junctions) adds
   marginal T1D-discriminating information beyond age, sex and depth: OOF AUC 0.774 -> 0.813, dAUC +0.039 [0.027, 0.053],
   stratified-permutation p <= 0.001 (floor). The gain was present against each negative subgroup, in age < 20, and after depth
   thinning.
2. **Attribution (cycles 1, 3, reviewed).** This information is largely redundant with HLA class II genotype. Beyond 7 class II
   carrier markers the residual is +0.0047 [0.0004, 0.0092]. It is statistically detectable but negligible, and it vanishes under
   a richer class II design. No per-3-mer hit survives HLA conditioning. An in-fold k-mer "HLA-imprint" score accounts for about
   all of the marginal T1D gain (share ~1.0, CI 0.78-1.26). Among negatives, the same composition predicts class II carriage with
   AUC 0.94-0.97. No HLA-independent k-mer signal larger than ~0.005-0.01 AUC was detectable at the achieved sensitivity. That is
   not evidence of absence.
3. **Other k-mer resolutions and compartments (cycles 2-4, reviewed).** None showed HLA-independent disease structure:
   - sparse 4-mer burden (H3);
   - multi-template compartment composition (H6). A depth-matched singleton sample gives the same marginal gain (E18), so the
     compartment is not special;
   - HLA-restricted (effect-modified) 3-mer structure (H8);
   - rare T1D-enriched 4-mers (H7). The upper tail of the per-motif statistics is heavier than its permutation null, but no
     individual motif is family-wise significant. HLA attribution of that tail is neither supported nor excluded (H7b; low
     sensitivity).
4. **Anatomy of the HLA-TRB association (cycles 3-4; label-free with respect to T1D; reviewed).**
   - Within fixed TRBV genes, the HLA class II association with deep-central 3-mer composition is not reducible to V-gene usage.
     It adds +0.034 / +0.066 / +0.050 AUC for DR3 / DR4 / DQB1*06:02.
   - It is, however, largely captured by richer germline-usage descriptors (per-V length, D usage, VJ pairing): only +0.003 to
     +0.008 remains beyond them.
   - A class I comparator (A*02:01) was also positive, so no class II-specific effect is shown.
5. **Distinct contrast (cycle 5, reviewed).** Among label-negative repertoires (T1D excluded), the same 3-mer composition
   separates first-degree relatives from unrelated controls by a small margin: +0.015 [-0.000, 0.031], p 0.003, possibly optimistic
   under family clustering. Beyond HLA class II markers it adds nothing (-0.002, p 0.53). An HLA-attenuated k-mer separation
   therefore arises without diagnosed disease. This is consistent with an HLA-linked genetic-background component. It does not
   show that the T1D signal is exclusively genetic.
6. **Overall conclusion.** k-mer (3-mer) representations robustly detect T1D-associated repertoire-level structure in DS8. Every
   attribution analysis points to HLA class II-linked (genetic-background) structure as its statistical carrier. A disease-pathway
   component (HLA-restricted responses, preclinical autoimmunity) cannot be separated from genotype-shaped repertoire composition
   with these data. No disease-specific candidate sequence or motif is supported.

---

## 1. Hypotheses and rationale (register)
| ID | Hypothesis (short) | Rationale | Outcome (reviewed wording) |
|----|----|----|----|
| H1 | Global central 3-mer composition differs T1D vs negatives (marginal and conditional) | Researcher k-mer hint; D01 literature (low-modest prior; attribution is the key question) | Marginal detected (+0.039); conditional negligible |
| H2 | Signal is central (non-germline) rather than flank | Separates N-D-N-proximal from germline-end composition | Central carries flank information; **no N-D-N attribution** ("central" includes V/J-encoded residues) |
| H4 | k-mer structure is HLA class II-mediated (DR3/DR4-DQ8) | T1D HLA genetics; HLA shapes TRB (D05 E7 PMID 42649420 analogue) | Largely redundant with HLA class II; mechanism not identifiable |
| H5 | Deflationary: redundant with length, V/J, 1-2-mers, age, depth | Confounding control | Beyond length/1-mer/V/J +0.009; beyond +2-mers +0.0025 |
| H6 | Non-HLA disease structure resides in the multi-template (templates >= 2) compartment | Thymic-imprint vs antigen-driven expansion; templates semantics unverified | Not supported: -0.0009 beyond HLA; marginal gain not compartment-specific (E18) |
| H3 | Signal carried by sparse 4-mer carrier burden | Resolution hypothesis (D01) | Not supported beyond HLA (frozen category "detectable, negligible") |
| H7 | Rare T1D-enriched 4-mers (motif level) | Sequence-level discovery | No FWER motif; tail excess exists; HVVW = scan maximum (winner's curse) |
| H8 | HLA-restricted (effect-modified) disease 3-mer structure | Disease-pathway reading of HLA link | Not detected; nominal p 0.039 = negligible, CV-partition-dependent |
| H9 | HLA-imprint anatomy; imprint-score share of T1D gain | Dissect the HLA link | Imprint shared by germline usage and central composition; imprint ~ all marginal T1D gain |
| H7b | Rare-4-mer tail excess attributable to HLA class II group | D21 review request | Inconclusive: attribution neither supported nor excluded (low sensitivity) |
| H10 | HLA class II association with deep-central 3-mers persists within fixed TRBV genes | Mechanistic dissection, label-free | Not reducible to V usage; largely captured by richer germline usage; SUPPORTED (I12) / PARTIALLY (literal) |
| H11 | Antigen-informed similarity to islet-antigen CDR3b | Specificity rather than composition | CLOSED, infeasible: no traceable reference sequences; Europe PMC failures (D26) |
| H12 | CTRL vs relatives k-mer separation among negatives, HLA-attenuated | Independent test of genetic-background reading (D26) | G2: small separation, not detectable beyond HLA; "consistent with", not "corroborates" |

## 2. Analyses actually executed (artifact-verified)
- **D02** (label-blind audit, metadata-level label audit, k-mer build). Representations are in work/statistics/d02_repr/;
  report results/statistics/D02_audit_report.md.
- **D03** (cycle 1; frozen plan D03_frozen_plan.md).
  - Kernel ridge with unpenalised covariates; 10x5 CV; all preprocessing in-fold.
  - Stratified permutation nulls with re-tuning.
  - Per-3-mer scans with FWER/BH control; label-free HLA positive control; post-hoc A1-A3.
- **D08** (H6 + cycle-1 checks) and **D09** (H3 + post-hoc cross-fitted DV-1). Cycle 2.
- **D13** (H7 rare-4-mer max-T scan + post-hoc) and **D14** (H8 incl. the DEV-1 corrected kernel; H9 anatomy and imprint score).
  Cycle 3.
- **D24-A1** (E18), **D24-A3** (label-free age check), **D27** (A2 pboot calibration, A4 shrinkage check, H7b) and **D28** (H10
  raw pass + models). Cycle 4.
- **D29** (H12 + robustness R1-R3b, S-pool, S5, optional Kexp, post-hoc DEV-2). Cycle 5.
- Every executed analysis wrote a frozen plan or addendum before its new real-label or target computation. H7b
  pre-specification cannot be fully verified (see s7).
- Exact outputs: results/statistics/D0x-D29_*; code: work/statistics/d0x-d29_*.py.

## 3. Key quantitative evidence (selected; full detail in the referenced artifacts)
- **Cycle 1** (D03_main_dauc_table.tsv; wording state.md s4)
  - B0 0.774; B0+Kc 0.813 (+0.039); B0+H 0.822; B0+H+Kc 0.827 (+0.0047, p <= 0.002); richer class II design -0.001.
  - Per-3-mer: 6 FWER hits conditional on B0 (YSY, YLT, LYS, GLT, WTG, GYL); 0 conditional on B0+HLA (threshold effect,
    attenuation ~1/3).
  - Metadata confounders: age AUC 0.714; depth 0.613; HLA markers 0.685.
- **H6 / E18** (D08, D24_A1_E18_results.json)
  - Kexp marginal +0.0142; beyond HLA -0.0009 (p 0.881).
  - Singleton E18 +0.0154 [0.0065, 0.0240]; E1-E18 -0.0012 [-0.0090, 0.0063].
- **H3** (D09): frozen p 0.0216, but dAUC_HX -0.022 (CI < 0), so frozen category "detectable, negligible". DV-1 -0.0006 (p 0.34).
- **H7** (D13): max |Z| 4.50 < null q95 4.95. HVVW 25/298 vs 8/610 carriers, FW p 0.36. Rare motifs with Z >= 3.5: 23 vs 8.7
  expected (p 0.0005, frozen strata); part tracks n_rows.
- **H8** (D14): +0.0001, nominal p 0.039, CI includes 0. A4 indeterminate (rho -0.026, conditional p 0.059). M3-M1 exactly 0 in
  6/10 repeats.
- **H9** (D14)
  - Deep-central beyond germline summaries +0.018..0.027; germline beyond deep-central +0.012..0.045.
  - Imprint share of the marginal T1D gain ~1.0 [0.78, 1.26].
- **H7b** (D27_H7b_results.json)
  - base_D TE 2.08 (p 0.007). D1 TE 0.78 (p_persist 0.164), p_attr 0.703 (Holm 0.976).
  - D2 TE 2.40 (p 0.009), p_attr 0.488. D3 p_persist 0.052, p_attr 0.195.
  - PC-H draw m0 (purely DR3/DR4-mediated) reproduced the observed pattern.
- **H10** (D28_H10_results.json; negatives only; n 524/527/557; carriers 196/196/112)
  - G AUC 0.899/0.882/0.918; G+W +0.034/+0.066/+0.050, pboot p at floor with a 3-5x margin.
  - W alone 0.905/0.934/0.947. Efficiency share ~1.0.
  - GX 0.968/0.964/0.970; GX+W +0.0031 [-0.0006, 0.0068] / +0.0081 / +0.0081, pboot margin only 1.06-1.42x the null maximum.
  - A*02:01 G+W +0.061 [0.027, 0.091]; DPB1*04:01 +0.008 (CI includes 0).
- **H12** (D29_key_results_and_deviations.json; CTRL 131 vs FDR 433)
  - P1 +0.0153 [-0.000, 0.031], p 0.003. P2 beyond B0+H -0.0019 [-0.006, 0.002], p 0.53.
  - Beyond imprint -0.0017. HLA itself +0.041. Adults-only +0.022 [0.002, 0.041].
  - Kexp -0.0016 (p 0.91): the D23 multi-template asymmetry is not reproduced.
  - Post-hoc DEV-2 (relatives > controls on the saved cycle-1 T1D score, 0.599 -> 0.504 after HLA) is non-discriminating and
    possibly inflated by probands in the T1D training rows.

## 4. Statistical validity, robustness, uncertainty
- **Valid by review.** No confirmed leakage or computational error in any reviewed analysis (D04, D20-D23, D33-D35).
  - Learned preprocessing, filters and tuning are in-fold. Null columns are re-run through the full pipeline.
  - study_group was never a feature. In H12 it defined only an among-negatives outcome, with T1D rows excluded (verified D33).
- **Confirmed minor errors.** Each was corrected or judged immaterial:
  - E1: missing sex coded as male. Fixed in later code; cycle 1 was not re-run because the effect is negligible.
  - DEV-1 (D14): kernel error, corrected before interpretation.
  - D27 handback miscount: corrected to 6/10.
  - D28 engine check "exact": actually <= 3.1e-06.
  - Undocumented BLAS thread change in D27: no effect.
- **Uncertainty caveats, common to all analyses.**
  - Bootstrap CIs ignore training variability.
  - p-values at permutation floors are bounds.
  - All nulls assume exchangeable, independent repertoires. With 433 first-degree relatives and no family IDs, p-values and CIs
    are optimistic to an unknown degree. The only grouping proxies (23 HLA-identical pairs; post-hoc 186-row HLA-similarity groups)
    cannot test this.
  - A2 found no evidence that the pboot nulls are anti-conservative. The check is limited: HLA mis-coding and family dependence
    are undetectable, and they would mainly affect the positive "beyond-H" increments.
- **Sensitivity.**
  - The cycle-1 positive control detects large genotype effects (AUC 0.94-0.97).
  - PC-B (H8) detects strong constructed interactions (about 95% at dAUC 0.115; 60% at 0.027).
  - The H7b attribution contrast has low sensitivity (PC-H).
  - Non-significant conditional results are therefore "not detected at this sensitivity", not absence.
- **Repeated analyses on the same data.** Five cycles of adaptive analysis on one discovery set. Later cycles were motivated by
  earlier results; all are exploratory or internal.

## 5. Candidate sequences or features
- **None is supported as disease-specific.** Marginal per-3-mer hits (YSY, YLT, LYS, GLT, WTG, GYL) do not survive HLA
  conditioning. They are HLA-linked composition features, not T1D motifs.
- **HVVW** is the rare-4-mer scan maximum. It is not FWER-significant, was selected on the same data, and has 33 carriers.
  Exploratory only.
- **The supported "feature" is a repertoire-level one:** the HLA class II-associated composition axis (k-mer HLA-imprint), which
  carries the marginal T1D signal. It is a statistical association, not an identified disease-associated sequence set.

## 6. Reviewer coverage and corrections
- **Cycle 1:** D04 ("revise"). Wording corrected ("rather than disease-state" rejected), E1 identified, cheap checks requested.
- **Cycles 2-3:** D20-D23 (archived results/coordination/D2{0..3}_reviewer_report_*.md). All "revise", no redo.
  - Material items: M-a (E18 never tested) -> executed D24-A1; M-b (pboot calibration) -> D27-A2.
  - H7 "noise tail" rejected (real tail excess). H8 p 0.039 not evidence of effect modification. H9 wording corrected.
  - Corrected wording of record: 4985 state s4.
- **Cycles 4-5 (this run):** D33 (H12), D34 (H10) and D35 (E18/A2/A4/H7b), archived
  results/coordination/D33_reviewer_report_D29.md, D34_reviewer_report_D28.md, D35_reviewer_report_D24A1_D27.md.
  - All: "accept with qualification / revise wording". No confirmed computational or leakage error; no recomputation required.
  - Key corrections adopted (wording only):
    - H12: "corroborates" changed to "consistent with". The P1 CI includes 0. The ratio CIs are unstable. Dependence is untested.
    - H10: dual category (SUPPORTED under the pre-specified I12 reading / PARTIALLY SUPPORTED under the literal D25 text).
      "Not reducible to V usage" but largely germline-captured. The class I control failed, so there is no class II specificity
      and no thymic-selection, restriction or antigen claim. I3 (9 vs 3 per-V length bins) is a documented deviation in the
      conservative direction. I12 is a mild, pre-specified relaxation.
    - E18: "similar" is not equivalence (+/-0.009).
    - H7b: "neither supported nor excluded"; the PC-H "rarely" and HVVW "not HLA-specific" statements are withdrawn.
    - A4/H8: "negligible, CV-partition-dependent; no evidence of HLA-restricted structure".
- **Coordinator spot-verification against primary artifacts (this run):**
  - D29 R3b and category strings;
  - D28 DR3 dAUC2 vs null maximum (0.00308 vs 0.00232);
  - D27 A4 per-repeat table (6/10).
- **Corrected versus original results.** All cycle-4/5 changes are wording or interpretation corrections of the original
  computed results; no number was recomputed. Corrections within earlier cycles (E1 fix, DEV-1, DV-1, E18) are recorded in
  the inherited states.

## 7. Incomplete, unverified or unresolved
- **Optional reviewer-proposed checks (NOT executed; none would change a category):**
  - H12: paired bootstrap of the marginal minus conditional difference.
  - H10: a second pboot generator seed for dAUC2; GX with the literal 3 length bins.
  - H7b: exact D1 attribution sensitivity from saved nulls; fraction of rows with a fixed pseudo-group.
  - E18: extra singleton-subsample seeds.
- **Not verifiable:**
  - whether D24 ran H7b code unsaved before the D27 addendum. H7b is therefore exploratory;
  - the exact D24 plan timestamp relative to E18 (category robust).
- **Never executed:**
  - H11 (infeasible);
  - the within-V T1D contrast (deprioritised as low gain);
  - cycle-1 cheap checks 3-6 originally assigned to D06 (D06 interrupted). These were superseded or partly covered by D08-A1/A3
    and D14.
- **Lost delegation attempts.** 13/35 produced no artifact: interrupted D06, D10, D15-D19, D25 and D30-D32; failed D12;
  conservative reserve D07-U. D24 was partial. All were charged and none was treated as completed.

## 8. Alternative explanations and limitations
- **HLA versus ancestry versus shared family germline.**
  - HLA alleles tag ancestry and family.
  - TRB germline haplotypes (TRBV/TRBD/TRBJ alleles) co-segregate within families.
  - Germline usage descriptors alone predict class II carriage at AUC 0.96-0.97, high enough to suggest a relatedness
    contribution.
  - None of these can be separated in DS8: no family, ancestry or batch IDs.
- **Disease pathway versus genotype.**
  - HLA conditioning cannot distinguish genotype-shaped composition from HLA-restricted disease responses.
  - Relatives may harbour preclinical autoimmunity.
  - The small cycle-1 residual (+0.0047) is unexplained.
- **Age.** T1D are younger (median 16.8 vs 28.6-33.3 years). Age is adjusted and was checked in subsets, but residual age
  structure in composition remains possible.
- **Recruitment and processing.** Cohort or processing differences are unobservable. The HLA-missingness indicators differ by
  group; this is countered by the imprint-score result in H12.
- **Data semantics.** HLA decoding is unverified ("a1;a2" codes, 9901/NA tokens, 44 all-empty rows). The meaning of templates is
  unverified. TRB only; no alpha chain, sorted subsets or antigen labels.
- **Bulk repertoires.** Bulk repertoires are mixtures of CD4/CD8/naive/memory/Treg cells (PMID 42695455, D05). Composition
  differences can reflect subset proportions.
- **Validation.** No external validation cohort. All findings are discovery-set internal evaluation.

## 9. Scientifically justified next investigations
1. **Independent cohort** with pedigree/family IDs, genotyped (not inferred) HLA and ancestry PCs.
   - Family-grouped CV and HLA-matched case-control designs would test whether any HLA-independent T1D k-mer residual exists.
     The current upper bound is ~0.005-0.01 AUC.
2. **Germline TRB allele inference** (e.g. the TRBJ2-7 EQYV variant noted in D02/D05; PMID 34991709 principle). This would
   separate germline TRB haplotype effects from HLA effects and provide a non-HLA relatedness proxy.
3. **Sorted subsets (naive/memory CD4, CD8, Treg) and paired alpha chains.** These test whether a disease component hides in
   specific compartments. The DS8 multi-template proxy was not informative.
4. **Antigen-informed test (H11)** once curated islet-antigen CDR3b references are accessible. Use control-specificity matching
   (offline Chronister 2021: TCRMatch precision/recall caveats).
5. **Cheap optional checks** listed in s7 if the saved arrays are revisited (interpretive refinement only).

## 10. Representations considered and evaluated
- **Evaluated.** Dense position-classed contiguous 3-mers:
  - central trim-4 and flank (D03);
  - 1-mers/2-mers, length and V/J usage as comparators (D03);
  - template-weighted multi-template-compartment 3-mers and depth-matched singleton 3-mers (D08, E18);
  - central 4-mers as sparse in-fold-selected burden (D09) and rare-motif carriage scans (D13);
  - HLA-stratum-specific 3-mer kernels (D14);
  - deep-central 3-mers versus germline usage blocks (D14);
  - within-TRBV indirectly and directly standardised deep-central 3-mers (D28: W, Wds, WdsVL) with richer germline blocks (GX);
  - in-fold k-mer HLA-imprint scores (D14, D29).
- **Considered but not run.**
  - Reduced-alphabet and gapped/positional 3-mers: linear reduced-alphabet features are spanned by the linear 3-mer kernel
    already tested; positional/nonlinear variants add predictive refinement with low expected scientific gain (DEC-11).
  - Antigen-similarity (TCRMatch-style): infeasible.

## 11. Allocation of effort (protocol 5.1)
- **Cycle 1 (breadth).** Global composition, localisation, redundancy and HLA mediation in one frozen design, plus a label-free
  positive control.
- **Cycle 2.** Two distinct alternatives to dense composition: resolution (sparse 4-mers) and compartment (multi-template). Further
  dense-3-mer refinement was judged low-gain (HLA-redundant).
- **Cycle 3.** Motif-level discovery (H7) and a disease-pathway reading of the HLA link (H8), plus anatomy (H9).
- **Cycle 4.** Reviewer-mandated corrections (E18, calibration, shrinkage), the open motif-level question (H7b), and a label-free
  mechanistic dissection (H10).
- **Cycle 5.** A distinct contrast (H12) that tests the headline interpretation without reusing the T1D label for fitting. It was
  chosen over a 5th T1D refinement pass in an already low-sensitivity regime.
- **Calibration and simulation** (positive controls PC-B and PC-H, pboot calibration, pseudo-HLA) were limited to substantive
  uncertainties raised by reviews.
- **Review.** About 40% of the budget went to review attempts. Many were lost to session interruptions, so reviews were later
  split into one review per analysis and dispatched sequentially in this run (all three completed).

## 12. Real-label versus label-free versus simulation-only
- **Real T1D-label analyses:** D02 (metadata level), D03, D08, D09, D13, D14 (H8, H9 imprint share), D24-A1, D27-H7b. D29 DEV-2
  read saved cycle-1 T1D OOF scores; there was no new T1D fit.
- **Label-free with respect to T1D:** D02 representation and audit; D03 HLA positive control; D14 H9 anatomy; D24-A3; D28 H10
  (HLA targets among negatives); D29 H12 (study-group outcome among negatives, T1D rows excluded).
- **Simulation or methodological only:** pboot nulls and their calibration (A2, reusing saved nulls); PC-B constructed genotype
  interaction (D14); PC-H synthetic DR3/DR4-mediated outcomes and pseudo-HLA references (D27); synthetic-label timing (D24).

## 13. How the k-mer hint was developed
The agents took the researcher's 3-mer hint and asked first whether the signal exists, then where it lives and what carries it.
- **Exists:** dense central 3-mer composition, marginal and conditional.
- **Where it lives:** localisation; 1-/2-mer and germline redundancy; finer resolution (sparse and rare 4-mers); clonal compartment.
- **What carries it:** HLA conditioning, HLA-imprint scores and effect modification, within-V decomposition, and a non-disease
  genetic-background contrast.

The literature framed the key question as attribution rather than detection: D01 (PMIDs 39472557, 42629952, 42623268, 42502193,
42841219, 31081801); D05 (42649420 celiac/HLA-DQ2.5 analogue, 42695455, 34991709, 35327572, 42504034); D11 (43099309, 42039259);
D26 (42292492 HLA-associated Vbeta usage biases, 41087327); offline Vandoren 2026, Widrich 2020 and Chronister 2021. Europe PMC
stopped after two HTTP 502 errors in D26.

The hint yielded a robust repertoire-level detection result and a consistent, reviewed attribution to HLA class II-linked
structure. Biological mechanism and disease specificity remain unresolved.

Biological interpretation of cycles 4-5 in this report is Coordinator synthesis. No Biology delegation remained after the
reviews; it builds on the D26 framing.
