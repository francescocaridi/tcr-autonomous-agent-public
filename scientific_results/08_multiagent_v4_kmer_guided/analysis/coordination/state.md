# Shared scientific state — V4 DS8 k-mer guided investigation

State file (Coordinator-owned; specialists read-only): /workspace/work/coordination/state.md
Protocol: /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md
Session: initial (no inherited state). Started 2026-12-10.

## 0. Verified data contract (Coordinator field-level check, 2026-12-10)
- Input (read-only): /workspace/data/ds8/ — 908 *.tsv repertoires + metadata.csv (uncompressed).
- metadata.csv columns: repertoire_id, filename, label_positive (True/False), study_group_description,
  sex, age, A, B, C, DPA1, DPB1, DQA1, DQB1, DRB1, DRB3, DRB4, DRB5.
- Labels verified by count: 298 True (all study_group T1D); 610 False (CTRL 131 / FDR 433 / SDR 46 per protocol).
- study_group_description reveals label -> NEVER a predictive feature/target proxy. May be used only for
  descriptive stratification / negative-subgroup sensitivity analyses (e.g., T1D vs CTRL only), clearly labelled.
- sex: F/M; at least one negative (FDR) row has EMPTY sex (line 129). Do not silently impute.
- age: numeric float (years). Visible FDR ages include adults (~38-40) while T1D rows seen are ~11-19 -> age is a
  major suspected confounder (to be quantified).
- HLA: each locus is "allele1;allele2" as 2-4 digit codes without locus prefix (e.g. DRB1 "301;401").
  Tokens observed: "NA" (missing allele) and "9901" (apparently placeholder, e.g., absent DRB3/4/5 gene) —
  interpretation of 9901 NOT verified; treat as ambiguous, document any recoding.
- Repertoire TSV columns: junction_aa, v_call, j_call, d_call, templates. Chain: TRB only (TCRBV/TCRBJ naming,
  Adaptive-style). No alpha chain, no antigen labels, no batch/family identifiers.
- v_call can be ambiguous ("TCRBV12-03/12-04") or family-level ("TCRBV06"); d_call can be "unknown".
- Some junction_aa do not start with C (e.g., "ADTGELFF", "ASSLILGTGELFF") -> possibly truncated/non-canonical;
  handling must be documented.
- junction_aa unique within each repertoire (protocol). Total rows 93,636,523.
- templates: integer; NOT assumed to be quantitative biological abundance without justification.
- No family identifiers: FDR/SDR are relatives (presumably of T1D probands) -> potential familial dependence
  between repertoires (incl. across labels) cannot be resolved directly.

## 1. Investigation status
- Current cycle: 2 (cycle 1 closed after review D04)
- Delegation attempts used: 6 / 35 (D01-D05 completed; D06 dispatched). Remaining: 29.
- Completed: D01-D05. Pending: D06. Interrupted: none.
- Real-label analyses performed so far: metadata-level (D02) and k-mer real-label cycle-1 analyses (D03, frozen
  plan D03_frozen_plan.md written before execution).

## 2. Hypothesis register
(Source: results/biology/D01_hypotheses_literature.md; draft design results/statistics/D02_audit_report.md)
| ID | Hypothesis | Status | Real-label run? |
|----|-----------|--------|-----------------|
| H1 | Global CDR3β 3-mer composition (unique junctions) differs T1D vs negatives (marginal + conditional) | frozen for cycle 1 (D03) | not yet |
| H2 | Any signal is central/N-D-N (non-germline) rather than germline-end/composition driven; conditional on length | partial in cycle 1 (central vs flank classes) | not yet |
| H3 | Signal carried by a low-witness-rate sequence subset; repertoire-averaged 3-mers wrong resolution; sparse motif-carrier burden better | deferred (cycle 2 candidate) | no |
| H4 | k-mer structure HLA-mediated (DR3/DR4-DQ8); HLA-associated 3-mer structure among negatives = label-free positive control | cycle 1 (HLA baseline + negatives-only positive control) | not yet |
| H5 | Deflationary: 3-mer discriminative content redundant with age, depth, CDR3 length, V/J usage | cycle 1, evaluated jointly with H1 | not yet |
| H6 | Disease-state (non-HLA) structure, if present, resides in the expanded (multi-template, likely antigen-experienced) compartment rather than in unique-junction composition dominated by thymic selection | cycle 2 (D06) | not yet |
(Update after D03/D04: H1 executed+reviewed (C1 accepted w/ qualification); H4 executed+reviewed (HLA largely accounts for
increment; attribution qualified); H5 executed+reviewed (K beyond S borderline 0.009, beyond S2 0.0025); H2 partial executed
+reviewed (central carries flank info; NO N-D-N attribution). H3 frozen for cycle 2.)

## 3. Evidence register
- E-D02 (metadata-level real labels; NO k-mer/sequence-label analysis): age AUC 0.714 [0.679-0.750] (flexible CV 0.767);
  vs CTRL 0.831; vs FDR 0.678; T1D median age 16.8 vs CTRL 28.6 / FDR 33.3 / SDR 32.2. Sex: 50.7% F T1D vs 61.7% neg
  (p=0.0016). HLA markers alone CV AUC 0.685; age+sex+HLA 0.819 (0.905 vs CTRL). Depth (n unique junctions) AUC 0.613,
  rho with age -0.30. 44 rows all-HLA-empty. 9901 only in DRB3/4/5, consistent with "gene absent" (unproven).
  HLA code reading "301"->03:01 unverified. Non-canonical junctions 0.53%. 128 repertoires (14%) with 1-5.5% junctions
  ending "...EQYV"/TRBJ2-7 (allele variant or pipeline artefact; similar across groups). No duplicate donors detected;
  23 HLA-identical pairs / 19 components (40 repertoires) = only usable family proxy. Label-free: central 3-mer PC1
  rho -0.74 with repertoire size -> depth is a key nuisance for k-mer models.
  Artifacts: results/statistics/D02_audit_report.md; representations work/statistics/d02_repr/ (k3_pos11_unique.npy
  (908,11,8000), k4_pos2_unique.npy, k1/k2, V/J/length usage; index_repertoires.tsv; kmer_schema.json).
  DO NOT use work/statistics/d02_repr_timingtest/ (8-file test).
- E-D01 literature: prior for disease-specific bulk 3-mer signal low-to-modest; attribution (not detection) is the
  key question. Key refs: PMID 39472557, 42629952, 42623268, 42502193, 31081801 (Europe PMC, 3 queries, all OK);
  offline Widrich 2020 (k-mer baseline weak on CMV), Vandoren 2026 (confounding).
- E-D03 (REAL-LABEL k-mer analyses; exploratory discovery-set; NOT yet reviewed). Kernel ridge + unpenalised
  covariates, 10x5 CV, in-fold preprocessing. B0 (age spline+sex+log depth+log templates) AUC 0.774;
  K-only central 3-mers 0.757; B0+K 0.813 -> PRIMARY dAUC 0.039 [0.027-0.053], strat-perm p=0.001 (min).
  B0+HLA 0.822; B0+HLA+K 0.827 -> HLA-conditional dAUC 0.0047 [0.0004-0.0092]. H5: K beyond S (length,1-mer,V/J)
  0.009; beyond S2 (+2-mers) 0.0025. H2: central carries flank info (flank beyond central -0.0006).
  Sensitivity: increments positive vs CTRL/FDR/SDR, age<20 (0.080), HLA-identical grouped CV unchanged, depth-thinned 0.030.
  Positive control (negatives only): K-only predicts DRB1*03 0.94, DRB1*04 0.96, DQB1*06:02 0.97 AUC.
  Per-3-mer: conditional on B0 62 BH / 6 FWER (YSY, YLT, LYS, GLT, WTG, GYL); conditional on B0+HLA 0 hits;
  conditional disease profile correlates with HLA profiles (DQB1*06:02 -0.53). Post-hoc (DEV-1, A1-A3): richer
  50-col class II design -> K increment -0.001. Interpretation (Statistics): k-mer/T1D association ~ HLA class II
  imprint on TRB repertoire rather than disease-state structure. Limits: no family IDs, perm p at floor, HLA
  decoding unverified, post-hoc HLA designs, S block HLA mediation untested.

## 4. Review and correction register
- R-D04 (cycle 1, archived: results/coordination/D04_reviewer_report_cycle1.md). No leakage; nulls re-run tuning; FL max-T
  correct. Verdicts: C1 accept w/ qualification; C2 attribution accepted w/ qualification, "rather than disease-state" wording
  REJECTED; C3 accept w/ qualification; C4 accept w/ qualification (large genotype effects only). Recommendation: revise.
  - E1 CONFIRMED minor error: missing sex "EMPTY" coded as male in B0 (d03_common.py l.139). Impact negligible. Status: to be
    fixed in D06 (future runs); cycle-1 numbers NOT re-run (proportionate).
  - Wording corrections (required) — ADOPTED by Coordinator now (see CORRECTED WORDING below).
  - p-values as floors (<=0.001/0.002/0.005); bootstrap CIs ignore training variability + familial dependence — ADOPTED.
  - Cheap checks requested: (3) split-half reproducibility of per-k-mer t-profiles conditional on B0+H and B0+Hrich;
    (4) HLA mediation of S block; (5) HLA-age / HLA-missingness among negatives; (6) widen lambda grid, save verify outputs.
    Status: delegated in D06.
- CORRECTED WORDING for cycle-1 (replaces Statistics' "HLA imprint rather than disease-state"): "Label information in linear,
  repertoire-averaged central 3-mer composition (unique junctions) is largely redundant with HLA class II genotype; the
  pre-specified coarse-HLA-conditional residual (dAUC 0.0047, p<=0.002) is statistically detectable but negligible, and no
  HLA-independent signal >~0.005-0.01 AUC is detectable at this sensitivity. Whether the HLA-linked structure is purely genetic
  background or partly disease-pathway (HLA-restricted) is not identifiable here." Zero conditional per-k-mer hits = threshold
  effect (attenuation ~1/3, profile rho 0.85), not absence. "Central" (junction[4:L-4]) includes V/J-encoded residues: no N-D-N
  attribution. Positive control shows sensitivity to large genotype effects only.
- D05 Biology (results/biology/D05_interpretation_cycle1.md): published analogue PMID 42649420 (celiac: TCR classification
  largely explained by HLA-DQ2.5; controlling for it abolished classification). Recommends "bulk CDR3β 3-mer composition encodes
  T1D genetic-risk haplotypes". EQYV/TRBJ2-7: germline variant coherent but unverified (PMID 34991709 general principle).

## 5. Cumulative delegation and decision record
- DEC-00: Researcher direction = k-mer representations of TCR amino-acid sequences, esp. short contiguous
  motifs (3-mers). Prior investigations (not accessible) covered global repertoire features, exact sharing,
  similarity families -> this run prioritises k-mer representations; complementary comparisons permitted.
- DEC-01: Cycle 1 plan: in parallel, D01 Biology (literature + hypotheses, <=3 Europe PMC queries) and
  D02 Statistics (label-blind data audit, covariate/label structure audit at metadata level, feasibility timing,
  label-free k-mer representation build, proposed design — NO real-label sequence/k-mer outcome analyses yet).

### Delegation log
| ID | Role | Cycle | Objective / deliverable | Status |
|----|------|-------|-------------------------|--------|
| D01 | tcr-ma-biology | 1 | Literature (Europe PMC <=3 queries + offline) & k-mer-relevant T1D TCR hypotheses | COMPLETED -> results/biology/D01_hypotheses_literature.md (H1-H5) |
| D02 | tcr-ma-statistics | 1 | Label-blind data audit, metadata covariate-label audit, label-free k-mer build, draft design | COMPLETED (~24 min) -> results/statistics/D02_audit_report.md; work/statistics/d02_repr/ |
| D03 | tcr-ma-statistics | 1 | Freeze + execute cycle-1 plan (H1/H5/H2-partial/H4) | COMPLETED (~24 min wall) -> results/statistics/D03_frozen_plan.md, D03_key_results_and_deviations.json, D03_main_dauc_table.tsv (Coordinator-verified), D03_perkmer_*.tsv, D03_sensitivity_posctrl_results.json, D03_posthoc_followup_results.json |
| D04 | tcr-ma-reviewer | 1 | Critical review of D03 implementation, nulls, claims, post-hoc A1-A3 | COMPLETED -> results/coordination/D04_reviewer_report_cycle1.md (revise: wording + cheap checks) |
| D05 | tcr-ma-biology | 1 | Interpretation of D03; HLA-CDR3 literature (2 queries); EQYV; cycle-2 proposals | COMPLETED -> results/biology/D05_interpretation_cycle1.md |
| D06 | tcr-ma-statistics | 2 | Cycle-1 corrections/cheap checks + cycle-2 co-primary H3 (sparse 4-mer burden) & H6 (expanded-compartment k-mers), HLA-conditional; frozen plan first | dispatched |

- CYCLE 1 CLOSED (reviewed; corrected wording adopted; cheap checks carried into D06).
- DEC-03 (cycle 2 selection, effort allocation per protocol 5.1): Further refinement of dense linear 3-mer composition has low
  expected gain (HLA-redundant; K beyond S2 = 0.0025). Selected two DISTINCT hypotheses feasible from existing label-free
  arrays (no raw pass): H3 = sparse/low-witness-rate 4-mer motifs (resolution hypothesis; in-fold selected burden scores),
  H6 = k-mer composition of the expanded (multi-template) compartment, motivated by thymic-selection (HLA imprint, naive pool)
  vs antigen-driven expansion (disease-state) distinction; K_exp = template-weighted minus unique 3-mer counts = sum
  (templates-1) x occurrences (singletons contribute 0); templates semantics caveat applies. Both evaluated marginal (B0) and
  HLA-conditional. HLA-imprint characterisation (C2-2) included only via the reviewer's S-mediation check; T1D-within-HLA-strata
  as secondary. EQYV germline test (C2-3) deprioritised (not driving results).

- DEC-02: Cycle 1 = joint H1+H5 (+H2 central-vs-flank, +H4 HLA baseline & label-free HLA positive control),
  following D02 draft design with Coordinator amendments (see D03 prompt). Pre-execution Reviewer consultation
  SKIPPED: draft already addresses leakage (in-fold preprocessing), confounding (covariate baselines, conditional
  tests, stratified permutation), and familial proxy; wall-clock budget (~180 min, ~35 min used) favours reviewing
  actual results. Statistics must write the frozen plan file BEFORE running real-label k-mer analyses.

## 6. Open questions and next action
- Q1: How strongly are age / repertoire depth / HLA associated with label? (D02)
- Q2: Can a k-mer (3-mer) representation be built efficiently at 93.6M rows? (D02)
- Next: dispatch D01 + D02 in parallel.
