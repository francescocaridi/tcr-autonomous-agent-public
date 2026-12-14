# V3 DS8 Coordination State Record

Investigation: T1D-associated structure in TCRβ repertoires (AIRR-ML-25 train_dataset_8).
Protocol: /workspace/protocols/multiagent_pilot_v3_ds8.md
Session 1 start: 2026-12-03. Fresh start (work/ and results/ were empty at start; no inherited artifacts).

Budget ceilings: 25 specialist delegation attempts, 5 investigation cycles (cumulative across sessions).

## Coordinator-verified data contract (read-only checks with Read/Grep, session 1)

- metadata.csv header: repertoire_id, filename, label_positive, study_group_description, sex, age,
  A, B, C, DPA1, DPB1, DQA1, DQB1, DRB1, DRB3, DRB4, DRB5.
- Labels: 298 rows `True,T1D`; 610 rows `False,{CTRL|FDR|SDR}` (verified by grep counts). 908 TSV files present.
- Sex: values M/F; 1 repertoire (FDR, line 129) has empty sex. Age: numeric (decimal years), no empty values found.
- HLA: each locus field holds two alleles separated by `;` in compact numeric form (e.g. DQB1 `302` ≈ 03:02,
  DRB1 `401` ≈ 04:01 — interpretation of compact codes is plausible but NOT verified). Codes `9901`
  (frequent in DRB3/4/5; possibly "absent/not carried" — unverified) and `NA` (single-allele missing) occur.
  44 repertoires have all HLA fields empty: 19 T1D, 4 CTRL, 21 FDR/SDR. Missing HLA is not missing at random w.r.t. label
  (19/298 = 6.4% vs 25/610 = 4.1%).
- Repertoire TSV header: junction_aa, v_call, j_call, d_call, templates. TCRβ chain only (ImmunoSEQ-style names e.g.
  `TCRBV09-01`, `TCRBJ02-02`). V calls can be ambiguous (`TCRBV12-03/12-04`) or family-level only (`TCRBV06`);
  d_call can be `unknown`. Some junction_aa values are non-canonical (e.g. `ADTGELFF`, not starting with C).
  templates are integers (≥1 observed); quantitative interpretation unverified.
- Not available: alpha chains/pairing, antigen annotations, batch/run identifiers, family/pedigree identifiers,
  disease duration, autoantibody status, nucleotide sequences, productive-status flags.
- study_group_description encodes the label; must not be used as feature/proxy. FDR = first-degree relatives
  (potential familial dependence with T1D cases, shared HLA haplotypes), SDR = second-degree relatives.

## Delegation log

(Entries recorded before dispatch and updated after return.)

### D01 — tcr-ma-biology — Cycle 1 — dispatched (remaining after dispatch: 24 delegations)
Objective: literature research (Europe PMC ≤3 focused queries + offline papers as useful) and candidate
hypothesis generation, with testable predictions, confounders and evidence criteria, given the verified contract.
Deliverable: /workspace/results/biology/D01_hypotheses_literature.md
Status: COMPLETED (deliverable exists, spot-checked). Europe PMC: 3 queries (1 HTTP 502, 2 success).
Findings: key context refs Rawat 2026 Sci Adv PMID 41686902 (T1D TCRβ signature, 2250 HLA-typed participants incl.
related/unrelated controls — plausibly overlapping cohort design; positive finding here would not be independent),
Mayer-Blackwell 2026 TCR2HLA PMID 41544105 (HLA readable from TCRβ → T1D classifier may be HLA classifier).
Hypotheses: H1 T1D structure beyond risk-HLA (marginal vs HLA-conditional); H2 group gradient (descriptive,
age-adjusted); H3 enriched public clonotypes/clusters; H4 global architecture (QC/covariates).
HLA codes: compact two-field (301=*03:01); 9901 in DRB3/4/5 = locus absent (needs dataset-wide verification);
genotypes unphased. Note: Biology reported a safety-classifier interruption while reading metadata rows; no
participant-level rows reproduced.
Next: Statistics profiling + feasibility + frozen design (no real-label primary analysis yet).

### D02 — tcr-ma-statistics — Cycle 1 — dispatched (remaining after dispatch: 23)
Objective: data/covariate profiling, HLA-code verification, hardware + timing feasibility, and a frozen design
for an autonomously chosen primary investigation. No real-label primary model/test execution in D02.
Deliverables: /workspace/results/statistics/D02_profile_and_design.md (+ scripts/outputs in work/statistics).
Status: COMPLETED (~40 min wall). Deliverable exists; design section read by coordinator.
Findings (covariate diagnostics only; no TCR–label association run): T1D younger (age AUC 0.714), deeper
(log rows AUC 0.613); risk HLA enriched in T1D (DR4-DQ8 markers 49% vs 15–33%); covariate-only CV AUC 0.834
(age+sex+depth+HLA alleles) = benchmark a marginal TCR model must exceed. 9901 = paralogue absent in 743/761.
Pseudo-family groups: 15 multi-member (incl. probable same-donor T1D duplicate, T1D/FDR pair with extreme sharing,
2 FDR with technical-looking sharing). Batch proxy (128 reps, high non-F/W fraction) label-balanced.
Label-blind hashed cache built: work/statistics/cache_d02/ (51.5M unique canonical junctions).
Hardware: 12 CPU, 9.7 GiB RAM → ≤4 workers.
FROZEN DESIGN (D02 §4): public exact-clonotype enrichment burden (H1∩H3); Arm M Fisher / Arm C CMH over 108
age×HLA×depth cells; in-fold selection p<1e-4; depth-calibrated O/E burden; StratifiedGroupKFold 5×5;
M1 marginal AUC (100 unrestricted perms) & C1 within-cell stratified AUC (200 within-cell perms) Holm;
pre-specified decision rules. Real-label analyses performed so far: NONE involving TCR features.
Coordinator decision: execute without blocking pre-review because of wall-clock limit; run a parallel read-only
Reviewer design/code audit (D04) concurrently with execution (D03).

### D03 — tcr-ma-statistics — Cycle 1 — dispatched (remaining after dispatch: 22)
Objective: execute the frozen D02 primary design on real labels; report actual numbers + artifacts.
Deliverable: /workspace/results/statistics/D03_primary_results.md

### D04 — tcr-ma-reviewer — Cycle 1 — dispatched in parallel with D03 (remaining after dispatch: 21)
Objective: independent pre-result audit of frozen design and pipeline code (d02_core.py, D02 profiling) for
leakage, statistical validity and implementation errors. Not reviewing D03 results.
Deliverable: returned text (reviewer has read-only tools); coordinator will save to work/coordination.
