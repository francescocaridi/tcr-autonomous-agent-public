# Shared scientific state — CONTINUATION run 20261212T022500Z_ma_scientific_11687

Investigation: 20261210T200828Z_ma_scientific_1451 (same investigation; NOT a replication).
Parent run: 20261211T211459Z_ma_scientific_7456. Current run: 20261212T022500Z_ma_scientific_11687.
State file (Coordinator-owned; specialists READ-ONLY): /workspace/work/coordination/state_continuation_20261212T022500Z_ma_scientific_11687.md
Inherited states (preserved unchanged; read for detail): work/coordination/state.md (s0 data contract, cycle 1, corrected cycle-1
wording in s4); state_continuation_..._5306.md (cycle 2); ..._1337.md (cycle 3); ..._4985.md (reviews D20-D23; CORRECTED WORDING OF
RECORD for H6/H3/H7/H8/H9/A1-A4 in its s4); ..._7456.md (cycle 4 = D24-A1, D27, D28; cycle 5 = D29; evidence s3; DEC-12/13).
Protocol: /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md

## R. Continuation reconciliation (Coordinator, start of run 11687)
- Provenance: results/coordination/continuation_20261212T022500Z_ma_scientific_11687_provenance.json (7456 -> 11687; 308 inherited files).
- Last inherited entries (7456 state s5): D30, D31, D32 (tcr-ma-reviewer) DISPATCHED as one parallel batch (DEC-13). No later record.
- Artifact check (Glob of work/ and results/): inherited-file delta 231 -> 308 = 77 files, fully accounted for by: 7456 state (1),
  7456 provenance (1), D27-D29 handback archive (1), D27/D28/D29 result files (20), d27/d28/d29 work files (35), d28_rawpass_chunks (19).
  NO D30/D31/D32 reviewer report exists anywhere. Reviewers are read-only -> reports survive only via Coordinator archiving -> none.
  => D30, D31, D32: INTERRUPTED / NOT COMPLETED. All three CHARGED. Cycles 4 and 5 remain UNREVIEWED.
- Planned D33 (Biology, in 7456 DEC-13) was to follow the reviews; no record of dispatch, no results/biology/D33 file, and the
  pending parallel batch blocks further dispatch -> NOT dispatched (same reasoning as prior reconciliations; no reserve charged).
- Wall clock: this run assumes a fresh 180-min safety limit from its start (~02:25Z).
- Europe PMC stop rule remains ACTIVE (D26: two consecutive HTTP 502) -> offline literature only.

## 0. Verified data contract (unchanged; full text state.md s0; summary 7456 state s0)
- 908 TRB repertoires (TSV: junction_aa, v_call, j_call, d_call, templates) + metadata.csv (repertoire_id, filename, label_positive,
  study_group_description, sex, age, A, B, C, DPA1, DPB1, DQA1, DQB1, DRB1, DRB3, DRB4, DRB5). 298 T1D / 610 neg (CTRL 131, FDR 433, SDR 46).
- study_group_description reveals label: NEVER a feature or T1D proxy (H12 uses it only as an among-negatives outcome, T1D rows excluded).
- templates NOT established as abundance. No alpha chain, antigen labels, batch/family IDs, ancestry. HLA decoding unverified
  (44 all-HLA-empty rows). Confounders: age (AUC 0.714), sex, depth (0.613), HLA (0.685). Family proxy: 23 HLA-identical pairs only.
- Inherited code/artifacts are read-only; any new work -> new files with the new delegation prefix.

## 1. Investigation status
- Cycles: 1-3 EXECUTED + REVIEWED. Cycle 4 (D24-A1, D27, D28) EXECUTED, UNREVIEWED. Cycle 5 (D29, H12) EXECUTED, UNREVIEWED.
  Cycle ceiling (5) reached -> NO new hypotheses or new real-label analyses this run.
- Delegation attempts charged at run start: 32/35 (D01-D06, D07-U, D08-D32). Remaining: 3. Next ID: D33.
- Completed: D01-D05, D08, D09, D11, D13, D14, D20-D23, D26, D27, D28, D29. Partial: D24 (A1, A3 only; remainder completed by D27).
  Failed: D12. Interrupted: D06, D10, D15-D19, D25 (executed later as D28), D30-D32. Unverified reserve: D07-U.
- Real-label (T1D) analyses performed (artifact-verified): D02, D03, D08, D09, D13, D14, D24-A1, D27 (H7b, A2/A4 reuse saved nulls).
  Label-free w.r.t. T1D: D24-A3, D14-H9 anatomy, D28 (H10), D29 (H12: study_group outcome among negatives; post-hoc DEV-2 reads saved
  cycle-1 T1D OOF scores, no new T1D fit).

## 2. Hypothesis register (no change in status this run unless noted)
| ID | Short | Status | Real-label run? |
|----|-------|--------|-----------------|
| H1/H2/H4/H5 | Global central 3-mer composition; localisation; HLA mediation; redundancy | executed+REVIEWED (cycle 1) | yes |
| H6 | Multi-template compartment 3-mers beyond HLA | REVIEWED (D08/D23); E18 correction executed D24-A1, UNREVIEWED | yes |
| H3 | Sparse central 4-mer burden | executed+REVIEWED (D09/D22) | yes |
| H7 | Rare T1D-enriched 4-mers | executed+REVIEWED (D13/D21) | yes |
| H8 | HLA-restricted disease 3-mer structure | REVIEWED (D14/D20); A4 shrinkage check executed D27, UNREVIEWED | yes |
| H9 | HLA-imprint anatomy + imprint-score share | executed+REVIEWED (D14/D20) | imprint part yes |
| H7b | Rare-4-mer tail excess attributable to HLA class II background? | FROZEN D24 plan B + D27 addendum; EXECUTED D27; UNREVIEWED | yes |
| H10 | HLA class II association with deep-central 3-mers persists within fixed TRBV genes (label-free) | FROZEN D25 + D28 addendum; EXECUTED D28; UNREVIEWED | no |
| H11 | Antigen-informed similarity to literature islet-antigen CDR3b | CLOSED: infeasible (D26) | no |
| H12 | CTRL vs relatives (FDR) k-mer separation among negatives, HLA-attenuated like T1D contrast | FROZEN D29 plan; EXECUTED D29; UNREVIEWED | no T1D fitting |

## 3. Evidence register
- Cycles 1-3: REVIEWED; wording of record = state.md s4 (cycle 1) and 4985 state s4 (cycles 2-3).
- Cycles 4-5: see 7456 state s3 and results/coordination/D27_D28_D29_statistics_handback_archive.md (UNREVIEWED; specialist +
  Coordinator spot-verified numbers only). Headline unreviewed claims: E18 "singletons give similar marginal gain"; A2 "no evidence
  of anti-conservative pboot"; A4 indeterminate; H7b D1 INCONCLUSIVE; H10 SUPPORTED under I12 (stricter reading PARTIALLY); H12 G2.

## 4. Review and correction register
- Open: M-b pboot calibration (D23) -> executed D27-A2, unreviewed. M-a E18 -> executed D24-A1, unreviewed. D20 shrinkage -> D27-A4,
  unreviewed. D21 HLA tail test -> H7b D27, unreviewed. H10/H12 never reviewed.

## 5. Delegation and decision record (this run)
- DEC-14 (reconciliation + allocation of the final 3 attempts; protocol 5.1/6/8). Cycle ceiling reached; four executed analyses
  (D24-A1, D27, D28, D29) are unreviewed and carry the cycle-4/5 conclusions. Options compared:
  (a) three focused reviews (one per analysis family) -> full reviewer coverage, no correction slot;
  (b) two reviews + one correction/Biology slot -> leaves one executed analysis family unreviewed;
  (c) Biology interpretation of cycles 4-5 -> displaces a review; Coordinator can integrate D26 (which supplied the H12 rationale and
      the genetic-background framing) and D01/D05/D11 references, explicitly labelled as Coordinator synthesis.
  Decision: (a) as the DEFAULT, dispatched SEQUENTIALLY (not as one parallel batch) because three prior parallel batches were lost to
  session interruption; each report is archived verbatim immediately. Order by interpretive weight: D33 = D29 (H12, cycle 5;
  study_group-as-outcome legitimacy), D34 = D28 (H10, "SUPPORTED" claim), D35 = D24-A1 + D27. Pre-specified adaptive rule for D35:
  replace the third review by a targeted Statistics correction ONLY IF D33/D34 report a CONFIRMED computational/leakage error that
  invalidates a headline category (H12 G2 or H10 SUPPORTED) AND the correction is cheap; such a correction would be reported as
  NOT independently re-reviewed. Wording-level corrections are adopted by the Coordinator without further delegation.
  No Biology delegation remains; cycles 4-5 biological interpretation = Coordinator synthesis (labelled as such).

| ID | Role | Cycle | Objective / deliverable | Status |
|----|------|-------|-------------------------|--------|
| D33 | tcr-ma-reviewer | 5 | Focused review of D29 (H12): implementation, null/exchangeability, study_group-as-outcome legitimacy, imprint leakage, G2 rule application, post-hoc DEV-2, wording | COMPLETED (22 tool uses, ~9 min). Archived verbatim: results/coordination/D33_reviewer_report_D29.md. Verdict: accept with qualification + revise wording; NO confirmed computational/leakage error; no recomputation required -> DEC-14 trigger NOT met. |

- R-D33 (H12) adopted by Coordinator (wording only; no recomputation): (C1) P1 CI includes 0 (boot frac<=0 = 0.026); (C2) A_H and imprint
  -share ratio CIs unstable -> point estimates only; (C3) "not dependence-sensitive" -> "dependence untested for the p-value; point
  estimate unchanged under weak grouping proxies (R3 13 rows; post-hoc R3b 186 rows/35 groups)"; family clustering may make p=0.003
  optimistic; G2 label kept, interpretation "consistent with an HLA-linked genetic-background component", NOT "corroborates"; does not
  show T1D k-mer signal is exclusively genetic; D23 multi-template asymmetry NOT reproduced (Kexp -0.0016 p 0.91); DEV-2/DEV-3 post-hoc,
  non-discriminating, DEV-2 possibly inflated by probands in T1D training rows. Coordinator verified R3b and category strings in
  D29_key_results_and_deviations.json. CORRECTED WORDING OF RECORD for H12 = D33 report s7 paragraph.
  H12 status: executed + REVIEWED (cycle 5).

| D34 | tcr-ma-reviewer | 4 | Focused review of D28 (H10): D25 plan vs D28 addendum (I3, I12 operationalisation), W/P/E construction + in-fold reference, pboot logic, lambda lower-bound flags, GX attenuation, comparators (A*02:01), family/ancestry, SUPPORTED vs PARTIALLY wording | COMPLETED (24 tool uses, ~10 min). Archived verbatim: results/coordination/D34_reviewer_report_D28.md. Verdict: accept with qualification + revise wording; NO confirmed computational/leakage error; no recomputation required -> DEC-14 trigger NOT met. |

- R-D34 (H10) adopted by Coordinator (wording only): category DUAL = "SUPPORTED under pre-specified I12; PARTIALLY SUPPORTED under the
  literal D25 text (DR3 beyond-GX CI includes 0)"; knife-edge (grouped CV flips DR3; WdsVL changes which targets CI>0); I12 = mild
  relaxation (pre-specified, flagged); I3 (9 vs 3 per-V length bins) = documented deviation in the CONSERVATIVE direction; dAUC2 pboot
  p at floor but margin only 1.06-1.42x null max (Coordinator verified DR3: 0.00308 vs 0.00232 in D28_H10_results.json l.889/908) vs
  dAUC1 3-5x (DR3 0.0339 vs 0.0064); claim limited to "not reducible to V-gene usage", but LARGELY captured by richer germline usage
  (GX alone 0.964-0.970; W beyond GX +0.003..0.008); class I control FAILED (A*02:01 +0.061) -> no class II specificity, no HLA-
  restriction/thymic-selection/antigen claim; grouped CV ~vacuous for family structure; 3 targets are correlated genotypes; lambda
  lower-bound = power caveat only; engine check exact to <=3.1e-06; per-V readout = broadly distributed, exploratory.
  CORRECTED WORDING OF RECORD for H10 = D34 report s8 paragraph. H10 status: executed + REVIEWED (cycle 4).

| D35 | tcr-ma-reviewer | 4 | Focused review of D24-A1 (E18) + D27 (A2 pboot calibration, A4 shrinkage, H7b). FINAL delegation attempt. | COMPLETED (23 tool uses, ~8 min). Archived verbatim: results/coordination/D35_reviewer_report_D24A1_D27.md. No critical error, no redo; all four valid; wording revisions. |

- R-D35 adopted by Coordinator (wording only): E18 accept w/ qualification ("similar" != equivalence; E1-E18 CI +/-0.009; ratio 1.08
  [0.60, 2.23]; H6 not supported; no depth attribution; D23 +0.003 (R5 refit) and +0.010 (evaluation subgroup) are different
  estimands). A2 accept w/ qualification (limited check; condition (ii) uninformative at small p; generators modestly stronger than
  real; HLA mis-coding/family dependence undetectable; no earlier p-value or wording of record changes). A4 "indeterminate" accepted;
  handback miscount CORRECTED: M3-M1 exactly 0 in 6/10 repeats (Coordinator verified D27_A2_A4_results.json l.337-412: r0,r4,r6,r7,r8,
  r9); D20 wording narrowed to "negligible, CV-partition-dependent difference consistent with tuning instability; no evidence of
  HLA-restricted 3-mer structure". H7b: "Inconclusive" must read "DR3/DR4-group attribution neither supported nor excluded" (contrast
  had little sensitivity: PC-H m0, a purely DR3/DR4-mediated synthetic outcome, reproduced the observed pattern, p_attr 0.80); PC-H
  "rarely" and HVVW "not HLA-specific" withdrawn; D2 persistence hypothesis-generating, depth-confounding possible; pre-specification of
  H7b not fully verifiable (possible unsaved D24 runs) -> exploratory. Minor: BLAS 2 threads (plan 1), no effect; pseudo-HLA breaks the
  HLA-content link only within (base x label) keys (conservative for attribution).
  CORRECTED WORDING OF RECORD for E18 / A2 / A4 / H7b = D35 report s7.

- DEC-15 (end of delegation budget; protocol 8/8.1/9). Attempts 35/35 used (0 remaining). Cycles 1-5 all EXECUTED + REVIEWED.
  No reviewer requested recomputation; all three reviews: "accept with qualification / revise wording", no confirmed computational or
  leakage error. Optional refinements proposed by reviewers (D33: paired bootstrap of marginal-conditional H12; D34: 2nd pboot seed for
  dAUC2, literal 3-bin GX; D35: exact D1 attribution sensitivity, singleton-key fraction, extra E18 seeds) are recorded as UNRESOLVED
  OPTIONAL checks; none would change a category. No extension requested. Next: Coordinator final synthesis
  -> results/coordination/final_scientific_report_11687.md (biological interpretation of cycles 4-5 is Coordinator synthesis, using
  D01/D05/D11/D26 references; no further Biology delegation available).

## 6. Open questions and next action
- FINAL STATUS (end of run 11687): cycles 1-5 EXECUTED + REVIEWED; attempts 35/35; no computation pending. Hypothesis register
  update: E18 (H6), A4 (H8), H7b, H10, H12 now REVIEWED (D35, D35, D35, D34, D33); wording of record = D33 s7, D34 s8, D35 s7.
- Final report written: results/coordination/final_scientific_report_11687.md (Coordinator synthesis).
- Investigation CLOSED within budget. Any further work (reviewer-proposed optional checks; new cohort) requires explicit researcher
  authorization.
- Open: HLA decoding unverified; no family/batch/ancestry IDs; templates semantics; ancestry vs HLA vs family germline not separable;
  disease-pathway vs genotype not identifiable.
