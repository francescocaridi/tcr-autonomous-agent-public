# V4 DS8 coordination state record - continuation session 6
Investigation: 20261205T005502Z_ma_scientific_20929 (same investigation; not a replication)
Current run: 20261206T100241Z_ma_scientific_39105; parent 20261206T014503Z_ma_scientific_35916
Provenance: results/coordination/continuation_20261206T100241Z_ma_scientific_39105_provenance.json
Inherited records (unchanged): state.md, state_continuation_25442/28181/32093/35916.md, D7_reviewer_cycles1_2.md,
D7_recovery_provenance.json, D14_reviewer_c4_corrections.md, D16_reviewer_c3.md, D21_reviewer_c5.md,
D22_reviewer_c5ax_errata.md, data_contract_brief.md, c1_c2_shared_analysis_brief.md

## R4. Reconciliation (Coordinator, before any delegation in this session)
Inspected: protocol (full); all 5 provenance JSONs (current in full); all coordination state records (full);
D7, D21, D22 reviewer transcriptions (full); data_contract_brief.md; full listings of results/ (all roles),
work/biology, work/statistics (c1c4*, c5*, *.md).

- Last pre-dispatch records in state_continuation_35916.md: D21, D22 (Reviewer, "dispatched"; no RESULT line).
- Both handbacks WERE received: verbatim transcriptions D21_reviewer_c5.md and D22_reviewer_c5ax_errata.md exist
  (Coordinator-written; reviewer is read-only). Status reconciled: D21 COMPLETED, D22 COMPLETED.
- No pre-dispatch record of D23 or later; no Biology artifact after c3_interpretation.md; no Statistics artifact
  after the D19/D20 outputs (all c5*, c5r*, c5ax*, c1c4err2* are attributable to D17-D20); no final report.
  -> No evidence of a further attempt. **Attempts used: 22. Remaining: 13.** (Even if one unrecorded attempt were
  assumed, 12 would remain; planned use this session is far below either bound.)
- Cycles opened: 5 of 5 (c1 D3/D5; c2 D4; c3 D8/D12/D13; c4 D9/D10; c5 D17/D19/D20). **No new cycle may be opened.**
- Real-label analyses: performed in all 5 cycles. All frozen readouts executed.

### D21 result (review of cycle 5; C5-1 primary, C5-2 secondary)
- Verdict: accept with moderate WORDING revisions; no critical error; no computation required.
- Frozen categories verified as applied: C5-1 "SUPPORTED" (weak, not robust: design- and single-rarefaction-draw-
  dependent; plug-in FDR 0.87; 0 FWER families), PC1 PASS, C5-2 NOT DETECTED (approx. 95% interval -20% to +9% of
  mean load; step-A pooled selection biases toward a positive result, so the null is not an artefact of pooling).
- Required wording (moderate): single-draw conditioning; do not offer CSAS.LNEKLFF / CAISESG.GSTEAFF as candidates;
  remove non-diagnostic S2 median-z support; S4 not HLA-specific evidence; remove "generation-driven ... rather than
  HLA-restricted" and "pipeline-version marker"; "age stratification removes most (~85%, imprecise) of the marginal
  excess count (age and age-linked factors)"; within-label relatedness could produce an excess of this size;
  "no ... signal detected" (not "absent").
- Optional, not required: second rarefaction draw (judged NOT proportionate); frac_v_family_only cell-balance row.
- Corrections status: ACCEPTED by Coordinator; NOT YET WRITTEN.

### D22 result (review of D18 errata, D20 S1/S2 addendum, C5-3 axis)
- Verdict: accept all three with wording revisions; no critical error; no computation required.
- Required wording (moderate): T1D-FDR/T1D-CTRL contrasts are re-looks at the T1D effect; "fully accounted by HLA"
  -> "statistically removed (compatible with ~half to all)"; HLA "upstream of both; M1 and M2 answer different
  questions" (not "confounder"); drop "thymic"/"CDR3 composition"; add ancestry and class-I LD alternatives;
  V-usage-coupled axis vocabulary + further attenuation (0.18 -> 0.12 at M3 -> ~0.02 with usage); replace
  "HLA-imprinted" (Biology c1/c2/c3 files) with "associated with HLA class II carriage among T1D-negative donors".
- Minor: D18 C4-m8 BH16 range (0.24-0.73, not 0.41-0.73); S1 12%-vs-80% framing; S2.4 p-values; "similar magnitude";
  "non-diseased" -> "T1D-negative (71% FDR; preclinical status unknown)"; A2 plain-reading caveat; failed-run note.
- Optional: rank check of within-group A2 designs (pinv); C1 on common age support (further look at d).
- Corrections status: ACCEPTED by Coordinator; NOT YET WRITTEN.

### Cumulative review status
- c1/c2: reviewed (D7); corrections (D11) reviewed (D14); D18 errata reviewed (D22).
- c3: reviewed (D16); D18 errata + D20 S1/S2 addendum reviewed (D22).
- c4: reviewed (D14); D18 errata reviewed (D22).
- c5 (C5-1/C5-2): reviewed (D21). C5-3 axis: reviewed (D22).
- Outstanding: written implementation of D21+D22 wording corrections; Biology final interpretation (last Biology
  file c3_interpretation.md predates D16/D21/D22 and contains phrasing judged overstated); final synthesis.

## Coordinator decision C10 (this session)
Scientific state: cycles 1-5 complete and reviewed. No TCR-derived feature carries T1D information that is robust to
covariates and design choices; the only frozen T1D-positive readout after design-based age handling (C5-1) is weak,
non-robust and has no identified family. Strong, reproducible HLA class II-linked structure exists (DQ6.2 and DQ8
V-restricted public families; HLA-associated within-cell aromatic axis among T1D-negative donors).
- No new cycle (5/5 used; extension needs researcher authorisation).
- Second rarefaction draw for C5-1: DECLINED. It is valid, but D21 judged it disproportionate: a 7th unplanned look
  with no frozen combination rule, and either outcome leaves "weak, non-robust; needs independent data" unchanged.
  Computationally ~20-30 min, so cost is not the reason; the reason is the information gain relative to multiplicity.
  The single-draw conditioning will be stated explicitly in the report.
- Optional C1 on common age support (D22): DECLINED (7th look at d; low gain).
- Batch D in parallel (both light; no CPU contention):
  - D23 Statistics: errata file for D21+D22 accepted corrections (new file; no inherited edits); optional
    outcome-free rank check of the A2 within-group design matrices.
  - D24 Biology: final cumulative interpretation using reviewed wording; offline literature only (Europe PMC halted
    for this investigation after 2 consecutive 502s in D6); supersedes overstated earlier Biology statements.
- Then D25 Reviewer: faithfulness of D23 and proportionality/traceability of D24. Targeted correction only if
  material. Then Coordinator final report (results/coordination/). Planned total: 25 of 35.

## Delegation log (cumulative numbering)
- D23 (Statistics) | cycle 5 corrections (no new cycle) | remaining before dispatch: 13 | Objective: implement D21+D22
  accepted wording corrections in results/statistics/c5_errata_D21_D22.md (new); optional outcome-free rank check of
  c5ax A2 within-group designs (new script prefix c5err_). STATUS: dispatched.
- D24 (Biology) | final interpretation (cycles 1-5) | remaining before dispatch: 12 | Objective: reviewer-consistent
  cumulative biological interpretation, alternatives, superseded statements, next steps; deliverable
  results/biology/final_interpretation.md. STATUS: dispatched (parallel with D23).
- D23 RESULT: COMPLETED (handback received; Coordinator verified results/statistics/c5_errata_D21_D22.md header,
  sections 6-9, and work/statistics/c5err_a2_rank.log ending "DONE 23.3s"). 54 wording corrections across 5 target
  files; no frozen readout changed; no inherited file modified; no new real-label statistic. Section 6 qualifies six
  reviewer statements on factual grounds (e.g. CTRL 17.5 y is the 5th percentile, 8 CTRL < 18 y; R^2 0.76 is
  V+J+length, V alone 0.567; batch share "near" the top). Task 2 (outcome-free): within-NEG full-sample design full
  rank -> A_NEG 0.142 identified (HLA aliasing in 88/2000 bootstrap resamples); within-T1D rank-deficient by 2
  (duplicate HLAundet_DQB1_0602 = HLAundet_DQ2.5_DQ8; sexNA all-zero) -> A_T1D/R_T1D not identified, not to be cited;
  compact R_c 1.33 [1.10, 1.77] identified. Unreviewed.
- D24 RESULT: COMPLETED (handback received; Coordinator read sections 1, 2, 4-7 of
  results/biology/final_interpretation.md, ~425 lines). Reviewer-consistent vocabulary; 16 superseded statements;
  11 ranked alternatives (relatedness ranked first competitor for the C5-1 residual); 10 next investigations, all
  requiring independent/new data. Europe PMC not queried; one offline paper re-read (Vandoren 2026 s3.4/3.4.1).
  Coordinator-noted minor items for review: repeats "76% predicted by V usage" and "CTRL has no donors under ~17.5 y"
  (both qualified by D23 s6); cites Vandoren s3.4.4/3.3 though only s3.4/3.4.1 re-read this session. Unreviewed.
- D25 (Reviewer) | final review of D23 errata (incl. Task 2) + D24 final interpretation | remaining before
  dispatch: 11 | Deliverable: handback, saved to work/coordination/D25_reviewer_final.md. STATUS: dispatched.
- D25 RESULT: COMPLETED (handback saved verbatim: work/coordination/D25_reviewer_final.md). Verdicts: D23 errata
  ACCEPT; D23 Task 2 ACCEPT (A_T1D non-identification formally right, practically small: convex-split bound A_T1D
  0.133-0.138, R_T1D 1.18-1.22, arithmetic on stored values); D24 ACCEPT WITH MINOR REVISIONS (D24-1..12: wording,
  e.g. "76%" -> V+J+length R^2 0.76 (V alone 0.57); CTRL childhood support sparse not absent; drop "whole"
  attenuation; C5-2 "not detected" not "similar loads"; "near the top"; literature conflation "242-repertoire";
  identification-ladder clause; raise chance/multiplicity for C5-1 residual; add infection history competitor; add
  confirmatory independent T1D cohort as next step). No Material items. Reviewer: Coordinator may proceed directly to
  synthesis, applying Minor items in the final report with D25 item citations.

## Coordinator decision C11
- Accept D25. No further delegation: no material correction; minor items applied by the Coordinator in the final
  report (citing D25 items) rather than by editing specialist files. The Biology file final_interpretation.md is
  therefore superseded on the D25-listed points by the final report (recorded, not edited).
- Final delegation count: 25 of 35 attempts used (10 unused). Cycles: 5 of 5 (all executed and reviewed).
- Stopping rationale: no new cycle permitted; remaining optional analyses (second rarefaction draw, further looks at d)
  judged to have low information gain relative to accumulated multiplicity; every remaining discriminating question
  requires independent or new data types.
- Next: write results/coordination/final_report.md.

## Session close
- results/coordination/final_report.md WRITTEN (Coordinator synthesis). It applies the D25 minor items (D24-1..12)
  in its section 7; these Coordinator-applied wording corrections are NOT independently re-reviewed.
- Final tally: 25/35 delegation attempts (Biology 4, Statistics 15, Reviewer 6); 5/5 cycles executed and reviewed.
  Investigation complete; any further work requires researcher authorisation and independent data.
