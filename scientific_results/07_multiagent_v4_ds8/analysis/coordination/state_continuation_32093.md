# V4 DS8 coordination state record - continuation session 4
Investigation: 20261205T005502Z_ma_scientific_20929 (same investigation; not a replication)
Current run: 20261205T203827Z_ma_scientific_32093; parent 20261205T152251Z_ma_scientific_28181
Provenance: results/coordination/continuation_20261205T203827Z_ma_scientific_32093_provenance.json
Inherited records (unchanged): state.md, state_continuation_25442.md, state_continuation_28181.md,
D7_reviewer_cycles1_2.md, D7_recovery_provenance.json, data_contract_brief.md, c1_c2_shared_analysis_brief.md

## R2. Reconciliation (Coordinator, before any delegation in this session)
Inspected: protocol; 3 provenance JSONs; all coordination records; full listings of work/ and results/ (statistics,
biology); c4_results.md; c4_analysis_r1_full.log (grep completion); c1c2_corrections.md; c1c2corr_lrt_boot.log (grep);
c3_plan_FROZEN.md; c3r_build_full.log; c3r_screen.py (full); c3r_screen.log; c3r_screen_meta.json;
c3_diag_labelfree.json; c3r_diag.py (grep: label-free).

Last pre-dispatch record in state_continuation_28181.md = D12. No record of D13/D14 exists, and no Biology/Reviewer
artifact postdates D12, so there is no evidence of further attempts. Conservative count: **12 used, 23 remaining.**
Cycles opened: 4 (c1 = D3/D5; c2 = D4; c3 = D8/D12; c4 = D9/D10). **Remaining new cycles: 1.**

| ID | Role | Reconciled status | Evidence |
|---|---|---|---|
| D10 | Statistics (cycle 4 completion) | COMPLETED (artifact-verified; handback never received) | c4_results.md; c4_analysis_r1_full.log "c4 analysis (full) done in 63.9s"; c4_verify_outputs.log |
| D11 | Statistics (c1/c2 corrections) | COMPLETED (artifact-verified; handback never received) | c1c2_corrections.md; c1c2corr_* logs/outputs |
| D12 | Statistics (cycle 3) | PARTIAL / INTERRUPTED; handback never received | see below |

### D12 (cycle 3, Hamming-1 families, template-level rarefaction) detail
- FROZEN: work/statistics/c3_plan_FROZEN.md (15:42:39Z), before any cycle-3 real-label statistic.
- EXECUTED, label-free: c3r_build.py full (log TOTAL 353 s; 1,729,964 FAM_CONV / 2,332,205 saved families; 1 collided
  kept family reported); c3r_diag.py -> results/statistics/c3_diag_labelfree.json (D1 size diagnostic PASS, implied
  shift 0.0077 < 0.01; H2 CI computed label-free -> c3r_cache/c3r_H2_CI.npy).
- EXECUTED, REAL-LABEL (raw only): c3r_screen.py, log "DONE screen 344s; nan z remaining: 0". Wrote
  c3r_cache/c3r_screen_final.npz (observed z + null accumulators for H1-M, H1-C, PC1, S1; H3 fold-internal family
  selections) and c3r_screen_meta.json.
- NOT EXECUTED / NOT REPORTED: no summary script; no Holm/maxT/decision readouts; H2 LRT; H3 CV classifier evaluation;
  S2 (FAM_LOOSE) summary, S3, S4 characterisation; results/statistics/c3_results.md absent. c3r_verify_build.py has no
  log (run status unknown).
- Real-label cycle-3 statistics HAVE been computed (cached), but no readout has been inspected or recorded by any agent.
  The Coordinator has NOT inspected the cached real-label arrays.
- WARNING for reuse: re-running c3r_screen.py would resume from the checkpoint and overwrite c3r_screen_final.npz and
  append to its log; it must not be re-run.

### Review status
- c1/c2: reviewed (D7); corrections executed by D11, NOT re-reviewed.
- c4: executed (D10), NOT reviewed.
- c3: incomplete; NOT reviewed.
- Biology interpretation of corrections/c3/c4: NOT done (planned D13 Biology was never dispatched).

## Coordinator decision C5 (this session)
- Batch B in parallel (wall-clock efficiency; reviewer is read-only, so no CPU contention):
  - D13 Statistics: complete cycle 3 from the existing cached screen outputs under the frozen plan. Do NOT re-run the
    build or screen. Compute frozen readouts (Holm, maxT, PC1, S1), H2 LRT, H3 CV evaluation from stored selections,
    S2/S4 where feasible. Write c3_results.md. New scripts use the c3s_ prefix.
  - D14 Reviewer: review c4 (D10) and the c1/c2 corrections (D11), i.e. completed, unreviewed work.
- Then D15 Biology (interpret c3/c4/corrections; offline literature only, since Europe PMC had 2 consecutive 502s)
  in parallel with D16 Reviewer (c3).
- Cycle 5 decision follows (protocol 5.1 comparison). Preserve budget for review and synthesis.

## Delegation log (cumulative numbering)
- D13 (Statistics) | cycle 3 completion | remaining before dispatch: 23 | Objective: frozen-plan readouts for c3 from
  cached screen outputs (no re-run of build/screen), H2/H3/S1/S2/S4, c3_results.md. STATUS: dispatched.
- D14 (Reviewer) | review of c4 + c1/c2 corrections | remaining before dispatch: 22 | Objective: critical review of
  D10 and D11 implementation, statistics and claims; deliverable in handback (saved by Coordinator to
  work/coordination/D14_reviewer_c4_corrections.md). STATUS: dispatched.
- D13 RESULT: COMPLETED. Coordinator verified results/statistics/c3_results.md (331 lines) plus c3_h1_readouts.json,
  c3_h2_s3.json, c3_h3_cv.json, c3_h3_oof.tsv, c3_fwer_families.tsv, c3_top_families_EXPLORATORY.tsv,
  c3_s4_families_EXPLORATORY.json; logs c3s_h1/h2/h3/s4 all end "DONE". Inherited c3r_* untouched (per handback).
  Frozen readouts (cycle 3, real-label, unreviewed):
  - H1-M marginal up-excess: SUPPORTED (Holm 0.008; 569 vs null 328.5), but covariate-explained (H1-C does not reproduce it).
  - H1-C: WEAKENED (Holm 0.377; conditional null wide, sd 88 vs 32). 0 T1D FWER families (top CSAS.LNEKLFF adj p 0.052).
  - PC1 DQB1*06:02 PASS (13 FWER V-restricted families); PC2 met.
  - H2: INCONCLUSIVE (cond. 0.015 [-0.173, 0.203]; marginal -0.223 disappears).
  - H3: WEAKENED (dAUC +0.0017 [-0.0010, +0.0044]); leakage control 0.496.
  - POST HOC: marginal burden +4.3% in T1D explained by age alone (p 0.20).
  Not run: c3r_verify_build.py (RAM); S4 exact re-scan partly covers it.
  Deviations documented (S2 used replicates 1-200; H2 fit details; seed SEED+3900; S4 set size).
- D14 RESULT: COMPLETED. Saved verbatim: work/coordination/D14_reviewer_c4_corrections.md. Verdict: minor revision,
  wording only; no critical error; c4 code implements frozen plan; INTRINSIC correctly derived; addendum genuinely
  pre-full; H12 recalibration correct ("not supported", borderline). Required wording corrections: M2 reconcile
  "intrinsic" (use "within-cell germline-matched excess, statistically coupled to a V-usage/age/HLA axis"); M1 drop
  "non-germline core"; M3 R1-thin bias is incidence-dependent (roughly size-neutral at candidate incidence). Plus
  cosmetics (exact-linear wording; adjustment-set trajectory next to headline; dependence direction unknown; bootstrap
  script post-run header edit disclosure). Advisory: another aromatic look = low gain.
  STATUS of corrections: ACCEPTED by Coordinator, NOT YET WRITTEN by a specialist (to be bundled into a later
  Statistics delegation as a new errata file; no computation needed).

## Coordinator decision C6
- Cycle 3 is complete (frozen readouts produced) but unreviewed -> D16 Reviewer.
- D15 Biology in parallel: interpretation of c3 + c4 + corrections (using D14 wording), offline literature only
  (Europe PMC halted after 2 consecutive 502s in D6, protocol rule), and a ranked, 5.1-justified comparison of
  scientifically distinct cycle-5 candidates. Candidates already raised (not imposed): design-based age handling for
  sequence/family association; HLA-risk-haplotype-stratified screen; further aromatic look (reviewer: low gain).
- After D15/D16: Coordinator selects cycle 5 (last permitted cycle), then Statistics frozen plan + execution
  (bundling D14 wording errata), then Reviewer, then synthesis.
- D15 (Biology) | interpretation c3/c4/corrections + cycle-5 candidates | remaining before dispatch: 21 | Deliverable:
  results/biology/c3_interpretation.md (+ work/biology/c3_literature_log.md). STATUS: dispatched.
- D16 (Reviewer) | review of cycle 3 (D12 code + D13 readouts) | remaining before dispatch: 20 | Deliverable: handback,
  saved to work/coordination/D16_reviewer_c3.md. STATUS: dispatched.
- D15 RESULT: PARTIAL (20-turn limit; no handback). Deliverable results/biology/c3_interpretation.md PRESENT and
  complete (sections 1-5; inspected by Coordinator). work/biology/c3_literature_log.md NOT written -> its [OFF]
  citations (Vandoren 2026 sections/pages, [OFF-sec] secondary refs) are not logged; treat as traceable to the offline
  paper but unverified by log. Written before D16, so it repeats c3 phrasing D16 judged overstated ("explained by age
  alone", "MHC-restricted convergent recognition"). Ranked cycle-5 candidates: C5-1 age-by-design family association
  (primary), C5-2 risk-HLA (DQ8/DQ2.5) restricted families + within-carrier contrast (secondary), C5-3 label-free-d
  axis characterisation among negatives (cheap add-on), C5-4 templates strata (not recommended).
- D16 RESULT: COMPLETED. Saved: work/coordination/D16_reviewer_c3.md. Verdict: accept with moderate wording revisions;
  no critical error; all frozen c3 categories correct. Overstated: M1 "covariate-explained" -> "not detectable
  conditionally; not separable from age and diversity"; M2 "explained by age alone" -> ~70% attenuation, and rows-only
  conditioning reverses sign (burden ~ inverse clonality); M3 PC1 validates marginal sensitivity to strong HLA effects
  only. Suspected S1: Bernoulli conditional bootstrap with near-0 p_hat creates common shocks -> wide H1-C null
  (reporting check suggested). S2: CSAS.LNEKLFF splits TRBV20 family-level vs TRBV20-01 calls -> possible batch
  marker. Cosmetic: D1 CI-implied shift upper 0.0102 > 0.01 (point estimate passes).
  STATUS of D16 corrections: ACCEPTED, NOT YET WRITTEN by a specialist.

## Coordinator decision C7: cycle 5 selection (protocol 5.1 comparison) - LAST permitted cycle
State: no TCR-derived feature carries T1D information robust to covariates and unselected. Age is the dominant
organising axis; the c3 conditional test relied on a near-separated y|Z logistic model whose Bernoulli bootstrap null
is ~2.75x wider than permutation (D16 S1), so the c3 conditional null is weakly informative.
Options compared:
- (A) C5-1 design-based age handling for family-level association (within fine age strata in the overlap region,
  stratum-preserving permutation). Distinct INFERENTIAL design (design-based vs model-based) aimed at the dominant
  documented limitation; reuses label-free c3 cache (low cost, ~minutes per 500 permutations); informative both ways.
  Must address within-stratum diversity/burden (D16 8a) so a positive is family-specific. -> PRIMARY.
- (B) C5-2 risk-HLA anchored restricted families / within-carrier contrast. Biologically distinct (HLA as anchor);
  low power, subgroup forking paths, relatedness concentrated in carrier negatives. -> pre-specified SECONDARY in the
  same frozen plan (Statistics decides whether feasible and how to avoid reuse bias).
- (C) C5-3 axis characterisation of label-free d (HLA/age -> d among negatives; FDR intermediate?). Different
  estimand, not a T1D re-test; minutes. -> bundled descriptive side analysis, pre-specified before computing.
- (D) Further aromatic T1D re-test via usage axis: rejected (D14 low gain, >= 6th look).
- (E) New k-mer/motif representation: distinct representation, but would face the same age/diversity confounding
  and conditional-null issue that (A) addresses; with one cycle left, (A) has higher expected information gain.
- (F) templates strata (C5-4): rejected (abundance assumption, new 93.6M-row pass, age-dependent strata).
Execution (parallel; 2 cores):
- D17 Statistics: cycle 5 frozen plan + execution of (A) primary and (B) secondary; risks from D16 section 8 and D15
  communicated; methods not prescribed.
- D18 Statistics: (i) errata file implementing accepted D14 + D16 wording corrections as NEW file (no inherited edits);
  (ii) D16 optional cheap reporting checks S1 (replicate tabulation) and S2 (CSAS.LNEKLFF V-resolution/batch);
  (iii) C5-3 descriptive side analysis, pre-specified in writing before computing. Light CPU.
- Then D19 Reviewer (cycle 5 + errata), optional D20 Biology final interpretation, synthesis.
- D17 (Statistics) | cycle 5 (opens cycle 5 of 5) | remaining before dispatch: 19 | Objective: frozen plan
  (work/statistics/c5_plan_FROZEN.md) BEFORE any real-label c5 statistic, then execution of design-based age-handled
  family association (primary) and risk-HLA secondary; deliverable results/statistics/c5_results.md. STATUS: dispatched.
- D18 (Statistics) | cycle 5 side analysis + errata | remaining before dispatch: 18 | Objective: errata for accepted
  D14/D16 wording corrections (results/statistics/c1c4_errata_D14_D16.md), D16 S1/S2 reporting checks, and the C5-3
  pre-specified descriptive axis characterisation (results/statistics/c5_axis_results.md). STATUS: dispatched.
