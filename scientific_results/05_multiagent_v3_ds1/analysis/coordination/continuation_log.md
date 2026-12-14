# V3 Continuation Log: tcr-ma-coordinator

This is a documented continuation of parent run 20261127T152217Z_ma_scientific_4509, not a new independent benchmark.
The parent stopped on an account usage limit, not because of a demonstrated scientific or computational failure.
The parent log (work/coordination/coordination_log.md) is preserved UNMODIFIED. All continuation entries go in this file.

## Provenance verification (coordinator, read-only tools; done before any delegation)
- results/coordination/continuation_provenance.json was read:
  - completed delegations [1, 2, 3]; interrupted delegations [4, 5].
  - real_label_results_observed=false; parent manifest sha256 d6e67e96...e522; checkpoint_files=26.
- Inherited file count was checked by Glob: 13 files in work/ and 13 in results/ (excluding continuation_provenance.json) = 26. This matches.
- SHA-256 hashes could NOT be recomputed by the coordinator, which has no shell. No parent manifest file is visible in /workspace. Hash verification therefore relies on the launcher statement.
- Real-label artifacts are ABSENT:
  - results/statistics/02_cycle1_primary/ does not exist.
  - work/statistics/01_pipeline/checkpoint_real.npz does not exist.
  - A Glob for "*real*" under /workspace returned nothing.
  - The only checkpoint present is checkpoint_random_timing.npz.
- Conclusion: no real-label outcome is visible to anyone in this run. This does NOT prove that no real-label computation was attempted in the parent: Delegation 4 was launched and interrupted.
- The coordinator has read the frozen design (results/statistics/01_design/design_preregistration.md) and the full frozen script (work/statistics/01_h1_h3_pipeline.py, 1204 lines), plus the Biology report, the audit report and feasibility_timing.json. No re-audit, literature re-search or label-free re-simulation was started.

## Status classification of work
| Item | Status in this run |
|---|---|
| D1 data audit (statistics) | COMPLETED in parent; inherited; not repeated |
| D2 biology hypotheses + Europe PMC | COMPLETED in parent; inherited; not repeated |
| D3 H1/H3 preregistration + pipeline + label-free simulation | COMPLETED in parent; FROZEN; inherited; not repeated |
| D4 statistics real-label execution | INTERRUPTED in parent; no artifacts; to be REPEATED as a new delegation after results-blind review |
| D5 reviewer results-blind design review | INTERRUPTED in parent; no artifacts; to be REPEATED as a new delegation BEFORE real-label execution |

## Budget (cumulative, parent included)
- Ceiling: 25 specialist delegations and 5 cycles.
- Used before continuation: 5 attempted (3 completed, 2 interrupted).
- Remaining: 20.

## Continuation delegation record
| # | Agent | Cycle | Purpose | Status |
|---|-------|-------|---------|--------|
| 6 | reviewer | 1 | Results-blind design/code review of the frozen pipeline (repeat of interrupted D5), done BEFORE any real-label execution | COMPLETED (~10.5 min). Verdict GO; no validity-critical errors. Confirmed reporting errors C1-C5; suspected/judgement S1-S7. Saved: results/coordination/06_reviewer_results_blind_design_review.md |
| 7 | statistics | 1 | Pre-observation operationalisation (R8) + A1 reporting script tested on random labels + pre-run hashes; then EXECUTE frozen pipeline on real labels; then A1 reporting | COMPLETED (~31.6 min agent time; real run 12.8 min). Coordinator verified results.json: status complete, B=1999, B_partner=99, p_raw [0.333, 0.1375, 0.045], p_holm [0.333, 0.275, 0.135]. Report: results/statistics/02_cycle1_primary/cycle1_results_report.md |
| 8 | reviewer | 1 | Critical review of Cycle 1 actual results, A1 script and claims | COMPLETED (~14 min). ACCEPTED WITH CORRECTIONS. Required: W1 (S1 wording), W2 (S2/R7 wording), W3 (sensitivity framing). Optional: O1-O5. No computational errors. Saved: results/coordination/08_reviewer_cycle1_results_review.md |
| 9 | biology | 2 (planning) | Interpretation of Cycle 1 + Cycle 2 hypothesis (pre-planned H2 follow-up or justified alternative); optional focused Europe PMC | COMPLETED (~9.4 min). 2 Europe PMC queries, both OK (E6-E12). Recommends refined H2 primary (convergent central sub-sequence structure among private junctions) + flank/length companion. Declares that refinements were written after seeing Cycle 1 results. Report: results/biology/02_cycle1_interpretation_and_cycle2_hypothesis.md |
| 10 | statistics | 1 corr + 2 | (a) Cycle 1 erratum applying W1-W3 (+O1-O4) in a separate file; (b) Cycle 2 design, label-free simulation, freeze with hashes, real-label execution, report | launched |

## Decision after Delegations 8/9
- **Cycle 1 conclusion.** No Holm-supported evidence for H1 or H3. The conclusion is ACCEPTED subject to the wording corrections W1-W3.
  - The corrections are delegated to Statistics, the report owner, in a separate erratum file. The original report is preserved.
  - The coordinator's interim report already adopts the corrected wording.
  - The erratum will NOT be independently re-reviewed unless time permits; the Reviewer stated that this is not scientifically necessary for wording-only changes.
- **Cycle 2 justification.** It addresses a structural blind spot of Cycle 1: about 88% of unique sequences per repertoire (incidence 1-2) were invisible to H1. The hypothesis is the pre-planned follow-up.
- **Selection influence.** Biology's refinements (private-only universe, flank companion, private-fraction baseline) were written after seeing Cycle 1. This is recorded as a selection influence.
- **Time management** (about 70 min elapsed; 180-min launcher safety limit assumed):
  - Cycle 2 design, simulation, freeze and execution are combined in ONE Statistics delegation, with an internal hash-recorded freeze before any real-label computation.
  - There is NO independent pre-execution Reviewer check in Cycle 2. The Reviewer reviews design, implementation and results together afterwards. This is a declared limitation relative to Cycle 1.
- **Safeguard.** An interim report (results/coordination/final_scientific_report.md) was written before launch.

## Cycle 1 outcome (frozen primary, verified by coordinator against results.json)
- P1 OOF AUC 0.522 (null 0.497 ± 0.059), raw p 0.333.
- P2 TPM 771.7 (null 652.5 ± 105.1), raw p 0.1375.
- P3 T(2-5) 0.0341 (null -0.0009 ± 0.0175), raw p 0.045. Holm 0.135, so "nominal only".
- No Holm rejection, hence "no evidence detected at stated sensitivity". This is not absence of signal.
- Deviations:
  - PYTHONHASHSEED prefix refused by the runtime ("requires approval"), so C4 is unaddressed. The effect was quantified as negligible for the primary statistics.
  - Post hoc material (02b_posthoc_checks.py, Markov bound) is labelled post hoc.
- A1 reporting:
  - Stable-set FDR is 0.89.
  - Candidate holder strong-pair fraction is not elevated against the matched background.
  - S1 class-matched control shows that the frozen partner-minus-random delta (-0.116) is a class-composition effect (partner minus class-matched = -0.0075).
  - S2 diagnostics show a coherent but non-significant pattern: positives are slightly more private.

## Decision after Delegation 7
- Cycle 1 is executed but not yet results-reviewed. Delegation 8 (Reviewer) is launched.
- In parallel, Biology (Delegation 9) plans Cycle 2. Rationale:
  - H1 and H3 are structurally blind to private and motif-level signal: 93% of sequences are private, and the simulation shows no power for incidence <= 5.
  - Biology's pre-registered follow-up plan (report 01, Section 6) designated H2 as the Cycle 2 hypothesis "if H1 is null or weak". This is therefore a pre-planned follow-up and not results-driven selection.
  - Cycle 2 execution will not begin before the Delegation 8 review returns.
- The post hoc S2 publicness pattern was observed on these data and cannot be confirmed on the same 100 repertoires. It is not to be promoted to a confirmatory primary.

## Decision after Delegation 6
- Execute the frozen pipeline unchanged.
- The coordinator wrote Amendment A1 (results/coordination/amendment_A1_pre_observation_interpretation_rules.md) BEFORE any real-label computation. It adds interpretation rules R1-R10 and the reporting fixes C1, C2, C3 and S2 (S1 optional).
- A1 is a pre-observation amendment, NOT part of the original preregistration.

## Ordering decision
Unlike the parent plan, where review ran in parallel with execution, the results-blind review now runs BEFORE real-label execution. Any change it motivates is therefore a pre-observation amendment. Such a change must be implemented as a separately identified amendment (separate file/script), and the frozen originals are left unmodified.
