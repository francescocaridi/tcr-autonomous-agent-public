# V3 DS8 Coordination State Record — Session 2 (continuation)

Investigation: 20261203T170926Z_ma_scientific_2265 (same investigation; NOT a replication)
Current run: 20261203T222045Z_ma_scientific_4968 · Parent: 20261203T170926Z_ma_scientific_2265
Provenance: /workspace/results/coordination/continuation_20261203T222045Z_ma_scientific_4968_provenance.json
(950 inherited files). Inherited session-1 record: /workspace/work/coordination/state_record.md (preserved, not edited).

## Reconciliation of recovered checkpoint (coordinator, read-only inspection)

Inherited file count check: work/ = 948 files (state_record.md, 13 scripts, d02_out/*, cache_d02/*),
results/ = D01 + D02 reports (+ provenance JSON written by the continuation harness) → 950. Consistent.

| ID | Role | Cycle | Recorded status (S1) | Reconciled status | Evidence |
|---|---|---|---|---|---|
| D01 | biology | 1 | completed | COMPLETED | results/biology/D01_hypotheses_literature.md |
| D02 | statistics | 1 | completed | COMPLETED (profiling + FROZEN design §4) | results/statistics/D02_profile_and_design.md; work/statistics/d02_*.py, d02_out/, cache_d02/ |
| D03 | statistics | 1 | dispatched, no handback | INTERRUPTED / INCOMPLETE | scripts d03_common.py, d03_real.py, d03_null.py exist; NO d03_out/ files; NO results/statistics/D03_primary_results.md |
| D04 | reviewer | 1 | dispatched, no handback | INTERRUPTED / NOT RECOVERED | no saved review text in work/coordination |

Budget (cumulative, conservative): 4 delegation attempts used (D01–D04, incl. 2 interrupted) → 21 remaining.
Cycles: cycle 1 in progress (no executed primary result, no review). 4 cycles remain after cycle 1.

Analysis state:
- PLANNED + FROZEN: D02 §4 primary design (public exact-clonotype burden; Arm M Fisher / Arm C CMH over 108 cells;
  M1 unrestricted perm B=100; C1 within-cell perm B=200; Holm; fixed decision criteria; S1–S6; exploratory BH).
- IMPLEMENTED (unverified): d03_*.py scripts implementing the frozen design. Not reviewed.
- EXECUTED: only D02 profiling/covariate diagnostics/synthetic-label feasibility.
- Real-label TCR analyses: NO verified real-label TCR–label results exist. Whether d03 scripts were started on
  real labels before the interruption is UNKNOWN (no outputs persisted; no results were reported or inspected by
  any agent per the record). Executing the frozen design now remains pre-specified (design frozen in D02 before any
  TCR–label result); no design changes are to be driven by results.
- REVIEWED: nothing yet.

Coordinator decision (session 2): resume cycle 1 by (a) a Statistics delegation to verify and execute the frozen
design, writing NEW output files (inherited d03 scripts must not be edited; copies/wrappers with new names allowed),
and (b) in parallel, a replacement Reviewer pre-result implementation audit (D04 was lost). Post-result review will
follow. The Bash tool's per-call timeout requires the permutation nulls to run in resumable chunks (d03_null.py
already supports JSONL checkpoint/resume with a time limit).

## Delegation log (session 2)

### D05 — tcr-ma-statistics — Cycle 1 — dispatched (remaining after dispatch: 20)
Objective: verify inherited d03 implementation against frozen D02 §4; execute primary real-label analysis + nulls
in resumable foreground chunks; report actual numbers, decision-rule evaluation, artifacts and execution status.
Deliverable: /workspace/results/statistics/D05_primary_results.md (+ work/statistics/d05_* and output dir).

### D06 — tcr-ma-reviewer — Cycle 1 — dispatched in parallel with D05 (remaining after dispatch: 19)
Objective: replacement for lost D04 — independent pre-result audit of frozen design and implementation
(d02_core.py, d03_common.py, d03_real.py, d03_null.py) for leakage, statistical validity and code errors.
Deliverable: returned text; coordinator saves to work/coordination/D06_reviewer_preaudit.md.

### D05 outcome — COMPLETED (coordinator-verified artifacts)
Report /workspace/results/statistics/D05_primary_results.md; outputs work/statistics/d05_out/ (verified: null_within 200,
null_unres 100, null_s1 100 records; primary_summary.json M1 obs 0.5238 Holm p 0.495; C1 obs 0.4895 Holm p 0.647).
Inherited d03 code copied to d05_* (not edited); p-values/Holm/decision logic newly written in d05_summarize.py; S1 run.
REAL-LABEL TCR ANALYSIS NOW EXECUTED (frozen design). Pre-specified verdict: WEAKENS (no conditional exact public-clonotype
burden effect; C2 OR/SD 0.98, perm p 0.84; T1D–FDR 0.497; S1/S3/S4/S5 null). Marginal M1 also not significant.
Secondary (unadjusted): α=1e-3 marginal AUC 0.602 (p=0.0099 floor) vanishes under conditioning (C1-analog p 0.42);
raw-score M1 0.56 (p 0.04, depth-prone). Sequence level: 0 clonotypes q<0.05 either arm; selection unstable.
Power: only conditional effects ≳0.06–0.07 sAUC reliably detectable.

### D06 outcome — COMPLETED (returned text saved: work/coordination/D06_reviewer_preaudit.md)
No blocking errors; no leakage found; formulas correct. MATERIAL: I-1 residual within-cell confounding (finer HLA/age/sex),
I-2 architecture-vs-specific-clonotype alternative (relevant mainly if positive), I-3 CMH sparse-cell anti-conservatism
(sequence-level q for Arm C), I-4 report raw AUC beside effect, I-5 S1 (now run in D05). D05's new summarize/S1 code
NOT reviewed by D06 (did not exist at audit time). D06 did not see results.

### Coordinator decision after D05/D06
Cycle 1 has executed results but no post-result review. Next: D07 Reviewer post-result review of D05 code+results
(focus on new d05 code, decision logic, I-1..I-8 relevance to a NEGATIVE result, interpretation claims), and in parallel
D08 Biology interpretation of the negative result + literature-informed candidate hypotheses for cycle 2 (autonomous).

### D07 — tcr-ma-reviewer — Cycle 1 — dispatched (remaining after dispatch: 18)
Objective: post-result critical review of D05 (new d05 code incl. d05_summarize.py/d05_s1.py/d05_null.py, results,
decision-rule evaluation, interpretation claims). Deliverable: returned text → work/coordination/D07_reviewer_postresult.md.

### D08 — tcr-ma-biology — Cycle 1 (interpretation) → cycle 2 proposal — dispatched in parallel (remaining: 17)
Objective: biological interpretation of the D05 negative result; optional ≤3 focused Europe PMC queries motivated by the
result; ranked candidate hypotheses for cycle 2 with predictions/confounders/evidence criteria.
Deliverable: /workspace/results/biology/D08_interpretation_and_cycle2_hypotheses.md

### D07 outcome — COMPLETED (saved: work/coordination/D07_reviewer_postresult.md)
ACCEPT WEAKENS as correctly obtained; no blocking error; label/index misalignment refuted (code + data); outputs intact.
Required post-hoc corrections (no re-run): MATERIAL-1 α=1e-3 "vanishes" overstated (report sAUC of M|0.001|oe = 0.525/0.501/
0.570/0.533/0.539 with perm p; within-null marginal reference); MATERIAL-2 power statement optimistic (≈50% power at 0.06–0.07);
MATERIAL-3 narrow verdict scope; MATERIAL-4 summarise within-null marginal AUCs as free quasi-positive control; minor m-1..m-5.

### D08 outcome — COMPLETED (results/biology/D08_interpretation_and_cycle2_hypotheses.md; 3 Europe PMC queries, no 502)
Interpretation: negative is scoped to exact-match presence burden; leading unresolved explanations: representation mismatch,
low frequency/privacy, power; comparator dilution partly disfavoured (T1D–CTRL also null, low power). Key gap: no evidence
the pipeline can detect ANY signal. Ranked cycle-2: H-A HLA-carriage sensitivity control; H-B similarity-defined CDR3β
families (needs label-free size/incidence-matched control); H-C architecture/clone size (age-entangled, partly pre-inspected);
H-D relatedness/HLA sharing diagnostic. New refs: PMID 39472557, 41411061, 33345776, 42769928.

### Coordinator decision — end of cycle 1 / start of cycle 2
Cycle 1 conclusion: WEAKENS (reviewed, accepted) — but to be adopted only with D07 wording corrections, applied as a NEW
addendum (D05 report preserved). Cycle 1 = COMPLETE pending addendum (D09 part A).
Cycle 2 motivation: cycle-1 negative is not interpretable without a sensitivity calibration (Biology, Reviewer, Statistics
concur) and the best-supported unresolved explanation is representation (exact vs similarity families).
Plan: D09 Statistics = (A) cycle-1 post-hoc corrections addendum; (B) pre-specified + executed H-A HLA-carriage sensitivity
control (T1D label not used for selection/evaluation); (C) feasibility + FROZEN design for a substantive cycle-2/3 hypothesis
(H-B preferred by Biology; Statistics decides feasibility/alternative), no T1D real-label execution of it in D09.
Then D10 Reviewer (A + B results + C design pre-execution review), D11 execution, D12 review, synthesis.

### D09 — tcr-ma-statistics — Cycle 2 (+ cycle-1 addendum) — dispatched (remaining after dispatch: 16)
Deliverables: /workspace/results/statistics/D09_cycle1_addendum.md; /workspace/results/statistics/D09_cycle2_sensitivity_and_design.md
