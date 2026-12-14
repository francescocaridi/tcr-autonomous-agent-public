# V3 DS8 Coordination State Record — Session 4 (continuation)

Investigation: 20261203T170926Z_ma_scientific_2265 (same investigation; NOT a replication)
Current run: 20261204T092352Z_ma_scientific_10442 · Parent: 20261203T232756Z_ma_scientific_1126
Provenance: /workspace/results/coordination/continuation_20261204T092352Z_ma_scientific_10442_provenance.json
(980 inherited files). Inherited records preserved, not edited: state_record.md (S1), state_record_session2.md (S2),
state_record_session3.md (S3), D06_reviewer_preaudit.md, D07_reviewer_postresult.md.

## Reconciliation of recovered checkpoint (coordinator, read-only inspection, session 4)

File-count check: S3 start 975 + S3 additions 5 (S3 provenance JSON; state_record_session3.md; work/statistics/d10_common.py;
work/statistics/d10_partA.py; work/statistics/d10_out/partA_addendum.json) = 980. Consistent with provenance.
No results/statistics/D10_* report exists. No d10_check.py, no Part-B pre-specification, no Part-B/C outputs.

| ID | Role | Cycle | Reconciled status | Evidence |
|---|---|---|---|---|
| D01 | biology | 1 | COMPLETED | results/biology/D01_hypotheses_literature.md |
| D02 | statistics | 1 | COMPLETED (profiling + frozen design §4) | results/statistics/D02_profile_and_design.md |
| D03 | statistics | 1 | INTERRUPTED (counted) | d03_*.py only |
| D04 | reviewer | 1 | INTERRUPTED (counted) | none |
| D05 | statistics | 1 | COMPLETED (frozen design executed, real labels) | results/statistics/D05_primary_results.md; d05_out/ |
| D06 | reviewer | 1 | COMPLETED (pre-result audit) | work/coordination/D06_reviewer_preaudit.md |
| D07 | reviewer | 1 | COMPLETED (post-result: ACCEPT WEAKENS + wording corrections) | work/coordination/D07_reviewer_postresult.md |
| D08 | biology | 1→2 | COMPLETED (interpretation; H-A..H-D) | results/biology/D08_interpretation_and_cycle2_hypotheses.md |
| D09 | statistics | 2 | INTERRUPTED, no artifacts (counted) | none |
| D10 | statistics | 2 | PARTIAL / INTERRUPTED (counted) | Part A COMPUTED: d10_partA.py → d10_out/partA_addendum.json (post hoc, from saved d05_out; runtime 3.7 s) but NO report written and NOT reviewed. Part B: shared machinery d10_common.py only (one_cv_target, carriage(), within-cell/dilution permutations) — NOT pre-specified on file, NOT checked (d10_check.py referenced but absent), NOT executed. Part C: nothing. |

Budget (cumulative, conservative): 10 delegation attempts used (D01–D10; 3 interrupted + 1 partial) → 15 remaining.
Cycles: cycle 1 COMPLETE (executed + reviewed). Cycle 2 IN PROGRESS (H-A sensitivity control planned, machinery partly
written, not executed). Cycles 3–5 unused.

## Analysis-state ledger (session 4 start)
- FROZEN + EXECUTED + REVIEWED: cycle-1 exact public TCRβ clonotype burden (D02 §4 → D05 → D07). Verdict WEAKENS (narrowed).
- EXECUTED (post hoc, unadjusted), NOT REPORTED, NOT REVIEWED: D07 correction readouts in partA_addendum.json. Coordinator
  read them. Notable: (i) MATERIAL-2 power: C1 50%/80% power at shift ≈0.055/0.085 (α .05), one-sided 95% upper bound on
  conditional shift ≈0.043; (ii) M|0.001|oe marginal AUC 0.602 vs covariate-preserving within-cell null (mean 0.549, sd 0.025)
  p=0.015, within-cell sAUC 0.525 (p 0.26; 5/5 repeats above within-null median) — post hoc, unadjusted, one of 8 keys;
  (iii) within-null marginal AUC mean 0.53–0.59 for M keys = covariate-linked labels are only weakly readable by this
  pipeline (quasi-positive-control information); (iv) 108-cell prevalence LOO AUC 0.765.
  DISCLOSURE: these real-label post hoc readouts have now been seen by D10-Statistics and the Coordinator; any further
  design must be frozen with this disclosed.
- PLANNED, NOT FROZEN, NOT EXECUTED: H-A HLA-carriage assay-sensitivity control (T1D label not a target).
- PROPOSED, NOT DESIGNED: H-B similarity families (Biology rank 2), H-C architecture (rank 3), H-D relatedness (rank 4).

## Session-4 coordinator decision
Lessons from S2/S3 interruptions: keep each delegation smaller and write deliverables incrementally.
D11 Statistics (cycle 2): (A) write cycle-1 addendum REPORT from existing partA_addendum.json (no recomputation unless
an integrity check fails); (B) write H-A pre-specification to file BEFORE execution, then execute with a bounded compute
budget, reusing (not editing) d10_common.py. Cycle-3 design (C) is deferred to a separate delegation so it can be informed
by the H-A sensitivity result. Then: Reviewer of A+B; Statistics cycle-3 design; review/execution/interpretation as budget
allows. Keep ≥3 delegations in reserve for correction/re-review.

## Delegation log (session 4)

### D11 — tcr-ma-statistics — Cycle 2 (+ cycle-1 addendum report) — dispatched (remaining after dispatch: 14)
Replaces partial D10 (A report + B). Objective: (A) cycle-1 post hoc addendum REPORT from existing
d10_out/partA_addendum.json (no recomputation; integrity check only); (B) H-A HLA-carriage assay-sensitivity control:
written pre-specification file first, then bounded execution reusing d10_common.py without editing it; T1D label not a
target. No cycle-3 design in this delegation.
Deliverables (in order): results/statistics/D11_cycle1_addendum.md; results/statistics/D11_HA_prespecification.md
(written BEFORE any HLA-target readout); results/statistics/D11_HA_sensitivity_results.md; scripts/outputs work/statistics/d11_*.

### D11 outcome — COMPLETED (coordinator-verified artifacts; ~51 min wall)
Artifacts verified to exist: 3 reports in results/statistics/D11_*; d11_out/ (check.json, runlog.jsonl with 7 launches all
after prespec time 10:43 [first HLA-target run 10:46:19], null_TA 100, null_TB/TC 40, planted_A0201 54, HA_summary.json with
class INFORMATIVE, omega80 8, omega50 4). Environment note: this session exposes nproc = 2 (D02 saw 12) → 2 workers.
Part A (post hoc addendum, D07 corrections): integrity re-derived exactly; α=1e-3 marginal AUC 0.602 exceeds within-cell
(covariate-preserving) null p 0.015 (1 of 8 keys; ×8 → 0.12), sAUC 0.525 p 0.26 ("attenuated, residual n.s."); C1 power 50%
at 0.055–0.07, 80% at 0.085–0.10; one-sided 95% upper bound on C1 shift 0.043; Arm C no excess selection; Tarone → none.
Part B (H-A, cycle 2): A*02:01 carriage within-216-cell (108 cells × T1D) sAUC 0.977 vs null 0.495±0.032 (p floor 0.0099),
S4 +0.486, 49 clonotypes selected in 25/25 fits; DQA1*01:01 0.948, DPB1*04:01 0.759 (Holm 0.049 at B=40 floor).
Planted T1D-margin-matched curve in exact C1 design: MH-OR≈2.4 → power 1/12; ≈5 → 8/12; ≈14 → 11/12; ∞ → 12/12; calibration
ω=1 passes. Pre-specified classification: cycle-1 negative INFORMATIVE but only about strong, HLA-like-architecture signals.
Open issues flagged by Statistics: HLA provenance (typing vs TCR-inferred) unverified → possible circularity; 216-cell
conditioning; single class-I anchor; B=40 floors; post hoc "T1D C1 below all ω≥8 replicates" readout.
Cycle 2 status: EXECUTED; NOT yet reviewed.

### Coordinator decision after D11
Scientific state: the instrument reads strong HLA-like exact-clonotype signals; it is blind to enrichment of OR≈2–2.5 size,
which is the size of T1D–risk-HLA associations here. The leading unresolved explanation for the T1D null remains
representation (distributed/near-identical families, low witness rate) — D08 H-B; H-C is cheaper but age-entangled and
partly pre-inspected. A justified cycle 3 exists: a new representation whose sensitivity is calibrated with the same planted
procedure BEFORE any T1D readout (a gate: only a representation with materially better sensitivity at ω≈2–4 is worth the
T1D readout).
Parallel dispatch (no compute contention: Reviewer is read-only):
- D12 Reviewer: post-result review of D11 (A addendum, H-A prespec/code/results/claims) → closes cycle 2.
- D13 Statistics: cycle-3 hypothesis selection (from D08 ranking or justified alternative), label-free feasibility on 2 CPUs,
  FROZEN design incl. planted calibration of the new representation; executing the planted calibration (T1D margins only, no
  T1D readout) is permitted; NO real-T1D-label readout of the new representation.

### D12 — tcr-ma-reviewer — Cycle 2 post-result review — dispatched (remaining after dispatch: 13)
Objective: critical review of D11 Part A addendum + H-A prespecification, code (d11_*.py), outputs and claims.
Deliverable: returned text → work/coordination/D12_reviewer_cycle2.md (coordinator saves).

### D13 — tcr-ma-statistics — Cycle 3 design + planted calibration — dispatched in parallel (remaining after dispatch: 12)
Objective: choose and justify cycle-3 hypothesis/representation; label-free feasibility (2 CPUs); written FROZEN design;
execute planted sensitivity calibration of the new representation (no real-T1D readout); gate recommendation.
Deliverables: results/statistics/D13_cycle3_frozen_design.md (written before calibration runs);
results/statistics/D13_cycle3_calibration.md; work/statistics/d13_*.
