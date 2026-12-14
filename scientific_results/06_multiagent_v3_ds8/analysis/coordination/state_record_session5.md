# V3 DS8 Coordination State Record — Session 5 (continuation)

Investigation: 20261203T170926Z_ma_scientific_2265 (same investigation; NOT a replication)
Current run: 20261204T143405Z_ma_scientific_13901 · Parent: 20261204T104825Z_ma_scientific_13679
Parent 13679 = researcher recovery-only snapshot (no scientific session, 0 new delegations, 0 new cycles); it restored the
D12 Reviewer handback from the session-4 (run 20261204T092352Z_ma_scientific_10442) audit log
(work/coordination/D12_recovery_provenance.json; researcher_scientific_content_added = false).
Provenance: results/coordination/continuation_20261204T143405Z_ma_scientific_13901_provenance.json (1014 inherited files).
Inherited records preserved, not edited: state_record.md (S1), state_record_session2/3/4.md, D06/D07/D12 reviewer texts.

## Reconciliation of recovered checkpoint (coordinator, read-only inspection, session 5)

File-count check: S4 start 980 + S4 additions 32 (state_record_session4.md; S4 provenance JSON; 3 D11 reports;
6 d11 scripts; 19 d11_out files; 2 d13 scripts) = 1012 (= snapshot "original_artifacts_preserved") + 2 snapshot files
(D12_reviewer_cycle2.md, D12_recovery_provenance.json) = 1014 = provenance "inherited_files". Consistent.

| ID | Role | Cycle | Reconciled status | Evidence |
|---|---|---|---|---|
| D01 | biology | 1 | COMPLETED | results/biology/D01_hypotheses_literature.md |
| D02 | statistics | 1 | COMPLETED (profiling + frozen design §4) | results/statistics/D02_profile_and_design.md |
| D03 | statistics | 1 | INTERRUPTED (counted) | d03_*.py only |
| D04 | reviewer | 1 | INTERRUPTED (counted) | none |
| D05 | statistics | 1 | COMPLETED (frozen design executed, real labels) | results/statistics/D05_primary_results.md; d05_out/ |
| D06 | reviewer | 1 | COMPLETED (pre-result audit) | D06_reviewer_preaudit.md |
| D07 | reviewer | 1 | COMPLETED (ACCEPT WEAKENS + wording corrections) | D07_reviewer_postresult.md |
| D08 | biology | 1→2 | COMPLETED (H-A..H-D) | results/biology/D08_interpretation_and_cycle2_hypotheses.md |
| D09 | statistics | 2 | INTERRUPTED, no artifacts (counted) | none |
| D10 | statistics | 2 | PARTIAL (counted) | d10_common.py, d10_partA.py, d10_out/partA_addendum.json |
| D11 | statistics | 2 | COMPLETED (cycle-1 addendum report + H-A prespec + H-A execution) | results/statistics/D11_*.md (3); d11_out/ (19 files) |
| D12 | reviewer | 2 | COMPLETED (recovered by researcher snapshot; ACCEPT WITH CORRECTIONS) | work/coordination/D12_reviewer_cycle2.md |
| D13 | statistics | 3 | INTERRUPTED (counted). NOT completed. | Only d13_peek.py (label-free cache/covariate format inspection) and d13_inspect_d11planted.py (summary of D11 planted pseudo-label runs vs saved D05 permutation null; no real-T1D readout) exist. NO d13 output dir, NO D13_cycle3_frozen_design.md, NO calibration. Whether these scripts were executed is unknown (no outputs persisted). |

Budget (cumulative, conservative): 13 delegation attempts used (D01–D13; 4 interrupted + 1 partial) → 12 remaining.
Cycles: cycle 1 COMPLETE (executed D05, reviewed D07). Cycle 2 COMPLETE as executed (D11) + reviewed (D12: ACCEPT WITH
CORRECTIONS — 4 MATERIAL wording items A–D + minor m-i..m-x; no recomputation required; corrections NOT yet written as an
addendum). Cycle 3 STARTED (D13 dispatched, interrupted) — nothing designed, frozen, calibrated or executed. Cycles 4–5 unused.
Counting cycle 3 as in progress: at most 2 further cycles after cycle 3.

## Analysis-state ledger (session 5 start)
- FROZEN + EXECUTED + REVIEWED: cycle 1 exact public TCRβ clonotype presence burden (D02 §4 → D05 → D07; D11 addendum).
  Verdict WEAKENS, narrowed: no detectable conditional exact-public-clonotype burden at α=1e-4 within 108 coarse
  age×HLA(DR/DQ risk)×depth cells; one-sided 95% upper bound on C1 shift ≈0.043.
- PRE-SPECIFIED + EXECUTED + REVIEWED: cycle 2 H-A assay-sensitivity control (D11 → D12). Pipeline reads HLA carriage
  strongly (A*02:01 sAUC216 0.977 vs null 0.495±0.032); planted T1D-margin curve power 1/12 @ MH-OR 2.4, 8/12 @ 5.1,
  11/12 @ 13.9, 12/12 @ ∞. Accepted conclusion = D12 §8 wording (lower-bound, anchor-conditional; HLA provenance caveat).
- REQUIRED, NOT DONE: written cycle-2 correction addendum (D12 MATERIAL-A..D, minor items) — wording only.
- PROPOSED, NOT DESIGNED/FROZEN: cycle-3 new representation (D08 H-B similarity-defined CDR3β families preferred by Biology;
  H-C architecture; H-D relatedness). D12 §9 lists 9 requirements for a cycle-3 design (freeze + sha256 in runlog,
  feature-space planting calibration, own within-cell null, gate on Clopper–Pearson lower bound, full T1D decision rule).
- Real-label (T1D) TCR readouts performed so far: D05 frozen design (+ pre-specified S1–S6, sequence-level exploratory),
  D10/D11 post hoc correction readouts of saved D05 outputs (disclosed in S4 record). No real-T1D readout of any new
  representation exists. D13's scripts show no real-T1D readout; any unlogged inline activity of D13 is unknown → disclosed.

## Session-5 coordinator decision
Resume cycle 3 (do not repeat D11/D12). Keep delegations compact; deliverables written incrementally.
D14 Statistics: (0) short cycle-2 correction addendum from D12 (no recomputation); (1) cycle-3 representation choice
(autonomous; D08 H-B is Biology's preference), label-free feasibility on the actually available CPUs/RAM, FROZEN design
incl. calibration gate and full T1D decision rule, sha256 logged; (2) execute the label-free (w.r.t. real T1D readout)
planted calibration and evaluate the gate; STOP before any real-T1D readout of the new representation.
Then (if gate met): D15 Statistics T1D readout per frozen rule; D16 Reviewer post-result review of design + calibration +
readout; Biology interpretation if warranted; synthesis. If the gate fails: Reviewer check of the calibration, record the
gate failure as an informative feasibility result, and decide whether another representation is justified.
Reserve ≥3 delegations for correction/re-review. Wall-clock: session started 14:34Z; 180-min safety limit assumed.

## Delegation log (session 5)

### D14 — tcr-ma-statistics — Cycle 3 — dispatched (attempt 14; remaining after dispatch: 11)
Objective: (0) cycle-2 correction addendum (D12 wording; no recompute); (1) cycle-3 hypothesis/representation selection,
label-free feasibility, FROZEN design + gate + full T1D decision rule (sha256 logged in first runlog entry);
(2) planted calibration of the new representation with its own within-cell null; gate evaluation. NO real-T1D readout.
Deliverables (in order): results/statistics/D14_cycle2_correction_addendum.md; results/statistics/D14_cycle3_frozen_design.md
(written before calibration runs); results/statistics/D14_cycle3_calibration_and_gate.md; work/statistics/d14_*.

### D14 outcome — COMPLETED (~61 min wall; coordinator-verified artifacts)
Verified: 3 reports exist; d14_out/runlog.jsonl entry 1 = FREEZE 15:26:33Z (design sha256 e061c06c…, 13 code hashes,
calibration_runs_before_freeze 0, real_T1D_readout false); null run 15:29–15:34Z (200), planted 15:34–15:41Z (288), same hashes.
Part 0: cycle-2 correction addendum written (D12 MATERIAL-A..D, m-i..m-x adopted; D12 §8 wording adopted verbatim).
→ Cycle-2 conclusion is now the corrected D12 §8 wording (corrections applied by Statistics; not separately re-reviewed —
wording-only, taken verbatim from the Reviewer).
Part 1: H-B instantiated as sub-public (incidence <5) Hamming-1 same-length "star" CDR3β families, index = families in ≥12
repertoires (2.41M), same select-then-burden instrument as cycle 1 (CMH α=1e-4, depth-adjusted O/E burden, within-108-cell sAUC),
fixed label-free fold partition; paired exact-clonotype comparator. Pre-freeze disclosure: planting mechanics inspected for one
example (counts only) → D raised 12→16, L5 contrast added.
Part 2: G0 PASS, G1 PASS (4/48 both), G2 FAIL (L2 k=10 ρ=5 D=16: 11/48 = 0.23, CP 0.12–0.37; required lower ≥0.50),
G3 PASS narrowly (exact 1/48; McNemar 11 vs 1 p=0.006). L4 (k=30 ρ=5): family 25/48 vs exact 3/48. ρ=3: null-level power.
Bottleneck: per-family selection (≈13% of planted families selected/fold vs ≈65 null families). GATE FAIL → per frozen §9.6
NO T1D readout of this representation. d14_t1d_readout.py frozen, never executed.
Cycle 3 status: FROZEN + CALIBRATED; GATE FAIL; NO T1D READOUT; NOT YET REVIEWED.
Real-T1D readouts of any similarity-family representation: NONE.

### Coordinator decision after D14 (≈15:47Z; ~105 min of assumed 180-min session remain)
A concrete, label-clean next step exists: the bottleneck is the selection step, and no T1D readout of the family
representation exists, so a redesigned instrument can be calibrated without forking-path contamination. Cycle 4 is justified
on scientific grounds (the H-B question remains untested on T1D), not to chase significance. Parallel dispatch:
- D15 Reviewer: post-result review of D14 (addendum, frozen design, code, calibration, gate, claims; also pre-review the
  d14_t1d_readout.py template). Closes cycle 3.
- D16 Statistics (cycle 4): autonomous redesign addressing the selection bottleneck; new freeze (sha256 incl. check
  scripts) → calibration on the same planting model, paired with the D14 family instrument → literal gate → the
  pre-registered T1D readout ONLY as the frozen rule dictates, by a script asserting the freeze hashes. Because of the
  wall-clock limit, the readout is allowed in the same delegation (mechanically hash-verified freeze), deviating from the
  earlier plan of a separate readout delegation. Type-I error control of a readout comes from its own within-cell null,
  so a concurrently discovered calibration flaw (D15) would affect interpretation of power, not validity of the test.
Then D17 Reviewer post-result of D16; synthesis. Reserve kept for one correction.

### D15 — tcr-ma-reviewer — Cycle 3 post-result review — dispatched (attempt 15; remaining after dispatch: 10)
Deliverable: returned text → work/coordination/D15_reviewer_cycle3.md (coordinator saves).

### D16 — tcr-ma-statistics — Cycle 4 design + calibration + gated T1D readout — dispatched in parallel (attempt 16; remaining: 9)
Deliverables (in order): results/statistics/D16_cycle4_frozen_design.md (before calibration); results/statistics/
D16_cycle4_calibration_and_gate.md; results/statistics/D16_cycle4_T1D_readout.md (only if frozen rule permits); work/statistics/d16_*.
