# V4 DS8 coordination state record - continuation session
Investigation: 20261205T005502Z_ma_scientific_20929 (same investigation)
Current run: 20261205T090541Z_ma_scientific_25442 (continuation; not a replication)
Inherited record (unchanged): work/coordination/state.md
Provenance: results/coordination/continuation_20261205T090541Z_ma_scientific_25442_provenance.json

## R0. Reconciliation of recovered checkpoint (Coordinator, before any delegation)
Inspected: protocol; state.md; data_contract_brief.md; c1_c2_shared_analysis_brief.md;
results/statistics/* listing; c2_results.md; c1x_plan_FROZEN.md; c1x_cv_full.log;
c1x_assoc.log; c1x_posthoc.log + c1x_posthoc.py; c2_*.log completion lines;
results/biology/c1_hypotheses.md.

Cumulative delegation attempts recorded before interruption: 4 (D1-D4).
No artifact or record indicates any further dispatched attempt (all artifacts are
c1/c1x/c2-prefixed, attributable to D2/D3/D4; reviewer has no write tools; state.md
records attempts before dispatch). Conservative count used: 4 used, 31 remaining.
Cycles opened: 2 (cycle 1 = D3; cycle 2 = D4). Remaining cycles: 3.
Real-label analyses HAVE been performed (D3 and D4).

| ID | Role | Status (reconciled) | Evidence |
|---|---|---|---|
| D1 | Biology | completed (recorded) | results/biology/c1_hypotheses.md |
| D2 | Statistics | completed (recorded) | results/statistics/c1_data_audit.md + logs |
| D3 | Statistics, cycle 1 | PARTIAL / INTERRUPTED. Handback never received. | see below |
| D4 | Statistics, cycle 2 | artifacts COMPLETE; handback never recorded by Coordinator | c2_results.md; all c2 logs end DONE/exit 0 |

D3 detail:
- FROZEN plan: work/statistics/c1x_plan_FROZEN.md (frozen 01:32:12Z).
- EXECUTED and complete: label-free feature pass (c1x_features_full.npz, log); c1x_cv.py
  ("CV done in 1024.7s"; c1x_cv.json, c1x_cv_auc.tsv, c1x_cv_delta.tsv); c1x_assoc.py
  ("association done"; c1x_assoc.tsv, c1x_assoc_summary.json, c1x_block_lrt.tsv).
- POST HOC c1x_posthoc.py: INTERRUPTED. The log shows sections 1-3 complete (fold identity 908/908
  with c2; subset-CV bootstrap fix; LRT separation diagnostic), and section 4 differential-penalty
  CV complete at the primary seed, with 5 of 9 repeats. Section 5 (aromatic decomposition +
  HLA->aromatic within label) was NOT executed. c1x_posthoc.json and
  c1x_aromatic_decomposition_POSTHOC.tsv were NOT written, so post hoc numbers exist in the log only.
- c1x_results.md (the planned report) does NOT exist.
- Frozen-rule readouts in the log (unreviewed): H1 length INCONCLUSIVE (the marginal +0.195 SD goes
  away after age/depth adjustment); H1 composition exploratory SUPPORT (aa_F, aa_W, aa_Y,
  aromatic_frac_central q<0.05 at M2, with the same sign vs CTRL and vs FDR); H2 marginal only;
  H3 discrimination dAUC(COV+T_H12 - COV) = -0.008 [-0.030, +0.012] -> WEAKENED by the frozen rule;
  H12 block LRT beyond COV p_bonf = 0.0077 (association).

D4 readouts (unreviewed):
- Predictive increment over covariates is null.
- The marginal excess of T1D-enriched public sequences (Holm p = 0.012) looks like a repertoire-size
  artefact.
- The frozen conditional tests (P1, P2) are not supported. The post hoc residual excess is
  hypothesis-generating only.
- The one FWER sequence is NEG-enriched and DQB1*06:02-linked.

Neither cycle has been reviewed. No corrections have been made.

## Coordinator decision C2 (continuation)
- Do not rerun completed D3 computations. D5 (Statistics) will:
  (i) write c1x_results.md from the existing logs and outputs, classifying the post hoc work as
  partial;
  (ii) execute ONLY the unexecuted post hoc section 5 (aromatic decomposition) in a NEW script.
  The remaining 4 diffpen repeats have low expected information gain (5/9 repeats are already
  logged), so they are optional and left to Statistics' judgement on cost.
- In parallel, D6 (Biology): interpret the cycle 1-2 readouts and run a focused, motivated Europe PMC
  search (<=3 queries) on the emerging question (CDR3 composition/aromatic-hydrophobic residues,
  T1D/self-reactivity, technical explanations). It will also propose distinct cycle-3 candidates.
- Then D7 (Reviewer): a combined critical review of cycles 1 and 2, covering implementation,
  statistics and claims.
- The cycle-3 choice is deferred until after review (protocol 5.1 comparison).

## Delegation log (continuation; cumulative numbering)
- D5 (Statistics) | cycle 1 completion | remaining before dispatch: 31 | Objective: write
  results/statistics/c1x_results.md from existing logs/outputs; execute ONLY the unexecuted post hoc
  section 5 (aromatic decomposition, HLA->aromatic within label) via a new script; no rerun of
  completed sections. Deliverables: c1x_results.md, c1x_posthoc2_* outputs. STATUS: dispatched.
- D6 (Biology) | cycle 1-2 interpretation | remaining before dispatch: 30 | Objective: biological
  interpretation of D3/D4 readouts, a motivated Europe PMC search (<=3 queries), alternative
  explanations, and distinct cycle-3 hypothesis candidates. Deliverable:
  results/biology/c2_interpretation.md. STATUS: dispatched (parallel with D5).
- D5 RESULT: COMPLETED. Verified by the Coordinator: results/statistics/c1x_results.md exists (225 lines);
  new scripts c1x_posthoc2_aromatic.py and c1x_posthoc2_checks.py ran, with logs ending "done";
  outputs c1x_posthoc2_aromatic.json, c1x_aromatic_decomposition_POSTHOC.tsv, c1x_posthoc2_checks.json.
  Inherited files were untouched. The 4 remaining diffpen repeats were NOT run (6/10 seeds; recorded
  as incomplete).
  Key post hoc (exploratory) findings:
  - central aromatic M2 +0.215 -> M3 (+COVX extras) +0.167 -> M3 + V-gene + J + LEN usage +0.018
    [-0.039, +0.075] (89% reduction);
  - within NEG, usage explains R^2 = 0.90 of aromatic variance;
  - the flank (germline positions) is null;
  - template-weighted composition is attenuated;
  - the effect survives batch exclusion, flexible age/depth adjustment, and CTRL/FDR subsets;
    there is no familial gradient;
  - HLA predicts aromatic composition within each label;
  - COV+AROM dAUC +0.0027 [-0.007, +0.013].
  D5 also flagged inherited issues: the subset-bootstrap NaN CIs (fixed in the log only); the
  single-C joint-penalty design biases frozen dAUCs downward (H3 WEAKENED nonetheless robust); COVX
  LRTs did not converge (approximate); never re-run c1x_posthoc.py (it would overwrite the only log).
- D6 RESULT: PARTIAL. The agent hit its 20-turn limit during a final log correction. Deliverables
  are present and were inspected by the Coordinator: results/biology/c2_interpretation.md and
  work/biology/c2_literature_log.md.
  - Europe PMC: 1 successful query, then 2 consecutive HTTP 502 -> service stopped per protocol.
  - Offline papers were used. Stadinski 2016 is only [IK] (unverified).
  - Explanations ranked: E1 V/J usage + window artefact > E2 junctional (D/N) contribution > E7 technical
    > E6 HLA > E5 age > E4 subset > E3 self-reactivity > E8 disease state (untestable).
  - Notes: central hydrophobicity is null, so this is an aromatic signal, not a hydrophobicity
    signal; G is not significant at M2; the DQ6.2 clonotype serves as a positive control for
    screen sensitivity.
  - Cycle-3 candidates: C3-A germline-anchored composition; C3-B within-repertoire strata;
    C3-C HLA-anchored expectation; C3-D similarity/convergent families.
  - Biology wrote without seeing D5. D5's usage decomposition directly tests E1 and points towards it.

## Coordinator decision C3 (allocation, protocol 5.1)
State: the cycle-1 frozen finding (central aromatic composition, conditional association q=0.007) is
post hoc shown to be largely usage-mediated. Exact public-sequence incidence (cycle 2) is
conditionally null. No repertoire-level TCR feature adds CV discrimination over covariates.
Options compared:
- (a) Similarity-neighbourhood / convergent-family representation (C3-D; also c2 recommendation 3).
  This is a DISTINCT family: the only untested route to sequence-family-level discovery, and it
  directly addresses the "only exact matching was tried" limitation. Cost: moderate-costly.
  Expected information gain: highest among the untested options (positive or informative negative).
  -> CYCLE 3.
- (b) Within V-gene x J x length cell composition (C3-A). This is the SAME family as cycle 1, but a
  single cheap raw pass (~7 min) decisively tests whether the one surviving conditional association
  is CDR3-intrinsic or usage-mediated. -> CYCLE 4 (targeted refinement), justified by its low cost and
  decisiveness for the main finding.
- (c) C3-B within-repertoire expanded-vs-singleton: depends on templates as an abundance proxy
  (contract caution); a public/private contrast partly overlaps (a). Deferred.
- (d) C3-C HLA-anchored expectation: largely a reframing of the existing M2/HLA-within-label
  analyses; low new information. Deferred.
Execution: D7 Reviewer (cycles 1-2), D8 Statistics (cycle 3) and D9 Statistics (cycle 4) run in
parallel. Each Statistics run freezes its plan before any real-label statistic. Two cores; RAM is
shared, so caps are given. D10 Reviewer will review cycles 3-4 plus any corrections.
- D7 (Reviewer) | review of cycles 1-2 | remaining before dispatch: 29 | Objective: critical review of
  D3/D5 (c1x) and D4 (c2) implementation, statistics and claims, plus validity risks of the
  cycle-3/4 directions. Deliverable: review in the handback (read-only agent). STATUS: dispatched.
- D8 (Statistics) | cycle 3 | remaining before dispatch: 28 | Objective: similarity-neighbourhood /
  convergent-family association; frozen plan, label-free construction and feasibility, then
  execution within caps. Deliverables: work/statistics/c3_plan_FROZEN.md, results/statistics/c3_*.
  STATUS: dispatched.
- D9 (Statistics) | cycle 4 | remaining before dispatch: 27 | Objective: germline-context (V-gene x J x
  length cell) composition; frozen plan, then execution. Deliverables:
  work/statistics/c4_plan_FROZEN.md, results/statistics/c4_*. STATUS: dispatched.
