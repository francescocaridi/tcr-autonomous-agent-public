# Shared scientific state — CONTINUATION run 20261211T011500Z_ma_scientific_5306

Investigation: 20261210T200828Z_ma_scientific_1451 (same investigation; NOT a replication).
Parent run: 20261211T003425Z_ma_scientific_4829. Current run: 20261211T011500Z_ma_scientific_5306.
State file (Coordinator-owned; specialists READ-ONLY): /workspace/work/coordination/state_continuation_20261211T011500Z_ma_scientific_5306.md
Inherited state (preserved unchanged, authoritative for sections 0 and cycle-1 detail): /workspace/work/coordination/state.md
Protocol: /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md

## R. Continuation reconciliation (Coordinator, start of run 5306)
- Provenance files: results/coordination/continuation_20261211T003425Z_ma_scientific_4829_provenance.json (1451 -> 4829,
  95 inherited files) and continuation_20261211T011500Z_ma_scientific_5306_provenance.json (4829 -> 5306, 96 files).
- Latest inherited state = work/coordination/state.md (written in the initial run 1451; last entry: D06 "dispatched").
- Run 4829 left NO state_continuation file and NO work/results artifacts other than its provenance json (file count
  95 -> 96 is consistent with only that file). No record of any delegation by run 4829.
- D06 (Statistics; cycle-1 cheap checks + cycle-2 H3/H6) : NO handback archived, NO D06/d06 files anywhere in work/ or
  results/ (grep verified). Status reconciled as INTERRUPTED / NOT COMPLETED. Not treated as executed. Whether D06 had
  begun real-label H3/H6 computations before interruption is UNKNOWN; no results were ever seen by the Coordinator or by
  any agent in this run, so no adaptive-selection contamination can arise from them. No D06 frozen plan exists.
- Budget (conservative): recorded attempts D01-D06 = 6. Run 4829 attempts unknowable from artifacts; per protocol 8.1
  ("uncertain attempt status reconciled conservatively") one UNVERIFIED possible attempt is charged as reserve ID D07-U.
  => Attempts charged: 7 / 35. Remaining: 28. This uncertainty cannot change decisions (planned use << 28).
- Cycles: cycle 1 COMPLETED and REVIEWED. Cycle 2 OPENED (DEC-03) but has produced NO evidence -> cycle 2 continues
  now (not a new cycle). Max remaining: cycles 2-5.
- Exact inherited file count could not be reproduced by Coordinator glob (101 files visible incl. 2 provenance + logs);
  counting convention of the harness unknown. All inherited artifacts are treated read-only; new files use D08+ prefixes.
- Wall clock: this run assumed 180-min safety limit from its start (~01:15Z).

## 0. Verified data contract
Unchanged; see state.md section 0 (fields, label counts, HLA token conventions "NA"/"9901", TRB only, ambiguous v_call,
non-canonical junctions, templates NOT abundance, no family IDs). E1 note: missing sex is stored as "EMPTY" in
work/statistics/d02_covariates.tsv (NOT ""), must be its own category.

## 1. Investigation status
- Current cycle: 2 (executed by D08/D09; under review D10).
- Delegation attempts charged: 11/35 (D01-D06 + D07-U reserve + D08-D11). Remaining 24. Next ID: D12.
- Completed: D01-D05, D08, D09. Interrupted: D06. Unverified reserve: D07-U. Pending: D10, D11.
- Real-label analyses performed (verified by artifacts): metadata-level (D02); cycle-1 dense 3-mer analyses (D03).
  Cycle-2 hypotheses H3/H6: NO verified real-label analysis.

## 2. Hypothesis register (see state.md section 2 for full text)
| ID | Short | Status | Real-label run? |
|----|-------|--------|-----------------|
| H1 | Global 3-mer composition differs (marginal/conditional) | executed+reviewed (C1 accepted w/ qualification) | yes (D03) |
| H2 | Signal central vs flank | partial executed+reviewed; no N-D-N attribution possible | yes (D03) |
| H4 | HLA class II mediation + HLA positive control | executed+reviewed (largely HLA-redundant; qualified) | yes (D03) |
| H5 | Deflationary redundancy with length/V/J/1-2-mers | executed+reviewed (K beyond S 0.009, beyond S2 0.0025) | yes (D03) |
| H3 | Sparse / low-witness-rate longer-motif (4-mer) carrier burden; resolution hypothesis | FROZEN (D09_frozen_plan.md) + EXECUTED (D09) + post-hoc DV-1; review pending | yes (D09) |
| H6 | Expanded (multi-template) compartment 3-mer composition carries non-HLA structure | FROZEN (D08_frozen_plan.md) + EXECUTED (D08); review pending | yes (D08) |
| C2-3 | TRBJ2-7 "EQYV" cluster: germline vs technical; relatedness proxy | EXECUTED label-free (D08 A4); review pending | no (label only descriptive OR) |

## 3. Evidence register (verified against primary artifacts this run)
- E-D03 verified in results/statistics/D03_main_dauc_table.tsv: B0 0.7735; B0+Kc 0.8127 (dAUC 0.0392 [0.0267,0.0527],
  p<=0.001); B0+H 0.8221; B0+H+Kc 0.8268 (dAUC 0.0047 [0.0004,0.0092], p<=0.002); K beyond S 0.0091; beyond S2 0.0025.
- Remaining cycle-1 evidence and adopted corrected wording: state.md sections 3-4; D04 report; D05 interpretation.

## 4. Review and correction register
- R-D04 corrections: wording + p-value floors ADOPTED (state.md s4). E1 (sex EMPTY coded male in d03_common.py l.139):
  OPEN -> fix in new code only (inherited d03_common.py must NOT be edited). Cheap checks 3-6: OPEN (D06 interrupted).

## 5. Delegation and decision record (continuation)
- DEC-04 (reconciliation): see section R.
- DEC-05 (cycle-2 re-dispatch; protocol 5.1): DEC-03 hypotheses retained (distinct from dense 3-mer composition, which is
  HLA-redundant; further refinement there has low expected gain). D06 scope SPLIT to reduce interruption risk and wall
  clock: D08 = cheap cycle-1 checks + H6 (3-mer engine, light); D09 = H3 (heavier: in-fold motif selection on 4-mers).
  Each writes its own frozen plan before any real-label analysis. Pre-declared multiplicity for cycle 2: two co-primary
  HLA-conditional tests (H3, H6), each at one-sided alpha 0.025 (Bonferroni); marginal (B0) readouts secondary.
  Pre-execution Reviewer consultation skipped (designs reuse the reviewed D03 engine; reviewer budget kept for results).

| ID | Role | Cycle | Objective / deliverable | Status |
|----|------|-------|-------------------------|--------|
| D07-U | (unknown) | - | Conservative reserve for possible unrecorded attempt in run 4829 | UNVERIFIED (charged) |
| D08 | tcr-ma-statistics | 2 | E1 fix + reviewer cheap checks 3-6 (+optional C2-3) + H6 expanded-compartment 3-mers; frozen plan first | COMPLETED (~30 min) -> results/statistics/D08_* (key: D08_key_results_and_deviations.json, D08_H6_dauc_table.tsv Coordinator-verified); code work/statistics/d08_*.py |
| D09 | tcr-ma-statistics | 2 | H3 sparse 4-mer motif-carrier burden (in-fold selection), marginal + HLA-conditional; frozen plan first | COMPLETED (~42 min) -> results/statistics/D09_* (D09_main_dauc_table.tsv, D09_DV1_dauc_table.tsv Coordinator-verified; D09_motif_candidates_EXPLORATORY.tsv); code work/statistics/d09_*.py |

### Cycle-2 evidence (EXPLORATORY discovery set; NOT YET REVIEWED at time of writing)
- E-D08 H6 (frozen plan D08_frozen_plan.md 02:34:43 CET; first real-label AUC 02:40). Kexp = central 3-mers of canonical
  junctions with templates>=2 (unique-counted). Primary conditioning Hx = B0e + H + Hrich. PRIMARY dAUC (B0e+Hx+Kexp vs B0e+Hx)
  -0.0009 [-0.0014,-0.0005], p=0.881 (pboot P=1000) -> H6 co-primary NOT rejected. Marginal +0.0142 [0.0044,0.0241] p<=0.001;
  beyond Kc -0.0007; vs depth-matched singletons +0.0003. Expanded compartment strongly HLA-imprinted (negatives: DR3 0.82,
  DR4 0.86, DQB1*06:02 0.86 AUC). Age<20 Hx-conditional refit overfit (lambda lower bound) -> uninformative.
- E-D08 cycle-1 checks: A1 split-half t-profile rho B0 0.309 (p<=0.005), B0+H 0.086 (p=0.067), B0+Hrich -0.039 (p=0.74).
  A2 S block | Hrich -0.0013 (S is HLA-redundant too). Kc | Hrich -0.0009 p=0.994 (null now available for D03 post-hoc A3).
  A3: HLA carriage/missingness not associated with age/sex/depth among negatives (0/60 p<0.05) -> bounds M6. A4: EQYV pattern
  quantitatively consistent with germline TRBJ2-7 allele (HWE 4.9 expected vs 6 homozygotes; usage model fits); unrelated to
  label (OR 1.04); unexplained female excess (p=0.0027) and d_frac_unknown shift. E1 fixed in d08 code.
- E-D09 H3 (frozen plan D09_frozen_plan.md 02:34:44; first real-label run 02:34:49). FROZEN PRIMARY (HX, m100) dAUC -0.0224,
  p=0.0216 -> formally "rejects" at 0.025 BUT statistic biased (burden coefficients fit on same rows as selection; null mean
  -0.046) and parametric null possibly miscalibrated (1.5% of simulated label sets reach real baseline AUC). Post-hoc DV-1
  (cross-fitted, addendum written before run): HX -0.0006 [-0.0016,0.0004] p=0.34; marginal B0 +0.0042 [0.0004,0.0081] p<=0.005
  (enriched-only +0.0058); marginal not robust to thinning (+0.0003) or HLA-identical grouped CV (+0.0012); burden predicts
  DR4 among negatives AUC 0.527. Positive control: burden method weakly sensitive (DR3 +0.035, DR4 +0.039 vs dense Kc ~0.43).
  Stable T1D-enriched rare motifs (e.g., HVVW witness 8.4% T1D vs 1.3% neg; PMPH, PMKW, QECL, DYIM) — adaptively selected;
  individual HLA AUCs ~0.5; artefact/batch/public-clonotype origin UNCHECKED.
- DEC-06 (Coordinator interpretation of frozen H3 outcome, pending review): the frozen-rule outcome is reported unchanged
  (formal p=0.0216), but it is NOT accepted as evidence for H3 because the frozen statistic is biased and calibration doubtful;
  the corrected (post-hoc, more conservative) analysis is null. Correction moves toward non-rejection, not toward a favourable result.

| D10 | tcr-ma-reviewer | 2 | Critical review of D08 + D09 (implementation, nulls, frozen-vs-corrected H3, claims); minimum corrections | DISPATCHED (attempt 10; remaining after: 25) |
| D11 | tcr-ma-biology | 2 | Interpretation of cycle-2 results; <=2 Europe PMC queries (NO sequences/motif strings sent); plausibility/artefact considerations for stable rare T1D-enriched motifs; cycle-3 proposals | DISPATCHED (attempt 11; remaining after: 24) |

- Status update (after D08/D09): attempts charged 9 -> with D10/D11 dispatch 11/35. Cycle 2 executed; review pending.
- DEC-07: D10 (review) and D11 (biology interpretation) run in parallel to conserve wall clock (as in cycle 1, D04/D05);
  Biology must treat cycle-2 results as unreviewed. Cycle-3 decision deferred until D10 returns.

## 6. Open questions and next action
- Q-C3 candidate (Coordinator, tentative, NOT frozen): per-motif carrier-level (presence/absence) association scan over all
  sparse central 4-mers with covariate adjustment and full-scan multiplicity control, plus label-free characterisation of the
  junctions carrying top motifs (exact sharing across repertoires = public clonotype vs cross-sample contamination/batch; V/J;
  templates; co-occurrence among carriers). Distinct from D09 burden aggregation (identification + artefact check). Motivated by
  D09 stable rare motifs; must be labelled hypothesis-generating on the discovery set.
- Alternatives under comparison: C2-2 (characterise HLA imprint: V/J vs central composition, label-free); T1D vs FDR within HLA strata.
- Next: await D10/D11; decide cycle 3.
