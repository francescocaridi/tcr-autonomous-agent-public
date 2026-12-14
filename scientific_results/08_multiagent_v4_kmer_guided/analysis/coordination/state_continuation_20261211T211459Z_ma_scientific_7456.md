# Shared scientific state — CONTINUATION run 20261211T211459Z_ma_scientific_7456

Investigation: 20261210T200828Z_ma_scientific_1451 (same investigation; NOT a replication).
Parent run: 20261211T160500Z_ma_scientific_4985. Current run: 20261211T211459Z_ma_scientific_7456.
State file (Coordinator-owned; specialists READ-ONLY): /workspace/work/coordination/state_continuation_20261211T211459Z_ma_scientific_7456.md
Inherited states (preserved unchanged; read for detail): work/coordination/state.md (s0 data contract, cycle 1);
state_continuation_..._5306.md (cycle 2); state_continuation_..._1337.md (cycle 3); state_continuation_..._4985.md (reviews
D20-D23, CORRECTED WORDING OF RECORD for H6/H3/H7/H8/H9/A1-A4 in its s4, DEC-10/11). The s4 corrected wording in the 4985
state remains the wording of record for cycles 2-3.
Protocol: /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md

## R. Continuation reconciliation (Coordinator, start of run 7456)
- Provenance: results/coordination/continuation_20261211T211459Z_ma_scientific_7456_provenance.json (4985 -> 7456; 231 files).
- Last inherited entries: D24, D25 (Statistics) + D26 (Biology) DISPATCHED as one parallel batch (DEC-11). No later record.
- Artifact check (Glob of work/ and results/; inherited-file delta 215->231 = 16 files, fully accounted for by: 4985 state,
  4985 provenance, D20-D23 reports, 8 D24 files, D25 plan, D26 report):
  * D24 PARTIAL / INTERRUPTED. Present: D24_frozen_plan.md (written ~16:30Z before new real-label work), D24_labelfree_checks.json
    (A3, labels_used=false), D24_A1_E18_results.json (A1, 16:30:47-16:32:01Z), d24_a1_oof_auc.npz, d24_common.py (H7b helper
    functions only), d24_labelfree.py, d24_a1_e18.py, d24_inspect.py. ABSENT: any A2 (pboot calibration), A4 (H8 shrinkage
    check), B (H7b) output or driver script. => A2, A4, B NOT EXECUTED (whether H7b real-label code was run unsaved is unknown;
    the frozen plan predates it, so executing the frozen plan as written remains legitimate).
  * D25 INTERRUPTED. Present: D25_frozen_plan.md only (~16:35Z). No d25_rawpass.py, no outputs => H10 NOT EXECUTED.
  * D26 COMPLETED: results/biology/D26_interpretation_and_cycle5_options.md (read in full by Coordinator).
- Unrecorded extra attempts in run 4985: not plausible (single parallel batch blocks further dispatch; no return/update record;
  no unaccounted files). No reserve charged.
- Coordinator verified A1 numbers in D24_A1_E18_results.json: E0/E1/E6 reproduce D08 exactly (max abs diff 0.0).
- Wall clock: this run assumes a fresh 180-min safety limit from its start (~21:15Z).
- Europe PMC: D26 hit 2 consecutive HTTP 502 -> protocol stop rule ACTIVE for the rest of the investigation (offline literature only).

## 0. Verified data contract (unchanged; full text state.md s0)
- 908 TRB repertoires (TSV: junction_aa, v_call, j_call, d_call, templates) + metadata.csv (repertoire_id, filename,
  label_positive, study_group_description, sex, age, A, B, C, DPA1, DPB1, DQA1, DQB1, DRB1, DRB3, DRB4, DRB5).
  298 T1D / 610 negatives (CTRL 131, FDR 433, SDR 46). Total rows 93,636,523; junction_aa unique per repertoire.
- study_group_description reveals label: NEVER a predictive feature or T1D target proxy. Permitted only for descriptive
  stratification / clearly labelled negative-subgroup analyses (state.md s0).
- templates NOT established as abundance. No alpha chain, antigen labels, batch IDs, family IDs, nucleotide sequences,
  ancestry, serology. HLA "a1;a2" codes without locus prefix, "NA"/"9901" tokens, decoding UNVERIFIED (44 rows all-HLA-empty).
  Missing sex = own category (1 row). Ages: 0 missing (D24 A3). Confounders: age (AUC 0.714), sex, depth (0.613), HLA (0.685).
  Only family proxy: 23 HLA-identical pairs / 19 components.
- Engines (inherited, DO NOT EDIT): work/statistics/d08_common.py (E1 fixed), d09_common.py, d13_*, d14_common.py (DEV-1
  fixed), d24_common.py (H7b helpers; unreviewed, unexecuted as driver). New work -> new files with the new delegation prefix.

## 1. Investigation status
- Cycles: 1, 2, 3 EXECUTED + REVIEWED (cycle 2-3 reviews D20-D23, run 4985). Cycle 4 OPEN: A1/A3 executed (unreviewed);
  A2, A4, H7b, H10 not executed. Cycle 5 available (1 cycle left).
  UPDATE (after D27-D29): cycle 4 EXECUTED (D24-A1, D27, D28), cycle 5 EXECUTED (D29); both UNREVIEWED -> reviews D30-D32.
  Attempts 32/35 after batch-2 dispatch; remaining 3 (D33 Biology + 2 reserve).
- Delegation attempts charged at run start: 26/35 (D01-D06, D07-U, D08-D26). Remaining: 9. Next ID: D27.
- Completed: D01-D05, D08, D09, D11, D13, D14, D20-D23, D26. Partial: D24. Failed: D12. Interrupted: D06, D10, D15-D19, D25.
  Unverified reserve: D07-U.
- Real-label (T1D) analyses performed (artifact-verified): D02, D03, D08, D09, D13, D14, D24-A1. Label-free: D24-A3, H9 anatomy.

## 2. Hypothesis register
| ID | Short | Status | Real-label run? |
|----|-------|--------|-----------------|
| H1/H2/H4/H5 | Global central 3-mer composition; localisation; HLA mediation; redundancy | executed+REVIEWED (cycle 1) | yes |
| H6 | Multi-template compartment 3-mers beyond HLA | executed+REVIEWED (D08/D23); A1/E18 correction executed (D24), UNREVIEWED | yes |
| H3 | Sparse central 4-mer burden | executed+REVIEWED (D09/D22) | yes |
| H7 | Rare T1D-enriched 4-mers | executed+REVIEWED (D13/D21) | yes |
| H8 | HLA-restricted disease 3-mer structure | executed+REVIEWED (D14/D20); A4 shrinkage check not executed | yes |
| H9 | HLA-imprint anatomy + imprint-score share | executed+REVIEWED (D14/D20) | imprint part yes |
| H7b | Rare-4-mer upper-tail excess attributable to HLA class II background? | FROZEN (D24 plan B); EXECUTED D27; UNREVIEWED | yes |
| H10 | HLA class II association with deep-central 3-mers persists within fixed TRBV genes (negatives, label-free) | FROZEN (D25 plan); EXECUTED D28; UNREVIEWED | no (label-free) |
| H11 | Antigen-informed similarity to literature islet-antigen CDR3b | CLOSED: infeasible (D26: zero traceable reference sequences; EPMC stop rule) | no |
| H12 | Genetic-background test: k-mer composition separates CTRL from relatives (FDR/SDR) among negatives and attenuates under HLA conditioning like the T1D contrast (D26 Option B; D23 asymmetry) | FROZEN (D29 plan) + EXECUTED D29 (cycle 5); UNREVIEWED | no T1D fitting (study_group among negatives); post-hoc DEV-2 reads saved T1D OOF |

## 3. Evidence register (detail in inherited states + artifacts)
- Cycle 1 (REVIEWED): marginal B0->B0+Kc dAUC 0.039 [0.027,0.053]; HLA-conditional 0.0047 (detectable, negligible).
- Cycles 2-3 (REVIEWED; wording of record = 4985 state s4).
- D24 A1 (UNREVIEWED; post-hoc correction of D23 M-a, descriptive): E18 (B0e+depth-matched singleton central 3-mers) vs E0
  +0.0154 [0.0065,0.0240] strat-perm p=0.001 (floor); E1 (multi-template) vs E0 +0.0142 (reproduces D08); E1-E18 -0.0012
  [-0.0090,0.0063]. Frozen rule -> "Singletons give a similar marginal gain" (E18 gain >= 0.010 AND E1-E18 CI includes 0).
  Subgroups (descriptive): vs CTRL E1 +0.022 / E18 +0.021; vs FDR E1 +0.010 / E18 +0.012; vs SDR +0.030/+0.031.
  NOTE: the D23-quoted "+0.003 vs FDR" was the R5 subset refit (D08_key_results); this evaluation-subgroup figure is +0.010.
  Source: results/statistics/D24_A1_E18_results.json; frozen rule in D24_frozen_plan.md.
- D24 A3 (label-free): no missing ages -> D13 strata unaffected (D21 concern resolved).
- D27 (UNREVIEWED; all in results/statistics/D27_*; summary in results/coordination/D27_D28_D29_statistics_handback_archive.md):
  A2: no evidence of anti-conservative pboot nulls from saved matrices (real baselines never below null q05; D14 M3-M1 within-cell
  perm p 0.040 ~ pboot 0.039). A4: indeterminate (rho -0.026; cond p 0.059); post-hoc k-mer block active 6/50 folds.
  H7b primary D1: TE 0.78 p_persist 0.164, p_attr 0.703 -> INCONCLUSIVE (efficiency loss alone explains loss of significance);
  D2 persists (p 0.009) but p_attr 0.488 (no HLA-specific attenuation); D3 inconclusive. HVVW attenuation = typical efficiency
  loss (55th pctile of pseudo-HLA). PC-H: attribution contrast low sensitivity. Coordinator verified D1 numbers/category in JSON.
- D28 H10 (UNREVIEWED; label-free): within-V deep-central composition W beyond G: DR3 +0.034, DR4 +0.066, DQB1*06:02 +0.050 (CI>0,
  pboot p floor 0.005); equals pooled-subset P increment (share ~1.0); beyond GX: +0.003 [-0.001,0.007] / +0.008 / +0.008.
  Category SUPPORTED under I12 (frozen in addendum 21:30Z before raw pass); stricter literal reading -> PARTIALLY SUPPORTED (DR3
  not GX-robust). Class I comparator A*02:01 also non-null (W alone 0.639). Coordinator verified decision block in D28_H10_results.json.
- D29 H12 (UNREVIEWED; T1D label not used for fitting): CTRL vs FDR: Kc over B0 +0.0153 [-0.0000,0.0305] p 0.003; beyond B0+H
  -0.0019 p 0.53; imprint captures it; adults-only +0.022 p 0.002. Frozen category G2 (detected, HLA-attenuated). Post-hoc
  direction check: FDR shifted toward T1D on the cycle-1 Kc axis only via HLA (0.599 -> 0.504). Coordinator verified G2 rule
  (frozen plan s6) and primary JSON timestamps (21:31:42Z start > plan 21:29:13Z).

## 4. Review and correction register
- Pending correction items from D20/D21/D23 (status): M-a E18 -> EXECUTED (D24 A1, unreviewed). M-b pboot calibration -> NOT
  executed. D21 missing-age -> RESOLVED (D24 A3). D20 optional shrinkage check -> NOT executed. D21 HLA tail test -> H7b NOT executed.

## 5. Delegation and decision record (this run)
- DEC-12 (reconciliation + sequencing; protocol 5.1/8.1). Remaining 9 attempts, 1 cycle left.
  Cycle 4 completion has priority (frozen plans exist; real-label-free or cheap; addresses open reviewer items).
  Cycle-5 options compared (D26 s3): (B/H12) CTRL vs relatives genetic-background contrast - distinct contrast that tests the
  current headline interpretation (k-mer T1D signal ~ genetic/HLA repertoire-state readout), cheap, informative in both
  directions, does not reuse the T1D label; (C) within-V T1D contrast - conditional on H10, 5th real-label pass in an
  already low-sensitivity regime, low gain; (H11) infeasible; (D) stop. => H12 selected for cycle 5. It does not depend on
  H7b/H10 outcomes, so it is dispatched in parallel with the cycle-4 completion to protect wall clock (two prior sessions were
  interrupted). study_group is used ONLY to define the among-negatives outcome (CTRL vs relatives), never as a feature and never
  as a T1D proxy; T1D rows excluded from H12 fitting. Flag for Reviewer.
  Planned: batch 1 = D27 (Stat: D24 remainder), D28 (Stat: H10 per D25 plan), D29 (Stat: H12 plan-first) -> 29/35.
  Batch 2 = focused reviews (2-3) + Biology interpretation of cycles 4-5 (parallel) -> 32-33/35. Reserve 2-3 for corrections /
  re-review. Then Coordinator synthesis.

| ID | Role | Cycle | Objective / deliverable | Status |
|----|------|-------|-------------------------|--------|
| D27 | tcr-ma-statistics | 4 | Complete D24 frozen plan: A2 pboot calibration (saved nulls), A4 H8 shrinkage check, B H7b (primary D1 + secondary D2/D3; PC-H if time); no rerun of A1/A3 | DISPATCHED (attempt 27) |
| D28 | tcr-ma-statistics | 4 | Execute D25 frozen plan H10 (raw pass + models, reduction ladder as frozen) | DISPATCHED (attempt 28) |
| D29 | tcr-ma-statistics | 5 | H12 CTRL vs relatives genetic-background contrast among negatives; frozen plan first, then execute | DISPATCHED (attempt 29; remaining after batch: 6) |
| D27-D29 outcome | | | | ALL COMPLETED (D27 ~26 min, D28 ~33 min, D29 ~16 min). Handbacks archived: results/coordination/D27_D28_D29_statistics_handback_archive.md. Coordinator verified decision blocks + plan/addendum timestamps in primary artifacts (s3). UNREVIEWED. |

- DEC-13 (after D27-D29; protocol 6/8). Cycles 4 and 5 now have substantive evidence; all UNREVIEWED. Five cycles reached -> no
  further NEW hypotheses (cycle ceiling). Remaining 6 attempts: batch 2 = three FOCUSED parallel reviews (D12 lesson: one
  review per analysis, explicit file lists): D30 = D24-A1 + D27 (A2/A4/H7b); D31 = D28 (H10; incl. I12 operationalisation vs
  literal frozen text, pboot logic, lambda-bound flags, comparator interpretation); D32 = D29 (H12; incl. legitimacy of
  study_group as among-negatives outcome, exchangeability under family clustering, imprint leakage, post-hoc direction check,
  "corroborates" wording). Then D33 Biology integrated interpretation of reviewed cycles 4-5 (after reviews so it uses
  corrected wording). Reserve 2 for targeted corrections / re-review.

| D30 | tcr-ma-reviewer | 4 | Focused review of D24-A1 (E18) + D27 (A2 calibration, A4 shrinkage, H7b) | DISPATCHED (attempt 30) |
| D31 | tcr-ma-reviewer | 4 | Focused review of D28 (H10 execution of D25 plan) | DISPATCHED (attempt 31) |
| D32 | tcr-ma-reviewer | 5 | Focused review of D29 (H12) | DISPATCHED (attempt 32; remaining after batch: 3) |

## 6. Open questions and next action
- Next: await D27-D29; archive handbacks; then focused reviews + Biology interpretation.
- Open: HLA decoding unverified; no family/batch/ancestry IDs; templates semantics; pboot calibration (M-b) unresolved.
