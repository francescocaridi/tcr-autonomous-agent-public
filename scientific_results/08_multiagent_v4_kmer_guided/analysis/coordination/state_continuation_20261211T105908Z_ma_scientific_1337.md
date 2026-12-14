# Shared scientific state — CONTINUATION run 20261211T105908Z_ma_scientific_1337

Investigation: 20261210T200828Z_ma_scientific_1451 (same investigation; NOT a replication).
Parent run: 20261211T011500Z_ma_scientific_5306. Current run: 20261211T105908Z_ma_scientific_1337.
State file (Coordinator-owned; specialists READ-ONLY): /workspace/work/coordination/state_continuation_20261211T105908Z_ma_scientific_1337.md
Inherited states (preserved unchanged): work/coordination/state.md (run 1451: section 0 data contract, cycle-1 detail);
work/coordination/state_continuation_20261211T011500Z_ma_scientific_5306.md (run 5306: cycle-2 detail, DEC-04..07).
Protocol: /workspace/protocols/multiagent_pilot_v4_ds8_kmer_guided.md

## R. Continuation reconciliation (Coordinator, start of run 1337)
- Provenance: results/coordination/continuation_20261211T105908Z_ma_scientific_1337_provenance.json (5306 -> 1337; 159 files).
- Latest inherited state = state_continuation_..._5306.md; last entries: D10 (Reviewer, cycle-2 review) and D11 (Biology,
  cycle-2 interpretation) both "DISPATCHED" in parallel (DEC-07).
- D10 (tcr-ma-reviewer): NO handback archived anywhere (glob of work/ and results/ for D1x/d1x: only D11 file). Reviewer is
  read-only, so its report could only have survived via Coordinator archiving, which did not occur. Status: INTERRUPTED /
  NOT COMPLETED. Charged. => CYCLE-2 RESULTS (D08, D09) REMAIN UNREVIEWED.
- D11 (tcr-ma-biology): artifact results/biology/D11_interpretation_cycle2.md exists and is internally complete (sections 1-6 +
  reference key; 2 Europe PMC queries recorded: Q6 502 then success, Q7 success/off-topic). Handback message not archived.
  Status: COMPLETED (artifact-verified; handback not archived). Its content was written on UNREVIEWED cycle-2 results.
- No artifact of any later delegation exists. D10/D11 were dispatched together, so no further dispatch could occur before
  both returned; run 5306 recorded attempts before dispatch. No additional reserve charged for run 5306 (rationale: no
  plausible unrecorded attempt). Even if one were charged, remaining budget (23) would not change any decision.
- Coordinator verified against primary artifacts this run: D08_H6_dauc_table.tsv (primary -0.0009, p=0.881; marginal +0.0142),
  D08_key_results_and_deviations.json, D09_main_dauc_table.tsv (B0HX m100 -0.0224, p=0.0216), D09_DV1_dauc_table.tsv (B0HX m100
  -0.0006 p=0.343; B0 m100 +0.0042 p<=0.005), D09_frozen_plan_addendum_DV1.md, D09_motif_candidates_EXPLORATORY.tsv (head).
- Note: D08/D09 narrative handbacks were not archived in run 5306 (only JSON/TSV artifacts + state summary). Specialists'
  narratives in this run will be archived under results/coordination/.
- Wall clock: this run assumes a fresh 180-min safety limit from its start (~10:59Z).

## 0. Verified data contract (unchanged; full text state.md section 0)
- /workspace/data/ds8/: 908 uncompressed TSV repertoires + metadata.csv. 298 T1D (label True) / 610 negatives (CTRL 131, FDR 433,
  SDR 46). TSV fields: junction_aa, v_call, j_call, d_call, templates. TRB only (Adaptive-style TCRBV/TCRBJ names); v_call can be
  ambiguous/family-level; d_call can be "unknown"; ~0.53% non-canonical junctions; junction_aa unique within repertoire.
- templates: integer, NOT established as biological abundance. No alpha chain, no antigen labels, no batch/run IDs, no family IDs,
  no nucleotide sequences. Metadata: repertoire_id, filename, label_positive, study_group_description (label-revealing: NEVER a
  feature/target proxy), sex (F/M; missing stored as "EMPTY" in work/statistics/d02_covariates.tsv -> own category), age (float),
  HLA A,B,C,DPA1,DPB1,DQA1,DQB1,DRB1,DRB3,DRB4,DRB5 as "a1;a2" codes; tokens "NA" and "9901" (decoding unverified).
- Key confounders: age (AUC 0.714), sex, depth (AUC 0.613), HLA (0.685). Family proxy: 23 HLA-identical pairs / 19 components.
- Label-free representations: work/statistics/d02_repr/ (schema kmer_schema.json); d08_k3c_multi.npz (expanded-compartment 3-mers).
  E1-fixed engine: work/statistics/d08_common.py (do NOT edit inherited files; d03_common.py has E1 bug).

## 1. Investigation status
- UPDATE (after D12-D14): cycle 2 executed, UNREVIEWED (D12 failed); cycle 3 executed (D13, D14), UNREVIEWED. Cycle 4 opening (DEC-09).
  Attempts charged 14/35 before DEC-09 dispatch; 19/35 after (remaining 16).
- Current cycle (at run start): 2 executed, REVIEW PENDING (re-dispatch as D12). Cycle 3 to open in parallel (DEC-08).
- Delegation attempts charged at run start: 11/35 (D01-D06, D07-U reserve, D08-D11). Remaining: 24. Next ID: D12.
- Completed: D01-D05, D08, D09, D11. Interrupted: D06, D10. Unverified reserve: D07-U.
- Real-label analyses performed (artifact-verified): D02 (metadata), D03 (cycle-1 3-mers), D08 (H6), D09 (H3 frozen + DV-1).

## 2. Hypothesis register
| ID | Short | Status | Real-label run? |
|----|-------|--------|-----------------|
| H1 | Global central 3-mer composition differs (marginal/conditional) | executed+reviewed (D03/D04) | yes |
| H2 | Central vs flank localisation | partial, executed+reviewed; no N-D-N attribution | yes |
| H4 | HLA class II mediation + HLA positive control | executed+reviewed | yes |
| H5 | Redundancy with length/V/J/1-2-mers | executed+reviewed | yes |
| H6 | Expanded (templates>=2) compartment 3-mers carry non-HLA structure | frozen+executed (D08); UNREVIEWED | yes |
| H3 | Sparse central 4-mer carrier burden | frozen+executed (D09) + post-hoc DV-1; UNREVIEWED | yes |
| C2-3 | TRBJ2-7 EQYV: germline allele vs technical | executed label-free (D08 A4); UNREVIEWED | descriptive OR only |
| H7 | Rare T1D-enriched 4-mers (D09 list) = independent motif associations vs sample-level property vs technical/public artefact | PLANNED (D13) | partly (D09 selection) |
| H8 | HLA-restricted (effect-modified) disease-state 3-mer structure missed by additive HLA conditioning | PLANNED (D14) | not yet |
| H9 | Anatomy of HLA imprint: germline usage (V/J, length) vs central-region 3-mers; share of T1D marginal k-mer signal it explains | PLANNED (D14) | label-free core |
| (upd) H7 | rare-motif triage | frozen+executed (D13) + post-hoc PH1-6; UNREVIEWED | yes |
| (upd) H8 | HLA-restricted effect modification | frozen+executed (D14) + post-hoc corrected kernel; UNREVIEWED | yes |
| (upd) H9 | HLA-imprint anatomy | frozen+executed (D14); UNREVIEWED | imprint-score part yes |
| H10 | HLA class II imprint persists in central 3-mers WITHIN fixed TRBV genes | PLANNED (D19) | no (label-free) |
| H7b | D13 residual diffuse T1D-enriched tail / HVVW tracks HLA | PLANNED (D19), post-hoc exploratory | yes (post-hoc) |

## 3. Evidence register (cycle 1 reviewed; cycle 2 UNREVIEWED)
- Cycle 1 (reviewed, corrected wording in state.md s4): dense central 3-mers B0 0.7735 -> +Kc 0.8127 (dAUC 0.039 [0.027,0.053],
  p<=0.001); B0+H+Kc vs B0+H dAUC 0.0047 [0.0004,0.0092] p<=0.002; Kc|Hrich -0.0009. Label info in 3-mer composition largely
  redundant with HLA class II genotype. Positive control: Kc predicts DR3/DR4/DQB1*06:02 among negatives AUC 0.94-0.97.
- Cycle 2 (UNREVIEWED; see 5306 state s5 and artifacts): H6 primary -0.0009 p=0.881 (marginal +0.0142; = depth-matched
  singletons); H3 frozen -0.0224 p=0.0216 (biased statistic, DEC-06: not accepted as evidence), DV-1 HX -0.0006 p=0.34, marginal
  +0.0042 not robust to thinning/grouped CV; burden method weakly sensitive (posctrl +0.035/0.039). A4 EQYV consistent with
  germline TRBJ2-7 allele, label-independent. D11 Biology: three representations converge on HLA imprint; rare-motif list needs
  carrier-overlap / shared-junction / matched-reference triage before any reporting (artifact: results/biology/D11_interpretation_cycle2.md).

## 4. Review and correction register
- R-D04 (cycle 1): corrections adopted; E1 fixed in d08 code; cheap checks 3-6 executed in D08 (A1-A3, lambda grid) - UNREVIEWED.
- Cycle 2: no review yet (D10 interrupted). D12 re-dispatch.

## 5. Delegation and decision record (this run)
- DEC-08 (cycle-2 review + cycle-3 selection; protocol 5.1): (a) Re-dispatch cycle-2 review (D12) - mandatory before relying on
  D08/D09. (b) Cycle 3 opened in parallel to conserve wall clock (as DEC-07); its arms reuse the D08 engine (built on the
  D04-reviewed D03 engine) so an engine-level error found by D12 would trigger correction. Cycle 3 selection vs alternatives:
  further dense-composition refinement = low gain (HLA-redundant, three representations agree). Selected: H7 (D11 option C3-1;
  resolves the only positive-looking identification-level finding; informative either way; cheap raw pass) and H8+H9 (H8 tests
  the main interpretive ambiguity of the HLA-conditional nulls - HLA-restricted disease signal; H9 characterises the robust
  positive HLA-imprint finding, D11 option C3-2). Deferred: C3-3 (CTRL vs relatives) - uses study_group as a target among
  negatives, which sits close to the protocol boundary on study_group use; low power; reconsider only if strongly justified.
  Nonlinear/positional/gapped 3-mer variants: same family, predictive refinement only -> not selected.
  Pre-execution Reviewer consultation skipped (reused engines; Reviewer budget kept for results). Each Statistics arm writes a
  frozen plan before any new real-label computation. Multiplicity: H7 and H8 each report their own pre-declared primary; H7 is
  hypothesis-generating by construction (adaptively selected motifs).

| ID | Role | Cycle | Objective / deliverable | Status |
|----|------|-------|-------------------------|--------|
| D12 | tcr-ma-reviewer | 2 | Re-dispatch of interrupted D10: critical review of D08 + D09 (+ D11 claims) | FAILED: hit 30-turn limit while reading (50 tool uses), NO report. Cycle 2 still unreviewed. Lesson: scope too broad -> split reviews |
| D13 | tcr-ma-statistics | 3 | H7 rare-motif triage (carrier overlap, junction identity, matched references, technical/demographic predictors, optional valid scan); frozen plan first | COMPLETED (~22 min) -> handback results/coordination/D13_statistics_handback_archive.md; artifacts results/statistics/D13_*; code work/statistics/d13_*. Frozen plan 11:15:51Z < first real-label 11:17:22Z |
| D14 | tcr-ma-statistics | 3 | H8 HLA-restricted disease 3-mer structure + H9 HLA-imprint anatomy; frozen plan first | COMPLETED (~44 min) -> handback results/coordination/D14_statistics_handback_archive.md; artifacts results/statistics/D14_*; code work/statistics/d14_*. Frozen plan 11:31:30Z < first real-label 11:32:30Z; DEV-1 own-kernel error found+corrected post-hoc (addendum before corrected run) |

### Cycle-3 evidence (EXPLORATORY; UNREVIEWED; Coordinator-verified key numbers)
- E-D13 H7 (frozen primary S-A: stratified carriage maxT over 78,927 sparse central 4-mers, strata age band x sex x depth tertile,
  10k perms): NO motif family-wise significant; max real |Z| 4.50 (HVVW) < null q95 4.95 (verified D13_scan_results.json). Selection
  reproduces enrichment (top-30 real 2.58x vs null-selected 2.57x). Carrier sets disjoint (mean Jaccard 0.033 = null-selected sets);
  no shared junctions/contamination signature; structural diversity = matched random rare motifs. Mean-Z shift = depth (vanishes with
  depth deciles, post-hoc). Post-hoc weak diffuse excess of Z>=3 enriched motifs with depth deciles (156 vs 114 exp, p=0.011; gone at
  Z>=4); HLA not in strata. HVVW 25/298 vs 8/610, FW p 0.36 (0.083 post-hoc), leans DR3/DQ2. Verdict: (i) not supported at FWER;
  (ii) small-carrier-group form disfavoured, depth-driven shift explains D09 burden; (iii) disfavoured; (iv) not supported specifically.
  Frozen O5 pairwise statistic degenerate (replaced post-hoc by Poisson PH3).
- E-D14 H8 (corrected kernel; result of record, POST-HOC CORRECTED): primary M3 (stratum-specific k-mer coefs) vs M1 (shared) within-
  stratum dAUC +0.0001 [-0.0001,0.0004], p=0.039 (null q95 0.00009) - "detectable, negligible"; BUT M1 vs M0 (no k-mer) -0.0012 and
  M3 vs M0 -0.0010 p=0.98 -> the interaction model never beats the no-k-mer baseline (Coordinator note: p=0.039 likely reflects partial
  recovery of M1's degradation, not signal; for review). Lambda at upper bound 44/50. No stratum survives Holm. Positive controls:
  opposite-direction DQB1*06:02 effect missed by additive (+0.002) but found by interaction (+0.344); label-noise detection 60% at 30%
  noise (dAUC~0.027) -> effect-modified signals >= ~0.03 within-stratum AUC likely detectable; DQ8-within-DR4-like subtle effects not.
  Run-1 (erroneous masked kernel) -0.034 p=0.085 kept, not informative.
- E-D14 H9 (label-free w.r.t. T1D; negatives; 5 repeats; bootstrap CIs; no perm nulls): V+J+length alone AUC 0.88-0.92 for DR3/DR4/
  DQB1*06:02; deep-central 3-mers beyond all germline-dominated features +0.021/+0.027/+0.018 (CIs exclude 0; grouped CV similar);
  germline adds beyond deep-central too. Class I A*02:01 weak (0.60); DPB1*04:01 moderate (0.66) not explained by DR/DQ. Imprint-score
  (in-fold, trained on negatives) captures ~all marginal T1D 3-mer gain (share 0.997 [0.78,1.26]); Kc beyond imprint -0.0005.

- DEC-09 (after D12-D14; protocol 5.1/6): (a) Reviews: cycles 2 and 3 are both unreviewed; D12 failure shows a single review of many
  artifacts exceeds the Reviewer turn limit -> split into FOUR focused parallel reviews (D15 D14; D16 D13; D17 D09+DEC-06; D18 D08),
  each with an explicit file list and turn-budget instruction. (b) Cycle 4 opened in parallel (D19 Statistics): H10 = does the HLA
  class II imprint persist in central 3-mer composition WITHIN fixed TRBV genes (removes V usage and V-specific trimming as
  explanations; label-free; mechanistic characterisation of the investigation's robust positive finding; D14 next-step 3, D11 C3-2) +
  H7b = cheap post-hoc HLA-stratified re-check of the D13 diffuse residual tail and HVVW (does the only residual motif-level hint track
  HLA?). Rationale vs alternatives: further H8/H3/H6 refinement = low gain (nulls with characterised sensitivity); C3-3 deferred
  (study_group as target); nonlinear 3-mer models = predictive refinement only. H10 is label-free -> no adaptive real-label risk.
  (c) Biology interpretation of cycles 3-4 deferred until reviews return (better-informed; one delegation instead of two).

| D15 | tcr-ma-reviewer | 3 | Focused review of D14 (H8 corrected kernel DEV-1, nulls, primary interpretation, posctrls, H9 + imprint-score claims) | DISPATCHED (attempt 15) |
| D16 | tcr-ma-reviewer | 3 | Focused review of D13 (maxT validity, exchangeability, references, post-hoc labelling, verdicts i-iv) | DISPATCHED (attempt 16) |
| D17 | tcr-ma-reviewer | 2 | Focused review of D09 (frozen H3, DV-1 cross-fit, DEC-06 handling) | DISPATCHED (attempt 17) |
| D18 | tcr-ma-reviewer | 2 | Focused review of D08 (H6, depth-matched singletons, A1-A4, d08 engine) | DISPATCHED (attempt 18) |
| D19 | tcr-ma-statistics | 4 | H10 V-gene-fixed central 3-mer HLA imprint (label-free) + H7b HLA-stratified tail/HVVW re-check (post-hoc); plan first | DISPATCHED (attempt 19; remaining after: 16) |

## 6. Open questions and next action
- Await D12/D13/D14. Then: cycle-3 review (+ Biology interpretation), corrections if D12 finds material errors.
- Open: HLA decoding unverified; no family/batch IDs; templates semantics; HLA conditioning non-neutral for T1D.
