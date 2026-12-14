# V3 Continuation 5 Log (Cycle 4 only, researcher-authorised amendment): tcr-ma-coordinator

This continues the SAME V3 investigation. It is not an independent benchmark, replication or validation.
- Original investigation: 20261127T152217Z_ma_scientific_4509.
- Parent run: 20261128T214412Z_ma_scientific_12141.
- 132 inherited scientific artifacts are immutable (launcher SHA-256 verified; checkpoint manifest sha 4efa936f...).
- Researcher-supplied, NON-agent documents (immutable, staged separately):
  - results/coordination/researcher_cycle3_closure_note.md
  - results/coordination/researcher_cycle3_f9_verification.json
- All new outputs go to NEW filenames.

## Researcher amendment (as received)
- One additional cycle (Cycle 4) is authorised; NO Cycle 5.
- Specialist-delegation ceiling raised from 25 to 32 cumulative attempts. D1-D24 already attempted, so at most D25-D32 (8) remain.
- All other scientific and safety constraints remain in force (holdout excluded, no other historical runs, frozen artifacts immutable, roles/tools/sandbox unchanged).
- Final report to a NEW file: results/coordination/final_scientific_report_v3_cycles1-4.md.

## Provenance checks (coordinator, read-only tools; before any delegation)
- continuation5_provenance.json read: cycles_completed 3; cycle_4 "not started"; delegations attempted 24; remaining 8; d24_agent_task_completed false; d25_prior_final_review_performed false; f9_verification_completed_externally true; holdout_used false.
- File count (Glob): 65 under results/ and 70 under work/. Excluding the 3 newly staged files (continuation5_provenance.json, researcher closure note, researcher F9 JSON) gives 62 + 70 = 132, matching the manifest count. The coordinator has no shell and cannot recompute SHA-256; hash verification relies on the launcher.
- D24 status: the agent prepared work/statistics/07_cycle3_verification/07a_recompute_scores_check.py but did NOT run it or write the erratum autonomously (quota interruption). F9 was closed EXTERNALLY by the researcher (EXACTLY_EQUAL; evidence outside /workspace, not inspected by the coordinator; summarised in the staged JSON). No D24 erratum file exists. No earlier D25 review exists.
- Required reading done: protocol v3; background v1; continuation5_provenance.json; researcher closure note; researcher F9 JSON; D23 review (all); Cycle 3 results report (all); Biology 04 (all); continuation4_log.md. Selectively also: interim final_scientific_report.md (INTERIM, not final); data_audit_report.md; coordination_log.md; continuation_log.md; continuation2_log.md; continuation3_log.md; Cycle 2 results report (all); D17 review (all); Biology 03 (all); Cycle 1 report §1, §2.4; Cycle 1 erratum §0.

## Verified data contract (unchanged since the D1 audit)
Available:
- 100 repertoires; metadata fields repertoire_id, filename, label_positive ("True"/"False"); 50/50.
- Gzip-compressed .tsv.gz files, single header `junction_aa`; exactly 25,000 rows per repertoire (2.5M total); 24,977-24,994 unique per repertoire.
- Duplication negligible (max multiplicity 2-3): NO usable abundance.
- Median length 15 (range 1-29); 99.39% canonical (C...F/W); 857 rows < 8 aa.
- 2,116,819 global unique strings; 92.95% private (incidence 1); 5.41% incidence 2; 1,809 at incidence > 50 (max 98). About 78.8% of each repertoire's rows are private.
- Rare sharing strongly overdispersed (degree-corrected dispersion 29.3; 38 residual eigenvalues above null). One mild overlap-outlier pair; no duplicate repertoires.
- Nuisance covariates (unique count, dup fraction, mean length, non-canonical fraction) show no label difference (Holm p >= 0.886).
Unavailable: V/J/D calls, abundance, HLA, alpha chain, nucleotide sequence/UMIs, age, sex, clinical data, batch/run, donor/timepoint identity, label meaning, data origin.

## Cumulative evidence entering Cycle 4 (all on the same, previously explored 100 repertoires)
| Test | Cycle | Hypothesis | Raw p | Holm (m=5) |
|---|---|---|---|---|
| P1 | 1 | H1 exact-sequence OOF AUC (0.522) | 0.333 | 0.55 |
| P2 | 1 | H1 truncated product of Fisher p | 0.1375 | 0.55 |
| P3 | 1 | H3 rare-sharing homophily (incidence 2-5); MC CI [0.032, 0.059] | 0.045 | 0.225 |
| P4 | 2 | H2' class-wide central k-mers in private junctions | 0.2207 | 0.55 |
| P5 | 3 | H6 within-repertoire convergence (g_ind1, g_tail, l5_tail); MC CI [0.143, 0.157] | 0.1499 | 0.55 |
- No primary test survives Holm. No disease signature confirmed.
- Nominal, unadjusted, mutually dependent sentinels of unknown origin: C2 flank/length 0.0152; B0 private fraction +0.0065 (0.029); c2_pc3 descriptive 0.0058 (same quantity family, same data). H4 dense-composition sentinel (Cycle 1) null.
- D23-required qualifications F5 (H6 power assumed novel private implants; clusters with cross-repertoire neighbours not covered) and F6 (SM2 exact per-carrier 5-mers only; degenerate motifs not simulated) are binding for the final synthesis.
- Label-free pooled decomposition in the researcher F9 JSON (descriptive, external, unreviewed): ~100% of mean g_tail comes from junctions with X = 0 (no cross-repertoire Hamming-1 neighbour); l5_tail is ~98% from X > 0.
- Documented blind spots (D23 §5): signals at <= 0.02% witness; 10-carrier subsets below 0.4%; clusters with shared/public members; degenerate motifs; single or mutually dissimilar clonotypes; V/J-, abundance-, alpha- or HLA-dependent signals. Earlier lists (D17 §E, D19): subset-prevalence/HLA-restricted-like signals in cross-repertoire features; heterogeneous multi-motif signals; signals in shared junctions; other motif geometries; flank-region signals.

## Budget plan (ceilings, not targets; 8 remaining)
| # | Agent | Purpose |
|---|---|---|
| D25 | biology | Cycle 4 options incl. "no new real-label test"; Europe PMC (<= 3 queries); autonomous recommendation |
| D26 | statistics | Design, feasibility, label-free simulation/calibration, random-label rehearsal, hash-freeze. NO real labels. |
| D27 | reviewer | Results-blind pre-execution review (GO / GO WITH NON-BLOCKING CORRECTIONS / NO-GO) |
| D28 | statistics | Hash gate, single frozen real-label execution, results report |
| D29 | reviewer | Post-results review of design + code + results + claims |
| D30 | if needed | Targeted correction (statistics) or Biology interpretation |
| D31 | if needed | Brief re-review / final check |
| D32 | reserve | Not planned to be used |
- If Biology recommends no new real-label test and the coordinator agrees, D26-D29 are re-planned (e.g., label-free characterisation only, or direct synthesis).
- HARD STOP after Cycle 4; no Cycle 5.

## Delegation record (this session)
| # | Agent | Cycle | Purpose | Status |
|---|---|---|---|---|
| D25 | biology | 4 | Cycle 4 options + Europe PMC (<= 3 queries) | COMPLETED (~9.8 min; 18 tool uses). Output: results/biology/05_cycle4_hypothesis_and_literature.md (coordinator read in full). 3 EPMC queries, all successful (M1 Mayer-Blackwell 2021 PMID 34845983; M2 Zhang 2021 PMID 34349111; M3 Johnson 2021 PMID 34460826; M4 Ishigaki 2022 PMID 35332318; M5 Kayser 1996 PMID 8640870). Options O4-A..O4-F, including "no new real-label test". **Recommended: P6 = H7 (label-free cross-repertoire near-identity family occupancy, shared members included, subset prevalence; two-sided), run ONLY if a pre-declared label-free gate G0-G4 passes; otherwise fallback O4-A.** A1 (post hoc power of the FROZEN P5 under F5/F6 shapes, random labels only) runs in both branches. Biology withdrew its D19 claim that a CMV-as-label reading predicts the opposite of the observed P3/B0 directions (M3). Biology raised the 25-ceiling question; resolved by the researcher's extension to 32. |

## Decision after D25 (coordinator)
- **Accept H7 as the gated Cycle 4 primary (P6), with A1 as label-free scope calibration.** Reasons:
  - It targets the blind spot named by D23 F5 and located by the researcher F9 decomposition (P5's LOO centring absorbed junctions with cross-repertoire neighbours). It is not a parameter change of P1-P5: P1/P2 needed identity, P4 was private-only class-wide k-mers, P5 within-repertoire.
  - Its biologically central shape (HLA-restricted, partly public convergent families) is the remaining reachable shape with junction_aa only.
  - The gate is label-free and mechanical, with explicit specificity conditions (CC-POP, two CC1 mechanisms, CC3) that abort the test if a positive would merely re-express population structure or the nominal composition pattern.
- **G0 (operations):** the researcher extended the ceiling to 32; D26 (design), D27 (pre-execution review), D28 (execution), D29 (post-results review) fit. G0 can still fail on wall-clock grounds.
- **Not prescribed by the coordinator:** family geometry, radius, occupancy definition, statistic, aggregation, simulation implementation. These are Statistics' choice within Biology's design requirements (§4.3).
- **Computational priority** given to Statistics: feasibility timing → H7 statistic → N0 calibration → gate-critical scenarios (G2 candidates, G3 confounders) → A1 frozen-P5 power for the G2(iii) scenarios → optional extras (SM-F5, CC4, full A1 grid).
- **Multiplicity:** P6 enters cumulative Holm with m = 6; surviving requires P6 <= 0.0083.
- **Next, D26 (statistics):** design + label-free simulation + gate + (if GO) freeze. NO real labels.
