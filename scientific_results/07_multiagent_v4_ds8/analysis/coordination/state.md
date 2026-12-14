# V4 DS8 coordination state record

Budget: <=35 specialist delegations, <=5 cycles, ~180 min wall-clock.
Real-label analyses performed so far: NONE (as of session start).
Session 1 start: fresh investigation; no prior artifacts in work/ or results/.

## Coordinator decisions
- C0: Read protocol. Spot-inspected metadata.csv and one TSV; wrote
  work/coordination/data_contract_brief.md. Plan cycle 1 = parallel
  Biology hypothesis/literature (D1) + Statistics data audit with no
  label-outcome modelling beyond descriptive covariate tables (D2), then
  design + execution of first exploratory analyses.

## Delegation log
- D1 (Biology) | cycle 1 | remaining before dispatch: 35 | Objective: literature
  (Europe PMC <=3 queries + offline papers as useful) and distinct, testable
  hypotheses for T1D-associated TCRb structure; deliverable
  results/biology/c1_hypotheses.md. STATUS: dispatched.
- D2 (Statistics) | cycle 1 | remaining before dispatch: 34 | Objective: dataset-wide
  data audit (fields, formats, missingness, covariates by group, repertoire
  size/templates, V/J annotation, HLA encoding, feasibility timing); no
  predictive/real-label outcome modelling. Deliverable
  results/statistics/c1_data_audit.md. STATUS: dispatched (parallel with D1).
- D1 RESULT: completed. results/biology/c1_hypotheses.md, work/biology/c1_literature_log.md.
  Europe PMC worked (3 queries; tool returns 5 records/query). Hypotheses H1 CDR3
  length/composition (prior: Gomez-Tourino 2017 PMID 29176645 shorter CDR3b in T1D),
  H2 V/J usage, H3 HLA-conditional added information, H4 public/convergent
  clonotypes (costly), H5 negative-class gradient (interpretive). Biology flagged
  Rawat et al. 2026 Sci Adv (PMID 41686902) as a possible source-cohort paper;
  abstract only, NOT used. COORDINATOR DECISION: it must not be used as prior
  calibration or validation for DS8 findings; no specialist should consult it further.
- D2 RESULT: completed (scripts exit cleanly; logs in work/statistics/). Key: age
  strongly confounded (T1D median 16.8 vs 31.6 y; age-only AUC ~0.71); HLA risk
  markers strongly differ (DR3/DR4 0.27 vs 0.06; DQB1*06:02 0.03 vs 0.20); T1D
  repertoires larger (SMD +0.38); sex 50.7% vs 61.7% F; 44 repertoires HLA fully
  empty; 3 anomalous high-sharing pairs (T1D-T1D HLA-identical; FDR-T1D; FDR-FDR)
  -> keep together in folds; 128-repertoire putative processing batch (~2.5%
  junctions not ending F/W; not label-associated, enriched in SDR). Family
  structure not recoverable. 51.9M distinct junctions; full pass ~8.5 min; 9 GB RAM,
  2 cores. Real-label outcome analyses: still NONE (descriptive covariate tables only).

## Coordinator decision C1 (after D1, D2)
- Breadth-first per 5.1: run two distinct hypothesis families in parallel on
  separate CPU cores: D3 = repertoire-level summary/gene-usage representations
  (H1, H2, H3, H5 layer) [cycle 1]; D4 = public/convergent sequence incidence
  (H4) [cycle 2]. Rationale: H4 design depends on confounders already
  characterised by audit (age, HLA, depth, batch, pairs), not on H1-H3 outcomes;
  parallel execution saves wall-clock for review/correction. Shared fold rule
  specified by Coordinator for comparability (evaluation scaffolding only).
  No pre-review (design risks are known and explicitly addressed in the brief;
  review budget preserved for actual results).
- D3 (Statistics) | cycle 1 | remaining before dispatch: 33 | frozen plan then execution
  of H1/H2/H3/H5. Deliverable results/statistics/c1x_*. STATUS: dispatched.
- D4 (Statistics) | cycle 2 | remaining before dispatch: 32 | frozen plan then execution
  of H4. Deliverable results/statistics/c2_*. STATUS: dispatched (parallel with D3).
