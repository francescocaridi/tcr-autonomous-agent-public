# Shared analysis brief for D3 (cycle 1) and D4 (cycle 2) - Coordinator

Requirements (scaffolding for validity; methods remain the specialist's choice):

1. FROZEN PLAN FIRST. Before computing any real-label outcome statistic, write a
   plan file (hypotheses, statistical unit, representation, evaluation /
   inference method, covariates, multiplicity control, decision criteria for
   "supports / weakens / inconclusive", sensitivity analyses, feasibility
   estimate, seeds). Record a timestamp line. Do not edit it after seeing
   real-label results; record deviations in a separate deviations section of
   the results file.

2. SHARED FOLDS (if any cross-validated evaluation is used), for comparability
   across representations and with the other parallel analysis:
   - order repertoires as rows of /workspace/data/ds8/metadata.csv;
   - y = label_positive; groups = one group per repertoire, EXCEPT the three
     anomalous pairs in the first three data rows of
     /workspace/results/statistics/c1_relatedness_top_pairs.tsv (each pair
     shares a group);
   - sklearn.model_selection.StratifiedGroupKFold(n_splits=5, shuffle=True,
     random_state=20261205).
   Save your fold assignment to your own prefixed file and, if the other
   analysis' fold file exists (results/statistics/c1x_folds.tsv or
   results/statistics/c2_folds.tsv), verify identity and report it.
   Any repeated CV / additional seeds are your choice.

3. LEAKAGE. study_group_description must never be a feature. Any label-aware
   step (feature selection, enrichment testing, tuning, scaling fitted on
   data) must be fitted inside training folds only. Transductive quantities
   (e.g. c1_repertoire_sharing_TRANSDUCTIVE.tsv) must not be model inputs
   unless recomputed per fold.

4. CONFOUNDING (from audit results/statistics/c1_data_audit.md). Age (age-only
   AUC ~0.71), HLA risk markers, sex, repertoire size/templates, and the
   128-repertoire putative processing batch differ by label or group. Report
   covariate-only baselines and the incremental contribution of TCR features
   over covariates on identical folds, plus marginal (unadjusted) results.
   Both marginal and covariate-conditional associations are legitimate
   targets; report both and label them. HLA: 44 repertoires have all HLA
   fields empty; do not silently impute - document handling (e.g. missingness
   indicator, complete-case sensitivity).

5. NEGATIVE-CLASS DECOMPOSITION. Study group may be used ONLY to define
   descriptive/sensitivity subsets (e.g. T1D vs CTRL, T1D vs FDR) or to
   display the CTRL/SDR/FDR/T1D gradient - never as a predictor. Note that
   T1D vs CTRL has only 131 controls with very different age.

6. DEPENDENCE. Family structure is unrecoverable; donors may be related.
   State the independence assumptions of each inferential procedure and its
   limitation. Keep the anomalous pairs together; consider a sensitivity
   analysis dropping one member of each pair.

7. MULTIPLICITY. Control multiplicity for families of tests (state the
   family and method). Distinguish exploratory/hypothesis-generating results
   from confirmatory claims. Internal CV on the discovery data is NOT
   independent validation.

8. FEASIBILITY. 9 GB RAM (/workspace is RAM-backed: keep disk caches modest),
   2 CPU cores, another heavy analysis may be running in parallel on the other
   core. Time a representative unit before full runs. Target total compute
   < ~40 min. Checkpoint intermediates. Run in the foreground; never leave a
   job running when you return. Report incomplete runs as incomplete.

9. REPORTING. Results markdown (< ~250 lines) with: executed vs planned,
   exit status, all key numbers with uncertainty (CIs / fold SDs / permutation
   null), deviations, limitations; plus machine-readable TSV/JSON outputs.
