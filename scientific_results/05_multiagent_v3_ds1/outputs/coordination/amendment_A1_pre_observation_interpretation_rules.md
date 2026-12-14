# Amendment A1 (coordinator): pre-observation interpretation rules and reporting additions

## Status
- This is a PRE-OBSERVATION amendment. It was written by the coordinator in the continuation run after the results-blind Reviewer assessment (Delegation 6, verdict GO) and before any real-label computation in this run.
- No real-label outcome existed or was visible when it was written. results/statistics/02_cycle1_primary/ was absent.
- It is NOT part of the original preregistration (results/statistics/01_design/design_preregistration.md). It is reported separately.
- Unchanged: the primary family {P1, P2, P3}, the statistics, variants, seeds, B = 1999, partner B = 99, Holm, and the frozen script work/statistics/01_h1_h3_pipeline.py.
- Basis: results/coordination/06_reviewer_results_blind_design_review.md (items C1-C5, S1-S7).

## A1.0 Execution parameters (fixed now)
- The frozen script is executed UNCHANGED with `--mode run --labels real`, B = 1999 and partner B = 99. No fallback to B = 999.
- `PYTHONHASHSEED=0` is set if the runtime allows (C4). It affects only float32 rounding and the ordering of tied candidates, not the design.
- B will NOT be increased after real-label results are seen.
- The checkpoint is not resumable (C5). If interrupted, the run is repeated from scratch with identical seeds, and the interruption is reported.

## A1.1 Interpretation rules (address S3, S4, S5, S2)
- **R1. Primary decisions use Holm-adjusted p on {P1, P2, P3} at FWER 0.05.** A raw p <= 0.05 that fails Holm is "nominal only" and is not reported as support.
- **R2. MC-borderline decisions.** If the Clopper-Pearson Monte Carlo 95% interval of a raw primary p contains the Holm step threshold that applies to it, the decision is labelled "MC-borderline". Neither B nor any analysis changes in response.
- **R3. Joint reading.** If P3 survives Holm (either sign), any H1 support must be framed as "possibly reflecting label-aligned population, batch or construction structure". It must not be framed as sparse disease-associated sequence signal.
- **R4. Anti-learning.** A small lower-tail P1 p (anti-learning diagnostic) is never support for H1. It is reported as an anomaly to investigate.
- **R5. Reading T.**
  - The sign and size of T are interpreted only together with the PP / NN / PN decomposition.
  - T < 0 is reported as "unexpected; possible construction or pairing effect". It is not presumed to be an artefact.
  - T > 0 may reflect either a diffuse rare label-associated signal or label-aligned population, batch or construction structure, and this data cannot separate the two.
- **R6. LOO_partner_label_auc_primary is transductive.** It is reported as an association statistic and never as predictive accuracy.
- **R7. Publicness.** A null publicness5 sentinel does NOT exclude a publicness-driven explanation of P1/P2. The S2 diagnostics (A1.2) must be reported alongside it.
- **R8. Operational definitions.** Statistics will define the following in a pre-observation file before execution:
  - "not confined to the public (training-incidence 41-80) stratum";
  - "material dependence on partner-specific sharing".
- **R9. Candidates.**
  - The candidate list is reported only with (a) the set-level permutation FDR estimate for the stable set and (b) incidence-matched label-free backgrounds (A1.2).
  - If neither P1 nor P2 survives Holm, the list is described as expected to be dominated by false positives and is not interpreted as signal.
- **R10. Scope.** All results are exploratory within a previously explored partition. They are not independent validation, and there is no claim of antigen specificity, mechanism or disease specificity.

## A1.2 Required reporting additions
These are computed post hoc from the saved frozen-run outputs and label-free data only. They go in a SEPARATE script and are clearly labelled as Amendment A1.
- **C1. Incidence-matched, label-free backgrounds for candidates:**
  - holder strong-pair fraction;
  - length distribution;
  - canonical rate.
- **C2. Correct MC interval for two-sided P3:** compute it on the smaller-tail exceedance count, then double and cap it.
- **C3. Set-level FDR estimate for the stable set:** mean(null stable total) / observed stable total, capped at 1. Also cap the per-grid fdr_hat at 1.
- **S2. Diagnostics** so that a null H4 is not over-read:
  - per-stratum class differences in repertoire publicness, with permutation reference;
  - the direction-specific AUCs;
  - the S+ / S- selected-set size asymmetry.
- **S1 (optional, Statistics' judgement on feasibility).** A class-matched random-removal control for the partner analysis. If done, it is declared before execution and labelled descriptive.
