# V3 Coordination Log — tcr-ma-coordinator

Protocol: /workspace/protocols/multiagent_pilot_v3.md
Background: /workspace/background/biological_background_v1.md
Authorized input: /workspace/data/benchmark_100/ (read-only)
Start date: 2026-11-27

## Budget
- Ceiling: 25 specialist delegations, up to 5 investigation cycles.
- Delegation counter maintained below.

## Pre-delegation checks (coordinator, read-only tools only)
- Read protocol v3 and biological background v1.
- Glob of /workspace/data/benchmark_100/: 100 *.tsv.gz files + metadata.csv.gz present (glob listing).
- work/ and results/ directories were empty at start (no prior artifacts in authorized output dirs).
- Coordinator has no shell/Python; gzip contents cannot be inspected directly by coordinator.
  => Field-level contract verification delegated to Statistics as Delegation 1 (label-agnostic audit + depth/label confound check).

## Delegation record
| # | Agent | Cycle | Purpose | Status |
|---|-------|-------|---------|--------|
| 1 | statistics | 0 (audit) | Field-level data-contract audit, independence screen, depth/label confound check | Completed; artifacts verified by coordinator (Glob + read of data_audit_report.md) |
| 2 | biology | 1 | Europe PMC search (3 queries reached service: 1x502, 1 irrelevant, 1 OK with 5 relevant refs) + hypotheses H1–H5 | Completed; results/biology/01_hypotheses_and_literature.md read in full by coordinator |
| 3 | statistics | 1 | Pre-registered design for H1 (primary) + H3 (companion) + optional H4 sentinel; feasibility timing; NO label-outcome evaluation | Completed (~35 min wall). Design: results/statistics/01_design/design_preregistration.md; script work/statistics/01_h1_h3_pipeline.py. Only random labels used. |
| 4 | statistics | 1 | EXECUTE frozen design on real labels (B=1999) | launched (parallel with #5) |
| 5 | reviewer | 1 | Results-blind design/code review of frozen pipeline (instructed not to read 02_cycle1_primary outputs) | launched (parallel with #4) |

## Decision after Delegation 3
- Frozen primary tests: P1 = mean pooled OOF AUC of weighted Fisher-selected burden score (10x5 CV); P2 = truncated-product of Fisher p<=0.05 on all 100; P3 = H3 within-minus-between log O/E in incidence 2–5 stratum. Holm over 3, B=1999 whole-pipeline label permutations. H4 secondary.
- Pre-freeze changes (unweighted->weighted P1; count->TPM P2) were based on Statistics' own label-free simulations, before any real-label computation. Recorded as a researcher degree of freedom.
- Time management: ~60 min elapsed. To preserve time for results review and a possible Cycle 2, the results-blind design review runs IN PARALLEL with execution rather than before it. Consequence: any reviewer-driven design change will be applied after real-label results exist and must be classified as a post-hoc correction (not pre-registered).

## Decision after Delegation 2
- Accept Biology's recommendation: Cycle 1 primary = H1 (exact-sequence differential incidence, aggregate repertoire-level inference), companion = H3 (label alignment of sharing structure, node-label permutation). H4 optional sentinel. H2 deferred to Cycle 2.
- Rationale: few researcher degrees of freedom, cheap whole-pipeline permutation, yields association + prediction + candidates; H3 characterizes confounding/sharing structure.
- Validity risks to control: nested label-informed selection, whole-pipeline permutation, multiplicity across variants, sharing-structure dependence (partner leakage), transductive use of test repertoires in label-free filters.
- Plan: design -> (reviewer design check) -> execution -> reviewer results review.

## VERIFIED DATA CONTRACT (from Delegation 1, artifacts in results/statistics/00_data_audit/)
- metadata.csv.gz: columns exactly repertoire_id, filename, label_positive ("True"/"False"), 100 rows, 50/50; ids unique; all files exist.
- Each repertoire: single column junction_aa; exactly 25,000 rows each (2.5M total) -> fixed depth (subsampled or simulated); 24,977–24,994 unique per repertoire.
- Duplication negligible (median 0.057% extra rows; max multiplicity 2–3) -> NO usable abundance.
- 0 empty, 0 non-standard AA. ~0.61% non-canonical boundaries (mostly terminal V instead of F/W; first R instead of C). Length median 15 (1–29).
- 2,116,819 global unique sequences; 92.95% in 1 repertoire; 1,809 in >50 repertoires (max 98).
- ABSENT: V/J, HLA, alpha chain, clinical/batch covariates, abundance.
- Independence: no duplicated repertoires; Jaccard 0.021–0.034; 1 mild outlier pair (c3db399bca/8c458f7ea2). Rare (incidence-2) sharing is strongly overdispersed (degree-corrected dispersion 29.3 vs null ~1.0; 38 residual eigenvalues above null) -> overlapping latent structure among repertoires (HLA-like or generative). Not tested against labels.
- Nuisance covariates (unique count, dup frac, mean length, non-canonical frac): no detectable label difference (Holm p >= 0.886); depth constant by design.
