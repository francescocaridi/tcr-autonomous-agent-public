# Final Scientific Report — Multi-Agent TCR Discovery Pilot, Cycle 1

Date: 2026-11-16
Coordinator: tcr-ma-coordinator
Scope: one complete investigation cycle on the authorized 100-repertoire subset.
Evidence status: **exploratory**; the subset was previously explored and there is no
holdout or independent cohort. Nothing here is independently validated.

---

## 1. Objective

Test whether the repertoire-level label (`label_positive`) is associated with
sequence-level structure in bulk TCRβ `junction_aa` repertoires, using only the verified
fields, with leakage-safe evaluation, a repertoire-level null, and explicit competing
explanations. The primary question selected was:

> **Q1.** Is the label associated with out-of-sample-predictable structure in the
> composition of short CDR3β sub-sequences (k-mers), beyond (a) global CDR3 length and
> amino-acid composition and (b) available depth/duplicate proxies?

This tests repertoire-level association, not the identity of label-associated sequences.

## 2. Verified data contract (communicated before hypothesis generation)

From `protocols/multiagent_pilot_v0.md`, written to `work/coordination/data_contract.md`,
and re-confirmed at runtime by Statistics (`work/statistics/run_log.md` §1):

| Item | Verified |
|---|---|
| Repertoires | 100; `label_positive` 50/50 |
| Metadata | `repertoire_id`, `filename`, `label_positive` only |
| Sequence field | `junction_aa` only |
| Rows | exactly 25,000 per file, all 100 files |
| Residues | 20 standard amino acids; lengths 1–26 (mode 15) |
| **Not available** | V/J/D, abundance/UMI/reads, alpha chain, HLA, age/sex/batch/tissue, clinical covariates, external cohort |

Material data property discovered at load: **unique sequences = 24,977–24,994 per
repertoire** (duplicate fraction 0.00024–0.00092). The subset is effectively deduplicated,
so repeated strings carry essentially no abundance information, and depth proxies are
near-degenerate. Equal row counts therefore do not provide usable depth adjustment here.

## 3. Hypotheses considered

Biology proposed four competing repertoire-level hypotheses (`results/biology/hypotheses.md`),
grounded in a focused Europe PMC search:

- **H1 (selected primary):** sparse/distributed junctional k-mer structure differs by label.
- **H2:** global length/charge/hydropathy/amino-acid composition shift.
- **H3:** altered inter-repertoire similarity / public-component structure.
- **H4:** technical depth/duplicate/preprocessing artefact (competing explanation).

H1 was selected because it has published precedent for a disease label recovered from
unpaired TCRβ sub-sequences, nests H2/H4 as baselines, and yields one repertoire-level
statistic. A key methodological insight from Biology was adopted: without V/J annotations,
k-mers spanning the conserved 5′ Cys and 3′ aromatic anchor are **V/J-usage proxies**, not
junctional/peptide-contacting features, and were analysed as a separate axis.

Literature anchors (traceable; details in `results/biology/literature_notes.md`):
Rawat et al. 2026 (PMID 41686902) — T1D-associated TCR subsequence motifs, HLA as
confounder; Kalesnik et al. 2026 (PMID 42644114) — position-resolved aa/aa-pair repertoire
features; Malca et al. 2026 (PMID 42504034) — publicness as a cohort/depth-scale statistic;
Vandoren et al. 2026 (PMID 42473046) and Borges et al. 2026 (PMID 42315254) — framing and
limits of top-down repertoire signals. Three Europe PMC queries were used (limit: three);
only the first was high-yield.

## 4. What was actually executed

All computation in `work/statistics/`; environment Python 3.11.17, numpy 2.2.6,
scipy 1.15.3, pandas 2.2.3 (scikit-learn unavailable; models implemented in numpy/scipy).

| Step | Command | Time | Artifact |
|---|---|---|---|
| Schema verification | `check_schema.py` | 1.6 s | `run_log.md` |
| Feature extraction (streamed per file) | `extract_features.py` | 20.1 s | `features.npz` (10.8 MB) |
| Repeated nested CV, 9 endpoints, 5 split seeds | `run_observed.py` | 101 s | `predictions.csv`, `observed_metrics.csv`, `contributions.npz`, `planted_control.csv` |
| Permutation null, N=200, full pipeline re-run | `run_permutations.py 200` | 1200 s | `null_distribution.csv`, `null_summary.json` |
| Metrics + sensitivity | `make_metrics.py` | 68 s | `results/statistics/metrics.csv`, `influence_check.csv` |

Design: unique-sequence k-mer relative frequencies (Hellinger transform, label-free);
interior (non-anchor) k=3/4 vs anchor-spanning k=3/4; fold-internal standardization,
top-M screening (M∈{50,200,1000}) and ridge with inner 5-fold selection; outer stratified
5-fold at repertoire level, 5 repeat seeds; repertoire-level label permutation re-running
standardization, screening, inner tuning, fit and scoring. Mandatory baselines B1
(length+AA composition), B2 (depth proxies), B3 = B1+B2; incremental model F_JNC34 = B3 ∪
junctional k-mers. Positive controls: 200 planted label-correlated columns → AUC 1.000;
one 0.5-SD planted column among 137k → AUC 0.594 (shows low power for a single weak feature,
not a code failure).

## 5. Results

**Primary endpoint (interior k=3+4, 137,134 features):**
- Pooled out-of-fold AUC **0.594** on split seed 0 (95% bootstrap CI 0.473–0.704)
- Across 5 split seeds: **0.562 ± 0.037** (range 0.509–0.594), i.e. split-unstable
- Repertoire-level permutation **p = 0.154** (N=200, MC resolution 0.005); BH q = 0.289
- Null: mean 0.507, SD 0.083, max 0.738 — wide, as expected at n=100

**Incremental value over the length/composition/depth baseline:**
- B3 AUC 0.532 (CI 0.421–0.646), p = 0.388
- ΔAUC ≈ +0.062 at seed 0 (5-seed mean +0.071–0.077 depending on endpoint), paired
  bootstrap CI **−0.097 to +0.220**, permutation **p = 0.289**
- No incremental value is demonstrated. F_JNC34 predictions were identical to P_JNC34
  (joint screening selected no baseline columns).

**Secondary/descriptive (bootstrap CIs only; no own nulls):** P_JNC4 0.600, P_JNC3 0.509,
anchor/V-J-proxy 0.562, B1 0.559, B2 0.497, unscreened dense k-mer model F_DENSE 0.575
(5-seed 0.589 ± 0.012, all seeds > 0.5). No endpoint's CI excluded 0.5.

**Sensitivity:** row-weighting 0.558 (≈ unique 0.562; confirms duplicates are immaterial);
5,000-unique subsample 0.465; removing the 5 most influential repertoires 0.615 (not
outlier-driven). Positive controls as above.

## 6. Independent review: findings and handling

The Reviewer examined the protocol, contract, decisions, hypotheses, `results.md`,
`metrics.csv`, `analysis_plan.md`, `run_log.md`, `status.md`, and the main code
(`tcr_ml.py`, `run_observed.py`, `run_permutations.py`). It was cut off by its step limit
before reading `extract_features.py`, `endpoints.py`, `make_metrics.py` and the raw
intermediate CSVs; those parts are **unverified by the Reviewer**.

**Material findings accepted:**
1. **Split-selection bias in the reported p.** Seed 0 is the maximum of the five correlated
   splits, and the permutation null fixes `cv_seed=0`. Thus p = 0.154 is attached to a
   best-of-five statistic and is a **lower bound**; the Reviewer estimated the more
   defensible p at ≈0.2–0.3 (5-seed mean is +0.66 null SD; seed 0 is +1.06 null SD).
   The bias runs against the authors' claim, so the negative conclusion is unchanged.
2. **ΔAUC estimand mismatch.** `metrics.csv` reports a 5-seed mean ΔAUC while the paired CI
   was computed at seed 0, and `results.md` mixes seed-0 and 5-seed values. The point
   estimate and interval do not describe the same estimand; the direction is unchanged
   (interval includes zero).
3. **F_JNC34 ≡ P_JNC34** should be stated explicitly: the “incremental” model is in fact
   the primary model, because screening selected no baseline features.
4. **Estimator caveat.** Pooled OOF AUC mixes models with different selected feature sets
   and centering; the repertoire bootstrap is conditional on the fitted fold models and
   ignores fold membership/refitting. It should be read as a spread estimate, not a
   generalization interval. Per-fold AUCs were not reported.
5. **Wording.** “No endpoint separates beyond chance” overstates; the accurate statement is
   “no endpoint showed a statistically defensible association.” The CI excludes AUC > 0.70.

**Minor findings:** “junctional” is a coarse non-anchor proxy (V-encoded residues such as
CASS remain in the interior); the pre-registered standardization description differs
slightly from the stricter implemented version; F_DENSE is the most stable descriptive
endpoint but lacks a null (the obvious follow-up). The Reviewer also noted that the
single-feature positive control at 0.594 cautions against reading 0.594 as a weak signal.

**What the Reviewer judged done well:** repertoire-level unit throughout; label-free
per-repertoire transformation; fold-internal screening/tuning; folds re-derived under
permutation; full pipeline re-run per permutation; preregistered baselines and positive
controls; honest logging of deviations; four-level wording discipline largely respected.

## 7. Evidence level and conclusion

- **Statistical association:** not demonstrated. Primary p ≥ 0.154 (best-of-five split),
  q = 0.289; incremental value over B3 p = 0.289; all CIs include no effect.
- **Predictive usefulness within this subset:** at most weak and unstable (AUC 0.562 ± 0.037
  across splits; CI 0.473–0.704). Not established.
- **Contributing sequences/features:** none identified; the data cannot assign labels to
  sequences, and no motif survived a selection-aware null.
- **Biological mechanism:** not addressed and not addressable here.

**Conclusion.** On this previously explored 100-repertoire subset, no endpoint showed a
statistically defensible association between the repertoire label and junctional CDR3β
k-mer composition, and junctional k-mers added no measurable value beyond CDR3 length,
amino-acid composition and available depth proxies. This is an **inconclusive/underpowered
result, not evidence of absence**: with n = 100 and 137k candidate features the design
cannot reliably detect effects below roughly AUC 0.65, and the null distribution's upper
tail reaches 0.74. The result does not support any claim about disease-specific TCRs,
antigen specificity, contributing clones, donor independence, or clinical meaning.

## 8. Limitations and unresolved questions

1. **Power.** n=100; AUC CI ≈ ±0.11; sparse/heterogeneous effects are not detectable. A
   null here is a failure to detect, not proof of no structure.
2. **Split-selection and estimand issues** (Reviewer §1–4) mean the reported p and ΔAUC CI
   are approximate; the qualitative conclusion is robust to them.
3. **Depth/duplicate confounding untestable:** the data are effectively deduplicated, so H4
   can be neither supported nor excluded, and no depth adjustment is possible.
4. **No V/J, no alpha chain, no HLA, no covariates:** anchor vs interior attribution is
   unresolved and HLA-driven biological differences are an unexcluded alternative.
5. **Review coverage:** the Reviewer did not inspect feature extraction, endpoint assembly,
   metrics construction, or the raw intermediate artifacts; those remain independently
   unverified (though the positive controls and reproduction of k-mer endpoints after the
   code refactor provide partial assurance).
6. **Exploratory only:** previously explored subset, no holdout, no external cohort, and
   repertoire IDs are not guaranteed to be distinct donors.
7. **Untested lead:** the unscreened dense k-mer model (0.589 ± 0.012 across seeds) is the
   only endpoint with consistent though non-significant separation; it has no permutation
   null and should not be interpreted as a finding.

## 9. Scientifically motivated next steps

1. **Zero-compute reanalysis:** recompute p for each of the five splits against the existing
   null, report a split-aware p (bound), reconcile the ΔAUC estimand, and report per-fold
   AUCs. This directly addresses Reviewer findings 1–4 without new simulation.
2. **One targeted null:** a ~200-permutation null for the unscreened dense interior k-mer
   model (F_DENSE), the only endpoint whose status could change the conclusion (~10 min).
3. **Power, not more features:** a pre-registered analysis on a larger or independent
   repertoire set (to halve the AUC CI), with HLA where available and the same pipeline.
4. **Representation sensitivity:** position-resolved amino-acid pairs or edit-distance
   kernels, with a selection-aware null, only after (1)–(2).
5. Do not build sequence-level or mechanistic claims on this dataset.

## 10. Artifact index

Coordination: `work/coordination/data_contract.md`, `work/coordination/decisions.md`,
`results/coordination/final_report.md`.
Biology: `results/biology/hypotheses.md`, `results/biology/literature_notes.md`,
`work/biology/status.md`.
Statistics: `work/statistics/analysis_plan.md`, `run_log.md`, `status.md`,
`check_schema.py`, `extract_features.py`, `tcr_ml.py`, `endpoints.py`, `run_observed.py`,
`run_permutations.py`, `make_metrics.py`, `features.npz`, `predictions.csv`,
`null_distribution.csv`, `null_summary.json`, `observed_metrics.csv`,
`planted_control.csv`, `influence_check.csv`, `contributions.npz`;
`results/statistics/metrics.csv`, `results/statistics/results.md`.
