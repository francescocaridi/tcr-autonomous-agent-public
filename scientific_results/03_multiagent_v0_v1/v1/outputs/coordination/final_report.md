# Final report – multi-agent TCR pilot (AIRR-ML-25 Experiment 0.2 subset)

All findings are exploratory: the subset was explored in earlier runs, so none of this is independent validation.

## Delegations (6 of 6 used)
1. Biology: hypotheses in `results/biology/hypotheses.md`. The Europe PMC search was **denied by the permission system**, so no literature was retrieved. Its named references (Emerson 2017, ALICE/TCRNET, GLIPH/GIANA) are unverified leads from memory.
2. Statistics: H3 diagnostics and H1 nested CV. Pure-Python stdlib, since numpy/sklearn were unavailable.
3. Reviewer, first pass: no leakage and no label misalignment. One confirmed flaw: the observed AUC was a 3-repeat mean but the null used 1 repeat, which made p-values conservative. The reviewer judged "no signal" an overstatement.
4. Statistics, correction: partly completed (hit its step limit). Left H1 NP=20 and H2 NP=4.
5. Statistics, completion: H1 rerun with NP=2000 and a spike-in power analysis (10 reps). The H2 rerun and `FINAL_SUMMARY.md` did **not** complete.
6. Reviewer, re-review (static, read-only): H1 correction confirmed. H3 and H2 caveats noted.

## Analyses actually executed (artifacts in `results/statistics/`, code in `work/statistics/`)
- **H3 global diagnostics** (`h3_diagnostics.json`). Features: length distribution, unique fraction, CASS fraction, pairwise overlap. No feature separated the labels. Unique counts were 24,977–24,994 per repertoire, so there is no depth difference. No near-duplicate repertoires.
- **H3 overlap, within-label vs between-label** (`h3_overlap_corrected.json`, 10,000 permutations): difference +2.5 shared sequences on a mean of about 1,223, p=0.048 two-sided. Excluding the top 10 pairs, p=0.159. Size-normalised p=0.044. The effect is tiny, depends on a few pairs, and is not adjusted for multiple analyses.
- **H1 exact public-sequence enrichment** (`h1_matched_corrected_final.json`):
  - Candidates: 34,615 sequences present in at least 3 repertoires.
  - Method: in-fold Fisher selection, 5-fold CV repeated 3 times, matched null of 2000 label permutations that rerun the whole pipeline.
  - Results:

| K | Mean AUC | Matched p | Holm p |
|---|---|---|---|
| 10 (primary) | 0.593 | 0.079 | 0.24 |
| 50 | 0.557 | 0.162 | 0.32 |
| 200 | 0.515 | 0.382 | 0.38 |

  - The original result used the mismatched null and gave p=0.107 for K=10 (`h1_nested_cv.json`). The corrected result supersedes it.
  - Per-repeat AUC at K=10 ranged from 0.49 to 0.71.
- **Spike-in power:** a perfectly specific shared-sequence set was detectable at about 20% or higher case prevalence (power 1.0). At 10% it was 0 to 0.5, and at 5% it was 0. This is based on 10 replicates, so it is coarse.
- **H2 (3-mer burden):** **unresolved.** The only result (`h2_and_checks_corrected.json`) has NP=4 and a null mean of 0.41, which suggests a pooled-AUC artifact. The final run did not finish (`s6_final.log` is empty). No inference should be drawn from it.
- **Grouped-CV check** for the highest-overlap pair (7, 93): the results are unchanged in substance.

## Conclusion
- **Not detected:** exact public-sequence sharing did not give significant out-of-fold discrimination at n=100. It could detect only strong, specific, shared signal (at least about 10–20% case prevalence). Rarer or sparser signal, or similarity/motif-based signal, is **not excluded**. This is an inconclusive/negative result, not evidence of absence.
- **Borderline:** the overlap structure (p=0.048) is unadjusted and fragile.
- **Not claimed:** no contributing sequences were identified, and there is no mechanistic or biological interpretation. Confounding by HLA, donor, or batch could not be assessed, because those variables are unavailable.

## Review status
- **Analysis:** complete for H3 and H1; incomplete for H2.
- **Review coverage:** static only. The reviewer ran no code. The H3 script, `data.pkl` provenance and the loader were not independently verified.
- **Corrected and verified:** the H1 matched-null flaw (confirmed by the re-review).
- **Unresolved:** H2, the missing literature search, a missing `FINAL_SUMMARY.md`, a coarse power analysis, and an H3 script that was never reviewed.

## Next steps
Rerun H2 (similarity/k-mer) with a vectorised implementation and more permutations. Also try rarer-sequence or similarity-neighbourhood tests, and independently verify the literature leads. Confirmation needs a new cohort, since this subset has already been explored.
