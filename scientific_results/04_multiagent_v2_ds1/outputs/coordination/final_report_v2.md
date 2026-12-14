# V2 Final Scientific Report (Coordinator)

Data: /workspace/data/discovery_320/ only (320 repertoires, 160/160, junction_aa only; fixed 25,000 rows each).
Holdout and historical results were not accessed. 100 repertoires were explored previously, and their IDs are unavailable to us. Everything below is exploratory and is NOT independent validation.

## Budget
3 cycles of the 5 allowed were completed. 9 of 20 delegations were used:
- Biology x2
- Statistics x4
- Reviewer x3 (pre-execution design, cycle 1, cycles 2-3)

I stopped because no further discovery-data analysis could separate the cluster's origin or test it independently. The remaining checks need fresh data or an unverified tool (OLGA).

## Hypotheses and analyses executed (all confirmed by artifacts under /workspace/results/statistics/)
- **QC (passed):**
  - Fixed depth, so there is no depth confound: unique count AUC 0.458, p=0.19.
  - No exact-duplicate repertoires; max pairwise Jaccard 0.034.
  - Pairwise sharing is dominated (95%) by about 4,240 sequences found in at least 20 repertoires.
  - Those sequences are label-balanced (carriage AUC 0.488).
  - Mean pairwise shared fraction is 4.87%. The earlier "5.6%" figure is unverified and superseded.
- **Cycle 1** (design_v2_rev1.md; Reviewer-corrected design; r1_*.json):
  - H-A, exact public sequences with a Tarone filter: AUC 0.500, p=0.906.
  - H-B, 3-mer frequencies: AUC 0.500, p=0.856.
  - H-S, composition/length: AUC 0.475, p=0.70.
  - The test is low-sensitivity. About 85% of the permutation null sits at exactly AUC 0.5 (nothing selected).
  - Valid wording: no strongly one-sided public sequence carried by at least 16-17 repertoires, and no 3-mer frequency shift detectable at BH q<0.10. This is not evidence of absence.
  - Corrections made after review (r1_corrections.md, r1c_*): NaN bug fixed, manual fold recomputation matched the pipeline exactly, expectation recomputed by permutation. H-B was not manually recomputed. These corrections were reviewed in the cycle 2-3 review.
- **Cycle 2** (design_v2_rev2.md, pre-registered; r2_*.json). All three pre-registered primary tests are null:
  - F1, exact sequences with k≥8: p=0.36.
  - F2, lenient in-fold CV: AUC 0.494, p=0.56.
  - F3, Hamming-1 clusters, count statistic: p=0.68.
- **Post-hoc finding in F3:**
  - One cluster of 38 same-length (18-aa) variants is carried by 53 repertoires: 47 positive, 6 negative (OR about 10.7).
  - It was found by the descriptive min-p and higher-criticism statistics, not the pre-registered count statistic.
  - Permutation max-statistic p < 5e-4 (floor at B=2000). Bonferroni bound over 5,178 clusters is at most about 1.4e-6, and at most about 1e-5 across all roughly 43,000 tests in cycles 1-3.
  - No individual member is carried by more than 3 repertoires, so exact-sequence tests cannot see it.
  - Without this cluster, F3 is null (p=0.72-0.74).
- **Cycle 3** (design_v2_rev3.md; r3_*.json):
  - The in-fold selection test selected the same cluster in 25 of 25 fold fits. It is a re-expression of the full-data result, NOT independent replication. Do not cite "25/25" as evidence.
  - Anatomy:
    - Star topology around CASSLALDPTKSSYEQYF, which is carried by only 1 repertoire; 35 of the other 37 members are one substitution from it.
    - Substitutions cover 15 of 18 positions, including the germline-encoded V-end and J-end.
    - Carriers hold about 1.1 members each.
    - Carriers are no more similar to one another than random repertoires on other sequences.
    - n_unique is nearly constant, so the depth/size robustness is largely vacuous.
  - No other cluster stands out: FWER p about 0.93 after removing the top cluster.

## Reviewer findings
- The pre-execution review caught real design flaws: H-A and H-B were underpowered or saturated, an H3 claim was unsupported, and the null check was mis-specified. All were corrected before execution.
- The review of cycles 2-3 found no critical errors. It required these wording changes, adopted here:
  - report p as < 5e-4, not = 5e-4
  - no replication claim
  - the stratified permutation is nearly redundant
  - Biology's Pgen "consistent" row is downgraded
  - the by-eye single-nucleotide-accessibility claim is dropped
  - the recalled literature stays marked as unverified
- These cycle-2/3 wording corrections are incorporated in this report. They have not been re-reviewed.
- The Reviewer did not independently reproduce computations. It could not read gzip data or metadata.

## What may and may not be claimed
- **Supported:**
  - The pre-registered primary tests are null.
  - One Hamming-1 cluster has a very strong, post-hoc, unreplicated repertoire-level label association.
- **Not supported:**
  - Replication or validation.
  - Antigen specificity, HLA restriction, or a disease mechanism.
  - That the cluster is synthetic, implanted or an artifact.
  - Robustness to donor, batch, cohort or HLA confounding.
  - That Pgen explains it.
  - FWER control across the whole investigation, given the unquantified earlier exploration of 100 repertoires.
- The star topology is descriptively compatible with a seed plus point variants, which could be a technical, dataset-construction or biological origin. The data cannot say which.

## Literature
- Retrieved via Europe PMC (abstracts only): Malca et al. 2026 (PMID 42504034) and a few others used for background.
- Offline papers were not consulted.
- References recalled from memory (Murugan, OLGA, GLIPH, TCRdist, MiXCR, etc.) are unverified.
- Literature does not establish anything about this dataset.

## Limitations and unresolved questions
- Origin of the cluster: Pgen, sequencing or PCR error, dataset construction, or biology.
- Prior exploration of 100 repertoires, which cannot be separated.
- No donor, HLA or batch information.
- Cycle-1 and cycle-2 nulls are sensitive only to signals with at least 8-17 carriers or to strong, prevalent effects.
- The H-B manual recomputation was not done.

## Next steps (scientifically motivated)
1. Pre-specify the rule "carries any Hamming-1 neighbour of the 38-sequence set" as one fixed hypothesis. Test it once on data not used here. This is the only valid confirmation, and it is outside what this run was authorized to do.
2. Run a label-free OLGA generation-probability neighbourhood-degree comparison for the seed sequence, if the tool is available. This is the only analysis in hand that could separate recombination-derived neighbours from point-mutation structure.
3. Compare the shapes of the other large clusters, star versus chain, for context.
4. Obtain provenance (donor, batch, source) metadata to assess confounding.
