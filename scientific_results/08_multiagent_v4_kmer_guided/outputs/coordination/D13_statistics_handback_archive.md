# D13 Statistics handback (archived verbatim by Coordinator, run 20261211T105908Z_ma_scientific_1337)
# Status at archive time: COMPLETED per specialist; UNREVIEWED. Coordinator verification notes appended in state file.

## D13 (H7 rare-motif triage): hand-back to the Coordinator

**Bottom line:** the evidence does not support D09's stable rare T1D-enriched 4-mers as motif-level associations. It points to two things together: selection from the noise tail of about 79k candidate motifs, plus a sample-level effect tied to sequencing depth. Technical sharing (contamination) and public junctions are strongly disfavoured. Structural convergence (iv) is not supported as a specific finding. All of this is hypothesis-generating on the discovery set and unreviewed.

### Execution status (all steps completed, exit status 0, outputs verified)
| Step | When (UTC) | Status |
|---|---|---|
| Label-free prep (`d13_labelfree_prep.py`) | 11:13:41–11:13:46 | Completed. Recomputed D09 ≥50% stable-set counts 45/26/42/28, matching D09's summary |
| Raw-pass timing | 11:14:33 | Completed, label-free |
| **Frozen plan** | **11:15:51** | Written before any new real-label computation |
| **First real-label computation (scan)** | **11:17:22** | Completed in 114 s |
| Full raw pass (label-free) | 11:19:54–11:23:10 | Completed: 908 files, 2,151,619 motif occurrences in 1,764,364 carrying junctions, 0 count mismatches vs D02 |
| Characterisation O1–O8 | 11:25:55–11:26:29 | Completed (O5 as frozen is uninterpretable; see deviations) |
| Post-hoc diagnostics (addendum written before each block) | 11:28:25–11:30:45 | Completed; labelled exploratory |
| Independent check of the scan statistic | 11:31 | Passed: per-stratum loop matches scan Z to <1e-14 and adjusted p exactly |

Total wall time was about 22 min, with 1 BLAS thread and peak memory 1.8 GB. Nothing is left running.

### Design (frozen)
- **Unit:** the repertoire (298 T1D / 610 negatives).
- **Characterisation set (CS):** D09 motifs selected in at least 50% of fold sets (pipeline B0 or B0HX). That gives 70 T1D-enriched and 47 T1D-depleted motifs. The primary set is the 30 rare enriched ones (each carried by 19–90 repertoires).
- **Primary scan (S-A):** a stratified carriage test (present/absent per repertoire) over all 78,927 candidate 4-mers. Strata are age band × sex × depth tertile; 10,000 within-stratum label permutations; family-wise error control over the whole candidate space (maxT). Because it covers the full space D09 selected from, it accounts for D09's adaptive selection.
- **S-B (secondary):** the same, with strata also split by a label-free rare-sequence richness score.
- **Reference sets:** R1: 20 random motifs per CS motif, matched on number of carriers. R0: 3,000 random rare motifs. R2: the T1D-depleted CS motifs. R3: top motifs selected under 200 permuted label sets, evaluated with those permuted labels.

### Key results
1. **No individual motif is significant.** No motif reaches family-wise p ≤ 0.05 in S-A or S-B. The largest real |Z| is 4.50 (HVVW, family-wise p 0.36), below the null 95th percentile of 4.95 (S-B: 4.32 vs 4.91). The 30 rare CS motifs have Z between 2.09 and 4.50.
2. **Selection reproduces the enrichment.** The top-30 rare motifs by real Z are 2.58× more often carried in T1D than in negatives. Top-30 sets selected under permuted labels give 2.57× (95th percentile 2.78). The D09 set itself gives 2.79×.
3. **No small group of "super-carrier" repertoires.** Carrier sets are largely disjoint: mean Jaccard 0.033, maximum 0.11, no pair ≥0.2, and no shared junctions between motifs. Carriage is spread across 274/298 T1D and 366/610 negatives, and the top 10 T1D repertoires account for only 8.6% of T1D carriage. Overlap is higher than random matched motifs (R1 Jaccard 0.026) but the same as null-selected sets (R3 0.034, 5–95% range 0.030–0.039). So the apparent concentration comes from selection itself.
   - The identical carrier counts Biology flagged are coincidences: PMKW/HDFE share 0 carriers; AVWY/DTWV have Jaccard 0.14 and no shared junction.
4. **No sign of technical sharing or public junctions.** Each carrier has its own distinct junction (distinct junctions per carrier ≈1.03; median share of carriers via an exactly shared junction = 0). At most 5 repertoires share any one carrying junction. Contamination signatures (one high-templates copy, others at 1): zero.
   - V-gene diversity matches random rare motifs (16 vs 15.75 V families per motif).
   - Carrying junctions are slightly longer than R1's (16.5 vs 16.2 aa), the opposite of what high-generation-probability junctions would show.
   - Only 3 of 411,778 repertoire pairs show excess rare-junction sharing (Bonferroni), and none of the 41 pairs that share a CS-carrying junction is among them.
5. **The sample-level effect is depth.** Under S-A, the average Z over rare motifs is shifted upward (0.077, p = 0.021; all motifs 0.142, p = 0.007). The richness split in S-B barely changes this (15% attenuation, p = 0.037). With depth deciles instead of tertiles (post-hoc), the shift disappears (0.019, p = 0.48). This fits D09's finding that the burden signal vanished after depth thinning.
   - Among negatives, how strongly CS carriage tracks richness, age or depth is within the R3 null range.
6. **A weak, diffuse excess of T1D-enriched motifs remains (post-hoc).** With depth deciles, 156 motifs have Z ≥ 3 vs 114 expected (p = 0.011), and 15 vs 8.3 rare motifs reach Z ≥ 3.5 (p = 0.031). At Z ≥ 4 the excess is gone (p = 0.30), and there is no excess of depleted motifs. This cannot be attributed to any individual motif, and HLA was not in the strata.
7. **HVVW is the only candidate worth naming.** It is carried by 25/298 T1D vs 8/610 negatives (CTRL 2/131, FDR 6/433, SDR 0/46).
   - Its carriage is structurally diverse: 36 distinct junctions, 16 V families, 11 J genes, 33/36 junctions with templates = 1.
   - Family-wise p is 0.36 in the primary scan and 0.083 with depth deciles (post-hoc).
   - Its carriers lean toward DR3/DQ2 (odds ratios about 2.8–3.0 among both negatives and T1D, with only 5 of 8 negative carriers involved). Adding DR3/DR4 strata lowers its Z from 4.83 to 3.38. That p (0.0015) is unadjusted and the motif was chosen post hoc.
8. **Pooled CS carriage is not HLA-associated among negatives** (odds ratios 0.83–1.30, all p > 0.27). Its pooled Z of 8.47 is inflated by selection and is not evidence.

### Verdict on (i)–(iv)
- **(i) Multiple independent motif-level associations:** not supported at family-wise level (the frozen primary). This is only moderately strong because power is limited: a motif needs |Z| ≈ 4.9 to pass. The diffuse residual excess means many weak associations cannot be excluded.
- **(ii) Sample-level property:** the "small label-correlated set of repertoires" form is strongly disfavoured. A depth-driven shift is moderately supported (post-hoc), and on that evidence it is the best explanation for D09's burden signal.
- **(iii) Contamination or public/high-generation-probability junctions:** strongly disfavoured (descriptive evidence, but unambiguous).
- **(iv) Structural convergence:** not supported as a specific finding. Structural diversity is the default for random rare 4-mers too (R1), so it does not discriminate. No motif-level association survives multiplicity. HVVW is the only candidate, possibly linked to the DR3-DQ2 haplotype.

### Deviations from the frozen plan
- **O5 (pairwise sharing):** the frozen robust-z statistic degenerated on mostly-zero counts (84k "outlier" pairs), so `D13_pairwise_sharing_outliers.tsv` should not be interpreted. It is replaced by the post-hoc Poisson version (PH3). R1 carrier pairs in O5 used 5 replicate sets.
- **HLA sensitivity:** with no significant motifs, only the pooled row was computed, as the plan specified.
- **O6:** carrier-vs-non-carrier comparisons are undefined for the full 70-motif enriched set because every repertoire carries at least one; only the Spearman results are usable there.
- **Post-hoc analyses:** PH1–PH6 per `D13_plan_addendum_posthoc.md`. Two addendum blocks were each written before their run.

### Limitations
- The permutation null assumes repertoires are exchangeable within strata. Without family IDs, relatedness is only proxied (carriers sharing one of the 19 HLA-identical components: 1 observed vs 2.0 expected).
- HLA is not in the scan strata.
- No nucleotide sequences or generation-probability model, so "public" is judged only from exact amino-acid identity, V/J and length.
- The maxT test mixes discrete statistics; it remains valid but most of its power goes to the rarest motifs.
- D09 selected motifs with a log-rate partial correlation, while R3 uses the stratified carriage Z, so R3 is an approximate match for the D09 set.
- This is the same discovery set analysed again, and none of it is reviewed yet.
- Under no outcome are T1D-specific, antigen-specific or autoreactive claims warranted.

### Proposed next step
Close the rare-motif identification thread; further motif-level refinement here has low value. The one cheap open question is whether the residual T1D-enriched tail (and HVVW) is linked to HLA. That could be checked by recomputing the depth-decile tail counts with DR3/DR4 or haplotype strata (about 1 min), coordinated with D14's H8/H9. HVVW may be mentioned only as a candidate sequence feature, with absolute counts and both p-values. For review, ask the Reviewer to check maxT validity with discrete statistics, the exchangeability assumption, and the post-hoc labelling.

### Files
Results (/workspace/results/statistics/): D13_frozen_plan.md, D13_plan_addendum_posthoc.md, D13_scan_results.json,
D13_scan_top_motifs.tsv, D13_characterisation.json, D13_CS_motif_profiles.tsv, D13_posthoc_results.json, D13_posthoc2_results.json,
D13_pairwise_sharing_poisson_top.tsv, D13_pairwise_sharing_outliers.tsv (frozen O5 output; not interpretable), D13_verify.json.
Code/intermediates (/workspace/work/statistics/): d13_labelfree_prep.py, d13_rawpass.py, d13_scan.py, d13_characterise.py,
d13_posthoc.py, d13_posthoc2.py, d13_verify.py; d13_prep.npz, d13_scan_arrays.npz, d13_junctions.npz, d13_extra_targets.npy;
d13_prep_log.json, d13_rawpass_full.json, d13_rawpass_timing.json.
Seeds: 2026121301 reference sampling; 2026121310/2026121311 S-A/S-B permutations; 2026121312 richness label test; 2026121313
HLA-strata permutations; 2026121320 depth-decile permutations; 2026121321 HVVW HLA-strata permutations; 777 synthetic timing labels.
No data or results were sent to any external service.
