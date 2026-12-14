# C5 results: family-level T1D association with age handled by design (+ DQ8-anchored secondary) (V4 DS8, cycle 5)

Status: COMPLETED. Every frozen analysis was executed: the primary, PC1, S1-S4, R2-R6, the HLA characterisation and
C5-2 steps A-D. The optional V display was also executed. One post hoc analysis (batch share) was added and is labelled
as such.
Frozen plan: /workspace/work/statistics/c5_plan_FROZEN.md. It records "frozen at 2026-12-06T02:02:00Z"; the file was
written at 02:02:57Z (mtime) and has not changed since.
Investigation 20261205T005502Z_ma_scientific_20929, continuation run 20261206T014503Z_ma_scientific_35916, delegation D19
(resumes D17). This is cycle 5 of 5.
Statistical unit: repertoire. Analysis set M0 = 898 repertoires (298 T1D / 600 negative). All results are exploratory
discovery-set evidence. No independent cohort exists. This is at least the sixth look at these data.

## 0. Summary of frozen readouts
| Readout | Result | Frozen category |
|---|---|---|
| **C5-1 primary**: N_up (z >= 3.719), burden-adjusted, cells = age stratum x burden half, B = 2000 | **294 vs null 255.4 [223, 289], p = 0.0150** | **SUPPORTED** (frozen rule p < 0.05) |
| Identification (two-sided maxT) | 0 FWER families. Top family z 5.53, adjusted p 0.102 | none identified |
| Qualifier S4 (HLA-conditional cells) | 279 vs 285.0 [246, 323], p 0.64 | "possibly HLA-mediated / not robust to HLA-risk stratification" |
| Qualifier S1 (pair-drop) | 298 vs 255.2, p 0.008 | robust to the 3 anomalous pairs |
| Qualifier S2 (128 batch-flagged repertoires excluded) | 262 vs 261.0 [229, 295], p 0.50 | not robust (but weakly informative; see 7) |
| PC1 DQB1*06:02, same design | N_up 1688 vs 1166.0, p 0.002; 12 FWER families | PASS |
| **C5-2 secondary**: DQ8-family load, T1D vs NEG within DQ8 carriers | z -0.73, two-sided p 0.46; CMH difference -0.14 families (approx. 95% [-0.50, +0.23]; mean load 2.45) | **NOT DETECTED** |
| PC-DQ8 (risk-side, label-free) | N_up 384 vs 165.5, p 0.002; 9 FWER families (8 up) | strong DQ8 structure exists |

My reading (section 14): the frozen rule gives SUPPORTED, but the evidence is weak and fragile.
- The excess is small: about +39 families above threshold, with a plug-in FDR of 0.87.
- No family is identified.
- The other thresholds and the dense statistic are not significant (p 0.06-0.27).
- The result does not survive the HLA-risk-stratified or batch-excluded variants, and the age-only variant gives p 0.17.
- Age stratification by design removes about 85% of the cycle-3 marginal excess.

## 1. Executed vs planned
| Step | Script / log | Status |
|---|---|---|
| Label-free cache listing (no labels) | c5r_inspect.py (stdout) | exit 0; written 02:00Z, before the freeze |
| Plan freeze | c5_plan_FROZEN.md | 02:02Z, before any real-label cycle-5 TCR statistic |
| Screen test: 2 chunks, timing, brute-force variance check | c5r_screen.py --test / c5r_screen_test.log | exit 0 at 02:04:48Z. It used real labels for verification only and printed only z-agreement and variance checks, no counts |
| Full screen: P, S1-S4, PC1, DQ8 over 1,729,964 FAM_CONV families | c5r_screen.py / c5r_screen.log | exit 0 in one uninterrupted run: "DONE screen 484s; nan z remaining (P_adj): 0; peak RSS 1073 MB" |
| Readouts, categories, maxT, balance, HLA characterisation, C5-2 | c5r_post.py / c5r_post.log | exit 0 |
| POST HOC batch share; planned V display (exact re-rarefaction scan) | c5r_posthoc.py / c5r_posthoc.log (plus a 25-repertoire timing test, c5r_posthoc_limit25.log) | exit 0, 124 s. The scan reproduced the cached occupancy sets for 120/120 families |

No computation was left running. Nothing inherited was modified; all new files use the prefixes c5r_ / c5_. The file
results/statistics/c5_axis_results.md was not written by me; it comes from the concurrent Statistics job.

## 2. Implementation checks
- **Brute force vs screen**: for 12 random families x 7 analyses x their statistics, I recomputed r_fi, T and the exact
  within-cell permutation variance directly in float64.
  - Max |dz| was at most 6e-7 and the variances agreed to 4 decimals. No CHECK FAIL line appeared.
  - The empirical permutation variance divided by the exact variance was 0.87-1.09, within Monte Carlo error.
- **Permutations**: labels are reordered within cells, so the label count of every cell is preserved. This was asserted:
  centred labels sum to 0 and the number of informative repertoires is constant across replicates.
- **Burden weights**: the D17 bin burdens reproduce c3r_burden_conv.npy (asserted).
- **Freeze ordering (UTC)**:
  - plan 02:02:57
  - c5r_screen.py written 02:04:30
  - test 02:04:48
  - full screen 02:05-02:13
  - post-processing 02:14:58

## 3. Design, positivity and balance (primary cells)
- M0 excludes 10 negatives outside the T1D age range [3.849, 64.474]. All 34 cells contain both labels, so all 298 T1D
  and 600 negatives are informative. Smallest cell: 7 repertoires (minimum 1 T1D, minimum 4 NEG).
- CMH-weighted within-cell differences (T1D - NEG):
  - age +0.028 y
  - female fraction -0.052
  - batch-flag fraction +0.005
  - log FAM_CONV burden +0.005
  - log10 rarefied unique rows +0.002

  Age, burden and diversity are well balanced by design. Sex is slightly imbalanced and was not adjusted.
- R6: the within-cell covariance between burden and label is not distinguishable from 0 (two-sided permutation p 0.30).
- M0 negatives by study group (DISPLAY only): CTRL 131, FDR 429, SDR 40. Per-cell group mix is in c5_cell_balance.tsv.
  Childhood cells contain FDR/SDR relatives almost exclusively.
- Informative repertoires per analysis:

| Analysis | Outcome-positive | Outcome-negative | Note |
|---|---|---|---|
| S1 | 297 | 598 | |
| S2 | 255 | 517 | |
| S3 | 298 | 600 | 17 cells |
| S4 | 289 | 575 | 44 of 51 cells informative |
| PC1 | 118 | 631 | 29 of 34 cells |
| DQ8 | 324 | 484 | |

## 4. Primary C5-1 readouts (FAM_CONV, B = 2000; p = (1 + #{null >= obs})/(B+1))
| t | N_up obs | null mean [2.5%, 97.5%] | p | N_dn obs | null | p |
|---|---|---|---|---|---|---|
| 3.090 | 2247 | 2211.1 | 0.266 | 735 | 702.9 | 0.151 |
| **3.719** | **294** | **255.4 [223, 289]** | **0.0150** | 41 | 33.9 [23, 46] | 0.139 |
| 4.265 | 35 | 30.4 | 0.219 | 2 | 1.8 | 0.541 |

- Mean z^2 1.0048 vs 0.9999, p 0.060. maxT 5.53 vs null 95th percentile 5.70 (global p 0.102); 0 FWER families.
- Plug-in FDR at 3.719: 255.4/294 = 0.87. The estimated excess is about 39 families; the null spread gives a plausible
  range of about 5-71 (observed minus the null 97.5% and 2.5% points).
- R5, unadjusted statistic on the same cells: 301 vs 255.1, p 0.019. The burden residualisation changes little because
  burden is already balanced by the cell design.
- **Frozen category: SUPPORTED** (p 0.0150 < 0.05). Qualifiers (frozen; reported, not part of the category):
  - HLA: S4 p 0.64, so "possibly HLA-mediated / not robust to HLA-risk stratification".
  - Pairs: S1 p 0.008, robust.
  - Batch: S2 p 0.50, not robust.
- No family is identified (FWER).

## 5. Decomposition of the cycle-3 marginal excess (N_up at 3.719; same FAM_CONV families)
| Design | Obs | Null mean | Excess | p |
|---|---|---|---|---|
| c3 H1-M marginal, no strata (cycle 3, B = 500) | 569 | 328.5 | +240 | 0.002 |
| S3_un: age strata only, unadjusted | 296 | 259.7 | +36 | 0.076 |
| S3_adj: age strata only, burden-adjusted | 279 | 259.8 | +19 | 0.172 |
| P_un: age x burden cells, unadjusted | 301 | 255.1 | +46 | 0.019 |
| **P_adj: primary** | 294 | 255.4 | +39 | 0.015 |

Observation: handling age by design removes about 85% of the marginal excess. Burden handling within age strata has a
small and inconsistent effect.

Interpretation (for review): the cycle-3 marginal excess was mainly an age effect. A small residual remains, and its
nominal significance depends on the cell design (p 0.015-0.17 across reasonable designs).

## 6. Positive control PC1 (DQB1*06:02 carriage, same cells and statistic, B = 500)
- N_up 1688 vs 1166.0 [1080, 1246], p 0.002.
- N_dn 12 vs 3.9, p 0.006.
- Mean z^2 p 0.002.
- maxT 8.44 vs 6.68: 12 FWER families, all up. **PASS.**

The design keeps sensitivity to a strong HLA-linked signal (118 carriers). It does not calibrate sensitivity to weaker
T1D effects.

## 7. Sensitivity analyses (B = 500; descriptive, no decision role)
| Analysis | N_up obs vs null [2.5, 97.5] | p_up | N_dn obs vs null | p_dn | maxT p / FWER |
|---|---|---|---|---|---|
| S1 pair-drop (n 895) | 298 vs 255.2 [223, 288] | 0.008 | 42 vs 33.6 | 0.090 | 0.074 / 0 |
| S2 batch-excluded (n 772) | 262 vs 261.0 [229, 295] | 0.503 | 34 vs 30.9 | 0.305 | 0.549 / 0 |
| S3 age-only, adjusted | 279 vs 259.8 [225, 294] | 0.172 | 39 vs 32.0 | 0.134 | 0.176 / 0 |
| S3 age-only, unadjusted | 296 vs 259.7 [216, 312] | 0.076 | 32 vs 32.0 | 0.491 | 0.164 / 0 |
| S4 age x DQ high-risk (n 864 informative) | 279 vs 285.0 [246, 323] | 0.639 | 48 vs 37.0 | 0.056 | 0.647 / 0 |

S2 is weakly informative:
- Removing 14% of repertoires should scale the z of a real effect by sqrt(772/898) = 0.93. The primary hits' median z
  falls from 3.91 to 3.63, which is exactly that factor (post hoc, section 10).
- A real excess of about 39 would therefore be expected to shrink to roughly +20 in S2. The observed +1, with a null SD
  of about 17, does not distinguish "no signal" from "halved signal".

S4 differs from the primary in several ways at once: HLA-risk cells, no burden halves, and 34 fewer informative
repertoires.

## 8. HLA characterisation of the primary up-hits (|H| = 294; descriptive)
Among M0 negatives with determinable status, I tested the burden-adjusted H-load against carriage, using exact
within-cell permutation z on the primary cells. Reference: the null hit-sets from replicates 1-20.

| Carriage | z (H) | Null hit-sets median [range] |
|---|---|---|
| DQ8 (DQB1*03:02) | 1.04 | 0.23 [-1.42, 1.31] |
| DQB1*02:01 | 0.54 | -0.01 [-2.70, 1.67] |
| DQB1*06:02 | 0.26 | 0.28 [-2.17, 1.80] |

- The hits carry no detectable DQ8/DQ2/DQ6.2 signature among negatives beyond what random hit-sets show.
- This conflicts in part with S4. HLA mediation is therefore unresolved; it is neither shown nor excluded.

## 9. Secondary C5-2 (DQ8-anchored)
- **Step A (PC-DQ8, T1D-label-free)**:
  - N_up 384 vs 165.5 [139, 192], p 0.002.
  - N_dn 61 vs 26.0, p 0.002.
  - maxT 7.89 vs 5.27: 9 FWER families (8 up, 1 down).
- **Step B**: there were 8 up-FWER families, fewer than 10, so the frozen fallback applied: S = the top 10 by z_DQ8,
  i.e. the 8 FWER families plus the next 2.
  - The frozen name "weak anchor" understates this set. The S families are DQ8-associated among NEGATIVES alone
    (median z 4.49), so they are not T1D-contaminated.
  - They are V-restricted: in 7/10 the top V call covers >= 90% of member rows, against 11/100 occupancy-matched
    baseline families. Mostly this is TRBV20, motif CSAR..(D)RG.YGYTF/YEQYF.
  - This is the HLA-restricted selection pattern also seen for PC1 in cycle 3.
- **Step C, within DQ8 carriers** (n 324: 146 T1D / 178 NEG, all informative; 17 age-stratum cells):
  - z -0.734 (permutation-SD z -0.732), two-sided p 0.460 (B = 20000).
  - CMH within-stratum difference in adjusted S-load: -0.136 families (raw count -0.136; mean count 2.45). Approximate
    95% interval [-0.50, +0.23], from the null SD: about -20% to +9% of the mean load.
  - **Category: NOT DETECTED.**
- **Step D**:
  - Non-carriers (n 484: 118 T1D / 366 NEG): z +0.62, p 0.54.
  - Interaction z_car - z_non -1.36, p 0.34. Carrier-specific: no.
  - Per-family within-carrier z for the 10 S families: minimum BH q 0.285; none below 0.1
    (c5_c52_families_EXPLORATORY.tsv).
- **Reading**: T1D and non-diabetic DQ8 carriers carry similar loads of DQ8-haplotype-associated public families. The
  bound rules out large differences (more than about +9% or less than about -20%) but not small ones.
  - Carrier negatives are mostly FDR relatives. Shared haplotypes and possible preclinical autoimmunity would bias toward
    attenuation.

## 10. POST HOC and descriptive additions (not in the frozen decision rules)
- **Batch share (POST HOC, prompted by S2)**:
  - Batch-flagged repertoires contribute 0.172 of the summed primary up-hit statistic. Their share of informative
    repertoires is 0.140.
  - Null hit-sets, computed under permuted labels, give a median of 0.134 [0.105, 0.179].
  - The observed share is at the top of the null range: a mild over-contribution, not dominance.
  - 125/294 hits keep z >= 3.719 in S2.
- **V display (planned, "if time permits")**: top-10 primary up families have a median top-V fraction of 0.22. This is
  similar to the occupancy-matched baseline (0.27, n = 100), and 1/10 reaches >= 0.9.
  - The exception is CAISESG.GSTEAFF: all 14 member rows are TRBV10-03.
  - The top T1D-enriched families therefore do not show the V-restricted pattern of the HLA-associated families (C5-2 S;
    cycle-3 PC1). This fits generation-driven or chance sharing rather than HLA-restricted selection; it is not proof.
- **D16 S2 cross-tab for CSAS.LNEKLFF**: 28 carriers (19 T1D / 9 NEG), only 4 of them batch-flagged.
  - Carriers with any family-level "TCRBV20" member row (rather than only gene-level "TCRBV20-01"): 8/19 T1D vs 7/9 NEG.
  - V-call resolution, a possible pipeline-version marker, is therefore unevenly distributed between T1D and NEG carriers
    of this family. Small numbers; descriptive only.
  - This family is again the top-ranked family (also the top H1-C family in cycle 3). That is not independent
    confirmation, because the data are the same.

## 11. Named families (EXPLORATORY, hypothesis-generating only; none FWER-identified)
Top primary up families:

| Family | Occupancy | z | maxT adj p | Carriers (DISPLAY) |
|---|---|---|---|---|
| CSAS.LNEKLFF | 28 | 5.53 | 0.10 | T1D 19/298; CTRL 2, FDR 7, SDR 0 |
| CASI.TGVNYGYTF | 14 | 5.22 | — | T1D 10; FDR 4 |
| CASRLAG.ETQYF | 397 | 4.99 | — | — (z_DQ8 3.65) |
| CASSF.RETGELFF | 58 | 4.98 | — | — |
| CAISESG.GSTEAFF | 14 | 4.76 | — | — (TRBV10-03) |

These are subject to winner's curse. The full list of 25 up and 25 down families is in
c5_top_families_EXPLORATORY.tsv.

## 12. Deviations and clarifications
1. C5-2 fallback: applied as frozen; 8 of the 10 S families are FWER-significant. The frozen label "weak anchor" is kept
   but is a misnomer here (section 9).
2. C5-2 interaction null: replicate b pairs the carrier stream (rng +5800) with the non-carrier stream (rng +5900). These
   are independent within-cell permutations of the two groups, as the plan describes. The plan named only +5900 for the
   interaction.
3. HLA characterisation (section 8) uses the exact permutation-moment z, read against null hit-sets. No permutation p
   was computed; this matches the plan's "descriptive".
4. The screen test run (2 chunks) used real labels for verification only; its counts were neither printed nor used.
5. Batch-share analysis: POST HOC, not in the plan.
6. The V display additionally covered the 10 C5-2 S families. This is planned in plan section 6 ("V display if time
   permits").

## 13. Limitations
- **Relatedness**: there are no family IDs. Childhood negatives are FDR/SDR relatives of probands and may share cells
  with their T1D relatives. Exchangeability within cells is assumed, not established. Only the 3 known pairs are
  addressed (S1).
- **Residual confounding**:
  - Age within 2-year bins (balanced: +0.03 y).
  - Sex (-5.2 percentage points female in T1D within cells; not adjusted).
  - Study-group mix (DISPLAY: siblings vs adult controls).
  - Batch (the S2 result is not robust).
- **Design flexibility and selection**: this is the sixth or later look. The cell scheme was my pre-specified choice;
  reasonable alternatives (S3) give p 0.076-0.17. One primary test was frozen, but a p of 0.015 on one of several
  defensible designs is weak evidence.
- **Representation**: single rarefaction draw (about 41.7M of 93.6M rows kept); V-agnostic Hamming-1 families with
  occupancy >= 10; no Pgen; templates are not treated as abundance.
- **HLA**: incomplete typing (undetermined statuses excluded, not imputed). DQ8 status implies DR4 linkage (the set is
  DQ8-haplotype-associated). DQ2.5 was not analysed because phase is unavailable.
- **Power**: the null count SD is about 17 at t = 3.719. Excesses below about 35 families are not reliably detectable. A
  null in S2/S4 is weakly informative.

## 14. Assessment (interpretation for Coordinator / Biology / Reviewer)
What the evidence shows:
- (i) The cycle-3 marginal family excess is largely (about 85%) an age effect. Within 2-year age strata, with burden
  balanced by design, the excess shrinks to about +39 families of 294 above threshold (nominal p 0.015, frozen
  SUPPORTED). This residual is small, threshold-specific and not robust to batch exclusion or HLA-risk stratification.
  No family is FWER-identified.
- (ii) The design is sensitive to strong HLA-linked structure (PC1; PC-DQ8, with V-restricted TRBV20 DQ8 families).
- (iii) Within DQ8 carriers, T1D and non-diabetic carriers show no detectable difference in DQ8-associated family load.
  The bound excludes large differences.

What it does not show:
- Any specific T1D-associated TCR family.
- Disease-specific or antigen-specific structure.
- Family-specific association beyond residual confounding by relatedness, sex, batch or study-group composition.
- Absence of T1D-associated TCRs: private or rare clones, V-specific or abundance-based signals, and alpha chains were
  not examined.

The best-supported overall conclusion for cycles 1-5 is unchanged: no robust TCR-beta sequence-level T1D signal beyond
age, and strong HLA-linked structure. The cycle-5 frozen "SUPPORTED" should be read as a weak, non-robust residual
association that requires independent data.

## 15. Recommended next step
No further cycle is available. For the final synthesis, report C5-1 as "frozen SUPPORTED; weak and not robust" (sections
4 and 7) and C5-2 as NOT DETECTED, with its bound. Any follow-up of the exploratory families (CSAS.LNEKLFF,
CAISESG.GSTEAFF) needs an independent cohort with consistent V-calling and family identifiers.

## Artifacts
Results (/workspace/results/statistics/):
- c5_results.md (this file)
- c5_readouts.json: all readouts, categories, design summaries, balance, HLA characterisation, C5-2
- c5_fwer_families.tsv: FWER families; only PC1 (12) and DQ8 (9) qualify
- c5_top_families_EXPLORATORY.tsv: top 25 up and 25 down by primary z, with variant z values and DISPLAY group occupancy
- c5_c52_families_EXPLORATORY.tsv: the 10 S families, with DQ8 z (all repertoires and negatives only) and within-carrier
  and within-non-carrier T1D z with BH q
- c5_cell_balance.tsv: per-cell counts, within-cell differences, DISPLAY group mix
- c5_posthoc_vdisplay_batch.json: POST HOC batch share; V display for 120 families; CSAS.LNEKLFF cross-tab

Work (/workspace/work/statistics/):
- c5_plan_FROZEN.md
- c5r_inspect.py
- c5r_screen.py, c5r_screen_test.log, c5r_screen.log
- c5r_post.py, c5r_post.log
- c5r_posthoc.py, c5r_posthoc.log, c5r_posthoc_limit25.log
- c5r_cache/c5r_design.json, c5r_cache/c5r_screen_final.npz (per-family z for all analyses, accumulators, null hit
  sets), c5r_cache/c5r_screen_ckpt.npz

Seeds: SEED5 = 20261206 with offsets as frozen. The V-scan rarefaction uses 20261205+3100, identical to c3r_build.
