# C5 FROZEN PLAN: design-based age handling for family-level T1D association (+ DQ8-anchored secondary) (V4 DS8, cycle 5)

Frozen at: 2026-12-06T02:02:00Z (`date -u`, taken immediately before writing). Delegation D19 (resumes D17), continuation
run 20261206T014503Z_ma_scientific_35916. This file is never edited afterwards; deviations go to
/workspace/results/statistics/c5_results.md.

## 0. State at freezing (disclosure)
- NO real-label cycle-5 TCR x label statistic has been computed. No c5r_ script other than c5r_inspect.py (cache field
  listing, no labels) exists.
- Already seen (D17, c5_design_prefreeze.log): label counts by 2-year age bin and for candidate age stratifications A/B/C
  (metadata x label only), sex by label, DQ8 / DQB1*06:02 carriage by label x broad age, and LABEL-FREE TCR diagnostics
  (bin burdens r >= 0.95 with total FAM_CONV burden; burden r 0.95 with log10 rarefied rows, r -0.42 with age).
- This is at least the sixth look at this dataset. Cycle 3 (same families) showed a marginal T1D up-excess
  (N_up 569 vs 328.5) that was not detectable conditionally; the burden excess tracks age and diversity at fixed depth.
  These earlier results motivate this design and are not re-used as evidence.
- Within-cell label counts for the burden-split cells defined below are a TCR x label quantity and have NOT been seen;
  they are reported only from the frozen run.

## 1. Hypotheses (statistical unit = repertoire; labels are repertoire-level)
- C5-1 (PRIMARY). Among label-free FAM_CONV Hamming-1 families (inherited cycle-3 representation:
  c3r_cache/c3r_fam_full.npz, conv flag, 1,729,964 families, one template-level rarefaction to 55,901 templates), there is
  an excess of families whose presence is enriched in T1D, when age is handled BY DESIGN (comparisons only within fixed
  age strata, label counts fixed within strata) and per-repertoire family burden (diversity at fixed depth) is handled both
  by design (burden-half cells within age strata) and in the statistic (burden-proportional expected presence).
  Estimand: age-conditional, burden-adjusted, HLA-MARGINAL family-level association (HLA-mediated association is a
  legitimate part of it; it is characterised, not removed). Direction: T1D-enriched ("up"), the direction of the cycle-3
  marginal excess that this cycle re-examines.
- C5-2 (SECONDARY). Anchor DQ8 (DQB1*03:02 carriage). Families associated with DQ8 carriage are identified WITHOUT T1D
  labels; then, within DQ8 carriers, the burden-adjusted load of these families differs between T1D and negative carriers
  (age handled by design). DQ2.5 is NOT analysed: it requires cis DQA1*05-DQB1*02:01 phase, which is unavailable, and
  DQB1*02:01 alone mixes DQ2.5 and DQ2.2; one anchor limits multiplicity.

## 2. Data, analysis set and strata (validity-protecting; fixed now, before any TCR x label statistic)
- Inputs (read-only): metadata.csv; c3r_fam_full.npz (idx, occ, conv, motif); c5_cache_binburden.npy (D17, label-free
  FAM_CONV burden per occupancy bin [10,20),[20,50),[50,100),[100,300),[300,899)); c1_repertoire_summary.tsv (batch flag
  = frac_nonproductive_like > 0.01); c1_relatedness_top_pairs.tsv (first 3 rows = anomalous pairs).
  study_group_description is NOT read by the screen; it is read only by the post-processing script for DISPLAY of cell
  composition.
- Analysis set M0 (positivity trimming, metadata only): repertoires with age inside the observed T1D age range
  [min T1D age, max T1D age] = [3.849, 64.474]. Repertoires outside have no T1D comparator of similar age.
- Age strata: scheme A of D17: edges [0,6,8,10,12,14,16,18,20,22,24,26,28,30,35,40,50,81) (17 strata; 2-year bins in the
  steep childhood/adolescent region). Chosen over B (1-year bins) because the burden split below halves every stratum and
  B would create many tiny cells; chosen over C because 3-year childhood bins leave larger within-stratum age gaps.
- Burden-half cells (label-free): within each age stratum (M0 members), repertoires are ranked by total FAM_CONV burden
  B_tot (ties by repertoire index); the lower floor(n/2) form half 0, the rest half 1. Primary cell = stratum x half
  (34 cells). Cells with only one label contribute nothing (automatically: zero centred label, zero variance weight).
- No further restriction. Single-label cells, informative counts and within-cell age/sex balance are reported.

## 3. Primary statistic and inference (C5-1)
- Expected presence under "no family-specific association beyond burden": e_fi = occ_f * w_i^(k), w^(k) = B^(k)/sum(B^(k)),
  k = occupancy bin of family f (label-free; D17 showed log bin burden scales ~1:1 with log total burden in bins 0-3,
  0.77 in bin 4). Residual r_fi = x_fi - e_fi.
- Within-cell centred label: y~_i = y_i - mean(y in cell(i)) (0 outside M0 / in single-label cells).
- Family statistic T_f = sum_i r_fi y~_i ; z_f = T_f / sqrt(Var_perm(T_f)), with the EXACT within-cell permutation
  variance Var = sum_c m1c m0c / (N_c (N_c - 1)) * sum_{i in c} (r_fi - rbar_fc)^2 (computed in float64 from linear
  sufficient statistics; verified against brute force on test families).
- Null: B = 2000 permutations of labels within cells (label counts per cell preserved); rng SEED5+5100.
  The same permutations are used for every family (preserves inter-family dependence). Permutation keeps the residual
  norm fixed, so the D16 S1 common-shock problem of the Bernoulli bootstrap does not arise.
- PRIMARY STATISTIC (one): N_up = #{f in FAM_CONV: z_f >= 3.719}. p = (1 + #{b: N_up^b >= N_up^obs}) / (B + 1).
- Secondary readouts on the same null (no decision role): R2 N_dn (z <= -3.719); R3 mean z^2; counts at 3.090 and 4.265;
  R4 identification: two-sided maxT (T_b = max_f |z_f^b|), adjusted p_f = (1 + #{T_b >= |z_f|})/(B+1), FWER <= 0.05;
  R5 the unadjusted statistic (r = x) on the same cells and permutations (shows the burden contribution);
  R6 within-cell burden-label covariance D = sum_i w_i^(tot) y~_i with its permutation p (diagnostic of residual
  within-cell diversity difference).
- Validity basis: under H0 (labels exchangeable within cells w.r.t. all TCR data), the test is exact for any fixed r.
  The burden-half cells approximately preserve the burden-label association, so the test is approximately valid also
  for H0' (labels may differ in burden but not in family composition given burden); the residualisation removes the
  remaining within-cell proportional burden effect. Specificity to family composition is therefore by design + statistic,
  not exact (stated limitation).

## 4. Decision categories (frozen)
Validity-protecting rules: everything in sections 2-3 (analysis set, strata, cells, statistic, threshold, B, seeds), and
no change of any of them after the run. Informativeness rules: PC1 and the informativeness bound below.
- C5-1 SUPPORTED: p < 0.05. Families are "identified" only with maxT FWER <= 0.05 (discovery-set, hypothesis-generating;
  no external validation exists). Qualifiers (reported, not part of the category): HLA (S4 p_up < 0.05 -> "not
  explained by DQ high-risk carriage", else "possibly HLA-mediated"), pairs (S1), batch (S2).
- C5-1 NOT DETECTED (WEAKENED): p >= 0.05 AND PC1 passes under the same design. Informativeness statement: observed N_up
  minus null 2.5th percentile = largest up-excess compatible with the null at this threshold.
- C5-1 INCONCLUSIVE: p >= 0.05 AND PC1 fails.
- What a null would mean: no detectable excess of T1D-enriched presence among convergent, V-agnostic Hamming-1 families
  with occupancy >= 10 at 55,901-template depth, within age strata and beyond per-repertoire burden. What it would NOT
  mean: absence of T1D-associated TCRs (private/rare clones below occupancy 10, V-specific or abundance-based signals,
  alpha chains, deeper sampling), absence of HLA-mediated structure in the down direction, or absence of weak effects
  (low power; the bound quantifies this). A positive would not establish antigen specificity or mechanism.

## 5. Positive control and sensitivity analyses (same family set, same statistic; B = 500 each unless stated)
- PC1 (same design): outcome DQB1*06:02 carriage among M0 repertoires with determinable status (cc.carriage; no
  imputation); same 34 cells (restricted to determinable); burden-adjusted statistic; permutation of carriage within
  cells; rng SEED5+5600. PASS if N_up p < 0.05 or >= 1 two-sided maxT FWER family. PC1 tests sensitivity of THIS design
  to a strong HLA-linked signal; it does not calibrate sensitivity to weaker T1D effects.
- S1 pair-drop: M0 minus rep_j of the 3 anomalous pairs, primary cells (rng +5200).
- S2 batch: M0 minus the 128 batch-flagged repertoires, primary cells unchanged (rng +5300).
- S3 decomposition: age-only cells (17 strata, no burden split), adjusted and unadjusted statistics (rng +5400). Together
  with R5 and cycle-3 H1-M this decomposes marginal -> age-stratified -> + burden adjustment -> + burden cells.
- S4 HLA-conditional variant: cells = age stratum x DQ high-risk carriage (DQB1*02:01 or *03:02: carrier / non-carrier /
  undetermined as its own level), adjusted statistic (rng +5500).
- For S1-S4: N_up, N_dn, p, maxT reported; no decision role.
- HLA characterisation of primary up-hits H = {z_f >= 3.719} (risk 4; descriptive): among M0 NEGATIVES with determinable
  status, association of the burden-adjusted H-load with DQ8, DQB1*02:01 and DQB1*06:02 carriage (exact within-cell
  permutation z, primary cells restricted to negatives); reference = the same for null H-sets of permutation replicates
  1-20. FWER families (if any) and top-10 up families: V-call restriction display via exact re-rarefaction scan (as in
  c3s_s4), with a baseline from 100 occupancy-matched random FAM_CONV families (rng SEED5+6100), if time permits.
- Residual confounding reported (not adjusted): CMH-weighted within-cell age difference and sex imbalance; study-group
  mix per cell (DISPLAY only).

## 6. Secondary C5-2 (DQ8-anchored), pre-specified
- Missing-typing rule: DQ8 status = cc.carriage(DQB1, == 302): True / False / undetermined; undetermined repertoires are
  excluded from every DQ8 step. No imputation. DQ/DR linkage: the family set is "DQ8-haplotype-associated" (DR4 linkage
  not separable).
- Step A (T1D-label-free): z_DQ8 per FAM_CONV family = same burden-adjusted statistic with DQ8 carriage as outcome among
  M0 & determinable, primary cells, B = 500 permutations within cells (rng +5700). PC-DQ8 readout: N_up p and two-sided
  maxT FWER families (risk-side positive control; may be partly driven by the T1D-DQ8 correlation since labels are not used).
- Step B: S = FAM_CONV families with z_DQ8 > 0 and maxT FWER <= 0.05. Fallback (informativeness, fixed now): if |S| < 10,
  S = the top 10 by z_DQ8 ("weak anchor"). S is a function of (x, DQ8, age, burden) only, so it is invariant to
  permutation of T1D labels within carrier cells: no reuse/selection bias for Step C.
- Step C (C5-2 statistic): carriers = M0 & DQ8 True; cells = the 17 age strata (no burden split; sparse positivity);
  L_i = sum_{f in S} r_fi (burden-adjusted S-load); T = sum_i L_i y~_i; z = T / sd_perm; B = 20000 within-cell
  permutations (rng +5800); two-sided p = (1 + #{|T_b| >= |T|})/(B+1). SUPPORTED (secondary, nominal alpha 0.05) if
  p < 0.05; else NOT DETECTED. Effect: CMH-weighted within-stratum difference in L (T1D - NEG), in families.
- Step D (specificity): same statistic among DQ8 non-carriers; interaction z_car - z_non with null from independent
  within-cell permutations in both groups (B = 20000, rng +5900). "Carrier-specific" qualifier requires p_C < 0.05 and
  interaction p < 0.05. Exploratory: per-family within-carrier z for S families with BH q (hypothesis-generating).
- Characterisation: S families' DQ8 z among negatives only (descriptive), occupancy, motif, V display if time permits.
- Limitations stated in advance: carrier negatives are mostly FDR relatives (possible preclinical autoimmunity, shared
  haplotypes -> attenuation and non-exchangeability), few T1D carriers aged >= 30, low power.

## 7. Multiplicity and selection
- One primary test (C5-1 N_up) at alpha 0.05. C5-2 is one pre-specified secondary test at nominal alpha 0.05, reported as
  secondary. Sensitivities and R2-R6 are descriptive. Family identification uses maxT FWER within each analysis.
- Named families are hypothesis-generating only (winner's curse; >= sixth look; no independent cohort).

## 8. Assumptions and unresolvable limitations
- Exchangeability within cells requires independent repertoires; FDR/SDR relatives of T1D probands (no family IDs) can
  sit in the same cells as their probands (between-label relatedness attenuates; within-label relatedness can be
  anti-conservative). Only the 3 known anomalous pairs are addressed (S1).
- Residual within-cell confounding: age (within 2-year bins), sex, study-group mix (siblings vs adult controls), batch.
- Single rarefaction draw; no Pgen; V-agnostic families; templates not treated as biological abundance.

## 9. Feasibility, implementation and seeds
- Scripts: c5r_screen.py (one chunked pass over FAM_CONV; dense float32 X chunk (10,000 x 908) @ permutation matrix
  (908 x ~5,000) plus a float64 matmul for ~320 variance columns; per-analysis count/max/min/sum z^2 accumulators;
  checkpoint every 20 chunks, resumable; BLAS threads = 1 because another job uses the second core).
  Test mode on 2 chunks first (timing + brute-force variance check), then the full run in the foreground.
  c5r_post.py: readouts, categories, maxT families, C5-2 steps B-D, HLA characterisation, balance tables.
  Optional c5r_vscan.py: V display.
- Estimated: ~10-15 min single-thread screen; peak RSS ~2-3 GB (< 6 GB limit); outputs < 100 MB in
  work/statistics/c5r_cache/.
- Seeds: SEED5 = 20261206; offsets +5100 primary, +5200 S1, +5300 S2, +5400 S3, +5500 S4, +5600 PC1, +5700 DQ8,
  +5800 C5-2 carriers, +5900 C5-2 interaction, +6100 V-baseline sample. Permutations: for each replicate, labels are
  reordered within cells by sorting uniform keys (np.lexsort on (key, cell)).
- Priority if time runs short: primary -> PC1 -> C5-2 -> S1-S4 -> HLA characterisation -> V display; anything not
  executed is reported as not executed.
