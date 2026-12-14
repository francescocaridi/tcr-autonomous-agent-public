# C5-3 results: descriptive characterisation of the within-cell aromatic axis d (HLA, age, study group)

Statistics, delegation D20 (cumulative), investigation 20261205T005502Z_ma_scientific_20929, continuation run
20261206T014503Z_ma_scientific_35916. Cycle 5 side analysis (Coordinator decisions C7/C8); not a new cycle.

**Status: EXPLORATORY, descriptive.** Estimands differ from the cycle-4 label effect. This is NOT a T1D re-test of
the aromatic feature and changes no frozen readout. It is at least the **sixth look at d**; all p-values are nominal
across cycles.

- Pre-specification: /workspace/work/statistics/c5ax_prespec.md, timestamp **2026-12-06T01:56:20Z** (file saved
  01:57:03Z). The script (c5ax_run.py) was written after it, and the first run started about 01:58Z. No C5-3
  statistic existed before the pre-spec.
- Execution: `c5ax_run.py` completed normally (log ends "done in 28.7s; maxRSS 333 MB"). The first attempt stopped
  with an AssertionError *before any bootstrap or (b)/(c) output*: one cycle-1 relatedness pair spans both labels.
  The fix (deviation 1) made the bootstrap strata "label pattern of the unit". Everything before that point was
  deterministic and reproduced identically in the completed run.
- Artifacts: /workspace/results/statistics/c5ax_results.json; /workspace/work/statistics/c5ax_run.log;
  /workspace/work/statistics/c5ax_run.py.
- Checks: (i) the HC3 routine reproduces c1x_common.ols_hc3. (ii) Cycle-4 beta_d is reproduced: M1 +0.2908 and M2
  +0.1777. (iii) The compact carrier columns equal the M2 carrier columns. (iv) The OVB identity holds to 1e-16.

Outcome: d = d_primary / s_f (s_f = 0.004531; SD(d/s_f) = 0.645). Units are therefore the same as the cycle-4 beta_d.
"M1-like" = RCS(age) + sex + sexNA + log rows + log templates + batch flag.

## 0. Bottom line
| Question | Pre-specified reading | Key numbers |
|---|---|---|
| (a) Do risk/protective HLA shift d among NEGATIVES? | **Detectable** (joint Wald, Holm p 7e-24) | DQ2.5 **+0.33** [+0.22, +0.44]; DQB1\*06:02 **-0.47** [-0.57, -0.37]; DQ8 +0.06 [-0.05, +0.16]; DR3/DR4 +0.05 [-0.16, +0.26] (mutually adjusted, n = 488) |
| (a) T1D direction? | Yes, for the two detectable markers | Risk DQ2.5 raises d and protective DQ6.2 lowers it. T1D has higher d. |
| (a) Large enough to account for M1 -> M2 attenuation? | **Accounts for most** | A_obs = 0.291 - 0.178 = **0.113**; implied by NEG-only HLA effects A_NEG = **0.142**, R = **1.25** [1.01, 1.71] |
| (b) d-age slope NEG vs T1D | **Indeterminate** (compatible with similar and with a difference) | NEG -0.143 [-0.176, -0.110], T1D -0.115 [-0.178, -0.053] per 10 y; diff +0.028 [-0.037, +0.093]; no nonlinear interaction (p 0.79) |
| (c) FDR intermediate on age-adjusted d? | **Intermediate (supported)** | FDR-CTRL +0.171 [+0.058, +0.285]; T1D-FDR +0.241 [+0.153, +0.329]; position rho = 0.42 [0.16, 0.61]. **After HLA adjustment FDR-CTRL = -0.012 [-0.115, +0.091]**, while T1D-FDR remains +0.174 [+0.086, +0.261]. |

Primary family, Holm over 4:
- A1 joint Wald: p 1.8e-24, Holm 7.2e-24.
- B1 slope difference: p 0.40, Holm 0.40.
- C1 FDR-CTRL: p 0.0032, Holm 0.0065.
- C1 T1D-FDR: p 1.0e-7, Holm 3.0e-7.

## 1. Descriptives (study group used descriptively)
| Group | n | age median [5-95 pct] | mean d/s_f (unadjusted) | DQ8 | DQ2.5 | DR3/DR4 | DQB1\*06:02 |
|---|---|---|---|---|---|---|---|
| CTRL | 131 | 28.6 [17.5-54.8] | -0.325 | 19.5% | 26.1% | 3.4% | 29.2% |
| SDR | 46 | 32.1 [9.5-68.2] | -0.350 | 22.5% | 27.5% | 7.9% | 26.2% |
| FDR | 433 | 33.3 [7.7-53.5] | -0.123 | 37.9% | 39.1% | 6.7% | 16.7% |
| T1D | 298 | 16.8 [8.7-43.1] | +0.303 | 55.3% | 55.3% | 27.0% | 2.7% |
| NEG (all) | 610 | 31.6 [8.3-55.1] | -0.184 | 32.9% | 35.4% | 6.0% | 20.1% |
- Carriage percentages use determined calls only. Undetermined calls per marker: NEG 53-97, T1D 32-50.
- Complete case on all 4 compact markers: NEG 488/610, T1D 236/298.
- FDR is HLA-intermediate between CTRL and T1D for all four markers. The DR3/DR4 frequencies of FDR and SDR are close
  (6.7% vs 7.9%; SDR n = 46).

## 2. (a) HLA and d among negatives
### A1: mutually adjusted, complete case, NEG n = 488 (+ M1-like)
| Marker (carriers) | beta (s_f units) [95% CI] | p | Holm (4) | MDE80 |
|---|---|---|---|---|
| DQ8 = DQB1\*03:02 (144) | +0.055 [-0.052, +0.162] | 0.31 | 0.62 | 0.15 |
| DQ2.5 = DQB1\*02:01 (179) | **+0.331 [+0.224, +0.439]** | 2.7e-9 | 8e-9 | 0.15 |
| DR3/DR4 heterozygote (31) | +0.052 [-0.158, +0.262] | 0.63 | 0.63 | 0.30 |
| DQB1\*06:02 (98) | **-0.470 [-0.572, -0.368]** | 4.9e-18 | 2e-17 | 0.15 |
- Joint Wald: F(4, 474) = 33.3, p = 1.8e-24.
- Sensitivity analyses (all same-signed and similar):
  - (i) Age RCS only: DQ2.5 +0.338 and DQB1\*06:02 -0.470.
  - (ii) Missing-indicator coding, all 610 NEG: +0.306 and -0.445; DQ8 +0.028; DR3/DR4 +0.088.
  - (iii) Fixed-weight outcome d_DS_core: +0.371 and -0.445.
- One marker at a time (descriptive):
  - DQ8 +0.007 [-0.092, +0.105].
  - DQ2.5 +0.332.
  - DR3/DR4 **+0.406 [+0.224, +0.588]**.
  - DQB1\*06:02 -0.476.
  - The marginal DR3/DR4 effect disappears when DQ2.5 is in the model, consistent with DR3-DQ2.5 linkage. The
    data cannot attribute it to DR3 versus DQ2.5.
- Effect sizes for scale:
  - DQB1\*06:02 carriage among NEG: -0.47 s_f. This is about 0.73 SD(d) and 2.6 times the cycle-4 primary T1D
    beta_d (0.178).
  - DQ2.5: +0.33 s_f, about 1.9 times beta_d.
- **Direction.** Carriage T1D vs NEG: DQ8 55% vs 33%, DQ2.5 55% vs 35%, DR3/DR4 27% vs 6%, DQB1\*06:02 2.7% vs 20%.
  The two detectable NEG effects therefore point in the T1D direction. DQ8 and DR3/DR4 are not detectable once mutually
  adjusted, and are not shown to be absent: the DQ8 MDE is 0.15 s_f; DR3/DR4 has only 31 NEG carriers (MDE 0.30).

### A2: does the NEG HLA-d association account for the cycle-4 M1 -> M2 attenuation?
- Exact identity: beta_M1 - beta_M2 = sum_k delta_k gamma_k.
  - delta_k = label coefficient for HLA column k given M1. gamma_k = M2 coefficient of column k.
  - It uses the 21-column cycle-4 M2 HLA block.
  - Observed: 0.2908 - 0.1777 = **A_obs 0.1131**. Identity check: |diff| 1e-16.
- Replacing the pooled gamma with gamma estimated **in NEG only** gives **A_NEG = 0.142**.
  - R = A_NEG / A_obs = **1.25**, bootstrap 95% CI **[1.01, 1.71]**.
  - A_obs - A_NEG: CI [-0.065, -0.001].
  - Bootstrap: B = 2000, stratified by label pattern, relatedness pairs kept together, seed 20266505.
- With gamma estimated in T1D only: A_T1D = 0.136, R = 1.20 [0.42, 2.02].
- Compact 4-marker version (complete case, n = 724): A_obs_c = 0.127; A_NEG_c = 0.169; R_c = 1.33 [1.10, 1.77].
- Per-marker contributions, pooled / NEG-gamma (carrier + undetermined columns):
  - DRB1\*03 +0.060 / +0.050.
  - DRB1\*04 +0.053 / +0.054.
  - DRB1\*15 +0.053 / +0.048.
  - DQB1\*06:02 +0.034 / +0.031.
  - Partly offsetting: DQ2.5/DQ8 heterozygote -0.027 / -0.022, DQB1\*03:02 -0.022 / -0.029, DR3/DR4 -0.019 / +0.001.
  - The 21-column block is collinear (haplotype LD), so the per-column split is not identifiable in a substantive
    sense. Only the sum is stable.
- **Reading (pre-specified): accounts for most.**
  - HLA-d associations estimated among non-diseased donors are, if anything, slightly larger than needed. They
    reproduce the whole M1 -> M2 attenuation.
  - The attenuation is therefore not an artefact of HLA acting only as a proxy for T1D status. It is what one expects
    if these HLA haplotypes shift d irrespective of disease (DR3-DQ2.5 and DR4 up; DR15-DQ6.2 down) and are enriched or
    depleted in T1D.
  - R > 1: the CI only just excludes 1. Possible reasons are group-specific covariate adjustment (separate age and
    depth coefficients within NEG) and estimation noise. It is not interpreted as a substantive "over-explanation".

## 3. (b) d-age slope, NEG vs T1D (B1; per 10 years of age; + sex, depth, batch)
| Model | slope NEG | slope T1D | T1D - NEG |
|---|---|---|---|
| Primary (n = 908) | -0.143 [-0.176, -0.110] | -0.115 [-0.178, -0.053] | +0.028 [-0.037, +0.093], p 0.40 |
| + M2 HLA block | -0.147 [-0.178, -0.115] | -0.104 [-0.159, -0.049] | +0.043 [-0.015, +0.100], p 0.14 |
| Common age support 8.7-43.1 y (n = 710) | -0.156 [-0.208, -0.105] | -0.175 [-0.264, -0.085] | -0.019 [-0.116, +0.079], p 0.71 |
- Nonlinear check: label x RCS(age) joint Wald F(4, 893) = 0.43, p = 0.79.
- Fitted d/s_f, label-specific RCS fits, other covariates at pooled means:
  - NEG: +0.17 (10 y), +0.08 (15), -0.01 (20), -0.22 (30), -0.34 (40), -0.44 (50).
  - T1D: +0.33 (10), +0.33 (15), +0.25 (20), +0.06 (30), +0.05 (40). Ages 5 and 50 fall outside the T1D support.
  - T1D curves lie above the NEG curves at every supported age. Over the shared range the gap is about 0.16-0.38.
- **Reading (pre-specified): indeterminate.**
  - d declines with age in both groups, by about 0.12-0.15 s_f per decade.
  - The CI of the difference (+0.093 upper bound) exceeds the pre-set similarity margin of +/-0.072
    (0.5 x |slope_NEG|), so "similar" cannot be declared. No difference is detected in either the linear or the spline
    form.
  - On the common support the point estimates are nearly identical.
  - The T1D sample is concentrated at 8.7-43 y (median 16.8 y), so the T1D slope is poorly informed above about 40 y.

## 4. (c) Is FDR intermediate between CTRL and T1D? (C1; study group descriptive only)
| Model | FDR - CTRL | T1D - FDR | T1D - CTRL | SDR - CTRL | rho = (FDR-CTRL)/(T1D-CTRL) |
|---|---|---|---|---|---|
| Primary, M1-like | **+0.171 [+0.058, +0.285]** | **+0.241 [+0.153, +0.329]** | +0.412 [+0.292, +0.533] | -0.007 [-0.200, +0.187] | 0.42 [0.16, 0.61] |
| + M2 HLA block | -0.012 [-0.115, +0.091] | +0.174 [+0.086, +0.261] | +0.161 [+0.044, +0.278] | -0.090 [-0.277, +0.096] | -0.08 [-2.0, 0.41] |
| Age RCS only | +0.178 [+0.063, +0.293] | +0.233 [+0.145, +0.322] | +0.411 [+0.290, +0.533] | -0.008 [-0.200, +0.184] | 0.43 |
- **Reading (pre-specified): intermediate (supported)**: Holm p 0.0065 and 3e-7.
- FDR lies about 40% of the way from CTRL to T1D on age-adjusted d.
- **Secondary, descriptive:** adding the HLA block removes the FDR-CTRL difference completely (-0.012). The T1D-FDR
  and T1D-CTRL differences remain (+0.17, +0.16).
  - FDR's intermediate position is fully accounted for by its intermediate HLA carriage, as expected if HLA drives
    part of d.
  - The HLA-adjusted T1D excess over FDR (+0.174) closely matches the cycle-4 M2 beta_d (+0.178).
- SDR (n = 46) sits at the CTRL level on d. Its HLA carriage is also CTRL-like for DQ8, DQ2.5 and DQB1\*06:02; only
  DR3/DR4 is higher. It is low-powered (CI width about 0.39).
- The rho bootstrap stratifies by study-group pattern and keeps relatedness pairs together (seed 20266506). One pair
  spans FDR and T1D; it forms its own stratum.

## 5. Interpretation (observations vs interpretation; for Biology review)
**Observations.**
- Among negatives, DQ2.5 carriers have higher and DQB1\*06:02 carriers lower within-cell aromatic content.
- These NEG-only HLA effects reproduce the full cycle-4 M1 -> M2 attenuation of the T1D effect.
- FDR is intermediate between CTRL and T1D, and that intermediacy disappears with HLA adjustment.
- The d-age decline is of similar magnitude in both labels; the difference is not resolved.

**Interpretation, requiring review.**
- The axis carrying the cycle-4 aromatic finding is substantially an **HLA class II-associated repertoire trait
  present in non-diseased donors**: DR3-DQ2.5 up, DR15-DQ6.2 down, DR4 up within the M2 block.
- This fits HLA-shaped thymic selection of CDR3b composition.
- It supports treating HLA in the M2 adjustment as a *common cause* of T1D and d (confounder), not merely as a proxy
  for disease.
- The residual HLA-adjusted T1D excess (about 0.17-0.18 s_f) is of similar size whether CTRL or FDR is the
  comparator.
- Alternatives that cannot be excluded:
  - FDRs share non-HLA familial factors with probands (TRB haplotypes, environment). HLA carriage also tags genetic
    relatedness to T1D probands, so "HLA" here partly means "relatedness".
  - Some FDRs may be in preclinical disease (autoantibody status is not available).
  - HLA is unphased and two-field, and DQ2.5/DQ8 are coded from DQB1 only.
- None of this concerns antigen specificity or mechanism.

## 6. Multiplicity, missing data, relatedness, power
- **Multiplicity.**
  - Holm over the 4 primary tests, and over 4 markers within A1.
  - Everything else is descriptive.
  - Nominal across cycles: this is at least the sixth look at d, which was selected on these data. The HLA questions
    were selected after cycle 4 (the M1 -> M2 attenuation and the HLA R^2 0.23 of d) were seen.
- **Missing HLA.**
  - Fixed rules, no imputation. Complete case drops 122 NEG for A1, with the same reading under missing-indicator
    coding.
  - A2 uses the M2 block as-is (it includes undetermined indicators).
  - Undetermined status may correlate with batch or group; this is not examined further.
- **Relatedness.**
  - No family IDs. HC3 and the bootstrap assume independence beyond 3 anomalous pairs (one of which spans FDR/T1D).
  - Related FDR/SDR/T1D donors share HLA and TRB haplotypes. The SE bias can go either way (C4-m4).
  - The very small p-values in A1 are robust to moderate SE inflation; the B1/C1 contrasts are less so.
- **Power.**
  - NEG-only MDE80 is about 0.15 s_f per common marker and 0.30 for DR3/DR4 (31 carriers).
  - The B1 slope difference is poorly determined: CI width about 0.13 per decade, about 90% of slope_NEG.
  - SDR n = 46.
  - Non-significance (DQ8, DR3/DR4 adjusted, slope difference) is not evidence of absence.
- **Other.**
  - HLA LD and collinearity make per-allele attribution unstable; the sums (A_NEG, joint Wald) are the robust
    quantities.
  - Age supports differ by label.
  - The batch flag is a proxy.
  - d is incidence-weighted (unique junctions).

## 7. Deviations from the pre-specification
1. **Bootstrap strata.** The pre-spec said "stratified by label" (A2) and "by study group" (rho), with relatedness
   groups kept together. One of the 3 cycle-1 pairs spans the T1D and FDR labels.
   - Strata are therefore the label (or group) pattern of each unit; the mixed pair is its own stratum of size 1,
     which is always included.
   - Units: 905; strata 0:608, mixed:1, 1:296.
   - The change was made after an AssertionError that preceded all bootstrap, (b) and (c) output. Point estimates
     are unaffected.
2. None other. Every pre-specified estimand, sensitivity analysis and reading was computed and is reported.

## 8. Recommended next step
- For the Coordinator and Biology: the cycle-4 aromatic finding should be framed as "a within-cell CDR3b aromatic
  excess on an HLA class II/age-associated repertoire axis present in non-diseased donors, with a residual
  HLA-adjusted T1D excess of about 0.17 s_f (about 1% relative)".
- A further look at d is not recommended (diminishing information, accumulated selection).
- If any follow-up is done, a label-free check of whether DQ6.2/DQ2.5 effects on d persist within FDR vs within CTRL
  separately would address the relatedness alternative. That would be a seventh look.
