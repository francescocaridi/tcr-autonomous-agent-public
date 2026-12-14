# C1/C2 corrections after independent review D7 (V4 DS8; D11, continuation run 20261205T152251Z_ma_scientific_28181)

Statistics, 2026-12-05. Implements /workspace/work/coordination/D7_reviewer_cycles1_2.md items S1, E1, S2 (wording), E2/S5.
Inherited files were not edited or re-run. All new files use the `c1c2corr_` prefix (plus this requested report).
Unit = repertoire (n=908; 298 T1D / 610 NEG). Repertoires are assumed independent (family structure unrecoverable).

## 0. New scripts and execution status (all in /workspace/work/statistics/; logs are append-mode)
| Run | Exit | Wall | Peak RSS | Purpose |
|---|---|---|---|---|
| c1c2corr_lrt_boot.py time | 0 | 4.8 s | 332 MB | Reproduce the 10 COV/COVX LRs to 0.01 (asserted); time one unit: COV 0.17-0.64 s, COVX 1.39 s |
| c1c2corr_lrt_boot.py run COV 1000 500 | 0 | 348 s | 332 MB | Bootstrap B=1000 (checkpointed) |
| c1c2corr_lrt_boot.py summarise (interim) | 0 | 0.7 s | - | B=1000 readout -> pre-declared extension rule triggered |
| c1c2corr_lrt_boot.py run COV 2000 500 | 0 | 349 s | 332 MB | Extension to B=2000 (same per-replicate seeds) |
| c1c2corr_lrt_boot.py run COVX 300 500 | 0 | 479 s | 332 MB | S6 sensitivity base, B=300 |
| c1c2corr_lrt_boot.py summarise (x3; final 16:59:56) | 0 | 3 s | - | results/statistics/c1c2corr_lrt_boot.json/.tsv |
| c1c2corr_thin_sizecheck.py | 0 | 3.1 s | 567 MB | E1 check; R1-thin reproduced exactly (954,350 columns) |
| c1c2corr_bgcheck.py | 0 | <10 s | - | Reconciles the D7-cited Spearman -0.68 (c1c2corr_bgcheck.json) |
Total compute is about 20 min: COV 11.6 min plus the optional COVX 8 min. No computation is left running.

## 1. S1: parametric-bootstrap calibration of the frozen block LRTs (executed)
- **Design.** Fixed in the script header before any bootstrap p-value was computed.
  - y* ~ Bernoulli(p0), where p0 comes from the fitted label ~ COV model (exact c1x_assoc.py design).
  - Each replicate refits the null and all 5 COV-base alternatives (LEN, AA, V, J, H12) with the unchanged `c1x_common.logit_mle`: ridge 1e-8, Newton, maxit 200, tol 1e-9.
  - Seeds: `default_rng([20272205, b])`.
  - p_boot = (1 + #{LR* >= LR_obs}) / (B + 1). Bonferroni x5 over the frozen COV-base family. MC95 = Clopper-Pearson interval of the exceedance proportion, times 5.
  - B rule: B=1000; if the H12 Bonferroni MC95 straddled 0.05, extend to B=2000 and report that as final. At B=1000 it did: p_boot 0.0150 (14/1000), Bonferroni 0.075, MC95 [0.038, 0.117].

| Block (COV base, B=2000) | df | LR | p asympt (Bonf) | p_boot [exceed] | Bonf p_boot [MC95] | mean LR*/df (SE) | q95 / q99 ratio | real size of chi2 test @0.05 / @0.01 |
|---|---|---|---|---|---|---|---|---|
| LEN | 10 | 13.58 | 0.193 (0.96) | 0.226 [451] | 1 | 1.059 (0.010) | 1.065 / 1.026 | 0.071 / 0.015 |
| AA | 19 | 35.07 | 0.0137 (0.068) | 0.0295 [58] | 0.147 [0.11, 0.19] | 1.073 (0.008) | 1.078 / 1.080 | 0.085 / 0.024 |
| V | 26 | 40.31 | 0.0364 (0.18) | 0.068 [135] | 0.34 [0.28, 0.40] | 1.080 (0.007) | 1.079 / 1.068 | 0.091 / 0.023 |
| J | 13 | 6.80 | 0.91 (1) | 0.94 [1884] | 1 | 1.085 (0.009) | 1.085 / 1.088 | 0.082 / 0.018 |
| **H12** | 68 | 107.71 | 0.00154 (0.0077) | **0.0140 [27]** | **0.070 [0.045, 0.098]** | **1.122 (0.004)** | 1.122 / 1.124 | **0.178 / 0.056** |

- **Inflation.** LR is inflated relative to chi2_df by 6-12%, and most for the 68-df H12 block (var LR*/2df = 1.24). The nominal 5% asymptotic H12 test has a real size of about 18%. This confirms D7 S1.
- **Agreement across calibrations.** A scaled chi2 (LR/1.122) gives H12 p=0.0143 (Bonferroni 0.072). A two-moment match gives 0.0139 (Bonferroni 0.070). Single-step minP over the 5 blocks, which is not frozen and is less conservative than Bonferroni, gives 0.055.
- **Convergence and separation (H12).**
  - The null refit met the Newton tolerance in 75.1% of replicates; both refits met it in 70.4%. Sparse binary covariates under y* cause covariate-driven quasi-separation that is shared by the null and alternative fits.
  - Block-induced new extreme fits (more fitted p < 1e-6 or > 1-1e-6 in the alternative than in the null fit) occurred in 2.5% of replicates. No LR* was negative.
  - Restricting to clean replicates (n=1371) gives p_boot 0.0102 (Bonferroni 0.051).
- **Frozen rule applied to the calibrated p:** H12 Bonferroni p_boot = 0.070 > 0.05, so the readout is **"not supported"**. **"SUPPORTED (association)" does not survive.**
  - The MC95 lower bound (0.045) is just below 0.05, so the readout is not fully robust to Monte Carlo error. All three calibrations agree, however (0.070-0.072), and the clean-only value (0.051) is also above 0.05.
  - Honest summary: the association beyond COV is borderline (nominal calibrated p = 0.014). The frozen multiplicity standard is not met.
- **COVX sensitivity (S6; B=300; approximate).** As in c1x, no Newton fit converges. Block-induced extreme fits occur in 41% of H12 replicates.
  - H12: p_boot 0.050, Bonferroni 0.25 (asymptotic 0.0023). Mean LR*/df = 1.23.
  - AA: p_boot 0.030, Bonferroni 0.15 (asymptotic 0.024).
  - The "beyond COVX: AA 0.024, H12 0.0023" statement (c1x_results 3.1) is withdrawn.
- **Limitations.**
  - The null is the fitted COV model. Its coefficients are overfitted (stronger apparent signal), which tends to make the calibration slightly conservative.
  - Family dependence is not captured, which tends toward anti-conservatism.
  - The H2 conditional readout is unchanged ("not supported"; V 0.34, J 1).

## 2. E1: formal withdrawal of R1-thin as size-neutrality evidence (withdrawal = wording; check = executed)
**Withdrawn.** R1-thin keeps each presence entry with probability n_min/n_i, so E[thinned hits] is proportional to hits_i / n_i. This is size-neutral only if presence scales exactly linearly with size. It does not.
- The statements "vanishes under size equalisation" (c2_results 4, 7b), "M1 is size-driven (M1_thin 0.495)" (7a) and the Biology 4 equivalents are withdrawn as evidence.
- The thinned P0/P1 nulls and M1_thin AUCs come from a biased and half-powered instrument. They neither support nor refute a size artefact.

**Empirical check** (c1c2corr_thin_sizecheck.py; column bins by original global incidence, label-free).
- **Population.** Primary: negatives only. Label and size are associated (T1D/NEG size ratio 1.109), so a pooled slope would absorb any genuine T1D public-sequence excess. Secondary: all 908 repertoires, fully label-free; the results are near-identical.
- **Metric.** "Implied" = exp(slope x 0.0449), the size-only expected T1D/NEG ratio of hits.

| Incidence bin | orig hits: elasticity, implied ratio | thinned hits: Spearman with log size (NEG) | thinned: elasticity, implied ratio | thinned, age-adjusted slope [95% CI] |
|---|---|---|---|---|
| 5-9 | 0.994, 1.108 | -0.031 (p=0.44) | -0.007, 0.9993 | +0.027 [-0.003, +0.057] |
| 20-49 | 0.983, 1.107 | -0.099 (p=0.014) | -0.017, 0.9983 | -0.003 [-0.032, +0.026] |
| 50-99 | 0.967, 1.105 | -0.170 (p=2e-5) | -0.033, 0.9966 | -0.043 [-0.079, -0.008] |
| 100-199 | 0.933, 1.101 | -0.311 | -0.065, 0.9933 | -0.124 [-0.161, -0.087] |
| >=200 | 0.759, 1.082 | -0.805 | -0.241, 0.9754 | -0.554 [-0.591, -0.517] |

- When columns are binned by thinned incidence, the trend is steeper: Spearman -0.15 at 20-49, -0.32 at 50-99 and -0.91 at >=200, with an implied ratio of 0.959 at >=200.
- **Reading.**
  - The thinning over-corrects. It biases toward NEG enrichment, slightly at the candidates' median incidence (about 0.2-0.3% deficit) and strongly for high-incidence columns (1-4%).
  - This fits the thinned-P0 NEG excess at 1e-2 and 1e-3, and M1_thin T1D-vs-CTRL AUC 0.422. Whether the bias fully explains them was not tested; that would need a new real-label analysis, which is out of scope.
- **The cited -0.68 reproduces exactly** (BG_up -0.679, c1c2corr_bgcheck.json), but it is driven by BG_up's heavy incidence tail: median 45.5, yet mean NEG hits 122.8. A random 870-column sample at incidence 41-52 gives Spearman -0.056 and elasticity 0.97.
- **Side result (label-free).** In the candidate range, original presence scales about 0.97-0.98 with size, so T1D-sized repertoires expect about 10.5-10.7% more hits. This supports the premise (about 11% higher presence) of the c2 hand calculation, which itself was not executed code.

**Corrected size-artefact reading** (from the inherited S1/S2/S3 outputs, c2_posthoc.log; arithmetic only).
- The marginal P0 up excess is 174 - 37.7 = 136.3.
- Within-stratum nulls absorb most of it: S1 (age band x size tertile) null 117.5 (58.5% absorbed); S2 124.5 (64%); S3 (age band x size decile; residual log-size difference +0.0001) 138.2 (74%).
- These strata condition on **age band and size jointly**, so they do not isolate size.
- **The residual (about 36-57 sequences; p 0.005-0.03) is unresolved.** It was found post hoc with an alternative statistic, several p-values sit at the permutation floor, and the frozen CMH tests are not significant.
- The leading alternative is **residual within-band age confounding** (D7 S4): there are only 3 age bands, age-only AUC is 0.77, and A_up sequences are more frequent in younger negatives (Holm 0.049; ratio burden vs age rho -0.21).
- "Size artefact is a sufficient explanation" (Biology 4) is withdrawn. Replace it with: "most of the marginal excess is explained by age band and size jointly".

## 3. S2: corrected statements for the aromatic finding (wording only; no new decomposition; cycle 4 is in progress)
**Attenuation as a range.** Percentages are arithmetic on logged values (c1x_posthoc2_aromatic.log, c1x_posthoc2_checks.log). Base M3 = +0.167 [+0.068, +0.265]; base M2 = +0.215.

| Joint V/J/length adjustment | Estimate [95% CI] | Attenuation |
|---|---|---|
| M3 + V-family + J + LEN, CLR (122 cols) | +0.072 [+0.002, +0.142] | 57% |
| M3flex + VJ + LEN, CLR | +0.069 [-0.003, +0.141] | 60% of M3flex (+0.174) |
| M3 + V-gene + J + LEN, raw (150 cols, df=759) | +0.018 [-0.039, +0.075] | 89% (CI: 55% to >100%) |
| M2 + VJ + LEN, CLR / M2 + V-gene + J + LEN, raw | +0.123 / +0.044 | 43% / 80% of M2 |

- **Corrected statement.** Joint usage adjustment attenuates the conditional aromatic shift by **about 55-100%** at the M3 base (point estimates 57-89%). The figure depends on representation and on the base model (43-80% at M2). Report the range, not "89%".
- **The flank-CLR models are dropped as evidence:** M3 + VJ + LEN + flank CLR +0.030, and M3flex + raw + flank CLR +0.000 (184 cols). Flank composition is part of the same CDR3 composition (r = +0.236), so this is over-adjustment.
- **The central window [4, L-4) is not a non-templated region.**
  - It keeps 0-based positions 4..L-5, so it contains germline-encoded residues whenever trimming spares them.
  - V side: TRBV6-family CASSY places a V-encoded Y at index 4.
  - J side: TRBJ2-7 ...SYEQYF and TRBJ1-2 ...NYGYTF place a J-encoded Y at L-5; TRBJ2-1 ...SYNEQFF places one at L-6.
  - These are IMGT germline motifs recalled from knowledge, not checked against a reference in this session.
  - The aromatic scalar is therefore partly a germline-weighted V/J usage score by construction. This fits J alone explaining R^2 = 0.66 within NEG.
  - The raw V-gene adjustment also includes `_famonly` and slash resolution categories, so it partly adjusts for technical V resolution, which is itself label-associated.
- **"Usage-mediated" becomes "usage-associated".** No causal path is shown.
- **H1 composition frozen readout** "exploratory SUPPORT (aa_F, aa_W, aa_Y, aromatic_frac_central)" stands as a frozen-rule outcome. It is qualified: **the conditional aromatic association is not separable from coordinated V/J/length usage, and "intrinsic CDR3 composition" is not supported.** Whether a within-usage effect exists is the cycle-4 question.

## 4. E2 / S5: cosmetic corrections (wording only)
- The headline +0.018 model uses **150** adjustment columns (df=759; c1x_posthoc2_aromatic.log:91). "184" belongs to the dropped flank-CLR model (+0.000, df=725).
- All grouped-bootstrap CIs on pooled out-of-fold scores are **conditional on the fitted fold models**. They ignore training variability and are optimistic. This applies to the c1x dAUCs, including the differential-penalty runs, and to the c2 CV CIs.
- c1x_cv.json **still contains the NaN** T1D-vs-CTRL subset CIs. The file is preserved unchanged; corrected values exist only in c1x_posthoc.log, transcribed in c1x_posthoc2_aromatic.json.
- c2 / Biology 5: the DQB1*06:02-linked CAWSRDSGSGNTIYF is an **existence demonstration**, not a positive control or upper bound.
  - It was found by the same screen.
  - It shows that one sequence with a large carriage contrast is detectable at incidence 66: T1D 2/298 (0.7%) vs CTRL 16/131, SDR 5/46, FDR 43/433 (10-12%).
  - It does not bound diffuse effects or effects at other incidences.
- Biology 2.1 "+4% relative" is unadjusted (T1D 0.0842 vs NEG 0.0812). The M2-adjusted shift is +0.00097 on 0.0822, about +1.2%.

## 5. Original readout -> corrected readout -> basis
| Original | Corrected | Basis |
|---|---|---|
| H3 association beyond COV: H12 LRT p_bonf 0.0077, SUPPORTED (association) | **not supported** (calibrated Bonferroni 0.070, MC95 0.045-0.098; nominal calibrated p 0.014, borderline) | executed (c1c2corr_lrt_boot) |
| AA block beyond COV p_bonf 0.068 | 0.147 (p_boot 0.029) | executed |
| LEN / V / J p_bonf 0.96 / 0.18 / 1; H2 conditional not supported | 1 / 0.34 / 1; unchanged | executed |
| Beyond COVX: H12 0.0023, AA 0.024 | 0.25 / 0.15 (B=300, approximate) | executed |
| c2: marginal excess "vanishes under size equalisation"; M1 "size-driven (0.495)" | withdrawn; R1-thin is not size-neutral (over-corrects toward NEG) | executed check + wording |
| c2: marginal excess = size artefact; Biology "sufficient explanation" | about 59-74% absorbed by age band x size jointly; residual unresolved; age-within-band confounding is the leading alternative | wording (inherited outputs; arithmetic) |
| D7 premise "presence sublinear, rho -0.68" | reproduced; holds strongly only for high-incidence columns | executed (c1c2corr_bgcheck) |
| Aromatic "89% explained", "usage-mediated" | about 55-100% (57-89% at M3; 43-80% at M2); "usage-associated" | wording (arithmetic on logs) |
| Flank-CLR model (+0.000) as support | dropped (over-adjustment) | wording |
| "Central" window = non-germline | contains germline V/J residues | wording (germline knowledge, unverified) |
| H1 composition exploratory SUPPORT | stands; not separable from usage; "intrinsic" unsupported | wording |
| "184 columns" headline; bootstrap CIs; NaN CIs; positive control | 150 cols; conditional/optimistic; NaN retained; existence demonstration | wording |

## 6. Unresolved
1. H12 is borderline. The calibrated nominal p is 0.014, but the Bonferroni MC95 straddles 0.05 at its lower end. The calibration ignores family dependence, and the COVX version is approximate.
2. The cycle-2 residual excess after age band x size stratification is unexplained. S1/S3 do not separate age from size, and continuous age/size conditioning was not run; this belongs to the cycle-3 design.
3. The thinning bias was measured per repertoire by incidence bin. Whether it fully accounts for the thinned NEG excess at 1e-2/1e-3 was not tested column-wise.
4. Whether the aromatic shift exists within usage is the germline-matched cycle-4 analysis (parallel delegation). Germline motif positions in section 3 are unverified here.
5. Family structure is unrecoverable throughout.

## Artifacts
- Results (/workspace/results/statistics/):
  - c1c2_corrections.md (this report)
  - c1c2corr_lrt_boot.json and .tsv
  - c1c2corr_thin_sizecheck.json and .tsv
  - c1c2corr_bgcheck.json
- Code and logs (/workspace/work/statistics/):
  - c1c2corr_lrt_boot.py and .log
  - c1c2corr_thin_sizecheck.py and .log
  - c1c2corr_bgcheck.py and .log
  - c1c2corr_cache/lrt_boot_state_COV.npz (B=2000) and lrt_boot_state_COVX.npz (B=300)
