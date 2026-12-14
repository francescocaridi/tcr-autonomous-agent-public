# C1x results: H1 (CDR3b length/composition), H2 (TRBV/TRBJ usage), H3 (covariates vs TCR), H5 layer

Cycle 1. Statistics. D3 (interrupted before handback) completed by D5 (continuation; no completed computation re-run).
Report written 2026-12-05 by D5. NOT yet reviewed. Frozen plan: /workspace/work/statistics/c1x_plan_FROZEN.md
(frozen 2026-12-05T01:32:12Z, unchanged). Unit = repertoire (n=908; 298 T1D / 610 NEG). Repertoires are assumed
independent, but family structure (FDR/SDR relatives of T1D probands) cannot be recovered. Everything here is exploratory
discovery on a single dataset. Internal CV is NOT independent validation.

Provenance tags: **[D3-out]** = complete D3 output files. **[D3-log]** = numbers that exist ONLY in the interrupted
work/statistics/c1x_posthoc.log (c1x_posthoc.json was never written; the lines are transcribed verbatim into
c1x_posthoc2_aromatic.json -> "inherited_c1x_posthoc_log_verbatim"). **[D5]** = new D5 scripts/outputs.
Effects are in SD units of the feature (T1D minus comparator), from OLS with HC3 SEs, unless stated otherwise.

## 1. Executed vs planned

| Script (work/statistics/) | Status | Evidence |
|---|---|---|
| c1x_features_pass.py (label-free) | completed | log ends "done in 377.7s"; 908/908 repertoires match the D2 audit |
| c1x_cv.py full | completed | c1x_cv_full.log ends "CV done in 1024.7s"; c1x_cv.json/_auc.tsv/_delta.tsv |
| c1x_assoc.py | completed | c1x_assoc.log ends "association done in 7.3s"; c1x_assoc.tsv, _summary.json, _block_lrt.tsv |
| c1x_posthoc.py | **INTERRUPTED** | log stops after "repeat 20261210 (2106.2s)". Sections 1-3 complete. Section 4: primary seed + 5/9 repeats. Section 5 never ran. No JSON/TSV written |
| c1x_posthoc2_aromatic.py time / full [D5] | exit 0 / exit 0 | 0.8 s / 71.2 s wall. Log ends "posthoc2 (full) done in 71.2s" |
| c1x_posthoc2_checks.py [D5] | exit 0 | 0.9 s. Log ends "checks done in 0.9s" |
| c1x_posthoc2_inspect.py [D5] | exit 0 | read-only inspection of inherited JSON/caches (no statistics) |

The inherited scripts recorded no exit codes; "completed" means the log ended normally and the outputs were written.
Every item in frozen-plan sections 4-6 was executed: per-feature M0/M1/M2, BH/Holm, block LRTs (none/COV/COVX), interactions,
19 CV models, 10 fold-seed repeats for all models, 100 permutations, subsets, group display, and S1-S8.
NOT executed: the 4 differential-penalty repeats, seeds 20261211-20261214 (post hoc; see 5.3). D5 judged them low-value:
the decision-relevant primary-seed CI already exists, and about 20 min of compute would add little.

## 2. Frozen decision-rule outcomes (confirmatory-style readouts of the frozen plan) [D3-out]

| Rule | Outcome | Numbers |
|---|---|---|
| H1 length (mean PL junction length; M1) | **INCONCLUSIVE** | M1 -0.025 [-0.182, +0.131] p=0.75. Not significant, and the lower bound -0.182 < -0.15, so not "weakened" |
| H1 composition (F1 q<0.05 at M2 + same sign vs CTRL and vs FDR at M1) | **exploratory SUPPORT** | aa_F +0.212 (q=0.029), aa_W +0.205 (q=0.033), aa_Y +0.159 (q=0.029), aromatic_frac_central +0.215 [+0.102, +0.327] (q=0.0073). Subset M1 aromatic: vs CTRL +0.421, vs FDR +0.312 |
| H2 marginal usage | **association** | 16/41 F2 features q<0.05 at M0 (Holm 9) |
| H2 covariate/HLA-conditional | **not supported** | 0/41 at M2. Block LRT beyond COV: V p_bonf=0.18, J p_bonf=1. HLA-explained: 2/2 M1 hits lost at M2; median abs(b_M2/b_M1)=0.53 |
| H3 discrimination beyond COV (paired bootstrap of primary dAUC) | **WEAKENED** | dAUC(COV+T_H12 - COV) = -0.0084 [-0.0296, +0.0121]. Upper bound < 0.02. 10-repeat mean -0.0044 (SD 0.0054) |
| H3 association beyond COV (H12 block LRT) | **SUPPORTED (association)** | LR=107.7, df=68, p=0.0015, Bonferroni(5) p=0.0077 |
| S6 sensitivity: COVX+T_H12 - COVX (rule applied for information) | INCONCLUSIVE | +0.0114 [-0.0033, +0.0271]; repeat mean +0.0126 (SD 0.0045), 10/10 > 0 |

c1x_cv.py did not code the H3 rule. D5 applied it mechanically to c1x_cv.json (c1x_posthoc2_aromatic.json ->
frozen_H3_rule_application). The other outcomes come from c1x_assoc_summary.json.

## 3. Key results of the frozen analyses [D3-out]

### 3.1 In-sample association (marginal M0; conditional M1 = age spline + sex + depth + batch; M2 = M1 + HLA)
- H1 primary, mean PL length: M0 +0.195 [+0.055, +0.335] p=0.006 (+0.017 aa). M1 -0.025. M2 -0.028 [-0.193, +0.136].
  The marginal T1D lengthening disappears after age/depth adjustment. All sensitivities are null: S1 M2 -0.068, S3 -0.019,
  S4 <18 -0.003 / >=18 -0.025, S8 -0.029, T1D-vs-CTRL M1 -0.013, T1D-vs-FDR M1 -0.030. Length SD: M0 +0.359 -> M1 -0.051.
- F1 (37 tests), BH q<0.05 count: M0 24, M1 9, M2 4. F2 (41): M0 16, M1 2, M2 0. F3 V-gene (55): M0 20, M1 5, M2 1.
- Aromatic fraction (central [4, L-4), unique-weighted): M0 +0.669, M1 +0.334, M2 +0.215 (raw +0.00097 on a mean of
  0.0822, about +1.2% relative; SD 0.0045). M2 is stable in S1 non-batch (+0.211), S3 HLA-complete (+0.224) and S8
  (+0.215), and at M1 in S4 <18 (+0.272) and >=18 (+0.383). Group display (M1): T1D-CTRL +0.41, T1D-FDR +0.30,
  T1D-SDR +0.48 ("disease-like" by the frozen pattern rule).
- Interactions label x HLA-high-risk and label x age<18: 0/78 q<0.05 each (min p 0.012).
- Block LRTs. Marginal (M0): all blocks p < 1e-8 (H12 LR=258.6, df=68). Beyond COV: LEN p_bonf 0.96, AA 0.068, V 0.18,
  J 1, H12 0.0077. Beyond COVX (Newton not converged, approximate): AA 0.024, H12 0.0023.

### 3.2 CV discrimination (pooled OOF AUC, primary seed, grouped bootstrap 95% CI; 10-seed mean +/- SD)
| Model | AUC [CI] | repeats | Model | AUC [CI] | repeats |
|---|---|---|---|---|---|
| AGE | 0.771 [0.737, 0.801] | 0.769+/-0.004 | T_AA | 0.729 [0.695, 0.761] | 0.731+/-0.006 |
| HLA | 0.678 [0.640, 0.713] | 0.690+/-0.007 | T_H12 | 0.740 [0.705, 0.771] | 0.744+/-0.007 |
| COV | 0.811 [0.780, 0.840] | 0.811+/-0.005 | COV+T_H12 | 0.802 [0.771, 0.831] | 0.807+/-0.008 |
| COVX | 0.806 [0.774, 0.835] | 0.810+/-0.006 | COVX+T_H12 | 0.817 [0.787, 0.845] | 0.823+/-0.006 |

- Block increments over COV (primary seed): LEN -0.011 [-0.021, -0.000], AA -0.013 [-0.029, +0.005], V -0.019 [-0.038, -0.000],
  J -0.027 [-0.043, -0.012]. COV - AGE = +0.040 [+0.014, +0.066].
- Permutation (T_H12, 100 permutations, full pipeline): null mean 0.501 (SD 0.029, max 0.575); observed 0.740; p_emp = 0.0099
  (= 1/101, the minimum attainable). The pipeline is calibrated. TCR-only discrimination can still encode age/HLA/depth.
- Evaluation subsets for COV+T_H12: non-batch 0.804, batch-only 0.796, drop pair member 0.801.
- Subset refits. T1D vs CTRL (n=429): COV 0.882 [0.844, 0.915], T_H12 0.797, COV+T_H12 0.805; dAUC -0.077 [-0.117, -0.039]
  (CI from the post hoc fix, [D3-log]). T1D vs FDR (n=731): COV 0.803 [0.770, 0.835], T_H12 0.712, COV+T_H12 0.780;
  dAUC -0.023 [-0.048, +0.002].

### 3.3 Distinctions
- **Marginal vs conditional.** The marginal associations are large and broad: length, composition, V/J, all blocks
  p < 1e-8. Most of them come from covariates, chiefly age, then HLA. What survives at M2 is the central aromatic
  composition (4 features) and the joint H12 block LRT. V/J usage has no conditional association.
- **In-sample association vs CV discrimination.** The H12 association beyond COV (p_bonf 0.0077) does not translate into
  out-of-sample gain over covariates (WEAKENED). These are compatible: a conditional effect of about 0.2 SD implies an
  expected dAUC of only about 0.003-0.008 (5.6), which is below the resolution of this design.

## 4. Deviations from the frozen plan (all POST HOC, chosen after real-label results)
1. Scripts were split into c1x_cv.py and c1x_assoc.py (the plan named a single c1x_analysis.py). No change in content.
2. The c1x_cv.py fold-identity check failed because it parsed a "fold" column absent from c2_folds.tsv. Re-checked in
   c1x_posthoc.py section 1: 908/908 identical to c2 column fold_seed20261205 [D3-log].
3. **Subset-bootstrap bug** (c1x_cv.py). The grouped bootstrap for subset CV resampled ALL members of a group. That
   included out-of-subset members of the 3 anomalous cross-group pairs, whose OOF score is NaN, so the T1D-vs-CTRL CIs
   were NaN. Fix (c1x_posthoc.py section 2): restrict group members to the subset. Point AUCs were reproduced exactly, the
   CIs are now finite, and the T1D-vs-FDR CI is unchanged [D3-log]. c1x_cv.json still contains the NaN CIs.
4. **Separation diagnostic.** Perfectly separating binary columns: sexNA (n=1, NEG) in COV; DRB1*15:03 (n=24, all NEG)
   in COVX. Re-running the LRTs without them leaves them unchanged: COV H12 LR 107.6, p_bonf 0.0079; AA 0.068; COVX H12
   0.0018, AA 0.021 [D3-log]. The max abs(std beta) of about 50 seen in all COV-based fits is NOT separation. It is the
   collinear age-spline basis (age_s2 +50, age_s1 -43; condition number of the standardised design 347). The COVX
   non-convergence goes with large opposite coefficients on the near-duplicate columns DQA1*05:01 and DQA1*05-group
   [D5, B8]. COV-based LRTs are reliable. COVX-based LRTs are approximate.
5. **Differential-penalty CV sensitivity** (c1x_posthoc.py section 4). This addresses the design limitation in 5.3.
   Primary seed [D3-log]; 5/9 repeats [D3-log], summarised by D5.
6. **Aromatic decomposition** (the planned c1x_posthoc.py section 5, executed by D5 as c1x_posthoc2_aromatic.py), plus D5
   additions B1-B8 and verification checks C1-C3 (sections 5.4-5.7).
7. Unplanned near-absent V-gene prevalence (c1x_assoc.py): null (min q=0.49; c1x_near_absent_vgene_UNPLANNED.tsv).

## 5. Post hoc results (exploratory; nominal CIs for selected effects; not multiplicity-adjusted)

### 5.1 Subset CV with corrected bootstrap [D3-log]
T1D vs CTRL: AGE 0.837 [0.796, 0.873], HLA 0.776 [0.722, 0.824], COV 0.882 [0.844, 0.915], COV+T_H12 0.805 [0.755, 0.852];
frozen dAUC -0.0767 [-0.1165, -0.0388]; differential-penalty dAUC -0.0063 [-0.0162, +0.0028].
T1D vs FDR: frozen -0.0232 [-0.0481, +0.0022]; differential-penalty -0.0011 [-0.0157, +0.0135].

### 5.2 Design limitation: single C in the frozen joint L2 model (material)
The frozen joint models apply one C to covariates and TCR features alike. COV alone chose C=100, the grid edge, in 4/5
folds. COV+T_H12 chose C=0.01 in 5/5 folds, so the covariates are heavily shrunk. The frozen dAUCs are therefore biased
downward: strongly in the T1D-vs-CTRL subset (-0.077 frozen vs -0.006 differential-penalty), modestly when pooled.
It does not change the H3 conclusion (5.3).

### 5.3 Differential-penalty CV (covariates multiplied by s in {1, 10, 100}; C and s tuned by inner CV)
Primary seed [D3-log]. COV+T_H12: 0.8130 [0.7827, 0.8417], dAUC vs COV +0.0023 [-0.0106, +0.0157], P(d<=0)=0.37;
s=100 chosen in 4/5 folds. COV+T_AA +0.0075 [-0.0019, +0.0178]. COV+T_LEN +0.0050 [-0.0020, +0.0123].
COV+T_V -0.0111 [-0.0257, +0.0040]. COVX+T_H12 0.8172 (s=1 in all folds, i.e. the frozen model), +0.0114 [-0.0033, +0.0271].
Repeats: INCOMPLETE, 6/10 seeds (20261205-20261210); the summary is [D5], computed from the log values. COV+T_H12_diffpen - COV:
mean +0.0042, SD 0.0072, range [-0.0059, +0.0132], 4/6 > 0. COVX+T_H12_diffpen - COVX: +0.0091, SD 0.0036, 6/6 > 0.
Reading (post hoc): with a fair covariate penalty there is still no detectable gain over COV. The primary upper bound
(+0.016) is below 0.02, so the frozen WEAKENED outcome is robust to the design limitation.

### 5.4 Aromatic decomposition [D5] (pooled central-unique aromatic unless stated; c1x_aromatic_decomposition_POSTHOC.tsv)
Verification: the M0/M1/M2 estimates reproduce c1x_assoc.tsv to 4 decimals (+0.6686/+0.3345/+0.2147).
| Adjustment | effect [95% CI] | Adjustment | effect [95% CI] |
|---|---|---|---|
| M2 | +0.215 [+0.102, +0.327] | M3 = M2 + COVX extras | +0.167 [+0.068, +0.265] |
| M3flex (age deciles + depth RCS) | +0.174 [+0.073, +0.275] | M3 + flank aromatic | +0.169 [+0.070, +0.268] |
| rank-INT outcome, M2 | +0.227 [+0.110, +0.343] | M3 + LEN raw fractions | +0.159 [+0.061, +0.258] |
| M3 + J raw fractions | +0.085 [+0.016, +0.155] | M3 + V-family raw fractions | +0.097 [+0.012, +0.183] |
| M3 + V-gene raw fractions | +0.046 [-0.037, +0.129] | M3 + V-gene + J | +0.040 [-0.022, +0.103] |
| M3 + VJ + LEN (CLR, V family) | +0.072 [+0.002, +0.142] | **M3 + V-gene + J + LEN (raw)** | **+0.018 [-0.039, +0.075]** |
| M2 + V-gene + J + LEN (raw) | +0.044 [-0.016, +0.104] | M3flex + V-gene + J + LEN + flank CLR | +0.000 [-0.051, +0.052] |
- Usage explains composition. Within NEG, V-gene + J + length fractions explain R^2 = 0.90 (adjusted 0.88) of the central
  aromatic variance (J alone 0.66, V gene alone 0.60, length alone 0.27, M3 covariates 0.71) [D5, C3]. After usage
  adjustment the remaining T1D shift is +0.018 marginal SD, an 89% reduction from M3. In residual-SD units it is +0.06
  [-0.14, +0.27], so a modest usage-independent shift cannot be excluded.
- Residues at M3+VJ+LEN: F +0.098 [+0.003, +0.192], Y +0.059 [+0.002, +0.117], W -0.003 [-0.099, +0.092] (W is already null at
  M3: +0.094 [-0.024, +0.211]), G -0.043 [-0.121, +0.035].
- Region and weighting at M2: IMGT-CDR3 unique +0.171 [+0.054, +0.287]. Template-weighted composition is attenuated: central
  +0.089 [-0.042, +0.220], IMGT +0.086 [-0.039, +0.211]. The flank (germline-dominated positions 1-3 and L-4..L-2) shows
  no difference: M0 +0.044 [-0.092, +0.180], M2 -0.013 [-0.175, +0.148].
- Subsets (study group defines the subset only):
  - S1 non-batch: M2 +0.211 [+0.090, +0.331]; M3+VJ+LEN +0.044 [-0.027, +0.116]; raw usage +0.023 [-0.041, +0.088].
  - T1D vs CTRL: M2 +0.222 [+0.039, +0.405]; M3 +0.216 [+0.024, +0.409]; M3+VJ+LEN +0.062 [-0.124, +0.248].
  - T1D vs FDR: M2 +0.246 [+0.121, +0.370]; M3 +0.175 [+0.067, +0.283]; M3+VJ+LEN +0.076 [-0.001, +0.154].
  - Within NEG, FDR - CTRL: M1 +0.121 [-0.027, +0.269], M2 -0.094 [-0.240, +0.052]. No clear familial gradient.
- Fit checks [D5, C2]. Singleton columns (e.g. sexNA) give leverage-1 rows with zero HC3 weight. Some non-label coefficients
  had negative HC3 variance diagonals because the design is rank-deficient (pinv; this is the RuntimeWarning in S1, which
  went to stderr only). Label variances are positive. HC0 and classical SEs are within about 20% of HC3.

### 5.5 HLA carriers -> aromatic within label (M1 covariates) [D5 + C1 check]
NEG (n=610): HC3 joint Wald W=124.9, df=10, p=5e-22. Classical nested F=10.42 on (10, 579), p=2.8e-16. The 8
non-composite markers give F p=1.7e-13. T1D (n=298): W=43.9, p=3.4e-6; F=4.28 on (10, 269), p=1.5e-5. Single-marker
coefficients carry opposite signs on LD-linked markers (NEG: DRB1*03 +0.63, p=0.03, vs DQA1*05 -0.28, p=0.0009), so they
cannot be interpreted individually; only the joint test is meaningful. HLA genotype is associated with central aromatic
composition within each label. This fits the M1->M2 attenuation (0.334 -> 0.215) partly reflecting HLA shaping of the
repertoire. Caveat: relatives share HLA and TRB haplotypes, so this p-value is likely anti-conservative.

### 5.6 CV discrimination of the selected aromatic scalar [D5] (frozen pipeline; selection bias favours a gain)
The recomputed COV OOF scores and the 10 COV repeat AUCs equal the cached D3 values (max abs diff = 0).
COV+AROM 0.8134 vs COV 0.8107: dAUC +0.0027 [-0.0067, +0.0127], P(d<=0)=0.30. Across 10 seeds: mean +0.0055, SD 0.0040, 8/10 > 0.
The binormal expectation from the observed conditional effect is +0.0078 (M2; d=0.32 residual SD) and +0.0029
(M3+VJ+LEN; d=0.20). This is consistent with a real but tiny increment that this design cannot resolve.

### 5.7 COVX+T_H12 vs COV [D5] (best of 19 models vs primary baseline; winner's curse; mixes COVX extras with TCR)
+0.0065 [-0.0149, +0.0279], P(d<=0)=0.28. Across 10 seeds: mean +0.0117, SD 0.0042, 10/10 > 0. The seed SD reflects
partitioning only, not sampling, so this is not evidence of an increment. It is recorded for review.

## 6. Provenance of post hoc numbers
| Numbers | Source |
|---|---|
| Fold identity; subset CV + corrected CIs (5.1); separation-free LRTs (4.4); diffpen primary + 5 repeats (5.3) | [D3-log] work/statistics/c1x_posthoc.log only (verbatim copy in c1x_posthoc2_aromatic.json) |
| Diffpen 6-seed summary (mean/SD/range) | [D5] c1x_posthoc2_aromatic.json -> diffpen_repeats_from_log (parsed from the log + c1x_cv.json) |
| H3 rule application | [D5] c1x_posthoc2_aromatic.json -> frozen_H3_rule_application |
| Aromatic decomposition, flank, subsets, HLA within label, CV of the aromatic scalar, B7, B8 | [D5] results/statistics/c1x_posthoc2_aromatic.json, c1x_aromatic_decomposition_POSTHOC.tsv; log work/statistics/c1x_posthoc2_aromatic.log |
| HLA F-tests, SE/leverage checks, component decomposition, R^2 within NEG | [D5] results/statistics/c1x_posthoc2_checks.json; log work/statistics/c1x_posthoc2_checks.log |

## 7. Problems found in inherited D3 outputs
1. The subset-bootstrap bug (4.3). The NaN CIs remain in c1x_cv.json. Corrected values exist only in the log (transcribed).
2. The single-C design (5.2) biases the frozen joint-model dAUCs downward, materially so for the T1D-vs-CTRL subset. COV's chosen C
   sits at the grid edge (100) in 4/5 folds.
3. The block-LRT "max abs(beta) of about 50" flag is age-spline collinearity, not separation. COVX LRTs did not converge.
4. The H3 decision rule was not coded. c1x_posthoc.py opens its log in "w" mode, so re-running it would destroy the only record
   of sections 1-4. Do not re-run it.
5. The never-run section 5 Wald test included collinear composite markers. Checked by classical F: conclusion unchanged.

## 8. Limitations
- Family dependence cannot be resolved. Relatives share HLA, TRB germline haplotypes, environment and possibly processing.
  SEs, especially for within-NEG HLA and usage associations, may be anti-conservative.
- Over-adjustment. V/J/length usage may be a consequence of disease-associated selection, or co-selected with CDR3
  composition. "Beyond usage" estimates answer a different question from "is there a T1D difference".
- Age differs strongly by label (age-only AUC 0.77). Flexible age modelling did not move the estimate, but residual
  confounding remains possible. Disease duration, treatment, glycaemia, ancestry and true batch/run IDs are unavailable.
  The batch indicator is a proxy.
- Composition is from unique sequences (incidence). The template-weighted signal is weaker. Templates are not interpreted
  as abundance.
- Post hoc estimates are many looks at one selected effect, with nominal CIs. They carry no confirmatory weight.
- Linear adjustment for compositional usage (up to 184 columns, n=908). Position-resolved, J-stratified composition was
  not computed: the cache has no positions, and computing it needs a new pass over the raw data.
- Differential-penalty repeats are incomplete (6/10 seeds). Internal CV repeats share the same data.

## 9. Interpretation requiring biological review, and next step
- Observation: T1D repertoires carry a small, covariate-conditional excess of aromatic residues (F/Y; W less robust) in
  the central CDR3b. M2 +0.21 SD, about +0.1 percentage points on 8.2%. It holds against both comparator groups and
  survives batch exclusion, HLA completeness, pair removal, flexible age/depth and a rank transform. FDR show no
  intermediate gradient.
- Post hoc: the excess coincides with an aggregate shift in V-gene/J usage. Each shift is individually non-significant,
  but they are jointly aligned, and usage plus length explain about 90% of aromatic variance between repertoires. The
  aromatic difference is therefore NOT demonstrably intrinsic to CDR3 beyond germline usage. Possible readings:
  (a) disease- or HLA-associated selection on whole TCRs; (b) inherited TRB germline variation; (c) technical V/J
  assignment differences. Mechanism and antigen specificity are not established. HLA genotype relates to this
  composition within both labels.
- None of this yields CV discrimination beyond covariates (H3 WEAKENED; post hoc gains are all at most about 0.01 and
  not distinguishable from 0).
- Recommended next step if this thread continues (one new label-free raw pass, about 7 min): compare composition WITHIN
  V-gene x J x length cells (e.g. aromatic content of N/D positions within cells, aggregated per repertoire). This
  tests directly for a CDR3-intrinsic shift beyond usage. The expected gain is modest, so it should be weighed against
  distinct cycle-3 hypotheses.
