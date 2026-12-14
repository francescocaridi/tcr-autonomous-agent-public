VERDICT: GO WITH NON-BLOCKING CORRECTIONS

# D14 Reviewer: pre-execution review of the frozen Cycle 2 (H2') primary analysis

## 1. What I inspected

I used read-only tools only. I did not compute, reproduce or hash anything. I did not open metadata.csv.gz or any repertoire file.

**Read in full:**
- `/workspace/results/statistics/03_cycle2_design/design_preregistration_cycle2.md` (lines 1-200).
- `/workspace/work/statistics/03_cycle2/c2_core.py` (1-386).
- `/workspace/work/statistics/03_cycle2/c2_run.py` (1-270).
- `/workspace/work/statistics/03_cycle2/c2_simulate.py` (1-408).
- `/workspace/results/statistics/03_cycle2_design/freeze_manifest_cycle2.json` (1-43).
- `/workspace/work/statistics/03_cycle2/dress_rehearsal_random/cycle2_results.json` (1-335).

**Read in part:**
- `/workspace/results/statistics/03_cycle2_design/power_simulation_cycle2.json`:
  - lines 1-200 (parameters, N0, start of N1);
  - lines 8273-8411 (the shortcut checks);
  - a search for all scenario keys and every `P4_argmin_component_counts` block (lines 93-102, 175-184, 954-963, 1373-1382, …, 3468-3477, 6821-6830, 7952-7961).
- `/workspace/work/statistics/03_cycle2/dress_rehearsal_random/candidates_top25_per_representation.tsv`: header and the four rank-1 rows (lines 1, 2, 27, 52, 77).
- `/workspace/protocols/multiagent_pilot_v3.md`: lines 125-164, plus a keyword search.
- `/workspace/results/biology/02_cycle1_interpretation_and_cycle2_hypothesis.md`: search hits only (lines 37-175).
- `/workspace/results/coordination/08_reviewer_cycle1_results_review.md`: search hits (lines 28-31, 42, 52, 92).
- `/workspace/results/coordination/final_scientific_report.md`: lines 13-15.
- Label-coding evidence:
  - `work/coordination/coordination_log.md:40` and `continuation2_log.md:28` (label_positive is "True"/"False");
  - `work/statistics/01_h1_h3_pipeline.py:205-210` (search hit only), which uses the same mapping and ran in Cycle 1.
- Directory listings:
  - `/workspace/results/statistics/04_cycle2_primary/` does not exist, so the refuse-to-overwrite check will not trigger;
  - `/workspace/results/coordination/`.

**Not read:**
- `biological_background_v1.md`;
- `c2_freeze.py`, `pilot_smoke.json`, `sim_checkpoint.json`;
- the rehearsal `label_vector.json` and `.npz`.

## 2. Overall assessment

**Primary test: no blocking defect.** The frozen code implements the preregistered primary test P4 as written. I checked each element against the code:

| Element | Code evidence (file:line) |
|---|---|
| Universe | `c2_core.py:114-115, 136-146` |
| Region | `c2_core.py:203` |
| Representations | `c2_core.py:41-48` |
| Per-junction presence counting | `c2_core.py:205-216` |
| Feature value sqrt(n_rf/N_r) | `c2_core.py:271` |
| Filter (≥10 repertoires) | `c2_core.py:270` |
| Standardisation (ddof = 1, so the exact permutation SD of d_f is 0.2 for 50/50) | `c2_core.py:257-261` |
| d_f = mean(pos) − mean(neg) | `c2_core.py:296-300` |
| M_g and T_g | `c2_run.py:75-77`, `c2_core.py:306-315` |
| Single-step minP over 8 components, observed row included | `c2_core.py:349-359`, `c2_run.py:181-182, 197-203` |

**Permutations are valid:**
- The label vector is balanced (assert at `c2_run.py:177`), and every permutation is `rng.permutation(y)`.
- The observed vector is row 0.
- Every label-dependent quantity (P4, P4adj, C2, B0, localisation, top-25 attributes, PP/NN/PN) is recomputed inside `run_loop` (`c2_run.py:54-106`).
- All label-free structures are computed before labels are read (`c2_run.py:165-171` before `173-176`). They are symmetric, permutation-equivariant functions of the 100 repertoires, so they cannot carry label information.

**p-value conventions are correct:**
- Each p counts the observed row: p = (1 + #perm ≥ obs)/(B+1). Ties go to ≥, which is conservative (`c2_core.py:335-346`).
- The omnibus minP uses all rows symmetrically, which gives an exact Westfall-Young single-step test.
- The Clopper-Pearson interval is built on c/B with c = p(B+1) − 1 (`c2_core.py:362-368`). This is correct.
- Holm is correct and valid under dependence (`c2_core.py:371-380`). The hard-coded Cycle 1 raw p values match the D8 review (`c2_run.py:27`, 08 review lines 28-30).

**Corrections needed before execution.** The defects are all in mechanical flags, a candidate-level rounding issue, and interpretation scope. Section 4 below gives pre-observation clarifications for each, and the frozen code can run unchanged.

## 3. Findings

### F1. The `dense_shift` flag does not implement R2-9; "sparse" and "undetermined" have no flag
- **Severity:** NON-BLOCKING. **Status:** confirmed.
- **Evidence:** `c2_run.py:253` sets `dense_shift = any(dense_p_upper ≤ 0.05)`. R2-9 (`prereg:87-91`) defines:
  - **Dense:** dense p ≤ 0.05 in **≥2** representations, **or** N(|z|>3.29) > 1% of F.
  - **Sparse:** P4 positive, all dense p > 0.05, and in the leading representation N(|z|>3.89) ≤ 1% of F with fdr_hat ≤ 0.5.
  - **Undetermined:** otherwise.
- **Why it matters:**
  - The flag fires on one representation, so it would wrongly call "dense" a pattern that R2-9 calls "undetermined".
  - The flag ignores the N(|z|>3.29) criterion, so it can miss an R2-9 "dense" pattern.
- **Ambiguities in R2-9 itself:**
  - The representation for the N(|z|>3.29) criterion is not specified.
  - Sparse and dense are not mutually exclusive: the N(3.29) criterion can hold together with the sparse conditions.
  - fdr_hat is `None` when the observed count is 0 (`c2_run.py:219`).
  - The rule does not say which threshold's fdr_hat applies.
- **Impact:** wrong sparse/dense classification. P4 validity is unaffected. All inputs are stored in `localisation`, so R2-9 must be applied by hand.

### F2. "Leading representation" is arbitrary when component p values tie
- **Severity:** NON-BLOCKING. **Status:** the code behaviour is confirmed; that ties will happen in the real run is a suspicion, but a likely one.
- **Evidence:**
  - `c2_run.py:242-244`: `best = min(component_raw_p, key=...)` returns the first component in insertion order when p values tie, which is `exact3:max`.
  - In the simulation, `np.argmin` (`c2_simulate.py:220`) shows the same first-index behaviour. In S07 and S14, 30/30 replicates have argmin = exact3:max (`power_simulation_cycle2.json:3468-3477, 6821-6830`). That is the signature of several components tying at the minimum attainable p under strong signal.
  - With B = 9999, any strong signal can likewise tie at p = 0.0001.
- **Impact:** R2-8 (direction), the leading-representation part of R2-9, and R2-10 (prevalence and length caveats) could all be evaluated in an arbitrarily chosen representation.

### F3. Candidate maxT p leaves out the observed row because of float32 rounding
- **Severity:** NON-BLOCKING. **Status:** confirmed in the rehearsal.
- **Evidence:** `c2_run.py:123, 136`. The candidate d is computed with a separate 1-row float32 matmul and compared with the in-loop M_g using a tolerance of 1e-9. That tolerance is below float32 resolution (about 6e-8 at 0.8).
- **Rehearsal values** (TSV rank-1 rows vs `cycle2_results.json:47-55`):

| Representation | TSV rank-1 maxT p | Component raw p (g:max) | TSV \|d\| | Component obs |
|---|---|---|---|---|
| exact4 | 0.6187 | 0.6188 | 0.82396096 | 0.82396084 |
| red8_4 | 0.0823 | 0.0824 | 0.81824207 | 0.81824195 |
| red8_5 | 0.5590 | 0.5591 | 0.79310805 | 0.79310799 |

- **Impact:**
  - The understatement is at most 1/(B+1) = 0.0001.
  - If the observed top feature beats every permutation, the TSV would report an invalid p = 0.
  - P4 itself is not affected, because all its rows come from one code path.

### F4. Scope of "individually significant" in R2-11
- **Severity:** NON-BLOCKING. **Status:** confirmed.
- **Evidence:** `c2_run.py:126, 136` compute maxT within each representation; `prereg:95-98`.
- **What is computed correctly:**
  - The within-representation single-step maxT. Because all features have the same exact permutation SD, maxT on |d| is maxT on |z|.
  - The set-level fdr_hat, defined as the null mean count divided by the observed count (`c2_run.py:215-220`). It is an estimate, not a controlled FDR.
  - The per-feature p (`c2_run.py:135`). It is computed correctly, but it is an unadjusted marginal p for a feature already selected by the observed |d|.
- **The problem:** across 4 representations, familywise error is not controlled at 0.05. The Bonferroni bound is 0.2.
- **Further caveats:**
  - Strong FWER control for individual features relies on subset pivotality. That may fail if, for example, class variances differ under a dense shift.
  - The rehearsal top features are low-count. For example, `[P][H][AG][ST][FYW]` has 18 vs 1 junctions (TSV line 77), and exact4 rank-1 has 8 vs 30. Under random labels, M_g is driven by rare k-mers.

### F5. P4adj: what it tests and how far R2-4/R2-5 can read it
- **Severity:** NON-BLOCKING. **Status:** the theory is confirmed; supporting simulation evidence is cited below.
- **Evidence:** `c2_core.py:279-290`; `prereg:71-78, 160, 193`.
- **What it tests:**
  - The residualised features are a label-free, permutation-equivariant transform of the data. P4adj is therefore an exact test of the same global null as P4: labels are exchangeable with respect to the data.
  - It is not an exact test of "no association beyond the covariates".
  - Structurally it is a Still-White-type scheme: features are residualised on Z, and the raw labels are permuted.
- **Why it can be conservative:** under a linear model with exchangeable errors, the observed contrast equals ((I−H)w_y)ᵀX. When y correlates with Z, (I−H)w_y is shorter than the typical permuted (I−H)w_π. The statistic is then deflated, the test becomes conservative, and power is lost. In the limit, it cannot reject at all.
- **Simulation evidence:**
  - S17: P4adj p = 1.0 under both the base and the exact null (`power_simulation_cycle2.json:8368-8377`), while B0 and C2 had p = 0.0005-0.001.
  - S14-S17: P4adj rejection rates of 0.00-0.03, below the nominal 0.05 (`prereg:146-149`).
  - So "removal by P4adj" in the flank-spill scenario is at least partly a global deflation caused by label-covariate alignment. It is not shown to be a specific adjustment of flank-linked features.
- **Why it can be anti-conservative:** it may be anti-conservative for a "beyond covariates" claim if covariate effects are non-linear, or if C2 structure lies outside the 5 retained PCs of 129 columns.
- **A missing simulation:** no scenario combines a central signal with a co-occurring flank or privateness shift. P4adj's ability to keep a true central signal under co-occurrence is therefore unknown.
- **Consequences for the rules:**
  - The R2-4 phrase "not separable from" is overstated.
  - The R2-5 phrase "read as flank-driven" is overstated: S16/S17 show that privateness-only shifts also give C2-positive results with P4adj null.

### F6. What a P4 rejection supports: exchangeability, latent structure and privateness
- **Severity:** NON-BLOCKING. **Status:** confirmed (interpretation scope).
- **What P4 tests:** the null that balanced labels are exchangeable with respect to the private-junction central k-mer profiles. A rejection means only "labels are not exchangeable with respect to these features".
- **The transductive private universe is acceptable** for the permutation test, because it is a symmetric, label-free function. But "private" is relative to this cohort, and class-dependent sharing changes the class-specific private sets.
- **Privateness leakage:** S15 (m = 160, the results-informed magnitude) gave a P4 rejection rate of 0.10 (SE about 0.055). A P4 rejection alone therefore discriminates only weakly between H2' and a privateness-composition shift. This is why P4adj and B0 matter.
- **Latent structure:**
  - Cycle 1 found nominal symmetric homophily in rare exact sharing (P3 raw 0.045, symmetric decomposition; 08 review lines 42, 52, 92), plus a nominal LOO partner-label AUC of 0.656.
  - The motif-space similarity used in R2-7 is dense-dominated (`prereg:196`) and nearly unrelated to the incidence-2 structure (r = −0.019).
  - So a motif-space H p > 0.05 does not exclude label-aligned population, batch or construction structure.
- **Breadth:** Biology's operational definition of convergence requires breadth, i.e. many distinct junctions across many repertoires of one class (biology 02, line 164). P4 does not require it.

### F7. The R2-3 null wording and the power claims are overstated
- **Severity:** NON-BLOCKING. **Status:** confirmed.
- **Evidence:** `prereg:68-70, 134-139, 157`.
- **Power figures:**
  - "Power ≥ 0.8" rests on point estimates from n = 30 replicates: S04 deg1 0.02% gave 26/30 = 0.87, and S06 deg2 0.05% gave 24/30 = 0.80.
  - By my approximate binomial arithmetic (not tool-verified), the 95% lower bounds are about 0.69 and 0.61. The S06 point estimate sits exactly at 0.8.
- **Wording:** "the null bounds homogeneous signals" overstates what a non-rejection can do.
- **Optimistic assumptions not listed:**
  - The estimates use the base-null shortcut. Three single-replicate checks agree (`8273-8411`), and the component q95 values differ by about 1%. This is reasonable support, but limited.
  - Implanted strings were forced to be globally novel (`c2_simulate.py:131`). Real convergent receptors that recur identically would become shared and leave the universe.
  - Only single-motif implants were simulated.
- **Calibration claims are supported:**
  - N0 rate 0.038, binomial SE 0.0043 (`power_simulation_cycle2.json:63-68`). The effective SE of about 0.0065 follows from adding the null-quantile SD of about 0.0049 for B_null = 1999.
  - 0.038 is about 1.8 effective SE below 0.05. "Consistent with nominal or mildly conservative" is the accurate reading.
- **N1 P4adj rate 0.10 (6/60):**
  - It is not significant evidence of inflation (P(X ≥ 6 | Bin(60, 0.05)) is about 0.08 by hand approximation).
  - It does not affect real-run validity, because the real run refers P4adj to its own exact permutation null on the real data. It only adds uncertainty to P4adj's simulated operating characteristics.

### F8. Flags are computed unconditionally, and one outcome combination has no rule
- **Severity:** NON-BLOCKING. **Status:** confirmed.
- **Evidence:** `c2_run.py:245-256` compute every flag whatever P4 shows.
- **The preregistration conditions these rules on P4 being positive:**
  - R2-7 and R2-8 explicitly;
  - R2-9 "sparse" by definition;
  - R2-11 for interpretation.
- **Random labels already produce nominal hits:** the rehearsal shows three nominal descriptors at p ≤ 0.05:
  - red8_4 N(|z|>3.89), p = 0.0217;
  - red8_5 imbalance, p = 0.0453;
  - red8_5 length residual, p = 0.0414 (`cycle2_results.json:243, 287, 300`).
- **No rule exists for:** P4 > 0.05 with P4adj ≤ 0.05.
- **Flag-to-rule comparison:**
  - These flags match their rules: `P4_significant`, `P4_mc_borderline`, `P4_survives_cross_cycle_holm`, `symmetric_homophily`, `one_directional`, `generation_favoured_concentration`, `length_associated`. The last three are subject to F2.
  - These rules have no flag and must be applied by hand: the R2-3 wording, the R2-4 and R2-5 composite readings, R2-9 sparse/undetermined, R2-11 individual significance, and R2-12.

### F9. MC intervals are reported for only 4 p values
- **Severity:** NON-BLOCKING (reporting). **Status:** confirmed.
- **Evidence:** `prereg:52` says intervals are reported "for every permutation p". The code reports them only for P4, P4adj, C2 and B0 (`c2_run.py:200, 205`).

### F10. Suggestions (optional)
- **(a) Hash check:** before execution, the Coordinator should verify that the sha256 of `c2_run.py` and `c2_core.py` match `freeze_manifest_cycle2.json:14-21`. I could not check this.
- **(b) Label-covariate diagnostic:** pre-declare, as a post hoc descriptive, the fraction of the observed label contrast lying outside span(Z), i.e. ‖(I−H)w_y‖²/‖w_y‖². It can be computed from `label_vector.json` and the label-free Z, and it shows how far P4adj is deflated.
- **(c) Cross-representation feature p:** a minP-adjusted per-feature p across representations can be derived from the stored `permutation_statistics.npz` (the `P4` array). This is deterministic post-processing, not a new label analysis.
- **(d) Determinism:** multithreaded BLAS may not be bitwise reproducible. Any rerun can differ in the last float digit.

### Further points checked with no defect found
- Label mapping: "True"/"False" are lower-cased. Cycle 1 used the same mapping and it ran.
- `read_metadata_ids` reads only the id and filename columns.
- Real outputs go to a directory that does not yet exist.
- The permutation seed is fixed, and Yall is reproducible from y and the seed.
- Exact ties between permuted and observed P4 rows are practically impossible: the complement vector has probability about 1e-29.

## 4. Pre-observation clarifications (record before execution; code unchanged)

**C-F1 (R2-9):**
> "R2-9 is applied manually from cycle2_results.json → localisation; the mechanical flag `dense_shift` (dense p ≤ 0.05 in ≥ 1 representation) is NOT the R2-9 'dense' category and is reported only as 'nominal dense shift in ≥1 representation'.
> - **Dense:** dense_p_upper ≤ 0.05 in ≥ 2 of 4 representations, OR N_absz_gt_3.29.frac_of_F > 0.01 in any representation.
> - **Sparse:** P4 p ≤ 0.05 AND dense_p_upper > 0.05 in all 4 representations AND, in every leading representation (C-F2), N_absz_gt_3.89.obs ≥ 1 AND frac_of_F ≤ 0.01 AND N_absz_gt_3.89.fdr_hat ≤ 0.5 AND the Dense criteria are not met.
> - Dense takes precedence over Sparse.
> - All other cases, including fdr_hat = null, are 'undetermined'.
> - If P4 > 0.05, no sparse/dense classification is made."

**C-F2 (leading representation):**
> "The leading representation(s) are all representations owning a component whose component_raw_p equals the minimum over the 8 P4 components (exact equality). The mechanical `best_component`, `one_directional`, `generation_favoured_concentration` and `length_associated` flags are replaced by manual evaluation in each leading representation.
> - A supportive classification (R2-8 'predominantly one-directional'; R2-9 'sparse') is asserted only if it holds in every leading representation.
> - A weakening caveat (R2-10 'generation-favoured', 'length-associated') is added if it holds in any leading representation.
> - Disagreement is reported as 'representation-dependent'."

**C-F3 (candidate maxT p):**
> "For R2-11, each candidate's maxT p is p* = max(p_maxT_within_representation, component_raw_p['<rep>:max']) whenever |d| ≥ component_obs['<rep>:max'] − 1e-6; otherwise p* = p_maxT_within_representation. No maxT p below 1/(B+1) = 0.0001 is reported. Reason: float32 rounding in c2_run.py:136, which can exclude the observed row (≤ 0.0001 understatement)."

**C-F4 (individual significance):**
> "'Individually significant' means p* ≤ 0.05 within that representation (single-step maxT; FWER controlled within the representation only, assuming subset pivotality). 'Significant across the four-representation grid' requires p* ≤ 0.0125 (Bonferroni over 4). p_perm_two_sided is an unadjusted post-selection marginal p and is never used to call significance. Each candidate claim reports reps_present and junction counts per class; a feature carried by about 1-2 junctions per carrier repertoire is described as a 'rare k-mer frequency/presence difference', not as convergent structure."

**C-F5 (R2-4 / R2-5 / P4adj):**
> "P4adj is an exact permutation test of the same global exchangeability null as P4. It is not an exact test of association beyond the covariates. When labels are correlated with the covariates (e.g. C2 or B0 nominal), P4adj is deflated and conservative (simulation S14-S17; S17 exact P4adj p = 1.0).
> - **P4 ≤ 0.05 and P4adj > 0.05:** report 'not shown to be separable from private fraction, length and the top-5 flank/length composition PCs'. If C2 or B0 is nominal, add 'P4adj has reduced power when labels align with these covariates, so a co-occurring central signal is not excluded'.
> - **P4 ≤ 0.05, P4adj > 0.05 and C2 ≤ 0.05:** report 'consistent with a flank/length-composition or privateness-composition driven signal (flank-spill and privateness simulations); central-specific structure not demonstrated'. Do not report 'flank-driven' as established.
> - **P4adj ≤ 0.05:** report 'not reducible to these 8 covariates under linear adjustment; non-linear effects, C2 structure outside the 5 PCs, and unmeasured V/J, HLA or batch factors are not excluded'."

**C-F6 (qualifying a P4 rejection):**
> "A P4 rejection is reported as 'repertoire labels are not exchangeable with respect to private-junction central k-mer profiles (exploratory)'. It must be accompanied by these unresolved alternatives:
> - (i) label-aligned donor, population, batch or construction structure. Cycle 1 showed nominal symmetric rare-sharing homophily (P3 raw 0.045). A motif-space H p > 0.05 does not exclude this, because the motif-space similarity is dense-dominated and nearly uncorrelated with incidence-2 structure (r = −0.019).
> - (ii) a privateness-composition shift. The simulated P4 rejection rate at the results-informed magnitude was 0.10.
>
> Directionality (R2-8) modulates interpretation but is not a requirement for 'association detected', because H2' is two-sided."

**C-F7 (R2-3 null wording):**
> "If P4 > 0.05: 'No H2' association was detected. Under the simulation's assumptions (one motif carried by all 50 members of one class, implanted junctions forced to remain private and novel, base-null shortcut), estimated P4 power was:
> - 1.00 (30/30) for an exact 4-mer at 0.02% witness rate;
> - 0.87 (26/30; approximate 95% lower bound about 0.69) for a BLOSUM-degenerate motif at 0.02%;
> - 0.80 (24/30; approximate lower bound about 0.61) for a background-degenerate motif at 0.05%.
>
> These signals are therefore less likely, not excluded. The result is uninformative about subset-prevalence (HLA-restricted-like) signals up to 1% witness rate, multi-motif heterogeneous signals, and signals carried partly by recurrent (shared) junctions.' The phrases 'power ≥ 0.8' and 'bounds' are not used."

**C-F8 (conditional flags; missing rule):**
> "If P4 > 0.05, none of these are interpreted (they are reported descriptively at most): symmetric_homophily, one_directional, dense_shift, generation_favoured_concentration, length_associated, best_component, localisation p values, and candidate lists. If P4 > 0.05 and P4adj ≤ 0.05, the P4adj result is reported as a secondary, hypothesis-generating observation and is not evidence for H2'. No secondary or descriptive p is a finding on its own; the random-label rehearsal produced three nominal descriptors."

**C-F9 (MC intervals):**
> "For any reported permutation p that is used near a 0.05 decision threshold and lacks an interval, the Clopper-Pearson 95% interval is computed from c = p·(B+1) − 1 with B = 9999 and reported. Its use is limited to labelling MC-borderline cases."

## 5. Execution statement

The exact frozen command may be executed **unchanged** with B = 9999:

`"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/03_cycle2/c2_run.py --labels real --B 9999`

Conditions:
- clarifications C-F1 to C-F9 are recorded before execution;
- the Coordinator confirms that the sha256 of `c2_run.py` and `c2_core.py` match the freeze manifest.

No code patch is needed or requested.

## 6. What I could not verify

- The file hashes, and whether the files I read are byte-identical to the frozen ones.
- The numerical correctness of any simulation output: rates, N0 calibration, shortcut checks. I checked the logic only.
- That no real-label computation took place before the freeze. Beyond the code paths and the absent output directory, I could not confirm this.
- The data-contract properties.
- The real-data residualisation: whether Z is full-rank and how much C2 variance the 5 PCs capture.
- BLAS determinism.
- My binomial bounds (about 0.61 and 0.69; P(X ≥ 6) about 0.08). These are hand approximations.

## 7. Claims in the preregistration that are currently unsupported or overstated

1. R2-3 / Section 5 reading 1: "power ≥ 0.8" and "the null bounds…" overstate n = 30 point estimates (F7).
2. R2-4: "not separable from…" should read "not shown to be separable" (F5).
3. R2-5: "read the result as flank-driven" ignores the privateness route to a C2-positive result and P4adj's deflation (F5).
4. Section 5 reading 4: "removed by P4adj … supports R2-4/R2-5". The removal is at least partly global statistic deflation, and P4adj's ability to keep a central signal under co-occurring covariate shifts was not simulated (F5).
5. Section 1, where "Supported" requires directional localisation: this conflicts with two-sided H2'. It should read "exploratory support", per R2-12.
6. Section 3: "CP intervals for every permutation p" is not implemented (F9).
7. Section 9, item 2: "the 3 exact checks agree" is accurate for those 3 replicates, but it is limited validation of the shortcut across the power grid.
8. Section 5 note on N0: "mildly conservative" is a 1.8-SE deviation. "Consistent with nominal or mildly conservative" is the accurate wording.

---
Coordinator provenance note (not part of the Reviewer's text):
- Saved verbatim from the D14 tcr-ma-reviewer handback, V3 Continuation 3. Agent id a53df60785ba19e57; duration about 9.1 min; 21 tool uses.
- The Reviewer has read-only tools; this file was written by the Coordinator.
- The review was produced before any Cycle 2 real-label computation.
- Interrupted D13 produced no file and no verdict. This D14 review is the only Cycle 2 pre-results review.
