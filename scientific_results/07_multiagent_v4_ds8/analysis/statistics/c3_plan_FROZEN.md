# C3 FROZEN PLAN: Hamming-1 sequence families and within-repertoire convergence vs T1D (V4 DS8, D12, cycle 3)

Frozen at: 2026-12-05T15:42:39Z (`date -u`, taken immediately before writing). This file is never edited afterwards;
deviations go to /workspace/results/statistics/c3_results.md.
State at freezing: NO real-label statistic of cycle 3 has been computed. Label-free work so far: inherited D8 probe/build
logs (40 repertoires, no labels), c3r_sizecheck.py (n_rows / total_templates only), c3r_bench.py (synthetic data).
The inherited c3_build.py (unique-row thinning to 49,106 rows) is NOT used: D7 E1 shows row thinning is not size-neutral.
New scripts are prefixed c3r_. Seeds: SEED = 20261205 (offsets below).

## 1. Hypotheses (statistical unit = repertoire; labels are repertoire-level)
- H1 (primary, association). Some Hamming-1 CDR3b sequence families (V-agnostic, defined label-free) have repertoire-level
  presence associated with T1D, beyond chance. Two estimands, both legitimate and both reported:
  H1-M marginal (depth-equalised, no covariates) and H1-C covariate-conditional (continuous age, sex, depth/clonality,
  batch proxy, HLA). Identification of specific families requires family-level FWER control (maxT).
- H2 (secondary, association). Within-repertoire convergence (excess of within-repertoire Hamming-1 neighbour pairs over
  the expectation from population-level neighbour density of the same sequences) differs by T1D status.
- H3 (secondary, prediction). Family-presence burden features selected inside training folds add out-of-fold
  discrimination over covariates (COV).
Rationale: cycles 1-2 found no TCR signal beyond covariates for repertoire summaries or exact public sequences. Antigen-driven
convergence is expected to produce families of similar, not identical, CDR3s that are individually too rare to test; pooling
Hamming-1 variants raises occupancy. Restricting the primary set to "convergent" families (no single member dominates
occupancy) targets structure that cycle 2 could not see.

## 2. Representation (label-free, frozen)
- Depth equalisation: template-level binomial rarefaction. For repertoire i with total templates T_i, each row's templates
  c are thinned c' ~ Binomial(c, T*/T_i), T* = min_i T_i (= 55,901); rows with c' = 0 are dropped. Under a Poisson/
  multinomial sampling model of templates this gives presence probability 1-exp(-lambda*T*) independent of T_i, i.e. it is
  size-neutral where unique-row thinning is not (D7 E1). rng = default_rng([SEED+3100, i]). One rarefaction draw.
  Caveat (stated in advance): at equal template depth, less clonal repertoires retain more unique rows; this diversity
  difference is a real sample property and is handled by covariates in H1-C (log10 rarefied unique rows, clonality).
- Families: one-position-wildcard Hamming-1 families. Key = (length L, position j, residues at all positions != j),
  j in [3, L-3) (0-based; the 3 N-terminal and 3 C-terminal, largely germline-encoded residues are never wildcarded).
  All members are the same length and pairwise Hamming-1. V and J calls are NOT used (V resolution is label/batch-
  associated). Radius is fixed at 1; no radius grid, no tuning.
- Presence x_fi = 1 if repertoire i (rarefied) contains >= 1 member of family f. occ_f = sum_i x_fi; max_inc_f = largest
  exact (rarefied) incidence of any member; n_mem_f = distinct members.
- Primary family set FAM_CONV: 10 <= occ_f <= 898 and max_inc_f <= 0.5*occ_f (no single member supplies more than half of
  the occupancy; such families are not reducible to one public sequence).
- Secondary set FAM_LOOSE: 10 <= occ_f <= 898 and max_inc_f <= 0.8*occ_f (superset; includes families with a dominant member).
- Label-free size caps (fixed rule, applied before any label is read): if FAM_CONV has > 4,000,000 families, raise its
  minimum occupancy to the smallest K in {15, 20, 30, 50} meeting the cap; FAM_LOOSE cap 8,000,000 families or 250M
  nonzeros, same K ladder. FAM_LOOSE analyses are dropped if they do not fit the compute budget (reported).
- Hashing: Zobrist 64-bit words (SEED+3800); family id = top 44 bits within each (L, j) stratum; exact id = top 54 bits.
  Verification: (i) every kept family's members are checked residue-by-residue for identical non-wildcard positions
  (collision count reported); (ii) row counts and template sums per repertoire are asserted equal to c1_repertoire_summary.

## 3. Size/depth strategy and its label-free diagnostic (frozen)
- Per-repertoire FAM_CONV burden B_i = number of FAM_CONV families present. Diagnostic D1 (label-free, all 908):
  OLS of log(B_i) on log10(T_i) + age RCS (5 knots, 5/27.5/50/72.5/95th percentiles); report slope beta_T [95% CI].
  Pass if |beta_T * 0.045| < 0.01 (0.045 = log10 of the ~1.11 T1D/NEG size ratio known from cycle 1; i.e. size can induce
  < 1% spurious burden difference). Also reported: the same per occupancy bin [10,20), [20,50), [50,100), [100,300), [300,898],
  and slope on log10(rarefied unique rows) (expected positive: diversity). Supplementary (uses labels only to subset):
  D1 within negatives.
- If D1 fails: H1-M is still reported but labelled "size-sensitive"; the H1 decision then rests on H1-C (which conditions on
  log10 n_rows, log10 T, log10 rarefied rows). H1-C always includes these covariates.

## 4. Inference
Covariates Z (H1-C, H2, H3; built once, label-free): intercept; age RCS (4 columns, knots from all 908 ages); sex_F; sex_missing;
log10 n_rows; log10 total_templates; frac_templates_eq1; log10 max_templates; batch flag (frac_nonproductive_like > 0.01);
log10 rarefied unique rows; HLA block as in c1x (10 marker carriage columns + 10 partially-undetermined indicators +
all-loci-empty indicator; the 44 all-empty repertoires are flagged, not imputed). Exactly duplicated columns are dropped
(label-free). Null logistic model y ~ Z fitted by Newton-Raphson with ridge 1e-3 on standardised non-intercept columns.
- H1-M: per-family hypergeometric z_f = (a_f - n_f*pbar)/sqrt(n_f*pbar*(1-pbar)*(N-n_f)/(N-1)), a_f = T1D repertoires with
  the family. Null: B = 500 unrestricted label permutations (rng SEED+3200).
- H1-C: per-family score z_f = x_f'(y - p_hat)/sqrt(V_f), V_f = x'Wx - x'WZ(Z'WZ)^-1 Z'Wx. Null: conditional parametric
  bootstrap (conditional randomisation of y given Z): y* ~ Bernoulli(p_hat), residual M(y* - p_hat) with
  M = I - WZ(Z'WZ)^-1 Z' (one-step refit), B = 500 (rng SEED+3300). Assumes the logistic y|Z model is adequate.
- Global statistics per analysis: N_up(t) = #{f: z_f >= t}, N_dn(t) = #{f: z_f <= -t}, t in {3.090, 3.719, 4.265};
  PRIMARY t = 3.719. Also mean z^2 over families (dense-signal statistic). p = (1 + #{b: null >= obs})/(B+1).
  Plug-in FDR at t = null mean count / observed count.
- PRIMARY multiplicity family: Holm over 4 tests {H1-M up, H1-M dn, H1-C up, H1-C dn} at t = 3.719 on FAM_CONV.
- Family identification: two-sided maxT per analysis (max_f |z_f| per replicate); adjusted p_f = (1 + #{b: T_b >= |z_f|})/(B+1);
  FWER-significant if <= 0.05. Overlapping families are handled by maxT and by the permutation count nulls; correlated
  hits are reported as such (members shared), not as independent discoveries.
- Positive controls (pre-specified):
  PC1 (label-free w.r.t. T1D): outcome = DQB1*06:02 carriage among repertoires with determinable status; same marginal
  statistics, B = 200 permutations within the determinable subset (rng SEED+3400). Expectation: excess and/or >= 1
  FWER-significant FAM_CONV family (HLA-restricted convergent public structure). Pass if global up-count p < 0.05 or >= 1
  FWER family.
  PC2 (pipeline existence check, circular per D7 S5): families containing CAWSRDSGSGNTIYF (cycle-2 FWER NEG-enriched,
  DQ6.2-linked) are extracted regardless of filters; expectation marginal z <= -3.719 in at least one, attenuated under H1-C.
- Pair dependence: the 3 anomalous pairs are kept together in all CV folds. Permutation/bootstrap treat repertoires as
  exchangeable/independent; sensitivity S1 drops the second member (rep_j) of each pair and repeats H1-M (B = 200, rng
  SEED+3500). Wider family structure is unrecoverable; within-label relatedness could make nulls anti-conservative.
- H2: per repertoire O_i = ordered within-repertoire Hamming-1 neighbour pairs (central positions; rarefied data);
  E_i = n'_i/(N'_tot - n'_i) * sum_s bg_s, bg_s = Hamming-1 neighbour entries of sequence s in OTHER repertoires excluding
  copies of s itself; CI_i = log(O_i/E_i). Also nb_frac_i (fraction of rarefied sequences with >= 1 within-repertoire
  neighbour). Sensitivity CI_noexp: rows in (family, repertoire) runs containing a rarefied template count >= 3 are excluded
  from O and E (clonal error-variant artefact). Tests: logistic LRT of standardised CI_i, marginal (y ~ CI) and conditional
  (y ~ Z + CI). Primary H2 readout = conditional LRT. Descriptive group medians (study group display only).
- H3 (CV): shared folds /workspace/results/statistics/c1x_folds.tsv (groups keep pairs together). Inner folds: 5-fold
  StratifiedGroupKFold within each outer training set (shuffle, seed SEED+3600+k). For each inner split, fit the null y ~ Z
  model on the inner-training repertoires only, compute conditional score z for FAM_CONV on them, select up (z >= 3.719)
  and dn (z <= -3.719) families; features for the held-out inner repertoires = log1p(#selected-up present),
  log1p(#selected-dn present). Outer-test features = mean over the 5 inner selections. Classifier: L2 logistic, C = 10
  fixed (no tuning), standardisation fitted on outer training. Compare COV+FAM vs COV. Pooled OOF AUC, paired
  delta AUC with grouped bootstrap 95% CI (2000 resamples, rng SEED+3700), folds positive. Variant: marginal
  (hypergeometric z) selection. Leakage control: marginal-selection pipeline with one permuted label (FAM-only AUC
  expected ~0.5). Secondary descriptive: COV + CI_i (H2 feature) delta AUC.
- Learned steps with labels (null models, selection, scaling, classifier) are inside training partitions in H3. In H1/H2 the
  analyses are full-data in-sample association tests (exploratory screen), not prediction.

## 5. Decision criteria (frozen)
- H1-M / H1-C: SUPPORTED if the Holm-adjusted p < 0.05 for the up or dn test of that estimand. Candidate families are
  "identified" only if maxT FWER <= 0.05; all other listed families are exploratory.
  WEAKENED (informative null) if Holm p >= 0.05 in both directions AND PC1 passes; report the largest excess compatible with
  the null (observed minus null 2.5th percentile count) as the informativeness statement.
  INCONCLUSIVE if Holm p >= 0.05 and PC1 fails (representation not shown sensitive), or for H1-M if D1 fails
  ("size-sensitive").
  A marginal excess that disappears under H1-C is reported as covariate-explained, not as disease-specific structure.
- H2: SUPPORTED if conditional LRT p < 0.05 (sign reported), also reporting CI_noexp; WEAKENED if p >= 0.05 and the 95% CI
  of the standardised conditional log-OR lies within (-0.2, +0.2); else INCONCLUSIVE.
- H3: SUPPORTED if delta AUC 95% CI lower bound > 0 and >= 4/5 folds positive; WEAKENED if upper bound < 0.02;
  else INCONCLUSIVE.
- Non-significance is not evidence of absence; power is limited by rarefaction (~40% of rows retained) and n = 908.

## 6. Sensitivity / secondary analyses (in priority order; executed only if budget permits, reported as executed or not)
S1 pair-drop H1-M (above); S2 FAM_LOOSE H1-M and H1-C global counts + maxT (B = 200); S3 within-negatives D1;
S4 characterisation of top families (motif, dominant member, length, occupancy, n_mem, per-study-group occupancy as a
DISPLAY only, z_M, z_C) vs FAM_CONV length/occupancy distribution; S5 H1-C hit set restricted to HLA-typed repertoires is
NOT planned. Not planned: second rarefaction draw, Hamming-2 radius, Pgen (OLGA unavailable; length is the proxy).

## 7. Feasibility
9 GB RAM, 2 cores, 2 other jobs. Build: ~40M rarefied rows x 27 B codes ~1.1 GB + sort arrays; target peak < 3.5 GB,
< 9 min. Screen: dense float32 chunks (25k families x 908) @ (908 x ~2,400 columns); benchmark 93 GFlop/s -> ~1 min per
1M families; checkpointed every chunk group, resumable, each call < 8 min. Caches < 1 GB in work/statistics/c3r_cache/.
Total target <= 45 min compute. Priority: plan -> label-free build + D1 -> H1 primary -> results file -> H2, H3, S1-S4.
