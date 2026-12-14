# D21 — Cycle 5 frozen design: HLA-conditional repertoire restriction (option C)

Delegation D21 (cumulative attempt 21), investigation 20261203T170926Z_ma_scientific_2265, run 20261204T194049Z_ma_scientific_16707.
Status at writing: PLANNED → FROZEN by the FREEZE entry of `/workspace/work/statistics/d21_out/runlog.jsonl`
(sha256 of this file and of every D21 script recorded there). No real-T1D readout of any D21 quantity has been run
at the time of freezing.

## 0. Selection of the cycle-5 investigation

Considered: (C) HLA-conditional restriction; (H-C) abundance/architecture; (H-D) relatedness/HLA-sharing; stop.
- H-B variants (incl. option B hub/spoke) are excluded by the D19 §2 stopping rule.
- H-C is not chosen: templates' quantitative meaning is unverified, age-entangled, partly pre-inspected (D02 §2.6);
  Biology (D18 §6) recommends against it.
- H-D is label-free and validity-oriented but cannot answer a T1D question in the last cycle.
- **C is chosen**: it asks a different question at a different level (repertoire-level modification of a known,
  strongly readable HLA imprint — D11 showed the public-clonotype pipeline reads HLA carriage with within-cell
  sAUC up to 0.98), it is literature-motivated (PMID 41686902 reports greater HLA-driven restriction of TCR
  repertoires in T1D; literature does not establish anything in ds8), and it is cheap with existing machinery
  (≈15–20 min compute). It is a single, small, complete analysis.

## 1. Hypothesis and operationalisation

H-C5: among repertoires carrying a T1D-risk HLA class-II allele X, the TCRβ imprint of X is stronger in T1D than in
non-T1D repertoires, conditional on age band, DR/DQ risk category, depth tertile (the cycle-1 108 cells) and X dosage.

Operational "imprint of X" for repertoire i = out-of-fold depth-calibrated burden of X-associated public clonotypes:
s_i = log((h_i + 0.5)/(E_i + 0.5)), h_i = number of fold-selected X-associated clonotypes present in i, E_i = expected
number given depth and training incidence (`d02_core.score_oe`, verbatim). "Stronger restriction" is operationalised
as higher s_i (more of the X-associated public repertoire present than expected for its depth). This is one
operationalisation; it is not diversity, clonality or antigen specificity.

Primary alleles (co-primary, fixed before any readout): **DQB1*03:02 (DQ8)** and **DQB1*02:01 (DQ2)** — the
canonical T1D-risk DQ alleles. Secondary reference: **A*02:01** (class I, not a canonical T1D-risk allele; strongest
D11 imprint) — descriptive only, tests whether any modification is general rather than risk-allele specific.

## 2. Statistical unit, data, conditioning

- Unit: repertoire (n = 908). Labels are repertoire-level. Clonotypes are features only.
- Data: binary presence of canonical junction_aa in the label-blind public index (global incidence ≥ 5; cache_d02,
  2.115 M rows); metadata HLA genotype strings, age, depth (covariates.tsv, D02), pseudo-family groups (D02).
  study_group_description is never used (not even as stratifier).
- Carriage of X (inherited `d11_common.carriage`, verbatim): 1 carrier, 0 non-carrier, −1 undetermined (empty locus
  or NA token without X). No imputation. Dosage: 1, 2, or 3 (= one X token + one NA token; own stratum).
- Primary conditioning (readout): strata = cell108 × dosage (cell108 = age band × DR/DQ risk category × depth
  tertile). What this removes: T1D–age, T1D–depth and T1D–DR/DQ-risk-category differences and X dosage as
  explanations of a carrier T1D/non-T1D score difference. What it also removes (pre-stated): any part of the
  modification that is carried by DR/DQ genotype class or dosage itself, and comparisons in cells lacking one class.
- Not conditioned: sex, other HLA loci beyond the risk category, batch proxy (limitations).

## 3. Feature construction (leakage / circularity controls) — Requirement 2

Per allele, 5-fold StratifiedGroupKFold (seed 20261204 + rep; stratified by T1D × carriage class; groups = D02
pseudo-families, so detected relatives never straddle train/test). In each fold, on TRAINING repertoires with
determined carriage only:
- one-sided continuity-corrected CMH score test of clonotype presence vs X carriage (`d02_core.fold_stats`,
  verbatim; equivalence with a brute-force CMH asserted in d21_check), **strata = T1D × age band × depth tertile
  (36 strata, training labels only)**; select Z > z(1e−4), training incidence ≥ 5.
- **How HLA–T1D correlation is prevented from producing a spurious result:** risk alleles are enriched in T1D, so a
  marginal carrier-vs-non-carrier selection would preferentially pick T1D-associated (non-HLA) clonotypes, which
  would then make T1D carriers score higher (circularity). Stratifying the CMH by T1D makes the selection statistic
  compare carriers with non-carriers *within* T1D and *within* non-T1D training repertoires: a clonotype associated
  with T1D but not with X has zero expected CMH score and is not preferentially selected. T1D labels of test
  repertoires never enter (test-fold-label invariance asserted bit-exactly in d21_check, with both T1D and carriage
  labels of the test fold randomised). Residual route: clonotypes whose X-association exists only in T1D (a T1D × X
  interaction) can be selected — that is the quantity of interest, not an artefact. The specificity contrast (§5)
  addresses a T1D main effect on the score.
- No D11-selected clonotype sets are reused (D12 m-x); selection is fresh and allele-specific.

## 4. Primary statistic, null, α

For each primary allele X (rep 0 folds):
- S_X = within-stratum AUC (ties ½), T1D vs non-T1D, among determined carriers, strata = cell108 × dosage, on
  out-of-fold s_i. One-sided (H-C5 predicts S_X > 0.5).
- Null (own, exact margins): B = 10 000 permutations of T1D labels among determined carriers within
  **(fold × cell108 × dosage)** groups (per-group T1D counts preserved exactly; non-carriers/undetermined untouched
  for S_X). Features are held fixed (cheap null): this is exact conditional on the training data of each fold under
  H0 (T1D ⟂ TCR | strata) and between-pseudo-family independence, except for the second-order dependence of other
  folds' features on a repertoire's training-role T1D label (via CMH stratification).
- Exact-null calibration (pre-registered): K = 10 full re-runs per primary allele, permuting T1D within
  (fold × cell108 × dosage-class) over ALL repertoires, rebuilding the T1D-stratified index, re-learning features
  and re-scoring (folds fixed). Miscalibration flag if |mean_full − mean_cheap| > 2·sd_cheap/√10 + 0.01 or
  sd_full/sd_cheap ∉ [0.5, 2]. If flagged, the verdict p is replaced by the conservative normal p
  Φ̄((S_X − mean_full)/max(sd_full, sd_cheap)).
- α = 0.025 one-sided per primary allele (Bonferroni over 2; family-wise 0.05 within cycle 5). No adjustment across
  cycles is possible in a meaningful way; any positive is exploratory (see §9).

## 5. Secondary readouts (no verdict weight unless stated)

1. Specificity contrast: S_X,non = same statistic among determined non-carriers (strata cell108); Δ = S_X − S_X,non,
   null by joint within-group permutation (p_Δ one-sided). Used only to sub-classify a positive (§7).
2. Lower tail p (weaker imprint in T1D): reported; classified as unhypothesised-direction exploratory.
3. S4: one repertoire per pseudo-family (D02 keep_s4), B = 2000.
4. Partition robustness: fold seeds +1, +2, B = 2000 each.
5. A*02:01 reference (all of the above except calibration), B = 2000 for p.
6. Instrument checks (T1D-free readouts; T1D only as stratifier): P1 = carrier vs non-carrier within-36-strata AUC
   of the out-of-fold score (imprint readability); P2 = 2-copy vs 1-copy carriers within-36-strata AUC (graded
   imprint positive control: can the score read a quantitative difference in imprint strength?), B = 2000.
Multiplicity: only the two primary p-values carry verdict weight (Bonferroni). Everything else is descriptive.

## 6. Sensitivity / calibration statement

No planted T1D-modification model is pre-specified (planting a "modification" on the score itself would be
circular). Instead: (i) the permutation null is exact by construction and checked against full re-runs; (ii)
MDE80 = 0.5 + (z0.975 + z0.80)·sd_null is reported per allele (sAUC detectable with 80 % power at α = 0.025);
(iii) P2 gives an empirical yardstick: the size of the imprint difference produced by one extra X copy; if
|P2 − 0.5| < MDE80 − 0.5, a modification of "dosage-like" size would not be reliably detectable.

## 7. Verdict mapping (per primary allele; p = permutation p or conservative p if flagged)

- NOT_ASSESSABLE: P1 < 0.65 or carrier T1D/non-T1D within-stratum pairs < 200.
- SUPPORTED_SPECIFIC (exploratory): p ≤ 0.025 and p_Δ ≤ 0.05.
- SUPPORTED_NONSPECIFIC: p ≤ 0.025 and p_Δ > 0.05 (T1D shift of the X-score not attributable to carriers).
- suffix _FRAGILE: S4 S_X ≤ 0.5, or either partition repeat has p > 0.10.
- REVERSED_EXPLORATORY: p > 0.025 and lower-tail p ≤ 0.025.
- NULL_BOUNDED: p > 0.025 and U95 = S_X + 1.96·sd_null < 0.60 (effects with sAUC ≥ U95 excluded, approximately).
- INCONCLUSIVE: p > 0.025 and U95 ≥ 0.60.
Overall: SUPPORTS (exploratory) if any SUPPORTED_SPECIFIC; "T1D-associated score shift, not HLA-conditional" if any
SUPPORTED_NONSPECIFIC (and none specific); WEAKENS (null-bounded) if both NULL_BOUNDED; NOT ASSESSABLE if both;
otherwise INCONCLUSIVE / MIXED. A null is bounded by U95 and interpreted against MDE80 and P2.

## 8. Pre-stated limitations

- HLA provenance (typed vs TCR-inferred) is UNVERIFIED. If HLA was inferred from TCRβ, carriage is partly a function
  of the imprint (carriers with weak imprint misclassified), truncating the readout and making S_X uninterpretable as
  a biological modification; the readout would then reflect inference behaviour.
- Pseudo-families capture only 15 multi-member groups; most FDR–proband relatedness is probably undetected; between-
  repertoire independence is assumed. The symmetric training pool (all labels) limits label-asymmetric family effects.
- The "imprint" is restricted to public clonotypes (incidence ≥ 5); private HLA-restricted structure is invisible.
- Conditioning on DR/DQ risk category and dosage removes genotype-class-mediated modification.
- Negatives are 71 % FDR (relatives sharing risk HLA and possibly pre-clinical autoimmunity): dilutes true effects.
- Age conditioning is coarse (6 bands); T1D younger; residual age confounding of public-clonotype sharing possible.
- Batch proxy and sex not conditioned.
- Single cohort, discovery data only; no independent confirmation.

## 9. Prior real-label exposure (disclosure)

Real-T1D readouts already performed on ds8 TCR data: D05 primary (exact public clonotype select-then-burden, plus
S1–S6, exploratory sequence table); D10/D11 post hoc readouts of saved D05 outputs; D11 HLA-target readouts (A*02:01,
DQA1*01:01, DPB1*04:01 carriage; T1D used only as stratifier; no T1D-split imprint quantity was computed — key list
of HA_summary.json inspected); D14/D19 similarity instruments without real-T1D readout. The D11 saved out-of-fold
A*02:01 scores were NOT opened for D21. HLA × T1D metadata cross-tabulations (risk HLA enriched in T1D) were known
before this design. This is the fifth hypothesis family examined on the same 908 repertoires; any positive is
exploratory and discovery-data-only, and no sequence or clonotype list will be reported as candidate disease
sequences; no antigen or mechanism claims.

## 10. Execution plan and artifacts

Scripts (hashed at FREEZE): `d21_common.py`, `d21_check.py` (label-free structural checks), `d21_readout.py`
(asserts FREEZE hashes; writes `d21_out/readout.json`, `d21_out/scores_*_rep0.npz`), `d21_freeze.py`.
Seeds: folds 20261204 + rep; permutation RNG 20261204 + 7919·allele_index + rep; full re-run RNG
20261204 + 104729 + 1000·b + int(code). Estimated compute ≈ 6–8 min single-process + ≈ 4 min (2 workers) for calibration.
