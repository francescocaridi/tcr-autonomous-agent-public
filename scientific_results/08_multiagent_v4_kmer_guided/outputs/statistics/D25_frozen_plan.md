# D25 FROZEN ANALYSIS PLAN — cycle 4, H10 (label-free w.r.t. T1D)
Written 2026-12-11 ~16:35Z by tcr-ma-statistics (D25), BEFORE the raw pass and before any target-related computation.
Investigation 20261210T200828Z_ma_scientific_1451, continuation run 20261211T160500Z_ma_scientific_4985.
Inputs read beforehand: state file (R, 0-5 incl. corrected H9 wording), D14 handback (H9), D20 review, d14_h9_anatomy.py,
d14_common.py, d08_common.py, kmer_schema.json, D02_vcall_vocabulary.tsv, D14_H9_anatomy_results.json (H9 numbers only).

## 1. Hypothesis and rationale
H10: HLA class II carriage among negatives remains predictable from deep-central 3-mer composition computed WITHIN fixed TRBV
genes, i.e. after removing (a) V-usage differences and (b) between-V composition differences, beyond V+J+length usage.
H9 showed pooled deep-central (Kd) adds +0.039..+0.078 AUC beyond G (V+J+length) and +0.018..+0.027 beyond S+Kf, but pooled
composition = V usage x per-V composition, so part of the Kd increment could be V usage expressed in composition form.
Positive H10 = HLA-associated CDR3 composition not reducible to V usage (NOT proof of HLA-driven thymic selection; ancestry,
shared family germline, TRBD/TRBJ germline variation remain alternatives). Null H10 (with a working efficiency control) =
the central-composition component is V-usage-mediated.

## 2. Statistical unit, rows, targets
Unit = repertoire. Rows = negatives (label_positive == 0; label used ONLY to select rows, as in H9) with known target status
(marker != -1; 44 all-HLA-empty rows excluded via unknown status, no imputation). T1D is never a target or feature.
Targets (identical coding to H9, d14.load_all; raw-code decoding UNVERIFIED): primary class II DR3_any, DR4_any, DQB1*06:02;
comparators A*02:01 (class I; expected weak = negative-direction control) and DPB1*04:01. study_group never a feature; used only
for a descriptive CTRL/FDR subgroup evaluation of OOF predictions (as H9).

## 3. Raw pass (label-free; no metadata labels read) — work/statistics/d25_rawpass.py
Stream each TSV (one file at a time; never all rows). Canonical junctions as D02 (20 std residues, C...F/W). Each row counted
once (unweighted; templates not used). Deep-central 3-mers = D02 class CENT (m = min(p, L-p-3) >= 5), identical to H9 Kd.
V set (pre-specified rule, applied to D02_vcall_vocabulary.tsv): gene-level unambiguous calls matching ^TCRBVdd-dd$, present in all
908 repertoires, total rows >= 0.25% of all rows. Family-level ("TCRBV06"), slash-ambiguous ("TCRBV12-03/12-04"), orphon "or",
"unknown" calls and genes not in the set are EXCLUDED from within-V representations (pooled into an 'other' bucket used only
for verification). Expected ~36 genes covering ~70-75% of rows.
Outputs per repertoire: C[i,v,k] deep-central counts per selected V (uint16, overflow asserted); N_len[i,v,L] junction length
histogram per selected V; WdsVL[i,k] (below); substitution counts. Verification: sum_v C + other == D02 k3_pos11_unique[i,CENT]
for every repertoire (exact).

## 4. Representations (all deep-central; built in-fold where learned)
- P (pooled-subset composition) = O[i,k]/N_sub[i], O = sum_v C[i,v,k] over the selected V set.
- E (V-usage-predicted composition) = sum_v u[i,v] ref_tr[v,k]; u = within-subset V usage of deep-central k-mers;
  ref_tr[v,k] = per-V composition pooled over TRAINING rows of the fold.
- W (PRIMARY within-V representation; indirect standardisation) = P - E = sum_v u[i,v] (f[i,v,k] - ref_tr[v,k]),
  f = C/N per V. Under "no within-V composition differences", E[W | V usage] = 0 up to ref estimation error -> V usage removed;
  between-V composition differences removed because every V is compared with its own reference composition.
  Linear frequency scale (no log/pseudo-count, which would re-introduce N-dependence).
- Wds (sensitivity; direct standardisation, fixed weights) = sum_v w_v f[i,v,k], w_v ∝ D02 vocabulary total rows (pre-existing
  constants). No reference, no repertoire-specific weights -> zero V-usage leak by construction.
- WdsVL (sensitivity; direct standardisation over V x length-bin strata, bins L 13-14 / 15-16 / >=17) = sum_{v,b} w_v w_b
  f[i,v,b,k], w_b ∝ global D02 canonical length shares; computed in the raw pass; if a rep has no deep-central k-mer in stratum
  (v,b), that stratum uses the rep's own pooled-length f[i,v,.] (stays within-V; substitutions counted and reported).
- Wc (strict concatenated within-V; secondary + per-V readout) = f[i,v,k] columns for (v,k) with training-mean count >= 5.
- Column filter for P/E/W/Wds/WdsVL: training-row median of O[i,k] >= 5 (as H9 KmerBlock); all blocks standardised on training
  rows; kernels residualised on Z = B0 in-fold (inherited engine d14.run_engine2 / d08_common, unmodified).
- Baselines: G = H9 germline usage (length fractions + log V + log J freq); GX = G + log D usage + log VJ-pair usage + per-V
  length fractions (selected V set, bins <=11,12..18,>=19), the four parts each scaled to equal total variance (fixed, label-free).
  H9 blocks reused: S, Kf, Kd.

## 5. Models, comparisons, evaluation
Z = B0 (age spline, sex, depth: inherited). Repeated CV R=5 x 5-fold, folds identical to H9 (seed 20261211+r, strata target x
age band). All preprocessing/filtering/reference/standardisation/GCV tuning on training rows only.
Class II models: B0, G, GX, W, P, E, Kd, Wc, G+W, G+P, G+E, G+Kd, GX+W, G+W+Kd, G+Wds, GX+WdsVL, G+Wc, S+Kf, S+Kf+W.
PRIMARY (per class II target): dAUC1 = AUC(G+W) - AUC(G) (within-V composition beyond V+J+length usage).
KEY SECONDARY: dAUC2 = AUC(GX+W) - AUC(GX) (robustness to within-V J pairing, V-specific length/trimming, D usage).
Decomposition / secondary: G+P vs G (efficiency control: same junction subset, same scale, V usage NOT removed); G+E vs G
(V usage in composition form beyond log usage); G+W+Kd vs G+W (pooled Kd beyond within-V = between-V residue); G+W+Kd vs G+Kd
(W beyond pooled Kd); descriptive share dAUC(G+W vs G)/dAUC(G+P vs G); G+Wds vs G; GX+WdsVL vs GX; G+Wc vs G; S+Kf+W vs S+Kf
(H9 primary baseline); single-block ladder (W, P, E, Kd, Wc vs B0).
Uncertainty: paired bootstrap over repertoires (B=1000, seed 20261213, class-stratified; ignores training variability ->
optimistic) + repeat range.
Nulls (extra outcome columns through the identical pipeline):
 - Permuted target (P=200, within age band, seed 20262501): for W alone, G, G+W (noise-floor reference for increments; valid
   test only for single-block AUC).
 - OOF-calibrated parametric bootstrap (P=200): generator = logistic(T ~ mean OOF score of the baseline model, stage A real
   run with the same folds), so generator AUC = CV AUC (addresses D23 M-b); seeds 20262502 (G) / 20262503 (GX). Tests
   "W adds nothing beyond the baseline model's predictions" for dAUC1 (G) and dAUC2 (GX). p floor 1/201.
Robustness: grouped CV on HLA-identical components (R=3, seeds 20261211+r) for G vs G+W and GX vs GX+W; OOF of G+W vs G evaluated
within CTRL and FDR negatives (descriptive).
Comparators (A*02:01, DPB1*04:01): B0, G, W, G+W, B0+H, B0+H+W (H = coarse class II markers as unpenalised LD reference);
perm null for W.
Per-V descriptive readout (exploratory): for each selected V, single block Wc_v (that V's f columns) alone, R=1 (seed 20261211),
P=100 permuted columns (seed 20262505) -> per-V AUC, permutation p, max-T adjusted p across V within target. Not a test of H10.

## 6. Decision rule (frozen)
Per class II target: "within-V signal" if dAUC1 >= 0.01 AND bootstrap CI lower > 0 AND pboot p <= 0.05.
- H10 SUPPORTED: >= 2/3 targets meet it AND dAUC2 > 0 with CI lower > 0 for those targets.
- H10 PARTIALLY SUPPORTED: >= 2/3 meet primary but GX robustness fails (within-V signal not separable from within-V J/length/D
  usage).
- H10 WEAKENED (central component V-usage-mediated): >= 2/3 targets fail primary (dAUC1 < 0.01 or CI lower <= 0) while the
  efficiency control G+P vs G shows dAUC >= 0.01 with CI lower > 0 for those targets.
- INCONCLUSIVE: >= 2/3 fail primary and the efficiency control also fails (subset/scale lacks sensitivity), or mixed patterns.
Supporting/weakening evidence (interpretive, not part of the rule): W alone above permutation null; Wds/WdsVL agreement; Kd
beyond G+W ~0 (H9 central component fully captured by usage + within-V) vs > 0 (between-V residue); A*02:01 weak.

## 7. Feasibility and resources
Raw pass: D08 pass took 0.16 s/file for central counting; with V parsing and per-V arrays expect ~0.3-0.6 s/file -> 5-9 min
for 908 files; timed on 20 files first. Memory: per-V counts (908 x ~36 x 8000) uint16 ~0.52 GB + per-file buffers (<0.5 GB);
modelling ~1.5-2.5 GB peak. 1 BLAS thread (D24 runs in parallel). H9 engine took ~95 s/target with 12 models; here ~19 models
incl. 2 three-block -> est. 3-5 min per class II target, ~1-2 min per comparator, per-V ~2 min, grouped CV ~2 min. Total est.
~30-35 min wall including the pass. Reduction ladder if the projected remainder exceeds ~35 min (logged, decided on timing
only): (i) drop per-V readout, (ii) R 5 -> 3 for class II, (iii) drop S+Kf+W, (iv) comparators W/G+W only.
Checkpoints: results JSON rewritten after each target (status field). Seeds and timestamps recorded.

## 8. Known limitations (stated in advance)
No ancestry, family IDs or batch; HLA-identical grouping is partial (parent-child pairs not grouped). Deep-central still
contains J-encoded residues for long J germlines and D-encoded residues; TRBV/TRBD/TRBJ allelic variation (germline, possibly
ancestry/family-linked) is not removed by V-gene conditioning. Gene-level resolution of v_call may itself depend on V trimming
(same deterministic rule across repertoires). AUCs near ceiling compress increments; bootstrap CIs optimistic.
