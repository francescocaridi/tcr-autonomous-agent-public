# D28 EXECUTION ADDENDUM to the D25 frozen plan (H10) — cycle 4
Written 2026-12-11T21:30Z by tcr-ma-statistics (D28), continuation run 20261211T211459Z_ma_scientific_7456, BEFORE the raw pass
and BEFORE any target-related (HLA) computation. The only computation run so far is the label-free V-set rule
(`d28_rawpass.py vset` -> work/statistics/d28_vset.json; reads D02_vcall_vocabulary.tsv and the D02 canonical length histogram only).

## 1. Scope
The D25 frozen plan (results/statistics/D25_frozen_plan.md) is executed UNCHANGED in substance. D25 was interrupted before any
computation; no d25_* script or output exists. Naming only: scripts `work/statistics/d28_*.py`, outputs `results/statistics/D28_H10_*`
(raw-pass arrays `work/statistics/d28_withinV_arrays.npz`, checkpoints `work/statistics/d28_rawpass_chunks/`).

## 2. V set (frozen rule applied as written; result recorded, not a deviation)
Rule ^TCRBVdd-dd$, present in all 908, total rows >= 0.25% of 93,636,523 (= 234,091 rows) -> 38 genes (plan anticipated "~36"),
covering 75.2% of all rows (plan anticipated ~70-75%). List in work/statistics/d28_vset.json. Notable exclusions by rule: TCRBV04-03
(present in 727 only), TCRBV05-08 (904), TCRBV23-01 (207k rows < threshold); family-level TCRBV20 (7.0M rows), TCRBV06, TCRBV12,
TCRBV11, TCRBV07 and slash-ambiguous calls go to 'other'.
WdsVL fixed weights: w_v ∝ D02 vocabulary total rows over the 38 genes; w_b ∝ global D02 canonical length counts in bins
13-14 / 15-16 / >=17 = 0.4232 / 0.4302 / 0.1465 (deep-central k-mers exist only for L >= 13).

## 3. Implementation-level decisions (decided now, before any target-related computation)
I1. Raw pass: byte-level numpy parser (as the verified d08_rawpass.py) + v_call string per row; checkpointed in chunks of 50 files;
    merge step re-verifies exactly. Extra label-free check added: per-V canonical row counts == D02 v_usage canonical_unique.
I2. Per-V length histogram N_len is over CANONICAL junctions (as H9 lenfrac); L capped at 60 (D02 convention).
I3. GX per-V length fractions: "bins <=11,12..18,>=19" read as 9 bins (<=11, 12, 13, ..., 18, >=19), fractions within each
    selected V (38 x 9 = 342 columns). Rationale: robustness target is V-specific length/trimming; a single 12..18 bin would be
    nearly constant. GX parts (G block, log D usage, log VJ-pair usage, per-V length fractions): each part standardised on training
    rows, then scaled by 1/sqrt(p_part) so each part has total variance 1 (fixed, label-free). D and VJ use D02 canonical_unique
    usage, in-fold keep mean freq >= 0.001, log(freq + 1e-4) (as the inherited G block).
I4. ref_tr[v,k] = per-V composition POOLED over training rows of the fold = sum_tr C[i,v,k] / sum_tr N[i,v] (count-weighted).
    u[i,v] = N[i,v]/N_sub[i]; f = C/N over all 8000 k; P = O/N_sub; W = P - E is computed on all k and then column-filtered.
I5. Empty (rep, V) cells (N[i,v] = 0): u = 0 (no contribution to P/E/W); f := 0 for Wc; for Wds the weights w_v are renormalised
    over V with N[i,v] > 0 (counts reported). Same rule inside the raw pass for WdsVL.
I6. Per-V arrays used in modelling are held as float32 (memory, 2-core machine shared with D27/D29); Gram matrices are computed in
    float64 except the Wc block (tens of thousands of columns), whose Gram is computed in float32 and cast to float64 (relative error
    ~1e-7; immaterial at the ridge levels used). Applies identically to real and null columns.
I7. Engine: inherited d14_common.run_engine2 / d08_common functions imported read-only (no edits). Custom blocks implement the
    inherited X(rows, tr) interface. Engine check: G and G+Kd OOF AUCs must reproduce H9 (D14_H9_anatomy_results.json) exactly,
    because rows, folds and seeds are identical.
I8. Permutation nulls: within age band (dc.strat_perms on D['ageband'] of the analysis rows), P=200, seed 20262501, columns run
    through B0+W ("W alone"), G and G+W in the same stage-A engine call. Comparators: same perm columns for W alone.
    Per-V readout: P=100, within age band, seed 20262505, R=1 (folds of repeat 0, seed 20261211); single-block models B0+Wc_v
    (Wc column filter applied within that V); max-T adjusted p = (1 + #{perm: max_v null AUC_v >= obs AUC_v})/(1+P).
    Per-V readout run for all 5 targets (class II first), subject to ladder step (i).
I9. OOF-calibrated parametric bootstrap: s = mean over the R repeats of the stage-A OOF score of the baseline (G or GX);
    generator = logistic regression T ~ standardised s, effectively unpenalised (sklearn, C=1e6); Yb ~ Bernoulli(p_hat),
    P=200, seed 20262502 (G) / 20262503 (GX). Stage B re-runs {G, G+W} on the G-generator columns and {GX, GX+W} on the GX-generator
    columns with the SAME folds (real column re-run too; must reproduce stage A exactly). Null dAUC per column = mean over repeats of
    AUC(full) - AUC(base); p = (1 + #{null >= observed})/(1 + P), floor 1/201. Generator coefficient, generator AUC and the mean
    null baseline AUC are reported.
I10. Grouped CV robustness: dc.make_folds(T, 3, 20261211, groups = HLA-identical component) (as H9) for G, G+W, GX, GX+W.
     CTRL/FDR descriptive: OOF of G+W vs G (stage A) evaluated within CTRL and within FDR negatives; study_group never a feature.
I11. Comparators (A*02:01, DPB1*04:01): models B0, G, W, G+W, B0+H, B0+H+W (H = inherited coarse class II marker design 'B0+H' used as
     unpenalised Z) with the perm null for W; same folds/seeds as class II targets.
I12. Decision-rule operationalisation (frozen text unchanged; reading fixed now):
     primary_met(t) = dAUC1 >= 0.01 AND boot95 lower > 0 AND pboot p <= 0.05;
     gx_ok(t) = dAUC2 > 0 AND dAUC2 boot95 lower > 0; eff_ok(t) = dAUC(G+P vs G) >= 0.01 AND boot95 lower > 0;
     primary_fail(t) = dAUC1 < 0.01 OR boot95 lower <= 0 (a target with dAUC1 >= 0.01, CI > 0 but pboot p > 0.05 is neither met nor failed).
     SUPPORTED if #{primary_met AND gx_ok} >= 2. PARTIALLY SUPPORTED if #{primary_met} >= 2 but #{primary_met AND gx_ok} < 2.
     WEAKENED if #{primary_fail AND eff_ok} >= 2. INCONCLUSIVE otherwise (incl. #{primary_fail} >= 2 with failing efficiency
     control, and mixed patterns). A stricter secondary reading of SUPPORTED (every primary_met target also gx_ok) is reported as a
     flag only; if the two readings disagree this is stated.
I13. Reduction ladder: unchanged (i) drop per-V readout, (ii) R 5->3 for class II, (iii) drop S+Kf+W, (iv) comparators W/G+W only;
     triggered only if the projected remaining time exceeds ~35 min, decided on timing only and logged in the results JSON.
     Execution order to protect the primary: per class II target stage A + stage B (pboot) + grouped CV, then comparators, then per-V.

## 4. Nothing else changed
Targets, rows, folds (seed 20261211+r, strata target x age band), bootstrap (B=1000, seed 20261213), model list, contrasts, nulls,
decision rule and limitations are as frozen in D25.
