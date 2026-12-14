# D09 plan ADDENDUM — deviation DV-1 (POST-HOC; written after the frozen main run, before any DV-1 computation)

Status: post-hoc correction, exploratory. The frozen primary readout and its decision stand unchanged and are reported as frozen.

## Observed problem in the frozen design (methodological, not leakage)
Frozen step 5 fits the burden coefficients (OLS on Z + b_enr + b_dep) on the SAME training rows used to select the motifs.
In-sample, selected burdens are strongly associated with training labels by construction, so coefficients are inflated and
held-out predictions degrade. Evidence: null-column mean dAUC = -0.046 (B0HX, m=100), -0.059 (B0), with real dAUC also negative.
The frozen p-values remain valid (every null re-runs the identical pipeline), but the frozen dAUC is a biased (downward)
effect-size estimate and its sensitivity analyses D4-D8 would inherit the bias.

## DV-1 corrected estimator (cross-fitted burden coefficient)
Within each outer training fold: inner StratifiedKFold(3) (label x age band of training rows, seed 20261295). For each inner
split: in-band candidate set from inner-training rows, selection on inner-training rows (same scoring as frozen), burden
computed for the inner-held-out rows -> honest burden values for every outer-training row. Coefficients of y ~ Z + b_enr + b_dep
are fit on outer-training rows using these honest burdens. Test-row burdens use motifs selected on the full outer-training
fold (identical to the frozen selection). Everything else (band, scoring, m grid, Z designs, folds) unchanged.
- DV-1 readouts: B0HX (conditional) and B0 (marginal), m=100 primary-of-DV-1 (m=25/400, enr/dep reported), R=5 (first 5 main
  fold sets), nulls = first 200 columns of the main null sets (B0: strat perms seed 20261290; B0HX: pboot seed 20261292),
  each re-running outer + inner selection. Floor 1/201. Same materiality thresholds as the frozen plan; labelled post-hoc.
- Frozen sensitivity analyses D4 (thinning), D5 (grouped CV), D6 (beyond Kc), D7 (common band), D8 (positive control) are
  executed with the DV-1 estimator (real label only, R=3 for D4/D5/D8, R=5 for D6/D7; bootstrap CIs; no nulls — time), instead
  of the frozen estimator. Logged as deviation DV-2 (reduced R / no nulls in D4, D5, D7 for compute reasons).
- Diagnostics D1 (stability), D2 (HLA predictivity), D3 (subgroups), depth Spearman were run as frozen in the main run (selection
  identical under DV-1); D2/D3 are additionally recomputed from DV-1 OOF scores.
