# D14 frozen-plan ADDENDUM DEV-1 (written BEFORE the corrected H8 run and BEFORE any positive-control / H9 / H9-opt run)

Written: 2026-12-11 ~12:40 CET (file mtime authoritative). Author: tcr-ma-statistics (D14).

## What happened
- H8 run 1 (d14_h8_main.py 10 1000 500 200; 12:32-12:35 CET) used the frozen-plan literal definition of the stratum-specific
  kernel: Kcs = (in-fold residualized Kc Gram) o 1[s_i = s_j]. Its outputs are PRESERVED unchanged as the frozen-implementation
  record: results/statistics/D14_H8_main_results.json, D14_H8_dauc_table.tsv, D14_H8_main_oof.npz,
  work/statistics/d14_h8_null_metric_matrices.npz, d14_h8_main.log.
- Run-1 real-label numbers were seen: PRIMARY strat dAUC(M3-M1) = -0.0341 [-0.0547,-0.0146], pboot p = 0.085 (P=1000);
  frozen decision: p > 0.05 -> not detected. The null distribution itself was strongly shifted (null mean -0.050, q95 -0.031),
  and GCV chose lambda ~0.03-0.06 for every masked model while the shared Kc model chose 1e7.

## Diagnosis (label-free; d14_diag_masked.py -> D14_DEV1_masked_kernel_diagnostic.json; synthetic outcomes only)
- Masking a Z-residualized Gram destroys orthogonality to Z (max relative |Z'K| = 1.04 vs 2e-11 unmasked). The engine fits Z by
  OLS and then ridge on residuals (exact only if K is orthogonal to Z) and computes GCV df = rank(Z) + sum e/(e+lambda), which
  assumes orthogonality. With the masked kernel, df can exceed n_train (791 > 726); GCV is non-monotone there and selects
  near-interpolating lambda (df 790 at the selected lambda) -> overfitting that degrades OOF AUC (null mean -0.05).
  This is an ENGINE ERROR in the D14 extension (inherited d08/d03 engines unaffected: their blocks are always residualized).
- Correction: re-residualize the masked Gram on Z with training-fit coefficients (dc.resid_gram), i.e. the primal model with
  stratum-expanded features residualized on Z (verified: max abs diff 4.8e-14). Corrected kernel: orthogonal (2e-11), df <= n,
  synthetic-null increments centred ~0 with sd 0.004-0.005 (uncorrected 0.020).

## Decision (pre-registered now)
- The corrected kernel (Masked(..., reresid=True)) replaces the literal definition for ALL remaining D14 analyses (H8 corrected
  re-run, H8 grouped CV, H8 positive controls PC-A/PC-A2/PC-B with attenuation series). H9 and H9-opt do not use masked kernels.
- H8 corrected re-run: identical models, folds, seeds, null columns (pboot B0+Hx P=1000 seed 20261401; cell permutation P=500
  seed 20261402; pboot B0+Hxs P=200 seed 20261403), metrics and FROZEN decision rule (one-sided alpha 0.05; SUPPORTED only if
  p <= 0.05 AND CI lower > 0 AND dAUC >= 0.01). Outputs tagged D14_H8c_*.
- Both results are reported: run 1 = frozen-literal implementation (statistic biased by engine error; not accepted as an
  informative test, although its formal outcome is reported unchanged); corrected run = the H8 primary result of record,
  explicitly labelled POST-HOC-CORRECTED (correction motivated by null behaviour and label-free algebra, applied identically to
  real and null columns; the real-label run-1 value was seen before the correction). The correction can move the result in
  either direction; no threshold or rule is changed.
