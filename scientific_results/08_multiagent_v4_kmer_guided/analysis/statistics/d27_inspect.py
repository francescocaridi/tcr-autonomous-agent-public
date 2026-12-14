#!/usr/bin/env python
"""D27: label-free inspection of saved null-matrix files (keys, shapes only)."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
W = "/workspace/work/statistics"; R = "/workspace/results/statistics"
for f in [W + "/d08_h6_null_auc_matrices.npz", W + "/d08_a2_oof_null.npz", W + "/d14_h8c_null_metric_matrices.npz",
          W + "/d14_h8_null_metric_matrices.npz", R + "/D14_H8c_main_oof.npz", R + "/D08_H6_main_oof.npz", W + "/d13_prep.npz",
          W + "/d13_scan_arrays.npz"]:
    z = np.load(f, allow_pickle=False)
    print("==", f)
    for k in z.files:
        a = z[k]
        print("  ", k, a.shape, a.dtype, (a.ravel()[:3] if a.dtype.kind in "U S" else ""))
