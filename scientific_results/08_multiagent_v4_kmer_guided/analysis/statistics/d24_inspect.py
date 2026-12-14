#!/usr/bin/env python
"""D24 label-free inspection of saved artifact shapes (no statistics computed)."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
FILES = ["/workspace/work/statistics/d08_h6_null_auc_matrices.npz", "/workspace/work/statistics/d08_a2_oof_null.npz",
         "/workspace/work/statistics/d14_h8c_null_metric_matrices.npz", "/workspace/results/statistics/D14_H8c_main_oof.npz",
         "/workspace/work/statistics/d13_scan_arrays.npz", "/workspace/work/statistics/d13_prep.npz",
         "/workspace/work/statistics/d13_junctions.npz", "/workspace/work/statistics/d08_k3c_multi.npz"]
for f in FILES:
    z = np.load(f, allow_pickle=True)
    print(f, os.path.getsize(f))
    for k in z.files:
        a = z[k]
        print("   ", k, a.shape, a.dtype)
