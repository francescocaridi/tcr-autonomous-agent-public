#!/usr/bin/env python
"""List arrays in the saved cycle-1 OOF artifact (read-only inspection)."""
import numpy as np
z = np.load("/workspace/results/statistics/D03_main_oof_and_auc.npz", allow_pickle=True)
for k in z.files:
    print(k, z[k].shape, z[k].dtype)
