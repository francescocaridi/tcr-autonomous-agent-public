#!/usr/bin/env python
"""D13 verification: independent per-stratum loop computation of the stratified carriage Z for three motifs, compared with
the vectorised scan (d13_scan_arrays.npz); FWER p recomputed from stored maxT null; carrier counts vs D09 table.
Output: results/statistics/D13_verify.json"""
import os, sys, json
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, "/workspace/work/statistics")
import numpy as np
import d09_common as dc

M = dc.load_meta(); y = M["y"]
SA = np.load("/workspace/work/statistics/d13_scan_arrays.npz")
k4 = np.load(os.path.join(dc.REPR, "k4_pos2_unique.npy"), mmap_mode="r")
scan = SA["scan"]; pos = {int(g): j for j, g in enumerate(scan)}
out = {}
for km in ["HVVW", "PMPH", "HRLP"]:
    c = 0
    for ch in km:
        c = c * 20 + dc.AA.index(ch)
    x = (np.asarray(k4[:, 1, c]) > 0).astype(float)
    num = 0.0; var = 0.0
    for s in np.unique(SA["strA"]):
        idx = SA["strA"] == s; ns = idx.sum(); n1 = y[idx].sum(); m = x[idx].sum()
        num += (x[idx] * y[idx]).sum() - n1 * m / ns
        if ns > 1:
            var += n1 * (ns - n1) * m * (ns - m) / (ns ** 2 * (ns - 1))
    z_loop = num / np.sqrt(var)
    j = pos[c]
    p_re = (1 + (SA["maxA"] >= abs(SA["zA"][j]) - 1e-12).sum()) / (1 + len(SA["maxA"]))
    out[km] = {"z_loop": float(z_loop), "z_scan": float(SA["zA"][j]), "abs_diff": float(abs(z_loop - SA["zA"][j])),
               "pFWER_recomputed": float(p_re), "pFWER_stored": float(SA["padjA"][j]),
               "carriers_T1D": int(x[y == 1].sum()), "carriers_neg": int(x[y == 0].sum())}
    assert abs(z_loop - SA["zA"][j]) < 1e-6 and abs(p_re - SA["padjA"][j]) < 1e-12
out["all_checks_passed"] = True
json.dump(out, open("/workspace/results/statistics/D13_verify.json", "w"), indent=1)
print(json.dumps(out, indent=1))
