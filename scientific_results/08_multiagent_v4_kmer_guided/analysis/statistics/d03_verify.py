#!/usr/bin/env python
"""D03 verification: recompute primary AUCs from saved OOF with sklearn; inspect null distribution shape; chosen lambdas."""
import json, numpy as np, sys
sys.path.insert(0, "/workspace/work/statistics")
import d03_common as dc
from sklearn.metrics import roc_auc_score
D = dc.load_data(need_k3=False)
y = D["y"]
z = np.load("/workspace/results/statistics/D03_main_oof_and_auc.npz")
out = {}
for m in ["M0_B0", "M2_B0+Kc", "M1_Kc_only", "M3_B0+H", "M4_B0+H+Kc"]:
    o = z[f"oof__{m}"]
    a = [roc_auc_score(y, o[r]) for r in range(o.shape[0])]
    out[m] = {"sklearn_mean": float(np.mean(a)), "engine_mean": float(z[f"aucreal__{m}"].mean()), "max_absdiff": float(np.abs(np.array(a) - z[f"aucreal__{m}"]).max())}
nm = np.load("/workspace/work/statistics/d03_main_null_auc_matrices.npz")
st = nm["strat"]; pb0 = nm["pb0"]; pbH = nm["pbH"]; un = nm["unres"]
d = nm["auc__M2_B0+Kc"][:, st].mean(0) - nm["auc__M0_B0"][:, st].mean(0)
out["null_strat_dAUC"] = {"min": float(d.min()), "max": float(d.max()), "q50": float(np.median(d)), "frac_exact_0": float((np.abs(d) < 1e-12).mean()),
                          "frac_gt_0.002": float((d > 0.002).mean()), "sd": float(d.std())}
dh = nm["auc__M4_B0+H+Kc"][:, pbH].mean(0) - nm["auc__M3_B0+H"][:, pbH].mean(0)
out["null_pbootH_dAUC"] = {"min": float(dh.min()), "max": float(dh.max()), "sd": float(dh.std()), "n_ge_obs_0.0047": int((dh >= 0.0047).sum())}
k = nm["auc__M1_Kc_only"][:, un].mean(0)
out["null_unres_Konly_auc"] = {"mean": float(k.mean()), "q95": float(np.percentile(k, 95)), "max": float(k.max())}
r = json.load(open("/workspace/results/statistics/D03_main_cv_results.json"))
for m in ["M2_B0+Kc", "M4_B0+H+Kc", "M1_Kc_only", "M6_B0+S+Kc", "M10_B0+Kf+Kc"]:
    h = r["hyper_real_column"][m]
    out[f"lambda_{m}"] = {"median": float(np.median(h["lambda"])), "min": float(min(h["lambda"])), "max": float(max(h["lambda"])),
                          "theta_median": float(np.median(h["theta"]))}
print(json.dumps(out, indent=1))
