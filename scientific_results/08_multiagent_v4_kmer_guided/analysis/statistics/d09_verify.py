#!/usr/bin/env python
"""D09 verification: recompute key numbers from saved arrays with independent code (sklearn roc_auc_score)."""
import os, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from sklearn.metrics import roc_auc_score

W = "/workspace/work/statistics"; RS = "/workspace/results/statistics"
A = np.load(os.path.join(W, "d09_main_arrays.npz")); D = np.load(os.path.join(W, "d09_dv1_arrays.npz"))
mj = json.load(open(os.path.join(RS, "D09_main_results.json"))); dj = json.load(open(os.path.join(RS, "D09_DV1_crossfit_results.json")))
y = A["y"]; out = {}
# 1. frozen primary from AUC matrices
b = A["auc__B0HX__base"]; m = A["auc__B0HX__m100"]
d = (m - b).mean(0); obs = d[0]; nd = d[1:]
p = (1 + (nd >= obs).sum()) / (1 + len(nd))
out["frozen_primary_recomputed"] = {"dAUC": float(obs), "p": float(p), "n_null_ge_obs": int((nd >= obs).sum()), "P": int(len(nd)),
                                    "json_dAUC": mj["dAUC_table"]["B0HX"]["m100"]["dAUC"], "json_p": mj["dAUC_table"]["B0HX"]["m100"]["p_one_sided"],
                                    "MC_SE_of_p": float(np.sqrt(p * (1 - p) / len(nd)))}
# 2. OOF AUC with sklearn for real column (frozen OOF and DV-1 OOF)
for tag, Z, R in [("frozen", A, 10), ("dv1", D, 5)]:
    for pl in ["B0", "B0HX"]:
        ab = [roc_auc_score(y, Z[f"oof__{pl}__base"][r]) for r in range(R)]
        af = [roc_auc_score(y, Z[f"oof__{pl}__m100"][r]) for r in range(R)]
        out[f"{tag}_{pl}_sklearn"] = {"auc_base": float(np.mean(ab)), "auc_m100": float(np.mean(af)), "dAUC": float(np.mean(af) - np.mean(ab))}
out["dv1_json_B0HX_dAUC"] = dj["dAUC_table"]["B0HX"]["m100"]["dAUC"]; out["dv1_json_B0_dAUC"] = dj["dAUC_table"]["B0"]["m100"]["dAUC"]
# 3. real base AUC position within null base AUC distribution (frozen null calibration)
for pl in ["B0", "B0H", "B0HX"]:
    bb = A[f"auc__{pl}__base"].mean(0)
    out[f"null_calibration_{pl}"] = {"real_base_auc": float(bb[0]), "frac_null_base_auc_ge_real": float((bb[1:] >= bb[0]).mean())}
# 4. DV-1 m100 null distribution summary and p recomputed
for pl in ["B0", "B0HX"]:
    dd = (D[f"auc__{pl}__m100"] - D[f"auc__{pl}__base"]).mean(0)
    out[f"dv1_{pl}_p_recomputed"] = float((1 + (dd[1:] >= dd[0]).sum()) / len(dd))
json.dump(out, open(os.path.join(RS, "D09_verify_outputs.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
