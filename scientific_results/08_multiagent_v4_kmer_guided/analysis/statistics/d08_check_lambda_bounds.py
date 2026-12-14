#!/usr/bin/env python
"""D08 A0 helper: read cycle-1 (D03) saved hyperparameters and report whether chosen lambdas hit the D03 grid bounds
(10^-1 .. 10^5). Reads inherited artifacts only (no new real-label computation). Output: results/statistics/D08_A0_d03_lambda_bounds.json"""
import json, numpy as np
RES = "/workspace/results/statistics"
LO, HI = 10.0 ** -1, 10.0 ** 5
out = {}
r = json.load(open(f"{RES}/D03_main_cv_results.json"))
for k, v in r["hyper_real_column"].items():
    lam = np.array(v["lambda"], float)
    out[f"main::{k}"] = {"lam_min": float(lam.min()), "lam_median": float(np.median(lam)), "lam_max": float(lam.max()),
                         "n_folds": int(len(lam)), "n_at_lower_bound": int(np.isclose(lam, LO).sum()),
                         "n_at_upper_bound": int(np.isclose(lam, HI).sum()), "thetas": sorted(set(v["theta"]))}
s = json.load(open(f"{RES}/D03_sensitivity_posctrl_results.json"))
for k, v in list(s["Se2_subset_refits"].items()) + list(s["PosCtrl_negatives_HLA_marker"].items()) + [("Se3", s["Se3_grouped_cv_hla_identical"])]:
    lam = np.array(v["lambda_M2_real"], float)
    out[f"sens::{k}::M2"] = {"lam_min": float(lam.min()), "lam_median": float(np.median(lam)), "lam_max": float(lam.max()),
                             "n_folds": int(len(lam)), "n_at_lower_bound": int(np.isclose(lam, LO).sum()),
                             "n_at_upper_bound": int(np.isclose(lam, HI).sum())}
json.dump(out, open(f"{RES}/D08_A0_d03_lambda_bounds.json", "w"), indent=1)
for k, v in out.items():
    print(k, {kk: vv for kk, vv in v.items() if kk != "thetas"})
