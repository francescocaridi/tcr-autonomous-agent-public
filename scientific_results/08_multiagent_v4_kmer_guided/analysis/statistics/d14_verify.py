#!/usr/bin/env python
"""D14 verification: (1) recompute H8 (run1 and corrected) real-column stratified/pooled AUCs with sklearn from saved OOF and compare
with engine metric matrices; (2) recompute primary p-values from saved null matrices; (3) integrity of H9 / PC / imprint JSONs.
Output: results/statistics/D14_verify.json"""
import sys, os, json, csv
sys.path.insert(0, "/workspace/work/statistics")
import numpy as np
from sklearn.metrics import roc_auc_score

RES = "/workspace/results/statistics"; WORK = "/workspace/work/statistics"
with open(os.path.join(WORK, "d02_covariates.tsv")) as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
y = np.array([int(r["label_positive"]) for r in rows])
out = {}
for tag in ["H8", "H8c"]:
    O = np.load(os.path.join(RES, f"D14_{tag}_main_oof.npz")); M = np.load(os.path.join(WORK, f"d14_{tag.lower()}_null_metric_matrices.npz"))
    s = O["stratum"]; assert len(s) == len(y)
    maxd = 0.0
    for nm in ["M0_B0+Hx", "M1_B0+Hx+Kc", "M2_B0+Hx+Kcs", "M3_B0+Hx+Kc+Kcs"]:
        oof = O[f"oof__{nm}"]
        for r in range(oof.shape[0]):
            num = den = 0.0
            for k in range(5):
                ii = s == k; n1 = y[ii].sum(); n0 = ii.sum() - n1
                num += roc_auc_score(y[ii], oof[r][ii]) * n1 * n0; den += n1 * n0
            maxd = max(maxd, abs(num / den - M[f"{nm}__strat"][r, 0]), abs(roc_auc_score(y, oof[r]) - M[f"{nm}__pooled"][r, 0]))
    cols = M["cols_main"]; pb = M["pbhx"]; pos = np.searchsorted(cols, pb)
    d_obs = M["M3_B0+Hx+Kc+Kcs__strat"][:, 0].mean() - M["M1_B0+Hx+Kc__strat"][:, 0].mean()
    nd = M["M3_B0+Hx+Kc+Kcs__strat"][:, pos].mean(0) - M["M1_B0+Hx+Kc__strat"][:, pos].mean(0)
    out[tag] = {"max_abs_diff_engine_vs_sklearn_strat_and_pooled": float(maxd), "primary_dAUC_recomputed": float(d_obs),
                "primary_p_recomputed": float((1 + (nd >= d_obs).sum()) / (1 + len(nd))), "n_null": int(len(nd)),
                "null_frac_exactly_zero_or_negative": float((nd <= 0).mean())}
h9 = json.load(open(os.path.join(RES, "D14_H9_anatomy_results.json")))
out["H9"] = {"status": h9["status"], "targets": list(h9["targets"].keys()),
             "primary_dAUC": {t: round(v["contrasts"]["PRIMARY_Kd_beyond_S+Kf"]["dAUC"], 4) for t, v in h9["targets"].items()}}
pc = json.load(open(os.path.join(RES, "D14_H8_sensitivity_posctrl.json")))
out["PC"] = {k: round(v["contrasts"]["P3_vs_P1_strat"]["dAUC"], 4) for k, v in pc["posctrl_negatives"].items()}
im = json.load(open(os.path.join(RES, "D14_H9_imprint_results.json")))
out["H9opt"] = {"captured_share": im["captured_share_of_marginal_Kc_increment"]["point"], "Kc_beyond_I": im["pairs"]["Kc_beyond_I"]["dAUC"]}
out["ALL_PASS"] = bool(out["H8"]["max_abs_diff_engine_vs_sklearn_strat_and_pooled"] < 1e-12 and out["H8c"]["max_abs_diff_engine_vs_sklearn_strat_and_pooled"] < 1e-12
                       and h9["status"] == "complete")
json.dump(out, open(os.path.join(RES, "D14_verify.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
