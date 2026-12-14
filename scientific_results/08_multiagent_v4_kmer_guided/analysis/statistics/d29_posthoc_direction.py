#!/usr/bin/env python
"""D29 POST-HOC (deviation; added after viewing primary results) directional check, NO new fitting of any T1D model.
Saved cycle-1 OOF scores (results/statistics/D03_main_oof_and_auc.npz; T1D vs all negatives, R=10): delta_i = mean_r
[OOF(M2 B0+Kc) - OOF(M0 B0)] = the Kc component of the cycle-1 T1D score for repertoire i (row i held out of its scoring model).
Among label-negatives: AUC of delta for FDR (1) vs CTRL (0) [genetic reading predicts > 0.5: relatives shifted toward T1D on the
Kc axis]; after OLS residualisation of delta on B0 and on B0+H columns fitted on the analysis rows (group outcome NOT used).
Uncertainty: stratified bootstrap (B=2000, seed 202612350); p one-sided from within-cell permutation of the group outcome
(age band x sex x depth tertile cells; P=5000, seed 202612351) with scores held fixed (valid: scores do not use the H12 outcome).
Descriptive CTRL vs SDR as well."""
import sys, os, json, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d29_common as c29
import numpy as np
dc = c29.dc

D = c29.load()
z = np.load(os.path.join(dc.RES, "D03_main_oof_and_auc.npz"), allow_pickle=True)
assert list(z["rid"]) == list(D["rid"])
delta_all = (z["oof__M2_B0+Kc"] - z["oof__M0_B0"]).mean(0)
out = {"note": "POST-HOC directional check using saved cycle-1 T1D-label OOF scores (no new T1D fitting); descriptive/exploratory",
       "start_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")}


def auc(s, y):
    return float(dc.auc_cols(s[:, None], y[:, None])[0])


def resid(v, Z):
    b, *_ = np.linalg.lstsq(Z, v, rcond=None)
    return v - Z @ b


for pos in ["FDR", "SDR"]:
    rows, y = c29.select_rows(D, (pos,))
    D["Hrich"], _ = c29.hrich_for_rows(D, rows)
    allr = np.arange(len(rows))
    d = delta_all[rows]
    variants = {"raw": d, "resid_B0": resid(d, dc.make_Z(D, "B0", rows, allr)), "resid_B0+H": resid(d, dc.make_Z(D, "B0+H", rows, allr)),
                "resid_B0+Hx": resid(d, dc.make_Z(D, "B0+Hx", rows, allr))}
    W = dc.boot_counts(y, 2000, 202612350)
    Yp = dc.strat_perms(y, c29.perm_cells_A(D, rows), 5000, 202612351)
    o = {"n": int(len(rows)), "n_pos": int(y.sum()),
         "mean_delta_CTRL": float(d[y == 0].mean()), "mean_delta_pos": float(d[y == 1].mean())}
    for k, s in variants.items():
        a = auc(s, y); b = dc.boot_auc(s, y, W)
        pn = dc.auc_cols(np.repeat(s[:, None], Yp.shape[1], 1), Yp)
        o[k] = {"auc": a, "boot95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))],
                "perm_p_one_sided_gt": float((1 + (pn >= a).sum()) / (1 + len(pn))), "perm_null_mean": float(pn.mean())}
    out[f"CTRL_vs_{pos}"] = o
out["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
json.dump(out, open(os.path.join(dc.RES, "D29_posthoc_direction_results.json"), "w"), indent=1)
print(json.dumps(c29.r4(out), indent=1))
