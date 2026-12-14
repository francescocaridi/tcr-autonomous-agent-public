#!/usr/bin/env python
"""D03 sensitivity + positive control (frozen plan sections 5 Se2, Se3, Se5 and POSITIVE CONTROL).
Seeds: folds 20261211+r; Se2 perms 20261218; posctrl perms 20261219; bootstrap 20261213."""
import sys, os, json, time, datetime
import numpy as np
sys.path.insert(0, "/workspace/work/statistics")
import d03_common as dc
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.model_selection import StratifiedKFold

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
logf = open(os.path.join(dc.WORK, "d03_run_sens.log"), "w")


def log(s):
    logf.write(s + "\n"); logf.flush()


D = dc.load_data(need_k3=True, need_thin=False)
n = D["n"]; y = D["y"]
blocks = {"Kc": dc.KmerBlock(D["Cc"])}
models = [{"name": "M0_B0", "Z": "B0", "blocks": [], "cols": "prim"},
          {"name": "M1_Kc_only", "Z": "int", "blocks": ["Kc"], "cols": "real"},
          {"name": "M2_B0+Kc", "Z": "B0", "blocks": ["Kc"], "cols": "prim"}]
out = {"start": start}


def run_subset(rows, ysub, label, P, pseed, R=5, groups=None, key=None):
    t = time.time()
    strata = D["strata"][rows]
    Y = np.column_stack([ysub, dc.strat_perms(ysub, strata, P, pseed)]) if P else ysub[:, None]
    colsets = {"prim": np.arange(1 + P), "real": np.array([0])}
    if key is None:
        key = (ysub * 10 + D["ageband"][rows]).astype(int)
    folds = dc.make_folds(key, R, 20261211, groups=groups)
    AUC, OOF, HYP, _ = dc.run_engine(D, rows, Y, colsets, models, blocks, folds, log=log)
    W = dc.boot_counts(ysub, 1000, 20261213)
    r = {"n": int(len(rows)), "n_pos": int(ysub.sum()), "R": R, "P": P,
         "single": {k: dc.summarize_single(AUC, OOF, k, ysub, W) for k in AUC},
         "dAUC_M2_vs_M0": dc.summarize_pair(AUC, OOF, "M2_B0+Kc", "M0_B0", ysub, W, np.arange(1, 1 + P) if P else None),
         "lambda_M2_real": [h[1] for h in HYP["M2_B0+Kc"]], "seconds": round(time.time() - t, 1)}
    log(f"{label}: done {r['seconds']}s")
    return r


# ---- Se2 subsets ----
se2 = {}
sel = np.nonzero((y == 1) | (D["group"] == "CTRL"))[0]; se2["a_T1D_vs_CTRL"] = run_subset(sel, y[sel], "CTRL", 200, 20261218)
sel = np.nonzero((y == 1) | (D["group"] == "FDR"))[0]; se2["b_T1D_vs_FDR"] = run_subset(sel, y[sel], "FDR", 200, 20261218)
sel = np.nonzero(D["age"] < 20)[0]; se2["c_age_lt20_all_groups"] = run_subset(sel, y[sel], "age<20", 200, 20261218)
se2["c_age_lt20_all_groups"]["composition"] = {g: int(((D["group"] == g) & (D["age"] < 20)).sum()) for g in ["T1D", "CTRL", "FDR", "SDR"]}
out["Se2_subset_refits"] = se2
# ---- Se3 grouped CV (HLA-identical components) ----
allr = np.arange(n)
out["Se3_grouped_cv_hla_identical"] = run_subset(allr, y, "grouped", 0, None, groups=D["hla_ident_group"], key=y.astype(int))
out["Se3_grouped_cv_hla_identical"]["n_multi_member_groups"] = int(sum(np.bincount(D["hla_ident_group"]) > 1))
# ---- Positive control (negatives only; outcome = HLA marker) ----
pc = {}
for m in ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQB1*06:02(protective)"]:
    v = D["mk"][m]
    sel = np.nonzero((y == 0) & (v != -1))[0]
    ym = (v[sel] == 1).astype(float)
    r = run_subset(sel, ym, f"posctrl {m}", 200, 20261219)
    r["n_excluded_unknown_marker_among_negatives"] = int(((y == 0) & (v == -1)).sum())
    r["role"] = "primary" if m != "DQB1*06:02(protective)" else "secondary"
    pc[m] = r
out["PosCtrl_negatives_HLA_marker"] = pc
log(f"posctrl done {time.time() - T0:.1f}s")
# ---- Se5 logistic model-family check (repeat-0 folds of main) ----
t = time.time()
key = (y * 10 + D["ageband"]).astype(int)
folds = dc.make_folds(key, 1, 20261211)[0]
oof_b = np.zeros(n); oof_f = np.zeros(n); Cs_chosen = []
for f, (tr, te) in enumerate(folds):
    Z = dc.make_Z(D, "B0", allr, tr)[:, 1:]
    mu = Z[tr].mean(0); sd = Z[tr].std(0); sd[sd == 0] = 1; Zs = (Z - mu) / sd
    Xk = blocks["Kc"].X(allr, tr)
    lb = LogisticRegression(C=1e4, max_iter=5000).fit(Zs[tr], y[tr]); oof_b[te] = lb.decision_function(Zs[te])
    F = np.hstack([30.0 * Zs, Xk])
    lf = LogisticRegressionCV(Cs=[1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2], cv=StratifiedKFold(3, shuffle=True, random_state=20261211),
                              scoring="roc_auc", max_iter=3000).fit(F[tr], y[tr])
    oof_f[te] = lf.decision_function(F[te]); Cs_chosen.append(float(lf.C_[0]))
    log(f"Se5 fold {f} {time.time() - t:.1f}s C={lf.C_[0]}")
W = dc.boot_counts(y, 1000, 20261213)
ab = dc.auc_cols(oof_b[:, None], y[:, None])[0]; af = dc.auc_cols(oof_f[:, None], y[:, None])[0]
bd = dc.boot_auc(oof_f, y, W) - dc.boot_auc(oof_b, y, W)
out["Se5_logistic_repeat0"] = {"auc_logistic_B0": float(ab), "auc_logistic_B0+Kc": float(af), "dAUC": float(af - ab),
                               "dAUC_boot95": [float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))],
                               "C_chosen": Cs_chosen, "seconds": round(time.time() - t, 1)}
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds_total"] = round(time.time() - T0, 1)
with open(os.path.join(dc.RES, "D03_sensitivity_posctrl_results.json"), "w") as fh:
    json.dump(out, fh, indent=1)
# compact print
def brief(r):
    s = r["single"]; d = r["dAUC_M2_vs_M0"]
    return {"n": r["n"], "n_pos": r["n_pos"], "AUC_M0": round(s["M0_B0"]["auc_mean"], 4), "AUC_M1": round(s["M1_Kc_only"]["auc_mean"], 4),
            "AUC_M1_ci": [round(x, 4) for x in s["M1_Kc_only"]["auc_boot95"]],
            "AUC_M2": round(s["M2_B0+Kc"]["auc_mean"], 4), "dAUC": round(d["dAUC_mean_over_repeats"], 4),
            "dAUC_ci": [round(x, 4) for x in d["dAUC_boot95"]], "perm_p": d.get("perm_p_one_sided"),
            "null_q95": d.get("null_dAUC_q95")}
for k, v in out["Se2_subset_refits"].items():
    print(k, brief(v))
print("Se3", brief(out["Se3_grouped_cv_hla_identical"]))
for k, v in pc.items():
    print("PC", k, brief(v), "excluded_unknown", v["n_excluded_unknown_marker_among_negatives"])
print("Se5", out["Se5_logistic_repeat0"])
print("seconds_total", out["seconds_total"])
logf.close()
