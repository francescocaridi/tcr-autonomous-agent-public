#!/usr/bin/env python
"""D14 H9-opt (frozen plan; REAL LABEL, descriptive decomposition, no nulls). T1D vs all negatives, R=5 outer repeats x 5-fold
(seeds 20261211+r, key label x age band). In each outer training fold, HLA-imprint scores I (DR3_any, DR4_any, DQ8, DQ2,
DQB1*06:02) = Kc-only kernel ridge (Z = intercept; in-fold filter/standardization on the fitting rows; GCV) trained on TRAINING
NEGATIVES with known marker status; cross-fitted over 5 inner folds (seed 20261411+10r+f) for training rows; outer test rows
scored by the mean of the 5 inner models (no test labels or test HLA used). T1D models with I as unpenalized columns.
Bootstrap B=1000 seed 20261213. Output: results/statistics/D14_H9_imprint_results.json"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d14_common as d14
import d08_common as dc
import numpy as np
from sklearn.model_selection import StratifiedKFold

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
D = d14.load_all(need_S=False)
n = D["n"]; y = D["y"]; rows = np.arange(n)
MARK = ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQ8(DQB1*03:02)", "DQ2(DQB1*02:01)", "DQB1*06:02(protective)"]
R = 5
folds = dc.make_folds((y * 10 + D["ageband"]).astype(int), R, 20261211)
kb = dc.KmerBlock(D["Cc"])
ones = np.ones((n, 1))


def kr_fit_predict(G, fit, pred, yfit):
    A = np.linalg.pinv(ones[fit]); Gr = dc.resid_gram(G, ones, A, fit)
    beta = float(yfit.mean()); r0 = yfit - beta
    e, U = np.linalg.eigh(Gr[np.ix_(fit, fit)]); k = e > 1e-9 * e.max(); e = e[k]; U = U[:, k]
    c = U.T @ r0; c2 = c ** 2
    rss = (r0 ** 2).sum() - c2.sum() + ((dc.LAMS[:, None] / (e[None, :] + dc.LAMS[:, None])) ** 2) @ c2
    df = 1 + (e[None, :] / (e[None, :] + dc.LAMS[:, None])).sum(1)
    li = int((len(fit) * rss / (len(fit) - df) ** 2).argmin())
    return beta + Gr[np.ix_(pred, fit)] @ U @ (c / (e + dc.LAMS[li])), li


ISC = {}; lam_idx = []
imp_auc = {m: {"test_neg": [], "test_T1D": []} for m in MARK}
for r, fr in enumerate(folds):
    oof_imp = np.zeros((n, len(MARK)))
    for f, (tr, te) in enumerate(fr):
        I = np.zeros((n, len(MARK))); te_acc = np.zeros((len(te), len(MARK)))
        skf = StratifiedKFold(5, shuffle=True, random_state=20261411 + 10 * r + f)
        for itr_pos, iho_pos in skf.split(np.zeros(len(tr)), y[tr]):
            itr = tr[itr_pos]; iho = tr[iho_pos]
            fitneg = itr[y[itr] == 0]
            X = kb.X(rows, fitneg)               # filter + standardization fit on the inner fitting rows only
            G = X @ X.T
            for j, m in enumerate(MARK):
                v = D["mk"][m]; fit = fitneg[v[fitneg] != -1]; yfit = (v[fit] == 1).astype(float)
                pr, li = kr_fit_predict(G, fit, np.r_[iho, te], yfit); lam_idx.append(li)
                I[iho, j] = pr[:len(iho)]; te_acc[:, j] += pr[len(iho):] / 5.0
        I[te] = te_acc
        ISC[(r, f)] = I
        oof_imp[te] = te_acc
    for j, m in enumerate(MARK):
        v = D["mk"][m]
        for nm, sel in [("test_neg", (y == 0) & (v != -1)), ("test_T1D", (y == 1) & (v != -1))]:
            ii = np.nonzero(sel)[0]
            imp_auc[m][nm].append(float(dc.auc_cols(oof_imp[ii, j][:, None], (v[ii] == 1).astype(float)[:, None])[0]))
    print(f"repeat {r} imprint done {time.time() - T0:.0f}s", flush=True)
t_imp = time.time() - T0
blocks = {"Kc": kb}
c0 = np.array([0])
mods = [{"name": nm, "Z": z, "blocks": b, "cols": c0} for nm, z, b in
        [("B0", "B0", []), ("B0+I", "B0+I", []), ("B0+Kc", "B0", ["Kc"]), ("B0+I+Kc", "B0+I", ["Kc"]), ("B0+H", "B0+H", []),
         ("B0+H+I", "B0+H+I", []), ("B0+Hx", "B0+Hx", []), ("B0+Hx+I", "B0+Hx+I", [])]]
Mb = {M["name"]: M for M in mods}
MET, OOF, HYP, _ = d14.run_engine2(D, rows, y[:, None], mods, blocks, folds, d14.pooled_metric_fn, log=lambda x: None,
                                   zextra=lambda r, f: ISC[(r, f)])
W = dc.boot_counts(y, 1000, 20261213)
res = {"start": start, "R": R, "markers": MARK, "seconds_imprint": round(t_imp, 1),
       "imprint_lambda_idx_lower_upper_bound_hits": [int(sum(i == 0 for i in lam_idx)), int(sum(i == len(dc.LAMS) - 1 for i in lam_idx)), len(lam_idx)],
       "imprint_OOF_auc_for_own_marker": {m: {k: [float(np.mean(v)), float(min(v)), float(max(v))] for k, v in d.items()} for m, d in imp_auc.items()},
       "single_auc": {nm: float(MET[nm]["pooled"][:, 0].mean()) for nm in MET}}
pairs = {"I_over_B0": ("B0+I", "B0"), "Kc_over_B0": ("B0+Kc", "B0"), "Kc_beyond_I": ("B0+I+Kc", "B0+I"), "I+Kc_over_B0": ("B0+I+Kc", "B0"),
         "H_over_B0": ("B0+H", "B0"), "I_beyond_H": ("B0+H+I", "B0+H"), "H_beyond_I": ("B0+H+I", "B0+I"),
         "Hx_over_B0": ("B0+Hx", "B0"), "I_beyond_Hx": ("B0+Hx+I", "B0+Hx"), "Hx_beyond_I": ("B0+Hx+I", "B0+I")}
res["pairs"] = {k: d14.summarize(MET, OOF, Mb[f], Mb[b], "pooled", None, y, W) for k, (f, b) in pairs.items()}
bI = np.mean([dc.boot_auc(OOF["B0+I"][r], y, W) for r in range(R)], 0)
bK = np.mean([dc.boot_auc(OOF["B0+Kc"][r], y, W) for r in range(R)], 0)
b0 = np.mean([dc.boot_auc(OOF["B0"][r], y, W) for r in range(R)], 0)
share = (bI - b0) / (bK - b0)
res["captured_share_of_marginal_Kc_increment"] = {"point": res["pairs"]["I_over_B0"]["dAUC"] / res["pairs"]["Kc_over_B0"]["dAUC"],
                                                  "boot95_ratio": [float(np.percentile(share, 2.5)), float(np.percentile(share, 97.5))],
                                                  "note": "ratio of AUC increments on the same baseline; bootstrap over repertoires (ignores training variability)"}
res["hyper"] = d14.hyp_summary2(HYP)
res["end"] = datetime.datetime.now().isoformat(timespec="seconds"); res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(os.path.join(dc.RES, "D14_H9_imprint_results.json"), "w"), indent=1)
print(json.dumps(dc.r4({k: res[k] for k in ["imprint_OOF_auc_for_own_marker", "single_auc", "captured_share_of_marginal_Kc_increment", "imprint_lambda_idx_lower_upper_bound_hits"]}), indent=1))
for k, v in res["pairs"].items():
    print(k, round(v["auc_base"], 4), "->", round(v["auc_full"], 4), "d", round(v["dAUC"], 4), [round(x, 4) for x in v["dAUC_boot95"]],
          "rep", [round(v["dAUC_rep_min"], 4), round(v["dAUC_rep_max"], 4)])
print({k: (v["lam_median"], v["n_at_lower_bound"], v["n_at_upper_bound"]) for k, v in res["hyper"].items()})
print("seconds", res["seconds"])
