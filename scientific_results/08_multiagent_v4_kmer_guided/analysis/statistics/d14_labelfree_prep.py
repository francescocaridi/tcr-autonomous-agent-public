#!/usr/bin/env python
"""D14 label-free preparation, engine verification and timing (NO disease labels or study groups used).
D["y"] and D["group"] are deleted right after loading. Synthetic outcomes only (seed 20261400).
Outputs: /workspace/results/statistics/D14_labelfree_prep.json"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d14_common as d14
import d08_common as dc
import numpy as np

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
D = d14.load_all(need_S=True)
del D["y"]; del D["group"]  # label-free guarantee
n = D["n"]; out = {"start": start, "note": "label-free: disease label and study group removed before any computation"}
s = D["stratum"]
out["stratum_counts_all908"] = {d14.STRATA_NAMES[k]: int((s == k).sum()) for k in range(5)}
out["stratum5_all_hla_empty"] = int(((s == 4) & (D["hla_all_empty"] == 1)).sum())
out["Hxs_extra_names"] = D["Hxs_names"]; out["Hxs_extra_n"] = len(D["Hxs_names"])
for m in ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQ8(DQB1*03:02)", "DQB1*06:02(protective)", "A*02:01(A_201)", "DPB1*04:01(DPB1_401)"]:
    v = D["mk"][m]
    out.setdefault("marker_all908", {})[m] = {"carrier": int((v == 1).sum()), "noncarrier": int((v == 0).sum()), "unknown": int((v == -1).sum())}
    out.setdefault("marker_by_stratum_all908", {})[m] = {d14.STRATA_NAMES[k]: [int(((v == 1) & (s == k)).sum()), int(((v == 0) & (s == k)).sum())] for k in range(5)}
for nm, C in [("Kc", D["Cc"]), ("Kf", D["Cf"]), ("Kd", D["Cd"])]:
    out.setdefault("kmer_features_median_ge5_all908", {})[nm] = int((np.median(C, 0) >= 5).sum())
    out.setdefault("kmer_total_per_rep_min_median", {})[nm] = [float(C.sum(1).min()), float(np.median(C.sum(1)))]
rows = np.arange(n)
out["G_dim"] = int(d14.GBlock(D).X(rows, rows).shape[1]); out["S_dim"] = int(dc.SBlock(D).X(rows, rows).shape[1])

# ---------- engine verification (synthetic outcomes) ----------
rng = np.random.default_rng(20261400)
Ysyn = (rng.random((n, 30)) < 0.33).astype(float)
ver = {}
blocks = {"Kc": dc.KmerBlock(D["Cc"]), "Kcs": d14.Masked("Kc", s), "Kc_one": d14.Masked("Kc", np.zeros(n, int)), "S": dc.SBlock(D)}
folds = dc.make_folds(s, 1, 20261211)
cols_all = np.arange(30)
# (1) engine2 vs inherited dc.run_engine (one block and two blocks) on identical folds
modsA = [{"name": "a", "Z": "B0+Hx", "blocks": ["Kc"], "cols": "c"}, {"name": "b", "Z": "B0", "blocks": ["S", "Kc"], "cols": "c"}]
AUC0, OOF0, _, _ = dc.run_engine(D, rows, Ysyn, {"c": cols_all}, modsA, blocks, folds, log=lambda x: None)
modsB = [{"name": "a", "Z": "B0+Hx", "blocks": ["Kc"], "cols": cols_all}, {"name": "b", "Z": "B0", "blocks": ["S", "Kc"], "cols": cols_all},
         {"name": "c", "Z": "B0+Hx", "blocks": ["Kc_one"], "cols": cols_all}]
MET, OOF, _, _ = d14.run_engine2(D, rows, Ysyn, modsB, blocks, folds, d14.pooled_metric_fn, log=lambda x: None)
ver["engine2_vs_dc_onblock_max_abs_auc_diff"] = float(np.abs(MET["a"]["pooled"][0] - AUC0["a"][0]).max())
ver["engine2_vs_dc_twoblock_max_abs_auc_diff"] = float(np.abs(MET["b"]["pooled"][0] - AUC0["b"][0]).max())
ver["mask_all_one_equals_unmasked_max_abs_oof_diff"] = float(np.abs(OOF["c"][0] - OOF["a"][0]).max())
# (2) masked kernel == primal ridge on stratum-expanded residualized features (fold 0, fixed lambda) for one column
tr, te = folds[0][0]
Z = d14.make_Z2(D, "B0+Hx", rows, tr); A = np.linalg.pinv(Z[tr])
X = blocks["Kc"].X(rows, tr)
B = A @ X[tr]; Xr = X - Z @ B                      # residualize features on Z (training coefficients)
G = X @ X.T; Gr_eng = dc.resid_gram(G, Z, A, tr)    # engine residualized+normalized Gram
scale = np.trace((Xr @ Xr.T)[np.ix_(tr, tr)]) / len(tr)
Xe = np.hstack([Xr * (s == k)[:, None] for k in range(5)]) / np.sqrt(scale)
Gm = Gr_eng * (s[:, None] == s[None, :])
lam = 3.0; yv = Ysyn[:, 0]
beta = A @ yv[tr]; r0 = yv[tr] - Z[tr] @ beta
w = np.linalg.solve(Xe[tr].T @ Xe[tr] + lam * np.eye(Xe.shape[1]), Xe[tr].T @ r0)
p_primal = Z[te] @ beta + Xe[te] @ w
alpha = np.linalg.solve(Gm[np.ix_(tr, tr)] + lam * np.eye(len(tr)), r0)
p_kernel = Z[te] @ beta + Gm[np.ix_(te, tr)] @ alpha
ver["masked_kernel_vs_primal_expanded_max_abs_pred_diff"] = float(np.abs(p_primal - p_kernel).max())
ver["ALL_PASS"] = bool(ver["engine2_vs_dc_onblock_max_abs_auc_diff"] < 1e-10 and ver["engine2_vs_dc_twoblock_max_abs_auc_diff"] < 1e-10
                       and ver["mask_all_one_equals_unmasked_max_abs_oof_diff"] < 1e-8 and ver["masked_kernel_vs_primal_expanded_max_abs_pred_diff"] < 1e-6)
out["engine_verification"] = ver
print(json.dumps(ver, indent=1), flush=True)

# ---------- timing: H8 one repeat (5 folds) with 1+1700 synthetic columns, all planned H8 models ----------
P = 1701
Yt = (rng.random((n, P)) < 0.33).astype(float)
allc = np.arange(P); c_hx = np.arange(0, 1501); c_hxs = np.r_[0, np.arange(1501, 1701)]
blocks8 = {"Kc": dc.KmerBlock(D["Cc"]), "Kcs": d14.Masked("Kc", s)}
mods8 = [{"name": "M0", "Z": "B0+Hx", "blocks": [], "cols": c_hx}, {"name": "M1", "Z": "B0+Hx", "blocks": ["Kc"], "cols": c_hx},
         {"name": "M2", "Z": "B0+Hx", "blocks": ["Kcs"], "cols": c_hx}, {"name": "M3", "Z": "B0+Hx", "blocks": ["Kc", "Kcs"], "cols": c_hx},
         {"name": "M4", "Z": "B0+Hxs", "blocks": [], "cols": c_hxs}, {"name": "M5", "Z": "B0+Hxs", "blocks": ["Kc"], "cols": c_hxs},
         {"name": "M6", "Z": "B0+Hxs", "blocks": ["Kc", "Kcs"], "cols": c_hxs}]
t1 = time.time()
MET, OOF, HYP, tf = d14.run_engine2(D, rows, Yt, mods8, blocks8, dc.make_folds(s, 1, 20261211), d14.make_metric_fn(s, 5), log=lambda x: None)
out["timing_H8_one_repeat_s"] = round(time.time() - t1, 1); out["timing_H8_per_fold_s"] = [round(x, 1) for x in tf]
print("H8 repeat", out["timing_H8_one_repeat_s"], flush=True)
# ---------- timing: H9 one target-like subset (n=520 random rows), one repeat, all planned H9 models ----------
sub = np.sort(rng.choice(n, 520, replace=False)); yt = (rng.random((520, 1)) < 0.35).astype(float)
blocks9 = {"G": d14.GBlock(D), "S": dc.SBlock(D), "Kf": dc.KmerBlock(D["Cf"]), "Kc": dc.KmerBlock(D["Cc"]), "Kd": dc.KmerBlock(D["Cd"])}
c0 = np.array([0])
mods9 = [{"name": nm, "Z": "B0", "blocks": bl, "cols": c0} for nm, bl in [("B0", []), ("G", ["G"]), ("S", ["S"]), ("Kf", ["Kf"]), ("Kc", ["Kc"]), ("Kd", ["Kd"]),
         ("S+Kf", ["S", "Kf"]), ("S+Kf+Kd", ["S", "Kf", "Kd"]), ("S+Kf+Kc", ["S", "Kf", "Kc"]), ("S+Kc", ["S", "Kc"]), ("Kf+Kd", ["Kf", "Kd"]), ("G+Kd", ["G", "Kd"])]]
t1 = time.time()
MET, OOF, HYP, tf = d14.run_engine2(D, sub, yt, mods9, blocks9, dc.make_folds(yt[:, 0].astype(int), 1, 20261211), d14.pooled_metric_fn, log=lambda x: None)
out["timing_H9_one_target_one_repeat_s"] = round(time.time() - t1, 1)
print("H9 repeat", out["timing_H9_one_target_one_repeat_s"], flush=True)
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds_total"] = round(time.time() - T0, 1)
json.dump(out, open(os.path.join(dc.RES, "D14_labelfree_prep.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "engine_verification"}, indent=1))
