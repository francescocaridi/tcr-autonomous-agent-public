"""Cycle 3 (a): honest in-fold test of the best Hamming-1 cluster. Pre-registered in results/statistics/design_v2_rev3.md.
usage: r3_infold.py time | run"""
import sys, json, time
import numpy as np
from scipy import sparse
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
import r1_lib as L

R = "/workspace/results/statistics/"; C2 = "/workspace/work/statistics/r2_cache/"
mode = sys.argv[1]
f, _ = L.load(); y = f["y"].astype(int); nu = f["nu"]
M = sparse.load_npz(C2 + "clusters_all_k8.npz").toarray().astype(np.float32)  # 320 x 5178
A = np.ascontiguousarray(M.T)  # 5178 x 320
m = A.shape[0]
jtop = json.load(open("/workspace/work/statistics/r3_cache/jtop.json"))["jtop"]
T, _ = L.ptable(256, 128)
SEEDS = [0, 1, 2, 3, 4]; B = 2000
rk = np.argsort(np.argsort(nu, kind="stable"), kind="stable"); ter = (rk * 3) // 320
strata = [np.where(ter == t)[0] for t in range(3)]


def pipeline(yy, detail=False):
    folds = []
    for s in SEEDS:
        skf = StratifiedKFold(5, shuffle=True, random_state=s)
        for tr, te in skf.split(np.zeros(320), yy): folds.append((s, tr, te))
    W = np.zeros((320, 2 * len(folds)), np.float32)
    for i, (s, tr, te) in enumerate(folds):
        W[tr, 2 * i] = 1.0; W[tr, 2 * i + 1] = yy[tr]
    Y = A @ W  # 5178 x 50 : training carriers, training positive carriers
    Z = []; AUC = []; det = []
    for si, s in enumerate(SEEDS):
        num = 0.0; var = 0.0; score = np.zeros(320)
        for fi in range(5):
            i = si * 5 + fi; _, tr, te = folds[i]
            ktr = Y[:, 2 * i].astype(int); k1tr = Y[:, 2 * i + 1].astype(int)
            p = T[ktr, k1tr]; pm = p.min()
            tied = np.where(p <= pm * (1 + 1e-12))[0]
            j = tied[np.argmax(ktr[tied])]
            d = 1.0 if k1tr[j] / ktr[j] > 0.5 else -1.0
            c = A[j, te]; kf = c.sum(); k1f = (c * yy[te]).sum()
            num += d * (k1f - kf / 2.0); var += kf * (64 - kf) / (4 * 63.0)
            score[te] = d * c
            if detail: det.append(dict(seed=s, fold=fi, cluster_col=int(j), train_p=float(pm), train_k=int(ktr[j]), train_pos=int(k1tr[j]), dir=int(d),
                                       heldout_k=int(kf), heldout_pos=int(k1f), heldout_dir_agree=bool(d * (k1f - kf / 2.0) > 0)))
        Z.append(num / np.sqrt(var) if var > 0 else 0.0); AUC.append(roc_auc_score(yy, score))
    return float(np.mean(Z)), float(np.mean(AUC)), Z, AUC, det


if mode == "time":
    t0 = time.time(); r = pipeline(y, detail=True)
    print("observed unit %.2fs" % (time.time() - t0), r[0], r[1], r[2])
    t0 = time.time()
    for b in range(10): pipeline(np.random.default_rng(70000 + b).permutation(y))
    print("perm unit %.2fs each; B=2000 x 2 calibrations est %.1f min" % ((time.time() - t0) / 10, 2 * 2000 * (time.time() - t0) / 10 / 60))
    sys.exit()

Zo, Ao, Zs, As, det = pipeline(y, detail=True)
res = dict(B=B, split_seeds=SEEDS, observed=dict(Zbar_PRIMARY=Zo, AUCbar=Ao, Z_per_seed=Zs, AUC_per_seed=As))
cols = [d["cluster_col"] for d in det]
res["stability"] = dict(n_fold_fits=len(det), n_distinct_clusters_selected=len(set(cols)), n_select_full_data_top=int(sum(c == jtop for c in cols)),
                        frac_select_full_data_top=float(np.mean([c == jtop for c in cols])), selected_counts={str(c): cols.count(c) for c in set(cols)},
                        n_heldout_dir_agree=int(sum(d["heldout_dir_agree"] for d in det)), n_dir_plus=int(sum(d["dir"] == 1 for d in det)))
res["per_fold"] = det
# pooled held-out table for the top cluster only (descriptive)
res["observed"]["heldout_total_carriers_over_folds_per_seed_mean"] = float(np.mean([sum(d["heldout_k"] for d in det if d["seed"] == s) for s in SEEDS]))
nullZ = {}; nullA = {}
for name, off in [("unrestricted", 70000), ("nunique_tertile_stratified", 80000)]:
    Zn = np.zeros(B); An = np.zeros(B)
    for b in range(B):
        rng = np.random.default_rng(off + b)
        if off == 70000: yp = rng.permutation(y)
        else:
            yp = y.copy()
            for ix in strata: yp[ix] = rng.permutation(y[ix])
        Zn[b], An[b], _, _, _ = pipeline(yp)
    np.savetxt(R + "r3_a_null_Zbar_%s.txt" % name, Zn); np.savetxt(R + "r3_a_null_AUCbar_%s.txt" % name, An)
    res[name] = dict(Z_null_mean=float(Zn.mean()), Z_null_sd=float(Zn.std()), Z_null_q95=float(np.percentile(Zn, 95)), Z_null_q99=float(np.percentile(Zn, 99)), Z_null_max=float(Zn.max()),
                     n_null_ge_obs=int((Zn >= Zo - 1e-9).sum()), p_perm_Zbar_PRIMARY=(1 + int((Zn >= Zo - 1e-9).sum())) / (B + 1),
                     AUC_null_mean=float(An.mean()), AUC_null_sd=float(An.std()), AUC_null_q95=float(np.percentile(An, 95)), AUC_null_max=float(An.max()),
                     p_perm_AUCbar_descriptive=(1 + int((An >= Ao - 1e-9).sum())) / (B + 1))
    print(name, res[name], flush=True)
res["decision"] = dict(p_unrestricted=res["unrestricted"]["p_perm_Zbar_PRIMARY"], p_stratified=res["nunique_tertile_stratified"]["p_perm_Zbar_PRIMARY"],
                       supported_alpha_0p05_both=bool(res["unrestricted"]["p_perm_Zbar_PRIMARY"] <= 0.05 and res["nunique_tertile_stratified"]["p_perm_Zbar_PRIMARY"] <= 0.05))
json.dump(res, open(R + "r3_a_infold_results.json", "w"), indent=1, allow_nan=False)
print(json.dumps({k: v for k, v in res.items() if k != "per_fold"}, indent=1))
