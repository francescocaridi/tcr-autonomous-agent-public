"""F2 lenient in-fold selection CV. In training fold: sequences with >=8 training carriers, doubled min-tail p<0.01 (no BH), sign-count score.
Primary = mean over split seeds 0..4 of pooled OOF AUC. Null: B=500 label permutations (seeds 40000+b), identical pipeline incl. re-stratified splits.
Secondary: permutation within n_unique tertiles (seeds 45000+b). usage: r2_f2.py [B]"""
import sys, json, time
import numpy as np
from scipy.stats import spearmanr
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
import r1_lib as L

R = "/workspace/results/statistics/"
B = int(sys.argv[1]) if len(sys.argv) > 1 else 500
f, X = L.load(); y = f["y"]; nu = f["nu"]
cnt = np.load(L.C + "cnt_ge3.npy"); X8 = X[:, np.where(cnt >= 8)[0]].tocsr()
T, minp = L.ptable(256, 128)
SEEDS = [0, 1, 2, 3, 4]


def pipeline(yv):
    aucs = []; oofs = []; nothing = 0; nsel_tot = []
    for s in SEEDS:
        oof = np.zeros(320)
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=s).split(np.zeros(320), yv):
            Xtr = X8[tr]
            k = np.asarray(Xtr.sum(0)).ravel().astype(int); k1 = np.asarray(Xtr.T @ yv[tr].astype(np.float32)).ravel().astype(int)
            n1 = int(yv[tr].sum())
            p = T[k, k1]
            sel = np.where((k >= 8) & (p < 0.01))[0]
            nothing += int(len(sel) == 0); nsel_tot.append(len(sel))
            if len(sel):
                sg = np.where(k1[sel] / k[sel] > n1 / 256, 1.0, -1.0)
                oof[te] = np.asarray(X8[te][:, sel] @ sg).ravel()
        aucs.append(roc_auc_score(yv, oof)); oofs.append(oof)
    return float(np.mean(aucs)), aucs, np.array(oofs), nothing, nsel_tot


t = time.time(); obs, aucs, oofs, nothing, nsel = pipeline(y)
print("observed", obs, aucs, "nothing-selected folds of 25:", nothing, "n_sel per fold", nsel, "unit time %.1fs" % (time.time() - t), flush=True)
res = dict(observed_mean_auc=obs, observed_auc_per_seed=aucs, observed_nothing_selected_folds_of_25=nothing, observed_nsel_per_fold=nsel, B=B,
           unit_seconds=time.time() - t, n_candidates_k_ge_8=int(X8.shape[1]))
s0 = oofs[0]
res["spearman_oof_seed0_vs_nunique"] = None if np.all(s0 == s0[0]) else [float(v) for v in spearmanr(s0, nu)]
res["n_distinct_oof_scores_seed0"] = int(len(np.unique(s0)))
tert = (np.argsort(np.argsort(nu, kind="stable"), kind="stable") * 3) // 320
for name, seedbase in [("unrestricted", 40000), ("nunique_tertile_stratified", 45000)]:
    a = np.zeros(B); nt = np.zeros(B); ns = np.zeros(B); t = time.time()
    for b in range(B):
        rng = np.random.default_rng(seedbase + b)
        if name == "unrestricted": yp = rng.permutation(y)
        else:
            yp = y.copy()
            for g in range(3):
                ix = np.where(tert == g)[0]; yp[ix] = rng.permutation(y[ix])
        a[b], _, _, nt[b], nl = pipeline(yp); ns[b] = np.mean(nl)
        if b == 0: print(name, "one null unit %.1fs -> est total %.0fs" % (time.time() - t, (time.time() - t) * B), flush=True)
    res[name] = dict(null_mean=float(a.mean()), null_sd=float(a.std()), null_min=float(a.min()), null_q025=float(np.percentile(a, 2.5)), null_median=float(np.median(a)),
                     null_q975=float(np.percentile(a, 97.5)), null_max=float(a.max()), n_null_ge_obs=int((a >= obs - 1e-12).sum()),
                     p_perm=(1 + int((a >= obs - 1e-12).sum())) / (B + 1), mean_selected_per_fold_null=float(ns.mean()),
                     frac_null_folds_nothing_selected=float(nt.sum() / (25 * B)), secs=time.time() - t)
    np.savetxt(R + "r2_F2_null_auc_%s.txt" % name, a, fmt="%.6f")
    print(name, res[name], flush=True)
res["decision"] = dict(unrestricted_p=res["unrestricted"]["p_perm"], stratified_p=res["nunique_tertile_stratified"]["p_perm"],
                       supported=bool(res["unrestricted"]["p_perm"] <= 0.05 / 3 and res["nunique_tertile_stratified"]["p_perm"] <= 0.05 / 3))
json.dump(res, open(R + "r2_F2_results.json", "w"), indent=1, allow_nan=False)
print(res)
