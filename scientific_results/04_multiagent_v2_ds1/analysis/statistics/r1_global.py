"""Perm-null summaries, full-data max-statistic candidate lists (H-A, H-B), in-fold selection log."""
import json, numpy as np
from scipy.stats import rankdata, norm
import r1_lib as L

R = "/workspace/results/statistics/"; CK = "/workspace/work/statistics/r1_ckpt/"
f, X = L.load(); y = f["y"]; F = f["F3"]; K3 = f["K3"]
obs = json.load(open(R + "r1_observed.json"))
seqs = open(L.C + "seq_ge3.txt").read().split("\n")
out = {}
# ---- permutation null summaries
for fam in ["A", "B", "Z"]:
    d = np.load(CK + "perm_%s_0_500.npz" % fam)
    a = d["auc"]; o = obs[fam]["auc_seed0"]; B = len(a)
    out["perm_" + fam] = dict(B=B, obs_seed0=o, p_ge=(1 + int((a >= o - 1e-12).sum())) / (1 + B), n_null_gt_obs=int((a > o + 1e-12).sum()),
                              n_null_eq_obs=int((np.abs(a - o) <= 1e-12).sum()),
                              null_min=float(a.min()), null_q025=float(np.percentile(a, 2.5)), null_median=float(np.median(a)), null_q975=float(np.percentile(a, 97.5)),
                              null_max=float(a.max()), null_mean=float(a.mean()), null_sd=float(a.std()),
                              frac_null_exactly_0p5=float((a == 0.5).mean()), frac_null_nothing_selected_all_5_folds=float((d["nothing"] == 5).mean()),
                              mean_nothing_folds=float(d["nothing"].mean()), n_null_with_any_selection=int((d["nsel"] > 0).sum()),
                              max_total_selected=int(d["nsel"].max()), p_ge_obs_one_sided_upper_tail_strict=(1 + int((a > o + 1e-12).sum())) / (1 + B))
    np.savetxt(R + "r1_perm_null_%s.txt" % fam, a, fmt="%.6f")
    print(fam, out["perm_" + fam], flush=True)

# ---- H-A global candidates (Tarone family on full data, n=320, n1=160)
n, n1 = 320, 160
T, minp = L.ptable(n, n1)
k = np.asarray(X.sum(0)).ravel().astype(int); k1 = np.asarray(X.T @ y.astype(np.float32)).ravel().astype(int)
mstar, fam = L.tarone(minp[k]); fidx = np.where(fam)[0]
pobs = T[k[fidx], k1[fidx]]
Xf = X[:, fidx].tocsc()
rng_seeds = [np.random.default_rng(5000 + b).permutation(y) for b in range(1000)]
minp_null = np.array([T[k[fidx], np.asarray(Xf.T @ yp.astype(np.float32)).ravel().astype(int)].min() for yp in rng_seeds])
o = np.argsort(pobs)[:25]
rows = []
for j in o:
    padj = (1 + int((minp_null <= pobs[j]).sum())) / 1001
    rows.append(dict(seq=seqs[fidx[j]], n_carriers=int(k[fidx[j]]), pos=int(k1[fidx[j]]), neg=int(k[fidx[j]] - k1[fidx[j]]), p_fisher_2sided=float(pobs[j]), fwer_p_maxstat=padj))
out["A_global"] = dict(m_star=int(mstar), family_size=int(len(fidx)), min_carriers_in_family=int(k[fidx].min()), min_carriers_to_reach_rank1_BH=int(np.where(minp <= L.Q / len(fidx))[0][np.where(minp <= L.Q / len(fidx))[0] >= 3].min()),
                       smallest_p=float(pobs.min()), n_p_lt_0p05_raw=int((pobs < 0.05).sum()), expected_raw_p_lt_0p05_if_uniform=float(0.05 * len(fidx)),
                       n_FWER_sig_0p05=int(sum(r["fwer_p_maxstat"] <= 0.05 for r in rows)), min_p_null_median=float(np.median(minp_null)), min_p_null_q05=float(np.percentile(minp_null, 5)), top25=rows)
print("A_global", {kk: v for kk, v in out["A_global"].items() if kk != "top25"}); print(rows[:5])

# ---- H-B global rank-sum with max|z| permutation
Rk = rankdata(F, axis=0); n0 = 160
var = np.zeros(8000)
for j in range(8000):
    _, t = np.unique(F[:, j], return_counts=True)
    var[j] = n1 * n0 / 12 * ((n + 1) - (t ** 3 - t).sum() / (n * (n - 1)))
mu = n1 * (n + 1) / 2
zobs = (y @ Rk - mu) / np.sqrt(var)
zmax_null = np.array([np.abs((yp @ Rk - mu) / np.sqrt(var)).max() for yp in [np.random.default_rng(6000 + b).permutation(y) for b in range(1000)]])
o = np.argsort(-np.abs(zobs))[:15]
rowsB = [dict(kmer=str(K3[j]), z=float(zobs[j]), p_raw=float(2 * norm.sf(abs(zobs[j]))), fwer_p_maxz=(1 + int((zmax_null >= abs(zobs[j])).sum())) / 1001,
              median_freq_pos=float(np.median(F[y == 1, j])), median_freq_neg=float(np.median(F[y == 0, j]))) for j in o]
out["B_global"] = dict(max_abs_z=float(np.abs(zobs).max()), null_maxz_median=float(np.median(zmax_null)), null_maxz_q95=float(np.percentile(zmax_null, 95)),
                       n_raw_p_lt_0p05=int((2 * norm.sf(np.abs(zobs)) < 0.05).sum()), expected_if_null=float(0.05 * 8000), top15=rowsB)
print("B_global", {kk: v for kk, v in out["B_global"].items() if kk != "top15"}); print(rowsB[:5])

# ---- in-fold selection log (descriptive stability), 10 seeds x 5 folds
from sklearn.model_selection import StratifiedKFold
log = []
for seed in range(10):
    for fi, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(320), y)):
        sel, sg, info = L.fitA(X, y, tr)
        sb, sgb, med, ib = L.fitB(F, y, tr)
        if len(sel) or len(sb):
            log.append(dict(seed=seed, fold=fi, A=[(seqs[s], float(g)) for s, g in zip(sel, sg)], B=[(str(K3[s]), float(g)) for s, g in zip(sb, sgb)]))
        if seed == 0:
            out.setdefault("A_fold_info_seed0", []).append(info); out.setdefault("B_fold_info_seed0", []).append(ib)
out["infold_selection_log"] = log
print("in-fold selection log:", log)
json.dump(out, open(R + "r1_global_and_null.json", "w"), indent=1)
