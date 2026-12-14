"""F1 (exact sequences, k>=8) and F3 (Hamming-1 clusters, >=2 members, k>=8) omnibus count statistic with label-permutation calibration.
Primary T = #{p<0.01}; descriptive S = sum(-log p), HC. B=2000 unrestricted (seeds base+b) and n_unique-tertile-stratified (seed base+10000+b).
usage: r2_omni.py F1|F3"""
import sys, json, math
import numpy as np
from scipy import sparse
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score
import r1_lib as L

R = "/workspace/results/statistics/"; C2 = "/workspace/work/statistics/r2_cache/"
fam = sys.argv[1]; B = 2000
f, X = L.load(); y = f["y"]; nu = f["nu"]
if fam == "F1":
    cnt = np.load(L.C + "cnt_ge3.npy"); cols = np.where(cnt >= 8)[0]
    M = X[:, cols].tocsc(); seqs = open(L.C + "seq_ge3.txt").read().split("\n"); labels = [seqs[c] for c in cols]
    base = 20000
else:
    M = sparse.load_npz(C2 + "clusters_all_k8.npz").tocsc()
    meta = np.load(C2 + "clusters_all_meta.npz"); mem = json.load(open(C2 + "clusters_all_members.json"))
    labels = [("size=%d|" % s) + ",".join(mem[str(c)][:3]) for c, s in zip(meta["comp_id"], meta["size"])]
    base = 50000
n, n1 = 320, 160
T, minp = L.ptable(n, n1)
k = np.asarray(M.sum(0)).ravel().astype(int); m = len(k)
MT = M.T.tocsr()
# tertiles of n_unique (rank-based, 3 equal groups)
rk = np.argsort(np.argsort(nu, kind="stable"), kind="stable"); ter = (rk * 3) // 320
strata = [np.where(ter == t)[0] for t in range(3)]


def stats(yp):
    k1 = np.asarray(MT @ yp.astype(np.float32)).ravel().astype(int)
    p = T[k, k1]
    ps = np.sort(p); i = np.arange(1, m + 1)
    ok = (i <= 0.5 * m) & (ps > 0) & (ps < 1)
    hc = float((np.sqrt(m) * (i[ok] / m - ps[ok]) / np.sqrt(ps[ok] * (1 - ps[ok]))).max()) if ok.any() else 0.0
    return int((p < 0.01).sum()), float(-np.log(np.maximum(p, 1e-300)).sum()), hc, float(p.min()), p, k1


To, So, Ho, minpo, pobs, k1obs = stats(y)
res = dict(family=fam, n_hypotheses=int(m), k_min=int(k.min()), k_median=float(np.median(k)), k_max=int(k.max()), B=B, alpha_family=0.05 / 3,
           observed=dict(T_count_p_lt_0p01=To, S_sum_neglogp=So, HC=Ho, min_p=minpo,
                         n_pos_enriched_p_lt_0p01=int(((pobs < 0.01) & (k1obs / k > n1 / n)).sum()), n_neg_enriched_p_lt_0p01=int(((pobs < 0.01) & (k1obs / k < n1 / n)).sum()),
                         n_p_lt_0p05=int((pobs < 0.05).sum())))
for name, mk, seedoff in [("unrestricted", lambda rng: rng.permutation(y), 0), ("nunique_tertile_stratified", None, 10000)]:
    Ts = np.zeros(B); Ss = np.zeros(B); Hs = np.zeros(B); mins = np.zeros(B)
    for b in range(B):
        rng = np.random.default_rng(base + seedoff + b)
        if mk is not None: yp = mk(rng)
        else:
            yp = y.copy()
            for ix in strata: yp[ix] = rng.permutation(y[ix])
        Ts[b], Ss[b], Hs[b], mins[b], _, _ = stats(yp)
    pv = lambda obs, a: (1 + int((a >= obs - 1e-9).sum())) / (B + 1)
    res[name] = dict(T_null_mean=float(Ts.mean()), T_null_sd=float(Ts.std()), T_null_q025=float(np.percentile(Ts, 2.5)), T_null_median=float(np.median(Ts)),
                     T_null_q975=float(np.percentile(Ts, 97.5)), T_null_min=float(Ts.min()), T_null_max=float(Ts.max()),
                     n_null_ge_obs=int((Ts >= To).sum()), p_perm_T_PRIMARY=pv(To, Ts),
                     S_null_mean=float(Ss.mean()), S_null_sd=float(Ss.std()), p_perm_S_descriptive=pv(So, Ss),
                     HC_null_mean=float(Hs.mean()), HC_null_sd=float(Hs.std()), p_perm_HC_descriptive=pv(Ho, Hs))
    if name == "unrestricted": minnull = mins
    np.savetxt(R + "r2_%s_null_T_%s.txt" % (fam, name), Ts, fmt="%d")
    print(fam, name, res[name], flush=True)
# confounding covariate
res["label_vs_nunique"] = dict(auc_pos_gt_neg=float(roc_auc_score(y, nu)), mwu_p=float(mannwhitneyu(nu[y == 1], nu[y == 0]).pvalue),
                               mean_nunique_pos=float(nu[y == 1].mean()), mean_nunique_neg=float(nu[y == 0].mean()))
# carriers per repertoire vs n_unique (depth dependence of carriage)
carr = np.asarray(M.sum(1)).ravel()
res["carried_hypotheses_per_repertoire_vs_nunique_spearman"] = [float(v) for v in spearmanr(carr, nu)]
res["decision"] = dict(unrestricted_p=res["unrestricted"]["p_perm_T_PRIMARY"], stratified_p=res["nunique_tertile_stratified"]["p_perm_T_PRIMARY"],
                       supported=bool(res["unrestricted"]["p_perm_T_PRIMARY"] <= 0.05 / 3 and res["nunique_tertile_stratified"]["p_perm_T_PRIMARY"] <= 0.05 / 3))
o = np.argsort(pobs)[:15]
res["top15_by_p_descriptive"] = [dict(label=labels[j], k=int(k[j]), pos=int(k1obs[j]), neg=int(k[j] - k1obs[j]), p=float(pobs[j]),
                                      fwer_maxstat_p=(1 + int((minnull <= pobs[j] + 1e-15).sum())) / (B + 1)) for j in o]
json.dump(res, open(R + "r2_%s_results.json" % fam, "w"), indent=1, allow_nan=False)
print({kk: v for kk, v in res.items() if kk != "top15_by_p_descriptive"})
print(res["top15_by_p_descriptive"][:5])
