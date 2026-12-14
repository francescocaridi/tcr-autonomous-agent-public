"""Cycle 3 (c): descriptive max-statistic (min-p) calibration after removing the top Hamming-1 cluster. Pre-registered in design_v2_rev3.md.
Families: F3 minus top (5177), F1 exact sequences k>=8 (24339), union. FWER p = (1+#{min p_null <= min p_obs})/(B+1)."""
import json
import numpy as np
from scipy import sparse
import r1_lib as L

R = "/workspace/results/statistics/"; C2 = "/workspace/work/statistics/r2_cache/"
f, X = L.load(); y = f["y"].astype(int); nu = f["nu"]
jtop = json.load(open("/workspace/work/statistics/r3_cache/jtop.json"))["jtop"]
M3 = sparse.load_npz(C2 + "clusters_all_k8.npz").tocsc(); meta = np.load(C2 + "clusters_all_meta.npz"); mem = json.load(open(C2 + "clusters_all_members.json"))
keep = np.array([j for j in range(M3.shape[1]) if j != jtop])
M3 = M3[:, keep]; comp_ids = meta["comp_id"][keep]; sizes = meta["size"][keep]
lab3 = ["F3 size=%d|%s" % (s, ",".join(mem[str(c)][:2])) for c, s in zip(comp_ids, sizes)]
cnt = np.load(L.C + "cnt_ge3.npy"); cols = np.where(cnt >= 8)[0]; seqs = open(L.C + "seq_ge3.txt").read().split("\n")
M1 = X[:, cols].tocsc(); lab1 = ["F1 " + seqs[c] for c in cols]
fams = {"F3_minus_top": (M3, lab3), "F1_exact": (M1, lab1), "union_F1_F3minusTop": (sparse.hstack([M1, M3]).tocsc(), lab1 + lab3)}
T, _ = L.ptable(320, 160)
rk = np.argsort(np.argsort(nu, kind="stable"), kind="stable"); ter = (rk * 3) // 320; strata = [np.where(ter == t)[0] for t in range(3)]
B = 2000; res = {}
for fam, (M, lab) in fams.items():
    k = np.asarray(M.sum(0)).ravel().astype(int); MT = M.T.tocsr()
    k1 = np.asarray(MT @ y.astype(np.float32)).ravel().astype(int); p = T[k, k1]; ps = np.sort(p)
    o = np.argsort(p)[:5]
    r = dict(n_hypotheses=int(len(k)), observed_min_p=float(ps[0]), second_min_p=float(ps[1]), n_p_lt_0p01=int((p < 0.01).sum()),
             top5=[dict(label=lab[j], k=int(k[j]), pos=int(k1[j]), p=float(p[j])) for j in o])
    for name, off in [("unrestricted", 90000), ("nunique_tertile_stratified", 100000)]:
        mins = np.zeros(B); Tn = np.zeros(B)
        for b in range(B):
            rng = np.random.default_rng(off + b)
            if off == 90000: yp = rng.permutation(y)
            else:
                yp = y.copy()
                for ix in strata: yp[ix] = rng.permutation(y[ix])
            pp = T[k, np.asarray(MT @ yp.astype(np.float32)).ravel().astype(int)]; mins[b] = pp.min(); Tn[b] = (pp < 0.01).sum()
        r[name] = dict(null_min_p_median=float(np.median(mins)), null_min_p_q05=float(np.percentile(mins, 5)), null_min_p_min=float(mins.min()),
                       fwer_p_min_p=(1 + int((mins <= ps[0] * (1 + 1e-9)).sum())) / (B + 1),
                       T_null_mean=float(Tn.mean()), T_null_sd=float(Tn.std()), p_perm_T_descriptive=(1 + int((Tn >= r["n_p_lt_0p01"]).sum())) / (B + 1))
    res[fam] = r; print(fam, json.dumps(r, indent=1), flush=True)
json.dump(res, open(R + "r3_c_remove_top_results.json", "w"), indent=1, allow_nan=False)
