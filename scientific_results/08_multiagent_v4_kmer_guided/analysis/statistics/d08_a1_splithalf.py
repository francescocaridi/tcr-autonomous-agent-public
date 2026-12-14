#!/usr/bin/env python
"""D08 Part A1 (frozen plan): split-half reproducibility of per-central-3-mer conditional disease t-profiles.
Features: 5118 central 3-mers (global median >= 5), log((c+0.5)/total), globally standardized (label-free; = D03 per-k-mer).
Conditioning sets: B0 (reference), B0+H, B0+Hrich; t for y in OLS x ~ y + Z with Z built inside each half.
S=20 half-splits stratified on the label-free strata key (seed 20261240) -> identical splits for real and null labels.
Statistic: mean over splits of Spearman(t_half1, t_half2) (Pearson also). Nulls: within-strata permutations (seed 20261241;
P=1000 for H/Hrich, first 200 for B0) and parametric bootstrap from logistic y~Z (C=1, P=200, seed 20261242).
Output: results/statistics/D08_A1_splithalf.json"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np
from scipy import stats

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
D = dc.load_data(need_k3=True, need_exp=False, need_S=False)
n = D["n"]; y = D["y"]; allr = np.arange(n)
C = D["Cc"]; keep = np.nonzero(np.median(C, 0) >= 5)[0]
L = np.log((C[:, keep] + 0.5) / C.sum(1, keepdims=True)); X = (L - L.mean(0)) / L.std(0)
S = 20; PS = 1000; PB = 200
rng = np.random.default_rng(20261240)
splits = []
for s in range(S):
    h1 = []
    for g in np.unique(D["strata"]):
        m = rng.permutation(np.nonzero(D["strata"] == g)[0])
        k = len(m) // 2 + (rng.random() < 0.5 if len(m) % 2 else 0)
        h1 += list(m[:k])
    h1 = np.sort(np.array(h1, int)); h2 = np.setdiff1d(allr, h1)
    splits.append((h1, h2))
Yperm = dc.strat_perms(y, D["strata"], PS, 20261241)


def basis(Z):
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    return U[:, s > 1e-10 * s.max()]


def tmat(h, kind, Y):
    Z = dc.make_Z(D, kind, h, np.arange(len(h)))
    Q = basis(Z); Xh = X[h]; Yh = Y[h]
    Rr = Xh - Q @ (Q.T @ Xh); ss = (Rr ** 2).sum(0)
    ry = Yh - Q @ (Q.T @ Yh); ryy = (ry ** 2).sum(0)
    df = len(h) - Q.shape[1] - 1
    b = (Rr.T @ ry) / ryy
    rss = ss[:, None] - b ** 2 * ryy
    return b / np.sqrt(rss / df / ryy)


def colcorr(A, B):
    A = A - A.mean(0); B = B - B.mean(0)
    return (A * B).sum(0) / np.sqrt((A ** 2).sum(0) * (B ** 2).sum(0))


out = {"start": start, "n_features": int(len(keep)), "S_splits": S, "split_sizes": [int(len(splits[0][0])), int(len(splits[0][1]))],
       "split_n_pos_range": [int(min(y[h1].sum() for h1, _ in splits)), int(max(y[h1].sum() for h1, _ in splits))]}
for kind, P in [("B0", 200), ("B0+H", PS), ("B0+Hrich", PS)]:
    t1 = time.time()
    Yb, info = dc.pboot(D, kind, y, PB, 20261242)
    Y = np.column_stack([y, Yperm[:, :P], Yb])
    sp = np.zeros((S, Y.shape[1])); pe = np.zeros((S, Y.shape[1]))
    for s, (h1, h2) in enumerate(splits):
        ta = tmat(h1, kind, Y); tb = tmat(h2, kind, Y)
        pe[s] = colcorr(ta, tb)
        sp[s] = colcorr(stats.rankdata(ta, axis=0), stats.rankdata(tb, axis=0))
    msp = sp.mean(0); mpe = pe.mean(0)
    nperm = msp[1:1 + P]; nboot = msp[1 + P:]
    r = {"obs_mean_spearman": float(msp[0]), "obs_split_min": float(sp[:, 0].min()), "obs_split_max": float(sp[:, 0].max()),
         "obs_mean_pearson": float(mpe[0]),
         "null_stratperm": {"P": P, "mean": float(nperm.mean()), "sd": float(nperm.std()), "q95": float(np.percentile(nperm, 95)),
                            "max": float(nperm.max()), "p_one_sided": float((1 + (nperm >= msp[0]).sum()) / (1 + P)),
                            "p_at_floor": bool((nperm >= msp[0]).sum() == 0)},
         "null_pboot": {"P": PB, "mean": float(nboot.mean()), "sd": float(nboot.std()), "q95": float(np.percentile(nboot, 95)),
                        "max": float(nboot.max()), "p_one_sided": float((1 + (nboot >= msp[0]).sum()) / (1 + PB)),
                        "p_at_floor": bool((nboot >= msp[0]).sum() == 0)},
         "null_stratperm_pearson_q95": float(np.percentile(mpe[1:1 + P], 95)),
         "pboot_model": info, "seconds": round(time.time() - t1, 1)}
    # full-data conditional t-profile summary
    tf = tmat(allr, kind, y[:, None])[:, 0]
    dfull = n - basis(dc.make_Z(D, kind, allr, allr)).shape[1] - 1
    pv = 2 * stats.t.sf(np.abs(tf), dfull)
    o = np.argsort(pv); qv = pv[o] * len(pv) / np.arange(1, len(pv) + 1); qv = np.minimum.accumulate(qv[::-1])[::-1]
    r["fulldata"] = {"max_abs_t": float(np.abs(tf).max()), "n_BH_q05": int((qv < 0.05).sum()), "median_abs_t": float(np.median(np.abs(tf)))}
    out[kind] = r
    out.setdefault("_t", {})[kind] = tf
    print(kind, json.dumps(dc.r4({k: v for k, v in r.items() if k != "pboot_model"})), flush=True)
T = out.pop("_t")
out["spearman_fulldata_t_between_sets"] = {"B0_vs_B0+H": float(stats.spearmanr(T["B0"], T["B0+H"]).statistic),
                                           "B0_vs_B0+Hrich": float(stats.spearmanr(T["B0"], T["B0+Hrich"]).statistic),
                                           "B0+H_vs_B0+Hrich": float(stats.spearmanr(T["B0+H"], T["B0+Hrich"]).statistic)}
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds"] = round(time.time() - T0, 1)
json.dump(out, open(os.path.join(dc.RES, "D08_A1_splithalf.json"), "w"), indent=1)
print(json.dumps(out["spearman_fulldata_t_between_sets"], indent=1), out["seconds"])
