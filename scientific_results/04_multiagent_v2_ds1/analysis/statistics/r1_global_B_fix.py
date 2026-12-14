"""Fix: H-B global max|z| must exclude 3-mers with zero variance (all-tied) which gave NaN; replace B_global in json."""
import json, numpy as np
from scipy.stats import rankdata, norm
R = "/workspace/results/statistics/"
d = np.load("/workspace/work/statistics/r1_cache/feat.npz"); y = d["y"]; F = d["F3"]; K3 = d["K3"]
n, n1, n0 = 320, 160, 160
Rk = rankdata(F, axis=0)
var = np.zeros(8000)
for j in range(8000):
    _, t = np.unique(F[:, j], return_counts=True)
    var[j] = n1 * n0 / 12 * ((n + 1) - (t ** 3 - t).sum() / (n * (n - 1)))
ok = var > 0; mu = n1 * (n + 1) / 2
sd = np.sqrt(var[ok]); Rk = Rk[:, ok]; names = K3[ok]; Fo = F[:, ok]
zobs = (y @ Rk - mu) / sd
zmax = np.array([np.abs((np.random.default_rng(6000 + b).permutation(y) @ Rk - mu) / sd).max() for b in range(1000)])
o = np.argsort(-np.abs(zobs))[:15]
rows = [dict(kmer=str(names[j]), z=float(zobs[j]), p_raw=float(2 * norm.sf(abs(zobs[j]))), fwer_p_maxz=(1 + int((zmax >= abs(zobs[j])).sum())) / 1001,
             median_freq_pos=float(np.median(Fo[y == 1, j])), median_freq_neg=float(np.median(Fo[y == 0, j]))) for j in o]
B = dict(n_features_tested=int(ok.sum()), n_zero_variance_excluded=int((~ok).sum()), max_abs_z=float(np.abs(zobs).max()), null_maxz_median=float(np.median(zmax)),
         null_maxz_q95=float(np.percentile(zmax, 95)), n_raw_p_lt_0p05=int((2 * norm.sf(np.abs(zobs)) < 0.05).sum()), expected_if_null=float(0.05 * ok.sum()), top15=rows)
J = json.load(open(R + "r1_global_and_null.json")); J["B_global"] = B
json.dump(J, open(R + "r1_global_and_null.json", "w"), indent=1)
print({k: v for k, v in B.items() if k != "top15"}); print(rows[:6])
