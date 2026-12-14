"""Experiment 0.2B - Cycle 4.

H4 (pre-registered): the joint 4-mer frequency profile carries distributed label
information even though no single 4-mer is family-wise significant.

Kernel ridge regression on standardized 4-mer frequencies, LOO AUC, label-permutation null.
Unit: repertoire (n=100). Secondary: sum of squared standardized mean differences (SSD).
"""
import gzip, os, json, time
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import rankdata

SEED = 42
rng = np.random.default_rng(SEED)
IN = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2b"

meta = pd.read_csv(os.path.join(IN, "metadata.csv.gz")).sort_values("repertoire_id").reset_index(drop=True)
y = meta.label_positive.to_numpy().astype(int)
n = len(y); npos = int(y.sum())
seq_lists = []
for fn in meta.filename:
    with gzip.open(os.path.join(IN, fn), "rt") as fh:
        fh.readline()
        seq_lists.append([ln.rstrip("\n") for ln in fh if ln.strip() != ""])

# ---------------------------------------------------------------- count 4-mers once
counters = []
for seqs in seq_lists:
    c = Counter()
    for s in seqs:
        L = len(s)
        for p in range(L - 3):
            c[s[p:p + 4]] += 1
    counters.append(c)
print("4-mer counters built", flush=True)

def make_matrix(min_prev):
    allk = set()
    for c in counters:
        allk.update(c.keys())
    keep = sorted(km for km in allk if sum(1 for c in counters if km in c) >= min_prev)
    idx = {km: j for j, km in enumerate(keep)}
    M = np.zeros((n, len(keep)), dtype=np.float64)
    for i, c in enumerate(counters):
        tot = sum(c.values())
        for km, v in c.items():
            j = idx.get(km)
            if j is not None:
                M[i, j] = v / tot
    return M, keep

# ---------------------------------------------------------------- kernel helpers
def standardize(M):
    mu = M.mean(axis=0); sd = M.std(axis=0, ddof=0)
    good = sd > 0
    return (M[:, good] - mu[good]) / sd[good], good

def eig_kernel(Z, lam):
    m = Z.shape[1]
    K = (Z @ Z.T) / m
    s, U = np.linalg.eigh(K)
    s = np.clip(s, 0, None)
    return K, s, U

def loo_auc_from_eig(s, U, y, lam):
    yc = y - y.mean()
    f = s / (s + lam)
    fitted = U @ (f * (U.T @ yc))
    h = (U ** 2) @ f
    loo = yc - (yc - fitted) / (1.0 - h)
    r = rankdata(loo)
    n1 = y.sum(); n0 = n - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0), loo

def ssd_stat(Z, y):
    d = Z[y == 1].mean(axis=0) - Z[y == 0].mean(axis=0)
    return float(np.sum(d ** 2))

def perm_test(Z, y, lam, B):
    _, s, U = eig_kernel(Z, lam)
    obs_auc, loo = loo_auc_from_eig(s, U, y, lam)
    obs_ssd = ssd_stat(Z, y)
    null_auc = np.empty(B); null_ssd = np.empty(B)
    for b in range(B):
        yp = rng.permutation(y)
        a, _ = loo_auc_from_eig(s, U, yp, lam)
        null_auc[b] = a
        null_ssd[b] = ssd_stat(Z, yp)
    p_auc_one = (1 + np.sum(null_auc >= obs_auc)) / (1 + B)
    p_auc_two = (1 + np.sum(np.abs(null_auc - 0.5) >= abs(obs_auc - 0.5))) / (1 + B)
    p_ssd = (1 + np.sum(null_ssd >= obs_ssd)) / (1 + B)
    return dict(obs_auc=float(obs_auc), p_auc_one=float(p_auc_one),
                p_auc_two=float(p_auc_two), obs_ssd=float(obs_ssd),
                p_ssd=float(p_ssd),
                null_auc_q=[float(np.quantile(null_auc, .025)), float(np.quantile(null_auc, .975))],
                null_auc_mean=float(null_auc.mean()),
                null_ssd_q=[float(np.quantile(null_ssd, .975))]), loo

res = {}
# primary: filter >=10, lambda=10, B=2000
M, keep = make_matrix(10)
Z, good = standardize(M)
print("primary 4-mer matrix:", M.shape, "-> kept", Z.shape, flush=True)
t0 = time.time()
r10, loo10 = perm_test(Z, y, 10.0, 2000)
print("PRIMARY filter>=10 lam=10: LOO AUC=%.4f  perm p(one)=%.4f p(two)=%.4f | SSD=%.2f p=%.4f (%.1fs)"
      % (r10["obs_auc"], r10["p_auc_one"], r10["p_auc_two"], r10["obs_ssd"], r10["p_ssd"], time.time() - t0))
res["primary_filter10_lam10"] = r10
print("null AUC 2.5-97.5%%: %.3f..%.3f (mean %.3f); null SSD 97.5%%=%.2f"
      % (r10["null_auc_q"][0], r10["null_auc_q"][1], r10["null_auc_mean"], r10["null_ssd_q"][0]))

# sensitivity: lambda 1 and 100 (observed AUC + 500-perm p), filter >=50 (1000-perm)
for lam in (1.0, 100.0):
    _, s, U = eig_kernel(Z, lam)
    obs, loo = loo_auc_from_eig(s, U, y, lam)
    ge = 0; Bs = 500
    for b in range(Bs):
        a, _ = loo_auc_from_eig(s, U, rng.permutation(y), lam)
        if a >= obs: ge += 1
    res[f"sens_lam{int(lam)}"] = dict(obs_auc=float(obs), one_sided_p=(1 + ge) / (1 + Bs), B=Bs)
    print("sens lam=%g AUC=%.4f p=%.4f" % (lam, obs, (1 + ge) / (1 + Bs)))

M50, keep50 = make_matrix(50)
Z50, good50 = standardize(M50)
r50, _ = perm_test(Z50, y, 10.0, 1000)
res["sens_filter50_lam10"] = r50
print("SENS filter>=50 (%d features): AUC=%.4f p(one)=%.4f SSD=%.2f p=%.4f"
      % (Z50.shape[1], r50["obs_auc"], r50["p_auc_one"], r50["obs_ssd"], r50["p_ssd"]))

np.savez_compressed(os.path.join(OUT, "c4_loo_scores.npz"), loo=loo10, y=y)
with open(os.path.join(OUT, "c4_results.json"), "w") as fh:
    json.dump(res, fh, indent=2)
print("\n", json.dumps(res, indent=2))
