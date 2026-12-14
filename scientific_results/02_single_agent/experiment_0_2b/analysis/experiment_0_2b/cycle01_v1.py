"""Experiment 0.2B - Cycle 1.

Hypothesis H1 (pre-registered in results/experiment_0_2b/experiment_log.md):
global CDR3 amino-acid composition and length distribution differ between
positive- and negative-labelled repertoires.

Statistical unit: repertoire (n=100). Rows only estimate repertoire features.
"""
import gzip, os, json
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

SEED = 42
rng = np.random.default_rng(SEED)
IN = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2b"
AAS = "ACDEFGHIKLMNPQRSTVWY"

meta = pd.read_csv(os.path.join(IN, "metadata.csv.gz"))
meta = meta.sort_values("repertoire_id").reset_index(drop=True)
y = meta.label_positive.to_numpy().astype(int)

# ---------------------------------------------------------------- features
rows = []
for fn in meta.filename:
    with gzip.open(os.path.join(IN, fn), "rt") as fh:
        fh.readline()
        seqs = [ln.rstrip("\n") for ln in fh if ln.strip() != ""]
    joined = "".join(seqs)
    cnt = Counter(joined)
    n_chars = len(joined)
    lens = np.fromiter((len(s) for s in seqs), dtype=np.int16, count=len(seqs))
    rec = {f"aa_{a}": cnt.get(a, 0) / n_chars for a in AAS}
    rec["len_mean"] = float(lens.mean())
    rec["len_sd"] = float(lens.std())
    rec["frac_len_le12"] = float((lens <= 12).mean())
    rec["frac_len_ge18"] = float((lens >= 18).mean())
    rows.append(rec)

F = pd.DataFrame(rows)
feat_names = list(F.columns)
X = F.to_numpy(dtype=float)
# unsupervised standardization across repertoires
X = (X - X.mean(axis=0)) / X.std(axis=0, ddof=0)
n, p = X.shape
print("feature matrix:", X.shape, "labels:", np.bincount(y))

F.assign(repertoire_id=meta.repertoire_id, label_positive=meta.label_positive).to_csv(
    os.path.join(OUT, "c1_repertoire_features.csv.gz"), index=False, compression="gzip")


# ---------------------------------------------------------------- ridge LOO
def loo_auc_ridge(X, y, lam):
    """LOO predictions from ridge regression on centered data; AUC vs y."""
    Xc = X - X.mean(axis=0)
    yc = y - y.mean()
    A = np.linalg.inv(Xc.T @ Xc + lam * np.eye(X.shape[1]))
    beta = A @ (Xc.T @ yc)
    h = np.einsum("ij,jk,ik->i", Xc, A, Xc)  # leverage
    fitted = Xc @ beta
    resid = yc - fitted
    loo_pred = yc - resid / (1.0 - h)  # LOO residual identity
    # AUC of loo_pred as score for y==1
    order = np.argsort(loo_pred, kind="mergesort")
    ranks = np.empty(n, dtype=float)
    ranks[order] = np.arange(1, n + 1)
    # average ranks for ties
    from scipy.stats import rankdata
    ranks = rankdata(loo_pred)
    n1 = y.sum(); n0 = n - n1
    auc = (ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    return auc


def perm_test_auc(X, y, lam, nperm=2000):
    obs = loo_auc_ridge(X, y, lam)
    ge = 0
    aucs = np.empty(nperm)
    for b in range(nperm):
        yp = rng.permutation(y)
        a = loo_auc_ridge(X, yp, lam)
        aucs[b] = a
        if a >= obs:
            ge += 1
    pval = (1 + ge) / (1 + nperm)
    return obs, pval, aucs


# primary test (lam=10) + sensitivity descriptives
obs10, p10, null10 = perm_test_auc(X, y, 10.0, nperm=2000)
sens = {str(l): loo_auc_ridge(X, y, l) for l in (1.0, 10.0, 100.0)}
print("ridge LOO AUC lam=10: %.4f  perm p=%.4f" % (obs10, p10))
print("AUC sensitivity lam=1,10,100:", sens)

# secondary: squared standardized mean difference
def ssd_stat(X, y):
    d = X[y == 1].mean(axis=0) - X[y == 0].mean(axis=0)
    return float(np.sum(d ** 2))

ssd_obs = ssd_stat(X, y)
ssd_null = np.empty(2000)
for b in range(2000):
    ssd_null[b] = ssd_stat(X, rng.permutation(y))
p_ssd = (1 + np.sum(ssd_null >= ssd_obs)) / (1 + 2000)
print("SSD stat: %.3f  perm p=%.4f" % (ssd_obs, p_ssd))

# feature-level Mann-Whitney + BH + Cohen's d
res = []
for j, name in enumerate(feat_names):
    x1 = X[y == 1, j]; x0 = X[y == 0, j]
    u, pv = mannwhitneyu(x1, x0, alternative="two-sided")
    d = (x1.mean() - x0.mean())  # standardized features => d
    res.append(dict(feature=name, mean_pos=x1.mean(), mean_neg=x0.mean(),
                    cohen_d=d, mw_p=pv))
R = pd.DataFrame(res)
# BH
order = np.argsort(R.mw_p.to_numpy())
pv = R.mw_p.to_numpy()[order]
q = np.minimum.accumulate((pv * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
q = np.minimum(q, 1.0)
R.loc[order, "bh_q"] = q
R = R.sort_values("mw_p")
R.to_csv(os.path.join(OUT, "c1_univariate.csv"), index=False)
print("\nTop univariate features (by raw p):")
print(R.head(10).to_string(index=False, float_format=lambda v: "%.4f" % v))
print("\nAny BH q<0.05:", bool((R.bh_q < 0.05).any()))

out = dict(cycle="C1", seed=SEED, n_repertoires=int(n), n_pos=int(y.sum()),
           ridge_loo_auc_lam10=float(obs10), ridge_perm_p_lam10=float(p10),
           ridge_auc_sensitivity=sens, ssd=ssd_obs, ssd_perm_p=float(p_ssd),
           perm_n=2000,
           n_features_bh_q_lt_05=int((R.bh_q < 0.05).sum()))
with open(os.path.join(OUT, "c1_results.json"), "w") as fh:
    json.dump(out, fh, indent=2)
# save null for audit (compressed)
np.savez_compressed(os.path.join(OUT, "c1_perm_null.npz"),
                    auc_null=null10, ssd_null=ssd_null)
print("\n", json.dumps(out, indent=2))
