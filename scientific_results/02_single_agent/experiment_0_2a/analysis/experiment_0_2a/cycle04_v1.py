"""
Cycle 4 (v1): Source of the predictive signal.

Part A (primary): can coarse repertoire-level sequence-derived properties (CDR3
length distribution, amino-acid composition, sharing/publicness) predict the label
out-of-sample as well as the shared-sequence presence model of C3?

Part B (exploratory): stability selection of individual shared-sequence
contributions in the C3 R1 model.

Pre-registered in results/experiment_0_2a/experiment_log.md before execution.
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata, spearmanr

sys.path.insert(0, "/workspace/work/experiment_0_2a")
import tcr_common_v1 as tc

OUT = tc.RESULTS
CACHE = os.path.join(tc.WORK, "cache")
t0 = time.time()

meta = tc.get_meta()
y = meta["label"].values.astype(np.int64)
N = y.size
LAM_GRID = [0.01, 0.1, 1.0, 10.0]
REPEAT_SEEDS = [0, 1, 2]


def auc_score(score, labels):
    r = rankdata(score)
    n1 = int(labels.sum()); n0 = labels.size - n1
    return float((r[labels == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def stratified_folds(labels, n_splits, seed):
    rng = np.random.default_rng(seed)
    f = []
    for cls in (0, 1):
        idx = np.where(labels == cls)[0].copy()
        rng.shuffle(idx)
        f.append(idx)
    folds = [[] for _ in range(n_splits)]
    for arr in f:
        for j, i in enumerate(arr):
            folds[j % n_splits].append(i)
    return [np.array(sorted(x)) for x in folds]


def kr_fit(K, tr, ytr, lam):
    mu = float(ytr.mean())
    return np.linalg.solve(K[np.ix_(tr, tr)] + lam * np.eye(tr.size), ytr - mu), mu


def cv_auc(K, labels, lam_grid=LAM_GRID, seeds=REPEAT_SEEDS):
    fold_aucs = []; chosen = []
    for sd in seeds:
        outer = stratified_folds(labels, 5, sd)
        for f in range(5):
            te = outer[f]
            tr = np.concatenate([outer[g] for g in range(5) if g != f])
            ytr = labels[tr]
            inner = stratified_folds(ytr, 3, seed=1000 + sd * 10 + f)
            best_lam, best_auc = None, -np.inf
            for lam in lam_grid:
                a = []
                for g in range(3):
                    ite = inner[g]
                    itr = np.concatenate([inner[h] for h in range(3) if h != g])
                    al, m = kr_fit(K, tr[itr], ytr[itr], lam)
                    a.append(auc_score(K[np.ix_(tr[ite], tr[itr])] @ al + m, ytr[ite]))
                ma = float(np.mean(a))
                if ma > best_auc + 1e-12:
                    best_auc, best_lam = ma, lam
            chosen.append(best_lam)
            al, m = kr_fit(K, tr, ytr, best_lam)
            fold_aucs.append(auc_score(K[np.ix_(te, tr)] @ al + m, labels[te]))
    return float(np.mean(fold_aucs)), fold_aucs, chosen


def perm_p(K, obs_auc, n_perm, seed=42):
    rng = np.random.default_rng(seed)
    null = np.empty(n_perm)
    for i in range(n_perm):
        null[i], _, _ = cv_auc(K, rng.permutation(y))
    return (1.0 + np.sum(null >= obs_auc)) / (1.0 + n_perm), null


# ---------------- coarse feature blocks ----------------
Lraw = np.asarray(tc.get_length_matrix().todense(), dtype=float)
Lraw = Lraw / Lraw.sum(axis=1, keepdims=True)
XL = tc.l2_rows(sp.csr_matrix(Lraw))
Araw = np.asarray(tc.get_aa_matrix().todense(), dtype=float)
Araw = Araw / Araw.sum(axis=1, keepdims=True)
XA = tc.l2_rows(sp.csr_matrix(Araw))

A = sp.load_npz(os.path.join(CACHE, "seq_incidence.npz")).tocsr().astype(np.int32)
m = np.asarray(A.sum(axis=1)).ravel()
sel = m >= 2
As = A[sel]
ms = m[sel]
distinct = np.asarray(A.sum(axis=0)).ravel().astype(float)
n_shared = np.asarray(As.sum(axis=0)).ravel().astype(float)
mean_logm = np.asarray(As.T @ np.log1p(ms)).ravel() / np.maximum(n_shared, 1)
n_m5 = np.asarray((A[m >= 5]).sum(axis=0)).ravel().astype(float)
n_m20 = np.asarray((A[m >= 20]).sum(axis=0)).ravel().astype(float)
S = np.column_stack([n_shared, n_shared / distinct, mean_logm, n_m5, n_m20])
S = (S - S.mean(axis=0)) / S.std(axis=0, ddof=1)
XS = tc.l2_rows(sp.csr_matrix(S))

KL = np.asarray((XL @ XL.T).todense())
KA = np.asarray((XA @ XA.T).todense())
KS = np.asarray((XS @ XS.T).todense())
KG = (KL + KA + KS) / 3.0

print("coarse feature blocks:", XL.shape, XA.shape, XS.shape, flush=True)
print("sharing features (per repertoire) ranges:", flush=True)
for j, nm in enumerate(["n_shared", "frac_shared", "mean_logm", "n_m5", "n_m20"]):
    print(f"  {nm}: {S[:,j].min():.2f} .. {S[:,j].max():.2f} (z)", flush=True)

partA = {}
for name, K, n_perm in [("L_length", KL, 499), ("A_aa", KA, 499),
                        ("S_sharing", KS, 499), ("G_combined", KG, 999)]:
    a, fa, ch = cv_auc(K, y)
    p, null = perm_p(K, a, n_perm)
    print(f"{name}: AUC={a:.4f} (fold SD {np.std(fa,ddof=1):.3f})  perm p={p:.4f} "
          f"null mean={null.mean():.4f} sd={null.std(ddof=1):.4f}", flush=True)
    partA[name] = dict(auc=a, fold_sd=float(np.std(fa, ddof=1)), p=float(p),
                       null_mean=float(null.mean()), null_sd=float(null.std(ddof=1)),
                       n_perm=n_perm)
    np.save(os.path.join(tc.WORK, f"cycle04_null_{name}.npy"), null)

# ---------------- Part B: stability selection on R1 ----------------
idf = np.log(100.0 / (1.0 + ms))
R1 = tc.l2_rows(sp.diags(idf) @ As).T.tocsr()   # 100 x 149170
K1 = np.asarray((R1 @ R1.T).todense())
lam = 0.01
alpha, mu = kr_fit(K1, np.arange(N), y, lam)
w_full = np.asarray(R1.T @ alpha).ravel()
print("\nfull-fit weights: sd=%.4f  |w|>0: %d" % (w_full.std(), int((w_full != 0).sum())), flush=True)

rng = np.random.default_rng(42)
n_sub = 200
topk = 200
freq = np.zeros(As.shape[0])
sign_sum = np.zeros(As.shape[0])
for b in range(n_sub):
    idx0 = rng.choice(np.where(y == 0)[0], 40, replace=False)
    idx1 = rng.choice(np.where(y == 1)[0], 40, replace=False)
    sub = np.sort(np.concatenate([idx0, idx1]))
    al, _ = kr_fit(K1, sub, y[sub], lam)
    wsub = np.asarray(R1[sub].T @ al).ravel()
    top = np.argsort(-np.abs(wsub))[:topk]
    freq[top] += 1
    sign_sum[top] += np.sign(wsub[top])
freq /= n_sub
sign_cons = sign_sum / np.maximum(freq * n_sub, 1)

cand_mask = freq >= 0.5
print("candidates with selection freq >= 0.5: %d of %d shared sequences" % (int(cand_mask.sum()), As.shape[0]), flush=True)
print("selection frequency quantiles:", np.percentile(freq, [50, 90, 99, 99.9]).round(3), flush=True)

seq_index = np.load(os.path.join(CACHE, "seq_index.npy"), allow_pickle=True)
shared_seqs = seq_index[sel]
p_counts = np.asarray(As @ (y == 1).astype(np.int32)).ravel()
cand = pd.DataFrame({
    "sequence": shared_seqs,
    "m_prevalence": ms,
    "p_pos": p_counts.astype(int),
    "n_neg": (ms - p_counts).astype(int),
    "diff": (2 * p_counts - ms).astype(int),
    "selection_freq": freq,
    "sign_consistency": sign_cons,
    "w_full": w_full,
}).sort_values(["selection_freq", "w_full"], ascending=False)
cand.to_csv(os.path.join(OUT, "cycle04_shared_sequence_stability.csv.gz"), index=False)

top_tab = cand.head(25)
print("\ntop 25 by selection frequency:", flush=True)
print(top_tab[["sequence", "m_prevalence", "p_pos", "n_neg", "diff",
               "selection_freq", "sign_consistency", "w_full"]].to_string(index=False), flush=True)

rho = spearmanr(w_full, cand["diff"].values)
print("\nSpearman(w_full, p-n) = %.3f (p=%.2g)" % (rho.statistic, rho.pvalue), flush=True)

# ---------------- coherence of the candidate set ----------------
def seq_4mer_matrix(seqs):
    rows, cols, data = [], [], []
    vocab = {}
    r = 0
    for s in seqs:
        for j in range(len(s) - 3):
            km = s[j:j + 4]
            c = vocab.setdefault(km, len(vocab))
            rows.append(r); cols.append(c); data.append(1)
        r += 1
    return sp.csr_matrix((data, (rows, cols)), shape=(len(seqs), len(vocab)))


def mean_jaccard(seqs):
    if len(seqs) < 2:
        return np.nan
    X = seq_4mer_matrix(list(seqs))
    S = np.asarray((X @ X.T).todense()).astype(float)
    a = np.asarray(X.sum(axis=1)).ravel()
    U = a[:, None] + a[None, :] - S
    J = S / np.where(U == 0, 1, U)
    iu = np.triu_indices(len(seqs), 1)
    return float(J[iu].mean())


cand_seqs = cand.loc[cand_mask, "sequence"].values
obs_j = mean_jaccard(cand_seqs) if len(cand_seqs) >= 2 else np.nan
rng2 = np.random.default_rng(42)
pool_by_m = {}
for s, mm in zip(shared_seqs, ms):
    pool_by_m.setdefault(int(mm), []).append(s)
null_j = []
if len(cand_seqs) >= 2:
    cand_m = ms[cand_mask]
    for b in range(200):
        rs = [pool_by_m[int(mm)][rng2.integers(len(pool_by_m[int(mm)]))] for mm in cand_m]
        null_j.append(mean_jaccard(rs))
    null_j = np.array(null_j)
    p_j = (1.0 + np.sum(null_j >= obs_j)) / (1.0 + null_j.size)
else:
    p_j = np.nan
print("\ncandidate-set 4-mer Jaccard: obs=%.4f  prevalence-matched null mean=%.4f  p=%.4f (n_cand=%d)"
      % (obs_j, np.nanmean(null_j) if len(null_j) else np.nan, p_j, len(cand_seqs)), flush=True)
print("mean CDR3 length: candidates %.2f vs all shared %.2f"
      % (np.mean([len(s) for s in cand_seqs]), np.mean([len(s) for s in shared_seqs])), flush=True)

# ---------------- checks ----------------
print("\nchecks:", flush=True)
print("  K_G symmetric:", bool(np.allclose(KG, KG.T)), " diag:", np.diag(KG).round(4)[:3], flush=True)
print("  R1 row norms: min %.4f max %.4f (should be 1)" %
      (float(np.sqrt(R1.multiply(R1).sum(axis=1)).max()), float(np.sqrt(R1.multiply(R1).sum(axis=1)).min())), flush=True)
print("  R1 kernel diag:", np.diag(K1).min().round(4), np.diag(K1).max().round(4), flush=True)
print("  candidate sign consistency range:", np.round(sign_cons[cand_mask].min() if cand_mask.any() else np.nan, 3),
      np.round(sign_cons[cand_mask].max() if cand_mask.any() else np.nan, 3), flush=True)
print("  n candidates with |sign_cons|=1:", int((np.abs(sign_cons[cand_mask]) > 0.999).sum()), flush=True)

with open(os.path.join(OUT, "cycle04_results_summary.json"), "w") as f:
    json.dump(dict(partA=partA, partB=dict(
        n_candidates=int(cand_mask.sum()),
        freq_quantiles=np.percentile(freq, [50, 90, 99, 99.9]).tolist(),
        top25=top_tab.to_dict(orient="records"),
        spearman_w_vs_diff=dict(rho=float(rho.statistic), p=float(rho.pvalue)),
        coherence=dict(obs_jaccard=float(obs_j) if not np.isnan(obs_j) else None,
                       null_mean=float(np.nanmean(null_j)) if len(null_j) else None,
                       p=float(p_j) if not np.isnan(p_j) else None),
    ), runtime_s=time.time() - t0), f, indent=2, default=float)

tabA = pd.DataFrame([dict(features=k, **{kk: vv for kk, vv in v.items() if kk != "n_perm"})
                     for k, v in partA.items()])
tabA.to_csv(os.path.join(OUT, "cycle04_coarse_properties.csv"), index=False)
print("\n", tabA.to_string(index=False))
print("\nruntime %.1fs" % (time.time() - t0))
