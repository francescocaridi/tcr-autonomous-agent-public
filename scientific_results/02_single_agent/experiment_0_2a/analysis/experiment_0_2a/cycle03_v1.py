"""
Cycle 3 (v1): Out-of-sample predictability of the repertoire label from sequence
content, with nested cross-validation and a full-pipeline permutation null.

Pre-registered in results/experiment_0_2a/experiment_log.md before execution.

Representations:
  R1 (primary)   IDF-weighted binary presence of shared sequences (m>=2)
  R2 (secondary) 3-mer relative-frequency profile
  R3 (robustness) IDF-weighted presence of high-prevalence sequences (m>=20)

Model: kernel ridge regression with linear (cosine) kernel; lambda by inner 3-fold CV.
Outer: stratified 5-fold x 3 repeats. Null: 999 label permutations.
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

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
    n1 = int(labels.sum())
    n0 = labels.size - n1
    return float((r[labels == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def stratified_folds(labels, n_splits, seed):
    rng = np.random.default_rng(seed)
    idx0 = np.where(labels == 0)[0].copy()
    idx1 = np.where(labels == 1)[0].copy()
    rng.shuffle(idx0)
    rng.shuffle(idx1)
    folds = [[] for _ in range(n_splits)]
    for arr in (idx0, idx1):
        for j, i in enumerate(arr):
            folds[j % n_splits].append(i)
    return [np.array(sorted(f)) for f in folds]


def kr_fit(K, tr, ytr, lam):
    Ktr = K[np.ix_(tr, tr)]
    mu = float(ytr.mean())
    alpha = np.linalg.solve(Ktr + lam * np.eye(tr.size), ytr - mu)
    return alpha, mu


def kr_score(K, tr, te, alpha, mu):
    return K[np.ix_(te, tr)] @ alpha + mu


def cv_auc(K, labels, lam_grid=LAM_GRID, seeds=REPEAT_SEEDS, fixed_lam=None):
    """Nested CV mean AUC over repeats and folds; returns (mean_auc, fold_aucs, chosen_lams)."""
    fold_aucs = []
    chosen = []
    for sd in seeds:
        outer = stratified_folds(labels, 5, sd)
        for f in range(5):
            te = outer[f]
            tr = np.concatenate([outer[g] for g in range(5) if g != f])
            ytr = labels[tr]
            if fixed_lam is None:
                inner = stratified_folds(ytr, 3, seed=1000 + sd * 10 + f)
                best_lam, best_auc = None, -np.inf
                for lam in lam_grid:
                    a = []
                    for g in range(3):
                        ite = inner[g]
                        itr = np.concatenate([inner[h] for h in range(3) if h != g])
                        al, m = kr_fit(K, tr[itr], ytr[itr], lam)
                        a.append(auc_score(kr_score(K, tr[itr], tr[ite], al, m), ytr[ite]))
                    ma = float(np.mean(a))
                    if ma > best_auc + 1e-12:
                        best_auc, best_lam = ma, lam
                lam = best_lam
                chosen.append(lam)
            else:
                lam = fixed_lam
            al, m = kr_fit(K, tr, ytr, lam)
            s = kr_score(K, tr, te, al, m)
            fold_aucs.append(auc_score(s, labels[te]))
    return float(np.mean(fold_aucs)), fold_aucs, chosen


# ---------------- representations ----------------
A = sp.load_npz(os.path.join(CACHE, "seq_incidence.npz")).tocsr().astype(np.int32)
m = np.asarray(A.sum(axis=1)).ravel()
sel = m >= 2
As = A[sel]
ms = m[sel]
idf = np.log(100.0 / (1.0 + ms))
R1 = tc.l2_rows(sp.diags(idf) @ As)          # 149170 x 100 -> transpose below
R1 = R1.T.tocsr()                             # 100 x 149170

X3 = tc.get_kmer_matrix(3)
cnt = np.asarray(X3.sum(axis=1)).ravel()
R2 = tc.l2_rows(sp.diags(1.0 / cnt) @ X3)     # 100 x 8000

sel3 = m >= 20
idf3 = np.log(100.0 / (1.0 + m[sel3]))
R3 = tc.l2_rows(sp.diags(idf3) @ A[sel3])
R3 = R3.T.tocsr()

print("R1", R1.shape, "R2", R2.shape, "R3", R3.shape, flush=True)

results = {}
for name, X in [("R1_shared_idf", R1), ("R2_kmer3", R2), ("R3_highprev_idf", R3)]:
    K = np.asarray((X @ X.T).todense()) if sp.issparse(X) else X @ X.T
    t1 = time.time()
    mean_auc, fold_aucs, chosen = cv_auc(K, y)
    print(f"{name}: nested-CV AUC={mean_auc:.4f} (fold SD {np.std(fold_aucs, ddof=1):.3f}) "
          f"time {time.time()-t1:.1f}s", flush=True)
    print(f"   lambda chosen counts: {pd.Series(chosen).value_counts().to_dict()}", flush=True)
    results[name] = dict(auc=mean_auc, fold_aucs=[float(v) for v in fold_aucs],
                         fold_sd=float(np.std(fold_aucs, ddof=1)),
                         lam_counts={str(k): int(v) for k, v in pd.Series(chosen).value_counts().items()})
    np.save(os.path.join(tc.WORK, f"cycle03_kernel_{name}.npy"), K)

# ---------------- permutation null (R1, R2 only) ----------------
N_PERM = 999
rng = np.random.default_rng(42)
perm_labels = [rng.permutation(y) for _ in range(N_PERM)]

for name in ["R1_shared_idf", "R2_kmer3"]:
    K = np.load(os.path.join(tc.WORK, f"cycle03_kernel_{name}.npy"))
    t1 = time.time()
    null = np.empty(N_PERM)
    for i, yp in enumerate(perm_labels):
        null[i], _, _ = cv_auc(K, yp)
    p = (1.0 + np.sum(null >= results[name]["auc"])) / (1.0 + N_PERM)
    results[name]["null_mean"] = float(null.mean())
    results[name]["null_sd"] = float(null.std(ddof=1))
    results[name]["null_p95"] = float(np.percentile(null, 95))
    results[name]["null_max"] = float(null.max())
    results[name]["p_perm"] = float(p)
    print(f"{name}: permutation p={p:.4f} null mean={null.mean():.4f} sd={null.std(ddof=1):.4f} "
          f"p95={np.percentile(null,95):.4f} max={null.max():.4f} ({time.time()-t1:.0f}s)", flush=True)
    np.save(os.path.join(tc.WORK, f"cycle03_null_{name}.npy"), null)

# ---------------- robustness: fixed lambda ----------------
K1 = np.load(os.path.join(tc.WORK, "cycle03_kernel_R1_shared_idf.npy"))
for lam in (1.0, 10.0):
    a, fa, _ = cv_auc(K1, y, fixed_lam=lam)
    print(f"R1 fixed lambda={lam}: AUC={a:.4f}", flush=True)
    results[f"R1_fixed_lambda_{lam}"] = dict(auc=a, fold_sd=float(np.std(fa, ddof=1)))

# ---------------- Mantel-type check (correction of C2 secondary) ----------------
W = np.load(os.path.join(tc.WORK, "cycle02_W_sharing.npy"))
sizes = np.asarray(A.sum(axis=0)).ravel().astype(np.int64)
J = W / (sizes[:, None] + sizes[None, :] - W)
iu = np.triu_indices(N, 1)
jv = J[iu]
same = y[iu[0]] == y[iu[1]]


def mantel_stat(lab):
    s = lab[iu[0]] == lab[iu[1]]
    return float(jv[s].mean() - jv[~s].mean())


obs = mantel_stat(y)
rng2 = np.random.default_rng(42)
null = np.array([mantel_stat(rng2.permutation(y)) for _ in range(9999)])
p_m = (1.0 + np.sum(null >= obs)) / (1.0 + null.size)
print(f"Mantel-type within-minus-between mean Jaccard: obs={obs:+.6f} p={p_m:.4f} "
      f"null mean={null.mean():+.6f} sd={null.std(ddof=1):.6f}", flush=True)
results["mantel_jaccard"] = dict(stat=obs, p=float(p_m), null_mean=float(null.mean()),
                                 null_sd=float(null.std(ddof=1)))

# ---------------- multiplicity ----------------
pvals = [results["R1_shared_idf"]["p_perm"], results["R2_kmer3"]["p_perm"]]
results["holm_p"] = tc.holm(pvals).tolist()

with open(os.path.join(OUT, "cycle03_results_summary.json"), "w") as f:
    json.dump(results, f, indent=2, default=float)

tab = pd.DataFrame([
    dict(representation="R1_shared_idf", auc=results["R1_shared_idf"]["auc"],
         auc_fold_sd=results["R1_shared_idf"]["fold_sd"],
         p_perm=results["R1_shared_idf"]["p_perm"],
         null_mean=results["R1_shared_idf"]["null_mean"],
         null_sd=results["R1_shared_idf"]["null_sd"]),
    dict(representation="R2_kmer3", auc=results["R2_kmer3"]["auc"],
         auc_fold_sd=results["R2_kmer3"]["fold_sd"],
         p_perm=results["R2_kmer3"]["p_perm"],
         null_mean=results["R2_kmer3"]["null_mean"],
         null_sd=results["R2_kmer3"]["null_sd"]),
])
tab["p_holm"] = results["holm_p"]
tab.to_csv(os.path.join(OUT, "cycle03_predictability.csv"), index=False)
print("\n", tab.to_string(index=False))
print("\nruntime %.1fs" % (time.time() - t0))
