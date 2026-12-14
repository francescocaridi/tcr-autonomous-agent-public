"""
Cycle 2 (v1): Label-dependent distribution of cross-repertoire shared sequences.

Pre-registered in results/experiment_0_2a/experiment_log.md before execution.

Primary statistic: T = sum_s (p_s - n_s)^2 over sequences with prevalence m_s >= 2,
permutation null over the 100 repertoire labels (9999 permutations, seed 42).

Secondary: PERMANOVA on Jaccard distance between repertoires derived from exact
shared-sequence counts.
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, "/workspace/work/experiment_0_2a")
import tcr_common_v1 as tc

OUT = tc.RESULTS
CACHE = os.path.join(tc.WORK, "cache")
t0 = time.time()

meta = tc.get_meta()
labels = meta["label"].values.astype(np.int64)
N = labels.size
assert N == 100 and labels.sum() == 50

A = sp.load_npz(os.path.join(CACHE, "seq_incidence.npz")).tocsr().astype(np.int32)
print("incidence matrix:", A.shape, "nnz:", A.nnz, flush=True)
m = np.asarray(A.sum(axis=1)).ravel()
print("prevalence: max", m.max(), "n>=2:", int((m >= 2).sum()), flush=True)

sel = m >= 2
As = A[sel]
ms = m[sel]
print("shared-sequence submatrix:", As.shape, "nnz:", As.nnz, flush=True)

onehot = np.zeros((N, 2), dtype=np.float64)
onehot[np.arange(N), labels] = 1.0


def tstat(pos_counts, mvec):
    p = pos_counts
    n = mvec - p
    return float(np.sum((p - n) ** 2))


pos_counts = np.asarray(As @ onehot[:, 1]).ravel()
T_obs = tstat(pos_counts, ms)
print("T_obs = %.1f" % T_obs, flush=True)

n_perm = 9999
rng = np.random.default_rng(42)
T_null = np.empty(n_perm)
for i in range(n_perm):
    perm = rng.permutation(labels)
    oh = np.zeros((N, 2), dtype=np.float64)
    oh[np.arange(N), perm] = 1.0
    pp = np.asarray(As @ oh[:, 1]).ravel()
    T_null[i] = tstat(pp, ms)
p_T = (1.0 + np.sum(T_null >= T_obs)) / (1.0 + n_perm)
z_T = (T_obs - T_null.mean()) / T_null.std(ddof=1)
print("T permutation: p=%.4f  null mean=%.1f sd=%.1f  z=%.2f  null max=%.1f"
      % (p_T, T_null.mean(), T_null.std(ddof=1), z_T, T_null.max()), flush=True)

# ---------------- secondary: Jaccard sharing distance + PERMANOVA ----------------
W = (A.T @ A).toarray().astype(np.int64)  # shared distinct-sequence counts
sizes = np.asarray(A.sum(axis=0)).ravel().astype(np.int64)
np.fill_diagonal(W, 0)
union = sizes[:, None] + sizes[None, :] - W
J = W / union
D = 1.0 - J
D2 = D ** 2
res = tc.permanova(D2, labels, n_perm=9999, seed=42)
print("Jaccard PERMANOVA: F=%.4f R2=%.4f p=%.4f" % (res["F"], res["R2"], res["p"]), flush=True)
iu = np.triu_indices(N, 1)

# ---------------- sensitivity: drop 20 most prevalent shared sequences -----------
order = np.argsort(-ms)
keep = np.ones(ms.size, dtype=bool)
keep[order[:20]] = False
Ask = As[keep]
pos_sk = np.asarray(Ask @ onehot[:, 1]).ravel()
T_skip = tstat(pos_sk, ms[keep])
rng2 = np.random.default_rng(42)
T_null_skip = np.empty(999)
for i in range(999):
    perm = rng2.permutation(labels)
    oh = np.zeros((N, 2)); oh[np.arange(N), perm] = 1.0
    pp = np.asarray(Ask @ oh[:, 1]).ravel()
    T_null_skip[i] = tstat(pp, ms[keep])
p_skip = (1.0 + np.sum(T_null_skip >= T_skip)) / (1.0 + T_null_skip.size)
print("sensitivity (drop 20 most prevalent): T=%.1f p=%.4f (999 perms)" % (T_skip, p_skip), flush=True)

# restricted-prevalence sensitivity (background vs rare)
for lo, hi in [(2, 5), (6, 20), (21, 100)]:
    sub = (ms >= lo) & (ms <= hi)
    pc = np.asarray(As[sub] @ onehot[:, 1]).ravel()
    T_sub = tstat(pc, ms[sub])
    nul = np.empty(999)
    rng3 = np.random.default_rng(42)
    for i in range(999):
        perm = rng3.permutation(labels)
        oh = np.zeros((N, 2)); oh[np.arange(N), perm] = 1.0
        pp = np.asarray(As[sub] @ oh[:, 1]).ravel()
        nul[i] = tstat(pp, ms[sub])
    p_sub = (1.0 + np.sum(nul >= T_sub)) / (1.0 + nul.size)
    print(f"  prevalence {lo}-{hi}: n_seq={int(sub.sum())} T={T_sub:.1f} p={p_sub:.4f}", flush=True)

# ---------------- candidate sequences (exploratory) ----------------
diff = pos_counts - (ms - pos_counts)

# sequence strings for the shared subset
seq_index = np.load(os.path.join(CACHE, "seq_index.npy"), allow_pickle=True)
shared_seqs = seq_index[sel]
cand = pd.DataFrame({
    "sequence": shared_seqs,
    "m_prevalence": ms,
    "p_pos": pos_counts.astype(int),
    "n_neg": (ms - pos_counts).astype(int),
    "diff": diff.astype(int),
    "abs_diff": np.abs(diff).astype(int),
}).sort_values(["abs_diff", "m_prevalence"], ascending=False)
cand.to_csv(os.path.join(OUT, "cycle02_candidate_shared_sequences.csv.gz"), index=False)

print("\ncounts of shared sequences by label asymmetry:")
print("  p>=5 & n==0:", int(((pos_counts >= 5) & (ms - pos_counts == 0)).sum()))
print("  n>=5 & p==0:", int(((ms - pos_counts >= 5) & (pos_counts == 0)).sum()))
print("  p>=10 & n<=1:", int(((pos_counts >= 10) & (ms - pos_counts <= 1)).sum()))
print("  n>=10 & p<=1:", int(((ms - pos_counts >= 10) & (pos_counts <= 1)).sum()))
print("\ntop 15 by |p-n|:")
print(cand.head(15).to_string(index=False))

# ---------------- checks ----------------
print("\nchecks:")
print("  repertoire distinct sizes: min %d max %d (all equal: %s)"
      % (sizes.min(), sizes.max(), bool((sizes == sizes[0]).all())))
print("  W symmetric:", bool((W == W.T).all()), " diag zero:", bool((np.diag(W) == 0).all()))
print("  D symmetric:", bool(np.allclose(D, D.T)), " diag zero:", bool(np.allclose(np.diag(D), 0)))

rows = [dict(test="T_prevalence_asymmetry", stat=T_obs, p=p_T, z=z_T,
             null_mean=float(T_null.mean()), null_sd=float(T_null.std(ddof=1))),
        dict(test="Jaccard_PERMANOVA", stat=res["F"], R2=res["R2"], p=res["p"],
             null_mean=res["null_mean"], null_sd=None)]
tab = pd.DataFrame(rows)
tab["p_holm"] = tc.holm(tab["p"].values)
tab.to_csv(os.path.join(OUT, "cycle02_tests.csv"), index=False)
print("\n", tab.to_string(index=False))

with open(os.path.join(OUT, "cycle02_results_summary.json"), "w") as f:
    json.dump(dict(T_obs=T_obs, p_T=p_T, z_T=z_T, T_null_mean=float(T_null.mean()),
                   T_null_sd=float(T_null.std(ddof=1)),
                   jaccard=res, p_holm=tab["p_holm"].tolist(),
                   sensitivity_drop20=dict(T=T_skip, p=p_skip),
                   n_shared=int(sel.sum()),
                   sizes=[int(sizes.min()), int(sizes.max())],
                   runtime_s=time.time() - t0), f, indent=2, default=float)
np.save(os.path.join(tc.WORK, "cycle02_W_sharing.npy"), W)
np.save(os.path.join(tc.WORK, "cycle02_T_null.npy"), T_null)
print("\nruntime %.1fs" % (time.time() - t0))
