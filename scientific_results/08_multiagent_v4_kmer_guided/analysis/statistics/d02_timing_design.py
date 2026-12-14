#!/usr/bin/env python
"""
D02 design-feasibility timing + label-free structure check.
NO REAL LABELS ARE LOADED (metadata label/study-group columns are never read here).
 - Timing uses SYNTHETIC random labels (seed 20261210) with the real class sizes 298/610.
 - Label-free PCA of 3-mer composition vs technical covariates (depth, singleton fraction, CDR3 mean length).
"""
import os, json, time, datetime
import numpy as np
from scipy import stats, sparse
from sklearn.linear_model import LogisticRegression
from sklearn.decomposition import PCA

SEED = 20261210
REPR = "/workspace/work/statistics/d02_repr"
RES = "/workspace/results/statistics"
rng = np.random.default_rng(SEED)
T0 = time.time(); out = {"start": datetime.datetime.now().isoformat(timespec="seconds"), "seed": SEED,
                         "note": "synthetic random labels only; no real labels used"}
k3 = np.load(os.path.join(REPR, "k3_pos11_unique.npy"))  # (N,11,8000)
N = k3.shape[0]
full = k3.sum(1).astype(np.float64)
cent = k3[:, [4, 9, 10], :].sum(1).astype(np.float64)


def logfreq(C):
    tot = C.sum(1, keepdims=True)
    F = (C + 0.5) / (tot + 0.5 * C.shape[1])
    Z = np.log(F)
    return (Z - Z.mean(0)) / Z.std(0)


Zf, Zc = logfreq(full), logfreq(cent)
# qc covariates (label-free)
with open(os.path.join(REPR, "qc_per_repertoire.tsv")) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    rows = [l.rstrip("\n").split("\t") for l in fh]
col = {h: np.array([float(r[i]) for r in rows]) for i, h in enumerate(hdr) if h not in ("repertoire_id", "filename")}
for nm, Z in [("full", Zf), ("central_trim4", Zc)]:
    pca = PCA(n_components=10, random_state=SEED).fit(Z)
    S = pca.transform(Z)
    out[f"pca_{nm}_explained_var_ratio"] = np.round(pca.explained_variance_ratio_, 4).tolist()
    out[f"pca_{nm}_spearman_PC1-5_vs_tech"] = {
        cov: [round(float(stats.spearmanr(S[:, k], col[cov]).statistic), 3) for k in range(5)]
        for cov in ["n_rows", "frac_templates_eq1", "canon_len_mean", "v_frac_family_only", "v_frac_ambiguous"]}

# synthetic labels with real class sizes
ysyn = np.zeros(N, dtype=int); ysyn[rng.choice(N, 298, replace=False)] = 1
# timing: L2 logistic on 8000 3-mer features
for C in [0.01, 0.1, 1.0]:
    t = time.time(); m = LogisticRegression(C=C, max_iter=2000).fit(Zc[:730], ysyn[:730]); dt = time.time() - t
    out[f"time_logit_k3_8000feat_C{C}_s"] = round(dt, 2); out[f"iter_logit_k3_C{C}"] = int(m.n_iter_[0])
# timing: vectorized rank-AUC for 8000 features x 1000 permutations
t = time.time()
R = np.apply_along_axis(stats.rankdata, 0, Zc)  # (N,8000) ranks
perm = np.stack([rng.permutation(ysyn) for _ in range(1000)], 1).astype(np.float64)  # (N,1000)
U = R.T @ perm - 298 * 299 / 2
A = U / (298 * 610)
out["time_rankAUC_8000feat_x1000perm_s"] = round(time.time() - t, 2)
out["synthetic_null_maxabs_AUCdev_quantiles_[50,95]"] = np.percentile(np.abs(A - 0.5).max(0), [50, 95]).round(4).tolist()
# timing: 4-mer central sparse logistic
k4 = np.load(os.path.join(REPR, "k4_pos2_unique.npy"), mmap_mode="r")
t = time.time()
X4 = sparse.csr_matrix(np.asarray(k4[:, 1, :], dtype=np.float32))
tot = np.asarray(X4.sum(1)).ravel()
X4 = sparse.diags(1e4 / tot) @ X4
X4.data = np.log1p(X4.data)
out["time_load_k4_central_sparse_s"] = round(time.time() - t, 2)
out["k4_central_nnz"] = int(X4.nnz)
t = time.time(); LogisticRegression(C=0.1, max_iter=2000, solver="liblinear").fit(X4[:730], ysyn[:730])
out["time_logit_k4central_160000feat_liblinear_s"] = round(time.time() - t, 2)
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds"] = round(time.time() - T0, 1)
with open(os.path.join(RES, "D02_design_timing_and_labelfree_pca.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
