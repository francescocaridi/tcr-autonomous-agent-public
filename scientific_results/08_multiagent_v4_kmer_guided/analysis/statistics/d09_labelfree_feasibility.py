#!/usr/bin/env python
"""D09 LABEL-FREE feasibility check for H3 (sparse central 4-mer motif-carrier burden).
NO labels, NO study groups, NO HLA are loaded here. Inputs: d02_repr/k4_pos2_unique.npy (central class idx 1),
qc_per_repertoire.tsv (n_rows). Outputs: distribution of central 4-mer witness rates, totals, timing of the
vectorised selection/scoring kernels with RANDOM (synthetic) outcome columns, memory footprint."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
import json, time, csv, resource
import numpy as np
from scipy import sparse

REPR = "/workspace/work/statistics/d02_repr"
OUT = "/workspace/results/statistics/D09_labelfree_feasibility.json"
T0 = time.time()
k4 = np.load(os.path.join(REPR, "k4_pos2_unique.npy"), mmap_mode="r")
C = np.ascontiguousarray(k4[:, 1, :])  # central (m>=4), uint32 (908,160000)
t_load = time.time() - T0
n, p = C.shape
with open(os.path.join(REPR, "qc_per_repertoire.tsv")) as fh:
    q = list(csv.DictReader(fh, delimiter="\t"))
nrows = np.array([float(r["n_rows"]) for r in q]); ncan = np.array([float(r["n_canonical"]) for r in q])
T = C.sum(1, dtype=np.int64).astype(float)
pres = C > 0
w = pres.mean(0)
res = {"n": n, "p_all": p, "seconds_load_central": round(t_load, 1)}
res["central_total_per_rep"] = {k: float(v) for k, v in zip(["min", "q05", "q25", "median", "q75", "q95", "max"],
                                                            np.percentile(T, [0, 5, 25, 50, 75, 95, 100]))}
res["central4_per_canonical_junction_median"] = float(np.median(T / ncan))
res["spearman_T_vs_nrows"] = float(np.corrcoef(np.argsort(np.argsort(T)), np.argsort(np.argsort(nrows)))[0, 1])
res["n_kmers_never_observed"] = int((w == 0).sum())
bands = [(0, 0.005), (0.005, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 0.95), (0.95, 1.0001)]
res["witness_band_counts"] = {f"[{a},{b})": int(((w >= a) & (w < b)).sum()) for a, b in bands}
# occurrence share by band
occ = C.sum(0, dtype=np.int64).astype(float)
res["occurrence_share_by_band"] = {f"[{a},{b})": float(occ[(w >= a) & (w < b)].sum() / occ.sum()) for a, b in bands}
# depth dependence of witness: per-repertoire number of distinct 4-mers present in band [0.02,0.5]
band = (w >= 0.02) & (w <= 0.5)
res["candidate_band_[0.02,0.5]_n"] = int(band.sum())
nd = pres[:, band].sum(1)
res["n_present_band_per_rep"] = {k: float(v) for k, v in zip(["min", "median", "max"], np.percentile(nd, [0, 50, 100]))}
res["spearman_npresent_band_vs_T"] = float(np.corrcoef(np.argsort(np.argsort(nd)), np.argsort(np.argsort(T)))[0, 1])
# mean count of band kmers among repertoires where present
Cb = C[:, band]
res["band_mean_count_given_present_median_over_kmers"] = float(np.median(Cb.sum(0) / np.maximum((Cb > 0).sum(0), 1)))
res["band_max_count_q99_over_kmers"] = float(np.percentile(Cb.max(0), 99))
# ---- timing of kernels with synthetic columns ----
rng = np.random.default_rng(0)
ntr = int(0.8 * n); tr = rng.permutation(n)[:ntr]
X = np.log((Cb.astype(np.float32) + 0.5) / T[:, None].astype(np.float32))
res["X_bytes_MB"] = round(X.nbytes / 1e6, 1)
ncol = 1201
Y = rng.standard_normal((ntr, ncol)).astype(np.float32)
t = time.time(); S = X[tr].T @ Y; res["sec_XtY_ncol1201"] = round(time.time() - t, 2)
t = time.time()
m = 400
top = np.argpartition(-S, m, axis=0)[:m]; bot = np.argpartition(S, m, axis=0)[:m]
res["sec_argpartition_2dirs"] = round(time.time() - t, 2)
t = time.time()
sc = np.take_along_axis(S, top, 0); o = np.argsort(-sc, 0); top = np.take_along_axis(top, o, 0)
CbT = np.ascontiguousarray(Cb.T.astype(np.float32))  # (pb, n)
rows = []; cols = []
for mm_i, mm in enumerate([25, 100, 400]):
    idx = top[:mm]  # (mm, ncol)
    rows.append((np.arange(ncol)[None, :] + mm_i * ncol).repeat(mm, 0).ravel()); cols.append(idx.ravel())
Ssp = sparse.csr_matrix((np.ones(sum(len(r) for r in rows), np.float32), (np.concatenate(rows), np.concatenate(cols))), shape=(3 * ncol, Cb.shape[1]))
Bd = Ssp @ CbT  # (3*ncol, n)
res["sec_burden_sparse_1dir_3m"] = round(time.time() - t, 2)
res["peak_rss_MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 0)
res["seconds_total"] = round(time.time() - T0, 1)
res["note"] = "label-free; synthetic Gaussian columns used only for timing"
with open(OUT, "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))
