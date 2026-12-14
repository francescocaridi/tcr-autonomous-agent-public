#!/usr/bin/env python
"""D03 label-free pre-freeze check (NO labels loaded): npz keys, central/flank 3-mer count distributions,
feature counts passing candidate prevalence filters, V/J vocab sizes, timing of Gram + eigh."""
import os, time, json
import numpy as np

REPR = "/workspace/work/statistics/d02_repr"
k3 = np.load(os.path.join(REPR, "k3_pos11_unique.npy"), mmap_mode="r")
t = time.time()
cent = np.asarray(k3[:, [4, 9, 10], :].sum(1), dtype=np.float64)
flank = np.asarray(k3[:, [0, 1, 2, 3, 5, 6, 7, 8], :].sum(1), dtype=np.float64)
print("load+sum s", round(time.time() - t, 1))
out = {}
for nm, C in [("cent", cent), ("flank", flank)]:
    med = np.median(C, 0)
    out[nm] = {"total_median": float(np.median(C.sum(1))),
               "n_med_ge1": int((med >= 1).sum()), "n_med_ge5": int((med >= 5).sum()),
               "n_med_ge10": int((med >= 10).sum()), "n_med_ge20": int((med >= 20).sum()),
               "min_total": float(C.sum(1).min())}
for f in ["v_usage.npz", "j_usage.npz", "vj_usage.npz"]:
    z = np.load(os.path.join(REPR, f), allow_pickle=True)
    out[f] = {k: list(z[k].shape) for k in z.files}
z = np.load(os.path.join(REPR, "v_usage.npz"), allow_pickle=True)
out["v_vocab_head"] = [str(x) for x in z["vocab"][:10]]
k1 = np.load(os.path.join(REPR, "k1_pos11_unique.npy"))
k2 = np.load(os.path.join(REPR, "k2_pos11_unique.npy"), mmap_mode="r")
out["k1_shape"] = list(k1.shape); out["k2_shape"] = list(k2.shape)
L = np.load(os.path.join(REPR, "junction_length_hist_canonical.npy"))
out["len_hist_shape"] = list(L.shape)
fr = L.sum(0) / L.sum()
out["pooled_len_frac_6to24"] = {int(i): round(float(fr[i]), 4) for i in range(6, 25)}
# timing: standardize + gram + eigh
X = np.log((cent + 0.5) / cent.sum(1, keepdims=True))
t = time.time()
Xs = (X - X[:726].mean(0)) / X[:726].std(0)
G = Xs @ Xs.T
out["t_gram_s"] = round(time.time() - t, 3)
t = time.time(); e, U = np.linalg.eigh(G[:726, :726]); out["t_eigh726_s"] = round(time.time() - t, 3)
Y = np.random.default_rng(0).integers(0, 2, (726, 1500)).astype(float)
t = time.time(); c = U.T @ Y; out["t_UtY_1500_s"] = round(time.time() - t, 3)
print(json.dumps(out, indent=1))
