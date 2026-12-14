#!/usr/bin/env python
"""
00c_rare_sharing_structure.py -- label-free characterisation of the
overdispersed rare-sequence sharing found in 00b.

Question: is excess sharing of incidence-2 sequences explained by
repertoire-level 'degree' (some repertoires share more rare sequences with
everyone) or is there pair-/block-specific structure (non-exchangeable
samples: e.g., related donors, batches, or any shared latent factor)?

Method:
  O_ab = number of incidence-2 sequences shared by repertoires a,b.
  Degree-corrected quasi-independence null E_ab = t_a t_b (a != b), fitted by
  fixed-point iteration so that row sums of E equal row sums of O.
  Pearson dispersion = sum (O-E)^2/E / (n_pairs - n_rep).
  Residual matrix R_ab = (O_ab - E_ab)/sqrt(E_ab); for an unstructured
  100x100 symmetric matrix with unit-variance entries the largest eigenvalue
  is ~2*sqrt(100)=20 (semicircle edge). Leading eigenvalues well above this
  edge indicate low-rank (block / latent-factor) structure.
  Repeated for incidence 2-5 (sequence weighted by 1/C(k,2) so each sequence
  contributes total weight 1) as a sensitivity check.

Labels are NOT read or used.
"""
import csv
import gzip
import json
import os
import time

import numpy as np
from scipy import sparse

DATA_DIR = "/workspace/data/benchmark_100"
OUT_DIR = "/workspace/results/statistics/00_data_audit"
T0 = time.perf_counter()

with gzip.open(os.path.join(DATA_DIR, "metadata.csv.gz"), "rt", encoding="utf-8", newline="") as fh:
    rows = list(csv.reader(fh))
hdr = rows[0]
rep_ids = [r[hdr.index("repertoire_id")] for r in rows[1:] if r]
fnames = [r[hdr.index("filename")] for r in rows[1:] if r]
n = len(rep_ids)

seq_index = {}
rep_cols = []
for fn in fnames:
    with gzip.open(os.path.join(DATA_DIR, fn), "rt", encoding="utf-8") as fh:
        seqs = fh.read().split("\n")[1:]
    cols = []
    for s in set(seqs):
        if not s:
            continue
        j = seq_index.get(s)
        if j is None:
            j = len(seq_index)
            seq_index[s] = j
        cols.append(j)
    rep_cols.append(np.array(sorted(cols), dtype=np.int64))
indptr = np.zeros(n + 1, dtype=np.int64)
indptr[1:] = np.cumsum([len(c) for c in rep_cols])
A = sparse.csr_matrix((np.ones(indptr[-1]), np.concatenate(rep_cols), indptr),
                      shape=(n, len(seq_index)))
inc = np.asarray(A.sum(axis=0)).ravel()
iu = np.triu_indices(n, 1)


def fit_quasi_independence(O, iters=20000, tol=1e-13):
    """Damped (geometric-mean) fixed point for t_a = d_a / sum_{b!=a} t_b."""
    d = O.sum(axis=1)
    t = d / np.sqrt(d.sum())
    for _ in range(iters):
        s = t.sum() - t              # sum over b != a
        t_new = np.sqrt(t * (d / s))
        if np.max(np.abs(t_new - t)) < tol * np.max(t):
            t = t_new
            break
        t = t_new
    E = np.outer(t, t)
    np.fill_diagonal(E, 0.0)
    return E


def residual_stats(O):
    O = O.copy()
    np.fill_diagonal(O, 0.0)
    E = fit_quasi_independence(O)
    o, e = O[iu], E[iu]
    disp = float(((o - e) ** 2 / e).sum() / (len(o) - n))
    R = np.zeros_like(O)
    R[iu] = (o - e) / np.sqrt(e)
    R = R + R.T
    ev = np.linalg.eigvalsh(R)
    return disp, float(ev[-1]), float(ev[0])


def analyse(O, label):
    O = O.copy()
    np.fill_diagonal(O, 0.0)
    E = fit_quasi_independence(O)
    o, e = O[iu], E[iu]
    pearson = float(((o - e) ** 2 / e).sum() / (len(o) - n))
    R = np.zeros_like(O)
    R[iu] = (o - e) / np.sqrt(e)
    R = R + R.T
    ev, evec = np.linalg.eigh(R)
    ev_desc = ev[::-1]
    v1 = evec[:, -1]
    deg = O.sum(axis=1)
    ratio = o / e
    top = np.argsort(-((o - e) / np.sqrt(e)))[:5]
    # shuffle-free reference: semicircle edge 2*sqrt(n) for unit-variance entries;
    # also empirical reference with residuals scaled by observed dispersion
    return {
        "stratum": label,
        "total_weight": float(o.sum()),
        "repertoire_degree": {"min": float(deg.min()), "median": float(np.median(deg)),
                              "max": float(deg.max()), "cv": float(deg.std() / deg.mean())},
        "raw_variance_to_mean_ratio": float(o.var(ddof=1) / o.mean()),
        "degree_corrected_pearson_dispersion": pearson,
        "rowsum_fit_max_abs_error": float(np.max(np.abs(E.sum(1) - O.sum(1)))),
        "observed_over_expected_quantiles": dict(zip(["min", "p05", "q25", "median", "q75", "p95", "p99", "max"],
                                                     np.percentile(ratio, [0, 5, 25, 50, 75, 95, 99, 100]).tolist())),
        "frac_pairs_O_over_E_gt2": float((ratio > 2).mean()),
        "frac_pairs_O_over_E_gt4": float((ratio > 4).mean()),
        "frac_pairs_O_over_E_lt0.5": float((ratio < 0.5).mean()),
        "residual_top5_eigenvalues": ev_desc[:5].tolist(),
        "residual_bottom2_eigenvalues": ev[:2].tolist(),
        "semicircle_edge_unit_variance": float(2 * np.sqrt(n)),
        "semicircle_edge_scaled_by_dispersion": float(2 * np.sqrt(n) * np.sqrt(pearson)),
        "leading_eigvec_sign_group_sizes": [int((v1 > 0).sum()), int((v1 < 0).sum())],
        "leading_eigvec_abs_loading_quantiles": np.percentile(np.abs(v1), [0, 25, 50, 75, 100]).tolist(),
        "top5_pairs_by_residual": [{"rep_a": rep_ids[iu[0][k]], "rep_b": rep_ids[iu[1][k]],
                                    "observed": float(o[k]), "expected_degree_corrected": float(e[k]),
                                    "pearson_residual": float((o[k] - e[k]) / np.sqrt(e[k]))} for k in top],
    }, v1, R


# stratum 1: incidence exactly 2
m2 = inc == 2
A2 = A[:, np.where(m2)[0]]
O2 = (A2 @ A2.T).toarray()
res2, v2, R2 = analyse(O2, "incidence==2 (count of shared sequences)")

# stratum 2: incidence 2..5, each sequence weighted 1/C(k,2)
m25 = (inc >= 2) & (inc <= 5)
cols25 = np.where(m25)[0]
w = 1.0 / (inc[cols25] * (inc[cols25] - 1) / 2)
A25 = A[:, cols25]
O25 = (A25 @ sparse.diags(w) @ A25.T).toarray()
res25, v25, R25 = analyse(O25, "incidence 2-5 (weight 1/C(k,2) per sequence)")

# consistency of leading residual axis between strata (label-free)
corr_v = float(abs(np.corrcoef(v2, v25)[0, 1]))

# Empirical degree-preserving null for incidence-2 sharing: shuffle the 2*m
# repertoire 'stubs' of the incidence-2 sequences and re-pair them
# (configuration model; self-pairs re-drawn). Preserves each repertoire's
# number of incidence-2 sequences exactly, destroys pair-specific structure.
SEED = 20261127
N_NULL = 50
rng = np.random.default_rng(SEED)
A2c = A2.tocsc()
stubs = A2c.indices.copy()          # repertoire index of each occurrence, grouped by column
assert len(stubs) == 2 * A2.shape[1]
null_disp, null_top, null_bot = [], [], []
for _ in range(N_NULL):
    s = rng.permutation(stubs)
    a, b = s[0::2], s[1::2]
    bad = a == b
    while bad.any():                 # re-draw self-pairs by sequential swaps (exact degree preservation)
        for i in np.where(bad)[0]:
            jx = int(rng.integers(0, len(b)))
            b[i], b[jx] = b[jx], b[i]
        bad = a == b
    assert np.array_equal(np.bincount(np.concatenate([a, b]), minlength=n),
                          np.bincount(stubs, minlength=n))
    On = np.zeros((n, n))
    np.add.at(On, (a, b), 1.0)
    On = On + On.T
    dsp, top_ev, bot_ev = residual_stats(On)
    null_disp.append(dsp)
    null_top.append(top_ev)
    null_bot.append(bot_ev)
null_ref = {"n_null": N_NULL, "seed": SEED,
            "method": "configuration-model stub shuffle of incidence-2 sequences (degree preserving)",
            "null_dispersion": {"min": float(np.min(null_disp)), "median": float(np.median(null_disp)),
                                "max": float(np.max(null_disp))},
            "null_top_eigenvalue": {"min": float(np.min(null_top)), "median": float(np.median(null_top)),
                                    "max": float(np.max(null_top))},
            "null_bottom_eigenvalue": {"min": float(np.min(null_bot)), "median": float(np.median(null_bot)),
                                       "max": float(np.max(null_bot))},
            "observed_dispersion": res2["degree_corrected_pearson_dispersion"],
            "observed_top_eigenvalue": res2["residual_top5_eigenvalues"][0],
            "empirical_p_dispersion": float((1 + np.sum(np.array(null_disp) >= res2["degree_corrected_pearson_dispersion"])) / (N_NULL + 1))}
print("null reference:", json.dumps(null_ref, indent=1))

out = {"labels_used": False,
       "incidence2": res2,
       "incidence2to5_weighted": res25,
       "abs_corr_leading_eigvec_inc2_vs_inc2to5": corr_v,
       "incidence2_degree_preserving_null": null_ref,
       "runtime_s": time.perf_counter() - T0}
np.savez_compressed(os.path.join(OUT_DIR, "rare_sharing_matrices.npz"), repertoire_id=np.array(rep_ids),
                    O_incidence2=O2, O_incidence2to5_weighted=O25,
                    residual_incidence2=R2, leading_eigvec_incidence2=v2)
with open(os.path.join(OUT_DIR, "rare_sharing_structure.json"), "w") as fh:
    json.dump(out, fh, indent=2)
for r in (res2, res25):
    print(json.dumps({k: v for k, v in r.items() if k != "top5_pairs_by_residual"}, indent=1))
    print("top3 residual pairs:", json.dumps(r["top5_pairs_by_residual"][:3]))
print("abs corr leading eigvec:", corr_v)
print(f"[done] {out['runtime_s']:.1f}s")
