#!/usr/bin/env python3
"""Experiment 0.2D2 — Cycle 3 (pre-registered in experiment_log.md).

Hypothesis H3: positive and negative repertoires differ in their distributed
short local-motif (4-mer) content, detectable as a global difference in a
cosine spectrum kernel over binary 4-mer presence.

Primary: kernel MMD^2 with 5,000 label permutations (seed 42).
Secondary: nested-CV kernel-ridge AUC (10 repeats x 5 folds, inner 5-fold
lambda selection).
Exploratory conditional: per-4-mer hypergeometric z / p / BH q, plus a
permutation max|z| family-wise threshold.

All values are computed from within-repertoire unique sequences; repeated
sequence strings are NOT interpreted as abundance.
"""
from __future__ import annotations

import json
import os
import time

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, rankdata

SEED = 42
DATA = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2d2"
DERIVED = os.path.join(OUT, "derived")
B = 5000
ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AMAP = {c: i for i, c in enumerate(ALPHABET)}
BASE = 20
VOCAB = BASE ** 4  # 160,000 possible 4-mers
LAMBDA_GRID = [0.01, 0.1, 1.0, 10.0, 100.0]


def decode(code: int) -> str:
    out = []
    for _ in range(4):
        code, r = divmod(code, BASE)
        out.append(ALPHABET[r])
    return "".join(reversed(out))


def seq_codes(s: str):
    """All overlapping 4-mer integer codes in s (empty if len < 4)."""
    if len(s) < 4:
        return ()
    arr = [AMAP[c] for c in s]
    return {((arr[i] * BASE + arr[i + 1]) * BASE + arr[i + 2]) * BASE + arr[i + 3]
            for i in range(len(arr) - 3)}


def bh_qvalues(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        val = p[i] * n / (rank + 1)
        prev = min(prev, val)
        q[i] = prev
    return np.clip(q, 0, 1)


def mmd2_from_kernel(K, indicator):
    """Indicator is 0/1 vector length n. MMD^2 with diagonal excluded."""
    ind = np.asarray(indicator, dtype=float)
    n1 = ind.sum()
    n0 = len(ind) - n1
    S1 = ind @ K @ ind
    S0 = (1 - ind) @ K @ (1 - ind)
    S01 = ind @ K @ (1 - ind)
    d = np.diag(K)
    within1 = (S1 - ind @ d) / (n1 * (n1 - 1))
    within0 = (S0 - (1 - ind) @ d) / (n0 * (n0 - 1))
    cross = S01 / (n1 * n0)
    return within1 + within0 - 2 * cross


def mmd2_from_P(K, P):
    """Vectorised over rows of P (m x n 0/1 indicators)."""
    P = np.asarray(P, dtype=float)
    d = np.diag(K)
    n = K.shape[0]
    n1 = P.sum(axis=1)
    n0 = n - n1
    KP = P @ K
    S1 = np.einsum("ij,ij->i", KP, P)
    KP0 = (1 - P) @ K
    S0 = np.einsum("ij,ij->i", KP0, (1 - P))
    S01 = np.einsum("ij,ij->i", KP0, P)
    return ((S1 - P @ d) / (n1 * (n1 - 1))
            + (S0 - (1 - P) @ d) / (n0 * (n0 - 1))
            - 2 * S01 / (n1 * n0))


def auc_score(y, score):
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    n1 = int(y.sum())
    n0 = len(y) - n1
    r = rankdata(score)
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def stratified_folds(y, k, rng):
    folds = [[] for _ in range(k)]
    for cls in (0, 1):
        idx = np.where(y == cls)[0].copy()
        rng.shuffle(idx)
        for j, i in enumerate(idx):
            folds[j % k].append(i)
    return [np.array(sorted(f), dtype=int) for f in folds]


def kernel_ridge_fit_predict(K, tr, te, y, lam):
    ntr = len(tr)
    A = K[np.ix_(tr, tr)] + lam * np.eye(ntr)
    alpha = np.linalg.solve(A, y[tr])
    return K[np.ix_(te, tr)] @ alpha


def cv_mse(K, idx, y, lam, k, rng):
    folds = stratified_folds(y[idx], k, rng)
    errs = []
    for f in folds:
        te = idx[f]
        tr = np.setdiff1d(idx, te)
        pred = kernel_ridge_fit_predict(K, tr, te, y, lam)
        errs.append(np.mean((pred - y[te]) ** 2))
    return float(np.mean(errs))


def nested_cv_auc(K, y, repeats=10, k=5, inner_k=5, seed=SEED):
    """Repeated stratified outer CV; lambda chosen only on training folds."""
    yc = np.where(y == 1, 1.0, -1.0)
    repeat_aucs = []
    lam_counts = {lam: 0 for lam in LAMBDA_GRID}
    for rep in range(repeats):
        rng = np.random.default_rng(seed + rep)
        folds = stratified_folds(y, k, rng)
        oof = np.empty(len(y))
        for fi, te in enumerate(folds):
            tr = np.setdiff1d(np.arange(len(y)), te)
            inner_rng = np.random.default_rng(seed + 1000 + rep * 10 + fi)
            mses = [cv_mse(K, tr, yc, lam, inner_k, inner_rng)
                    for lam in LAMBDA_GRID]
            lam = LAMBDA_GRID[int(np.argmin(mses))]
            lam_counts[lam] += 1
            oof[te] = kernel_ridge_fit_predict(K, tr, te, yc, lam)
        repeat_aucs.append(auc_score(y, oof))
    return repeat_aucs, lam_counts


def main():
    t_start = time.time()
    rng = np.random.default_rng(SEED)

    meta = pd.read_csv(os.path.join(DATA, "metadata.csv.gz"))
    labels = meta["label_positive"].astype(int).to_numpy()
    assert len(labels) == 100 and labels.sum() == 50
    n1 = int(labels.sum())
    n0 = len(labels) - n1

    # ---------- build binary 4-mer presence matrix ----------
    X = np.zeros((100, VOCAB), dtype=np.uint8)
    n_unique = np.empty(100, dtype=int)
    for i, fname in enumerate(meta["filename"]):
        seqs = pd.read_csv(os.path.join(DATA, fname), sep="\t")["junction_aa"].astype(str)
        uniq = set(seqs)
        n_unique[i] = len(uniq)
        codes = set()
        for s in uniq:
            codes.update(seq_codes(s))
        if codes:
            X[i, np.fromiter(codes, dtype=np.int64, count=len(codes))] = 1
        if (i + 1) % 10 == 0:
            print(f"  read {i + 1}/100 repertoires ({time.time() - t_start:.1f}s)")
    observed = X.any(axis=0)
    Vobs = int(observed.sum())
    Xobs = np.ascontiguousarray(X[:, observed])
    kmer_codes = np.where(observed)[0]
    k = Xobs.sum(axis=0).astype(float)  # prevalence (1..100)
    nnz = Xobs.sum(axis=1)
    print(f"vocabulary: {Vobs}; per-repertoire distinct 4-mers min/median/max "
          f"{nnz.min()}/{int(np.median(nnz))}/{nnz.max()}")

    Xf = Xobs.astype(np.float32)
    norms = np.linalg.norm(Xf, axis=1, keepdims=True)
    assert (norms > 0).all()
    Xn = Xobs.astype(np.float64) / norms.astype(np.float64)
    K = Xn @ Xn.T
    K = np.asarray(K, dtype=float)
    diag = np.diag(K)
    print(f"kernel diag min/max: {diag.min():.12f}/{diag.max():.12f}")

    # ---------- primary MMD ----------
    mmd_obs = mmd2_from_kernel(K, labels)

    # hand check on a small example against brute force
    Kr = np.array([[1.0, 0.5, 0.2, 0.1],
                   [0.5, 1.0, 0.3, 0.0],
                   [0.2, 0.3, 1.0, 0.4],
                   [0.1, 0.0, 0.4, 1.0]])
    ind = np.array([1, 1, 0, 0])
    brute = 0.0
    pidx = np.where(ind == 1)[0]
    nidx = np.where(ind == 0)[0]
    for a in pidx:
        for b in pidx:
            if a != b:
                brute += Kr[a, b] / (2 * 1)
    for a in nidx:
        for b in nidx:
            if a != b:
                brute += Kr[a, b] / (2 * 1)
    for a in pidx:
        for b in nidx:
            brute -= 2 * Kr[a, b] / 4
    assert abs(mmd2_from_kernel(Kr, ind) - brute) < 1e-12, "MMD hand check failed"

    # ---------- permutations ----------
    P = np.empty((B, 100), dtype=np.float32)
    for b in range(B):
        P[b] = rng.permutation(labels)
    assert np.all(P.sum(axis=1) == n1)

    mmd_perm = mmd2_from_P(K, P)
    p_mmd = (1 + int(np.sum(mmd_perm >= mmd_obs))) / (B + 1.0)

    # identity / swap checks
    id_mmd = mmd2_from_P(K, labels.reshape(1, -1))[0]
    swap_mmd = mmd2_from_P(K, (1 - labels).reshape(1, -1))[0]
    assert abs(id_mmd - mmd_obs) < 1e-10
    assert abs(swap_mmd - mmd_obs) < 1e-10

    # descriptive within/cross cosine similarities (off-diagonal)
    iu = np.triu_indices(100, k=1)
    same_pos = (labels[iu[0]] == 1) & (labels[iu[1]] == 1)
    same_neg = (labels[iu[0]] == 0) & (labels[iu[1]] == 0)
    cross = ~(same_pos | same_neg)
    kv = K[iu]
    sim_pp = float(kv[same_pos].mean())
    sim_nn = float(kv[same_neg].mean())
    sim_pn = float(kv[cross].mean())

    # ---------- per-4-mer hypergeometric observed statistics ----------
    npos_obs = labels.astype(float) @ Xobs.astype(float)
    mean_h = k / 2.0  # 50 * k / 100
    var_h = k * 0.25 * (100.0 - k) / 99.0
    sd_h = np.sqrt(var_h)
    z_obs = np.zeros(Vobs, dtype=float)
    ok = sd_h > 0
    z_obs[ok] = (npos_obs[ok] - mean_h[ok]) / sd_h[ok]

    # two-sided hypergeometric p (doubling the smaller tail, capped at 1)
    upper = hypergeom.sf(npos_obs - 1, 100, k.astype(int), n1)
    lower = hypergeom.cdf(npos_obs, 100, k.astype(int), n1)
    p_two = np.minimum(1.0, 2.0 * np.minimum(upper, lower))
    q_two = bh_qvalues(p_two)

    # permutation max|z| null, computed in chunks over permutations
    maxabs_perm = np.empty(B, dtype=float)
    z_scale = np.zeros(Vobs, dtype=np.float32)
    z_scale[ok] = (1.0 / sd_h[ok]).astype(np.float32)
    mean_f = mean_h.astype(np.float32)
    chunk = 100
    for start in range(0, B, chunk):
        stop = min(start + chunk, B)
        counts = P[start:stop] @ Xf  # (c x V)
        Z = (counts - mean_f[None, :]) * z_scale[None, :]
        # motifs with zero variance contribute 0 (counts == mean exactly)
        maxabs_perm[start:stop] = np.max(np.abs(Z), axis=1)
        if (start // chunk + 1) % 10 == 0:
            print(f"  max|z| permutations {stop}/{B} ({time.time() - t_start:.1f}s)")
    maxabs_obs = float(np.max(np.abs(z_obs)))
    thr_95 = float(np.quantile(maxabs_perm, 0.95))
    p_fwer = (1 + int(np.sum(maxabs_perm >= maxabs_obs))) / (B + 1.0)

    # ---------- nested-CV kernel ridge AUC ----------
    aucs, lam_counts = nested_cv_auc(K, labels, repeats=10, seed=SEED)

    # supplementary null calibration of the CV pipeline (not used for decision)
    n_auc_perm = 100
    null_aucs = []
    for b in range(n_auc_perm):
        yp = rng.permutation(labels)
        rep_aucs, _ = nested_cv_auc(K, yp, repeats=2, seed=SEED + 50000 + b)
        null_aucs.append(float(np.mean(rep_aucs)))
    null_aucs = np.array(null_aucs)

    # ---------- candidate table ----------
    cand = pd.DataFrame({
        "kmer": [decode(int(c)) for c in kmer_codes],
        "code": kmer_codes,
        "prevalence": k.astype(int),
        "n_pos": npos_obs.astype(int),
        "n_neg": (k - npos_obs).astype(int),
        "z": z_obs,
        "p_hyper_two_sided": p_two,
        "q_bh": q_two,
    })
    cand = cand.sort_values("z", key=lambda s: np.abs(s), ascending=False)
    cand.to_csv(os.path.join(OUT, "cycle03_kmer_candidates_v1.tsv.gz"),
                sep="\t", index=False, compression="gzip")

    # persist the binary matrix for audit (packed)
    np.savez_compressed(os.path.join(DERIVED, "cycle03_kmer_matrix_v1.npz"),
                        packed=np.packbits(Xobs, axis=1),
                        kmer_codes=kmer_codes,
                        labels=labels,
                        n_cols=np.array([Vobs]))

    results = {
        "seed": SEED,
        "n_repertoires": 100,
        "n_pos": n1,
        "n_neg": n0,
        "n_unique_sequences_per_rep": {
            "min": int(n_unique.min()), "median": float(np.median(n_unique)),
            "max": int(n_unique.max()), "sum": int(n_unique.sum())},
        "kmer_vocabulary": Vobs,
        "kmer_vocabulary_expected_from_characterization": 129182,
        "distinct_4mers_per_rep": {
            "min": int(nnz.min()), "median": float(np.median(nnz)),
            "max": int(nnz.max())},
        "kernel_diag_min": float(diag.min()),
        "kernel_diag_max": float(diag.max()),
        "mmd2_obs": float(mmd_obs),
        "mmd2_perm_mean": float(mmd_perm.mean()),
        "mmd2_perm_sd": float(mmd_perm.std(ddof=1)),
        "mmd2_perm_q95": float(np.quantile(mmd_perm, 0.95)),
        "mmd2_perm_max": float(mmd_perm.max()),
        "mmd_p_one_sided": float(p_mmd),
        "mmd_identity_check": float(id_mmd),
        "mmd_swap_check": float(swap_mmd),
        "cosine_sim_pp_mean": sim_pp,
        "cosine_sim_nn_mean": sim_nn,
        "cosine_sim_pn_mean": sim_pn,
        "cosine_pp_minus_pn": sim_pp - sim_pn,
        "cosine_nn_minus_pn": sim_nn - sim_pn,
        "maxabs_z_obs": maxabs_obs,
        "maxabs_z_perm_q95": thr_95,
        "maxabs_z_perm_max": float(maxabs_perm.max()),
        "maxabs_z_fwer_p": float(p_fwer),
        "n_kmers_absz_gt_3.5": int(np.sum(np.abs(z_obs) > 3.5)),
        "maxabs_z_perm_gt_3.5_mean": float(np.mean(maxabs_perm > 3.5)),
        "cv_auc_repeats": [float(a) for a in aucs],
        "cv_auc_mean": float(np.mean(aucs)),
        "cv_auc_sd": float(np.std(aucs, ddof=1)),
        "cv_lambda_selection_counts": {str(kk): int(v) for kk, v in lam_counts.items()},
        "cv_supp_null_auc_mean": float(null_aucs.mean()),
        "cv_supp_null_auc_q95": float(np.quantile(null_aucs, 0.95)),
        "cv_supp_null_n_perm": int(n_auc_perm),
        "top_candidates": cand.head(20).to_dict(orient="records"),
    }
    with open(os.path.join(OUT, "cycle03_results_v1.json"), "w") as fh:
        json.dump(results, fh, indent=2)

    lines = [
        "Experiment 0.2D2 - Cycle 3 results",
        "==================================",
        f"4-mer vocabulary: {Vobs} (expected 129182 from characterization)",
        f"per-repertoire distinct 4-mers: min {nnz.min()}, median {np.median(nnz):.0f}, max {nnz.max()}",
        f"kernel diagonal range: {diag.min():.12f} to {diag.max():.12f}",
        "",
        "Primary test (cosine spectrum kernel on binary 4-mer presence)",
        f"  MMD2 observed          = {mmd_obs:.6f}",
        f"  permutation mean (SD)  = {mmd_perm.mean():.6f} ({mmd_perm.std(ddof=1):.6f})",
        f"  permutation 95th pct   = {np.quantile(mmd_perm, 0.95):.6f}",
        f"  permutation p (1-sided)= {p_mmd:.5f}   [B = {B}]",
        f"  checks: identity MMD = {id_mmd:.6f}, label-swap MMD = {swap_mmd:.6f}",
        "",
        "Descriptive mean off-diagonal cosine similarity",
        f"  pos-pos = {sim_pp:.6f}; neg-neg = {sim_nn:.6f}; pos-neg = {sim_pn:.6f}",
        f"  PP - PN = {sim_pp - sim_pn:.6f}; NN - PN = {sim_nn - sim_pn:.6f}",
        "",
        "Predictive check (nested-CV kernel ridge; lambda chosen in inner CV)",
        f"  repeat AUCs: {', '.join(f'{a:.4f}' for a in aucs)}",
        f"  mean AUC = {np.mean(aucs):.4f} (SD {np.std(aucs, ddof=1):.4f})",
        f"  lambda selection counts: {results['cv_lambda_selection_counts']}",
        f"  supplementary null AUC (n={n_auc_perm}): mean {null_aucs.mean():.4f}, "
        f"95th pct {np.quantile(null_aucs, 0.95):.4f}",
        "",
        "Per-4-mer conditional statistics (exploratory)",
        f"  max |z| observed = {maxabs_obs:.4f}",
        f"  permutation max|z| 95th pct = {thr_95:.4f}; max = {maxabs_perm.max():.4f}",
        f"  FWER p for max |z| = {p_fwer:.5f}",
        f"  number of 4-mers with |z| > 3.5 = {results['n_kmers_absz_gt_3.5']:.0f} "
        f"(permutation mean {np.mean(maxabs_perm > 3.5):.1f})",
        "",
        "Top 10 4-mers by |z| (descriptive; conditional on prevalence):",
    ]
    for _, r in cand.head(10).iterrows():
        lines.append(f"  {r['kmer']}  prevalence={int(r['prevalence']):3d}  "
                     f"pos={int(r['n_pos']):3d} neg={int(r['n_neg']):3d}  "
                     f"z={r['z']:+.3f}  p={r['p_hyper_two_sided']:.3g}  q={r['q_bh']:.3g}")
    with open(os.path.join(OUT, "cycle03_results_v1.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    print("\n".join(lines))
    print(f"\nelapsed: {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
