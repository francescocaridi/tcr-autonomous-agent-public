#!/usr/bin/env python3
"""Experiment 0.2D2 — Cycle 3 post-execution checks and sensitivity analysis.

These checks were NOT part of the pre-registered decision rule. They are run
after observing the negative primary result to:
  (1) reproduce the primary MMD from the saved matrix;
  (2) correctly calibrate the descriptive count of 4-mers with |z| > 3.5
      (the main script printed the fraction of permutations whose *maximum*
      exceeds 3.5, which is not the expected count);
  (3) profile cross-validated AUC as a function of the fixed ridge penalty,
      because the pre-registered inner CV always selected the grid boundary
      lambda = 100;
  (4) estimate the sensitivity (power) of the MMD test to synthetic
      label-associated 4-mer sharing planted at several effect sizes.
"""
from __future__ import annotations

import json
import os
import time

import numpy as np
import pandas as pd

SEED = 42
OUT = "/workspace/results/experiment_0_2d2"
DERIVED = os.path.join(OUT, "derived")
LAMBDA_GRID = [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0, 10000.0]


def auc_score(y, score):
    from scipy.stats import rankdata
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


def kr_fit_predict(K, tr, te, y, lam):
    A = K[np.ix_(tr, tr)] + lam * np.eye(len(tr))
    alpha = np.linalg.solve(A, y[tr])
    return K[np.ix_(te, tr)] @ alpha


def cv_auc_fixed(K, y, lam, repeats=10, k=5, seed=SEED):
    yc = np.where(y == 1, 1.0, -1.0)
    out = []
    for rep in range(repeats):
        rng = np.random.default_rng(seed + rep)
        folds = stratified_folds(y, k, rng)
        oof = np.empty(len(y))
        for te in folds:
            tr = np.setdiff1d(np.arange(len(y)), te)
            oof[te] = kr_fit_predict(K, tr, te, yc, lam)
        out.append(auc_score(y, oof))
    return out


def mmd2_from_P(K, P):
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


def kernel_from_binary(Xb):
    Xn = Xb.astype(np.float64) / np.linalg.norm(Xb.astype(np.float64), axis=1, keepdims=True)
    return Xn @ Xn.T


def main():
    t0 = time.time()
    d = np.load(os.path.join(DERIVED, "cycle03_kmer_matrix_v1.npz"))
    V = int(d["n_cols"][0])
    Xb = np.unpackbits(d["packed"], axis=1, count=V).astype(np.uint8)
    labels = d["labels"].astype(int)
    assert Xb.shape == (100, V)
    assert labels.sum() == 50

    with open(os.path.join(OUT, "cycle03_results_v1.json")) as fh:
        main_res = json.load(fh)

    K = kernel_from_binary(Xb)
    mmd_obs = float(mmd2_from_P(K, labels.reshape(1, -1))[0])
    print(f"reproduced MMD2 = {mmd_obs:.10f}; saved = {main_res['mmd2_obs']:.10f}; "
          f"difference = {abs(mmd_obs - main_res['mmd2_obs']):.2e}")
    assert abs(mmd_obs - main_res["mmd2_obs"]) < 1e-8

    Xf = Xb.astype(np.float32)
    k = Xb.sum(axis=0).astype(float)
    mean_f = (k / 2.0).astype(np.float32)
    sd = np.sqrt(k * 0.25 * (100.0 - k) / 99.0)
    z_scale = np.zeros(V, dtype=np.float32)
    z_scale[sd > 0] = (1.0 / sd[sd > 0]).astype(np.float32)

    # ---------- (2) correct count calibration, same 5000 permutations ----------
    rng = np.random.default_rng(SEED)
    B = 5000
    P = np.empty((B, 100), dtype=np.float32)
    for b in range(B):
        P[b] = rng.permutation(labels)

    counts_gt = np.empty(B, dtype=int)
    chunk = 100
    for start in range(0, B, chunk):
        stop = min(start + chunk, B)
        Z = (P[start:stop] @ Xf - mean_f[None, :]) * z_scale[None, :]
        counts_gt[start:stop] = np.sum(np.abs(Z) > 3.5, axis=1)
    obs_count = 19  # recorded from cycle03_results_v1.json
    assert main_res["n_kmers_absz_gt_3.5"] == obs_count
    p_count = (1 + int(np.sum(counts_gt >= obs_count))) / (B + 1.0)
    count_summary = {
        "observed_n_gt_3.5": obs_count,
        "perm_count_mean": float(counts_gt.mean()),
        "perm_count_sd": float(counts_gt.std(ddof=1)),
        "perm_count_q95": float(np.quantile(counts_gt, 0.95)),
        "perm_count_q99": float(np.quantile(counts_gt, 0.99)),
        "perm_count_max": int(counts_gt.max()),
        "empirical_p_count_ge_obs": float(p_count),
        "n_permutations": B,
    }
    print("count calibration:", count_summary)

    # ---------- (3) fixed-lambda CV AUC profile ----------
    lam_profile = {}
    for lam in LAMBDA_GRID:
        a = cv_auc_fixed(K, labels, lam)
        lam_profile[str(lam)] = {
            "mean": float(np.mean(a)),
            "sd": float(np.std(a, ddof=1)),
            "repeat_aucs": [float(x) for x in a],
        }
        print(f"lambda={lam:>8}: CV AUC mean {np.mean(a):.4f} sd {np.std(a, ddof=1):.4f}")

    # ---------- (4) power / sensitivity to planted label-specific 4-mers ----------
    pos_idx = np.where(labels == 1)[0]
    neg_idx = np.where(labels == 0)[0]
    P500 = np.empty((500, 100), dtype=np.float32)
    rng_perm = np.random.default_rng(777)
    for b in range(500):
        P500[b] = rng_perm.permutation(labels)

    effect_sizes = [10, 25, 50, 100, 500]
    n_rep = 10
    rng_plant = np.random.default_rng(2024)
    power = {}
    for m in effect_sizes:
        ps = []
        mmds = []
        for r in range(n_rep):
            rows = rng_plant.choice(pos_idx, size=25, replace=False)
            nonplanted = np.setdiff1d(np.arange(100), rows)
            # columns absent from all 75 non-planted repertoires
            avail = np.where(Xb[nonplanted].sum(axis=0) == 0)[0]
            if len(avail) < m:
                raise RuntimeError(f"only {len(avail)} available signal 4-mers for m={m}")
            cols = rng_plant.choice(avail, size=m, replace=False)
            Xs = Xb.copy()
            Xs[np.ix_(rows, cols)] = 1
            Ks = kernel_from_binary(Xs)
            mm = float(mmd2_from_P(Ks, labels.reshape(1, -1))[0])
            mp = mmd2_from_P(Ks, P500)
            p = (1 + int(np.sum(mp >= mm))) / 501.0
            ps.append(float(p))
            mmds.append(mm)
        power[str(m)] = {
            "n_replicates": n_rep,
            "n_planted_positives": 25,
            "power_p05": float(np.mean(np.array(ps) < 0.05)),
            "mean_p": float(np.mean(ps)),
            "median_p": float(np.median(ps)),
            "mean_mmd2": float(np.mean(mmds)),
            "min_p": float(np.min(ps)),
            "max_p": float(np.max(ps)),
        }
        print(f"planted {m:4d} shared 4-mers in 25/50 positives: "
              f"power={power[str(m)]['power_p05']:.2f}, median p={np.median(ps):.4g}")

    out = {
        "reproduced_mmd2": mmd_obs,
        "count_calibration": count_summary,
        "fixed_lambda_cv_auc": lam_profile,
        "sensitivity_planted_signal": power,
        "notes": {
            "count_calibration": ("Expected number of 4-mers with |z|>3.5 per "
                                  "label permutation, not the fraction of "
                                  "permutations whose maximum exceeds 3.5."),
            "sensitivity": ("Synthetic positive control: m 4-mers absent from all "
                            "non-planted repertoires were added to 25 randomly chosen "
                            "positive repertoires; 500 permutations per replicate."),
        },
    }
    with open(os.path.join(OUT, "cycle03_checks_v1.json"), "w") as fh:
        json.dump(out, fh, indent=2)

    lines = [
        "Experiment 0.2D2 - Cycle 3 post-execution checks",
        "================================================",
        f"Reproduced MMD2 = {mmd_obs:.10f} (saved {main_res['mmd2_obs']:.10f})",
        "",
        "Corrected calibration of |z| > 3.5 count (same 5,000 label permutations)",
        f"  observed count = {obs_count}",
        f"  permutation count mean (SD) = {counts_gt.mean():.2f} ({counts_gt.std(ddof=1):.2f})",
        f"  permutation count 95th/99th pct = {np.quantile(counts_gt,0.95):.0f}/{np.quantile(counts_gt,0.99):.0f}",
        f"  permutation count max = {counts_gt.max()}",
        f"  empirical p(count >= observed) = {p_count:.4f}",
        "",
        "Fixed-lambda repeated 5-fold CV AUC (10 repeats)",
    ]
    for lam in LAMBDA_GRID:
        lines.append(f"  lambda={lam:>8}: mean AUC {lam_profile[str(lam)]['mean']:.4f}"
                     f" (SD {lam_profile[str(lam)]['sd']:.4f})")
    lines += [
        "",
        "Sensitivity: synthetic label-specific 4-mer sharing (25/50 positives)",
        "  m = number of 4-mers added to each of 25 positive repertoires",
    ]
    for m in effect_sizes:
        q = power[str(m)]
        lines.append(f"  m={m:4d}: power(p<0.05)={q['power_p05']:.2f}, "
                     f"median p={q['median_p']:.4g}, mean MMD2={q['mean_mmd2']:.6f}")
    with open(os.path.join(OUT, "cycle03_checks_v1.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nelapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
