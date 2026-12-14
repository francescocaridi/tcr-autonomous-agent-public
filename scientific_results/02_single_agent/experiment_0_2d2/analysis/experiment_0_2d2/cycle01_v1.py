#!/usr/bin/env python3
"""Experiment 0.2D2 — Cycle 1.

Hypothesis H1: aggregate amino-acid composition and CDR3 length distribution
differ between positive and negative repertoires more than expected under
exchangeable repertoire labels.

Primary test: energy distance on 22 label-independent standardized features,
with 10,000 repertoire-label permutations.
Secondary descriptive: repeated stratified 5-fold CV AUC of a fixed-penalty
ridge linear classifier; per-feature Cohen's d with BH q-values.

All pre-registered in results/experiment_0_2d2/experiment_log.md before run.
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
from scipy import stats

SEED = 42
OUT = "/workspace/results/experiment_0_2d2"
DERIVED = os.path.join(OUT, "derived")
AA = list("ACDEFGHIKLMNPQRSTVWY")
FEATS = [f"aa_{a}" for a in AA] + ["len_mean_unique", "len_sd_unique"]


# ----------------------------------------------------------------------------
# Utilities
# ----------------------------------------------------------------------------
def clr(mat: np.ndarray, pseudocount: float = 1e-6) -> np.ndarray:
    """Centered log-ratio transform of rows of a compositional matrix."""
    x = mat + pseudocount
    x = x / x.sum(axis=1, keepdims=True)
    lg = np.log(x)
    return lg - lg.mean(axis=1, keepdims=True)


def zscore_cols(mat: np.ndarray) -> np.ndarray:
    mu = mat.mean(axis=0)
    sd = mat.std(axis=0, ddof=0)
    sd = np.where(sd > 0, sd, 1.0)
    return (mat - mu) / sd


def energy_distance_from_dist(D: np.ndarray, pos: np.ndarray) -> tuple[float, dict]:
    """Energy distance from a full Euclidean distance matrix and a boolean mask."""
    neg = ~pos
    n1 = int(pos.sum())
    n2 = int(neg.sum())
    between = D[np.ix_(pos, neg)].mean()
    within_pos = D[np.ix_(pos, pos)][~np.eye(n1, dtype=bool)].mean()
    within_neg = D[np.ix_(neg, neg)][~np.eye(n2, dtype=bool)].mean()
    e = 2.0 * between - within_pos - within_neg
    return float(e), {
        "between_mean": float(between),
        "within_pos_mean": float(within_pos),
        "within_neg_mean": float(within_neg),
        "n_pos": n1,
        "n_neg": n2,
    }


def auc_scores(y: np.ndarray, score: np.ndarray) -> float:
    """Rank-based AUC (Mann-Whitney), y in {0,1}."""
    y = np.asarray(y, dtype=int)
    score = np.asarray(score, dtype=float)
    order = np.argsort(score, kind="mergesort")
    ranks = np.empty_like(order, dtype=float)
    ranks[order] = np.arange(1, len(score) + 1, dtype=float)
    # average ranks for ties
    s_sorted = score[order]
    i = 0
    while i < len(s_sorted):
        j = i
        while j + 1 < len(s_sorted) and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        if j > i:
            avg = (i + 1 + j + 1) / 2.0
            ranks[order[i:j + 1]] = avg
        i = j + 1
    n1 = int((y == 1).sum())
    n0 = int((y == 0).sum())
    r1 = ranks[y == 1].sum()
    return float((r1 - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def ridge_fit_predict(Xtr, ytr, Xte, lam=1.0):
    """Ridge regression on centered +/-1 labels with intercept."""
    mu = Xtr.mean(axis=0)
    sd = Xtr.std(axis=0, ddof=0)
    sd = np.where(sd > 0, sd, 1.0)
    Ztr = (Xtr - mu) / sd
    Zte = (Xte - mu) / sd
    yc = ytr - ytr.mean()
    p = Ztr.shape[1]
    w = np.linalg.solve(Ztr.T @ Ztr + lam * np.eye(p), Ztr.T @ yc)
    return Zte @ w + ytr.mean()


def stratified_folds(y, k, rng):
    """Return list of (train_idx, test_idx) stratified k-fold."""
    idx_pos = np.where(y == 1)[0]
    idx_neg = np.where(y == 0)[0]
    rng.shuffle(idx_pos)
    rng.shuffle(idx_neg)
    folds = []
    for fold in range(k):
        te = np.concatenate([
            idx_pos[fold::k],
            idx_neg[fold::k],
        ])
        tr = np.setdiff1d(np.arange(len(y)), te)
        folds.append((tr, te))
    return folds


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


# ----------------------------------------------------------------------------
def main():
    rng = np.random.default_rng(SEED)
    feats = pd.read_csv(os.path.join(DERIVED, "repertoire_features_v1.tsv.gz"),
                        sep="\t")
    assert len(feats) == 100
    y = feats["label_positive"].astype(int).to_numpy()
    assert y.sum() == 50

    # ---- feature construction ----
    aa = feats[[f"aa_{a}" for a in AA]].to_numpy(dtype=float)
    assert np.isfinite(aa).all()
    X_aa = clr(aa)
    assert np.allclose(X_aa.sum(axis=1), 0.0, atol=1e-9)
    X_len = feats[["len_mean_unique", "len_sd_unique"]].to_numpy(dtype=float)
    X = np.hstack([X_aa, X_len])
    Xz = zscore_cols(X)
    assert Xz.shape == (100, 22)
    assert np.isfinite(Xz).all()

    # ---- observed energy distance ----
    D = np.sqrt(((Xz[:, None, :] - Xz[None, :, :]) ** 2).sum(axis=2))
    pos = y.astype(bool)
    E_obs, comps = energy_distance_from_dist(D, pos)

    # ---- hand-computable check of energy distance in 1D ----
    x1 = np.array([[0.0], [1.0]])
    x2 = np.array([[4.0], [5.0]])
    Xcheck = np.vstack([x1, x2])
    Dcheck = np.sqrt(((Xcheck[:, None, :] - Xcheck[None, :, :]) ** 2).sum(axis=2))
    mask = np.array([True, True, False, False])
    Echeck, _ = energy_distance_from_dist(Dcheck, mask)
    # between mean = (|0-4|+|0-5|+|1-4|+|1-5|)/4 = (4+5+3+4)/4 = 4
    # within pos mean = 1, within neg mean = 1 -> E = 8 - 1 - 1 = 6
    assert abs(Echeck - 6.0) < 1e-12, Echeck

    # ---- permutation test ----
    B = 10000
    perm_E = np.empty(B)
    for b in range(B):
        yp = rng.permutation(y).astype(bool)
        perm_E[b], _ = energy_distance_from_dist(D, yp)
        if (b + 1) % 2000 == 0:
            print(f"  permutations {b + 1}/{B}")
    # identity check
    E_identity, _ = energy_distance_from_dist(D, y.astype(bool))
    assert abs(E_identity - E_obs) < 1e-12
    # swap check
    E_swap, _ = energy_distance_from_dist(D, ~y.astype(bool))
    assert abs(E_swap - E_obs) < 1e-12
    p_perm = (1.0 + np.sum(perm_E >= E_obs)) / (1.0 + B)
    null_mean = float(perm_E.mean())
    null_sd = float(perm_E.std(ddof=1))
    z_obs = (E_obs - null_mean) / null_sd if null_sd > 0 else np.nan

    # ---- secondary: repeated stratified 5-fold CV ridge AUC ----
    n_repeats = 20
    aucs = []
    for r in range(n_repeats):
        fold_rng = np.random.default_rng(SEED + 1000 + r)
        folds = stratified_folds(y, 5, fold_rng)
        oof = np.empty(100, dtype=float)
        for tr, te in folds:
            oof[te] = ridge_fit_predict(Xz[tr], y[tr], Xz[te], lam=1.0)
        aucs.append(auc_scores(y, oof))
    aucs = np.array(aucs)
    auc_mean = float(aucs.mean())
    auc_sd = float(aucs.std(ddof=1))
    auc_ci = [float(np.quantile(aucs, 0.025)), float(np.quantile(aucs, 0.975))]

    # ---- secondary: per-feature Cohen's d and BH ----
    rows = []
    for j, name in enumerate(FEATS):
        a = Xz[y == 1, j]
        b = Xz[y == 0, j]
        d = (a.mean() - b.mean()) / np.sqrt(((a.var(ddof=1) + b.var(ddof=1)) / 2))
        t, p = stats.ttest_ind(a, b, equal_var=False)
        rows.append({
            "feature": name,
            "mean_positive": float(a.mean()),
            "mean_negative": float(b.mean()),
            "cohens_d": float(d),
            "welch_t": float(t),
            "welch_p": float(p),
        })
    fd = pd.DataFrame(rows)
    fd["bh_q"] = bh_qvalues(fd["welch_p"].to_numpy())
    fd["abs_d"] = fd["cohens_d"].abs()
    fd = fd.sort_values("abs_d", ascending=False)
    fd.to_csv(os.path.join(OUT, "cycle01_feature_effects_v1.tsv"), sep="\t", index=False)

    # ---- write results ----
    res = {
        "cycle": "C1",
        "hypothesis": "global aa composition + length differs between labels",
        "n_repertoires": 100,
        "n_positive": int(y.sum()),
        "n_negative": int(100 - y.sum()),
        "n_features": 22,
        "energy_distance_observed": E_obs,
        "energy_components": comps,
        "permutations": B,
        "perm_null_mean": null_mean,
        "perm_null_sd": null_sd,
        "perm_p_one_sided": float(p_perm),
        "energy_z_vs_null": float(z_obs),
        "cv_auc_mean": auc_mean,
        "cv_auc_sd": auc_sd,
        "cv_auc_95_interval_across_repeats": auc_ci,
        "n_cv_repeats": n_repeats,
        "top_features": fd.head(10).to_dict(orient="records"),
        "done": True,
    }
    with open(os.path.join(OUT, "cycle01_results_v1.json"), "w") as fh:
        json.dump(res, fh, indent=2)

    lines = []
    lines.append("Cycle 1 results — global composition and CDR3 length")
    lines.append("=" * 60)
    lines.append(f"n repertoires: 100 (positive {int(y.sum())}, negative {int(100-y.sum())})")
    lines.append(f"features: {Xz.shape[1]} (20 CLR amino-acid frequencies + mean/SD length, z-scored)")
    lines.append("")
    lines.append("PRIMARY: energy distance")
    lines.append(f"  observed E = {E_obs:.6f}")
    lines.append(f"  components: between={comps['between_mean']:.6f}, "
                 f"within_pos={comps['within_pos_mean']:.6f}, "
                 f"within_neg={comps['within_neg_mean']:.6f}")
    lines.append(f"  permutation null (B={B}): mean={null_mean:.6f}, sd={null_sd:.6f}")
    lines.append(f"  one-sided p = {p_perm:.6g}; z vs null = {z_obs:.3f}")
    lines.append("")
    lines.append("SECONDARY: repeated stratified 5-fold ridge AUC")
    lines.append(f"  mean AUC = {auc_mean:.4f}, SD = {auc_sd:.4f}, "
                 f"2.5-97.5% across repeats = [{auc_ci[0]:.4f}, {auc_ci[1]:.4f}]")
    lines.append("")
    lines.append("Top per-feature standardized differences (descriptive):")
    lines.append(fd.head(10)[["feature", "mean_positive", "mean_negative",
                              "cohens_d", "welch_p", "bh_q"]].to_string(index=False))
    lines.append("")
    lines.append("Checks passed: 1D hand example E=6; identity permutation reproduces E;")
    lines.append("label swap yields identical E; CLR rows sum to ~0; feature matrix finite.")
    with open(os.path.join(OUT, "cycle01_results_v1.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    print("\n".join(lines))


if __name__ == "__main__":
    main()
