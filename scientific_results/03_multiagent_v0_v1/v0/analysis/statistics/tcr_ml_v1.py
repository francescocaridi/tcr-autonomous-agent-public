"""Core leakage-safe pipeline: fixed Hellinger base transform, fold-internal
standardization + screening + ridge fits, nested inner CV for (M, lambda),
repertoire-level CV and permutation null.

No label information is used outside training folds. All random seeds explicit.
"""
import numpy as np
from scipy.linalg import solve

# ---------------------------------------------------------------- fixed transform
def hellinger(counts):
    """Relative frequency per repertoire, then sqrt (fixed, label-free)."""
    c = counts.astype(np.float64)
    s = c.sum(axis=1, keepdims=True)
    s[s == 0] = 1.0
    return np.sqrt(c / s)


def build_blocks(blocks):
    """Concatenate [counts_i] blocks, each Hellinger-transformed separately."""
    return np.hstack([hellinger(b) for b in blocks])


# ---------------------------------------------------------------- utilities
def auc_score(y, s):
    """Mann-Whitney AUC with tie-aware ranks; y in {0,1}."""
    y = np.asarray(y).astype(int)
    s = np.asarray(s, float)
    n1 = int(y.sum()); n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    r = np.empty(len(s), float)
    order = np.argsort(s, kind="mergesort")
    sr = s[order]
    ranks_sorted = np.empty(len(s), float)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and sr[j + 1] == sr[i]:
            j += 1
        ranks_sorted[i:j + 1] = 0.5 * (i + j) + 1.0
        i = j + 1
    r[order] = ranks_sorted
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def stratified_folds(y, n_splits, rng):
    """Deterministic stratified fold ids. One row per repertoire, so folds are
    grouped at the repertoire level by construction."""
    y = np.asarray(y).astype(int)
    fold = np.empty(len(y), int)
    for cls in (0, 1):
        idx = np.where(y == cls)[0]
        idx = idx[rng.permutation(len(idx))]
        fold[idx] = np.arange(len(idx)) % n_splits
    return fold


def standardize(Xtr, Xte):
    mu = Xtr.mean(axis=0)
    sd = Xtr.std(axis=0, ddof=0)
    keep = sd > 1e-12
    mu = np.where(keep, mu, 0.0)
    sd = np.where(keep, sd, 1.0)
    return (Xtr - mu) / sd, (Xte - mu) / sd, keep


def ridge_predict(Xtr, ytr, Xte, lam):
    """L2-penalized least squares on y in {-1,+1}; dual solve when p >= n."""
    return ridge_predict_multi(Xtr, ytr, Xte, [lam])[0]


def ridge_predict_multi(Xtr, ytr, Xte, lams):
    """Same model for several lambdas, sharing one Gram computation."""
    n, p = Xtr.shape
    ytr = np.asarray(ytr, float)
    out = []
    if p >= n:
        K = Xtr @ Xtr.T
        G = Xte @ Xtr.T
        for lam in lams:
            A = K.copy(); A[np.diag_indices_from(A)] += lam
            out.append(G @ solve(A, ytr, assume_a="pos"))
    else:
        A0 = Xtr.T @ Xtr; B = Xtr.T @ ytr
        for lam in lams:
            A = A0.copy(); A[np.diag_indices_from(A)] += lam
            out.append(Xte @ solve(A, B, assume_a="pos"))
    return out


# ---------------------------------------------------------------- screening
M_GRID = (50, 200, 1000)
C_GRID = (1e-4, 1e-3, 1e-2, 0.1, 1.0)
MIN_PRESENCE = 2          # k-mer must be non-zero in >= 2 training repertoires


def screen(Xtr, ytr, M):
    """Pre-specified statistic: standardized mean difference on training rows.
    Features are standardized within the training fold, so this is the group mean
    difference in SD units. Requires presence in >= MIN_PRESENCE training repertoires."""
    pos = Xtr[ytr == 1]; neg = Xtr[ytr == 0]
    pres = (Xtr != 0).sum(axis=0) >= MIN_PRESENCE
    d = np.abs(pos.mean(axis=0) - neg.mean(axis=0))
    d = np.where(pres, d, -np.inf)
    navail = int(pres.sum())
    M = min(M, navail)
    if M <= 0:
        return np.zeros(0, int)
    idx = np.argpartition(-d, M - 1)[:M]
    return idx[np.argsort(-d[idx], kind="mergesort")]


# ---------------------------------------------------------------- inner selection
def inner_select(Xtr, ytr, inner_folds, M_grid=M_GRID, C_grid=C_GRID, screen_ok=True):
    """Inner CV within the outer-training set selects (M, c) by pooled inner AUC.
    Standardization is fit on each inner-training split; the outer-test fold is
    never touched. Deterministic tie-break: higher AUC, then smaller M, then larger c."""
    n = Xtr.shape[0]
    res = np.full((len(M_grid), len(C_grid)), np.nan)
    # precompute per inner fold: standardized matrices + per-M selected columns
    for m_i, M in enumerate(M_grid):
        oof = np.zeros((len(C_grid), n))
        for f in np.unique(inner_folds):
            tr = inner_folds != f; va = inner_folds == f
            Xa, Xb, _ = standardize(Xtr[tr], Xtr[va])
            if screen_ok:
                sel = screen(Xa, ytr[tr], M)
                if len(sel) == 0:
                    continue
                Xa, Xb = Xa[:, sel], Xb[:, sel]
            scale = np.mean(np.einsum("ij,ij->i", Xa, Xa))
            preds = ridge_predict_multi(Xa, ytr[tr], Xb, [c * scale for c in C_grid])
            for c_i in range(len(C_grid)):
                oof[c_i, va] = preds[c_i]
        for c_i in range(len(C_grid)):
            res[m_i, c_i] = auc_score(ytr, oof[c_i])
    cand = [(res[m_i, c_i], -M_grid[m_i], C_grid[c_i], m_i, c_i)
            for m_i in range(len(M_grid)) for c_i in range(len(C_grid))
            if np.isfinite(res[m_i, c_i])]
    cand.sort(key=lambda t: (-t[0], -t[1], -t[2]))
    _, _, _, m_i, c_i = cand[0]
    return M_grid[m_i], C_grid[c_i], res


# ---------------------------------------------------------------- one CV run
def cv_run(X, y, seed, M_grid=M_GRID, C_GRID_=C_GRID, n_splits=5, screen_ok=True,
           return_contrib=False):
    """One full outer CV (repertoire-level). Returns pooled out-of-fold scores,
    per-fold selections and (optionally) selected-feature contributions."""
    y = np.asarray(y).astype(int)
    rng = np.random.default_rng(seed)
    folds = stratified_folds(y, n_splits, rng)
    oof = np.zeros(len(y))
    sels = []
    contrib = np.zeros(X.shape[1])
    for f in range(n_splits):
        tr = folds != f; te = folds == f
        Xa, Xb, _ = standardize(X[tr], X[te])
        inner_rng = np.random.default_rng(seed * 7919 + 13)
        inner_folds = stratified_folds(y[tr], n_splits, inner_rng)
        M, c, _ = inner_select(Xa, y[tr], inner_folds, M_grid, C_GRID_, screen_ok)
        if screen_ok:
            sel = screen(Xa, y[tr], M)
            Xf, Xt = Xa[:, sel], Xb[:, sel]
        else:
            sel = np.arange(X.shape[1])
            Xf, Xt = Xa, Xb
        scale = np.mean(np.einsum("ij,ij->i", Xf, Xf))
        lam = c * scale
        oof[te] = ridge_predict(Xf, y[tr], Xt, lam)
        sels.append(dict(fold=f, M=int(M), c=float(c), n_sel=int(len(sel))))
        if return_contrib:
            # signed contribution of each selected feature to fold scores
            n = Xf.shape[0]
            K = Xf @ Xf.T; K[np.diag_indices_from(K)] += lam
            alpha = solve(K, np.asarray(y[tr], float), assume_a="pos")
            w = Xf.T @ alpha                      # primal weights in standardized space
            contrib[sel] += np.abs(w)
    return dict(oof=oof, fold_sels=sels, contrib=contrib / n_splits)
