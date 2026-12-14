"""Core leakage-safe pipeline: fixed Hellinger base transform, fold-internal
standardization + screening + ridge fits, nested inner CV for (M, lambda),
repertoire-level CV and permutation null.

No label information is used outside training folds. All random seeds explicit.

Speed note (v2): column statistics (mean, sd, presence, group means) are computed
once per fold, and only the selected columns are materialized/standardized. This is
algebraically identical to standardizing the whole matrix then screening on it
(d_f = |mean_pos - mean_neg| / sd ranks identically), verified by reproducing the
v1 observed AUC values exactly; it only removes redundant work.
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
    return np.hstack([hellinger(b) for b in blocks])


# ---------------------------------------------------------------- utilities
def auc_score(y, s):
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
    """One row per repertoire, so folds are grouped at the repertoire level."""
    y = np.asarray(y).astype(int)
    fold = np.empty(len(y), int)
    for cls in (0, 1):
        idx = np.where(y == cls)[0]
        idx = idx[rng.permutation(len(idx))]
        fold[idx] = np.arange(len(idx)) % n_splits
    return fold


def ridge_predict_multi(Xtr, ytr, Xte, lams):
    """L2-penalized least squares on y in {-1,+1}; dual solve when p >= n."""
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


def ridge_predict(Xtr, ytr, Xte, lam):
    return ridge_predict_multi(Xtr, ytr, Xte, [lam])[0]


# ---------------------------------------------------------------- screening
M_GRID = (50, 200, 1000)
C_GRID = (1e-4, 1e-3, 1e-2, 0.1, 1.0)
MIN_PRESENCE = 2          # k-mer must be non-zero in >= 2 training repertoires


def col_stats(X, y):
    """Per-feature: mean, sd (ddof=0), presence count, group means -> screening."""
    mu = X.mean(axis=0)
    var = ((X - mu) ** 2).mean(axis=0)   # two-pass: numerically stable for near-constant cols
    sd = np.sqrt(var)
    pos = np.asarray(y) == 1
    mp = X[pos].mean(axis=0)
    mn = X[~pos].mean(axis=0)
    pres = (X != 0).sum(axis=0)
    return mu, sd, mp, mn, pres


def screen_from_stats(stats, M):
    """Pre-specified statistic: standardized mean difference (training fold only),
    features with sd ~ 0 or presence < MIN_PRESENCE excluded."""
    mu, sd, mp, mn, pres = stats
    ok = (pres >= MIN_PRESENCE) & (sd > 1e-12)
    d = np.where(ok, np.abs(mp - mn) / np.where(sd > 1e-12, sd, 1.0), -np.inf)
    navail = int(ok.sum())
    M = min(M, navail)
    if M <= 0:
        return np.zeros(0, int)
    idx = np.argpartition(-d, M - 1)[:M]
    return idx[np.argsort(-d[idx], kind="mergesort")]


def screen(Xtr, ytr, M):
    """Convenience wrapper (used only by the plant control / diagnostics)."""
    return screen_from_stats(col_stats(Xtr, ytr), M)


def standardize_cols(X, stats, cols):
    mu, sd, _, _, _ = stats
    s = np.where(sd[cols] > 1e-12, sd[cols], 1.0)
    return (X[:, cols] - mu[cols]) / s


# ---------------------------------------------------------------- inner selection
def inner_select(Xtr, ytr, inner_folds, M_grid=M_GRID, C_grid=C_GRID, screen_ok=True):
    """Inner CV within the outer-training set selects (M, c) by pooled inner AUC.
    Column statistics are fit on each inner-training split; the outer-test fold is
    never touched. Deterministic tie-break: higher AUC, then smaller M, then larger c."""
    n = Xtr.shape[0]
    res = np.full((len(M_grid), len(C_grid)), np.nan)
    fold_sets = []
    for f in np.unique(inner_folds):
        tr = inner_folds != f; va = inner_folds == f
        stats = col_stats(Xtr[tr], ytr[tr])
        if screen_ok:
            cols_per_M = [screen_from_stats(stats, M) for M in M_grid]
        else:
            cols_per_M = [np.arange(Xtr.shape[1])]
        fold_sets.append((tr, va, stats, cols_per_M))
    m_eff = len(fold_sets[0][3])
    for m_i in range(m_eff):
        oof = np.zeros((len(C_grid), n))
        for (tr, va, stats, cols_per_M) in fold_sets:
            cols = cols_per_M[m_i]
            if len(cols) == 0:
                continue
            Xa = standardize_cols(Xtr[tr], stats, cols)
            Xb = standardize_cols(Xtr[va], stats, cols)
            scale = float(np.mean(np.einsum("ij,ij->i", Xa, Xa)))
            preds = ridge_predict_multi(Xa, ytr[tr], Xb, [c * scale for c in C_grid])
            for c_i in range(len(C_grid)):
                oof[c_i, va] = preds[c_i]
        for c_i in range(len(C_grid)):
            if screen_ok:
                res[m_i, c_i] = auc_score(ytr, oof[c_i])
            elif m_i == 0:
                res[m_i, c_i] = auc_score(ytr, oof[c_i])
    if not screen_ok:
        res = res[:1]
    cand = [(res[m_i, c_i], -M_grid[m_i], C_grid[c_i], m_i, c_i)
            for m_i in range(res.shape[0]) for c_i in range(len(C_grid))
            if np.isfinite(res[m_i, c_i])]
    cand.sort(key=lambda t: (-t[0], -t[1], -t[2]))
    _, _, _, m_i, c_i = cand[0]
    return M_grid[m_i], C_grid[c_i], res


# ---------------------------------------------------------------- one CV run
def cv_run(X, y, seed, M_grid=M_GRID, C_GRID_=C_GRID, n_splits=5, screen_ok=True,
           return_contrib=False):
    """One full outer CV (repertoire-level). Returns pooled out-of-fold scores."""
    y = np.asarray(y).astype(int)
    rng = np.random.default_rng(seed)
    folds = stratified_folds(y, n_splits, rng)
    oof = np.zeros(len(y))
    sels = []
    contrib = np.zeros(X.shape[1])
    for f in range(n_splits):
        tr = folds != f; te = folds == f
        stats = col_stats(X[tr], y[tr])
        inner_rng = np.random.default_rng(seed * 7919 + 13)
        inner_folds = stratified_folds(y[tr], n_splits, inner_rng)
        M, c, _ = inner_select(X[tr], y[tr], inner_folds, M_grid, C_GRID_, screen_ok)
        if screen_ok:
            sel = screen_from_stats(stats, M)
        else:
            sel = np.arange(X.shape[1])
        Xf = standardize_cols(X[tr], stats, sel)
        Xt = standardize_cols(X[te], stats, sel)
        scale = float(np.mean(np.einsum("ij,ij->i", Xf, Xf)))
        lam = c * scale
        oof[te] = ridge_predict(Xf, y[tr], Xt, lam)
        sels.append(dict(fold=f, M=int(M), c=float(c), n_sel=int(len(sel))))
        if return_contrib:
            K = Xf @ Xf.T; K[np.diag_indices_from(K)] += lam
            alpha = solve(K, np.asarray(y[tr], float), assume_a="pos")
            contrib[sel] += np.abs(Xf.T @ alpha)
    return dict(oof=oof, fold_sels=sels, contrib=contrib / n_splits)
