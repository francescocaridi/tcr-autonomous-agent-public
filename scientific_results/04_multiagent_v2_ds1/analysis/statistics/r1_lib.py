import numpy as np
from scipy import sparse
from scipy.stats import hypergeom, mannwhitneyu, rankdata
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

C = "/workspace/work/statistics/r1_cache/"
Q = 0.10


def load():
    f = np.load(C + "feat.npz")
    X3 = sparse.load_npz(C + "X_ge3.npz").tocsr()
    return f, X3


_tabs = {}
def ptable(n, n1):
    """two-sided (doubled min-tail) Fisher p, indexed [k carriers, k1 carriers among positives]; invalid cells = 1. Also minp[k]."""
    if (n, n1) in _tabs: return _tabs[(n, n1)]
    n0 = n - n1
    T = np.ones((n + 1, n1 + 1))
    minp = np.ones(n + 1)
    for k in range(1, n + 1):
        k1 = np.arange(max(0, k - n0), min(k, n1) + 1)
        ph = hypergeom.sf(k1 - 1, n, n1, k)
        pl = hypergeom.sf((k - k1) - 1, n, n0, k)
        p = np.minimum(1.0, 2 * np.minimum(ph, pl))
        T[k, k1] = p
        minp[k] = p.min()
    _tabs[(n, n1)] = (T, minp)
    return T, minp


def tarone(minp_vec, alpha=Q):
    """Smallest m with #{minp<=alpha/m}<=m. Returns m*, boolean family mask."""
    s = np.sort(minp_vec)
    M = len(s)
    ms = np.arange(1, M + 1)
    N = np.searchsorted(s, alpha / ms, side="right")
    m = int(ms[np.argmax(N <= ms)])
    return m, minp_vec <= alpha / m


def bh(p, q=Q):
    m = len(p)
    if m == 0: return np.zeros(0, bool)
    o = np.argsort(p); ps = p[o]
    ok = ps <= q * (np.arange(1, m + 1) / m)
    sel = np.zeros(m, bool)
    if ok.any():
        sel[o[: np.max(np.where(ok)[0]) + 1]] = True
    return sel


def fitA(X, y, tr, tarone_filter=True, spike=None):
    """Fit H-A on training rows. Returns selected column idx, signs, info."""
    n = len(tr); n1 = int(y[tr].sum())
    T, minp = ptable(n, n1)
    Xtr = X[tr]
    k = np.asarray(Xtr.sum(0)).ravel().astype(int)
    k1 = np.asarray(Xtr.T @ y[tr].astype(np.float32)).ravel().astype(int)
    cand = np.where(k >= 3)[0]
    mp = minp[k[cand]]
    if tarone_filter:
        m, fam = tarone(mp)
        fidx = cand[fam]
    else:
        m = len(cand); fidx = cand
    p = T[k[fidx], k1[fidx]]
    s = bh(p)
    sel = fidx[s]
    sg = np.where(k1[sel] / k[sel] > n1 / n, 1.0, -1.0)
    kmin_fam = int(k[fidx].min()) if len(fidx) else -1
    # smallest k whose best case could pass at rank 1 of the family
    kk = np.where(minp <= Q / max(len(fidx), 1))[0]
    kk = kk[kk >= 3]
    info = dict(m_star=int(m), fam=int(len(fidx)), n_cand=int(len(cand)), kmin_fam=kmin_fam,
                kmin_detect=int(kk.min()) if len(kk) else -1, n_sel=int(len(sel)))
    return sel, sg, info


def scoreA(X, te, sel, sg):
    if len(sel) == 0: return np.zeros(len(te))
    return np.asarray(X[te][:, sel] @ sg).ravel()


def fitB(F, y, tr):
    """rank-sum on frequencies; BH; sign; medians."""
    ytr = y[tr]
    Ftr = F[tr]
    res = mannwhitneyu(Ftr[ytr == 1], Ftr[ytr == 0], axis=0, method="asymptotic")
    p = np.nan_to_num(res.pvalue, nan=1.0)
    s = bh(p)
    sel = np.where(s)[0]
    n1 = (ytr == 1).sum(); n0 = (ytr == 0).sum()
    U = res.statistic[sel]
    sg = np.where(U > n1 * n0 / 2, 1.0, -1.0)
    med = np.median(Ftr[:, sel], axis=0)
    return sel, sg, med, dict(n_sel=int(len(sel)))


def scoreB(F, te, sel, sg, med):
    if len(sel) == 0: return np.zeros(len(te))
    return (np.sign(F[te][:, sel] - med[None, :]) * sg[None, :]).sum(1)


def cv_run(method, y, seed, X=None, F=None, Z=None, infos=None, tarone_filter=True, Creg=1.0):
    """pooled out-of-fold scores for 5-fold stratified CV."""
    oof = np.zeros(len(y)); skf = StratifiedKFold(5, shuffle=True, random_state=seed)
    nothing = 0
    for tr, te in skf.split(np.zeros(len(y)), y):
        if method == "A":
            sel, sg, info = fitA(X, y, tr, tarone_filter)
            oof[te] = scoreA(X, te, sel, sg)
        elif method == "B":
            sel, sg, med, info = fitB(F, y, tr)
            oof[te] = scoreB(F, te, sel, sg, med)
        elif method == "Z":  # logistic on dense features (standardised in fold), C passed via infos
            sc = StandardScaler().fit(Z[tr])
            lr = LogisticRegression(C=Creg,max_iter=2000).fit(sc.transform(Z[tr]), y[tr])
            oof[te] = lr.decision_function(sc.transform(Z[te])); info = {}
        nothing += int(info.get("n_sel", 1) == 0)
        if infos is not None and method != "Z": infos.append(info)
    return oof, nothing


def auc(y, s):
    return roc_auc_score(y, s)
