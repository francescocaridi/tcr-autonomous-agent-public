"""D14 batched (label-vectorised) evaluation of the Arm-C O/E burden instrument on a FIXED label-free partition.

Algebraic rewrite of d02_core.fold_stats (C part) for many labels at once, given a fixed training mask:
  c_j   = sum_{i in train} x_ij                      (label-free)
  c_jk  = training carriers of row j in cell k       (label-free, sparse rows x 108)
  N_k   = training repertoires in cell k             (label-free)
  a_j   = sum_{i in train} x_ij y_i                  (A @ (y * train))
  U_j   = a_j - sum_k pi_k c_jk                      (== rowsum over train of x_ij (y_i - pi_k(i)))
  V_j   = sum_k beta_k c_jk (N_k - c_jk)
  Z_j   = (U_j - 0.5)/sqrt(V_j) if V_j > 0 else 0;   candidates c_j >= 5
Identical formulas to d14_common.part_stats; equality (up to floating-point summation order) is verified in
d14_verify_fast.py against d14_common.cv_C-style per-label computation on the same folds.

Fixed partition: StratifiedGroupKFold(5, shuffle=True, random_state=SEED14 + p) applied to (cell id = stratum108,
pseudo-family groups) -> depends on covariates/groups only, never on any label.
"""
import numpy as np
import scipy.sparse as sp
from scipy.stats import norm
from sklearn.model_selection import StratifiedGroupKFold
import warnings
import d14_common as cm


def fixed_folds(p=0):
    G = cm.G
    R = len(G['ids'])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        skf = StratifiedGroupKFold(5, shuffle=True, random_state=cm.SEED14 + p)
        folds = [te for _, te in skf.split(np.zeros(R), G['stratum108'], G['groups'])]
    cov = np.zeros(R, int)
    for te in folds:
        cov[te] += 1
        tr = np.setdiff1d(np.arange(R), te)
        assert np.intersect1d(G['groups'][tr], G['groups'][te]).size == 0
    assert np.all(cov == 1)
    return folds


class BatchInstrument:
    """Memory-lean: one shared incidence matrix A (rows x R); per fold only the c_jk values (float32) on the
    label-free all-repertoire (row, cell) structure.
      U = A @ (train * (y - pi[st]))
      V = A @ (train * (beta * N)[st]) - Csq_fold @ beta,   Csq_fold data = c_jk^2
    After construction the Part's occ_row/occ_key arrays are released (hits() needs only indptr/ind)."""

    def __init__(self, part, depth, folds, release=True):
        self.part = part
        self.depth = depth
        self.R = part.R
        self.K = part.K
        st = part.stratum
        self.st = st
        self.A = sp.csr_matrix((np.ones(part.ind.size), part.ind.astype(np.int32), part.indptr), shape=(part.n, self.R))
        rs = np.r_[0, np.flatnonzero(np.diff(part.occ_key)) + 1]               # all-repertoire (row, cell) runs
        rk = part.occ_key[rs]
        self.s_indices = (rk % self.K).astype(np.int32)
        self.s_indptr = np.zeros(part.n + 1, np.int64)
        np.cumsum(np.bincount(rk // self.K, minlength=part.n), out=self.s_indptr[1:])
        run_id = np.repeat(np.arange(rs.size), np.diff(np.r_[rs, part.occ_key.size]))
        self.F = []
        for te in folds:
            train = np.ones(self.R, bool)
            train[te] = False
            c = np.asarray(self.A @ train.astype(np.float64)).ravel()
            cand = np.flatnonzero(c >= 5)
            N = int(train.sum())
            Nk = np.bincount(st[train], minlength=self.K).astype(float)
            cjk = np.bincount(run_id[train[part.ind]], minlength=rs.size).astype(np.float32)
            self.F.append({'te': te, 'train': train, 'cand': cand, 'f': c[cand] / N, 'N': N, 'Nk': Nk, 'cjk': cjk})
        del run_id
        if release:
            part.occ_key = None
            part.occ_row = None

    def fold_Z(self, fi, Y):
        """Z for candidate rows of fold fi, for label matrix Y (R x nl)."""
        F = self.F[fi]
        tr = F['train']
        Ytr = Y * tr[:, None]
        Nk = F['Nk']
        n1k = np.stack([np.bincount(self.st[tr], weights=Ytr[tr, l], minlength=self.K) for l in range(Y.shape[1])], 1)
        pik = np.where(Nk[:, None] > 0, n1k / np.maximum(Nk, 1)[:, None], 0.0)
        beta = np.where(Nk[:, None] > 1, n1k * (Nk[:, None] - n1k) /
                        (np.maximum(Nk, 1) ** 2 * np.maximum(Nk - 1, 1))[:, None], 0.0)
        U = self.A @ ((Ytr - pik[self.st]) * tr[:, None])
        Csq = sp.csr_matrix((F['cjk'].astype(np.float64) ** 2, self.s_indices, self.s_indptr), shape=(self.part.n, self.K))
        V = self.A @ ((beta * Nk[:, None])[self.st] * tr[:, None]) - Csq @ beta
        del Csq
        U = U[F['cand']]
        V = V[F['cand']]
        with np.errstate(invalid='ignore', divide='ignore'):
            Z = np.where(V > 1e-9, (U - 0.5) / np.sqrt(np.where(V > 1e-9, V, 1.0)), 0.0)
        return Z

    def run(self, Y, extras=None, depths=None, alphas=cm.ALPHAS14, ctrl_rngs=None):
        """Y: R x nl labels. extras: per-label list of extra Parts (planted) or None. depths: per-label depth
        vectors (planted additions) or None (= self.depth). ctrl_rngs: per-label RNG for the architecture/size-
        matched control (random base candidates with identical training incidence, as many as selected).
        Returns per label: scores {alpha: oof}, control scores, nsel, nextra."""
        nl = Y.shape[1]
        out = [{'S': {a: np.zeros(self.R) for a in alphas}, 'Sctrl': {a: np.zeros(self.R) for a in alphas},
                'nsel': {a: [] for a in alphas}, 'nextra': {a: [] for a in alphas}} for _ in range(nl)]
        for fi, F in enumerate(self.F):
            Z = self.fold_Z(fi, Y.astype(np.float64))
            te, train = F['te'], F['train']
            if ctrl_rngs is not None and 'c_sorted' not in F:
                cnt = np.rint(F['f'] * F['N']).astype(np.int64)
                o = np.argsort(cnt, kind='stable')
                F['c_order'], F['c_sorted'] = o, cnt[o]
            for l in range(nl):
                d = self.depth if depths is None else depths[l]
                dbar = float(d[train].mean())
                ex = None
                if extras is not None and extras[l] is not None and extras[l].n > 0:
                    ex = cm.part_stats(extras[l], Y[:, l].astype(int), train)
                for a in alphas:
                    zt = norm.isf(a)
                    ok = Z[:, l] > zt
                    sel = F['cand'][ok]
                    h = self.part.hits(sel)
                    fs = F['f'][ok]
                    ne = 0
                    if ex is not None:
                        okx = ex[1] > zt
                        selx = ex[0][okx]
                        h = h + extras[l].hits(selx)
                        fs = np.concatenate([fs, ex[2][okx]])
                        ne = int(selx.size)
                    out[l]['S'][a][te] = np.log((h + 0.5) / (cm.expected_hits(d, fs, dbar) + 0.5))[te]
                    out[l]['nsel'][a].append(int(sel.size) + ne)
                    out[l]['nextra'][a].append(ne)
                    if ctrl_rngs is not None:
                        need = np.rint(fs * F['N']).astype(np.int64)        # training counts of ALL selected rows
                        lo = np.searchsorted(F['c_sorted'], need, 'left')
                        hi = np.searchsorted(F['c_sorted'], need, 'right')
                        okm = hi > lo
                        pick = lo[okm] + np.floor(ctrl_rngs[l].random(int(okm.sum())) * (hi[okm] - lo[okm])).astype(np.int64)
                        crow = F['cand'][F['c_order'][pick]]
                        cf = F['f'][F['c_order'][pick]]
                        hc = self.part.hits(crow)
                        out[l]['Sctrl'][a][te] = np.log((hc + 0.5) / (cm.expected_hits(d, cf, dbar) + 0.5))[te]
        return out


def cv_fixed_reference(parts, depth, y, folds, alphas=cm.ALPHAS14):
    """Per-label reference (d14_common.part_stats on each part) on given folds; used only for verification."""
    R = y.size
    S = {a: np.zeros(R) for a in alphas}
    nsel = {a: [] for a in alphas}
    for te in folds:
        train = np.ones(R, bool)
        train[te] = False
        dbar = float(depth[train].mean())
        st = [cm.part_stats(p, y, train) for p in parts]
        for a in alphas:
            zt = norm.isf(a)
            h = np.zeros(R)
            fs = []
            ns = 0
            for p, (cand, Z, f) in zip(parts, st):
                ok = Z > zt
                h += p.hits(cand[ok])
                fs.append(f[ok])
                ns += int(ok.sum())
            S[a][te] = np.log((h + 0.5) / (cm.expected_hits(depth, np.concatenate(fs), dbar) + 0.5))[te]
            nsel[a].append(ns)
    return S, nsel
