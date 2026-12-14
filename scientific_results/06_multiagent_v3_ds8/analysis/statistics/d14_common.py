"""D14 shared machinery: cycle-3 sub-public similarity-family instrument + cycle-1 exact comparator.

Reuses READ-ONLY: d11_common.setup (covariates, 108 cells, pseudo-family groups, S4 mask; verbatim D10/D11 code),
d11_common.sauc_cells / pval, d02_core.expected_hits / within_strata_permutation / auc.

Instrument (identical machinery for both representations; only the feature matrix and depth vector differ):
  5-fold StratifiedGroupKFold(shuffle, random_state=seed) on (label, pseudo-family groups) exactly as D05 one_cv;
  inside each training fold: continuity-corrected one-sided CMH Z (strata = 108 cells) for every row with
  training incidence >= 5 (code copied from d02_core.fold_stats, C part); select Z > isf(alpha);
  held-out score = log((hits + 0.5) / (E + 0.5)), E = sum_j 1-(1-f_j)^(d_i/dbar_train)  (d02_core.expected_hits).
  Family instrument: rows = sub-public 1-wildcard family keys with global incidence >= FAM_MIN_INC; d_i = n_sub_i.
  Exact comparator: rows = exact canonical junctions with global incidence >= 5 (cycle-1 index); d_i = ncanon_i.
An index may consist of several row-blocks ("parts"); all per-row statistics are row-wise, so a list of parts is
exactly equivalent to their row concatenation (verified in d14_check.py). Planted families are a small extra part.
"""
import os, sys, json, time, hashlib
import numpy as np
from scipy.stats import norm
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d02_core as core
import d11_common as c11

SEED14 = 20261214
FAM_MIN_INC = 12
EXACT_MIN_INC = 5
ALPHAS14 = (1e-4, 1e-3)          # primary 1e-4, secondary 1e-3
OUT = '/workspace/work/statistics/d14_out'
CACHE = '/workspace/work/statistics/d14_cache'
os.makedirs(OUT, exist_ok=True)
G = {}


def sha256(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


class Part:
    """Row block in the same layout as d02_core.Index (rows contiguous; within a row sorted by (stratum, rep))."""

    def __init__(self, indptr, indices, min_inc, stratum, K):
        cnt = np.diff(indptr)
        keep = cnt >= min_inc
        ind = indices[np.repeat(keep, cnt)]
        cnt_k = cnt[keep]
        self._build(ind, cnt_k, stratum, K)
        self.src_rows = np.flatnonzero(keep)

    @classmethod
    def from_lists(cls, cols, stratum, K):
        self = cls.__new__(cls)
        cnt_k = np.array([c.size for c in cols], np.int64)
        ind = np.concatenate(cols) if cols else np.zeros(0, np.int64)
        self._build(ind, cnt_k, stratum, K)
        self.src_rows = np.arange(len(cols))
        return self

    def _build(self, ind, cnt_k, stratum, K):
        self.n = int(cnt_k.size)
        occ_row = np.repeat(np.arange(self.n, dtype=np.int32), cnt_k)
        st = np.asarray(stratum, dtype=np.int32)
        order = np.lexsort((ind, st[ind], occ_row))          # same ordering as d02_core.Index
        self.ind = ind[order].astype(np.int32)
        self.occ_row = occ_row[order]
        self.occ_key = self.occ_row.astype(np.int64) * K + st[self.ind]
        self.indptr = np.zeros(self.n + 1, np.int64)
        np.cumsum(cnt_k, out=self.indptr[1:])
        self.stratum = st
        self.K = K
        self.R = st.size

    def rowsum(self, w):
        if self.n == 0:
            return np.zeros(0)
        out = np.add.reduceat(w[self.ind], self.indptr[:-1])
        out[np.diff(self.indptr) == 0] = 0.0
        return out

    def hits(self, sel_rows):
        if sel_rows.size == 0:
            return np.zeros(self.R)
        starts, ends = self.indptr[sel_rows], self.indptr[sel_rows + 1]
        lens = ends - starts
        pos = np.repeat(starts - np.cumsum(np.r_[0, lens[:-1]]), lens) + np.arange(lens.sum())
        return np.bincount(self.ind[pos], minlength=self.R).astype(float)


def part_stats(p, y, train, m=5):
    """C-arm part of d02_core.fold_stats (verbatim formulas), for one row block."""
    K = p.K
    st = p.stratum
    ytr = (y == 1) & train
    c = p.rowsum(train.astype(np.float64))
    N = int(train.sum())
    cand = np.flatnonzero(c >= m)
    Nk = np.bincount(st[train], minlength=K).astype(float)
    n1k = np.bincount(st[ytr], minlength=K).astype(float)
    pik = np.where(Nk > 0, n1k / np.maximum(Nk, 1), 0.0)
    beta = np.where(Nk > 1, n1k * (Nk - n1k) / (np.maximum(Nk, 1) ** 2 * np.maximum(Nk - 1, 1)), 0.0)
    if p.n == 0:
        return cand, np.zeros(0), np.zeros(0)
    U = p.rowsum(np.where(train, ytr.astype(float) - pik[st], 0.0))
    keys = p.occ_key[train[p.ind]]
    if keys.size == 0:
        return cand, np.zeros(cand.size), c[cand] / N
    rs = np.r_[0, np.flatnonzero(np.diff(keys)) + 1]
    rl = np.diff(np.r_[rs, keys.size]).astype(float)
    rk = keys[rs]
    V = np.bincount(rk // K, weights=beta[rk % K] * rl * (Nk[rk % K] - rl), minlength=p.n)
    Vc = V[cand]
    Z = np.where(Vc > 0, (U[cand] - 0.5) / np.sqrt(np.where(Vc > 0, Vc, 1.0)), 0.0)
    return cand, Z, c[cand] / N


def expected_hits(depth, f_sel, dbar):
    """d02_core.expected_hits with an explicit depth vector."""
    if f_sel.size == 0:
        return np.zeros(depth.size)
    lf = np.log1p(-np.minimum(f_sel, 1 - 1e-9))
    return (1.0 - np.exp(np.outer(depth / dbar, lf))).sum(1)


def cv_C(parts, depth, y, seed, groups, alphas=ALPHAS14, tag_part=None):
    """Lean Arm-C cross-validated O/E burden. Returns scores {alpha: oof score}, nsel {alpha: [per fold]},
    ntag {alpha: [per fold selected rows from part index tag_part]}, folds."""
    R = y.size
    skf = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
    S = {a: np.zeros(R) for a in alphas}
    nsel = {a: [] for a in alphas}
    ntag = {a: [] for a in alphas}
    covered = np.zeros(R, int)
    folds = []
    for tr, te in skf.split(np.zeros(R), y, groups):
        assert np.intersect1d(tr, te).size == 0
        assert np.intersect1d(groups[tr], groups[te]).size == 0
        covered[te] += 1
        folds.append(te)
        train = np.zeros(R, bool)
        train[tr] = True
        dbar = float(depth[train].mean())
        st = [part_stats(p, y, train) for p in parts]
        for a in alphas:
            zt = norm.isf(a)
            h = np.zeros(R)
            fs = []
            ns = 0
            for pi, (p, (cand, Z, f)) in enumerate(zip(parts, st)):
                ok = Z > zt
                sel = cand[ok]
                h += p.hits(sel)
                fs.append(f[ok])
                ns += sel.size
                if tag_part is not None and pi == tag_part:
                    ntag[a].append(int(sel.size))
            fsel = np.concatenate(fs)
            S[a][te] = np.log((h + 0.5) / (expected_hits(depth, fsel, dbar) + 0.5))[te]
            nsel[a].append(int(ns))
    assert np.all(covered == 1)
    return S, nsel, ntag, folds


def setup(load_fam=True, load_exact=True):
    g = c11.setup(build_index=False)
    G.update(g)
    G['cells_all'] = c11.cells_for(np.ones(len(g['ids']), bool))
    G['cells_S4'] = c11.cells_for(g['keep_s4'])
    b3 = json.load(open(os.path.join(OUT, 'build_b3.json')))
    G['n_sub'] = np.array(b3['n_sub'], float)
    G['ncanon'] = np.load('/workspace/work/statistics/cache_d02/rep_ncanon.npy').astype(float)
    st = G['stratum108']
    if load_fam:
        G['fam'] = Part(np.load(os.path.join(CACHE, 'fam_indptr.npy')), np.load(os.path.join(CACHE, 'fam_indices.npy')),
                        FAM_MIN_INC, st, 108)
    if load_exact:
        G['exact'] = Part(np.load(os.path.join(core.CACHE, 'pub_indptr.npy')), np.load(os.path.join(core.CACHE, 'pub_indices.npy')),
                          EXACT_MIN_INC, st, 108)
    return G


def metrics(y, S):
    out = {}
    for a, s in S.items():
        out['%g' % a] = {'sauc_all': float(c11.sauc_cells(y, s, G['cells_all'])[0]),
                         'sauc_S4': float(c11.sauc_cells(y, s, G['cells_S4'])[0]),
                         'auc': float(core.auc(y, s))}
    return out


def perm_label(seed):
    rng = np.random.default_rng(seed)
    y = G['y_t1d']
    yp = core.within_strata_permutation(y, G['stratum108'], rng)
    assert np.array_equal(np.bincount(G['stratum108'], weights=yp, minlength=108),
                          np.bincount(G['stratum108'], weights=y, minlength=108))
    return yp, rng


def plant(yp, rng, k, rho, q0, D):
    """Feature-space planting of k synthetic dispersed families (see frozen design §6).
    Witness prob pi_i = 1 - exp(-lam_y * n_sub_i / mean(n_sub)), lam0 = -log(1-q0), lam1 = rho * lam0.
    Each witness carries ONE member drawn uniformly from D Hamming-1 variants (one wildcard position).
    Exact layer: member m is a new exact column if its incidence >= EXACT_MIN_INC.
    Family layer (sub-public rule): the family key is present in witness i iff i's member has incidence < 5;
    it is a new family column if that presence count >= FAM_MIN_INC. Other-position keys of each member have
    incidence = member incidence < 5 < FAM_MIN_INC and therefore never enter the family index.
    Assumes synthetic members do not collide with real junctions/keys."""
    R = yp.size
    d = G['n_sub']
    lam0 = -np.log(1 - q0)
    lam = np.where(yp == 1, rho * lam0, lam0)
    pi = 1 - np.exp(-lam * d / d.mean())
    fam_cols, ex_cols = [], []
    add_sub = np.zeros(R)
    add_can = np.zeros(R)
    wcount = np.zeros(R)
    info = []
    for f in range(k):
        wit = np.flatnonzero(rng.random(R) < pi)
        mem = rng.integers(0, D, wit.size)
        mc = np.bincount(mem, minlength=D)
        for m in range(D):
            r_ = wit[mem == m]
            if r_.size >= EXACT_MIN_INC:
                ex_cols.append(np.sort(r_))
        add_can[wit] += 1
        sub = mc[mem] < 5
        add_sub[wit[sub]] += 1
        wcount[wit] += 1
        fr = np.sort(wit[sub])
        if fr.size >= FAM_MIN_INC:
            fam_cols.append(fr)
        info.append({'n_wit': int(wit.size), 'n_wit_pos': int(yp[wit].sum()), 'n_fam_pres': int(fr.size),
                     'max_member_inc': int(mc.max()) if mc.size else 0,
                     'n_exact_cols_ge5': int((mc >= EXACT_MIN_INC).sum())})
    return fam_cols, ex_cols, add_sub, add_can, wcount, info
