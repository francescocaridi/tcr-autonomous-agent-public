"""Core pipeline functions (D02 feasibility; intended for reuse in the frozen primary analysis).

Representation: binary presence of canonical junction_aa (64-bit hash) per repertoire.
Index: CSR over public sequences (global incidence >= MIN_GLOBAL_INC; label-blind superset of
the fold-wise candidate set because candidates require training incidence >= m >= MIN_GLOBAL_INC).

Arm M (marginal): one-sided Fisher exact test (T1D enrichment) on training repertoires.
Arm C (conditional): one-sided Cochran-Mantel-Haenszel score test with continuity correction,
strata = age band x HLA risk stratum, on training repertoires.
Score for any repertoire: log((hits + 0.5) / n_canonical), hits = number of selected clonotypes present.
All label-dependent steps use training-fold labels only.
"""
import os, csv
import numpy as np
from scipy.stats import hypergeom, norm, rankdata

WORK = '/workspace/work/statistics'
CACHE = os.path.join(WORK, 'cache_d02')
OUT = os.path.join(WORK, 'd02_out')
META = '/workspace/data/ds8/metadata.csv'
AGE_BREAKS = [12, 16, 20, 30, 45]
HLA_LEVELS = ['R0', 'R1_DR3/DR4', 'R2_DR4-DQ8', 'R3_DR3-DQ2', 'R4_other', 'R5_DQB1*06:02']


def load_covariates():
    rows = list(csv.DictReader(open(META, newline='')))
    cov = {r['repertoire_id']: r for r in csv.DictReader(open(os.path.join(OUT, 'covariates.tsv'), newline=''), delimiter='\t')}
    ids = [r['repertoire_id'] for r in rows]
    age = np.array([float(cov[i]['age']) for i in ids])
    hs = []
    for i in ids:
        s = cov[i]['risk_stratum']
        hs.append('R0' if s.startswith('R0') else s)
    hla_code = np.array([HLA_LEVELS.index(s) for s in hs])
    age_band = np.digitize(age, AGE_BREAKS)
    stratum = age_band * len(HLA_LEVELS) + hla_code
    return ids, rows, cov, age, age_band, hla_code, stratum


def pseudo_family_groups(rows, z_thresh=6.0):
    """Label-free grouping: union of (a) identical complete 11-locus HLA genotypes and
    (b) repertoire pairs with extreme excess sharing of rare (incidence 2..5) clonotypes."""
    R = len(rows)
    parent = list(range(R))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    LOCI = ['A', 'B', 'C', 'DPA1', 'DPB1', 'DQA1', 'DQB1', 'DRB1', 'DRB3', 'DRB4', 'DRB5']
    sig = {}
    for i, r in enumerate(rows):
        vals = [r[L] for L in LOCI]
        if any(v == '' or 'NA' in v for v in vals):
            continue
        sig.setdefault(tuple(tuple(sorted(v.split(';'))) for v in vals), []).append(i)
    n_hla = 0
    for v in sig.values():
        for k in v[1:]:
            union(v[0], k)
            n_hla += 1
    M = np.load(os.path.join(OUT, 'rare_sharing_counts_inc2to5.npy'))
    deg = M.sum(1).astype(float)
    E = np.outer(deg, deg) / deg.sum()
    iu = np.triu_indices(R, 1)
    lo = np.log(M[iu] / E[iu])
    z = (lo - np.median(lo)) / (np.median(np.abs(lo - np.median(lo))) * 1.4826)
    flagged = np.flatnonzero(z > z_thresh)
    for t in flagged:
        union(int(iu[0][t]), int(iu[1][t]))
    roots = np.array([find(i) for i in range(R)])
    _, g = np.unique(roots, return_inverse=True)
    return g, {'n_hla_identical_links': n_hla, 'n_rare_sharing_links': int(flagged.size),
               'n_groups': int(g.max() + 1), 'n_multi_member_groups': int(np.sum(np.bincount(g) > 1))}


class Index:
    def __init__(self, stratum, n_strata, min_global_inc=5):
        indptr = np.load(os.path.join(CACHE, 'pub_indptr.npy'))
        indices = np.load(os.path.join(CACHE, 'pub_indices.npy'))
        self.ncanon = np.load(os.path.join(CACHE, 'rep_ncanon.npy')).astype(float)
        self.R = self.ncanon.size
        cnt = np.diff(indptr)
        keep = cnt >= min_global_inc
        self.row_ids = np.flatnonzero(keep)               # map to pub_hash rows
        occ_keep = np.repeat(keep, cnt)
        ind = indices[occ_keep]
        cnt_k = cnt[keep]
        self.n = cnt_k.size
        occ_row = np.repeat(np.arange(self.n, dtype=np.int32), cnt_k)
        # reorder occurrences within each row by stratum so (row, stratum) runs are contiguous
        st = np.asarray(stratum, dtype=np.int32)
        order = np.lexsort((ind, st[ind], occ_row))
        self.ind = ind[order].astype(np.int32)
        self.occ_row = occ_row[order]
        self.occ_key = self.occ_row.astype(np.int64) * n_strata + st[self.ind]
        self.indptr = np.zeros(self.n + 1, np.int64)
        np.cumsum(cnt_k, out=self.indptr[1:])
        self.stratum = st
        self.K = n_strata

    def rowsum(self, w):
        """sum of per-repertoire weight w over occurrences in each row"""
        return np.add.reduceat(w[self.ind], self.indptr[:-1])

    def hits(self, sel_rows):
        """per-repertoire count of selected rows present"""
        if sel_rows.size == 0:
            return np.zeros(self.R)
        starts, ends = self.indptr[sel_rows], self.indptr[sel_rows + 1]
        lens = ends - starts
        pos = np.repeat(starts - np.cumsum(np.r_[0, lens[:-1]]), lens) + np.arange(lens.sum())
        return np.bincount(self.ind[pos], minlength=self.R).astype(float)


def fisher_select(ix, y, train, m=5, alpha=1e-4):
    w_tr = train.astype(np.float64)
    w_pos = (train & (y == 1)).astype(np.float64)
    c = ix.rowsum(w_tr)
    a = ix.rowsum(w_pos)
    N, K = int(train.sum()), int((train & (y == 1)).sum())
    cand = np.flatnonzero(c >= m)
    ca, aa = c[cand].astype(np.int64), a[cand].astype(np.int64)
    key = ca * (K + 1) + aa
    uk, inv = np.unique(key, return_inverse=True)
    uc, ua = uk // (K + 1), uk % (K + 1)
    up = hypergeom.sf(ua - 1, N, K, uc)
    p = up[inv]
    sel = cand[p < alpha]
    return sel, {'n_cand': int(cand.size), 'n_sel': int(sel.size), 'n_unique_tables': int(uk.size)}


def cmh_select(ix, y, train, m=5, alpha=1e-4):
    K = ix.K
    st = ix.stratum
    ytr = (y == 1) & train
    Nk = np.bincount(st[train], minlength=K).astype(float)
    n1k = np.bincount(st[ytr], minlength=K).astype(float)
    n0k = Nk - n1k
    with np.errstate(divide='ignore', invalid='ignore'):
        pik = np.where(Nk > 0, n1k / Nk, 0.0)
        beta = np.where(Nk > 1, n1k * n0k / (Nk ** 2 * (Nk - 1)), 0.0)
    c = ix.rowsum(train.astype(np.float64))
    cand_mask = c >= m
    # U_j = sum_i x_ij (y_i - pi_k(i)) over training repertoires
    wU = np.where(train, (y == 1).astype(float) - pik[st], 0.0)
    U = ix.rowsum(wU)
    # V_j = sum_k beta_k c_jk (N_k - c_jk): need per-(row, stratum) training counts c_jk (contiguous runs)
    occ_tr = train[ix.ind]
    keys = ix.occ_key[occ_tr]
    brk = np.flatnonzero(np.diff(keys)) + 1
    run_start = np.r_[0, brk]
    run_len = np.diff(np.r_[run_start, keys.size]).astype(float)
    run_key = keys[run_start]
    run_row = run_key // K
    run_k = run_key % K
    contrib = beta[run_k] * run_len * (Nk[run_k] - run_len)
    V = np.bincount(run_row, weights=contrib, minlength=ix.n)
    with np.errstate(divide='ignore', invalid='ignore'):
        Z = np.where(V > 0, (U - 0.5) / np.sqrt(V), 0.0)
    zt = norm.isf(alpha)
    sel = np.flatnonzero(cand_mask & (Z > zt))
    return sel, {'n_cand': int(cand_mask.sum()), 'n_sel': int(sel.size), 'z_thresh': float(zt)}


def score(ix, sel):
    return np.log((ix.hits(sel) + 0.5) / ix.ncanon)


# ---------------- v2: compute statistics once per fold, threshold at several alphas
def fold_stats(ix, y, train, m=5):
    """Return candidate rows, one-sided Fisher p (marginal) and continuity-corrected one-sided
    CMH Z (strata = ix.stratum), training incidence fraction; training labels only."""
    K = ix.K
    st = ix.stratum
    ytr = (y == 1) & train
    c = ix.rowsum(train.astype(np.float64))
    a = ix.rowsum(ytr.astype(np.float64))
    N, Kp = int(train.sum()), int(ytr.sum())
    cand = np.flatnonzero(c >= m)
    ca, aa = c[cand].astype(np.int64), a[cand].astype(np.int64)
    key = ca * (Kp + 1) + aa
    uk, inv = np.unique(key, return_inverse=True)
    p = hypergeom.sf(uk % (Kp + 1) - 1, N, Kp, uk // (Kp + 1))[inv]
    Nk = np.bincount(st[train], minlength=K).astype(float)
    n1k = np.bincount(st[ytr], minlength=K).astype(float)
    pik = np.where(Nk > 0, n1k / np.maximum(Nk, 1), 0.0)
    beta = np.where(Nk > 1, n1k * (Nk - n1k) / (np.maximum(Nk, 1) ** 2 * np.maximum(Nk - 1, 1)), 0.0)
    U = ix.rowsum(np.where(train, ytr.astype(float) - pik[st], 0.0))
    keys = ix.occ_key[train[ix.ind]]
    rs = np.r_[0, np.flatnonzero(np.diff(keys)) + 1]
    rl = np.diff(np.r_[rs, keys.size]).astype(float)
    rk = keys[rs]
    V = np.bincount(rk // K, weights=beta[rk % K] * rl * (Nk[rk % K] - rl), minlength=ix.n)
    Vc = V[cand]
    Z = np.where(Vc > 0, (U[cand] - 0.5) / np.sqrt(np.where(Vc > 0, Vc, 1.0)), 0.0)
    return {'cand': cand, 'p': p, 'Z': Z, 'f': c[cand] / N, 'dbar': float(ix.ncanon[train].mean()),
            'enriched': (aa / np.maximum(ca, 1)) > (Kp / N)}


def select(fs, arm, alpha):
    if arm == 'M':
        ok = (fs['p'] < alpha) & fs['enriched']
    else:
        ok = fs['Z'] > norm.isf(alpha)
    return fs['cand'][ok], fs['f'][ok]


def expected_hits(ix, f_sel, dbar):
    """label-free depth expectation: sum_j 1-(1-f_j)^(d_i/dbar), f_j = training incidence fraction"""
    if f_sel.size == 0:
        return np.zeros(ix.R)
    lf = np.log1p(-np.minimum(f_sel, 1 - 1e-9))
    return (1.0 - np.exp(np.outer(ix.ncanon / dbar, lf))).sum(1)


def score_oe(ix, sel, f_sel, dbar):
    """depth-calibrated burden: log((hits+0.5)/(expected+0.5))"""
    return np.log((ix.hits(sel) + 0.5) / (expected_hits(ix, f_sel, dbar) + 0.5))


def auc(y, s):
    y = np.asarray(y)
    r = rankdata(s)
    n1, n0 = (y == 1).sum(), (y == 0).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def stratified_auc(y, s, strata):
    """P(score_pos > score_neg) over positive-negative pairs within the same stratum (ties 1/2)."""
    num, den = 0.0, 0.0
    for k in np.unique(strata):
        m = strata == k
        yk, sk = y[m], s[m]
        n1, n0 = (yk == 1).sum(), (yk == 0).sum()
        if n1 == 0 or n0 == 0:
            continue
        r = rankdata(sk)
        num += r[yk == 1].sum() - n1 * (n1 + 1) / 2
        den += n1 * n0
    return num / den if den > 0 else np.nan, den


def within_strata_permutation(y, strata, rng):
    yp = y.copy()
    for k in np.unique(strata):
        idx = np.flatnonzero(strata == k)
        yp[idx] = y[rng.permutation(idx)]
    return yp
