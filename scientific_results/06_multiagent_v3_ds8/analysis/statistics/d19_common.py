"""D19 cycle-4 shared machinery. Imports inherited d14/d11/d02 modules READ-ONLY (never edited).

Engine (family representation, cycle-3 index: sub-public 1-wildcard keys, global incidence >= 12):
  * 5 fixed label-free CV folds (d14_fast.fixed_folds(0)) + one GLOBAL pseudo-fold (train = all 908; no test set).
  * Per label, one pass computes U, V of the continuity-corrected 108-cell CMH (formulas copied verbatim from
    d14_fast.BatchInstrument.fold_Z) for every candidate row and fold, from which:
      - the cycle-3 production score (select Z > isf(1e-4), O/E burden, depth n_sub)  [verified == d14_fast.run]
      - diagnostic arms (no continuity correction; unstratified CMH; oracle selection arms)
      - candidate cycle-4 statistics:
          K1-K4  global within-cell tail statistics on the depth/architecture-adjusted score Z' (all 908):
                 U'_j = sum_i r_i (x_ij - e_ij),  r_i = y_i - pi_cell(i),  e_ij = 1 - (1 - c_j/N)^(m_i/mean m),
                 m_i = number of indexed families present in repertoire i (label-free family richness),
                 Z'_j = (U'_j - 0.5)/sqrt(V_j)   (V_j = 108-cell CMH variance; continuity correction kept)
                 K1 = #{Z' > isf(1e-4)}, K2 = #{Z' > isf(1e-5)}, K3 = #{Z' > isf(1e-6)}, K4 = sum (Z' - isf(1e-4))_+
          K1u-K4u the same on the unadjusted global Z
          K5     CV Z-weighted O/E burden: rows with training Z > isf(1e-3), weight Z - isf(1e-3), within-cell sAUC.
  * All statistics are evaluated against a within-108-cell permutation null of the same statistic.
Planting: plant19 = d14_common.plant for 'star' (cycle-3 model, unchanged), plus off-model shapes ('multi2': members
vary at two positions -> family split over 8 single-position keys; 'hub': one hub member takes hub_share of
witnesses). No real-T1D readout anywhere in this module: the T1D label enters only through d14_common.perm_label.
"""
import os, sys, json, time, hashlib
import numpy as np
import scipy.sparse as sp
from scipy.stats import norm
sys.path.insert(0, '/workspace/work/statistics')
import d14_common as cm
import d14_fast as fz
import d11_common as c11

SEED19 = 20261219
OUT = '/workspace/work/statistics/d19_out'
os.makedirs(OUT, exist_ok=True)
T3 = float(norm.isf(1e-3))
T4 = float(norm.isf(1e-4))
T5 = float(norm.isf(1e-5))
T6 = float(norm.isf(1e-6))
E = {}


def sha256(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def sauc(y, s, cells=None):
    return float(c11.sauc_cells(y, s, cm.G['cells_all'] if cells is None else cells)[0])


# ------------------------------------------------------------------ verbatim-formula CMH pieces
def fold_UV(BI, fi, Y):
    """Same arithmetic as d14_fast.BatchInstrument.fold_Z, returning U, V, Z for candidate rows."""
    F = BI.F[fi]
    tr = F['train']
    Ytr = Y * tr[:, None]
    Nk = F['Nk']
    n1k = np.stack([np.bincount(BI.st[tr], weights=Ytr[tr, l], minlength=BI.K) for l in range(Y.shape[1])], 1)
    pik = np.where(Nk[:, None] > 0, n1k / np.maximum(Nk, 1)[:, None], 0.0)
    beta = np.where(Nk[:, None] > 1, n1k * (Nk[:, None] - n1k) /
                    (np.maximum(Nk, 1) ** 2 * np.maximum(Nk - 1, 1))[:, None], 0.0)
    U = BI.A @ ((Ytr - pik[BI.st]) * tr[:, None])
    Csq = sp.csr_matrix((F['cjk'].astype(np.float64) ** 2, BI.s_indices, BI.s_indptr), shape=(BI.part.n, BI.K))
    V = BI.A @ ((beta * Nk[:, None])[BI.st] * tr[:, None]) - Csq @ beta
    del Csq
    U = U[F['cand']]
    V = V[F['cand']]
    with np.errstate(invalid='ignore', divide='ignore'):
        Z = np.where(V > 1e-9, (U - 0.5) / np.sqrt(np.where(V > 1e-9, V, 1.0)), 0.0)
    return U, V, Z, pik


def zfrom(U, V, cc=0.5):
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(V > 1e-9, (U - cc) / np.sqrt(np.where(V > 1e-9, V, 1.0)), 0.0)


def part_UV(p, y, train, m=5):
    """d14_common.part_stats arithmetic returning U, V for candidate rows (Z via part_stats for production)."""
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
        z = np.zeros(0)
        return cand, z, z, c
    U = p.rowsum(np.where(train, ytr.astype(float) - pik[st], 0.0))
    V = np.zeros(p.n)
    for j in range(p.n):                       # planted parts are tiny (<= a few hundred columns)
        r = p.ind[p.indptr[j]:p.indptr[j + 1]]
        r = r[train[r]]
        if r.size:
            ck = np.bincount(st[r], minlength=K).astype(float)
            V[j] = float(np.sum(beta * ck * (Nk - ck)))
    return cand, U[cand], V[cand], c


def unstrat_Z(c, a, N, n1):
    """Unstratified (one-stratum) continuity-corrected CMH Z from training counts c, positive counts a."""
    pi = n1 / N
    Vu = c * (N - c) * n1 * (N - n1) / (N ** 2 * max(N - 1, 1))
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(Vu > 1e-9, (a - pi * c - 0.5) / np.sqrt(np.where(Vu > 1e-9, Vu, 1.0)), 0.0)


def whits(part, rows, w):
    if rows.size == 0:
        return np.zeros(part.R)
    starts, ends = part.indptr[rows], part.indptr[rows + 1]
    lens = ends - starts
    pos = np.repeat(starts - np.cumsum(np.r_[0, lens[:-1]]), lens) + np.arange(lens.sum())
    return np.bincount(part.ind[pos], weights=np.repeat(w, lens), minlength=part.R)


def oe(h, d, f, dbar):
    return np.log((h + 0.5) / (cm.expected_hits(d, f, dbar) + 0.5))


def woe(h, d, f, w, dbar):
    if f.size == 0:
        return np.log((h + 0.5) / 0.5)
    lf = np.log1p(-np.minimum(f, 1 - 1e-9))
    Ew = (1.0 - np.exp(np.outer(d / dbar, lf))) @ w
    return np.log((h + 0.5) / (Ew + 0.5))


# ------------------------------------------------------------------ engine
def build_engine(load_exact=False, release=True):
    G = cm.setup(load_fam=True, load_exact=load_exact)
    folds = fz.fixed_folds(0)
    fam = G['fam']
    m = np.bincount(fam.ind, minlength=fam.R).astype(float)          # label-free family richness
    BI = fz.BatchInstrument(fam, G['n_sub'], list(folds) + [np.zeros(0, np.int64)], release=release)
    Fg = BI.F[5]
    cg = np.rint(Fg['f'] * Fg['N']).astype(np.int64)                 # global incidence of candidate rows
    cu, cinv = np.unique(cg, return_inverse=True)
    u = m / m.mean()
    Eu = 1.0 - np.exp(np.outer(np.log1p(-np.minimum(cu / Fg['N'], 1 - 1e-9)), u))   # (n_unique_c x R) label-free
    E.update(dict(G=G, folds=folds, BI=BI, m=m, u=u, cinv=cinv, Eu=Eu))
    if load_exact:
        E['BX'] = fz.BatchInstrument(G['exact'], G['ncanon'], folds, release=True)
    return E


def g_adjust(c_counts, r, N):
    """sum_i r_i e_i(c) for arbitrary integer counts c (planted columns)."""
    if c_counts.size == 0:
        return np.zeros(0)
    e = 1.0 - np.exp(np.outer(np.log1p(-np.minimum(c_counts / N, 1 - 1e-9)), E['u']))
    return e @ r


def tailstats(Z):
    return {'K1': int(np.sum(Z > T4)), 'K2': int(np.sum(Z > T5)), 'K3': int(np.sum(Z > T6)),
            'K4': float(np.sum(np.clip(Z - T4, 0, None)))}


def run_labels(Y, extras=None, dsub=None, diag=True):
    """Y: R x nl labels (within-cell permutations of T1D, possibly with planted families in `extras`).
    Returns a list of per-label result dicts. No real-T1D label is ever passed here by the D19 runners."""
    G, BI = E['G'], E['BI']
    fam = BI.part
    R, nl = Y.shape
    Yf = Y.astype(np.float64)
    res = [{'prod': np.zeros(R), 'K5': np.zeros(R), 'O_all': np.zeros(R), 'O_sel': np.zeros(R), 'O_all_null': np.zeros(R),
            'nsel': [], 'nsel_planted': [], 'nsel_nocc': [], 'nsel_unstr': [], 'pz': []} for _ in range(nl)]
    for fi in range(6):
        F = BI.F[fi]
        tr = F['train']
        U, V, Z, pik = fold_UV(BI, fi, Yf)
        if diag:
            a_all = BI.A @ (Yf * tr[:, None])
            a = a_all[F['cand']]
            del a_all
            cnt = np.rint(F['f'] * F['N'])
        for l in range(nl):
            y = Y[:, l].astype(int)
            X = extras[l] if extras is not None else None
            hasx = X is not None and X.n > 0
            d = G['n_sub'] if dsub is None else dsub[l]
            if hasx:
                cx, Zx, fx = cm.part_stats(X, y, tr)
                if diag:
                    cxu, Ux, Vx, ccount = part_UV(X, y, tr)
                    assert np.array_equal(cxu, cx)
            if fi < 5:
                te = F['te']
                dbar = float(d[tr].mean())
                ok = Z[:, l] > T4
                sel = F['cand'][ok]
                h = fam.hits(sel)
                fs = F['f'][ok]
                if hasx:
                    okx = Zx > T4
                    h = h + X.hits(cx[okx])
                    fs_all = np.concatenate([fs, fx[okx]])
                else:
                    okx = np.zeros(0, bool)
                    fs_all = fs
                res[l]['prod'][te] = oe(h, d, fs_all, dbar)[te]
                res[l]['nsel'].append(int(ok.sum() + okx.sum()))
                res[l]['nsel_planted'].append(int(okx.sum()))
                # K5: Z-weighted burden over rows with Z > T3
                ok3 = Z[:, l] > T3
                w = Z[ok3, l] - T3
                hw = whits(fam, F['cand'][ok3], w)
                fw, ww = F['f'][ok3], w
                if hasx:
                    ok3x = Zx > T3
                    hw = hw + whits(X, cx[ok3x], Zx[ok3x] - T3)
                    fw = np.concatenate([fw, fx[ok3x]])
                    ww = np.concatenate([ww, Zx[ok3x] - T3])
                res[l]['K5'][te] = woe(hw, d, fw, ww, dbar)[te]
                if diag:
                    res[l]['nsel_nocc'].append(int(np.sum(zfrom(U[:, l], V[:, l], 0.0) > T4)))
                    n1 = float(y[tr].sum())
                    res[l]['nsel_unstr'].append(int(np.sum(unstrat_Z(cnt, a[:, l], F['N'], n1) > T4)))
                    if hasx:
                        Nt = int(tr.sum())
                        allr = np.arange(X.n)
                        fxa = X.rowsum(tr.astype(np.float64)) / Nt
                        hxa = X.hits(allr)
                        res[l]['O_all'][te] = oe(hxa, d, fxa, dbar)[te]
                        res[l]['O_sel'][te] = oe(X.hits(cx[okx]), d, fx[okx], dbar)[te]
                        res[l]['O_all_null'][te] = oe(hxa + fam.hits(sel), d, np.concatenate([fxa, fs]), dbar)[te]
                        ax = X.rowsum(((y == 1) & tr).astype(np.float64))[cx]
                        res[l]['pz'].append({'fold': fi, 'Zcc': np.round(Zx, 3).tolist(),
                                             'Znocc': np.round(zfrom(Ux, Vx, 0.0), 3).tolist(),
                                             'Zunstr': np.round(unstrat_Z(ccount[cx], ax, Nt, n1), 3).tolist(),
                                             'c': ccount[cx].astype(int).tolist(), 'a': ax.astype(int).tolist(),
                                             'n_cols': int(X.n)})
            else:
                # GLOBAL pseudo-fold: depth/architecture-adjusted within-cell score on all 908
                N = F['N']
                r = y - pik[G['stratum108'], l]
                g = E['Eu'] @ r
                Zadj = zfrom(U[:, l] - g[E['cinv']], V[:, l])
                Zg = Z[:, l]
                if hasx:
                    cxu, Ux, Vx, ccount = part_UV(X, y, tr)
                    gx = g_adjust(ccount[cxu], r, N)
                    Zxa = zfrom(Ux - gx, Vx)
                    Zadj_all = np.concatenate([Zadj, Zxa])
                    Zg_all = np.concatenate([Zg, Zx])
                else:
                    Zadj_all, Zg_all = Zadj, Zg
                res[l]['glob_adj'] = tailstats(Zadj_all)
                res[l]['glob_unadj'] = tailstats(Zg_all)
                if diag:
                    res[l]['glob_nocc_K1'] = int(np.sum(zfrom(U[:, l], V[:, l], 0.0) > T4))
                    n1 = float(y.sum())
                    res[l]['glob_unstr_K1'] = int(np.sum(unstrat_Z(cnt, a[:, l], N, n1) > T4))
                    if hasx:
                        ax = X.rowsum((y == 1).astype(np.float64))[cxu]
                        res[l]['pz_glob'] = {'Zcc': np.round(Zx, 3).tolist(), 'Zadj': np.round(Zxa, 3).tolist(),
                                             'Zunstr': np.round(unstrat_Z(ccount[cxu], ax, N, n1), 3).tolist()}
        del U, V, Z
    out = []
    for l in range(nl):
        y = Y[:, l].astype(int)
        rr = res[l]
        o = {'prod_sauc': sauc(y, rr['prod']), 'K5_sauc': sauc(y, rr['K5']), 'glob_adj': rr['glob_adj'],
             'glob_unadj': rr['glob_unadj'], 'nsel': rr['nsel'], 'nsel_planted': rr['nsel_planted']}
        if diag:
            o.update({'nsel_nocc': rr['nsel_nocc'], 'nsel_unstr': rr['nsel_unstr'],
                      'glob_nocc_K1': rr['glob_nocc_K1'], 'glob_unstr_K1': rr['glob_unstr_K1']})
            if extras is not None and extras[l] is not None and extras[l].n > 0:
                o.update({'O_all_sauc': sauc(y, rr['O_all']), 'O_sel_sauc': sauc(y, rr['O_sel']),
                          'O_all_null_sauc': sauc(y, rr['O_all_null']), 'pz': rr['pz'], 'pz_glob': rr.get('pz_glob')})
        o['_prod_score'] = rr['prod']
        out.append(o)
    return out


# ------------------------------------------------------------------ planting (cycle-3 model + off-model shapes)
def plant19(yp, rng, k, rho, q0, D, shape='star', hub_share=0.5):
    if shape == 'star':
        return cm.plant(yp, rng, k, rho, q0, D)
    G = cm.G
    R = yp.size
    d = G['n_sub']
    lam0 = -np.log(1 - q0)
    lam = np.where(yp == 1, rho * lam0, lam0)
    pi = 1 - np.exp(-lam * d / d.mean())
    fam_cols, ex_cols = [], []
    add_sub, add_can, wcount = np.zeros(R), np.zeros(R), np.zeros(R)
    info = []
    for f in range(k):
        wit = np.flatnonzero(rng.random(R) < pi)
        if shape == 'hub':
            mem = np.where(rng.random(wit.size) < hub_share, 0, 1 + rng.integers(0, D - 1, wit.size))
        else:
            mem = rng.integers(0, D, wit.size)
        mc = np.bincount(mem, minlength=D)
        for mm in range(D):
            r_ = wit[mem == mm]
            if r_.size >= cm.EXACT_MIN_INC:
                ex_cols.append(np.sort(r_))
        add_can[wit] += 1
        sub = mc[mem] < 5
        add_sub[wit[sub]] += 1
        wcount[wit] += 1
        npres = []
        if shape == 'multi2':                 # D = q*q members (a, b); keys: wildcard p1 (fixed b), wildcard p2 (fixed a)
            q = int(round(np.sqrt(D)))
            a_, b_ = mem // q, mem % q
            for grp in (b_, a_):
                for v in range(q):
                    fr = np.sort(wit[sub & (grp == v)])
                    npres.append(fr.size)
                    if fr.size >= cm.FAM_MIN_INC:
                        fam_cols.append(fr)
        else:
            fr = np.sort(wit[sub])
            npres.append(fr.size)
            if fr.size >= cm.FAM_MIN_INC:
                fam_cols.append(fr)
        info.append({'n_wit': int(wit.size), 'n_wit_pos': int(yp[wit].sum()), 'n_fam_pres': int(max(npres)),
                     'max_member_inc': int(mc.max()) if mc.size else 0, 'n_exact_cols_ge5': int((mc >= cm.EXACT_MIN_INC).sum())})
    return fam_cols, ex_cols, add_sub, add_can, wcount, info
