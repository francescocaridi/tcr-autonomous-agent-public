"""D05 shared setup for executing the FROZEN D02 §4 design.

Provenance: copied from the never-verified D03 file d03_common.py (inherited file left unchanged).
Changes relative to d03_common.py (none alter the frozen design):
  1. OUT -> /workspace/work/statistics/d05_out (importing d03_common would create d03_out/ as a side effect).
  2. one_cv(): added assertions that train/test are disjoint, cover all repertoires, and that no
     pseudo-family group is split across folds (leakage guard; no effect on results).
  3. one_cv(): optionally returns test-fold label counts (bookkeeping only).
Reuses d02_core (fold_stats / select / expected_hits / auc / stratified_auc / within_strata_permutation).
All label use inside CV is on training-fold labels only (d02_core.fold_stats with `train` mask).
"""
import os, sys, csv, json, time
import numpy as np
from scipy.stats import hypergeom, norm, rankdata
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d02_core as core

SEED = 20261203
ALPHAS = (1e-3, 1e-4, 1e-5)
OUT = '/workspace/work/statistics/d05_out'
os.makedirs(OUT, exist_ok=True)
G = {}


def keyname(arm, al, typ):
    return '%s|%g|%s' % (arm, al, typ)


def rcs_basis(x, knots):
    """restricted (natural) cubic spline basis, Harrell parameterisation: [x, s_1..s_{k-2}]"""
    t = np.asarray(knots, float)
    k = t.size
    sc = (t[-1] - t[0]) ** 2
    cols = [x]
    pp = lambda u: np.maximum(u, 0) ** 3
    for j in range(k - 2):
        cols.append((pp(x - t[j]) - pp(x - t[k - 2]) * (t[k - 1] - t[j]) / (t[k - 1] - t[k - 2])
                     + pp(x - t[k - 1]) * (t[k - 2] - t[j]) / (t[k - 1] - t[k - 2])) / sc)
    return np.column_stack(cols)


def setup(build_index=True):
    ids, rows, cov, age, age_band, hla_code, stratum36 = core.load_covariates()
    y = np.array([1 if r['label_positive'].strip().lower() in ('true', '1') else 0 for r in rows])
    nrows = np.array([float(cov[i]['n_rows']) for i in ids])
    qcut = np.quantile(np.log(nrows), [1 / 3, 2 / 3])
    tert = np.digitize(np.log(nrows), qcut)
    stratum108 = stratum36 * 3 + tert
    groups, ginfo = core.pseudo_family_groups(rows)
    grp = np.array([r['study_group_description'] for r in rows])   # descriptive/stratified reporting ONLY
    # label-free masks
    frac_nefw = np.array([float(cov[i]['frac_not_endFW']) for i in ids])
    batch = (frac_nefw > 0.01).astype(float)
    keep_s4 = np.zeros(len(ids), bool)
    seen = set()
    for i, g in enumerate(groups):          # keep lowest metadata index per pseudo-family group (label-free)
        if g not in seen:
            keep_s4[i] = True
            seen.add(g)
    masks = {'all': np.ones(len(ids), bool), 'noR0': hla_code != 0, 'S4': keep_s4, 'S5': batch == 0}
    cells = {}
    for mk, m in masks.items():
        cells[mk] = [np.flatnonzero(m & (stratum108 == k)) for k in range(108)]
        cells[mk] = [c for c in cells[mk] if c.size >= 2]
    # C2 adjustment matrix (label-free)
    knots = np.quantile(age, [0.05, 0.35, 0.65, 0.95])
    A = rcs_basis(age, knots)
    sex = np.array([cov[i]['sex'] for i in ids])
    male = (sex == 'M').astype(float)
    sexmiss = (~np.isin(sex, ['M', 'F'])).astype(float)
    lrows = np.log10(nrows)
    ltemp = np.log10(np.array([float(cov[i]['templates_sum']) for i in ids]))
    hd = np.column_stack([(hla_code == k).astype(float) for k in range(1, 6)])
    carr_cols = ['DRB1_0301', 'DRB1_04risk', 'DQB1_0201', 'DQB1_0302', 'DQB1_0602', 'DR3DQ2_markers', 'DR4DQ8_markers']
    carr_raw = np.array([[cov[i][c] for c in carr_cols] for i in ids])
    carr = np.where(np.isin(carr_raw, ['0', '1']), carr_raw, '0').astype(float)
    anyna = (~np.isin(carr_raw, ['0', '1'])).any(1).astype(float)
    Xc = np.column_stack([A, male, sexmiss, lrows, ltemp, batch, hd, carr, anyna])
    sd = Xc.std(0)
    sd[sd == 0] = 1
    Xc = (Xc - Xc.mean(0)) / sd
    Xadj = np.column_stack([np.ones(len(ids)), Xc])
    G.update(dict(ids=ids, rows=rows, cov=cov, y=y, age=age, age_band=age_band, hla_code=hla_code,
                  stratum108=stratum108, tert=tert, depth_cut=np.exp(qcut).tolist(), groups=groups, ginfo=ginfo,
                  grp=grp, batch=batch, masks=masks, cells=cells, Xadj=Xadj, age_knots=knots.tolist(),
                  carr=carr, carr_raw=carr_raw, carr_cols=carr_cols, nrows=nrows))
    if build_index:
        G['ix'] = core.Index(stratum108, 108, min_global_inc=5)
    return G


def fold_stats_M(ix, y, train, m=5):
    """Fisher-only part of d02_core.fold_stats (identical code), for the Arm-M-only unrestricted null."""
    ytr = (y == 1) & train
    c = ix.rowsum(train.astype(np.float64))
    a = ix.rowsum(ytr.astype(np.float64))
    N, Kp = int(train.sum()), int(ytr.sum())
    cand = np.flatnonzero(c >= m)
    ca, aa = c[cand].astype(np.int64), a[cand].astype(np.int64)
    key = ca * (Kp + 1) + aa
    uk, inv = np.unique(key, return_inverse=True)
    p = hypergeom.sf(uk % (Kp + 1) - 1, N, Kp, uk // (Kp + 1))[inv]
    return {'cand': cand, 'p': p, 'f': c[cand] / N, 'dbar': float(ix.ncanon[train].mean()),
            'enriched': (aa / np.maximum(ca, 1)) > (Kp / N)}


def one_cv(y, seed, arms='MC', keep_sel=False, ix=None, fold_info=False):
    ix = G['ix'] if ix is None else ix
    R = y.size
    skf = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
    S, nsel, sels = {}, {}, {}
    for arm in arms:
        for al in ALPHAS:
            for typ in ('oe', 'raw'):
                S[keyname(arm, al, typ)] = np.zeros(R)
            nsel[keyname(arm, al, 'oe')] = []
            sels[keyname(arm, al, 'oe')] = []
    folds = []
    finfo = []
    covered = np.zeros(R, int)
    for tr, te in skf.split(np.zeros(R), y, G['groups']):
        # leakage guards
        assert np.intersect1d(tr, te).size == 0
        assert np.intersect1d(G['groups'][tr], G['groups'][te]).size == 0
        covered[te] += 1
        train = np.zeros(R, bool)
        train[tr] = True
        folds.append(te)
        finfo.append({'n_test': int(te.size), 'n_test_pos': int(y[te].sum())})
        fs = core.fold_stats(ix, y, train, m=5) if 'C' in arms else fold_stats_M(ix, y, train, m=5)
        for arm in arms:
            for al in ALPHAS:
                sel, f = core.select(fs, arm, al)
                h = ix.hits(sel)
                S[keyname(arm, al, 'raw')][te] = np.log1p(h[te])
                S[keyname(arm, al, 'oe')][te] = np.log((h + 0.5) / (core.expected_hits(ix, f, fs['dbar']) + 0.5))[te]
                nsel[keyname(arm, al, 'oe')].append(int(sel.size))
                if keep_sel:
                    sels[keyname(arm, al, 'oe')].append(sel.astype(np.int64))
    assert np.all(covered == 1)
    if fold_info:
        return S, nsel, (sels if keep_sel else None), folds, finfo
    return S, nsel, (sels if keep_sel else None), folds


def sauc_cells(y, s, cells):
    num, den = 0.0, 0.0
    for c in cells:
        yk = y[c]
        n1 = int(yk.sum())
        n0 = yk.size - n1
        if n1 == 0 or n0 == 0:
            continue
        r = rankdata(s[c])
        num += r[yk == 1].sum() - n1 * (n1 + 1) / 2
        den += n1 * n0
    return num / den if den > 0 else float('nan'), den


def logit_fit(X, y, iters=100):
    b = np.zeros(X.shape[1])
    for _ in range(iters):
        eta = X @ b
        p = 1 / (1 + np.exp(-eta))
        W = p * (1 - p)
        H = (X * W[:, None]).T @ X + 1e-8 * np.eye(X.shape[1])
        g = X.T @ (y - p)
        step = np.linalg.solve(H, g)
        b += step
        if np.max(np.abs(step)) < 1e-10:
            break
    eta = X @ b
    ll = float(np.sum(y * eta - np.logaddexp(0, eta)))
    return b, ll, H


def c2_stats(y, svec, ll0=None):
    X0 = G['Xadj']
    if ll0 is None:
        ll0 = logit_fit(X0, y)[1]
    z = (svec - svec.mean()) / svec.std() if svec.std() > 0 else np.zeros_like(svec)
    X1 = np.column_stack([X0, z])
    b, ll1, H = logit_fit(X1, y)
    se = float(np.sqrt(np.linalg.inv(H)[-1, -1]))
    lrt = max(2 * (ll1 - ll0), 0.0)
    return {'beta': float(b[-1]), 'se': se, 'OR_perSD': float(np.exp(b[-1])),
            'OR_lo': float(np.exp(b[-1] - 1.959964 * se)), 'OR_hi': float(np.exp(b[-1] + 1.959964 * se)),
            'LRT': float(lrt), 'signed_root': float(np.sign(b[-1]) * np.sqrt(lrt))}, ll0


def metrics(y, S, c2_keys=None):
    grp = G['grp']
    out = {}
    ll0 = None
    for k, s in S.items():
        d = {'auc': float(core.auc(y, s))}
        for mk in ('all', 'noR0', 'S4', 'S5'):
            d['sauc_' + mk] = float(sauc_cells(y, s, G['cells'][mk])[0])
        for gname in ('CTRL', 'FDR', 'SDR'):
            m = (y == 1) | ((y == 0) & (grp == gname))
            d['auc_' + gname] = float(core.auc(y[m], s[m]))
            d['sauc_' + gname] = float(core.stratified_auc(y[m], s[m], G['stratum108'][m])[0])
        if c2_keys is not None and k in c2_keys:
            d['c2'], ll0 = c2_stats(y.astype(float), s, ll0)
        out[k] = d
    return out
