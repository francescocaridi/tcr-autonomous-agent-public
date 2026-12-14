"""D10 shared setup (cycle-1 addendum, cycle-2 HLA assay-sensitivity control, cycle-3 feasibility).

Provenance: setup()/one_cv logic copied from d05_common.py (inherited file NOT imported here, so nothing is
written into d05_out/). Reuses d02_core (fold_stats / select / expected_hits / auc / Index), which has no side
effects. Output directory: /workspace/work/statistics/d10_out.

Generalisation used for Part B: one_cv_target(t, det, seed, arms) runs the IDENTICAL cycle-1 machinery
(canonical junction_aa presence, training incidence >= 5, one-sided Fisher (Arm M) / continuity-corrected
one-sided CMH over the 108 cycle-1 cells (Arm C), O/E depth-calibrated burden, StratifiedGroupKFold(5) with
pseudo-family groups) for an arbitrary binary target t. Repertoires with det == False (undetermined target)
are kept in the CV partition (stratified as a third class) but are EXCLUDED from every training-fold
statistic and from every evaluation metric. With det all True and strat = t, one_cv_target reproduces
d05_common.one_cv exactly (checked in d10_check.py on synthetic labels).
"""
import os, sys, csv, json, time, hashlib
import numpy as np
from scipy.stats import hypergeom, rankdata
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d02_core as core

SEED = 20261203
ALPHAS = (1e-3, 1e-4, 1e-5)
OUT = '/workspace/work/statistics/d10_out'
os.makedirs(OUT, exist_ok=True)
G = {}


def sha256(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def keyname(arm, al, typ):
    return '%s|%g|%s' % (arm, al, typ)


def setup(build_index=True):
    ids, rows, cov, age, age_band, hla_code, stratum36 = core.load_covariates()
    y_t1d = np.array([1 if r['label_positive'].strip().lower() in ('true', '1') else 0 for r in rows])
    nrows = np.array([float(cov[i]['n_rows']) for i in ids])
    qcut = np.quantile(np.log(nrows), [1 / 3, 2 / 3])
    tert = np.digitize(np.log(nrows), qcut)
    stratum108 = stratum36 * 3 + tert
    groups, ginfo = core.pseudo_family_groups(rows)
    grp = np.array([r['study_group_description'] for r in rows])   # descriptive ONLY; never a feature
    frac_nefw = np.array([float(cov[i]['frac_not_endFW']) for i in ids])
    batch = (frac_nefw > 0.01).astype(float)
    keep_s4 = np.zeros(len(ids), bool)
    seen = set()
    for i, g in enumerate(groups):
        if g not in seen:
            keep_s4[i] = True
            seen.add(g)
    G.update(dict(ids=ids, rows=rows, cov=cov, y_t1d=y_t1d, age=age, age_band=age_band, hla_code=hla_code,
                  stratum108=stratum108, tert=tert, depth_cut=np.exp(qcut).tolist(), groups=groups, ginfo=ginfo,
                  grp=grp, batch=batch, keep_s4=keep_s4, nrows=nrows))
    if build_index:
        G['ix'] = core.Index(stratum108, 108, min_global_inc=5)
    return G


# ---------------------------------------------------------------- HLA carriage (no silent imputation)
def carriage(rows, locus, code):
    """1 = carrier, 0 = non-carrier, -1 = undetermined (locus empty, or one token NA and the other != code).
    A genotype with one NA token and the other token == code is a determined carrier."""
    out = np.full(len(rows), -1, int)
    for i, r in enumerate(rows):
        v = r[locus].strip()
        if v == '':
            continue
        t = v.split(';')
        if code in t:
            out[i] = 1
        elif 'NA' in t:
            out[i] = -1
        else:
            out[i] = 0
    return out


def allele_name(locus, code):
    c = int(code)
    return '%s*%02d:%02d' % (locus, c // 100, c % 100)


# ---------------------------------------------------------------- CV machinery for an arbitrary target
def fold_stats_M(ix, y, train, m=5):
    """Fisher-only part of d02_core.fold_stats (identical code, as d05_common.fold_stats_M)."""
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


def one_cv_target(t, det, seed, arms='MC', ix=None, keep_sel=False, alphas=ALPHAS):
    ix = G['ix'] if ix is None else ix
    R = t.size
    yy = np.where(det, t, 0).astype(int)
    strat = np.where(det, t, 2)
    skf = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
    S, nsel, sels = {}, {}, {}
    for arm in arms:
        for al in alphas:
            for typ in ('oe', 'raw'):
                S[keyname(arm, al, typ)] = np.zeros(R)
            nsel[keyname(arm, al, 'oe')] = []
            sels[keyname(arm, al, 'oe')] = []
    covered = np.zeros(R, int)
    folds = []
    for tr, te in skf.split(np.zeros(R), strat, G['groups']):
        assert np.intersect1d(tr, te).size == 0
        assert np.intersect1d(G['groups'][tr], G['groups'][te]).size == 0
        covered[te] += 1
        folds.append(te)
        train = np.zeros(R, bool)
        train[tr] = True
        train &= det
        fs = core.fold_stats(ix, yy, train, m=5) if 'C' in arms else fold_stats_M(ix, yy, train, m=5)
        for arm in arms:
            for al in alphas:
                sel, f = core.select(fs, arm, al)
                h = ix.hits(sel)
                S[keyname(arm, al, 'raw')][te] = np.log1p(h[te])
                S[keyname(arm, al, 'oe')][te] = np.log((h + 0.5) / (core.expected_hits(ix, f, fs['dbar']) + 0.5))[te]
                nsel[keyname(arm, al, 'oe')].append(int(sel.size))
                if keep_sel:
                    sels[keyname(arm, al, 'oe')].append(sel.astype(np.int64))
    assert np.all(covered == 1)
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
    return (num / den if den > 0 else float('nan')), den


def cells_for(mask):
    st = G['stratum108']
    cl = [np.flatnonzero(mask & (st == k)) for k in range(108)]
    return [c for c in cl if c.size >= 2]


def target_metrics(t, det, S):
    """AUC over determinable repertoires; 108-cell stratified AUC over determinable repertoires;
    S4 (one per pseudo-family) variants. The T1D label is NOT used."""
    m_all = det
    m_s4 = det & G['keep_s4']
    c_all, c_s4 = cells_for(m_all), cells_for(m_s4)
    out = {}
    for k, s in S.items():
        out[k] = {'auc': float(core.auc(t[m_all], s[m_all])),
                  'sauc': float(sauc_cells(t, s, c_all)[0]),
                  'auc_S4': float(core.auc(t[m_s4], s[m_s4])),
                  'sauc_S4': float(sauc_cells(t, s, c_s4)[0])}
    return out


def perm_unrestricted(t, det, rng):
    tp = t.copy()
    idx = np.flatnonzero(det)
    tp[idx] = t[idx[rng.permutation(idx.size)]]
    return tp


def perm_within_cells(t, det, rng, keep_frac=0.0):
    """Permute target labels among determinable repertoires within each of the 108 cells.
    keep_frac > 0: partial permutation (dilution) -- a random fraction keep_frac of each cell's determinable
    members keeps its true label; the remainder is permuted among itself. Cell label counts are preserved."""
    st = G['stratum108']
    tp = t.copy()
    for k in np.unique(st[det]):
        idx = np.flatnonzero(det & (st == k))
        if keep_frac > 0:
            nk = int(round((1 - keep_frac) * idx.size))
            idx = rng.choice(idx, nk, replace=False) if nk > 0 else idx[:0]
        if idx.size > 1:
            tp[idx] = t[idx[rng.permutation(idx.size)]]
    return tp
