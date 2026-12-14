"""D11 shared machinery for the H-A assay-sensitivity control (cycle 2).

Provenance: functions setup / carriage / fold_stats_M / one_cv_target / sauc_cells / cells_for / perm_within_cells
are COPIED VERBATIM from the inherited, unchecked /workspace/work/statistics/d10_common.py (left unedited); only OUT
was changed to d11_out. They are verified in d11_check.py (equivalence with d05_common.one_cv on synthetic labels,
exact reproduction of a saved D05 null record, undetermined-exclusion and permutation checks).

New in D11 (all label-blind w.r.t. TCR data):
  * stratum216 = stratum108 * 2 + T1D label. The T1D label is used ONLY as a conditioning/stratification variable
    for target permutation and within-cell evaluation of NON-T1D (HLA) targets; it is never a target or a feature.
  * cells_by(mask, strata, K), sauc on arbitrary strata, perm_within(t, det, strata, rng)
  * direct_metrics(t, det, S): AUC / sAUC108 / sAUC216 (+ S4 one-per-pseudo-family variants)
  * planted_label(anchor, n1k, omega, rng): T1D-design-matched pseudo-label with exactly the T1D per-cell (108)
    positive counts, positives drawn within each cell with weight omega for determined anchor-allele carriers
    and 1 otherwise (non-carriers AND undetermined: no imputation; undetermined are simply not preferred).
"""
import os, sys, csv, json, time, hashlib
import numpy as np
from scipy.stats import hypergeom, rankdata
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d02_core as core

SEED = 20261203
ALPHAS = (1e-3, 1e-4, 1e-5)
OUT = '/workspace/work/statistics/d11_out'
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
    # D11 addition: T1D used ONLY as a stratification variable for HLA-target permutation/evaluation
    G['stratum216'] = stratum108 * 2 + y_t1d
    if build_index:
        G['ix'] = core.Index(stratum108, 108, min_global_inc=5)
    return G


# ---------------------------------------------------------------- HLA carriage (verbatim from d10_common)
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


# ---------------------------------------------------------------- CV machinery (verbatim from d10_common)
def fold_stats_M(ix, y, train, m=5):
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


def perm_within_cells(t, det, rng, keep_frac=0.0):
    """verbatim from d10_common (108 cells)."""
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


# ---------------------------------------------------------------- D11 additions
def cells_by(mask, strata, K):
    cl = [np.flatnonzero(mask & (strata == k)) for k in range(K)]
    return [c for c in cl if c.size >= 2]


def perm_within(t, det, strata, rng):
    """Permute target values among DETERMINABLE repertoires within each stratum (undetermined untouched)."""
    tp = t.copy()
    for k in np.unique(strata[det]):
        idx = np.flatnonzero(det & (strata == k))
        if idx.size > 1:
            tp[idx] = t[idx[rng.permutation(idx.size)]]
    return tp


def direct_cells(det):
    """Pre-computed cell lists for direct-target metrics (determinable repertoires only)."""
    s4 = det & G['keep_s4']
    return {'c216': cells_by(det, G['stratum216'], 216), 'c108': cells_by(det, G['stratum108'], 108),
            'c216_S4': cells_by(s4, G['stratum216'], 216), 'm_all': det, 'm_s4': s4}


def direct_metrics(t, det, S, DC=None):
    """Direct HLA-target metrics; the T1D label enters only through the 216-cell definition."""
    DC = direct_cells(det) if DC is None else DC
    out = {}
    for k, s in S.items():
        out[k] = {'auc': float(core.auc(t[DC['m_all']], s[DC['m_all']])),
                  'sauc216': float(sauc_cells(t, s, DC['c216'])[0]),
                  'sauc108': float(sauc_cells(t, s, DC['c108'])[0]),
                  'sauc216_S4': float(sauc_cells(t, s, DC['c216_S4'])[0]),
                  'auc_S4': float(core.auc(t[DC['m_s4']], s[DC['m_s4']]))}
    return out


def planted_label(anchor, n1k, omega, rng):
    """Pseudo-label with exactly n1k[k] positives in each of the 108 cycle-1 cells.
    Within cell k, positives are drawn without replacement (successive sampling) with weight omega for determined
    anchor carriers (anchor == 1) and 1 for everyone else (non-carriers and undetermined). omega = inf: carriers
    first (random order), then the rest (random order)."""
    st = G['stratum108']
    y = np.zeros(st.size, int)
    for k in range(108):
        n = int(n1k[k])
        if n == 0:
            continue
        idx = np.flatnonzero(st == k)
        if np.isinf(omega):
            car = idx[anchor[idx] == 1]
            oth = idx[anchor[idx] != 1]
            order = np.concatenate([rng.permutation(car), rng.permutation(oth)])
            ch = order[:n]
        else:
            w = np.where(anchor[idx] == 1, float(omega), 1.0)
            ch = rng.choice(idx, n, replace=False, p=w / w.sum())
        y[ch] = 1
    assert np.array_equal(np.bincount(st, weights=y, minlength=108), np.asarray(n1k, float))
    return y


def mh_or(a_det, anchor, y, strata, K):
    """Mantel-Haenszel OR of anchor carriage (determined only) vs label y across strata; plus carrier fractions."""
    num, den = 0.0, 0.0
    for k in range(K):
        m = a_det & (strata == k)
        n = m.sum()
        if n < 2:
            continue
        c, yy = anchor[m] == 1, y[m] == 1
        A, B, C, D = (c & yy).sum(), (~c & yy).sum(), (c & ~yy).sum(), (~c & ~yy).sum()
        num += A * D / n
        den += B * C / n
    pos, neg = a_det & (y == 1), a_det & (y == 0)
    return {'mh_or': float(num / den) if den > 0 else float('inf'),
            'carrier_frac_pos': float((anchor[pos] == 1).mean()), 'carrier_frac_neg': float((anchor[neg] == 1).mean())}


def pval(obs, null):
    null = np.asarray(null, float)
    null = null[np.isfinite(null)]
    return float((1 + np.sum(null >= obs)) / (null.size + 1))
