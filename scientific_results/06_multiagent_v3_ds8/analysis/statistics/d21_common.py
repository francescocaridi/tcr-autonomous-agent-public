"""D21 (cycle 5) shared machinery: HLA-conditional repertoire restriction (option C, D18 sec. 6).

Question: among determined carriers of a pre-specified risk HLA allele X, is the out-of-fold TCR 'imprint' of X
(depth-calibrated burden of X-associated public clonotypes) stronger in T1D than in non-T1D repertoires, conditional
on the cycle-1 108 cells (age band x DR/DQ risk x depth tertile) and on X dosage?

Feature learning (per CV fold, training repertoires only):
  * target = X carriage (determined repertoires only; undetermined excluded from training);
  * one-sided continuity-corrected CMH score test (reused verbatim: d02_core.fold_stats) with strata
    stratum_sel = (age_band x depth tertile) x T1D  (36 strata). Stratifying by T1D removes the marginal
    HLA-T1D correlation from the selection: a clonotype associated with T1D but not with X within T1D strata has
    E[U] = 0 and is not preferentially selected. T1D labels of TEST repertoires never enter (asserted).
  * selection Z > z(1e-4), training incidence >= 5 (index is global incidence >= 5, label-blind).
  * score = log((hits + 0.5) / (expected + 0.5)) (reused verbatim: d02_core.score_oe; expected from training
    incidence and depth only).
Readout statistics are computed only on out-of-fold scores.

Reused inherited code (unedited): d11_common.setup / carriage, d02_core.Index / fold_stats / select / score_oe.
"""
import os, sys, json, time, hashlib
import numpy as np
from scipy.stats import norm, rankdata
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d02_core as core
import d11_common as d11

OUT = '/workspace/work/statistics/d21_out'
os.makedirs(OUT, exist_ok=True)
RUNLOG = os.path.join(OUT, 'runlog.jsonl')
DESIGN = '/workspace/results/statistics/D21_cycle5_frozen_design.md'
SEED = 20261204
ALPHA_SEL = 1e-4
M_MIN = 5
PRIMARY = [('DQB1', '302'), ('DQB1', '201')]      # DQB1*03:02 (DQ8), DQB1*02:01 (DQ2)
SECONDARY = [('A', '201')]                        # A*02:01 (class I, non-T1D-risk reference)
G = {}


def sha256(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def log(rec):
    rec = dict(rec)
    rec['time_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    with open(RUNLOG, 'a') as f:
        f.write(json.dumps(rec) + '\n')


def assert_freeze(files):
    """Assert that the design and every listed file match the FREEZE entry of the runlog."""
    recs = [json.loads(l) for l in open(RUNLOG)]
    fr = [r for r in recs if r.get('event') == 'FREEZE']
    assert len(fr) == 1, 'exactly one FREEZE entry required'
    fr = fr[0]
    assert sha256(DESIGN) == fr['design_sha256'], 'design changed after freeze'
    for f in files:
        assert sha256(f) == fr['code_sha256'][os.path.basename(f)], 'script changed after freeze: %s' % f
    return fr


def setup():
    g = d11.setup(build_index=False)
    G.update(g)
    G['stratum_sel'] = ((G['age_band'] * 3 + G['tert']) * 2 + G['y_t1d']).astype(int)   # 36 strata
    assert G['stratum_sel'].max() < 36
    return G


def build_index(stratum_sel=None):
    st = G['stratum_sel'] if stratum_sel is None else stratum_sel
    return core.Index(st, 36, min_global_inc=5)


def dosage(locus, code):
    """0 = determined non-carrier, 1 = one copy (other token determined != code), 2 = two copies,
    3 = one copy + other token NA (dosage ambiguous), -1 = undetermined carriage (empty locus, or NA and no code)."""
    out = np.full(len(G['rows']), -1, int)
    for i, r in enumerate(G['rows']):
        v = r[locus].strip()
        if v == '':
            continue
        t = v.split(';')
        n = sum(1 for x in t if x == code)
        if n == 2:
            out[i] = 2
        elif n == 1:
            out[i] = 3 if 'NA' in t else 1
        else:
            out[i] = -1 if 'NA' in t else 0
    return out


def make_folds(car, seed):
    """car: 1 carrier, 0 non-carrier, -1 undetermined. Stratify by T1D x carriage class, group by pseudo-family."""
    cls = np.where(car == 1, 1, np.where(car == 0, 0, 2))
    strat = G['y_t1d'] * 3 + cls
    skf = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
    fold = np.full(car.size, -1, int)
    for f, (tr, te) in enumerate(skf.split(np.zeros(car.size), strat, G['groups'])):
        assert np.intersect1d(G['groups'][tr], G['groups'][te]).size == 0
        fold[te] = f
    assert np.all(fold >= 0)
    return fold


def fold_features(ix, car, train):
    """Training-only CMH selection of X-associated clonotypes. car: 1/0/-1; train: bool mask."""
    det = car >= 0
    tr = train & det
    y = (car == 1).astype(int)
    fs = core.fold_stats(ix, y, tr, m=M_MIN)
    sel, f = core.select(fs, 'C', ALPHA_SEL)
    return sel, f, fs['dbar'], fs


def cv_scores(ix, car, fold):
    R = car.size
    s = np.full(R, np.nan)
    nsel = []
    for f in range(5):
        train = fold != f
        sel, fsel, dbar, _ = fold_features(ix, car, train)
        sc = core.score_oe(ix, sel, fsel, dbar)
        te = fold == f
        s[te] = sc[te]
        nsel.append(int(sel.size))
    assert np.all(np.isfinite(s))
    return s, nsel


def sauc(y, s, strata, mask):
    """Within-stratum AUC (ties 1/2) of y==1 vs y==0 over repertoires in mask; returns (auc, n_pairs)."""
    num, den = 0.0, 0.0
    idx = np.flatnonzero(mask)
    st = strata[idx]
    order = np.argsort(st, kind='stable')
    idx, st = idx[order], st[order]
    brk = np.flatnonzero(np.diff(st)) + 1
    for c in np.split(idx, brk):
        yk = y[c]
        n1 = int(yk.sum())
        n0 = yk.size - n1
        if n1 == 0 or n0 == 0:
            continue
        r = rankdata(s[c])
        num += r[yk == 1].sum() - n1 * (n1 + 1) / 2
        den += n1 * n0
    return (num / den if den > 0 else float('nan')), den


def perm_groups(perm_strata, mask):
    idx = np.flatnonzero(mask)
    st = perm_strata[idx]
    order = np.argsort(st, kind='stable')
    idx, st = idx[order], st[order]
    brk = np.flatnonzero(np.diff(st)) + 1
    return [c for c in np.split(idx, brk) if c.size > 1]


def permute(y, groups, rng):
    yp = y.copy()
    for c in groups:
        yp[c] = y[c[rng.permutation(c.size)]]
    return yp


def mde80(sd, alpha=0.025):
    return 0.5 + (norm.isf(alpha) + norm.isf(0.2)) * sd
