"""D21 pre-registered readout (cycle 5) — v2, deviation DEV1 (execution-only).
Identical to the frozen d21_readout.py except: (1) the exact-null calibration tasks run sequentially (built-in map)
instead of multiprocessing.Pool(2), which failed under the sandbox; (2) hash assertion: design + d21_common.py +
frozen d21_readout.py against FREEZE, and this file against the DEVIATION entry; (3) asserts bit-identical
reproduction of the rep0 S values observed in the failed run; (4) log entries name d21_readout_v2.py.
Design: /workspace/results/statistics/D21_cycle5_frozen_design.md
"""
import os, sys, json, time
import numpy as np
sys.path.insert(0, '/workspace/work/statistics')
import d21_common as C
import d11_common as d11
from scipy.stats import norm, rankdata

FILES = ['/workspace/work/statistics/d21_common.py', '/workspace/work/statistics/d21_readout.py']
C.assert_freeze(FILES)
ME = '/workspace/work/statistics/d21_readout_v2.py'
dev = [json.loads(l) for l in open(C.RUNLOG) if json.loads(l).get('event') == 'DEVIATION']
assert len(dev) == 1 and dev[0]['new_script_sha256'] == C.sha256(ME), 'v2 hash does not match DEVIATION entry'
C.log({'event': 'RUN_START', 'script': 'd21_readout_v2.py', 'sha256': C.sha256(ME), 'common_sha256': C.sha256(FILES[0])})
T0 = time.time()
G = C.setup()
y = G['y_t1d']
st108 = G['stratum108']
B_PRI, B_SEC, K_FULL = 10000, 2000, 10
OBS_FAILED_RUN = {'DQB1*03:02': 0.44730679156908665, 'DQB1*02:01': 0.4268292682926829, 'A*02:01': 0.5654205607476636}


def fast_setup(yv, s, strata, mask):
    """rank vector r (within statistic strata, ties averaged; 0 for units in strata lacking either class) so that
    sAUC = (yv . r - Cst) / den for ANY labelling preserving per-stratum class counts."""
    r = np.zeros(yv.size)
    Cst, den = 0.0, 0.0
    idx = np.flatnonzero(mask)
    for k in np.unique(strata[idx]):
        c = idx[strata[idx] == k]
        n1 = int(yv[c].sum())
        n0 = c.size - n1
        if n1 == 0 or n0 == 0:
            continue
        r[c] = rankdata(s[c])
        Cst += n1 * (n1 + 1) / 2
        den += n1 * n0
    return r, Cst, den


class Perm:
    """vectorised within-group permutation (groups nest within statistic strata)."""
    def __init__(self, key, mask):
        self.u = np.flatnonzero(mask)
        self.k = key[self.u]
        self.base = self.u[np.lexsort((np.arange(self.u.size), self.k))]

    def draw(self, yv, rng):
        order = self.u[np.lexsort((rng.random(self.u.size), self.k))]
        yp = yv.copy()
        yp[order] = yv[self.base]
        return yp


def readout_allele(locus, code, B, seed_offset, rep=0, mask_extra=None, full=False):
    car = d11.carriage(G['rows'], locus, code)
    dos = C.dosage(locus, code)
    fold = C.make_folds(car, C.SEED + rep)
    s, nsel = C.cv_scores(IX, car, fold)
    me = np.ones(y.size, bool) if mask_extra is None else mask_extra
    mc, mn = (car == 1) & me, (car == 0) & me
    strata_c = st108 * 4 + np.maximum(dos, 0)
    strata_n = st108 * 4
    S, npairs = C.sauc(y, s, strata_c, mc)
    Sn, npairs_n = C.sauc(y, s, strata_n, mn)
    rc, Cc, dc = fast_setup(y, s, strata_c, mc)
    rn, Cn, dn = fast_setup(y, s, strata_n, mn)
    assert abs((y @ rc - Cc) / dc - S) < 1e-12 and abs((y @ rn - Cn) / dn - Sn) < 1e-12
    pc, pn = Perm(fold * 1000 + strata_c, mc), Perm(fold * 1000 + strata_n, mn)
    rng = np.random.default_rng(C.SEED + 7919 * seed_offset + rep)
    nullS, nullSn = np.empty(B), np.empty(B)
    for b in range(B):
        nullS[b] = (pc.draw(y, rng) @ rc - Cc) / dc
        nullSn[b] = (pn.draw(y, rng) @ rn - Cn) / dn
    D = S - Sn
    nullD = nullS - nullSn
    sd = float(nullS.std(ddof=1))
    out = {'allele': d11.allele_name(locus, code), 'rep': rep, 'seed_folds': C.SEED + rep, 'nsel_per_fold': nsel,
           'n_carriers': int(mc.sum()), 'n_carriers_t1d': int((mc & (y == 1)).sum()),
           'n_noncarriers': int(mn.sum()), 'n_noncarriers_t1d': int((mn & (y == 1)).sum()),
           'S_carriers': float(S), 'n_pairs_carriers': float(npairs), 'S_noncarriers': float(Sn),
           'n_pairs_noncarriers': float(npairs_n), 'Delta': float(D), 'B': B,
           'p_upper': float((1 + np.sum(nullS >= S - 1e-12)) / (B + 1)),
           'p_lower': float((1 + np.sum(nullS <= S + 1e-12)) / (B + 1)),
           'p_noncarriers_upper': float((1 + np.sum(nullSn >= Sn - 1e-12)) / (B + 1)),
           'p_Delta_upper': float((1 + np.sum(nullD >= D - 1e-12)) / (B + 1)),
           'null_mean': float(nullS.mean()), 'null_sd': sd, 'null_q975': float(np.quantile(nullS, 0.975)),
           'null_Delta_sd': float(nullD.std(ddof=1)),
           'U95': float(S + 1.959964 * sd), 'L95': float(S - 1.959964 * sd), 'MDE80_alpha025': float(C.mde80(sd))}
    if rep == 0 and mask_extra is None:
        det = car >= 0
        out['P1_imprint_auc_car_vs_non_within36'] = float(C.sauc((car == 1).astype(int), s, G['stratum_sel'], det)[0])
        m12 = (dos == 1) | (dos == 2)
        y2 = (dos == 2).astype(int)
        P2, n2 = C.sauc(y2, s, G['stratum_sel'], m12)
        r2, C2, d2 = fast_setup(y2, s, G['stratum_sel'], m12)
        p2 = Perm(fold * 1000 + G['stratum_sel'], m12)
        n2null = np.array([(p2.draw(y2, rng) @ r2 - C2) / d2 for _ in range(B_SEC)]) if d2 > 0 else np.array([np.nan])
        out['P2_dosage_auc_2v1_within36'] = float(P2)
        out['P2_n_pairs'] = float(n2)
        out['P2_n_homozygous'] = int((dos == 2).sum())
        out['P2_p_upper'] = float((1 + np.sum(n2null >= P2 - 1e-12)) / (n2null.size + 1)) if d2 > 0 else None
        out['_fold'] = fold.tolist()
        out['_scores'] = s.tolist()
    return out


def full_rerun_worker(args):
    """Exact-null calibration: permute T1D within (fold x cell108 x dosage-class) over ALL repertoires, rebuild the
    T1D-stratified index, re-learn features, re-score, recompute S (folds held fixed)."""
    locus, code, fold, b = args
    car = d11.carriage(G['rows'], locus, code)
    dos = C.dosage(locus, code)
    rng = np.random.default_rng(C.SEED + 104729 + 1000 * b + int(code))
    key = np.asarray(fold) * 1000 + st108 * 5 + (dos + 1)
    yp = Perm(key, np.ones(y.size, bool)).draw(y, rng)
    stp = ((G['age_band'] * 3 + G['tert']) * 2 + yp).astype(int)
    ixp = C.build_index(stp)
    s = np.full(y.size, np.nan)
    for f in range(5):
        tr = np.asarray(fold) != f
        sel, fsel, dbar, _ = C.fold_features(ixp, car, tr)
        sc = C.core.score_oe(ixp, sel, fsel, dbar)
        s[np.asarray(fold) == f] = sc[np.asarray(fold) == f]
    del ixp
    S, _ = C.sauc(yp, s, st108 * 4 + np.maximum(dos, 0), car == 1)
    print('full-rerun', locus, code, b, round(S, 4), flush=True)
    return float(S)


IX = C.build_index()
results = {'design_sha256': C.sha256(C.DESIGN), 'B_primary': B_PRI, 'script': 'd21_readout_v2.py (DEV1)'}
alle = C.PRIMARY + C.SECONDARY
for i, (locus, code) in enumerate(alle):
    nm = d11.allele_name(locus, code)
    t = time.time()
    r0 = readout_allele(locus, code, B_PRI if (locus, code) in C.PRIMARY else B_SEC, i)
    assert r0['S_carriers'] == OBS_FAILED_RUN[nm], 'rep0 S not reproduced bit-identically'
    np.savez(C.OUT + '/scores_%s_%s_rep0_v2.npz' % (locus, code), scores=np.array(r0.pop('_scores')), fold=np.array(r0['_fold']))
    fold0 = r0.pop('_fold')
    res_a = {'rep0': r0}
    res_a['S4_one_per_pseudofamily'] = readout_allele(locus, code, B_SEC, i, mask_extra=G['keep_s4'])
    for rep in (1, 2):
        rr = readout_allele(locus, code, B_SEC, i, rep=rep)
        rr.pop('_fold', None); rr.pop('_scores', None)
        res_a['rep%d' % rep] = rr
    res_a['_fold0'] = fold0
    res_a['elapsed_s'] = round(time.time() - t, 1)
    results[nm] = res_a
    C.log({'event': 'PROGRESS', 'script': 'd21_readout_v2.py', 'allele': nm, 'S_rep0': r0['S_carriers'],
           'p_upper': r0['p_upper'], 'elapsed_s': res_a['elapsed_s']})
    print(nm, json.dumps({k: v for k, v in r0.items() if not k.startswith('_')}), flush=True)

del IX
# exact-null calibration (primary alleles only) — DEV1: sequential
tasks = []
for locus, code in C.PRIMARY:
    nm = d11.allele_name(locus, code)
    tasks += [(locus, code, results[nm]['_fold0'], b) for b in range(K_FULL)]
t = time.time()
full = list(map(full_rerun_worker, tasks))
for j, (locus, code) in enumerate(C.PRIMARY):
    nm = d11.allele_name(locus, code)
    fv = np.array(full[j * K_FULL:(j + 1) * K_FULL])
    r0 = results[nm]['rep0']
    se = r0['null_sd'] / np.sqrt(K_FULL)
    flag = bool(abs(fv.mean() - r0['null_mean']) > 2 * se + 0.01 or not (0.5 <= fv.std(ddof=1) / r0['null_sd'] <= 2.0))
    cal = {'K': K_FULL, 'full_null_values': fv.tolist(), 'full_mean': float(fv.mean()), 'full_sd': float(fv.std(ddof=1)),
           'cheap_mean': r0['null_mean'], 'cheap_sd': r0['null_sd'], 'miscalibration_flag': flag}
    if flag:
        sd = max(float(fv.std(ddof=1)), r0['null_sd'])
        cal['p_upper_conservative_normal'] = float(norm.sf((r0['S_carriers'] - fv.mean()) / sd))
    results[nm]['full_rerun_calibration'] = cal
results['full_rerun_elapsed_s'] = round(time.time() - t, 1)


def verdict(nm):
    r0 = results[nm]['rep0']
    cal = results[nm]['full_rerun_calibration']
    p = cal.get('p_upper_conservative_normal', r0['p_upper'])
    if r0['P1_imprint_auc_car_vs_non_within36'] < 0.65 or r0['n_pairs_carriers'] < 200:
        return 'NOT_ASSESSABLE', p
    if p <= 0.025:
        v = 'SUPPORTED_SPECIFIC' if r0['p_Delta_upper'] <= 0.05 else 'SUPPORTED_NONSPECIFIC'
        frag = (results[nm]['S4_one_per_pseudofamily']['S_carriers'] <= 0.5 or
                results[nm]['rep1']['p_upper'] > 0.10 or results[nm]['rep2']['p_upper'] > 0.10)
        return v + ('_FRAGILE' if frag else ''), p
    if r0['p_lower'] <= 0.025:
        return 'REVERSED_EXPLORATORY', p
    return ('NULL_BOUNDED' if r0['U95'] < 0.60 else 'INCONCLUSIVE'), p


vs = {}
for locus, code in C.PRIMARY:
    nm = d11.allele_name(locus, code)
    v, p = verdict(nm)
    results[nm]['verdict'] = v
    results[nm]['p_used_for_verdict'] = p
    vs[nm] = v
if any(v.startswith('SUPPORTED_SPECIFIC') for v in vs.values()):
    ov = 'SUPPORTS (exploratory)'
elif any(v.startswith('SUPPORTED_NONSPECIFIC') for v in vs.values()):
    ov = 'T1D-ASSOCIATED SCORE SHIFT, NOT HLA-CONDITIONAL (exploratory)'
elif all(v == 'NULL_BOUNDED' for v in vs.values()):
    ov = 'WEAKENS (null-bounded)'
elif all(v == 'NOT_ASSESSABLE' for v in vs.values()):
    ov = 'NOT ASSESSABLE'
else:
    ov = 'INCONCLUSIVE / MIXED'
results['overall_verdict'] = ov
for nm in list(results):
    if isinstance(results[nm], dict):
        results[nm].pop('_fold0', None)
results['total_s'] = round(time.time() - T0, 1)
json.dump(results, open(C.OUT + '/readout.json', 'w'), indent=1)
C.log({'event': 'RUN_END', 'script': 'd21_readout_v2.py', 'status': 'ok', 'overall_verdict': ov, 'verdicts': vs,
       'total_s': results['total_s'], 'readout_sha256': C.sha256(C.OUT + '/readout.json')})
print(json.dumps({k: v for k, v in results.items()}, indent=1, default=str)[:20000])
