"""D21 label-free structural checks on the production path (no T1D-vs-score readout of any kind).
1. metadata tables: carriage / dosage by T1D for the pre-specified alleles (metadata only, no TCR)
2. dosage() consistent with inherited d11_common.carriage()
3. CMH equivalence: d02_core.fold_stats Z vs brute-force per-row CMH on 300 random candidate rows (one fold)
4. test-fold-label invariance: randomising T1D AND carriage labels of fold-0 test repertoires (index rebuilt with
   the altered T1D strata) leaves the selected set and all fold-0 test scores bit-identical
5. permutation margins: permute() preserves per-group label counts exactly; repertoires outside groups untouched
6. fast rank-statistic == d21_common.sauc == d11_common.sauc_cells on random labels/scores
7. timing of one complete CV (index build + 5 folds) for the production path
"""
import sys, json, time
import numpy as np
sys.path.insert(0, '/workspace/work/statistics')
import d21_common as C
import d11_common as d11
import d02_core as core
from scipy.stats import norm

C.assert_freeze(['/workspace/work/statistics/d21_common.py', '/workspace/work/statistics/d21_check.py'])
C.log({'event': 'RUN_START', 'script': 'd21_check.py', 'sha256': C.sha256('/workspace/work/statistics/d21_check.py'),
       'common_sha256': C.sha256('/workspace/work/statistics/d21_common.py')})
t0 = time.time()
G = C.setup()
rows, y = G['rows'], G['y_t1d']
res = {'n': len(rows), 'n_t1d': int(y.sum())}

# 1-2 metadata tables and dosage consistency
tab = {}
for locus, code in C.PRIMARY + C.SECONDARY:
    car = d11.carriage(rows, locus, code)
    dos = C.dosage(locus, code)
    assert np.array_equal(dos > 0, car == 1) and np.array_equal(dos == 0, car == 0) and np.array_equal(dos == -1, car == -1)
    nm = d11.allele_name(locus, code)
    tab[nm] = {'by_t1d': {str(t): {str(d): int(np.sum((y == t) & (dos == d))) for d in (-1, 0, 1, 2, 3)} for t in (0, 1)}}
res['metadata_tables'] = tab
res['dosage_consistent_with_d11_carriage'] = True

# 3 CMH equivalence + 7 timing
ta = time.time()
ix = C.build_index()
locus, code = C.PRIMARY[0]
car = d11.carriage(rows, locus, code)
fold = C.make_folds(car, C.SEED)
train = fold != 0
sel, fsel, dbar, fs = C.fold_features(ix, car, train)
tr = train & (car >= 0)
yy = (car == 1).astype(int)
st = G['stratum_sel']
rng = np.random.default_rng(1)
pick = rng.choice(fs['cand'].size, 300, replace=False)
maxdiff = 0.0
Nk = np.bincount(st[tr], minlength=36).astype(float)
n1k = np.bincount(st[tr & (yy == 1)], minlength=36).astype(float)
for q in pick:
    j = fs['cand'][q]
    reps = ix.ind[ix.indptr[j]:ix.indptr[j + 1]]
    x = np.zeros(len(rows), bool)
    x[reps] = True
    U, V = 0.0, 0.0
    for k in range(36):
        m = tr & (st == k)
        if Nk[k] < 1:
            continue
        ck = float((x & m).sum())
        U += float((x & m & (yy == 1)).sum()) - ck * n1k[k] / Nk[k]
        if Nk[k] > 1:
            V += n1k[k] * (Nk[k] - n1k[k]) * ck * (Nk[k] - ck) / (Nk[k] ** 2 * (Nk[k] - 1))
    Z = (U - 0.5) / np.sqrt(V) if V > 0 else 0.0
    maxdiff = max(maxdiff, abs(Z - fs['Z'][q]))
res['cmh_bruteforce_maxabs_Z_diff_300rows'] = float(maxdiff)
assert maxdiff < 1e-8
res['fold0_nsel'] = int(sel.size)
s_all, nsel = C.cv_scores(ix, car, fold)
res['timing_index_plus_one_cv_s'] = round(time.time() - ta, 1)
res['nsel_per_fold_DQB1_0302'] = nsel

# 4 test-fold-label invariance (fold 0): randomise T1D and carriage labels of test repertoires
te = fold == 0
y_alt = y.copy()
y_alt[te] = rng.integers(0, 2, te.sum())
car_alt = car.copy()
car_alt[te] = rng.choice([-1, 0, 1], te.sum())
st_alt = ((G['age_band'] * 3 + G['tert']) * 2 + y_alt).astype(int)
ix_alt = C.build_index(st_alt)
sel2, fsel2, dbar2, _ = C.fold_features(ix_alt, car_alt, train)
sc1 = core.score_oe(ix, sel, fsel, dbar)
sc2 = core.score_oe(ix_alt, sel2, fsel2, dbar2)
res['testfold_invariance_n_t1d_flipped'] = int((y_alt != y)[te].sum())
res['testfold_invariance_n_car_changed'] = int((car_alt != car)[te].sum())
res['testfold_invariance_sel_equal'] = bool(np.array_equal(sel, sel2))
res['testfold_invariance_scores_maxabs'] = float(np.max(np.abs(sc1 - sc2)))
assert res['testfold_invariance_sel_equal'] and res['testfold_invariance_scores_maxabs'] == 0.0
del ix_alt

# 5 permutation margins
dos = C.dosage(locus, code)
key = fold * 1000 + G['stratum108'] * 4 + np.maximum(dos, 0)
mask = car == 1
grp = C.perm_groups(key, mask)
yl = rng.integers(0, 2, len(rows))
ok = True
for b in range(200):
    yp = C.permute(yl, grp, rng)
    for c in grp:
        ok &= int(yp[c].sum()) == int(yl[c].sum())
    ok &= np.array_equal(yp[~mask], yl[~mask])
res['perm_margins_exact_200'] = bool(ok)
assert ok

# 6 statistic equivalence on random labels / scores
yr = rng.integers(0, 2, len(rows))
sr = rng.normal(size=len(rows)).round(1)   # ties
strata = G['stratum108'] * 4 + np.maximum(dos, 0)
a1, d1 = C.sauc(yr, sr, strata, mask)
cells = [np.flatnonzero(mask & (strata == k)) for k in np.unique(strata[mask])]
a2, d2 = d11.sauc_cells(yr, sr, [c for c in cells if c.size >= 2])
res['sauc_equiv_absdiff'] = float(abs(a1 - a2))
res['sauc_equiv_den_equal'] = bool(d1 == d2)
assert abs(a1 - a2) < 1e-12 and d1 == d2
res['total_s'] = round(time.time() - t0, 1)
json.dump(res, open(C.OUT + '/check.json', 'w'), indent=1)
C.log({'event': 'RUN_END', 'script': 'd21_check.py', 'status': 'ok', 'total_s': res['total_s']})
print(json.dumps(res, indent=1))
