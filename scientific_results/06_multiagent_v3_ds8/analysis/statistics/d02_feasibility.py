"""D02 feasibility timing of the planned primary pipeline using SYNTHETIC random labels.

No real-label TCR analysis is performed here. Synthetic labels: random vectors with 298 ones
and 610 zeros generated from numpy default_rng(20261203 + 777 + s), independent of the data.
Real labels are used ONLY to tabulate the number of T1D / negative repertoires per covariate
stratum (age band x HLA risk stratum), a descriptive covariate-balance table.
"""
import os, sys, time, json, resource
import numpy as np
from multiprocessing import get_context
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d02_core as core

SEED = 20261203
OUT = core.OUT
res = {}
t0 = time.time()
ids, rows, cov, age, age_band, hla_code, stratum = core.load_covariates()
K = (len(core.AGE_BREAKS) + 1) * len(core.HLA_LEVELS)
groups, ginfo = core.pseudo_family_groups(rows)
res['pseudo_family_groups'] = ginfo

# descriptive stratum table (real labels, covariate balance only)
y_real = np.array([1 if r['label_positive'] == 'True' else 0 for r in rows])
tab = {}
for k in range(K):
    m = stratum == k
    if m.sum():
        tab['age%d_%s' % (k // len(core.HLA_LEVELS), core.HLA_LEVELS[k % len(core.HLA_LEVELS)])] = [int((y_real[m] == 1).sum()), int((y_real[m] == 0).sum())]
inf = [k for k in range(K) if ((stratum == k) & (y_real == 1)).any() and ((stratum == k) & (y_real == 0)).any()]
res['strata_T1D_NEG_counts'] = tab
res['strata_informative'] = {'n_strata_nonempty': int(len(tab)), 'n_informative': len(inf),
                             'T1D_in_informative': int(np.isin(stratum, inf)[y_real == 1].sum()),
                             'NEG_in_informative': int(np.isin(stratum, inf)[y_real == 0].sum()),
                             'within_stratum_pos_neg_pairs': int(sum(((stratum == k) & (y_real == 1)).sum() * ((stratum == k) & (y_real == 0)).sum() for k in inf)),
                             'all_pos_neg_pairs': int(298 * 610)}
del y_real

t1 = time.time()
ix = core.Index(stratum, K, min_global_inc=5)
res['index_build_s'] = time.time() - t1
res['index_rows'] = int(ix.n)
res['index_nnz'] = int(ix.ind.size)
res['rss_after_index_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def synth_labels(s):
    rg = np.random.default_rng(SEED + 777 + s)
    y = np.zeros(908, int)
    y[rg.choice(908, 298, replace=False)] = 1
    return y


def one_cv(y, seed, alpha=1e-4, m=5, timing=False):
    skf = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
    sM = np.zeros(908)
    sC = np.zeros(908)
    info = []
    for f, (tr, te) in enumerate(skf.split(np.zeros(908), y, groups)):
        train = np.zeros(908, bool)
        train[tr] = True
        ta = time.time()
        selM, iM = core.fisher_select(ix, y, train, m=m, alpha=alpha)
        tb = time.time()
        selC, iC = core.cmh_select(ix, y, train, m=m, alpha=alpha)
        tc = time.time()
        sM[te] = core.score(ix, selM)[te]
        sC[te] = core.score(ix, selC)[te]
        td = time.time()
        info.append({'fold': f, 'n_test': int(te.size), 'test_pos': int(y[te].sum()), 'fisher': iM, 'cmh': iC,
                     't_fisher': tb - ta, 't_cmh': tc - tb, 't_score': td - tc})
    out = {'auc_M': float(core.auc(y, sM)), 'auc_C': float(core.auc(y, sC)),
           'strat_auc_C': float(core.stratified_auc(y, sC, stratum)[0]), 'strat_auc_M': float(core.stratified_auc(y, sM, stratum)[0]),
           'corr_scoreM_logdepth': float(np.corrcoef(sM, np.log(ix.ncanon))[0, 1]),
           'folds': info}
    return out


# single fold + one full CV timing
t1 = time.time()
r0 = one_cv(synth_labels(0), SEED)
res['cv_run_s_sequential'] = time.time() - t1
res['synthetic_run0'] = r0
# several synthetic-label runs (sequential) for null calibration / leakage sanity
runs = []
t1 = time.time()
for s in range(1, 4):
    r = one_cv(synth_labels(s), SEED + s)
    runs.append({k: v for k, v in r.items() if k != 'folds'} | {'n_sel_M': [x['fisher']['n_sel'] for x in r['folds']],
                                                                 'n_sel_C': [x['cmh']['n_sel'] for x in r['folds']],
                                                                 'n_cand': [x['fisher']['n_cand'] for x in r['folds']]})
res['synthetic_runs_1to3'] = runs
res['mean_cv_run_s'] = (time.time() - t1) / 3
res['rss_after_seq_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


# parallel throughput test (fork, shared read-only index)
def worker(s):
    ta = time.time()
    r = one_cv(synth_labels(100 + s), SEED + 100 + s)
    return {'s': s, 'sec': time.time() - ta, 'auc_M': r['auc_M'], 'strat_auc_C': r['strat_auc_C']}


for nw in (4,):
    t1 = time.time()
    with get_context('fork').Pool(nw) as pool:
        pr = pool.map(worker, range(2 * nw))
    res['parallel_%dworkers_%druns_wall_s' % (nw, 2 * nw)] = time.time() - t1
    res['parallel_runs'] = pr
res['children_maxrss_MB'] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024
res['total_s'] = time.time() - t0
json.dump(res, open(os.path.join(OUT, 'feasibility.json'), 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ('synthetic_run0',)}, indent=1))
print(json.dumps(r0['folds'][0], indent=1))
print('run0', {k: v for k, v in r0.items() if k != 'folds'})
