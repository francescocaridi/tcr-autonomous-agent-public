"""D02 feasibility part 3 (SYNTHETIC labels only; no real-label TCR analysis).
- refactored fold computation (statistics once, thresholds at 3 alphas, both arms)
- null behaviour of depth-calibrated O/E burden vs log1p(hits): AUC, 108-cell stratified AUC,
  correlation with log depth
- within-cell permutation helper timing
- parallel throughput (fork, 4 and 6 workers) with system MemAvailable monitoring
"""
import os, sys, time, json, resource
import numpy as np
from multiprocessing import get_context
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d02_core as core

SEED = 20261203
ALPHAS = (1e-3, 1e-4, 1e-5)
res = {}
t0 = time.time()
ids, rows, cov, age, age_band, hla_code, stratum36 = core.load_covariates()
nrows = np.array([float(cov[i]['n_rows']) for i in ids])
tert = np.digitize(np.log(nrows), np.quantile(np.log(nrows), [1 / 3, 2 / 3]))
stratum108 = stratum36 * 3 + tert
groups, _ = core.pseudo_family_groups(rows)
ix = core.Index(stratum108, 108, min_global_inc=5)
logd = np.log(ix.ncanon)


def memavail():
    for line in open('/proc/meminfo'):
        if line.startswith('MemAvailable'):
            return int(line.split()[1]) / 1024
    return float('nan')


def synth_labels(s):
    rg = np.random.default_rng(SEED + 777 + s)
    y = np.zeros(908, int)
    y[rg.choice(908, 298, replace=False)] = 1
    return y


def one_cv(y, seed):
    skf = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
    S = {}
    for arm in 'MC':
        for al in ALPHAS:
            S[(arm, al, 'oe')] = np.zeros(908)
            S[(arm, al, 'raw')] = np.zeros(908)
    nsel = {k: [] for k in S}
    for tr, te in skf.split(np.zeros(908), y, groups):
        train = np.zeros(908, bool)
        train[tr] = True
        fs = core.fold_stats(ix, y, train, m=5)
        for arm in 'MC':
            for al in ALPHAS:
                sel, f = core.select(fs, arm, al)
                h = ix.hits(sel)
                S[(arm, al, 'raw')][te] = np.log1p(h[te])
                S[(arm, al, 'oe')][te] = np.log((h + 0.5) / (core.expected_hits(ix, f, fs['dbar']) + 0.5))[te]
                nsel[(arm, al, 'oe')].append(int(sel.size))
    out = {}
    for k, s in S.items():
        out['%s_%g_%s' % k] = {'auc': round(float(core.auc(y, s)), 4), 'sauc108': round(float(core.stratified_auc(y, s, stratum108)[0]), 4),
                               'r_logdepth': round(float(np.corrcoef(s, logd)[0, 1]), 3) if s.std() > 0 else None}
        if k[2] == 'oe':
            out['%s_%g_%s' % k]['n_sel'] = nsel[k]
    return out


t1 = time.time()
seq = [one_cv(synth_labels(300 + s), SEED + 300 + s) for s in range(3)]
res['seq_s_per_cv_run'] = (time.time() - t1) / 3
res['synthetic_runs'] = seq
# summary of null correlation with depth
summ = {}
for k in seq[0]:
    summ[k] = {'mean_auc': round(float(np.mean([r[k]['auc'] for r in seq])), 4),
               'mean_r_logdepth': round(float(np.mean([r[k]['r_logdepth'] for r in seq if r[k]['r_logdepth'] is not None])), 3)}
res['null_summary'] = summ

t1 = time.time()
rg = np.random.default_rng(1)
for _ in range(100):
    core.within_strata_permutation(synth_labels(0), stratum108, rg)
res['perm_helper_s_per_call'] = (time.time() - t1) / 100


def worker(s):
    ta = time.time()
    r = one_cv(synth_labels(400 + s), SEED + 400 + s)
    st = {}
    for line in open('/proc/self/status'):
        if line.split(':')[0] in ('VmHWM', 'RssAnon', 'RssFile', 'RssShmem'):
            st[line.split(':')[0]] = line.split(':')[1].strip()
    return {'s': s, 'sec': round(time.time() - ta, 1), 'mem': st, 'auc_M4': r['M_0.0001_oe']['auc'], 'sauc_C4': r['C_0.0001_oe']['sauc108']}


res['memavail_before_MB'] = memavail()
for nw in (4, 6):
    t1 = time.time()
    mins = []
    with get_context('fork').Pool(nw) as pool:
        ar = pool.map_async(worker, range(2 * nw))
        while not ar.ready():
            ar.wait(1.0)
            mins.append(memavail())
        pr = ar.get()
    res['parallel_%dw' % nw] = {'n_runs': 2 * nw, 'wall_s': round(time.time() - t1, 1), 'eff_s_per_run': round((time.time() - t1) / (2 * nw), 2),
                                'min_MemAvailable_MB': round(min(mins), 0) if mins else None, 'runs': pr}
res['parent_maxrss_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
res['total_s'] = time.time() - t0
json.dump(res, open(os.path.join(core.OUT, 'feasibility3.json'), 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'synthetic_runs'}, indent=1))
