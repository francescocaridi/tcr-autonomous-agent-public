"""D02 feasibility part 2 (SYNTHETIC labels only for any TCR computation).
1. Unit-check fisher_select / cmh_select statistics against direct per-row computation.
2. Evaluate the 108-cell stratification (age band x HLA risk stratum x depth tertile):
   cell counts by real label (descriptive covariate balance only), informative pairs.
3. Synthetic-label CV with log1p(hits) score using 108 cells: null behaviour, depth correlation, timing.
4. Cost of depth-subsampled sensitivity representation (uniform subsample of canonical unique
   junctions per repertoire, label-blind), incl. resulting public-index size.
"""
import os, sys, time, json, resource
import numpy as np
from scipy.stats import hypergeom, norm, fisher_exact
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d02_core as core

SEED = 20261203
res = {}
ids, rows, cov, age, age_band, hla_code, stratum36 = core.load_covariates()
ncanon = np.load(os.path.join(core.CACHE, 'rep_ncanon.npy'))
nrows = np.array([float(cov[i]['n_rows']) for i in ids])
tert = np.digitize(np.log(nrows), np.quantile(np.log(nrows), [1 / 3, 2 / 3]))
stratum108 = stratum36 * 3 + tert
K108 = 108
groups, ginfo = core.pseudo_family_groups(rows)

# --- 2. descriptive cell table (real labels; covariate balance only)
y_real = np.array([1 if r['label_positive'] == 'True' else 0 for r in rows])
inf = [k for k in range(K108) if ((stratum108 == k) & (y_real == 1)).any() and ((stratum108 == k) & (y_real == 0)).any()]
res['cells108'] = {'n_nonempty': int(np.unique(stratum108).size), 'n_informative': len(inf),
                   'T1D_in_informative': int(np.isin(stratum108, inf)[y_real == 1].sum()),
                   'NEG_in_informative': int(np.isin(stratum108, inf)[y_real == 0].sum()),
                   'within_cell_pairs': int(sum(((stratum108 == k) & (y_real == 1)).sum() * ((stratum108 == k) & (y_real == 0)).sum() for k in inf)),
                   'n_mixed_cells_for_permutation': len(inf),
                   'depth_tertile_cutpoints_n_rows': np.quantile(nrows, [1 / 3, 2 / 3]).tolist()}
pairs_by = {}
grp = np.array([r['study_group_description'] for r in rows])
for g in ('CTRL', 'FDR', 'SDR'):
    pairs_by[g] = int(sum(((stratum108 == k) & (y_real == 1)).sum() * ((stratum108 == k) & (grp == g)).sum() for k in range(K108)))
res['cells108']['within_cell_pairs_T1D_vs'] = pairs_by
del y_real

t1 = time.time()
ix = core.Index(stratum108, K108, min_global_inc=5)
res['index108_build_s'] = time.time() - t1


def synth_labels(s):
    rg = np.random.default_rng(SEED + 777 + s)
    y = np.zeros(908, int)
    y[rg.choice(908, 298, replace=False)] = 1
    return y


# --- 1. unit checks on one synthetic fold
y = synth_labels(0)
skf = StratifiedGroupKFold(5, shuffle=True, random_state=SEED)
tr, te = next(skf.split(np.zeros(908), y, groups))
train = np.zeros(908, bool)
train[tr] = True
c = ix.rowsum(train.astype(float))
a = ix.rowsum((train & (y == 1)).astype(float))
rg = np.random.default_rng(1)
check_rows = rg.choice(np.flatnonzero(c >= 5), 200, replace=False)
N, Kp = int(train.sum()), int((train & (y == 1)).sum())
max_err_f, max_err_z = 0.0, 0.0
Nk = np.bincount(stratum108[train], minlength=K108).astype(float)
n1k = np.bincount(stratum108[train & (y == 1)], minlength=K108).astype(float)
for r in check_rows:
    occ = ix.ind[ix.indptr[r]:ix.indptr[r + 1]]
    occ_tr = occ[train[occ]]
    a_r, c_r = int((y[occ_tr] == 1).sum()), occ_tr.size
    assert a_r == a[r] and c_r == c[r]
    p_direct = fisher_exact([[a_r, Kp - a_r], [c_r - a_r, N - Kp - (c_r - a_r)]], alternative='greater')[1]
    p_fast = hypergeom.sf(a_r - 1, N, Kp, c_r)
    max_err_f = max(max_err_f, abs(np.log(p_direct) - np.log(p_fast)))
    # direct CMH
    U, V = 0.0, 0.0
    for k in np.unique(stratum108[occ_tr]):
        ck = (stratum108[occ_tr] == k).sum()
        ak = ((stratum108[occ_tr] == k) & (y[occ_tr] == 1)).sum()
        U += ak - n1k[k] * ck / Nk[k]
        if Nk[k] > 1:
            V += n1k[k] * (Nk[k] - n1k[k]) * ck * (Nk[k] - ck) / (Nk[k] ** 2 * (Nk[k] - 1))
    z_direct = (U - 0.5) / np.sqrt(V) if V > 0 else 0.0
    res.setdefault('_z_direct', []).append(z_direct)
# compare to vectorised CMH Z for the same rows
K = ix.K
st = ix.stratum
pik = np.where(Nk > 0, n1k / np.maximum(Nk, 1), 0.0)
beta = np.where(Nk > 1, n1k * (Nk - n1k) / (np.maximum(Nk, 1) ** 2 * np.maximum(Nk - 1, 1)), 0.0)
U = ix.rowsum(np.where(train, (y == 1).astype(float) - pik[st], 0.0))
occ_tr = train[ix.ind]
keys = ix.occ_key[occ_tr]
brk = np.flatnonzero(np.diff(keys)) + 1
rs = np.r_[0, brk]
rl = np.diff(np.r_[rs, keys.size]).astype(float)
rk = keys[rs]
V = np.bincount(rk // K, weights=beta[rk % K] * rl * (Nk[rk % K] - rl), minlength=ix.n)
Zv = np.where(V > 0, (U - 0.5) / np.sqrt(np.where(V > 0, V, 1)), 0.0)
max_err_z = float(np.max(np.abs(Zv[check_rows] - np.array(res.pop('_z_direct')))))
res['unit_check'] = {'n_rows_checked': 200, 'max_abs_log_p_diff_fisher_vs_scipy_fisher_exact': float(max_err_f),
                     'max_abs_Z_diff_vectorised_vs_direct_CMH': max_err_z}


# --- 3. synthetic CV with log1p(hits) score and 108 cells
def one_cv(y, seed, alphas=(1e-3, 1e-4, 1e-5), m=5):
    skf = StratifiedGroupKFold(5, shuffle=True, random_state=seed)
    S = {('M', al): np.zeros(908) for al in alphas} | {('C', al): np.zeros(908) for al in alphas}
    nsel = {k: [] for k in S}
    tt = []
    for tr, te in skf.split(np.zeros(908), y, groups):
        train = np.zeros(908, bool)
        train[tr] = True
        ta = time.time()
        for al in alphas:
            selM, _ = core.fisher_select(ix, y, train, m=m, alpha=al)
            S[('M', al)][te] = np.log1p(ix.hits(selM)[te])
            nsel[('M', al)].append(int(selM.size))
        for al in alphas:
            selC, _ = core.cmh_select(ix, y, train, m=m, alpha=al)
            S[('C', al)][te] = np.log1p(ix.hits(selC)[te])
            nsel[('C', al)].append(int(selC.size))
        tt.append(time.time() - ta)
    out = {}
    for k, s in S.items():
        out['%s_%g' % k] = {'auc': round(float(core.auc(y, s)), 4), 'strat_auc108': round(float(core.stratified_auc(y, s, stratum108)[0]), 4),
                            'corr_logdepth': round(float(np.corrcoef(s, np.log(nrows))[0, 1]), 3) if s.std() > 0 else None,
                            'n_sel': nsel[k], 'frac_zero_hits': round(float((s == 0).mean()), 3)}
    return out, tt


syn = []
t1 = time.time()
for s in range(4):
    o, tt = one_cv(synth_labels(200 + s), SEED + 200 + s)
    syn.append(o)
res['synthetic_cv_108cells_log1p'] = syn
res['synthetic_cv_s_per_run_3alphas_both_arms'] = (time.time() - t1) / 4
res['fold_times_last_run'] = tt

# --- 4. depth-subsampled representation cost (label-blind)
t1 = time.time()
NSUB = int(np.floor(ncanon.min() / 1000) * 1000)
rg = np.random.default_rng(SEED + 55)
hs = []
for i, rid in enumerate(ids):
    z = np.load(os.path.join(core.CACHE, 'rep', rid + '.npz'))
    h = z['h'][z['c']]
    hs.append(np.sort(rg.choice(h, NSUB, replace=False)))
H = np.concatenate(hs)
del hs
H.sort()
new = np.r_[True, H[1:] != H[:-1]]
st_ = np.flatnonzero(new)
cnt = np.diff(np.r_[st_, H.size])
res['subsample'] = {'N_sub_per_repertoire': NSUB, 'min_ncanon': int(ncanon.min()), 'build_s': time.time() - t1,
                    'n_unique': int(st_.size), 'n_inc_ge5': int((cnt >= 5).sum()), 'n_inc_ge10': int((cnt >= 10).sum()),
                    'nnz_inc_ge5': int(cnt[cnt >= 5].sum()),
                    'full_depth_reference': {'n_inc_ge5': 2115252, 'n_inc_ge10': 880120}}
res['maxrss_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
json.dump(res, open(os.path.join(core.OUT, 'feasibility2.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
