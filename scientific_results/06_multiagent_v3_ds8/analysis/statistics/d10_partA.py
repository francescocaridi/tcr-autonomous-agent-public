"""D10 Part A: cycle-1 POST HOC corrections addendum (D07 MATERIAL-1..4, m-1..m-5) computed ONLY from saved
D05 outputs (d05_out/*.json, *.jsonl, real_oof_scores.npz; read-only) plus label-free cache quantities.
No re-run of the D05 pipeline. All quantities here are POST HOC and UNADJUSTED; the pre-specified D05 verdict is
unchanged. Writes d10_out/partA_addendum.json only.

The only new label-using computation is a covariate-level reference: the AUC of the 108-cell T1D prevalence
(in-sample and leave-one-out), i.e. the label information that within-cell permutations preserve by construction.
"""
import os, sys, json, time
import numpy as np
from scipy.stats import hypergeom, poisson

sys.path.insert(0, '/workspace/work/statistics')
import d10_common as cm
import d02_core as core

t0 = time.time()
O5 = '/workspace/work/statistics/d05_out'
real = json.load(open(os.path.join(O5, 'real_metrics.json')))
PS = json.load(open(os.path.join(O5, 'primary_summary.json')))
MET = real['metrics_per_repeat']


def load(mode):
    d = {}
    for line in open(os.path.join(O5, 'null_%s.jsonl' % mode)):
        line = line.strip()
        if line:
            r = json.loads(line)
            d[r['b']] = r
    return [d[b] for b in sorted(d)]


W, U = load('within'), load('unres')
assert len(W) == 200 and len(U) == 100


def nv(recs, key, field):
    return np.array([r['metrics'][key][field] for r in recs], float)


def summ(x):
    x = x[np.isfinite(x)]
    return {'B': int(x.size), 'mean': float(x.mean()), 'sd': float(x.std(ddof=1)), 'q05': float(np.quantile(x, .05)),
            'median': float(np.median(x)), 'q95': float(np.quantile(x, .95)), 'q975': float(np.quantile(x, .975)),
            'min': float(x.min()), 'max': float(x.max())}


def pp(obs, null):
    null = null[np.isfinite(null)]
    return float((1 + np.sum(null >= obs)) / (null.size + 1))


A = {'note': 'POST HOC, UNADJUSTED; computed from saved d05_out outputs; pre-specified verdict unchanged'}

# ------------------------------------------------ MATERIAL-1 / MATERIAL-4: within-cell readouts of Arm-M scores and
# within-null (covariate-preserving) distributions of MARGINAL AUCs = covariate-linked reference / quasi-positive control
keysM = ['M|0.001|oe', 'M|0.0001|oe', 'M|1e-05|oe', 'M|0.001|raw', 'M|0.0001|raw']
keysC = ['C|0.001|oe', 'C|0.0001|oe', 'C|1e-05|oe']
mat = {}
for k in keysM + keysC:
    e = {'obs_auc_per_repeat': [m[k]['auc'] for m in MET], 'obs_sauc_per_repeat': [m[k]['sauc_all'] for m in MET]}
    nw_auc, nw_sauc = nv(W, k, 'auc'), nv(W, k, 'sauc_all')
    e['within_null_marginal_auc'] = summ(nw_auc)
    e['within_null_sauc'] = summ(nw_sauc)
    e['perm_p_sauc_within_rep0'] = pp(MET[0][k]['sauc_all'], nw_sauc)
    e['sauc_effect_rep0'] = float(MET[0][k]['sauc_all'] - nw_sauc.mean())
    e['n_repeats_sauc_above_within_null_median'] = int(sum(v > np.median(nw_sauc) for v in e['obs_sauc_per_repeat']))
    # marginal AUC judged against the covariate-preserving null = 'beyond-cell' content of a marginal readout
    e['p_marginal_auc_vs_within_null_rep0'] = pp(MET[0][k]['auc'], nw_auc)
    e['marginal_auc_rep0_minus_within_null_mean'] = float(MET[0][k]['auc'] - nw_auc.mean())
    if k.startswith('M'):
        nu = nv(U, k, 'auc')
        e['unres_null_marginal_auc'] = summ(nu)
        e['p_marginal_auc_vs_unres_null_rep0'] = pp(MET[0][k]['auc'], nu)
        e['within_minus_unres_null_mean_auc'] = float(nw_auc.mean() - nu.mean())
    mat[k] = e
A['MATERIAL1_4_readouts'] = mat
A['C2_alpha1e-3_from_D05'] = PS['S2_alpha']['0.001']['C2_scoreM']

# ------------------------------------------------ covariate-linked label information preserved by within-cell nulls
G = cm.setup(build_index=False)
y, st = G['y_t1d'], G['stratum108']
n_k = np.bincount(st, minlength=108).astype(float)
p_k = np.bincount(st, weights=y, minlength=108)
prev_in = (p_k / np.maximum(n_k, 1))[st]
with np.errstate(divide='ignore', invalid='ignore'):
    prev_loo = np.where(n_k[st] > 1, (p_k[st] - y) / (n_k[st] - 1), np.nan)
ok = np.isfinite(prev_loo)
A['cell_prevalence_reference'] = {
    'auc_in_sample_108cell_prevalence': float(core.auc(y, prev_in)),
    'auc_leave_one_out_108cell_prevalence': float(core.auc(y[ok], prev_loo[ok])), 'n_loo': int(ok.sum()),
    'note': 'AUC of a cell-constant score is invariant under within-cell permutation: every within-null label vector '
            'carries exactly this much covariate-cell label information (label-using covariate computation).'}

# ------------------------------------------------ selection-count dispersion (m-2, MATERIAL-4); descriptive only
selc = {}
for k in W[0]['nsel']:
    real_all = np.array(real['nsel_per_repeat'][0][k], float)
    real25 = np.array([real['nsel_per_repeat'][r][k] for r in range(5)], float)
    wmean = np.array([np.mean(r['nsel'][k]) for r in W])
    e = {'real_rep0_folds': real_all.tolist(), 'real_rep0_mean': float(real_all.mean()),
         'real_25fold_mean': float(real25.mean()), 'real_repeat_means': real25.mean(1).tolist(),
         'within_null_runmean': summ(wmean),
         'descr_frac_within_runs_ge_real_rep0_mean': float(np.mean(wmean >= real_all.mean())),
         'descr_frac_within_runs_ge_real_25fold_mean': float(np.mean(wmean >= real25.mean()))}
    if k in U[0]['nsel']:
        umean = np.array([np.mean(r['nsel'][k]) for r in U])
        e['unres_null_runmean'] = summ(umean)
        e['excess_real25_over_unres'] = float(real25.mean() - umean.mean())
        e['excess_within_over_unres'] = float(wmean.mean() - umean.mean())
        e['share_of_excess_reproduced_by_within'] = float((wmean.mean() - umean.mean()) / (real25.mean() - umean.mean()))
    selc[k] = e
A['selection_counts'] = selc

# ------------------------------------------------ MATERIAL-2: power / detectability under a location-shift model


def power_block(obs, null, levels):
    null = np.sort(null[np.isfinite(null)])
    B = null.size
    out = {'obs': float(obs), 'B': B}
    for lv in levels:
        # p = (1 + #null >= obs)/(B+1) < lv  <=>  #null >= obs <= kmax
        kmax = int(np.floor(lv * (B + 1) - 1 - 1e-12))
        crit = float(null[B - 1 - kmax]) if kmax >= 0 else float('inf')   # need obs > crit (strictly above the (kmax+1)-th largest)
        grid = np.round(np.arange(0, 0.2001, 0.005), 3)
        pw = [float(np.mean(null + d > crit)) for d in grid]
        first = lambda q: next((float(g) for g, p in zip(grid, pw) if p >= q), None)
        out['level_%g' % lv] = {'kmax_exceedances': kmax, 'critical_value': crit, 'critical_minus_null_mean': crit - float(null.mean()),
                                'shift_for_power50': first(0.5), 'shift_for_power80': first(0.8), 'shift_for_power90': first(0.9),
                                'power_curve': dict(zip([str(g) for g in grid], pw))}
    out['one_sided_95_upper_bound_shift'] = float(obs - np.quantile(null, 0.05))
    out['one_sided_95_upper_bound_effect_vs_null_mean'] = float(obs - np.quantile(null, 0.05))  # shift == effect under shift model
    out['P_obs_or_lower_given_shift'] = {str(d): float(np.mean(null + d <= obs)) for d in (0.03, 0.04, 0.05, 0.06, 0.08)}
    return out


A['MATERIAL2_power'] = {
    'C1': power_block(PS['C1']['obs'], nv(W, 'C|0.0001|oe', 'sauc_all'), (0.05, 0.025)),
    'M1': power_block(PS['M1']['obs'], nv(U, 'M|0.0001|oe', 'auc'), (0.05, 0.025)),
    'assumption': 'location-shift model: the alternative distribution of the readout is the permutation null shifted '
                  'by delta (same dispersion). Holm level 0.025 applies when the other primary test is not significant.'}

# ------------------------------------------------ m-3: Jensen versus winner's-curse for the negative mean O/E offset
z = np.load(os.path.join(O5, 'real_oof_scores.npz'))
keys = list(z['keys'])
sc = z['scores']   # (5, nkeys, R)
jen = {}
for arm in 'MC':
    for al in ('0.0001', '0.001'):
        ko, kr = '%s|%s|oe' % (arm, al), '%s|%s|raw' % (arm, al)
        io, ir = keys.index(ko), keys.index(kr)
        per = []
        for r in range(5):
            oe, raw = sc[r, io], sc[r, ir]
            h = np.rint(np.expm1(raw))
            E = (h + 0.5) / np.exp(oe) - 0.5
            kk = np.arange(0, 400)[:, None]
            pm = poisson.pmf(kk, np.maximum(E, 1e-12)[None, :])
            jexp = (pm * np.log((kk + 0.5) / (E[None, :] + 0.5))).sum(0)
            per.append({'mean_hits': float(h.mean()), 'mean_expected_E': float(E.mean()), 'ratio_hits_over_E': float(h.mean() / E.mean()),
                        'mean_oe_score': float(oe.mean()), 'poisson_jensen_expected_mean_score_if_hits_eq_E': float(jexp.mean())})
        jen[ko] = per
A['m3_jensen_vs_winners_curse'] = {'per_key_per_repeat': jen,
                                   'note': 'Pooled over all 908 repertoires; labels not used. If mean hits ~= mean E and the mean '
                                           'score ~= the Poisson-Jensen expectation, the offset is a Jensen effect; mean hits < mean E '
                                           'indicates winner\'s-curse shrinkage of training incidence.'}

# ------------------------------------------------ m-5: code hashes; BH family includes unreachable rows (Tarone count)
files = ['d02_core.py', 'd05_common.py', 'd05_null.py', 'd05_s1.py', 'd05_real.py', 'd05_summarize.py']
W_ = '/workspace/work/statistics'
A['m5_code_hashes_posthoc'] = {f: {'sha256': cm.sha256(os.path.join(W_, f)), 'mtime': time.strftime('%Y-%m-%dT%H:%M:%S', time.localtime(os.path.getmtime(os.path.join(W_, f))))}
                               for f in files}
A['m5_output_mtimes'] = {f: time.strftime('%Y-%m-%dT%H:%M:%S', time.localtime(os.path.getmtime(os.path.join(O5, f))))
                         for f in ('null_within.jsonl', 'null_unres.jsonl', 'null_s1.jsonl', 'real_metrics.json')}
indptr = np.load(os.path.join(core.CACHE, 'pub_indptr.npy'))
cnt = np.diff(indptr)
c = cnt[cnt >= 5]
uc, ucount = np.unique(c, return_counts=True)
NR, NP = 908, 298
pmin_u = hypergeom.sf(uc - 1, NR, NP, uc)          # all carriers positive: minimal attainable one-sided Fisher p
order = np.argsort(pmin_u)
cum = np.cumsum(ucount[order])
pm_sorted = pmin_u[order]
alpha = 0.05
k = 1
while True:
    mk = int(ucount[pmin_u <= alpha / k].sum())
    if mk <= k:
        break
    k += 1
tar = {'n_candidates': int(c.size), 'tarone_k': k, 'tarone_threshold': alpha / k,
       'n_rows_attainable_below_threshold': int(ucount[pmin_u <= alpha / k].sum()),
       'min_incidence_testable': int(uc[pmin_u <= alpha / k].min()) if (pmin_u <= alpha / k).any() else None,
       'observed_min_fisher_p_D05': PS['seq']['min_p_M'],
       'min_p_passes_tarone_bonferroni': bool(PS['seq']['min_p_M'] <= alpha / k),
       'n_rows_pmin_le_2.4e-8': int(ucount[pmin_u <= 0.05 / c.size].sum()),
       'n_rows_unreachable_at_BH_rank1_threshold': int(ucount[pmin_u > 0.05 / c.size].sum()),
       'note': 'Label-free: minimal attainable Fisher p depends only on the incidence margin and the 298/908 label margin. '
               'Arm C minimal attainable p depends on cell composition and was not computed.'}
A['m5_tarone'] = tar
A['runtime_s'] = round(time.time() - t0, 1)
json.dump(A, open(os.path.join(cm.OUT, 'partA_addendum.json'), 'w'), indent=1)
pr = {k: {kk: mat[k][kk] for kk in ('obs_auc_per_repeat', 'obs_sauc_per_repeat', 'perm_p_sauc_within_rep0', 'p_marginal_auc_vs_within_null_rep0')} for k in mat}
print(json.dumps(pr, indent=0))
print(json.dumps({k: {'within_auc_mean': mat[k]['within_null_marginal_auc']['mean'], 'within_auc_sd': mat[k]['within_null_marginal_auc']['sd'],
                      'within_auc_q95': mat[k]['within_null_marginal_auc']['q95'], 'within_auc_max': mat[k]['within_null_marginal_auc']['max'],
                      'unres_mean': mat[k].get('unres_null_marginal_auc', {}).get('mean')} for k in mat}, indent=0))
print(json.dumps(A['cell_prevalence_reference']))
print(json.dumps({k: {kk: v for kk, v in e.items() if kk not in ('real_rep0_folds',)} for k, e in selc.items()}, indent=0))
print(json.dumps({k: {kk: (v if kk != 'power_curve' else None) for kk, v in A['MATERIAL2_power'][k]['level_0.05'].items()} for k in ('C1', 'M1')}))
print(json.dumps({k: {kk: (v if kk != 'power_curve' else None) for kk, v in A['MATERIAL2_power'][k]['level_0.025'].items()} for k in ('C1', 'M1')}))
print(json.dumps({k: {'ub': A['MATERIAL2_power'][k]['one_sided_95_upper_bound_shift'], 'P': A['MATERIAL2_power'][k]['P_obs_or_lower_given_shift']} for k in ('C1', 'M1')}))
print(json.dumps({k: v[0] for k, v in jen.items()}))
print(json.dumps(tar))
print('runtime', A['runtime_s'])
