"""D05 summary of the frozen D02 §4 primary analysis: permutation p-values, Holm, effects, secondary
readouts, sensitivity analyses and LITERAL evaluation of the pre-specified decision criteria.
Reads only d05_out artifacts (real_metrics.json, real_extra.json, null_within.jsonl, null_unres.jsonl,
optional s1_real.json + null_s1.jsonl). Writes d05_out/primary_summary.json.
Permutation p = (1 + #{null >= obs}) / (B + 1)  (frozen D02 §4)."""
import os, json
import numpy as np
from scipy.stats import chi2

OUT = '/workspace/work/statistics/d05_out'
B_TARGET = {'within': 200, 'unres': 100, 's1': 100}
COV_ONLY_AUC = 0.834
real = json.load(open(os.path.join(OUT, 'real_metrics.json')))
extra = json.load(open(os.path.join(OUT, 'real_extra.json')))
MET = real['metrics_per_repeat']
met0 = MET[0]


def load(mode):
    p = os.path.join(OUT, 'null_%s.jsonl' % mode)
    if not os.path.exists(p):
        return []
    d = {}
    for line in open(p):
        line = line.strip()
        if line:
            r = json.loads(line)
            d[r['b']] = r
    return [d[b] for b in sorted(d)]


W, U, S1N = load('within'), load('unres'), load('s1')


def nv(recs, key, field, sub=None):
    if sub is None:
        return np.array([r['metrics'][key][field] for r in recs], float)
    return np.array([r['metrics'][key][field][sub] for r in recs], float)


def pp(obs, null):
    null = null[np.isfinite(null)]
    return float((1 + np.sum(null >= obs)) / (null.size + 1))


def nsum(null):
    null = null[np.isfinite(null)]
    return {'B': int(null.size), 'mean': float(null.mean()), 'sd': float(null.std(ddof=1)), 'median': float(np.median(null)),
            'q90': float(np.quantile(null, 0.9)), 'q95': float(np.quantile(null, 0.95)), 'q975': float(np.quantile(null, 0.975)),
            'min': float(null.min()), 'max': float(null.max())}


def readout(obs, null):
    return {'obs': float(obs), 'perm_p': pp(obs, null), 'effect_obs_minus_null_mean': float(obs - np.nanmean(null)), 'null': nsum(null)}


S = {'status': {'B_within': len(W), 'B_unres': len(U), 'B_s1': len(S1N),
                'within_complete': len(W) >= B_TARGET['within'], 'unres_complete': len(U) >= B_TARGET['unres'],
                'within_b_range': [W[0]['b'], W[-1]['b']] if W else None, 'unres_b_range': [U[0]['b'], U[-1]['b']] if U else None,
                'within_seeds': 'SEED+10000+b (perm and CV partition), SEED=20261203',
                'unres_seeds': 'SEED+20000+b (perm and CV partition)',
                'within_mean_sec_per_run': float(np.mean([r['sec'] for r in W])) if W else None,
                'unres_mean_sec_per_run': float(np.mean([r['sec'] for r in U])) if U else None}}
kM, kC = 'M|0.0001|oe', 'C|0.0001|oe'

# ---------------- primary family
M1 = readout(met0[kM]['auc'], nv(U, kM, 'auc'))
M1['boot95_ci_approx'] = extra['M1_boot_ci']
M1['per_repeat_obs'] = [m[kM]['auc'] for m in MET]
M1['covariate_only_auc_D02'] = COV_ONLY_AUC
C1 = readout(met0[kC]['sauc_all'], nv(W, kC, 'sauc_all'))
C1['per_repeat_obs'] = [m[kC]['sauc_all'] for m in MET]
C1['n_repeats_above_null_median'] = int(sum(v > C1['null']['median'] for v in C1['per_repeat_obs']))
ps = np.array([M1['perm_p'], C1['perm_p']])
o = np.argsort(ps)
adj = np.empty(2)
adj[o[0]] = min(1.0, 2 * ps[o[0]])
adj[o[1]] = min(1.0, max(adj[o[0]], ps[o[1]]))
M1['holm_p'], C1['holm_p'] = float(adj[0]), float(adj[1])
S['M1'], S['C1'] = M1, C1
S['min_attainable_p'] = {'within': 1 / (len(W) + 1) if W else None, 'unres': 1 / (len(U) + 1) if U else None}

# ---------------- C2 (LRT p from within-cell permutation distribution; OR per SD with nominal Wald CI)
C2 = {}
for nm, k in (('score_C', kC), ('score_M', kM)):
    c = met0[k]['c2']
    nl = nv(W, k, 'c2', 'LRT')
    ns = nv(W, k, 'c2', 'signed_root')
    C2[nm] = {'OR_perSD': c['OR_perSD'], 'OR_95CI_wald_nominal': [c['OR_lo'], c['OR_hi']], 'beta': c['beta'], 'se': c['se'],
              'LRT': c['LRT'], 'perm_p_LRT': pp(c['LRT'], nl), 'nominal_chi2_1_p': float(chi2.sf(c['LRT'], 1)),
              'supplementary_one_sided_perm_p_signed_root': pp(c['signed_root'], ns),
              'null_LRT': nsum(nl), 'per_repeat_OR': [m[k]['c2']['OR_perSD'] for m in MET],
              'per_repeat_LRT': [m[k]['c2']['LRT'] for m in MET]}
S['C2'] = C2

# ---------------- C3, C4, M2
S['C3_sauc_scoreM'] = readout(met0[kM]['sauc_all'], nv(W, kM, 'sauc_all'))
S['C3_sauc_scoreM']['per_repeat_obs'] = [m[kM]['sauc_all'] for m in MET]
C4 = {}
for g in ('FDR', 'CTRL', 'SDR'):
    nul = nv(W, kC, 'sauc_' + g)
    C4['T1D_vs_' + g] = {'obs_repeat0': met0[kC]['sauc_' + g], 'per_repeat': [m[kC]['sauc_' + g] for m in MET],
                         'null_mean_within': float(np.nanmean(nul)), 'null_sd_within': float(np.nanstd(nul, ddof=1)),
                         'descriptive_perm_p': pp(met0[kC]['sauc_' + g], nul)}
S['C4_scoreC'] = C4
S['C4_scoreC']['note'] = 'SDR included for completeness; pre-specified C4 = FDR and CTRL'
M2 = {}
for g in ('CTRL', 'FDR', 'SDR'):
    nul = nv(U, kM, 'auc_' + g)
    M2['T1D_vs_' + g] = {'obs_repeat0': met0[kM]['auc_' + g], 'per_repeat': [m[kM]['auc_' + g] for m in MET],
                         'null_mean_unres': float(np.nanmean(nul)), 'null_sd_unres': float(np.nanstd(nul, ddof=1))}
S['M2_scoreM'] = M2
S['D1'] = extra['D1_scoreM_repeat0']
S['impl_check_spearman_score_logdepth'] = extra['impl_check_spearman_score_logdepth']
S['H2_repeat0'] = {k: v[0] for k, v in extra['H2'].items()}
S['H2_adjmean_per_repeat'] = {k: [{g: e[g]['adj_mean'] for g in e} for e in v] for k, v in extra['H2'].items()}

# ---------------- sensitivity
S2 = {}
for al in ('0.001', '1e-05'):
    kc, km = 'C|%s|oe' % al, 'M|%s|oe' % al
    S2[al] = {'C1_analog': readout(met0[kc]['sauc_all'], nv(W, kc, 'sauc_all')),
              'M1_analog': readout(met0[km]['auc'], nv(U, km, 'auc')),
              'C2_scoreC': {'OR_perSD': met0[kc]['c2']['OR_perSD'], 'LRT': met0[kc]['c2']['LRT'],
                            'perm_p_LRT': pp(met0[kc]['c2']['LRT'], nv(W, kc, 'c2', 'LRT'))},
              'C2_scoreM': {'OR_perSD': met0[km]['c2']['OR_perSD'], 'LRT': met0[km]['c2']['LRT'],
                            'perm_p_LRT': pp(met0[km]['c2']['LRT'], nv(W, km, 'c2', 'LRT'))},
              'C1_analog_per_repeat': [m[kc]['sauc_all'] for m in MET]}
S['S2_alpha'] = S2
S['S3_noR0_C1'] = readout(met0[kC]['sauc_noR0'], nv(W, kC, 'sauc_noR0'))
S['S4_onePerPseudoFamily_C1'] = readout(met0[kC]['sauc_S4'], nv(W, kC, 'sauc_S4'))
S['S5_noBatchFlag_C1'] = readout(met0[kC]['sauc_S5'], nv(W, kC, 'sauc_S5'))
for nm in ('S3_noR0_C1', 'S4_onePerPseudoFamily_C1', 'S5_noBatchFlag_C1'):
    fld = {'S3_noR0_C1': 'sauc_noR0', 'S4_onePerPseudoFamily_C1': 'sauc_S4', 'S5_noBatchFlag_C1': 'sauc_S5'}[nm]
    S[nm]['per_repeat_obs'] = [m[kC][fld] for m in MET]
S['S6_raw'] = {'C1_analog': readout(met0['C|0.0001|raw']['sauc_all'], nv(W, 'C|0.0001|raw', 'sauc_all')),
               'M1_analog': readout(met0['M|0.0001|raw']['auc'], nv(U, 'M|0.0001|raw', 'auc'))}
if os.path.exists(os.path.join(OUT, 's1_real.json')) and S1N:
    s1r = json.load(open(os.path.join(OUT, 's1_real.json')))
    s1n = np.array([r['sauc_C'] for r in S1N], float)
    S['S1_subsampled_C1'] = readout(s1r['sauc_C'], s1n)
    S['S1_subsampled_C1']['above_null_q90'] = bool(s1r['sauc_C'] > np.quantile(s1n, 0.9))
    S['S1_subsampled_C1']['complete'] = len(S1N) >= B_TARGET['s1']
    S['S1_subsampled_C1']['real_info'] = s1r
else:
    S['S1_subsampled_C1'] = 'NOT RUN'

# ---------------- selections per fold
S['nsel_real'] = {k: real['nsel_per_repeat'][r][k] for r in [0] for k in real['nsel_per_repeat'][0]}
S['nsel_real_all_repeats'] = {k: [real['nsel_per_repeat'][r][k] for r in range(5)] for k in real['nsel_per_repeat'][0]}
S['nsel_null_within_mean_per_fold'] = {k: float(np.mean([np.mean(r['nsel'][k]) for r in W])) for k in W[0]['nsel']} if W else None
S['nsel_null_unres_mean_per_fold'] = {k: float(np.mean([np.mean(r['nsel'][k]) for r in U])) for k in U[0]['nsel']} if U else None
S['seq'] = extra['seq']

# ---------------- literal decision criteria (frozen D02 §4)
crit = {
    'C1_holm_p_lt_0.05': C1['holm_p'] < 0.05,
    'C1_effect_ge_0.03': C1['effect_obs_minus_null_mean'] >= 0.03,
    'C1_obs_above_null_median_in_ge4_of_5_repeats': C1['n_repeats_above_null_median'] >= 4,
    'C2_scoreC_perm_p_lt_0.05_and_OR_gt_1': (C2['score_C']['perm_p_LRT'] < 0.05) and (C2['score_C']['OR_perSD'] > 1),
    'C4_T1D_FDR_sauc_gt_0.5': C4['T1D_vs_FDR']['obs_repeat0'] > 0.5,
}
if isinstance(S['S1_subsampled_C1'], dict):
    crit['S1_obs_above_null_q90'] = S['S1_subsampled_C1']['above_null_q90']
support = all(crit.values())
c1_sig_holm = C1['holm_p'] < 0.05
c1_sig_raw = C1['perm_p'] < 0.05
weakens = (C1['holm_p'] >= 0.05) or (C1['effect_obs_minus_null_mean'] < 0.02)
weakens_rawp = (C1['perm_p'] >= 0.05) or (C1['effect_obs_minus_null_mean'] < 0.02)
inconclusive = c1_sig_holm and not support
marginal = (M1['holm_p'] < 0.05) and not support
verdict = []
if support:
    verdict.append('SUPPORT')
if inconclusive:
    verdict.append('INCONCLUSIVE')
if weakens:
    verdict.append('WEAKENS')
if marginal:
    verdict.append('MARGINAL (M1 significant, C1 not supported: association plausibly mediated/confounded by HLA/age/depth)')
S['decision'] = {'criteria_support': crit, 'support': support, 'inconclusive': inconclusive, 'weakens': weakens,
                 'weakens_if_unadjusted_C1_p_used': weakens_rawp, 'marginal': marginal,
                 'marginal_if_unadjusted_M1_p_used': (M1['perm_p'] < 0.05) and not support,
                 'verdict': verdict,
                 'M1_vs_covariate_only_auc': {'M1_obs': M1['obs'], 'covariate_only_auc': COV_ONLY_AUC,
                                              'M1_minus_cov': M1['obs'] - COV_ONLY_AUC},
                 'incomplete_nulls': [m for m, n in (('within', len(W)), ('unres', len(U))) if n < B_TARGET[m]]}
json.dump(S, open(os.path.join(OUT, 'primary_summary.json'), 'w'), indent=1)
print(json.dumps({'status': S['status'], 'M1': {k: M1[k] for k in ('obs', 'perm_p', 'holm_p', 'effect_obs_minus_null_mean', 'boot95_ci_approx', 'per_repeat_obs')},
                  'M1_null': M1['null'],
                  'C1': {k: C1[k] for k in ('obs', 'perm_p', 'holm_p', 'effect_obs_minus_null_mean', 'per_repeat_obs', 'n_repeats_above_null_median')},
                  'C1_null': C1['null'], 'C2': {k: {kk: v[kk] for kk in ('OR_perSD', 'OR_95CI_wald_nominal', 'LRT', 'perm_p_LRT', 'nominal_chi2_1_p', 'supplementary_one_sided_perm_p_signed_root')} for k, v in C2.items()},
                  'decision': S['decision']}, indent=1))
