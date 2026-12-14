"""D11 Part B summary: literal evaluation of the frozen pre-specification (D11_HA_prespecification.md).
Reads d11_out/{real,null}_{TA,TB,TC}.jsonl, planted_A0201.jsonl, real_TA_r*.npz and d05_out/null_within.jsonl.
Writes d11_out/HA_summary.json. Items marked POSTHOC were not pre-specified.
"""
import os, sys, json, time
import numpy as np
from scipy.stats import beta

W = '/workspace/work/statistics'
O = os.path.join(W, 'd11_out')
t0 = time.time()


def load(fn, key='id'):
    d = {}
    for line in open(os.path.join(O, fn)):
        line = line.strip()
        if line:
            r = json.loads(line)
            d[r[key]] = r
    return [d[k] for k in sorted(d)]


def pv(obs, null):
    null = np.asarray(null, float)
    return float((1 + np.sum(null >= obs)) / (null.size + 1))


def summ(x):
    x = np.asarray(x, float)
    return {'B': int(x.size), 'mean': float(x.mean()), 'sd': float(x.std(ddof=1)), 'median': float(np.median(x)),
            'q95': float(np.quantile(x, .95)), 'max': float(x.max()), 'min': float(x.min())}


def cp(k, n):
    lo = 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k))
    return [lo, hi]


OUT = {'note': 'Literal evaluation of frozen D11 pre-specification; POSTHOC items flagged.'}
KEYS = ['C|0.0001|oe', 'M|0.0001|oe', 'C|0.001|oe', 'M|0.001|oe', 'C|1e-05|oe', 'M|1e-05|oe', 'C|0.0001|raw', 'M|0.0001|raw']
MET = ['sauc216', 'sauc108', 'auc', 'sauc216_S4', 'auc_S4']


def direct(tg, nrep):
    real = load('real_%s.jsonl' % tg)
    null = load('null_%s.jsonl' % tg)
    assert len(real) == nrep and [r['r'] for r in real] == list(range(nrep))
    integ = {'n_real': len(real), 'n_null': len(null), 'null_b_complete': [r['b'] for r in null] == list(range(len(null))),
             'n_pos_det_real': real[0]['n_pos_det'], 'n_det': real[0]['n_det'],
             'null_n_pos_det_all_equal_real': all(r['n_pos_det'] == real[0]['n_pos_det'] for r in null),
             'null_n_flipped_mean': float(np.mean([r['n_flipped'] for r in null])),
             'any_nan': bool(any(not np.isfinite(r['metrics'][k][m]) for r in real + null for k in KEYS for m in MET)),
             'sec_per_run_mean': float(np.mean([r['sec'] for r in null]))}
    res = {}
    for k in KEYS:
        e = {}
        for m in MET:
            nv = np.array([r['metrics'][k][m] for r in null])
            obs = [r['metrics'][k][m] for r in real]
            s = summ(nv)
            e[m] = {'obs_rep0': obs[0], 'obs_repeats': obs, 'null': s, 'p': pv(obs[0], nv), 'effect': obs[0] - s['mean'],
                    'n_repeats_above_null_q95': int(sum(o > s['q95'] for o in obs))}
        res[k] = e
    ns = {}
    for k in ('C|0.0001|oe', 'M|0.0001|oe', 'C|0.001|oe', 'M|0.001|oe'):
        rr = np.array([np.mean(r['nsel'][k]) for r in real])
        nn = np.array([np.mean(r['nsel'][k]) for r in null])
        ns[k] = {'real_mean_per_fold_by_repeat': rr.tolist(), 'null_mean_per_fold': summ(nn)}
    return {'integrity': integ, 'readouts': res, 'nsel': ns}


# ---------------- T-A (primary)
TA = direct('TA', 5)
P1 = TA['readouts']['C|0.0001|oe']['sauc216']
S4 = TA['readouts']['C|0.0001|oe']['sauc216_S4']
crit = {'i_p_lt_0.05': P1['p'] < 0.05, 'ii_effect_ge_0.05': P1['effect'] >= 0.05,
        'iii_ge4of5_repeats_above_null_q95': P1['n_repeats_above_null_q95'] >= 4, 'iv_S4_effect_ge_0.03': S4['effect'] >= 0.03}
if all(crit.values()):
    vA = 'DETECTED'
elif P1['p'] >= 0.05 or P1['effect'] < 0.02:
    vA = 'NOT DETECTED'
else:
    vA = 'EQUIVOCAL'
TA['criteria'] = crit
TA['verdict'] = vA
# feature stability (P8)
stab = {}
for arm in ('C', 'M'):
    allsel = []
    for r in range(5):
        z = np.load(os.path.join(O, 'real_TA_r%d.npz' % r))
        allsel.append(z['sel_%s_1e4' % arm])
    a = np.concatenate(allsel)
    u, c = np.unique(a, return_counts=True)
    stab[arm] = {'distinct_ever_selected': int(u.size), 'n_selected_ge20of25': int((c >= 20).sum()),
                 'n_selected_25of25': int((c == 25).sum()), 'max_count': int(c.max()) if c.size else 0,
                 'mean_selected_per_fit': float(a.size / 25)}
TA['feature_stability_1e4'] = stab
OUT['TA_A0201'] = TA

# ---------------- secondary targets
sec = {}
for tg in ('TB', 'TC'):
    sec[tg] = direct(tg, 1)
ps = sorted([(sec[tg]['readouts']['C|0.0001|oe']['sauc216']['p'], tg) for tg in sec])
holm = {}
mx = 0.0
for i, (p, tg) in enumerate(ps):
    mx = max(mx, min(1.0, (len(ps) - i) * p))
    holm[tg] = mx
for tg in sec:
    p1 = sec[tg]['readouts']['C|0.0001|oe']['sauc216']
    s4 = sec[tg]['readouts']['C|0.0001|oe']['sauc216_S4']
    c = {'i_holm_p_lt_0.05': holm[tg] < 0.05, 'ii_effect_ge_0.05': p1['effect'] >= 0.05, 'iv_S4_effect_ge_0.03': s4['effect'] >= 0.03}
    sec[tg]['holm_p'] = holm[tg]
    sec[tg]['criteria'] = c
    sec[tg]['verdict'] = 'DETECTED' if all(c.values()) else ('NOT DETECTED' if (holm[tg] >= 0.05 or p1['effect'] < 0.02) else 'EQUIVOCAL')
OUT['TB_DQA1_0101'] = sec['TB']
OUT['TC_DPB1_0401'] = sec['TC']

# ---------------- planted curve vs saved D05 within-null
W5 = {}
for line in open(os.path.join(W, 'd05_out', 'null_within.jsonl')):
    if line.strip():
        r = json.loads(line)
        W5[r['b']] = r
assert sorted(W5) == list(range(200))
nC1 = np.array([W5[b]['metrics']['C|0.0001|oe']['sauc_all'] for b in range(200)])
nM = np.array([W5[b]['metrics']['M|0.0001|oe']['auc'] for b in range(200)])
nC3 = np.array([W5[b]['metrics']['C|0.001|oe']['sauc_all'] for b in range(200)])
nM3 = np.array([W5[b]['metrics']['M|0.001|oe']['auc'] for b in range(200)])
PL = load('planted_A0201.jsonl')
assert len(PL) == 54 and all(r['n_pos'] == 298 for r in PL)
C1_T1D_obs = 0.4894932014833127
lv = {}
for l, om in enumerate(['1.0', '2.0', '4.0', '8.0', 'inf']):
    rs = [r for r in PL if r['l'] == l]
    c1 = np.array([r['metrics']['C|0.0001|oe']['sauc_all'] for r in rs])
    pC1 = np.array([pv(x, nC1) for x in c1])
    mm = np.array([r['metrics']['M|0.0001|oe']['auc'] for r in rs])
    pM = np.array([pv(x, nM) for x in mm])
    c3 = np.array([r['metrics']['C|0.001|oe']['sauc_all'] for r in rs])
    m3 = np.array([r['metrics']['M|0.001|oe']['auc'] for r in rs])
    n = len(rs)
    k05, k025 = int((pC1 < 0.05).sum()), int((pC1 < 0.025).sum())
    lv[om] = {'n': n, 'C1_values': c1.tolist(), 'C1_mean': float(c1.mean()), 'C1_sd': float(c1.std(ddof=1)),
              'C1_effect_vs_null_mean': float(c1.mean() - nC1.mean()),
              'power05': k05 / n, 'power05_k': k05, 'power05_CI95': cp(k05, n),
              'power025': k025 / n, 'power025_k': k025, 'power025_CI95': cp(k025, n),
              'C1_p_values': pC1.tolist(),
              'mh_or_median': float(np.median([r['mh'][ 'mh_or'] for r in rs])),
              'carrier_frac_pos_mean': float(np.mean([r['mh']['carrier_frac_pos'] for r in rs])),
              'carrier_frac_neg_mean': float(np.mean([r['mh']['carrier_frac_neg'] for r in rs])),
              'nsel_C1e4_mean_per_fold': float(np.mean([np.mean(r['nsel']['C|0.0001|oe']) for r in rs])),
              'nsel_M1e4_mean_per_fold': float(np.mean([np.mean(r['nsel']['M|0.0001|oe']) for r in rs])),
              'secondary_M1e4_marginal_auc_mean': float(mm.mean()), 'secondary_M1e4_power05_vs_within_null': float((pM < 0.05).mean()),
              'secondary_C1e3_sauc_mean': float(c3.mean()), 'secondary_C1e3_effect': float(c3.mean() - nC3.mean()),
              'secondary_M1e3_marginal_auc_mean': float(m3.mean()), 'secondary_M1e3_effect_vs_within_null': float(m3.mean() - nM3.mean()),
              'POSTHOC_frac_replicates_C1_le_T1D_observed_0.4895': float((c1 <= C1_T1D_obs).mean())}
OUT['planted'] = {'null': {'C1': summ(nC1), 'crit05': float(np.sort(nC1)[190]), 'crit025': float(np.sort(nC1)[195]),
                           'M1e4_marginal_auc_within': summ(nM), 'C1e3': summ(nC3), 'M1e3_within': summ(nM3)},
                  'levels': lv, 'd05_within_null_nsel_C1e4_mean': float(np.mean([np.mean(W5[b]['nsel']['C|0.0001|oe']) for b in range(200)]))}
# calibration check (omega = 1)
c1m = lv['1.0']['C1_mean']
tol = 3 * nC1.std(ddof=1) / np.sqrt(lv['1.0']['n'])
OUT['planted']['calibration_omega1'] = {'mean': c1m, 'null_mean': float(nC1.mean()), 'tolerance': float(tol),
                                        'pass': bool(abs(c1m - nC1.mean()) <= tol)}
grid = ['1.0', '2.0', '4.0', '8.0', 'inf']
w80 = next((g for g in grid[1:] if lv[g]['power05_k'] >= 10), None)
w50 = next((g for g in grid[1:] if lv[g]['power05_k'] >= 6), None)
OUT['planted']['omega80'] = w80
OUT['planted']['omega50'] = w50

# ---------------- classification (pre-specified)
pinf = lv['inf']['power05_k']
if not OUT['planted']['calibration_omega1']['pass']:
    cls = 'PLANTED MACHINERY FLAGGED (calibration failed) - classification not interpreted'
elif vA == 'NOT DETECTED' or pinf <= 5:
    cls = 'UNINFORMATIVE'
elif vA == 'DETECTED' and pinf >= 10:
    cls = 'INFORMATIVE'
elif (vA == 'DETECTED' and 6 <= pinf <= 9) or (vA == 'EQUIVOCAL' and pinf >= 6):
    cls = 'PARTIALLY INFORMATIVE'
else:
    cls = 'UNCLASSIFIED'
OUT['classification'] = {'TA_verdict': vA, 'planted_power05_inf_k_of_12': pinf, 'class': cls}
OUT['runtime_s'] = round(time.time() - t0, 2)
json.dump(OUT, open(os.path.join(O, 'HA_summary.json'), 'w'), indent=1)

# compact print
print('TA integrity', json.dumps(TA['integrity']))
for k in ('C|0.0001|oe', 'M|0.0001|oe', 'C|0.001|oe', 'M|0.001|oe', 'C|1e-05|oe', 'C|0.0001|raw'):
    for m in MET:
        e = TA['readouts'][k][m]
        print('TA %-14s %-11s obs %.4f reps %s null %.4f sd %.4f q95 %.4f max %.4f p %.4f eff %+.4f n>q95 %d' % (
            k, m, e['obs_rep0'], ['%.3f' % x for x in e['obs_repeats']], e['null']['mean'], e['null']['sd'], e['null']['q95'],
            e['null']['max'], e['p'], e['effect'], e['n_repeats_above_null_q95']))
print('TA criteria', crit, vA)
print('TA nsel', json.dumps({k: {'real': v['real_mean_per_fold_by_repeat'], 'null_mean': v['null_mean_per_fold']['mean'],
                                 'null_max': v['null_mean_per_fold']['max']} for k, v in TA['nsel'].items()}))
print('TA stability', json.dumps(stab))
for tg in ('TB', 'TC'):
    s = sec[tg]
    print(tg, 'integrity', json.dumps(s['integrity']))
    for k in ('C|0.0001|oe', 'M|0.0001|oe', 'C|0.001|oe', 'M|0.001|oe'):
        for m in MET:
            e = s['readouts'][k][m]
            print('%s %-14s %-11s obs %.4f null %.4f sd %.4f max %.4f p %.4f eff %+.4f' % (
                tg, k, m, e['obs_rep0'], e['null']['mean'], e['null']['sd'], e['null']['max'], e['p'], e['effect']))
    print(tg, 'holm', s['holm_p'], s['criteria'], s['verdict'],
          json.dumps({k: {'real': v['real_mean_per_fold_by_repeat'], 'null_mean': v['null_mean_per_fold']['mean']} for k, v in s['nsel'].items()}))
print('planted null', json.dumps(OUT['planted']['null']['C1']), 'crit05', OUT['planted']['null']['crit05'])
for g in grid:
    e = lv[g]
    print('omega %-4s n %2d C1 mean %.4f sd %.4f eff %+.4f power05 %d/%d %s power025 %d/%d  MH-OR %.2f car pos/neg %.3f/%.3f nselC %.1f nselM %.1f | M1e4 auc %.3f pow %.2f | C1e3 eff %+.3f | M1e3 eff %+.3f | frac<=T1Dobs %.2f' % (
        g, e['n'], e['C1_mean'], e['C1_sd'], e['C1_effect_vs_null_mean'], e['power05_k'], e['n'], ['%.2f' % x for x in e['power05_CI95']],
        e['power025_k'], e['n'], e['mh_or_median'], e['carrier_frac_pos_mean'], e['carrier_frac_neg_mean'], e['nsel_C1e4_mean_per_fold'],
        e['nsel_M1e4_mean_per_fold'], e['secondary_M1e4_marginal_auc_mean'], e['secondary_M1e4_power05_vs_within_null'],
        e['secondary_C1e3_effect'], e['secondary_M1e3_effect_vs_within_null'], e['POSTHOC_frac_replicates_C1_le_T1D_observed_0.4895']))
    print('   C1 values', ['%.3f' % x for x in e['C1_values']])
print('calibration', OUT['planted']['calibration_omega1'], 'omega80', w80, 'omega50', w50)
print('CLASSIFICATION', json.dumps(OUT['classification']))
