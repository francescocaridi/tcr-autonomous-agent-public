"""D11 Part A: LIGHT integrity check of inherited d10_out/partA_addendum.json against its script and against the
saved D05 outputs. Independent re-derivation (own code, not d10 functions) of a handful of key numbers.
No D05 pipeline re-run; no new TCR analysis; reads d05_out/ and d10_out/ only; writes d11_out/partA_check.json.
"""
import os, sys, json, time, hashlib
import numpy as np

W = '/workspace/work/statistics'
O5 = os.path.join(W, 'd05_out')
O10 = os.path.join(W, 'd10_out')
OUT = os.path.join(W, 'd11_out')
os.makedirs(OUT, exist_ok=True)
t0 = time.time()


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def mt(p):
    return time.strftime('%Y-%m-%dT%H:%M:%S', time.localtime(os.path.getmtime(p)))


A = json.load(open(os.path.join(O10, 'partA_addendum.json')))
PS = json.load(open(os.path.join(O5, 'primary_summary.json')))
REAL = json.load(open(os.path.join(O5, 'real_metrics.json')))
res = {'files': {f: {'sha256': sha(os.path.join(W, f)), 'mtime': mt(os.path.join(W, f))}
                 for f in ('d10_partA.py', 'd10_common.py', 'd10_out/partA_addendum.json')}}
res['primary_summary_keys'] = list(PS.keys())
res['real_metrics_keys'] = list(REAL.keys())

# 1. D05 code unchanged since D10 recorded the hashes
hc = {}
for f, v in A['m5_code_hashes_posthoc'].items():
    hc[f] = (sha(os.path.join(W, f)) == v['sha256'])
res['d05_code_hash_match_now_vs_d10_record'] = hc
# 2. json sanity: finite numbers only
bad = []


def walk(o, path=''):
    if isinstance(o, dict):
        for k, v in o.items():
            walk(v, path + '/' + str(k))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            walk(v, path + '[%d]' % i)
    elif isinstance(o, float) and not np.isfinite(o):
        bad.append(path)


walk(A)
res['nonfinite_paths'] = bad[:20]
res['n_nonfinite'] = len(bad)


# 3. independent re-derivation from raw jsonl
def load(mode):
    d = {}
    for line in open(os.path.join(O5, 'null_%s.jsonl' % mode)):
        line = line.strip()
        if line:
            r = json.loads(line)
            d[r['b']] = r
    return d


Wn, Un = load('within'), load('unres')
res['n_within'], res['n_unres'] = len(Wn), len(Un)
res['within_b_complete'] = sorted(Wn) == list(range(200))
res['unres_b_complete'] = sorted(Un) == list(range(100))
MET = REAL['metrics_per_repeat']
chk = {}
for k in ('M|0.001|oe', 'C|0.0001|oe', 'M|0.0001|oe'):
    wa = np.array([Wn[b]['metrics'][k]['auc'] for b in range(200)])
    ws = np.array([Wn[b]['metrics'][k]['sauc_all'] for b in range(200)])
    o_auc, o_s = MET[0][k]['auc'], MET[0][k]['sauc_all']
    mine = {'within_auc_mean': float(wa.mean()), 'within_auc_sd': float(wa.std(ddof=1)),
            'p_auc_vs_within': float((1 + (wa >= o_auc).sum()) / 201), 'p_sauc_within': float((1 + (ws >= o_s).sum()) / 201),
            'sauc_null_mean': float(ws.mean())}
    d10 = A['MATERIAL1_4_readouts'][k]
    theirs = {'within_auc_mean': d10['within_null_marginal_auc']['mean'], 'within_auc_sd': d10['within_null_marginal_auc']['sd'],
              'p_auc_vs_within': d10['p_marginal_auc_vs_within_null_rep0'], 'p_sauc_within': d10['perm_p_sauc_within_rep0'],
              'sauc_null_mean': d10['within_null_sauc']['mean']}
    chk[k] = {'mine': mine, 'd10': theirs, 'max_abs_diff': float(max(abs(mine[q] - theirs[q]) for q in mine))}
res['rederive_material1_4'] = chk
# C1 / M1 obs agree with D05 primary summary
res['C1_obs_d05_vs_d10'] = [PS['C1']['obs'] if 'obs' in PS['C1'] else None, A['MATERIAL2_power']['C1']['obs']]
res['M1_obs_d05_vs_d10'] = [PS['M1']['obs'] if 'obs' in PS['M1'] else None, A['MATERIAL2_power']['M1']['obs']]
# power: critical value at level .05 = 10th largest of 200 within-null C1 values; UB = obs - q05
ws = np.sort(np.array([Wn[b]['metrics']['C|0.0001|oe']['sauc_all'] for b in range(200)]))
crit05 = float(ws[200 - 10])
crit025 = float(ws[200 - 5])
obs = MET[0]['C|0.0001|oe']['sauc_all']
# brute-force check of the critical value definition: smallest obs grid value with p<.05 must exceed crit05
p_at = lambda x: (1 + (ws >= x).sum()) / 201
res['power_rederive'] = {'crit05_mine': crit05, 'crit05_d10': A['MATERIAL2_power']['C1']['level_0.05']['critical_value'],
                         'crit025_mine': crit025, 'crit025_d10': A['MATERIAL2_power']['C1']['level_0.025']['critical_value'],
                         'p_at_crit05': float(p_at(crit05)), 'p_just_above_crit05': float(p_at(crit05 + 1e-9)),
                         'p_at_crit025': float(p_at(crit025)), 'p_just_above_crit025': float(p_at(crit025 + 1e-9)),
                         'ub_mine': float(obs - np.quantile(ws, 0.05)),
                         'ub_d10': A['MATERIAL2_power']['C1']['one_sided_95_upper_bound_shift'],
                         'power50_shift_mine': float(next(d for d in np.round(np.arange(0, .2001, .005), 3) if np.mean(ws + d > crit05) >= .5))}
# selection-count share (m-2) for M|0.0001|oe
real25 = np.array([REAL['nsel_per_repeat'][r]['M|0.0001|oe'] for r in range(5)], float).mean()
wm = np.mean([np.mean(Wn[b]['nsel']['M|0.0001|oe']) for b in range(200)])
um = np.mean([np.mean(Un[b]['nsel']['M|0.0001|oe']) for b in range(100)])
res['m2_share_mine'] = float((wm - um) / (real25 - um))
res['m2_share_d10'] = A['selection_counts']['M|0.0001|oe']['share_of_excess_reproduced_by_within']
res['runtime_s'] = round(time.time() - t0, 2)
json.dump(res, open(os.path.join(OUT, 'partA_check.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
