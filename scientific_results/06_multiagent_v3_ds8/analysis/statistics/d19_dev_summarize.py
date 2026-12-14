"""D19 Part 1: summarise development (exploratory) records -> d19_out/dev_summary.json. No real-T1D readout.
The real T1D label is used only for its per-cell margins (conditioning-efficiency diagnostic)."""
import os, sys, json
import numpy as np
from scipy.stats import beta as Beta
sys.path.insert(0, '/workspace/work/statistics')
OUT = '/workspace/work/statistics/d19_out'
T4, T5, T6 = 3.719016485455709, 4.264890793922825, 4.753424308822899


def cp(x, n):
    lo = 0.0 if x == 0 else float(Beta.ppf(0.025, x, n - x + 1))
    hi = 1.0 if x == n else float(Beta.ppf(0.975, x + 1, n - x))
    return [round(lo, 3), round(hi, 3)]


def pval(o, null):
    return (1 + np.sum(np.asarray(null) >= o)) / (len(null) + 1)


load = lambda p: [json.loads(x) for x in open(os.path.join(OUT, p)) if x.strip()]
nul = load('dev_null.jsonl')
pla = load('dev_planted.jsonl')
S = {'n_dev_null': len(nul), 'prod_equals_d14fast_maxabs': [r['prod_vs_d14fast_maxabs'] for r in nul if 'prod_vs_d14fast_maxabs' in r]}
STATS = {'C3_prod_sauc': lambda r: r['prod_sauc'], 'K5_wburden_sauc': lambda r: r['K5_sauc']}
for v in ('adj', 'unadj'):
    for k in ('K1', 'K2', 'K3', 'K4'):
        STATS['%s_%s' % (k, v)] = (lambda kk, vv: (lambda r: r['glob_' + vv][kk]))(k, v)
NULL = {s: np.array([f(r) for r in nul], float) for s, f in STATS.items()}
S['null'] = {s: {'mean': float(v.mean()), 'sd': float(v.std(ddof=1)), 'q95': float(np.quantile(v, 0.95)),
                 'cv': float(v.std(ddof=1) / v.mean()) if v.mean() else None} for s, v in NULL.items()}
S['null_selection_per_fold'] = {
    'cc108_alpha1e-4 (production)': float(np.mean([np.mean(r['nsel'][:5]) for r in nul])),
    'nocc108': float(np.mean([np.mean(r['nsel_nocc']) for r in nul])),
    'unstratified_cc': float(np.mean([np.mean(r['nsel_unstr']) for r in nul])),
    'nominal_rows_x_1e-4': 241.5}
S['null_global_count_Z_gt_T4'] = {'cc108': float(np.mean([r['glob_unadj']['K1'] for r in nul])),
                                   'cc108_adjusted': float(np.mean([r['glob_adj']['K1'] for r in nul])),
                                   'nocc108': float(np.mean([r['glob_nocc_K1'] for r in nul])),
                                   'unstratified_cc': float(np.mean([r['glob_unstr_K1'] for r in nul]))}
LV = {}
for lev in sorted({r['level'] for r in pla}):
    rr = [r for r in pla if r['level'] == lev]
    n = len(rr)
    d = {'params': rr[0]['params'], 'n': n}
    for s, f in STATS.items():
        obs = np.array([f(r) for r in rr], float)
        x = int(sum(pval(o, NULL[s]) < 0.05 for o in obs))
        d['power_' + s] = {'x': x, 'n': n, 'cp95': cp(x, n), 'mean': float(obs.mean()),
                           'effect_in_null_sd': float((obs.mean() - NULL[s].mean()) / NULL[s].std(ddof=1))}
    q95 = np.quantile(NULL['C3_prod_sauc'], 0.95)
    nm = NULL['C3_prod_sauc'].mean()
    for a in ('oracle_wit_sauc', 'oracle_pres_sauc', 'O_all_sauc', 'O_sel_sauc', 'O_all_null_sauc', 'prod_sauc'):
        v = np.array([r.get(a, np.nan) for r in rr], float)
        v = v[np.isfinite(v)] if np.any(np.isfinite(v)) else np.array([np.nan])
        d['arm_' + a] = {'mean': float(v.mean()), 'effect_vs_prod_null_mean': float(v.mean() - nm),
                         'frac_gt_prod_null_q95': float(np.mean(v > q95))}
    d['mean_wit'] = float(np.mean([r['mean_wit'] for r in rr]))
    d['mean_fam_presence'] = float(np.mean([r['mean_fam_presence'] for r in rr]))
    d['mean_n_fam_cols'] = float(np.mean([r['n_fam_cols'] for r in rr]))
    zc, zn, zu, cc, aa = [], [], [], [], []
    for r in rr:
        for p in r['pz']:
            zc += p['Zcc']; zn += p['Znocc']; zu += p['Zunstr']; cc += p['c']; aa += p['a']
    zc, zn, zu = map(np.array, (zc, zn, zu))
    d['planted_selected_per_fold'] = float(np.mean([np.mean(r['nsel_planted']) for r in rr]))
    d['total_selected_per_fold'] = float(np.mean([np.mean(r['nsel'][:5]) for r in rr]))
    if zc.size == 0 or not any(r.get('pz_glob') for r in rr):
        d['note'] = 'no planted family entered the index in some/all replicates'
        LV[str(lev)] = d
        continue
    d['planted_cv_fold_Z'] = {'n_family_folds': int(zc.size), 'train_carriers_mean': float(np.mean(cc)),
                              'train_pos_carriers_mean': float(np.mean(aa)),
                              'Zcc108': {'mean': float(zc.mean()), 'sd': float(zc.std()), 'frac_gt_T4': float(np.mean(zc > T4))},
                              'Znocc108': {'mean': float(zn.mean()), 'frac_gt_T4': float(np.mean(zn > T4))},
                              'Zunstr': {'mean': float(zu.mean()), 'sd': float(zu.std()), 'frac_gt_T4': float(np.mean(zu > T4))}}
    gc = np.concatenate([np.array(r['pz_glob']['Zcc']) for r in rr if r.get('pz_glob')])
    ga = np.concatenate([np.array(r['pz_glob']['Zadj']) for r in rr if r.get('pz_glob')])
    gu = np.concatenate([np.array(r['pz_glob']['Zunstr']) for r in rr if r.get('pz_glob')])
    d['planted_global_Z'] = {'n': int(gc.size),
                             'Zcc108': {'mean': float(gc.mean()), 'frac_gt_T4': float(np.mean(gc > T4)), 'frac_gt_T5': float(np.mean(gc > T5))},
                             'Zadj108': {'mean': float(ga.mean()), 'frac_gt_T4': float(np.mean(ga > T4)), 'frac_gt_T5': float(np.mean(ga > T5)), 'frac_gt_T6': float(np.mean(ga > T6))},
                             'Zunstr': {'mean': float(gu.mean()), 'frac_gt_T4': float(np.mean(gu > T4))}}
    d['planted_selected_per_fold'] = float(np.mean([np.mean(r['nsel_planted']) for r in rr]))
    d['total_selected_per_fold'] = float(np.mean([np.mean(r['nsel'][:5]) for r in rr]))
    LV[str(lev)] = d
S['levels'] = LV
# conditioning efficiency from T1D per-cell margins only
import d14_common as cm
import d11_common as c11
g = c11.setup(build_index=False)
y, st = g['y_t1d'], g['stratum108']
Nk = np.bincount(st, minlength=108).astype(float)
n1k = np.bincount(st, weights=y, minlength=108)
N, n1 = float(y.size), float(y.sum())
within = float(np.sum(np.where(Nk > 1, n1k * (Nk - n1k) / np.maximum(Nk - 1, 1), 0)))
marg = n1 * (N - n1) / (N - 1)
S['conditioning_efficiency'] = {'within_cell_label_variance_over_marginal': within / marg,
                                'n_cells': int((Nk > 0).sum()), 'cells_single_class': int(np.sum((Nk > 0) & ((n1k == 0) | (n1k == Nk)))),
                                'repertoires_in_single_class_cells': int(np.sum(Nk[(n1k == 0) | (n1k == Nk)]))}
json.dump(S, open(os.path.join(OUT, 'dev_summary.json'), 'w'), indent=1)
print(json.dumps(S, indent=1))
