"""D14 PRE-REGISTERED cycle-3 T1D readout (frozen design §9). NOT EXECUTED IN D14 (except --dry-run).

Real mode (a LATER delegation, only after coordinator verification of the freeze):
  1) "$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/d14_run.py null 1000
  2) "$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/d14_t1d_readout.py
Refuses to run unless d14_out/calibration_summary.json has gate == PASS, the design/code sha256 equal the values in
the FIRST entry of d14_out/runlog.jsonl, and >= 1000 null records exist.
--dry-run: replaces the T1D label by a within-cell permutation (seed SEED14+99999) to test the code path; uses
whatever null records exist; writes readout_DRYRUN.json. A dry run is not a T1D readout.
"""
import os, sys, json, time
import numpy as np
from scipy.stats import norm
sys.path.insert(0, '/workspace/work/statistics')
import d14_common as cm
import d14_fast as fz
import d02_core as core

DRY = '--dry-run' in sys.argv
OUT = cm.OUT
WS = '/workspace/work/statistics'
DESIGN = '/workspace/results/statistics/D14_cycle3_frozen_design.md'
FILES = ['d14_common.py', 'd14_fast.py', 'd14_run.py', 'd14_enc.py', 'd14_build.py', 'd11_common.py', 'd02_core.py']


def pval(obs, null):
    null = np.asarray(null, float)
    return float((1 + np.sum(null >= obs)) / (null.size + 1))


def p2(obs, null):
    null = np.asarray(null, float)
    m = null.mean()
    return float((1 + np.sum(np.abs(null - m) >= abs(obs - m))) / (null.size + 1))


def main():
    t0 = time.time()
    first = json.loads(open(os.path.join(OUT, 'runlog.jsonl')).readline())
    gate = json.load(open(os.path.join(OUT, 'calibration_summary.json')))['gate']
    nul = [json.loads(x) for x in open(os.path.join(OUT, 'null.jsonl')) if x.strip()]
    if not DRY:
        assert gate['GATE'] == 'PASS', 'calibration gate not passed: T1D readout not permitted by the frozen design'
        assert cm.sha256(DESIGN) == first['design_sha256'], 'design file changed after freeze'
        for f in FILES:
            assert cm.sha256(os.path.join(WS, f)) == first['code_sha256'][f], 'code changed after freeze: ' + f
        assert len(nul) >= 1000 and len({r['b'] for r in nul}) == len(nul)
    with open(os.path.join(OUT, 'runlog.jsonl'), 'a') as fo:
        fo.write(json.dumps({'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'argv': sys.argv,
                             'readout_script_sha256': cm.sha256(os.path.abspath(__file__)), 'dry_run': DRY}) + '\n')
    G = cm.setup()
    y = G['y_t1d'].copy()
    if DRY:
        y, _ = cm.perm_label(cm.SEED14 + 99999)
    res = {'dry_run': DRY, 'n_null': len(nul)}
    # ---- primary + secondaries on partition 0
    out = {}
    for p in range(5):
        folds = fz.fixed_folds(p)
        famI = fz.BatchInstrument(G['fam'], G['n_sub'], folds, release=False)
        o = famI.run(y[:, None], ctrl_rngs=[np.random.default_rng(cm.SEED14 + 88000 + p)])[0]
        out[p] = {'fam': cm.metrics(y, o['S']), 'fam_ctrl': cm.metrics(y, o['Sctrl']),
                  'nsel': {('%g' % a): v for a, v in o['nsel'].items()}}
        if p == 0:
            S0 = o['S']
            exI = fz.BatchInstrument(G['exact'], G['ncanon'], folds, release=False)
            oe = exI.run(y[:, None])[0]
            out[p]['exact'] = cm.metrics(y, oe['S'])
            del exI
        del famI
    res['by_partition'] = out
    nv = lambda inst, a, mk: np.array([r[inst][a][mk] for r in nul])
    P1o = out[0]['fam']['0.0001']['sauc_all']
    P1n = nv('fam', '0.0001', 'sauc_all')
    res['P1'] = {'obs': P1o, 'null_mean': float(P1n.mean()), 'null_sd': float(P1n.std(ddof=1)), 'p': pval(P1o, P1n),
                 'effect': float(P1o - P1n.mean()), 'upper95_effect': float(P1o - np.quantile(P1n, 0.05))}
    s4o, s4n = out[0]['fam']['0.0001']['sauc_S4'], nv('fam', '0.0001', 'sauc_S4')
    a3o, a3n = out[0]['fam']['0.001']['sauc_all'], nv('fam', '0.001', 'sauc_all')
    cto, ctn = out[0]['fam_ctrl']['0.0001']['sauc_all'], nv('fam_ctrl', '0.0001', 'sauc_all')
    exo, exn = out[0]['exact']['0.0001']['sauc_all'], nv('exact', '0.0001', 'sauc_all')
    res['S4'] = {'obs': s4o, 'p': pval(s4o, s4n), 'effect': float(s4o - s4n.mean())}
    res['SEC_alpha1e-3'] = {'obs': a3o, 'p': pval(a3o, a3n), 'effect': float(a3o - a3n.mean())}
    res['A1_control_two_sided'] = {'obs': cto, 'p_two_sided': p2(cto, ctn), 'effect': float(cto - ctn.mean())}
    res['DESC_exact_comparator'] = {'obs': exo, 'p': pval(exo, exn), 'effect': float(exo - exn.mean())}
    res['R_partitions_1to4_mean_effect'] = float(np.mean([out[p]['fam']['0.0001']['sauc_all'] for p in range(1, 5)]) - P1n.mean())
    # ---- A2: covariate-adjusted (C2-type) logistic, adding log n_sub and clonality (secondary)
    import d05_common as c5
    g5 = c5.setup(build_index=False)
    clon = np.array([float(g5['cov'][i]['clonality_templates']) for i in g5['ids']])
    nan_clon = int(np.sum(~np.isfinite(clon)))
    clon_f = np.where(np.isfinite(clon), clon, np.nanmedian(clon))
    extra = np.column_stack([np.log(G['n_sub']), clon_f, (~np.isfinite(clon)).astype(float)])
    sd = extra.std(0)
    sd[sd == 0] = 1
    X0 = np.column_stack([g5['Xadj'], (extra - extra.mean(0)) / sd])
    s = S0[1e-4]
    z = (s - s.mean()) / s.std()
    b0, ll0, _ = c5.logit_fit(X0, y.astype(float))
    b1, ll1, H = c5.logit_fit(np.column_stack([X0, z]), y.astype(float))
    lrt = max(2 * (ll1 - ll0), 0.0)
    from scipy.stats import chi2
    res['A2_adjusted'] = {'OR_perSD': float(np.exp(b1[-1])), 'se': float(np.sqrt(np.linalg.inv(H)[-1, -1])), 'LRT': float(lrt),
                          'p_one_sided': float(chi2.sf(lrt, 1) / 2 if b1[-1] > 0 else 1 - chi2.sf(lrt, 1) / 2),
                          'n_clonality_missing_indicator': nan_clon}
    # ---- Holm over the 3 secondaries (S4, alpha 1e-3, A2)
    ps = {'S4': res['S4']['p'], 'SEC_alpha1e-3': res['SEC_alpha1e-3']['p'], 'A2': res['A2_adjusted']['p_one_sided']}
    order = sorted(ps, key=ps.get)
    run, holm = 0.0, {}
    for i, k in enumerate(order):
        run = max(run, min(1.0, (len(ps) - i) * ps[k]))
        holm[k] = run
    res['holm_secondaries'] = holm
    # ---- descriptive subgroup within-cell sAUC (no tests)
    grp = G['grp']
    for gname in ('CTRL', 'FDR', 'SDR'):
        m = (y == 1) | ((y == 0) & (grp == gname))
        res['DESC_sauc_T1D_vs_' + gname] = float(core.stratified_auc(y[m], s[m], G['stratum108'][m])[0])
    # ---- verdict (frozen §9.4)
    P1 = res['P1']
    if P1['p'] >= 0.05:
        verdict = 'WEAKENS_H-B_CALIBRATED'
    elif res['A1_control_two_sided']['p_two_sided'] < 0.05:
        verdict = 'INCONCLUSIVE_ARCHITECTURE'
    elif P1['effect'] >= 0.03 and res['S4']['effect'] >= 0.02 and res['R_partitions_1to4_mean_effect'] >= 0.02:
        verdict = 'SUPPORTS_H-B_EXPLORATORY'
    else:
        verdict = 'INCONCLUSIVE_FRAGILE'
    res['verdict'] = verdict
    res['elapsed_s'] = round(time.time() - t0, 1)
    fn = 'readout_DRYRUN.json' if DRY else 'readout_T1D.json'
    json.dump(res, open(os.path.join(OUT, fn), 'w'), indent=1)
    print(json.dumps(res, indent=1, default=str))


if __name__ == '__main__':
    main()
