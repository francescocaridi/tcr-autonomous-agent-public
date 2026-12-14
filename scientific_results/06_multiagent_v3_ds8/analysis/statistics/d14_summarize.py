"""D14 calibration summary + literal gate evaluation (frozen design §8). No real-T1D readout.
Inputs: d14_out/null.jsonl, d14_out/planted.jsonl. Output: d14_out/calibration_summary.json (incl. gate)."""
import os, sys, json
import numpy as np
from scipy.stats import beta as Beta, binomtest
sys.path.insert(0, '/workspace/work/statistics')
OUT = '/workspace/work/statistics/d14_out'
LEVELS = {0: (0, 1.0, 0.02, 16), 1: (10, 3.0, 0.02, 16), 2: (10, 5.0, 0.02, 16), 3: (30, 3.0, 0.02, 16),
          4: (30, 5.0, 0.02, 16), 5: (10, 5.0, 0.02, 4)}
GATE_LEVEL = 2
ALPHA = 0.05


def cp(x, n, conf=0.95):
    a = 1 - conf
    lo = 0.0 if x == 0 else float(Beta.ppf(a / 2, x, n - x + 1))
    hi = 1.0 if x == n else float(Beta.ppf(1 - a / 2, x + 1, n - x))
    return lo, hi


def pval(obs, null):
    null = np.asarray(null, float)
    return float((1 + np.sum(null >= obs)) / (null.size + 1))


def load(p):
    return [json.loads(x) for x in open(p) if x.strip()]


nul = load(os.path.join(OUT, 'null.jsonl'))
pla = load(os.path.join(OUT, 'planted.jsonl'))
S = {'n_null': len(nul), 'null_b_unique': len({r['b'] for r in nul}) == len(nul),
     'null_npos_all_298': all(r['n_pos'] == 298 for r in nul)}
NULL = {}
for inst in ('fam', 'exact', 'fam_ctrl', 'exact_ctrl'):
    for a in ('0.0001', '0.001'):
        for mk in ('sauc_all', 'sauc_S4', 'auc'):
            v = np.array([r[inst][a][mk] for r in nul])
            NULL[(inst, a, mk)] = v
            S.setdefault('null', {})['%s|%s|%s' % (inst, a, mk)] = {
                'mean': float(v.mean()), 'sd': float(v.std(ddof=1)), 'q95': float(np.quantile(v, 0.95)),
                'max': float(v.max()), 'finite': bool(np.all(np.isfinite(v)))}
S['null_nsel_fam_mean_per_fold'] = {a: float(np.mean([np.mean(r['nsel_fam'][a]) for r in nul])) for a in ('0.0001', '0.001')}
S['null_nsel_exact_mean_per_fold'] = {a: float(np.mean([np.mean(r['nsel_exact'][a]) for r in nul])) for a in ('0.0001', '0.001')}

LV = {}
for lev in sorted(LEVELS):
    rr = sorted([r for r in pla if r['level'] == lev], key=lambda r: r['rep'])
    if not rr:
        continue
    n = len(rr)
    d = {'params': dict(zip(('k', 'rho', 'q0', 'D'), LEVELS[lev])), 'n_rep': n}
    det = {}
    for inst in ('fam', 'exact'):
        for a in ('0.0001', '0.001'):
            for mk in ('sauc_all', 'sauc_S4'):
                obs = np.array([r[inst][a][mk] for r in rr])
                ps = np.array([pval(o, NULL[(inst, a, mk)]) for o in obs])
                x = int(np.sum(ps < ALPHA))
                lo, hi = cp(x, n)
                key = '%s|%s|%s' % (inst, a, mk)
                d[key] = {'mean': float(obs.mean()), 'sd': float(obs.std(ddof=1)) if n > 1 else 0.0,
                          'effect': float(obs.mean() - NULL[(inst, a, mk)].mean()),
                          'power': x / n, 'x': x, 'cp95': [lo, hi]}
                det[key] = ps < ALPHA
    a0 = det['fam|0.0001|sauc_all']
    b0 = det['exact|0.0001|sauc_all']
    n10, n01 = int(np.sum(a0 & ~b0)), int(np.sum(~a0 & b0))
    d['paired_fam_only'], d['paired_exact_only'] = n10, n01
    d['mcnemar_exact_p'] = float(binomtest(n10, n10 + n01, 0.5).pvalue) if n10 + n01 > 0 else 1.0
    for f in ('oracle_sauc', 'n_fam_cols', 'n_exact_cols', 'mean_wit', 'mean_wit_pos', 'mean_fam_presence',
              'mean_exact_cols_per_family'):
        v = np.array([r[f] for r in rr], float)
        d['mean_' + f] = float(np.nanmean(v)) if np.any(np.isfinite(v)) else None
    d['planted_selected_per_fold_fam'] = {a: float(np.mean([np.mean(r['nplanted_sel_fam'][a]) for r in rr])) for a in ('0.0001', '0.001')}
    d['planted_selected_per_fold_exact'] = {a: float(np.mean([np.mean(r['nplanted_sel_exact'][a]) for r in rr])) for a in ('0.0001', '0.001')}
    d['nsel_fam_per_fold'] = float(np.mean([np.mean(r['nsel_fam']['0.0001']) for r in rr]))
    d['nsel_exact_per_fold'] = float(np.mean([np.mean(r['nsel_exact']['0.0001']) for r in rr]))
    LV[lev] = d
S['levels'] = LV

# ---------------- literal gate (frozen design §8)
gate = {}
chk = json.load(open(os.path.join(OUT, 'check.json')))
vf = json.load(open(os.path.join(OUT, 'verify_fast.json')))
gate['G0_implementation'] = bool(chk['A_index_equal'] and chk['B_reference_equivalence']['PASS'] and chk['C_parts_equal']
                                 and chk['D_testlabel_invariance'] and chk['E_margins_exact'] and chk['E_cols_rules']
                                 and vf['fam_PASS'] and vf['exact_PASS'] and S['null_b_unique'] and S['null_npos_all_298']
                                 and all(v['finite'] for v in S['null'].values()))
L0 = LV.get(0)
if L0 is not None:
    lo, hi = L0['fam|0.0001|sauc_all']['cp95']
    gate['G1_calibration_fam'] = {'x': L0['fam|0.0001|sauc_all']['x'], 'n': L0['n_rep'], 'cp95': [lo, hi],
                                  'pass': bool(lo <= ALPHA <= hi) and L0['n_rep'] >= 12}
    loe, hie = L0['exact|0.0001|sauc_all']['cp95']
    gate['comparator_calibration_exact'] = {'x': L0['exact|0.0001|sauc_all']['x'], 'n': L0['n_rep'], 'cp95': [loe, hie],
                                            'ok': bool(loe <= ALPHA <= hie)}
    nm, ns = S['null']['fam|0.0001|sauc_all']['mean'], S['null']['fam|0.0001|sauc_all']['sd']
    gate['G1_k0_mean_z'] = float((L0['fam|0.0001|sauc_all']['mean'] - nm) / (ns / np.sqrt(L0['n_rep'])))
else:
    gate['G1_calibration_fam'] = {'pass': False, 'note': 'k=0 level missing'}
LG = LV.get(GATE_LEVEL)
if LG is not None:
    flo, fhi = LG['fam|0.0001|sauc_all']['cp95']
    elo, ehi = LG['exact|0.0001|sauc_all']['cp95']
    gate['G2_sensitivity'] = {'x': LG['fam|0.0001|sauc_all']['x'], 'n': LG['n_rep'], 'cp95': [flo, fhi], 'pass': bool(flo >= 0.50)}
    gate['G3_gain_vs_cycle1_comparator'] = {'fam_cp_lower': flo, 'exact_cp_upper': ehi,
                                            'exact_x': LG['exact|0.0001|sauc_all']['x'], 'pass': bool(flo > ehi)}
else:
    gate['G2_sensitivity'] = {'pass': False, 'note': 'gate level missing'}
    gate['G3_gain_vs_cycle1_comparator'] = {'pass': False}
gate['GATE'] = 'PASS' if (gate['G0_implementation'] and gate['G1_calibration_fam']['pass'] and gate['G2_sensitivity']['pass']
                          and gate['G3_gain_vs_cycle1_comparator']['pass']) else 'FAIL'
S['gate'] = gate
json.dump(S, open(os.path.join(OUT, 'calibration_summary.json'), 'w'), indent=1)
print(json.dumps({'gate': gate, 'levels': {k: {kk: v[kk] for kk in ('params', 'n_rep', 'fam|0.0001|sauc_all', 'exact|0.0001|sauc_all', 'mean_oracle_sauc')} for k, v in LV.items()}}, indent=1))
