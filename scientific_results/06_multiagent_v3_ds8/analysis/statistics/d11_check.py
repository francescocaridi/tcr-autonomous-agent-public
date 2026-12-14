"""D11 verification of the inherited (unchecked) d10_common machinery as copied into d11_common, BEFORE any HLA-target
readout. No HLA-target TCR readout is computed here (synthetic labels / saved D05 null labels only).
 1. one_cv_target(t, det=all True) == d05_common.one_cv(t) exactly (all score keys, nsel, folds) on synthetic labels.
 2. Exact reproduction of saved D05 within-cell null record b=0 (permuted labels, seed SEED+10000).
 3. Undetermined exclusion: scores invariant to target values assigned to undetermined repertoires.
 4. Test-fold invariance (leakage): flipping test-fold labels leaves fold statistics unchanged.
 5. perm_within (216 cells) preserves per-cell counts; undetermined untouched; planted_label margins exact.
 6. carriage() token logic.
 7. Timing of a representative unit (one full 5-fold CV, both arms, 3 alphas; single process).
Writes d11_out/check.json
"""
import os, sys, json, time
import numpy as np

sys.path.insert(0, '/workspace/work/statistics')
import d11_common as cm
import d02_core as core
import d05_common as c5   # import only (its OUT dir already exists; nothing is written)

t0 = time.time()
G = cm.setup(build_index=True)
ix = G['ix']
R = len(G['ids'])
res = {'setup_s': round(time.time() - t0, 1), 'index_rows': int(ix.n), 'pseudo_family': G['ginfo'],
       'n_keep_s4': int(G['keep_s4'].sum()), 'depth_cut': G['depth_cut']}
c5.G['ix'] = ix
c5.G['groups'] = G['groups']

# 1. equivalence on synthetic labels
rg = np.random.default_rng(cm.SEED + 111)
ys = np.zeros(R, int)
ys[rg.choice(R, 298, replace=False)] = 1
ta = time.time()
S1, n1, _, f1 = cm.one_cv_target(ys, np.ones(R, bool), cm.SEED + 111, 'MC')
res['unit_time_one_cv_both_arms_single_process_s'] = round(time.time() - ta, 2)
S2, n2, _, f2 = c5.one_cv(ys, cm.SEED + 111, 'MC')
res['eq_scores_maxabs'] = float(max(np.max(np.abs(S1[k] - S2[k])) for k in S2))
res['eq_keys_same'] = sorted(S1) == sorted(S2)
res['eq_nsel'] = n1 == n2
res['eq_folds'] = all(np.array_equal(a, b) for a, b in zip(f1, f2))
res['synthetic_C1_sauc108'] = float(cm.sauc_cells(ys, S1['C|0.0001|oe'], cm.cells_for(np.ones(R, bool)))[0])

# 2. reproduce saved D05 within-null record b=0
rec = None
for line in open('/workspace/work/statistics/d05_out/null_within.jsonl'):
    r = json.loads(line)
    if r['b'] == 0:
        rec = r
        break
seed = cm.SEED + 10000
yp = core.within_strata_permutation(G['y_t1d'], G['stratum108'], np.random.default_rng(seed))
S3, n3, _, _ = cm.one_cv_target(yp, np.ones(R, bool), seed, 'MC')
call = cm.cells_for(np.ones(R, bool))
rep = {}
for k in ('C|0.0001|oe', 'M|0.0001|oe', 'M|0.001|oe', 'C|0.001|oe', 'M|0.0001|raw'):
    mine = {'auc': float(core.auc(yp, S3[k])), 'sauc_all': float(cm.sauc_cells(yp, S3[k], call)[0])}
    rep[k] = {'mine': mine, 'd05': {q: rec['metrics'][k][q] for q in mine},
              'absdiff': max(abs(mine[q] - rec['metrics'][k][q]) for q in mine)}
res['reproduce_d05_null_b0'] = rep
res['reproduce_d05_null_b0_nsel_equal'] = all(n3[k] == rec['nsel'][k] for k in rec['nsel'])
res['reproduce_d05_null_b0_n_flipped'] = [int((yp != G['y_t1d']).sum()), rec['n_flipped']]

# 3. undetermined exclusion (A*02:01 determinability mask used only as a mask; synthetic target values)
anc = cm.carriage(G['rows'], 'A', '201')
det = anc >= 0
t1 = np.zeros(R, int)
t1[rg.choice(np.flatnonzero(det), 300, replace=False)] = 1
t2 = t1.copy()
t2[~det] = 1 - t2[~det]
Sa, na, _, fa = cm.one_cv_target(t1, det, cm.SEED + 222, 'MC')
Sb, nb, _, fb = cm.one_cv_target(t2, det, cm.SEED + 222, 'MC')
res['undet_invariance_maxabs'] = float(max(np.max(np.abs(Sa[k] - Sb[k])) for k in Sa))
res['undet_invariance_folds_equal'] = all(np.array_equal(a, b) for a, b in zip(fa, fb))
res['undet_invariance_nsel_equal'] = na == nb
res['n_det_A0201'] = int(det.sum())

# 4. test-fold invariance
te = fa[0]
train = np.zeros(R, bool)
train[np.setdiff1d(np.arange(R), te)] = True
train &= det
t3 = t1.copy()
t3[te] = 1 - t3[te]
fsa = core.fold_stats(ix, np.where(det, t1, 0), train)
fsb = core.fold_stats(ix, np.where(det, t3, 0), train)
res['testfold_invariance'] = bool(all(np.array_equal(fsa[q], fsb[q]) for q in ('cand', 'p', 'Z', 'f')))

# 5. permutation / planted checks
st216 = G['stratum216']
tp = cm.perm_within(t1, det, st216, np.random.default_rng(5))
res['perm216_counts_preserved'] = bool(np.array_equal(np.bincount(st216[det], weights=tp[det], minlength=216),
                                                      np.bincount(st216[det], weights=t1[det], minlength=216)))
res['perm216_undet_untouched'] = bool(np.array_equal(tp[~det], t1[~det]))
res['perm216_n_flipped'] = int((tp != t1).sum())
n1k = np.bincount(G['stratum108'], weights=G['y_t1d'], minlength=108).astype(int)
for om in (1.0, 4.0, np.inf):
    yl = cm.planted_label(anc, n1k, om, np.random.default_rng(9))   # asserts margins internally
res['planted_margins_exact'] = True

# 6. carriage token logic
rows = [{'A': '201;101'}, {'A': 'NA;201'}, {'A': 'NA;101'}, {'A': ''}, {'A': 'NA;NA'}, {'A': '101;2402'}, {'A': '2010;101'},
        {'A': '201;201'}]
res['carriage_tokens_ok'] = cm.carriage(rows, 'A', '201').tolist() == [1, 1, -1, -1, -1, 0, 0, 1]
res['total_s'] = round(time.time() - t0, 1)
json.dump(res, open(os.path.join(cm.OUT, 'check.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
