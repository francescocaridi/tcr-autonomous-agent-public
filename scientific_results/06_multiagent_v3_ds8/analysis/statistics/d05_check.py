"""D05 pre-execution implementation checks (no real-label TCR analysis).
1. Setup reproduces D02 quantities: depth cut-points, pseudo-family groups, batch flag count,
   S4 keep count, mixed cells / within-cell pairs (cell counts by label were already reported in D02 §4).
2. Leakage check on SYNTHETIC labels: changing TEST-fold labels must leave test-fold scores unchanged
   (selection uses training labels only).
3. Within-cell permutation preserves per-cell label counts.
4. C2 covariate-only logistic model converges to a finite log-likelihood (no TCR score involved).
"""
import os, sys, json, time
import numpy as np
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, '/workspace/work/statistics')
import d05_common as cm
import d02_core as core

t0 = time.time()
G = cm.setup()
y, ix = G['y'], G['ix']
R = y.size
out = {'setup_s': round(time.time() - t0, 1), 'depth_cut_rows': G['depth_cut'], 'pseudo_family': G['ginfo'],
       'n_batch_flag': int(G['batch'].sum()), 'n_S4_keep': int(G['masks']['S4'].sum()), 'n_index_rows': int(ix.n),
       'n_pos': int(y.sum()), 'n_neg': int((y == 0).sum()), 'age_knots': G['age_knots'],
       'Xadj_shape': list(G['Xadj'].shape)}
# mixed cells and pairs (label counts per cell; already reported in D02 §4)
mixed, pairs, pos_cov, neg_cov = 0, 0, 0, 0
for k in range(108):
    m = G['stratum108'] == k
    n1, n0 = int(y[m].sum()), int((y[m] == 0).sum())
    if n1 > 0 and n0 > 0:
        mixed += 1
        pairs += n1 * n0
        pos_cov += n1
        neg_cov += n0
out['mixed_cells'] = mixed
out['within_cell_pairs'] = pairs
out['pos_in_mixed'] = pos_cov
out['neg_in_mixed'] = neg_cov
for mk in ('noR0', 'S4', 'S5'):
    out['pairs_' + mk] = float(cm.sauc_cells(y, np.zeros(R), G['cells'][mk])[1])
# group study labels: confirm label is fully determined by study group (descriptive)
out['grp_label_crosstab'] = {g: [int(((G['grp'] == g) & (y == 1)).sum()), int(((G['grp'] == g) & (y == 0)).sum())]
                             for g in ('T1D', 'CTRL', 'FDR', 'SDR')}

# 2. leakage check with synthetic labels
rg = np.random.default_rng(cm.SEED + 999)
ys = np.zeros(R, int)
ys[rg.choice(R, 298, replace=False)] = 1
skf = StratifiedGroupKFold(5, shuffle=True, random_state=cm.SEED + 999)
tr, te = next(skf.split(np.zeros(R), ys, G['groups']))
train = np.zeros(R, bool)
train[tr] = True
ys2 = ys.copy()
ys2[te] = 1 - ys2[te]          # flip all test labels
res = {}
for nm, yy in (('orig', ys), ('flipped_test', ys2)):
    fs = core.fold_stats(ix, yy, train, m=5)
    sc = {}
    for arm in 'MC':
        sel, f = core.select(fs, arm, 1e-4)
        sc[arm] = np.log((ix.hits(sel) + 0.5) / (core.expected_hits(ix, f, fs['dbar']) + 0.5))[te]
    res[nm] = sc
out['leakage_check_test_scores_identical'] = {arm: bool(np.array_equal(res['orig'][arm], res['flipped_test'][arm])) for arm in 'MC'}

# 3. within-cell permutation
yp = core.within_strata_permutation(y, G['stratum108'], np.random.default_rng(1))
out['within_perm_preserves_cell_counts'] = bool(np.array_equal(np.bincount(G['stratum108'], weights=yp, minlength=108),
                                                               np.bincount(G['stratum108'], weights=y, minlength=108)))
out['within_perm_n_flipped_example'] = int((yp != y).sum())

# 4. C2 covariate-only model
b, ll0, H = cm.logit_fit(G['Xadj'], y.astype(float))
p = 1 / (1 + np.exp(-(G['Xadj'] @ b)))
out['c2_null_model'] = {'ll0': ll0, 'finite': bool(np.isfinite(ll0)), 'insample_auc_covariates_only': float(core.auc(y, p)),
                        'max_abs_coef': float(np.abs(b).max())}
out['total_s'] = round(time.time() - t0, 1)
json.dump(out, open(os.path.join(cm.OUT, 'check.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
