"""D14 structural checks + label-free timing (D12 §9 item 6). No real-T1D readout of the family representation.

A  Part(exact CSR, min_inc 5) reproduces d02_core.Index arrays exactly.
B  Lean C-arm CV on the exact index reproduces the saved D05 within-cell null record b = 0 (C keys) exactly
   (this is a null-label record already in d05_out; it is the reference-pipeline equivalence check).
C  Row-block (parts) equivalence: family index split into two parts gives identical scores to one part.
D  Training statistics invariant to test-fold labels (fixed train mask, test labels flipped).
E  Planted pseudo-labels: exact T1D per-cell margins; planted columns respect incidence rules.
T  Timing of one CV run (family; exact; family+planted part) with a synthetic Bernoulli label independent of T1D.
"""
import os, sys, json, time
import numpy as np
sys.path.insert(0, '/workspace/work/statistics')
import d14_common as cm
import d02_core as core

t0 = time.time()
out = {}
G = cm.setup()
out['setup_sec'] = round(time.time() - t0, 1)
fam, ex = G['fam'], G['exact']
out['fam_index'] = {'n_rows': fam.n, 'nnz': int(fam.ind.size)}
out['exact_index'] = {'n_rows': ex.n, 'nnz': int(ex.ind.size)}
groups = G['groups']
R = len(G['ids'])

# ---- A
t = time.time()
ref = core.Index(G['stratum108'], 108, min_global_inc=5)
out['A_index_equal'] = bool(np.array_equal(ref.ind, ex.ind) and np.array_equal(ref.occ_key, ex.occ_key)
                            and np.array_equal(ref.indptr, ex.indptr))
del ref
out['A_sec'] = round(time.time() - t, 1)
print('A', out['A_index_equal'], flush=True)

# ---- B
t = time.time()
rec = None
for line in open('/workspace/work/statistics/d05_out/null_within.jsonl'):
    r = json.loads(line)
    if r['b'] == 0:
        rec = r
        break
seed = 20261203 + 10000 + 0
rng = np.random.default_rng(seed)
yp = core.within_strata_permutation(G['y_t1d'], G['stratum108'], rng)
S, nsel, _, _ = cm.cv_C([ex], G['ncanon'], yp, seed, groups, alphas=(1e-4, 1e-3, 1e-5))
m = cm.metrics(yp, S)
B = {'n_flipped': int((yp != G['y_t1d']).sum()), 'rec_n_flipped': rec['n_flipped'], 'max_abs_diff': 0.0, 'nsel_equal': True}
for a, key in ((1e-4, 'C|0.0001|oe'), (1e-3, 'C|0.001|oe'), (1e-5, 'C|1e-05|oe')):
    for mk, rk in (('sauc_all', 'sauc_all'), ('sauc_S4', 'sauc_S4'), ('auc', 'auc')):
        B['max_abs_diff'] = max(B['max_abs_diff'], abs(m['%g' % a][mk] - rec['metrics'][key][rk]))
    B['nsel_equal'] &= (nsel[a] == rec['nsel'][key])
B['C1_reproduced'] = m['0.0001']['sauc_all']
B['PASS'] = bool(B['max_abs_diff'] == 0 and B['nsel_equal'] and B['n_flipped'] == B['rec_n_flipped'])
B['sec'] = round(time.time() - t, 1)
out['B_reference_equivalence'] = B
print('B', B, flush=True)

# ---- T + C (synthetic label independent of T1D)
ysyn = (np.random.default_rng(14140003).random(R) < 0.33).astype(int)
t = time.time()
Sf, nself, _, _ = cm.cv_C([fam], G['n_sub'], ysyn, 777, groups)
out['T_fam_cv_sec'] = round(time.time() - t, 1)
out['T_fam_nsel_synthetic'] = {('%g' % a): v for a, v in nself.items()}
t = time.time()
Se, nsele, _, _ = cm.cv_C([ex], G['ncanon'], ysyn, 777, groups)
out['T_exact_cv_sec'] = round(time.time() - t, 1)
out['T_exact_nsel_synthetic'] = {('%g' % a): v for a, v in nsele.items()}
print('T', out['T_fam_cv_sec'], out['T_exact_cv_sec'], flush=True)
ip = np.load(os.path.join(cm.CACHE, 'fam_indptr.npy'))
ii = np.load(os.path.join(cm.CACHE, 'fam_indices.npy'))
h = ip.size // 2
p1 = cm.Part(ip[:h + 1], ii[:ip[h]], cm.FAM_MIN_INC, G['stratum108'], 108)
p2 = cm.Part(ip[h:] - ip[h], ii[ip[h]:], cm.FAM_MIN_INC, G['stratum108'], 108)
del ip, ii
t = time.time()
S2, nsel2, _, _ = cm.cv_C([p1, p2], G['n_sub'], ysyn, 777, groups)
out['C_parts_equal'] = bool(all(np.array_equal(S2[a], Sf[a]) for a in Sf) and nsel2 == nself)
out['C_sec'] = round(time.time() - t, 1)
del p1, p2
print('C', out['C_parts_equal'], flush=True)

# ---- D
train = np.zeros(R, bool)
train[np.random.default_rng(5).permutation(R)[:int(0.8 * R)]] = True
a1 = cm.part_stats(fam, ysyn, train)
yflip = ysyn.copy()
yflip[~train] = 1 - yflip[~train]
a2 = cm.part_stats(fam, yflip, train)
out['D_testlabel_invariance'] = bool(all(np.array_equal(u, v) for u, v in zip(a1, a2)))
print('D', out['D_testlabel_invariance'], flush=True)

# ---- E + planted timing
yp, rng = cm.perm_label(cm.SEED14 + 999)
fc, xc, add_sub, add_can, wc, info = cm.plant(yp, rng, 10, 5.0, 0.02, 12)
st = G['stratum108']
out['E_margins_exact'] = bool(np.array_equal(np.bincount(st, weights=yp, minlength=108),
                                             np.bincount(st, weights=G['y_t1d'], minlength=108)))
out['E_cols_rules'] = bool(all(c.size >= cm.FAM_MIN_INC for c in fc) and all(c.size >= 5 for c in xc))
out['E_example_info'] = info
pf = cm.Part.from_lists(fc, st, 108)
t = time.time()
Sp, nselp, ntag, _ = cm.cv_C([fam, pf], G['n_sub'] + add_sub, yp, 778, groups, tag_part=1)
out['T_fam_planted_cv_sec'] = round(time.time() - t, 1)
# NOTE: planted selection/score outcomes deliberately NOT recorded or printed before the design freeze.
del Sp, nselp, ntag
out['total_sec'] = round(time.time() - t0, 1)
json.dump(out, open(os.path.join(cm.OUT, 'check.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
