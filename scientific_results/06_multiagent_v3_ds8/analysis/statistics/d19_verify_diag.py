"""D19 post-freeze verification of the Part-1 DIAGNOSTIC code against reference implementations (logged in
d19_out/runlog.jsonl). Uses DEVELOPMENT seeds only (no confirmation seeds; no real-T1D readout).
Checks:
 (a) part_UV + zfrom == d14_common.part_stats Z for a planted part, all 6 (pseudo-)folds
 (b) global pseudo-fold Z from fold_UV == d14_common.part_stats on the full family Part with train = all 908
 (c) unstrat_Z == d14_common.part_stats with a single stratum (K = 1) for the planted part, all folds
 (d) adjusted U' = U - g[cinv] == direct sum_i r_i (x_ij - e_ij) for 2000 random real families
 (e) re-running run_labels reproduces the saved dev record (L2, rep 0) exactly."""
import os, sys, json, time
import numpy as np
sys.path.insert(0, '/workspace/work/statistics')
import d19_common as dc
import d14_common as cm

WS = '/workspace/work/statistics'
t0 = time.time()
with open(os.path.join(dc.OUT, 'runlog.jsonl'), 'a') as f:
    f.write(json.dumps({'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'argv': sys.argv,
                        'phase': 'POST-FREEZE verification of diagnostic code (dev seeds only)',
                        'design_sha256': dc.sha256('/workspace/results/statistics/D19_cycle4_frozen_design.md'),
                        'code_sha256': {x: dc.sha256(os.path.join(WS, x)) for x in
                                        ('d19_verify_diag.py', 'd19_common.py', 'd14_common.py', 'd14_fast.py', 'd11_common.py', 'd02_core.py')}}) + '\n')
E = dc.build_engine(release=False)
G, BI = E['G'], E['BI']
st = G['stratum108']
R = st.size
out = {}
# planted label = dev L2 rep 0 (same seed as d19_dev.py)
seed = dc.SEED19 + 200000 + 1000 * 2 + 0
yp, rng = cm.perm_label(seed)
fc, xc, add_sub, add_can, wc, info = dc.plant19(yp, rng, 10, 5.0, 0.02, 16, 'star')
X = cm.Part.from_lists(fc, st, 108)
X1 = cm.Part.from_lists(fc, np.zeros(R, np.int64), 1)
da, dcm = 0.0, 0.0
for fi in range(6):
    tr = BI.F[fi]['train']
    cx, Zx, fx = cm.part_stats(X, yp, tr)
    cxu, Ux, Vx, cc = dc.part_UV(X, yp, tr)
    assert np.array_equal(cx, cxu)
    da = max(da, float(np.max(np.abs(Zx - dc.zfrom(Ux, Vx)))) if Zx.size else 0.0)
    c1, Z1, _ = cm.part_stats(X1, yp, tr)
    a = X.rowsum(((yp == 1) & tr).astype(float))[cx]
    Zu = dc.unstrat_Z(cc[cx], a, int(tr.sum()), float(yp[tr].sum()))
    dcm = max(dcm, float(np.max(np.abs(Z1 - Zu))) if Z1.size else 0.0)
out['a_partUV_vs_part_stats_maxabs'] = da
out['c_unstrat_vs_K1_part_stats_maxabs'] = dcm
# (b) global fold vs reference part_stats on the full family part
Y = yp[:, None].astype(np.float64)
U, V, Z, pik = dc.fold_UV(BI, 5, Y)
cref, Zref, fref = cm.part_stats(G['fam'], yp, np.ones(R, bool))
out['b_global_cand_equal'] = bool(np.array_equal(cref, BI.F[5]['cand']))
out['b_global_Z_vs_part_stats_maxabs'] = float(np.max(np.abs(Zref - Z[:, 0])))
# (d) adjustment term on 2000 random real families
r = yp - pik[st, 0]
g = E['Eu'] @ r
rs = np.random.default_rng(19190001).choice(BI.F[5]['cand'].size, 2000, replace=False)
fam = G['fam']
N = R
md = 0.0
for j in rs:
    row = BI.F[5]['cand'][j]
    car = fam.ind[fam.indptr[row]:fam.indptr[row + 1]]
    x = np.zeros(R)
    x[car] = 1
    c = x.sum()
    e = 1 - (1 - c / N) ** E['u']
    md = max(md, abs(float(np.sum(r * (x - e))) - float(U[j, 0] - g[E['cinv'][j]])))
out['d_adjusted_U_direct_maxabs'] = md
# (e) reproduce saved dev record (L2, rep 0)
res = dc.run_labels(Y.astype(int), extras=[X], dsub=[G['n_sub'] + add_sub])[0]
saved = [json.loads(x) for x in open(os.path.join(dc.OUT, 'dev_planted.jsonl')) if x.strip()]
saved = [s for s in saved if s['level'] == 2 and s['rep'] == 0][0]
keys = ['prod_sauc', 'K5_sauc', 'O_all_sauc', 'O_sel_sauc', 'O_all_null_sauc']
out['e_reproduce_dev_record'] = {k: [res[k], saved[k]] for k in keys}
out['e_reproduce_glob_adj'] = [res['glob_adj'], saved['glob_adj']]
out['e_PASS'] = bool(all(abs(res[k] - saved[k]) < 1e-12 for k in keys) and res['glob_adj'] == saved['glob_adj'])
out['PASS'] = bool(da < 1e-9 and dcm < 1e-9 and out['b_global_cand_equal'] and out['b_global_Z_vs_part_stats_maxabs'] < 1e-9
                   and md < 1e-6 and out['e_PASS'])
out['elapsed_s'] = round(time.time() - t0, 1)
json.dump(out, open(os.path.join(dc.OUT, 'verify_diag.json'), 'w'), indent=1)
with open(os.path.join(dc.OUT, 'runlog.jsonl'), 'a') as f:
    f.write(json.dumps({'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'argv': sys.argv, 'status': 'completed',
                        'PASS': out['PASS'], 'output_sha256': dc.sha256(os.path.join(dc.OUT, 'verify_diag.json'))}) + '\n')
print(json.dumps(out, indent=1))
