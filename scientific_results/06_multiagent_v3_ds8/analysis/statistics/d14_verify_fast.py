"""Verify d14_fast.BatchInstrument against the per-label reference on the same fixed folds, and time it.
Labels used: two synthetic Bernoulli labels independent of T1D, and one planted pseudo-label (planting
mechanics only; its readout is compared between implementations, NOT against any null, and not reported as an
outcome). No real-T1D readout."""
import os, sys, json, time
import numpy as np
sys.path.insert(0, '/workspace/work/statistics')
import d14_common as cm
import d14_fast as fz

t0 = time.time()
G = cm.setup()
folds = fz.fixed_folds(0)
R = len(G['ids'])
out = {'fold_sizes': [int(f.size) for f in folds]}
res = {}
for name in ('fam', 'exact'):
    part = G[name]
    depth = G['n_sub'] if name == 'fam' else G['ncanon']
    t = time.time()
    BI = fz.BatchInstrument(part, depth, folds, release=False)
    res[name + '_build_sec'] = round(time.time() - t, 1)
    rng = np.random.default_rng(14140010)
    Y = (rng.random((R, 8)) < 0.33).astype(int)
    t = time.time()
    o = BI.run(Y)
    res[name + '_batch8_sec'] = round(time.time() - t, 1)
    md, nseq = 0.0, True
    for l in (0, 1):
        S, ns = fz.cv_fixed_reference([part], depth, Y[:, l], folds)
        for a in cm.ALPHAS14:
            md = max(md, float(np.max(np.abs(S[a] - o[l]['S'][a]))))
            nseq &= (ns[a] == o[l]['nsel'][a])
    # planted label with extra part
    yp, prng = cm.perm_label(cm.SEED14 + 998)
    fc, xc, add_sub, add_can, wc, info = cm.plant(yp, prng, 10, 5.0, 0.02, 16)
    cols = fc if name == 'fam' else xc
    dep = depth + (add_sub if name == 'fam' else add_can)
    ex = cm.Part.from_lists(cols, G['stratum108'], 108)
    o2 = BI.run(yp[:, None], extras=[ex], depths=[dep])
    S, ns = fz.cv_fixed_reference([part, ex], dep, yp, folds)
    for a in cm.ALPHAS14:
        md = max(md, float(np.max(np.abs(S[a] - o2[0]['S'][a]))))
        nseq &= (ns[a] == o2[0]['nsel'][a])
    res[name + '_max_abs_score_diff'] = md
    res[name + '_nsel_equal'] = bool(nseq)
    res[name + '_PASS'] = bool(md < 1e-9 and nseq)
    print(name, res, flush=True)
    del BI
out.update(res)
out['total_sec'] = round(time.time() - t0, 1)
json.dump(out, open(os.path.join(cm.OUT, 'verify_fast.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
