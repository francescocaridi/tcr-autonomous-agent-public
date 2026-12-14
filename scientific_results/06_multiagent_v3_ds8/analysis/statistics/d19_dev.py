"""D19 Part 1 DEVELOPMENT runner (exploratory diagnosis; pre-freeze). NO real-T1D readout.
Labels: within-108-cell permutations of T1D (dev null) or such permutations with planted families (dev planted).
Development seeds (disjoint from every cycle-3 seed and from the post-freeze confirmation seeds):
  dev null b      : SEED19 + 100000 + b
  dev planted l,j : SEED19 + 200000 + 1000*l + j
usage: d19_dev.py null B | d19_dev.py planted NREP L...   -> d19_out/dev_null.jsonl | dev_planted.jsonl
The first null batch also checks the production score against d14_fast.BatchInstrument.run (max |diff| recorded).
"""
import os, sys, json, time
import numpy as np
from multiprocessing import get_context
sys.path.insert(0, '/workspace/work/statistics')
import d19_common as dc
import d14_common as cm
import d11_common as c11

DEV_LEVELS = {2: (10, 5.0, 0.02, 16, 'star'), 4: (30, 5.0, 0.02, 16, 'star'),
              # descriptive extension (exploratory, development seeds; added after the L2/L4 development summary):
              10: (10, 5.0, 0.02, 16, 'multi2'),    # off-model: members vary at 2 positions (4x4)
              11: (10, 5.0, 0.02, 16, 'hub'),       # off-model: hub member takes 50 % of witnesses
              12: (10, 5.0, 0.01, 16, 'star'),      # off-model: typical index-sized families (presence ~ 12-20)
              13: (100, 2.0, 0.02, 16, 'star'),     # D18 plausible region: many families, rho 2, pi1 ~ 4 %
              14: (300, 2.0, 0.01, 16, 'star')}     # D18 plausible region: many families, rho 2, pi1 ~ 2 %
NW, BATCH = 2, 8
WS = '/workspace/work/statistics'
FILES = ['d19_common.py', 'd19_dev.py', 'd14_common.py', 'd14_fast.py', 'd11_common.py', 'd02_core.py']


def clean(o):
    o = dict(o)
    o.pop('_prod_score', None)
    return o


def null_job(bs):
    labs = [cm.perm_label(dc.SEED19 + 100000 + b)[0] for b in bs]
    Y = np.stack(labs, 1)
    t = time.time()
    res = dc.run_labels(Y)
    chk = None
    if bs[0] == 0:
        ref = dc.E['BI'].run(Y, alphas=(1e-4,))
        chk = float(max(np.max(np.abs(ref[l]['S'][1e-4] - res[l]['_prod_score'])) for l in range(len(bs))))
    recs = []
    for l, b in enumerate(bs):
        r = clean(res[l])
        r.update({'kind': 'dev_null', 'b': int(b), 'seed': dc.SEED19 + 100000 + b, 'n_pos': int(Y[:, l].sum()),
                  'sec_batch': round(time.time() - t, 1)})
        if chk is not None and l == 0:
            r['prod_vs_d14fast_maxabs'] = chk
        recs.append(r)
    return recs


def planted_job(args):
    lev, js = args
    k, rho, q0, D, shape = DEV_LEVELS[lev]
    G = cm.G
    st = G['stratum108']
    labs, exf, dpf, infos = [], [], [], []
    for j in js:
        seed = dc.SEED19 + 200000 + 1000 * lev + j
        yp, rng = cm.perm_label(seed)
        fc, xc, add_sub, add_can, wc, info = dc.plant19(yp, rng, k, rho, q0, D, shape)
        labs.append(yp)
        X = cm.Part.from_lists(fc, st, 108)
        exf.append(X)
        dpf.append(G['n_sub'] + add_sub)
        pres = X.hits(np.arange(X.n)) if X.n else np.zeros(yp.size)
        infos.append({'seed': seed, 'oracle_wit_sauc': dc.sauc(yp, wc), 'oracle_pres_sauc': dc.sauc(yp, pres),
                      'n_fam_cols': len(fc), 'mean_wit': float(np.mean([i['n_wit'] for i in info])),
                      'mean_wit_pos': float(np.mean([i['n_wit_pos'] for i in info])),
                      'mean_fam_presence': float(np.mean([i['n_fam_pres'] for i in info]))})
    Y = np.stack(labs, 1)
    t = time.time()
    res = dc.run_labels(Y, extras=exf, dsub=dpf)
    recs = []
    for l, j in enumerate(js):
        r = clean(res[l])
        r.update({'kind': 'dev_planted', 'level': int(lev), 'rep': int(j), 'params': list(DEV_LEVELS[lev]),
                  **infos[l], 'sec_batch': round(time.time() - t, 1)})
        recs.append(r)
    return recs


def main():
    mode = sys.argv[1]
    t0 = time.time()
    with open(os.path.join(dc.OUT, 'devlog.jsonl'), 'a') as f:
        f.write(json.dumps({'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'argv': sys.argv,
                            'phase': 'DEVELOPMENT (pre-freeze, exploratory)',
                            'code_sha256': {x: dc.sha256(os.path.join(WS, x)) for x in FILES}}) + '\n')
    dc.build_engine()
    print('setup', round(time.time() - t0, 1), flush=True)
    if mode == 'null':
        B = int(sys.argv[2])
        path = os.path.join(dc.OUT, 'dev_null.jsonl')
        done = {json.loads(x)['b'] for x in open(path) if x.strip()} if os.path.exists(path) else set()
        todo = [b for b in range(B) if b not in done]
        jobs = [todo[i:i + BATCH] for i in range(0, len(todo), BATCH)]
        fn = null_job
    else:
        nrep = int(sys.argv[2])
        levs = [int(x) for x in sys.argv[3:]]
        path = os.path.join(dc.OUT, 'dev_planted.jsonl')
        done = {(json.loads(x)['level'], json.loads(x)['rep']) for x in open(path) if x.strip()} if os.path.exists(path) else set()
        jobs = []
        for lev in levs:
            todo = [j for j in range(nrep) if (lev, j) not in done]
            jobs += [(lev, todo[i:i + BATCH]) for i in range(0, len(todo), BATCH)]
        fn = planted_job
    print(mode, 'jobs', len(jobs), flush=True)
    n = 0
    with get_context('fork').Pool(NW) as pool, open(path, 'a') as fo:
        for recs in pool.imap_unordered(fn, jobs):
            for r in recs:
                fo.write(json.dumps(r) + '\n')
            fo.flush()
            n += 1
            print('job', n, '/', len(jobs), 'elapsed', round(time.time() - t0, 1), flush=True)
    with open(os.path.join(dc.OUT, 'devlog.jsonl'), 'a') as f:
        f.write(json.dumps({'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'argv': sys.argv,
                            'status': 'completed', 'jobs': len(jobs), 'elapsed_s': round(time.time() - t0, 1)}) + '\n')
    print('DONE', round(time.time() - t0, 1), flush=True)


if __name__ == '__main__':
    main()
