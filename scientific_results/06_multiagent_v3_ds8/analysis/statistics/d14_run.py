"""D14 cycle-3 calibration runner (frozen design: results/statistics/D14_cycle3_frozen_design.md).

NO real-T1D readout: every label evaluated here is a within-108-cell permutation of the T1D label (null) or such a
permutation with planted synthetic families (calibration). The T1D label enters only as per-cell margins.

usage: d14_run.py null B            -> d14_out/null.jsonl     (b = 0..B-1; both instruments; paired labels)
       d14_run.py planted NREP L..  -> d14_out/planted.jsonl  (levels L from LEVELS; replicates 0..NREP-1)
Resumable: records already in the JSONL are skipped. 2 worker processes (fork), batches of 8 labels.
"""
import os, sys, json, time
import numpy as np
from multiprocessing import get_context
sys.path.insert(0, '/workspace/work/statistics')
import d14_common as cm
import d14_fast as fz
import d11_common as c11

# level: (k families, rho, q0, D)
LEVELS = {0: (0, 1.0, 0.02, 16), 1: (10, 3.0, 0.02, 16), 2: (10, 5.0, 0.02, 16), 3: (30, 3.0, 0.02, 16),
          4: (30, 5.0, 0.02, 16), 5: (10, 5.0, 0.02, 4)}
GATE_LEVEL = 2
NW = 2
BATCH = 8
FILES = ['d14_common.py', 'd14_fast.py', 'd14_run.py', 'd14_enc.py', 'd14_build.py', 'd11_common.py', 'd02_core.py']
DESIGN = '/workspace/results/statistics/D14_cycle3_frozen_design.md'
W = {}


def metr(y, S):
    return cm.metrics(y, S)


def null_job(bs):
    G = cm.G
    labs, rngs_f, rngs_e = [], [], []
    for b in bs:
        yp, _ = cm.perm_label(cm.SEED14 + 10000 + b)
        labs.append(yp)
        rngs_f.append(np.random.default_rng(cm.SEED14 + 30000 + b))
        rngs_e.append(np.random.default_rng(cm.SEED14 + 40000 + b))
    Y = np.stack(labs, 1)
    t = time.time()
    of = W['fam'].run(Y, ctrl_rngs=rngs_f)
    oe = W['exact'].run(Y, ctrl_rngs=rngs_e)
    recs = []
    for l, b in enumerate(bs):
        y = Y[:, l]
        recs.append({'kind': 'null', 'b': int(b), 'seed': cm.SEED14 + 10000 + b,
                     'n_flipped': int((y != G['y_t1d']).sum()), 'n_pos': int(y.sum()),
                     'fam': metr(y, of[l]['S']), 'fam_ctrl': metr(y, of[l]['Sctrl']),
                     'exact': metr(y, oe[l]['S']), 'exact_ctrl': metr(y, oe[l]['Sctrl']),
                     'nsel_fam': {('%g' % a): v for a, v in of[l]['nsel'].items()},
                     'nsel_exact': {('%g' % a): v for a, v in oe[l]['nsel'].items()},
                     'sec_batch': round(time.time() - t, 1)})
    return recs


def planted_job(args):
    lev, js = args
    k, rho, q0, D = LEVELS[lev]
    G = cm.G
    st = G['stratum108']
    labs, exf, exe, dpf, dpe, infos = [], [], [], [], [], []
    for j in js:
        seed = cm.SEED14 + 60000 + 1000 * lev + j
        yp, rng = cm.perm_label(seed)
        fc, xc, add_sub, add_can, wc, info = cm.plant(yp, rng, k, rho, q0, D)
        labs.append(yp)
        exf.append(cm.Part.from_lists(fc, st, 108))
        exe.append(cm.Part.from_lists(xc, st, 108))
        dpf.append(G['n_sub'] + add_sub)
        dpe.append(G['ncanon'] + add_can)
        orac = float(c11.sauc_cells(yp, wc, G['cells_all'])[0]) if k > 0 else float('nan')
        wit_pos = float(np.mean([i['n_wit_pos'] for i in info])) if info else 0.0
        wit = float(np.mean([i['n_wit'] for i in info])) if info else 0.0
        pres = float(np.mean([i['n_fam_pres'] for i in info])) if info else 0.0
        infos.append({'seed': seed, 'oracle_sauc': orac, 'n_fam_cols': len(fc), 'n_exact_cols': len(xc),
                      'mean_wit': wit, 'mean_wit_pos': wit_pos, 'mean_fam_presence': pres,
                      'mean_exact_cols_per_family': (len(xc) / k) if k else 0.0})
    Y = np.stack(labs, 1)
    t = time.time()
    of = W['fam'].run(Y, extras=exf, depths=dpf)
    oe = W['exact'].run(Y, extras=exe, depths=dpe)
    recs = []
    for l, j in enumerate(js):
        y = Y[:, l]
        recs.append({'kind': 'planted', 'level': int(lev), 'rep': int(j), 'params': {'k': k, 'rho': rho, 'q0': q0, 'D': D},
                     'fam': metr(y, of[l]['S']), 'exact': metr(y, oe[l]['S']),
                     'nsel_fam': {('%g' % a): v for a, v in of[l]['nsel'].items()},
                     'nsel_exact': {('%g' % a): v for a, v in oe[l]['nsel'].items()},
                     'nplanted_sel_fam': {('%g' % a): v for a, v in of[l]['nextra'].items()},
                     'nplanted_sel_exact': {('%g' % a): v for a, v in oe[l]['nextra'].items()},
                     **infos[l], 'sec_batch': round(time.time() - t, 1)})
    return recs


def main():
    mode = sys.argv[1]
    t0 = time.time()
    WS = '/workspace/work/statistics'
    log = {'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'argv': sys.argv,
           'design_sha256': cm.sha256(DESIGN), 'code_sha256': {f: cm.sha256(os.path.join(WS, f)) for f in FILES}}
    with open(os.path.join(cm.OUT, 'runlog.jsonl'), 'a') as f:
        f.write(json.dumps(log) + '\n')
    G = cm.setup()
    folds = fz.fixed_folds(0)
    W['fam'] = fz.BatchInstrument(G['fam'], G['n_sub'], folds)
    W['exact'] = fz.BatchInstrument(G['exact'], G['ncanon'], folds)
    print('setup', round(time.time() - t0, 1), flush=True)
    if mode == 'null':
        B = int(sys.argv[2])
        path = os.path.join(cm.OUT, 'null.jsonl')
        done = set()
        if os.path.exists(path):
            done = {json.loads(x)['b'] for x in open(path) if x.strip()}
        todo = [b for b in range(B) if b not in done]
        jobs = [todo[i:i + BATCH] for i in range(0, len(todo), BATCH)]
        fn = null_job
    else:
        nrep = int(sys.argv[2])
        levs = [int(x) for x in sys.argv[3:]]
        path = os.path.join(cm.OUT, 'planted.jsonl')
        done = set()
        if os.path.exists(path):
            done = {(json.loads(x)['level'], json.loads(x)['rep']) for x in open(path) if x.strip()}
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
    print('DONE', mode, 'elapsed', round(time.time() - t0, 1), flush=True)
    with open(os.path.join(cm.OUT, 'runlog.jsonl'), 'a') as f:
        f.write(json.dumps({'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'argv': sys.argv,
                            'status': 'completed', 'jobs': len(jobs), 'elapsed_s': round(time.time() - t0, 1)}) + '\n')


if __name__ == '__main__':
    main()
