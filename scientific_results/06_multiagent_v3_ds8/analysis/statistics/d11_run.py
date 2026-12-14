"""D11 Part B runner (frozen design: /workspace/results/statistics/D11_HA_prespecification.md). Resumable JSONL.

usage: d11_run.py real    TA|TB|TC  0 tlim nw   -> real CV repeats (TA: r=0..4; TB/TC: r=0), seeds SEED+r
       d11_run.py null    TA|TB|TC  B tlim nw   -> within-216-cell target permutation null, seeds SEED+off+b
       d11_run.py planted -         0 tlim nw   -> planted T1D-design-matched curve (anchor A*02:01)
Stops collecting new runs after tlim seconds; completed runs are checkpointed; in-flight runs are discarded and
recomputed with the same seed on resume.
"""
import os, sys, json, time
import numpy as np
from multiprocessing import get_context

sys.path.insert(0, '/workspace/work/statistics')
import d11_common as cm
import d02_core as core

mode, tgt, B, tlim, nw = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
assert mode in ('real', 'null', 'planted') and nw <= 4
TARGETS = {'TA': ('A', '201', 50000, 5), 'TB': ('DQA1', '101', 51000, 1), 'TC': ('DPB1', '401', 52000, 1)}
OMEGA = [1.0, 2.0, 4.0, 8.0, np.inf]
NREP_PLANT = [6, 12, 12, 12, 12]
t0 = time.time()
G = cm.setup(build_index=True)
R = len(G['ids'])
W = '/workspace/work/statistics'
with open(os.path.join(cm.OUT, 'runlog.jsonl'), 'a') as fo:
    fo.write(json.dumps({'argv': sys.argv[1:], 'start': time.strftime('%Y-%m-%dT%H:%M:%S'),
                         'sha_d11_common': cm.sha256(os.path.join(W, 'd11_common.py')),
                         'sha_d11_run': cm.sha256(os.path.join(W, 'd11_run.py')),
                         'sha_d02_core': cm.sha256(os.path.join(W, 'd02_core.py'))}) + '\n')

if mode in ('real', 'null'):
    locus, code, off, nrep = TARGETS[tgt]
    t = cm.carriage(G['rows'], locus, code)
    det = t >= 0
    t = np.where(det, t, 0).astype(int)
    DC = cm.direct_cells(det)
    st216 = G['stratum216']
    path = os.path.join(cm.OUT, '%s_%s.jsonl' % (mode, tgt))
    todo_all = list(range(nrep)) if mode == 'real' else list(range(B))
else:
    anchor = cm.carriage(G['rows'], 'A', '201')
    adet = anchor >= 0
    n1k = np.bincount(G['stratum108'], weights=G['y_t1d'], minlength=108).astype(int)
    call = cm.cells_for(np.ones(R, bool))
    path = os.path.join(cm.OUT, 'planted_A0201.jsonl')
    todo_all = [100 * l + j for l in range(len(OMEGA)) for j in range(NREP_PLANT[l])]

done = set()
if os.path.exists(path):
    for line in open(path):
        line = line.strip()
        if line:
            try:
                done.add(json.loads(line)['id'])
            except Exception:
                pass
todo = [i for i in todo_all if i not in done]
print(mode, tgt, 'done', len(done), 'todo', len(todo), 'setup_s', round(time.time() - t0, 1), flush=True)


def worker(i):
    ta = time.time()
    if mode == 'real':
        seed = cm.SEED + i
        S, nsel, sels, folds = cm.one_cv_target(t, det, seed, 'MC', keep_sel=True)
        m = cm.direct_metrics(t, det, S, DC)
        np.savez_compressed(os.path.join(cm.OUT, 'real_%s_r%d.npz' % (tgt, i)), keys=np.array(sorted(S)),
                            scores=np.array([S[k] for k in sorted(S)]), target=t, det=det,
                            sel_C_1e4=np.concatenate(sels['C|0.0001|oe']), sel_M_1e4=np.concatenate(sels['M|0.0001|oe']),
                            nsel_C_1e4=np.array(nsel['C|0.0001|oe']), nsel_M_1e4=np.array(nsel['M|0.0001|oe']))
        return {'id': i, 'r': i, 'target': tgt, 'seed': seed, 'sec': round(time.time() - ta, 2), 'n_det': int(det.sum()),
                'n_pos_det': int(t[det].sum()), 'metrics': m, 'nsel': nsel}
    if mode == 'null':
        seed = cm.SEED + off + i
        rng = np.random.default_rng(seed)
        tp = cm.perm_within(t, det, st216, rng)
        assert np.array_equal(np.bincount(st216[det], weights=tp[det], minlength=216),
                              np.bincount(st216[det], weights=t[det], minlength=216))
        S, nsel, _, _ = cm.one_cv_target(tp, det, seed, 'MC')
        m = cm.direct_metrics(tp, det, S, DC)
        return {'id': i, 'b': i, 'target': tgt, 'seed': seed, 'sec': round(time.time() - ta, 2),
                'n_flipped': int((tp != t).sum()), 'n_pos_det': int(tp[det].sum()), 'metrics': m, 'nsel': nsel}
    l, j = divmod(i, 100)
    om = OMEGA[l]
    seed = cm.SEED + 60000 + i
    rng = np.random.default_rng(seed)
    yp = cm.planted_label(anchor, n1k, om, rng)
    S, nsel, _, _ = cm.one_cv_target(yp, np.ones(R, bool), seed, 'MC')
    m = {k: {'auc': float(core.auc(yp, s)), 'sauc_all': float(cm.sauc_cells(yp, s, call)[0])} for k, s in S.items()}
    return {'id': i, 'l': l, 'j': j, 'omega': str(om), 'seed': seed, 'sec': round(time.time() - ta, 2),
            'n_pos': int(yp.sum()), 'mh': cm.mh_or(adet, anchor, yp, G['stratum108'], 108), 'metrics': m, 'nsel': nsel}


n_new = 0
stopped = False
if todo:
    pool = get_context('fork').Pool(nw)
    it = pool.imap_unordered(worker, todo)
    with open(path, 'a') as fo:
        for rec in it:
            fo.write(json.dumps(rec) + '\n')
            fo.flush()
            n_new += 1
            if n_new % 10 == 0 or mode == 'real':
                print('done', len(done) + n_new, 'elapsed', round(time.time() - t0, 1), 'last_sec', rec['sec'], flush=True)
            if time.time() - t0 > tlim:
                stopped = True
                break
    pool.terminate()
    pool.join()
print('stopped_by_time' if stopped else 'completed', 'total_done', len(done) + n_new, 'of', len(todo_all),
      'elapsed', round(time.time() - t0, 1), flush=True)
