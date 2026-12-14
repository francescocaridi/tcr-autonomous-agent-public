"""D05 permutation nulls with JSONL checkpointing (resumable).

Provenance: copy of the never-verified D03 file d03_null.py, importing d05_common instead of d03_common
(output path d05_out). Added: assertion that within-cell permutations preserve per-cell label counts
and global label count; records n_pos. No design change.

usage: d05_null.py within|unres B_target time_limit_s [workers]
 within: within-cell (108 cells) label permutation, both arms, all alphas; seeds SEED+10000+b
         for both the permutation RNG and the CV partition (frozen D02 §4).
 unres : unrestricted label permutation, Arm M only, all alphas; seeds SEED+20000+b.
Stops collecting new runs after time_limit_s; completed runs are already checkpointed (in-flight runs
at termination are discarded and recomputed on resume with the same seed)."""
import os, sys, json, time
import numpy as np
from multiprocessing import get_context

sys.path.insert(0, '/workspace/work/statistics')
import d05_common as cm
import d02_core as core

mode = sys.argv[1]
B = int(sys.argv[2])
tlim = float(sys.argv[3])
nw = int(sys.argv[4]) if len(sys.argv) > 4 else 4
assert mode in ('within', 'unres') and nw <= 4
t0 = time.time()
G = cm.setup()
y = G['y']
path = os.path.join(cm.OUT, 'null_%s.jsonl' % mode)
done = set()
if os.path.exists(path):
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        try:
            done.add(json.loads(line)['b'])
        except Exception:
            pass
todo = [b for b in range(B) if b not in done]
print('mode', mode, 'already done', len(done), 'todo', len(todo), 'setup_s', round(time.time() - t0, 1), flush=True)


def worker(b):
    ta = time.time()
    if mode == 'within':
        seed = cm.SEED + 10000 + b
        rng = np.random.default_rng(seed)
        yp = core.within_strata_permutation(y, G['stratum108'], rng)
        assert np.array_equal(np.bincount(G['stratum108'], weights=yp, minlength=108),
                              np.bincount(G['stratum108'], weights=y, minlength=108))
        S, nsel, _, _ = cm.one_cv(yp, seed, 'MC')
        c2k = {'M|0.0001|oe', 'C|0.0001|oe', 'M|0.001|oe', 'C|0.001|oe', 'M|1e-05|oe', 'C|1e-05|oe'}
    else:
        seed = cm.SEED + 20000 + b
        rng = np.random.default_rng(seed)
        yp = y[rng.permutation(y.size)]
        S, nsel, _, _ = cm.one_cv(yp, seed, 'M')
        c2k = set()
    assert yp.sum() == y.sum()
    m = cm.metrics(yp, S, c2_keys=c2k)
    return {'b': b, 'mode': mode, 'seed': seed, 'sec': round(time.time() - ta, 2), 'n_flipped': int((yp != y).sum()),
            'n_pos': int(yp.sum()), 'metrics': m, 'nsel': nsel}


n_new = 0
if todo:
    pool = get_context('fork').Pool(nw)
    it = pool.imap_unordered(worker, todo)
    stopped = False
    with open(path, 'a') as fo:
        for rec in it:
            fo.write(json.dumps(rec) + '\n')
            fo.flush()
            n_new += 1
            if n_new % 10 == 0:
                print('done', len(done) + n_new, 'elapsed', round(time.time() - t0, 1), flush=True)
            if time.time() - t0 > tlim:
                stopped = True
                break
    pool.terminate()
    pool.join()
    print('stopped_by_time' if stopped else 'completed', flush=True)
print('total_done', len(done) + n_new, 'of', B, 'elapsed', round(time.time() - t0, 1), flush=True)
