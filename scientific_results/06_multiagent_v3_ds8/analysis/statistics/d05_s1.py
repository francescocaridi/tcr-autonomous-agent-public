"""D05 S1 (pre-specified sensitivity, frozen D02 §4): depth-subsampled representation.
Each repertoire's canonical unique junctions are uniformly subsampled without replacement to
NSUB = floor(min n_canonical / 1000) * 1000 (= 48,000 per D02), RNG seed SEED+55, metadata order
(identical construction to d02_feasibility2.py §4; label-blind). Public index: global incidence >= 5
in the subsampled data (label-blind superset of training incidence >= 5).
Readout: C1 analog = 108-cell stratified AUC of score_C (Arm C, alpha 1e-4, O/E score) from 5-fold
StratifiedGroupKFold CV with seed SEED (as repeat 0 of the primary analysis).
Null: within-cell permutation, b = 0..B-1, permutation and CV seeds SEED+10000+b (same seeds as the
primary within-cell null, i.e. paired permutations). JSONL checkpoint d05_out/null_s1.jsonl.
usage: d05_s1.py real
       d05_s1.py null B_target time_limit_s [workers]"""
import os, sys, json, time
import numpy as np
from multiprocessing import get_context

sys.path.insert(0, '/workspace/work/statistics')
import d05_common as cm
import d02_core as core

mode = sys.argv[1]
t0 = time.time()
G = cm.setup(build_index=False)
y = G['y']
R = y.size
IXF = os.path.join(cm.OUT, 's1_index_inc5.npz')


class IndexArr(core.Index):
    """core.Index built from given CSR arrays (same reordering logic as core.Index.__init__)."""
    def __init__(self, indptr, indices, ncanon, stratum, n_strata):
        self.ncanon = ncanon.astype(float)
        self.R = self.ncanon.size
        cnt = np.diff(indptr)
        self.row_ids = np.arange(cnt.size)
        ind = indices
        self.n = cnt.size
        occ_row = np.repeat(np.arange(self.n, dtype=np.int32), cnt)
        st = np.asarray(stratum, dtype=np.int32)
        order = np.lexsort((ind, st[ind], occ_row))
        self.ind = ind[order].astype(np.int32)
        self.occ_row = occ_row[order]
        self.occ_key = self.occ_row.astype(np.int64) * n_strata + st[self.ind]
        self.indptr = np.zeros(self.n + 1, np.int64)
        np.cumsum(cnt, out=self.indptr[1:])
        self.stratum = st
        self.K = n_strata


if not os.path.exists(IXF):
    t1 = time.time()
    ncanon_full = np.load(os.path.join(core.CACHE, 'rep_ncanon.npy'))
    NSUB = int(np.floor(ncanon_full.min() / 1000) * 1000)
    rg = np.random.default_rng(cm.SEED + 55)
    hs = []
    for i, rid in enumerate(G['ids']):
        z = np.load(os.path.join(core.CACHE, 'rep', rid + '.npz'))
        h = z['h'][z['c']]
        hs.append(np.sort(rg.choice(h, NSUB, replace=False)))
    lens = np.array([a.size for a in hs])
    H = np.concatenate(hs)
    Rix = np.repeat(np.arange(R, dtype=np.int32), lens)
    del hs
    o = np.argsort(H, kind='stable')
    H, Rix = H[o], Rix[o]
    del o
    new = np.r_[True, H[1:] != H[:-1]]
    st_ = np.flatnonzero(new)
    cnt = np.diff(np.r_[st_, H.size])
    keep = cnt >= 5
    occ_keep = np.repeat(keep, cnt)
    indices = Rix[occ_keep]
    hashes = H[st_[keep]]
    indptr = np.zeros(int(keep.sum()) + 1, np.int64)
    np.cumsum(cnt[keep], out=indptr[1:])
    np.savez(IXF, indptr=indptr, indices=indices, hashes=hashes, ncanon=np.full(R, NSUB), NSUB=NSUB)
    print('built S1 index', 'NSUB', NSUB, 'rows', indptr.size - 1, 'occ', indices.size, 'build_s', round(time.time() - t1, 1), flush=True)
z = np.load(IXF)
ix = IndexArr(z['indptr'], z['indices'], z['ncanon'], G['stratum108'], 108)
NSUB = int(z['NSUB'])
G['ix'] = ix
print('S1 index rows', ix.n, 'NSUB', NSUB, 'setup_s', round(time.time() - t0, 1), flush=True)


def run(yy, seed):
    S, nsel, _, _ = cm.one_cv(yy, seed, 'C')
    s = S['C|0.0001|oe']
    return {'sauc_C': float(cm.sauc_cells(yy, s, G['cells']['all'])[0]), 'auc_C': float(core.auc(yy, s)),
            'nsel_C_1e-4': nsel['C|0.0001|oe']}


if mode == 'real':
    r = run(y, cm.SEED)
    r.update({'NSUB': NSUB, 'n_index_rows': int(ix.n), 'cv_seed': cm.SEED, 'subsample_seed': cm.SEED + 55,
              'sec': round(time.time() - t0, 1)})
    json.dump(r, open(os.path.join(cm.OUT, 's1_real.json'), 'w'), indent=1)
    print(json.dumps(r), flush=True)
else:
    B = int(sys.argv[2])
    tlim = float(sys.argv[3])
    nw = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    assert nw <= 4
    path = os.path.join(cm.OUT, 'null_s1.jsonl')
    done = set()
    if os.path.exists(path):
        for line in open(path):
            line = line.strip()
            if line:
                try:
                    done.add(json.loads(line)['b'])
                except Exception:
                    pass
    todo = [b for b in range(B) if b not in done]
    print('already done', len(done), 'todo', len(todo), flush=True)

    def worker(b):
        ta = time.time()
        seed = cm.SEED + 10000 + b
        yp = core.within_strata_permutation(y, G['stratum108'], np.random.default_rng(seed))
        rr = run(yp, seed)
        rr.update({'b': b, 'seed': seed, 'sec': round(time.time() - ta, 2), 'n_pos': int(yp.sum())})
        return rr

    n_new = 0
    if todo:
        pool = get_context('fork').Pool(nw)
        stopped = False
        with open(path, 'a') as fo:
            for rec in pool.imap_unordered(worker, todo):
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
