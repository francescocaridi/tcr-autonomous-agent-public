"""D14 label-free build of the cycle-3 representation: sub-public 1-wildcard CDR3beta families.

LABEL-FREE: reads only repertoire_id/filename from metadata.csv; repertoire TSVs read-only.
Steps (each checkpointed; skipped if its output exists):
  B1  parse every repertoire -> exact tabulation hash of each canonical junction (d14_cache/h/<idx>.npy)
  B2  global exact incidence (unique hashes + counts); structural check vs D02 index_summary
      (n unique canonical junctions, incidence histogram 1..30)
  B3  per repertoire: junctions with global exact incidence < 5 (= NOT in the cycle-1 exact index; "sub-public")
      -> family keys at core positions -> sorted unique keys (d14_cache/k/<idx>.npy); n_sub per repertoire
  B4  bucketed global family incidence -> CSR over family keys with global incidence >= 5
      (fam_hash/fam_indptr/fam_indices) + label-free size table by incidence threshold
Usage: python d14_build.py [nproc]
"""
import os, sys, csv, json, time, resource
import numpy as np
from multiprocessing import get_context
sys.path.insert(0, '/workspace/work/statistics')
import d14_enc as E

NPROC = int(sys.argv[1]) if len(sys.argv) > 1 else 2
C = E.CACHE
OUT = '/workspace/work/statistics/d14_out'
for d in (C, os.path.join(C, 'h'), os.path.join(C, 'k'), OUT):
    os.makedirs(d, exist_ok=True)
rows = list(csv.DictReader(open('/workspace/data/ds8/metadata.csv', newline='')))
items = [(i, r['filename']) for i, r in enumerate(rows)]
R = len(items)
LOG = {}
G = {}


def b1(arg):
    i, fn = arg
    codes, L, n = E.parse_codes(os.path.join(E.DATA, fn))
    h = E.exact_hash(codes, L)
    np.save(os.path.join(C, 'h', '%d.npy' % i), h)
    return i, n, int(h.size)


def b3(arg):
    i, fn = arg
    codes, L, n = E.parse_codes(os.path.join(E.DATA, fn))
    h = E.exact_hash(codes, L)
    h0 = np.load(os.path.join(C, 'h', '%d.npy' % i))
    assert np.array_equal(h, h0)
    pos = np.searchsorted(G['U'], h)
    inc = G['Cn'][pos]
    assert np.array_equal(G['U'][pos], h)
    sub = inc < 5
    k, _ = E.family_keys(codes, L, h, sel=sub)
    uk = np.unique(k)
    np.save(os.path.join(C, 'k', '%d.npy' % i), uk)
    return i, int(sub.sum()), int(uk.size), int(k.size)


def main():
    t0 = time.time()
    ctx = get_context('fork')
    # ---------------- B1
    f1 = os.path.join(OUT, 'build_b1.json')
    if not os.path.exists(f1):
        t = time.time()
        res = {}
        with ctx.Pool(NPROC) as pool:
            for i, n, nc in pool.imap_unordered(b1, items, chunksize=4):
                res[i] = (n, nc)
        nrows = [res[i][0] for i in range(R)]
        ncan = [res[i][1] for i in range(R)]
        assert sum(nrows) == 93636523
        json.dump({'n_rows': nrows, 'n_canon': ncan, 'sec': time.time() - t}, open(f1, 'w'))
    b1j = json.load(open(f1))
    LOG['B1_sec'] = b1j['sec']
    # ---------------- B2
    fu = os.path.join(C, 'exact_U.npy')
    if not os.path.exists(fu):
        t = time.time()
        H = np.concatenate([np.load(os.path.join(C, 'h', '%d.npy' % i)) for i in range(R)])
        U, Cn = np.unique(H, return_counts=True)
        del H
        np.save(fu, U)
        np.save(os.path.join(C, 'exact_C.npy'), Cn.astype(np.uint16))
        LOG['B2_sec'] = time.time() - t
    U = np.load(fu)
    Cn = np.load(os.path.join(C, 'exact_C.npy'))
    ref = json.load(open('/workspace/work/statistics/d02_out/index_summary.json'))
    hist = np.bincount(np.minimum(Cn, 1000).astype(np.int64))[1:31].tolist()
    ncanon_ref = np.load('/workspace/work/statistics/cache_d02/rep_ncanon.npy')
    chk = {'n_unique_exact': int(U.size), 'ref_n_unique': ref['n_unique_canonical_junctions'],
           'hist_equal_ref_1to30': hist == ref['incidence_hist_1to30'],
           'n_inc_ge5': int((Cn >= 5).sum()), 'ref_n_inc_ge5': ref['n_inc_ge5'],
           'n_canon_per_rep_equal_ref': bool(np.array_equal(np.array(b1j['n_canon']), ncanon_ref)),
           'n_canon_total': int(sum(b1j['n_canon'])), 'ref_n_canon_total': ref['n_canonical_total']}
    chk['PASS'] = bool(chk['n_unique_exact'] == chk['ref_n_unique'] and chk['hist_equal_ref_1to30'] and
                       chk['n_inc_ge5'] == chk['ref_n_inc_ge5'] and chk['n_canon_per_rep_equal_ref'])
    LOG['B2_check'] = chk
    print('B2 check', chk, flush=True)
    assert chk['PASS']
    # ---------------- B3
    f3 = os.path.join(OUT, 'build_b3.json')
    if not os.path.exists(f3):
        t = time.time()
        G['U'], G['Cn'] = U, Cn
        res = {}
        with ctx.Pool(NPROC) as pool:
            for i, nsub, nuk, nk in pool.imap_unordered(b3, items, chunksize=4):
                res[i] = (nsub, nuk, nk)
        json.dump({'n_sub': [res[i][0] for i in range(R)], 'n_ukeys': [res[i][1] for i in range(R)],
                   'n_keys': [res[i][2] for i in range(R)], 'sec': time.time() - t}, open(f3, 'w'))
    b3j = json.load(open(f3))
    LOG['B3_sec'] = b3j['sec']
    del U, Cn
    G.clear()
    # ---------------- B4
    fh = os.path.join(C, 'fam_hash.npy')
    if not os.path.exists(fh):
        t = time.time()
        P = 8
        bounds = [np.uint64(int(b * (2 ** 64) // P)) for b in range(P)] + [None]
        KH, KI, KC = [], [], []
        inc_hist = np.zeros(1001, np.int64)
        for b in range(P):
            ks, rs = [], []
            for i in range(R):
                k = np.load(os.path.join(C, 'k', '%d.npy' % i), mmap_mode='r')
                lo = np.searchsorted(k, bounds[b], 'left')
                hi = k.size if bounds[b + 1] is None else np.searchsorted(k, bounds[b + 1], 'left')
                if hi > lo:
                    ks.append(np.array(k[lo:hi]))
                    rs.append(np.full(hi - lo, i, np.uint16))
            kk = np.concatenate(ks)
            rr = np.concatenate(rs)
            del ks, rs
            o = np.argsort(kk, kind='stable')
            kk = kk[o]
            rr = rr[o]
            del o
            new = np.empty(kk.size, bool)
            new[0] = True
            np.not_equal(kk[1:], kk[:-1], out=new[1:])
            st = np.flatnonzero(new)
            cnt = np.diff(np.append(st, kk.size))
            inc_hist += np.bincount(np.minimum(cnt, 1000), minlength=1001)
            keep = cnt >= 5
            KH.append(kk[st[keep]])
            KC.append(cnt[keep].astype(np.int32))
            KI.append(rr[np.repeat(keep, cnt)])
            print('B4 bucket', b, 'keys', kk.size, 'unique', st.size, 'kept', int(keep.sum()), round(time.time() - t, 1), flush=True)
            del kk, rr, new, st, cnt, keep
        fam_hash = np.concatenate(KH)
        cnts = np.concatenate(KC)
        fam_indices = np.concatenate(KI)
        fam_indptr = np.zeros(cnts.size + 1, np.int64)
        np.cumsum(cnts, out=fam_indptr[1:])
        assert np.all(fam_hash[1:] > fam_hash[:-1])        # globally sorted & unique across buckets
        np.save(fh, fam_hash)
        np.save(os.path.join(C, 'fam_indptr.npy'), fam_indptr)
        np.save(os.path.join(C, 'fam_indices.npy'), fam_indices)
        np.save(os.path.join(OUT, 'fam_inc_hist.npy'), inc_hist)
        LOG['B4_sec'] = time.time() - t
    inc_hist = np.load(os.path.join(OUT, 'fam_inc_hist.npy'))
    indptr = np.load(os.path.join(C, 'fam_indptr.npy'))
    cnt = np.diff(indptr)
    size = {}
    for m in (5, 8, 10, 12, 15, 20, 30):
        sel = cnt >= m
        size[m] = {'n_keys': int(sel.sum()), 'nnz': int(cnt[sel].sum())}
    LOG['size_by_min_inc'] = size
    LOG['fam_unique_keys_total'] = int(inc_hist.sum())
    LOG['fam_inc_hist_1to30'] = inc_hist[1:31].tolist()
    LOG['n_sub_total'] = int(sum(b3j['n_sub']))
    LOG['n_sub_rep_quantiles'] = np.quantile(b3j['n_sub'], [0, .25, .5, .75, 1]).tolist()
    LOG['total_sec'] = time.time() - t0
    LOG['maxrss_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    json.dump(LOG, open(os.path.join(OUT, 'build_summary.json'), 'w'), indent=1)
    print(json.dumps(LOG, indent=1))


if __name__ == '__main__':
    main()
