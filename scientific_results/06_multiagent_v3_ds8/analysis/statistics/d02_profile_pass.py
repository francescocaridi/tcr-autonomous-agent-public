"""D02 streaming profiling pass + label-blind per-repertoire hashed cache.

LABEL-BLIND: reads only repertoire_id and filename from metadata.csv.
For each repertoire TSV (read-only) computes QC/profile statistics and writes a
derived cache file /workspace/work/statistics/cache_d02/rep/<repertoire_id>.npz with
  h   : uint64 blake2b-64 hash of junction_aa bytes, sorted ascending
  t   : uint32 templates aligned to h
  L   : uint8 junction length aligned to h
  c   : bool canonical flag aligned to h
Canonical junction rule (defined here): non-empty, only the 20 standard amino-acid
letters, first residue 'C', last residue 'F' or 'W'.
V-call categories: ambiguous = contains '/'; family-level = gene part lacks '-'
(e.g. 'TCRBV06'); unresolved = empty/'unknown'/not starting with 'TCRBV'.

Usage: python d02_profile_pass.py [limit]
"""
import os, sys, time, csv, json, hashlib, resource
from collections import Counter
import numpy as np
from multiprocessing import get_context

DATA = '/workspace/data/ds8'
WORK = '/workspace/work/statistics'
CACHE = os.path.join(WORK, 'cache_d02', 'rep')
HEADER = b'junction_aa\tv_call\tj_call\td_call\ttemplates'
STD = b'ACDEFGHIKLMNPQRSTVWY'
MAXLEN = 64


def h64(b):
    return int.from_bytes(hashlib.blake2b(b, digest_size=8).digest(), 'little')


def vcat(v):
    if v == b'' or v == b'unknown' or not v.startswith(b'TCRBV'):
        return 'unresolved'
    if b'/' in v:
        return 'ambiguous'
    if b'-' not in v:
        return 'family'
    return 'gene'


def process(args):
    rid, fn = args
    t0 = time.time()
    with open(os.path.join(DATA, fn), 'rb') as f:
        data = f.read()
    nbytes = len(data)
    lines = data.split(b'\n')
    del data
    hdr = lines[0].rstrip(b'\r')
    if hdr != HEADER:
        return {'repertoire_id': rid, 'error': 'bad header: %r' % hdr}
    body = [l.rstrip(b'\r') for l in lines[1:] if l.strip()]
    del lines
    rows = [l.split(b'\t') for l in body]
    del body
    n = len(rows)
    bad_fields = sum(1 for r in rows if len(r) != 5)
    if bad_fields:
        return {'repertoire_id': rid, 'error': 'rows with !=5 fields: %d' % bad_fields}
    junc = [r[0] for r in rows]
    vcalls = Counter(r[1] for r in rows)
    jcalls = Counter(r[2] for r in rows)
    d_unknown = sum(1 for r in rows if r[3] == b'unknown' or r[3] == b'')
    t_bad = 0
    tl = []
    for r in rows:
        try:
            tl.append(int(r[4]))
        except ValueError:
            tl.append(0)
            t_bad += 1
    del rows
    t = np.array(tl, dtype=np.int64)
    del tl
    L = np.fromiter((len(j) for j in junc), dtype=np.int64, count=n)
    nonstd = np.fromiter((len(j.translate(None, STD)) > 0 for j in junc), dtype=bool, count=n)
    startC = np.fromiter((len(j) > 0 and j[0] == 67 for j in junc), dtype=bool, count=n)
    endFW = np.fromiter((len(j) > 0 and j[-1] in (70, 87) for j in junc), dtype=bool, count=n)
    empty = L == 0
    canon = (~nonstd) & startC & endFW & (~empty)
    # characters seen among non-standard junctions
    nonstd_chars = Counter()
    for j, ns in zip(junc, nonstd):
        if ns:
            nonstd_chars.update(chr(c) for c in j.translate(None, STD))
    h = np.fromiter((h64(j) for j in junc), dtype=np.uint64, count=n)
    del junc
    order = np.argsort(h, kind='stable')
    hs = h[order]
    n_dup_hash = int(np.sum(hs[1:] == hs[:-1])) if n > 1 else 0
    os.makedirs(CACHE, exist_ok=True)
    np.savez(os.path.join(CACHE, rid + '.npz'), h=hs,
             t=np.clip(t[order], 0, 2**32 - 1).astype(np.uint32),
             L=np.clip(L[order], 0, 255).astype(np.uint8), c=canon[order])
    # V categories (row-weighted)
    vc = Counter()
    for v, k in vcalls.items():
        vc[vcat(v)] += k
    tpos = t[t > 0]
    tot = float(tpos.sum()) if tpos.size else 0.0
    if tot > 0:
        p = tpos / tot
        H = float(-(p * np.log(p)).sum())
        clon = 1.0 - H / np.log(tpos.size) if tpos.size > 1 else float('nan')
        simpson = float((p * p).sum())
    else:
        H = clon = simpson = float('nan')
    Lc = L[canon]
    res = {
        'repertoire_id': rid, 'error': '', 'bytes': nbytes, 'n_rows': n,
        'n_dup_hash': n_dup_hash,
        'templates_sum': int(t.sum()), 'templates_max': int(t.max()) if n else 0,
        'templates_median': float(np.median(t)) if n else float('nan'),
        'templates_min': int(t.min()) if n else 0,
        'n_templates_le0_or_bad': int((t <= 0).sum()), 'n_templates_unparsable': t_bad,
        'frac_templates_eq1': float((t == 1).mean()) if n else float('nan'),
        'shannon_templates': H, 'clonality_templates': clon, 'simpson_templates': simpson,
        'frac_noncanonical': float((~canon).mean()) if n else float('nan'),
        'frac_nonstd_char': float(nonstd.mean()), 'frac_not_startC': float((~startC).mean()),
        'frac_not_endFW': float((~endFW).mean()), 'n_empty_junction': int(empty.sum()),
        'n_canonical': int(canon.sum()),
        'len_mean_canon': float(Lc.mean()) if Lc.size else float('nan'),
        'len_sd_canon': float(Lc.std()) if Lc.size else float('nan'),
        'len_median_canon': float(np.median(Lc)) if Lc.size else float('nan'),
        'len_min_all': int(L.min()) if n else 0, 'len_max_all': int(L.max()) if n else 0,
        'frac_v_ambiguous': vc['ambiguous'] / n, 'frac_v_family': vc['family'] / n,
        'frac_v_unresolved': vc['unresolved'] / n, 'frac_v_gene': vc['gene'] / n,
        'frac_d_unknown': d_unknown / n,
        'frac_j_unresolved': sum(k for j, k in jcalls.items() if not j.startswith(b'TCRBJ') or b'unknown' in j) / n,
        'seconds': time.time() - t0,
    }
    lenhist = np.bincount(np.clip(L, 0, MAXLEN), minlength=MAXLEN + 1)
    return res, {k.decode(): v for k, v in vcalls.items()}, {k.decode(): v for k, v in jcalls.items()}, \
        lenhist, dict(nonstd_chars)


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else None
    t0 = time.time()
    items = []
    with open(os.path.join(DATA, 'metadata.csv'), newline='') as f:
        for row in csv.DictReader(f):
            items.append((row['repertoire_id'], row['filename']))
    if limit:
        items = items[:limit]
    nproc = 10
    out_rows, vtot, jtot, nonstd_tot = [], Counter(), Counter(), Counter()
    lenhist_tot = np.zeros(MAXLEN + 1, dtype=np.int64)
    per_rep_v = {}
    errors = []
    # 'fork' start method: Python 3.14 default 'forkserver' needs AF_UNIX sockets (sandbox-denied)
    with get_context('fork').Pool(nproc) as pool:
        for r in pool.imap_unordered(process, items, chunksize=2):
            if isinstance(r, dict):
                errors.append(r)
                continue
            res, vc, jc, lh, ns = r
            out_rows.append(res)
            vtot.update(vc)
            jtot.update(jc)
            nonstd_tot.update(ns)
            lenhist_tot += lh
            per_rep_v[res['repertoire_id']] = vc
    elapsed = time.time() - t0
    tag = '' if not limit else '_pilot%d' % limit
    outdir = os.path.join(WORK, 'd02_out')
    os.makedirs(outdir, exist_ok=True)
    out_rows.sort(key=lambda d: d['repertoire_id'])
    keys = list(out_rows[0].keys()) if out_rows else []
    with open(os.path.join(outdir, 'repertoire_profile%s.tsv' % tag), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter='\t')
        w.writeheader()
        for d in out_rows:
            w.writerow(d)
    summ = {
        'n_repertoires_processed': len(out_rows), 'n_errors': len(errors), 'errors': errors[:20],
        'total_rows': int(sum(d['n_rows'] for d in out_rows)),
        'total_bytes': int(sum(d['bytes'] for d in out_rows)),
        'total_dup_hash_within_rep': int(sum(d['n_dup_hash'] for d in out_rows)),
        'wall_seconds': elapsed, 'nproc': nproc,
        'sum_worker_seconds': float(sum(d['seconds'] for d in out_rows)),
        'parent_maxrss_MB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
        'children_maxrss_MB': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024,
        'length_hist_all_rows': lenhist_tot.tolist(),
        'nonstd_char_counts': dict(nonstd_tot),
        'n_distinct_v_calls': len(vtot), 'n_distinct_j_calls': len(jtot),
    }
    with open(os.path.join(outdir, 'profile_summary%s.json' % tag), 'w') as f:
        json.dump(summ, f, indent=1)
    with open(os.path.join(outdir, 'vcall_counts%s.tsv' % tag), 'w') as f:
        f.write('v_call\tn_rows\n')
        for v, k in vtot.most_common():
            f.write('%s\t%d\n' % (v, k))
    with open(os.path.join(outdir, 'jcall_counts%s.tsv' % tag), 'w') as f:
        f.write('j_call\tn_rows\n')
        for v, k in jtot.most_common():
            f.write('%s\t%d\n' % (v, k))
    with open(os.path.join(outdir, 'per_rep_vcall_counts%s.json' % tag), 'w') as f:
        json.dump(per_rep_v, f)
    print(json.dumps({k: v for k, v in summ.items() if k not in ('length_hist_all_rows',)}, indent=1))


if __name__ == '__main__':
    main()
