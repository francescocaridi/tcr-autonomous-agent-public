"""D02 label-blind global sequence-sharing index + rare-sharing relatedness/duplicate diagnostic.

Reads per-repertoire caches (cache_d02/rep/<id>.npz) built by d02_profile_pass.py.
Repertoire order = metadata.csv row order (index 0..907).
Builds a CSR incidence structure over *canonical* junction_aa hashes present in >=2
repertoires (label-blind superset of any fold-wise candidate set with training incidence >=2):
  cache_d02/pub_hash.npy    uint64  sorted hash of each public canonical junction
  cache_d02/pub_indptr.npy  int64   CSR row pointer (len n_pub+1)
  cache_d02/pub_indices.npy uint16  repertoire index of each occurrence (sorted within row)
  cache_d02/rep_ncanon.npy  int64   number of canonical unique junctions per repertoire
Then computes, for sequences with incidence 2..5, the pairwise count of shared rare sequences
(908x908) and an observed/expected ratio under a degree-preserving expectation, to flag
possible duplicate donors / unusually related pairs. Study group is attached to flagged pairs
only for descriptive reporting.
"""
import os, csv, json, time, resource
import numpy as np

WORK = '/workspace/work/statistics'
CACHE = os.path.join(WORK, 'cache_d02')
OUT = os.path.join(WORK, 'd02_out')
t0 = time.time()
rows = list(csv.DictReader(open('/workspace/data/ds8/metadata.csv', newline='')))
ids = [r['repertoire_id'] for r in rows]
R = len(ids)

# ---- load canonical hashes
t1 = time.time()
hs_list, ncanon, nall = [], np.zeros(R, np.int64), np.zeros(R, np.int64)
for i, rid in enumerate(ids):
    z = np.load(os.path.join(CACHE, 'rep', rid + '.npz'))
    h, c = z['h'], z['c']
    nall[i] = h.size
    hc = h[c]
    ncanon[i] = hc.size
    hs_list.append(hc)
lens = np.array([a.size for a in hs_list])
H = np.concatenate(hs_list)
del hs_list
Rix = np.repeat(np.arange(R, dtype=np.uint16), lens)
t_load = time.time() - t1
assert int(nall.sum()) == 93636523

# ---- global sort
t1 = time.time()
order = np.argsort(H, kind='stable')
H = H[order]
Rix = Rix[order]
del order
t_sort = time.time() - t1

t1 = time.time()
new = np.empty(H.size, bool)
new[0] = True
np.not_equal(H[1:], H[:-1], out=new[1:])
starts = np.flatnonzero(new)
del new
counts = np.diff(np.append(starts, H.size))
n_unique = starts.size
inc_hist = np.bincount(np.minimum(counts, 1000))
pub = counts >= 2
pub_hash = H[starts[pub]]
pub_counts = counts[pub]
mask = np.repeat(pub, counts)
pub_indices = Rix[mask]
del mask, H, Rix
pub_indptr = np.zeros(pub_counts.size + 1, np.int64)
np.cumsum(pub_counts, out=pub_indptr[1:])
np.save(os.path.join(CACHE, 'pub_hash.npy'), pub_hash)
np.save(os.path.join(CACHE, 'pub_indptr.npy'), pub_indptr)
np.save(os.path.join(CACHE, 'pub_indices.npy'), pub_indices)
np.save(os.path.join(CACHE, 'rep_ncanon.npy'), ncanon)
t_build = time.time() - t1

# per-repertoire public-sequence counts (label-blind)
rep_pub2 = np.bincount(pub_indices, minlength=R)
inc_per_occ = np.repeat(pub_counts, pub_counts)
rep_pub5 = np.bincount(pub_indices[inc_per_occ >= 5], minlength=R)
rep_pub10 = np.bincount(pub_indices[inc_per_occ >= 10], minlength=R)
del inc_per_occ

# ---- rare-sharing pair diagnostic (incidence 2..5)
t1 = time.time()
M = np.zeros((R, R), np.int64)
for k in range(2, 6):
    rows_k = np.flatnonzero(pub_counts == k)
    if rows_k.size == 0:
        continue
    base = pub_indptr[:-1][rows_k]
    idx = np.stack([pub_indices[base + j].astype(np.int64) for j in range(k)], axis=1)  # (n,k)
    for a in range(k):
        for b in range(a + 1, k):
            ii, jj = idx[:, a], idx[:, b]
            lo, hi = np.minimum(ii, jj), np.maximum(ii, jj)
            M += np.bincount(lo * R + hi, minlength=R * R).reshape(R, R)
M = M + M.T
deg = M.sum(1).astype(float)
E = np.outer(deg, deg) / deg.sum()
np.fill_diagonal(E, np.nan)
OE = M / E
iu = np.triu_indices(R, 1)
oe = OE[iu]
t_pairs = time.time() - t1
np.save(os.path.join(OUT, 'rare_sharing_counts_inc2to5.npy'), M)
grp = [r['study_group_description'] for r in rows]
med, q99, q999 = float(np.nanmedian(oe)), float(np.nanpercentile(oe, 99)), float(np.nanpercentile(oe, 99.9))
# robust z on log O/E
lo = np.log(oe)
mad = np.median(np.abs(lo - np.median(lo))) * 1.4826
z = (lo - np.median(lo)) / mad
top = np.argsort(-oe)[:40]
top_pairs = [{'i': int(iu[0][t]), 'j': int(iu[1][t]), 'shared_rare': int(M[iu[0][t], iu[1][t]]), 'OE': round(float(oe[t]), 2),
              'robust_z_logOE': round(float(z[t]), 1), 'groups': grp[iu[0][t]] + '+' + grp[iu[1][t]]} for t in top]
with open(os.path.join(OUT, 'rare_sharing_top_pairs.tsv'), 'w') as f:
    f.write('i\tj\trep_i\trep_j\tshared_rare_inc2to5\tO_over_E\trobust_z_logOE\tgroups\n')
    for p in top_pairs:
        f.write('%d\t%d\t%s\t%s\t%d\t%.3f\t%.1f\t%s\n' % (p['i'], p['j'], ids[p['i']], ids[p['j']], p['shared_rare'], p['OE'], p['robust_z_logOE'], p['groups']))
from collections import Counter
flag = z > 6
flag_comp = Counter(grp[iu[0][t]] + '+' + grp[iu[1][t]] if grp[iu[0][t]] <= grp[iu[1][t]] else grp[iu[1][t]] + '+' + grp[iu[0][t]] for t in np.flatnonzero(flag))

with open(os.path.join(OUT, 'rep_public_counts.tsv'), 'w') as f:
    f.write('repertoire_id\tn_rows\tn_canonical\tn_pub_inc2\tn_pub_inc5\tn_pub_inc10\trare_share_degree\n')
    for i in range(R):
        f.write('%s\t%d\t%d\t%d\t%d\t%d\t%d\n' % (ids[i], nall[i], ncanon[i], rep_pub2[i], rep_pub5[i], rep_pub10[i], deg[i]))

summ = {
    'n_rows_total': int(nall.sum()), 'n_canonical_total': int(ncanon.sum()),
    'n_unique_canonical_junctions': int(n_unique), 'n_public_inc_ge2': int(pub.sum()),
    'nnz_public': int(pub_indices.size),
    'n_inc_ge5': int((counts >= 5).sum()), 'n_inc_ge10': int((counts >= 10).sum()), 'n_inc_ge20': int((counts >= 20).sum()),
    'n_inc_ge50': int((counts >= 50).sum()), 'n_inc_ge100': int((counts >= 100).sum()), 'n_inc_ge454': int((counts >= 454).sum()),
    'max_incidence': int(counts.max()),
    'nnz_inc_ge5': int(pub_counts[pub_counts >= 5].sum()), 'nnz_inc_ge10': int(pub_counts[pub_counts >= 10].sum()),
    'incidence_hist_1to30': inc_hist[1:31].tolist(),
    'rare_pairs': {'OE_median': med, 'OE_q99': q99, 'OE_q999': q999, 'n_pairs_robust_z_gt6': int(flag.sum()),
                   'flagged_composition': dict(flag_comp), 'top10': top_pairs[:10]},
    'timing_s': {'load': t_load, 'sort': t_sort, 'build_csr': t_build, 'pairs': t_pairs, 'total': time.time() - t0},
    'maxrss_MB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
    'disk_bytes': {f: os.path.getsize(os.path.join(CACHE, f)) for f in ['pub_hash.npy', 'pub_indptr.npy', 'pub_indices.npy']},
}
with open(os.path.join(OUT, 'index_summary.json'), 'w') as f:
    json.dump(summ, f, indent=1)
print(json.dumps(summ, indent=1))
