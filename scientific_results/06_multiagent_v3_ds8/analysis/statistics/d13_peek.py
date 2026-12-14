"""D13: label-free inspection of cache/covariate formats (no labels used)."""
import numpy as np, csv
C = '/workspace/work/statistics/cache_d02/'
for f in ['pub_hash', 'pub_indptr', 'pub_indices', 'rep_ncanon']:
    a = np.load(C + f + '.npy', mmap_mode='r')
    print(f, a.dtype, a.shape)
z = np.load('/workspace/work/statistics/d05_out/s1_index_inc5.npz')
print('s1', {k: (z[k].dtype, z[k].shape) for k in z.files})
r = np.load(C + 'rep/0010149d5f47d14488eea2b1396e8538.npz')
print('rep', {k: (r[k].dtype, r[k].shape) for k in r.files})
hdr = open('/workspace/work/statistics/d02_out/covariates.tsv').readline().rstrip('\n').split('\t')
print('cov columns', hdr)
ip = np.load(C + 'pub_indptr.npy')
cnt = np.diff(ip)
for lo in (2, 5, 10):
    m = cnt >= lo
    print('inc>=%d rows %d occ %d sum_inc2 %.3e' % (lo, m.sum(), cnt[m].sum(), float((cnt[m].astype(float) ** 2).sum())))
