"""Time representative units of work for the planned primary analysis (labels used only for timing; no results reported)."""
import gzip, csv, io, time
import numpy as np
from scipy import sparse
from scipy.stats import hypergeom

D = "/workspace/data/discovery_320/"
meta = list(csv.DictReader(io.StringIO(gzip.open(D + "metadata.csv.gz", "rt").read())))
y = np.array([m["label_positive"] in ("True", "true", "1", "1.0") for m in meta]).astype(int)
seqs = []
t = time.time()
for m in meta:
    with gzip.open(D + m["filename"], "rt") as fh:
        rd = csv.reader(fh, delimiter="\t"); next(rd)
        seqs.append(sorted(set(r[0] for r in rd)))
print("load %.1fs" % (time.time() - t))

# (a) exact-sequence matrix
t = time.time()
vocab = {}
ri, ci = [], []
for i, ss in enumerate(seqs):
    for s in ss:
        ri.append(i); ci.append(vocab.setdefault(s, len(vocab)))
M = sparse.csr_matrix((np.ones(len(ri), np.float32), (ri, ci)), shape=(len(seqs), len(vocab)))
print("build exact matrix %.1fs, shape %s" % (time.time() - t, M.shape))
Mc = M.tocsc()

def select_score(tr, te, yy, minc=3):
    Xtr = M[tr]
    n1 = yy[tr].sum(); n = len(tr)
    k1 = np.asarray(Xtr.T @ yy[tr]).ravel()
    k = np.asarray(Xtr.sum(0)).ravel()
    keep = np.where(k >= minc)[0]
    p_hi = hypergeom.sf(k1[keep] - 1, n, n1, k[keep])           # enrichment in pos
    p_lo = hypergeom.sf((k[keep] - k1[keep]) - 1, n, n - n1, k[keep])  # enrichment in neg
    p = np.minimum(p_hi, p_lo)
    sel = keep[p < 1e-3]
    sgn = np.where(p_hi[p < 1e-3] < p_lo[p < 1e-3], 1.0, -1.0)
    sc = np.asarray(M[te][:, sel] @ sgn).ravel()
    return len(keep), len(sel), sc

rng = np.random.default_rng(0)
idx = rng.permutation(len(y)); te = idx[:64]; tr = idx[64:]
t = time.time(); nk, ns, sc = select_score(tr, te, y); dt = time.time() - t
print("exact select+score one fold: %.2fs (tested %d, selected %d)" % (dt, nk, ns))
yp = rng.permutation(y)
t = time.time(); select_score(tr, te, yp); print("same with permuted labels %.2fs" % (time.time() - t))

# (b) k-mer features (contiguous 3-mers and gapped x.x) on 20 repertoires
t = time.time()
sub = seqs[:20]
tot = 0
for ss in sub:
    d = {}
    for s in ss:
        L = len(s)
        for a in range(L - 2):
            d[s[a:a+3]] = 1
            if a + 3 < L: d[s[a] + "." + s[a+2:a+4]] = 1
        tot += 1
print("k-mer extraction 20 reps %.1fs -> est 320 reps %.0fs" % (time.time() - t, (time.time() - t) * 16))

# (c) Hamming-1 neighbour search among sequences present in >=2 repertoires, by length via deletion-wildcard hashing
t = time.time()
cnt = np.asarray(M.sum(0)).ravel()
inv = {v: k for k, v in vocab.items()}
pub = [inv[i] for i in np.where(cnt >= 2)[0]]
print("public(>=2) seqs", len(pub))
buckets = {}
for s in pub:
    for a in range(len(s)):
        buckets.setdefault(s[:a] + "*" + s[a+1:], []).append(s)
nb = sum(len(v) * (len(v) - 1) // 2 for v in buckets.values() if len(v) > 1)
print("hamming-1 wildcard index build %.1fs, buckets %d, neighbour pairs among public %d" % (time.time() - t, len(buckets), nb))
