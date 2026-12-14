"""Build deterministic caches: exact-sequence sparse matrices, 3-mer frequency matrix, composition+length features, pairwise sharing."""
import gzip, csv, io, time, os, json
import numpy as np
from scipy import sparse
from collections import Counter

D = "/workspace/data/discovery_320/"
C = "/workspace/work/statistics/r1_cache/"
os.makedirs(C, exist_ok=True)
meta = list(csv.DictReader(io.StringIO(gzip.open(D + "metadata.csv.gz", "rt").read())))
y = np.array([m["label_positive"] in ("True", "true", "1", "1.0") for m in meta]).astype(int)
AA = "ACDEFGHIKLMNPQRSTVWY"
K3 = sorted(a + b + c for a in AA for b in AA for c in AA)
k3i = {k: i for i, k in enumerate(K3)}
t = time.time()
seqs = []
F3 = np.zeros((320, 8000)); comp = np.zeros((320, 20)); lenh = np.zeros((320, 17)); nu = np.zeros(320)
for i, m in enumerate(meta):
    with gzip.open(D + m["filename"], "rt") as fh:
        rd = csv.reader(fh, delimiter="\t"); next(rd)
        ss = sorted(set(r[0] for r in rd))
    seqs.append(ss); nu[i] = len(ss)
    cnt = Counter(); cc = Counter(); lh = Counter()
    for s in ss:
        L = len(s)
        cnt.update({s[a:a + 3] for a in range(L - 2)})
        cc.update(s); lh[min(max(L, 8), 24) - 8] += 1
    for k, v in cnt.items():
        if k in k3i: F3[i, k3i[k]] = v / len(ss)
    tot = sum(cc[a] for a in AA)
    comp[i] = [cc[a] / tot for a in AA]
    for b, v in lh.items(): lenh[i, b] = v / len(ss)
print("read+features %.1fs" % (time.time() - t), flush=True)
vocab_list = sorted(set().union(*[set(s) for s in seqs]))
vocab = {s: i for i, s in enumerate(vocab_list)}
ri = np.concatenate([np.full(len(s), i) for i, s in enumerate(seqs)])
ci = np.fromiter((vocab[x] for s in seqs for x in s), dtype=np.int64)
X = sparse.csr_matrix((np.ones(len(ri), np.float32), (ri, ci)), shape=(320, len(vocab_list)))
cnt = np.asarray(X.sum(0)).ravel().astype(int)
print("matrix", X.shape, X.nnz, "%.1fs" % (time.time() - t), flush=True)
S = (X @ X.T).toarray()  # pairwise shared counts (diagonal = n_unique)
np.save(C + "S_full.npy", S)
np.save(C + "colcount_hist.npy", np.bincount(cnt))
keep3 = np.where(cnt >= 3)[0]; keep2 = np.where(cnt >= 2)[0]
X3 = X[:, keep3].tocsr(); X2 = X[:, keep2].tocsr()
sparse.save_npz(C + "X_ge3.npz", X3); sparse.save_npz(C + "X_ge2.npz", X2)
with open(C + "seq_ge3.txt", "w") as f: f.write("\n".join(vocab_list[i] for i in keep3))
with open(C + "seq_ge2.txt", "w") as f: f.write("\n".join(vocab_list[i] for i in keep2))
np.save(C + "cnt_ge2.npy", cnt[keep2]); np.save(C + "cnt_ge3.npy", cnt[keep3])
pubfrac = np.asarray(X.multiply(cnt[None, :] >= 2).sum(1)).ravel() / nu
np.savez(C + "feat.npz", y=y, F3=F3, comp=comp, lenh=lenh, nu=nu, pubfrac=pubfrac, K3=np.array(K3))
json.dump([m["repertoire_id"] for m in meta], open(C + "ids.json", "w"))
print("done %.1fs; ge3 cols %d ge2 cols %d; labels %d/%d" % (time.time() - t, len(keep3), len(keep2), y.sum(), (1 - y).sum()))
