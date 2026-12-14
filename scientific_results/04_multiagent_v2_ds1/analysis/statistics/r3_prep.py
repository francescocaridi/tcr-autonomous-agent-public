"""Cycle 3 step 0 (LABEL-FREE; labels not loaded). Rebuilds distinct-sequence presence matrix (320 x nV), Hamming-1 components over ALL distinct
sequences (same method as r2_cluster.py), saves: sparse presence matrix, component label per sequence, size & carrier count of every component with
>=2 members, members of the component containing CASSLALDPTKSSYEQYF, and the column of clusters_all_k8.npz that matches it (by carrier vector)."""
import gzip, csv, io, time, json
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

D = "/workspace/data/discovery_320/"; C = "/workspace/work/statistics/r3_cache/"; C2 = "/workspace/work/statistics/r2_cache/"
import os; os.makedirs(C, exist_ok=True)
t0 = time.time()
meta = list(csv.DictReader(io.StringIO(gzip.open(D + "metadata.csv.gz", "rt").read())))
sets = []
for m in meta:
    with gzip.open(D + m["filename"], "rt") as fh:
        rd = csv.reader(fh, delimiter="\t"); next(rd)
        sets.append(sorted(set(r[0] for r in rd)))
vocab_list = sorted(set().union(*[set(s) for s in sets])); vocab = {s: i for i, s in enumerate(vocab_list)}
ri = np.concatenate([np.full(len(s), i, dtype=np.int32) for i, s in enumerate(sets)])
ci = np.fromiter((vocab[x] for s in sets for x in s), dtype=np.int64); nV = len(vocab_list)
del sets
P = sparse.csr_matrix((np.ones(len(ci), np.float32), (ri, ci)), shape=(320, nV))
sparse.save_npz(C + "P_presence.npz", P)
json.dump([m["filename"] for m in meta], open(C + "files.json", "w"))
lens = np.fromiter((len(s) for s in vocab_list), dtype=np.int32, count=nV)
rng = np.random.default_rng(12345); ea_l = []; eb_l = []
for L in sorted(set(lens.tolist())):
    idx = np.where(lens == L)[0]
    if len(idx) < 2: continue
    arr = np.frombuffer("".join(vocab_list[i] for i in idx).encode("ascii"), dtype=np.uint8).reshape(len(idx), L)
    mult = rng.integers(1, 2 ** 62, size=L, dtype=np.uint64) | np.uint64(1)
    terms = arr.astype(np.uint64) * mult[None, :]; H = terms.sum(1, dtype=np.uint64)
    for j in range(L):
        mh = H - terms[:, j]; o = np.argsort(mh, kind="stable"); s = mh[o]
        same = np.where(s[1:] == s[:-1])[0]
        if len(same) == 0: continue
        a = o[same]; b = o[same + 1]; good = (arr[a] != arr[b]).sum(1) == 1
        ea_l.append(idx[a[good]]); eb_l.append(idx[b[good]])
ea = np.concatenate(ea_l); eb = np.concatenate(eb_l)
G = sparse.coo_matrix((np.ones(len(ea), np.int8), (ea, eb)), shape=(nV, nV)).tocsr()
ncomp, comp = connected_components(G, directed=False)
csize = np.bincount(comp, minlength=ncomp)
print("components", ncomp, "ge2", int((csize >= 2).sum()), "%.0fs" % (time.time() - t0), flush=True)
np.save(C + "comp.npy", comp.astype(np.int32))
# carrier count for every component with >=2 members
is2 = csize >= 2; m = is2[comp[ci]]
key = np.unique(ri[m].astype(np.int64) * ncomp + comp[ci[m]])
cc = (key % ncomp).astype(np.int64); kc = np.bincount(cc, minlength=ncomp)
ids2 = np.where(is2)[0]
np.savez(C + "comp_ge2_size_k.npz", comp_id=ids2, size=csize[ids2], k=kc[ids2])
# top cluster by seed sequence (label-free identification)
seed = "CASSLALDPTKSSYEQYF"; cid = comp[vocab[seed]]
mem_idx = np.where(comp == cid)[0]; members = [vocab_list[i] for i in mem_idx]
Pm = P[:, mem_idx].toarray().astype(np.int8)  # 320 x members
json.dump(dict(comp_id=int(cid), members=members, size=len(members), k=int((Pm.sum(1) > 0).sum())), open(C + "top_cluster_members.json", "w"))
np.save(C + "top_member_presence.npy", Pm)
# match the cached candidate-cluster column
M = sparse.load_npz(C2 + "clusters_all_k8.npz").tocsc(); mt = np.load(C2 + "clusters_all_meta.npz")
carr = (Pm.sum(1) > 0).astype(np.float32)
j = np.where(mt["comp_id"] == cid)[0]
print("cache column(s) with same comp_id:", j, "size", mt["size"][j], "k", mt["k"][j])
assert len(j) == 1 and np.array_equal(M[:, j[0]].toarray().ravel(), carr), "cache mismatch"
json.dump(dict(jtop=int(j[0])), open(C + "jtop.json", "w"))
print("top cluster size", len(members), "carriers", int(carr.sum()), "jtop", int(j[0]), "OK %.0fs" % (time.time() - t0))
