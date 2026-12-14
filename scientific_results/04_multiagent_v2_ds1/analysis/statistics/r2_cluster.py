"""F3 step 1 (label-free; labels are never loaded). Hamming-1 single-linkage clusters over ALL distinct junction_aa sequences (pre-registered),
cluster x repertoire carrier matrix for clusters with >=2 distinct members and >=8 carrier repertoires.
usage: r2_cluster.py all|ge2"""
import gzip, csv, io, sys, time, os, json
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

mode = sys.argv[1]
D = "/workspace/data/discovery_320/"
C = "/workspace/work/statistics/r2_cache/"; os.makedirs(C, exist_ok=True)
t0 = time.time()
meta = list(csv.DictReader(io.StringIO(gzip.open(D + "metadata.csv.gz", "rt").read())))
sets = []
for m in meta:
    with gzip.open(D + m["filename"], "rt") as fh:
        rd = csv.reader(fh, delimiter="\t"); next(rd)
        sets.append(sorted(set(r[0] for r in rd)))
print("read %.0fs" % (time.time() - t0), flush=True)
vocab_list = sorted(set().union(*[set(s) for s in sets]))
vocab = {s: i for i, s in enumerate(vocab_list)}
ri = np.concatenate([np.full(len(s), i, dtype=np.int32) for i, s in enumerate(sets)])
ci = np.fromiter((vocab[x] for s in sets for x in s), dtype=np.int64)
del sets
nV = len(vocab_list)
cnt = np.bincount(ci, minlength=nV)
print("vocab %d entries %d %.0fs" % (nV, len(ci), time.time() - t0), flush=True)
use = np.ones(nV, bool) if mode == "all" else cnt >= 2
lens = np.fromiter((len(s) for s in vocab_list), dtype=np.int32, count=nV)
rng = np.random.default_rng(12345)
edges_a = []; edges_b = []; n_coll = 0; n_edges = 0
for L in sorted(set(lens[use].tolist())):
    idx = np.where(use & (lens == L))[0]
    if len(idx) < 2: continue
    arr = np.frombuffer("".join(vocab_list[i] for i in idx).encode("ascii"), dtype=np.uint8).reshape(len(idx), L)
    mult = rng.integers(1, 2 ** 62, size=L, dtype=np.uint64) | np.uint64(1)
    terms = arr.astype(np.uint64) * mult[None, :]
    H = terms.sum(1, dtype=np.uint64)
    for j in range(L):
        mh = H - terms[:, j]
        o = np.argsort(mh, kind="stable"); s = mh[o]
        same = np.where(s[1:] == s[:-1])[0]
        if len(same) == 0: continue
        a = o[same]; b = o[same + 1]
        hd = (arr[a] != arr[b]).sum(1)
        good = hd == 1
        n_coll += int((~good).sum()); n_edges += int(good.sum())
        edges_a.append(idx[a[good]]); edges_b.append(idx[b[good]])
    print("len %d n=%d edges so far %d coll %d %.0fs" % (L, len(idx), n_edges, n_coll, time.time() - t0), flush=True)
ea = np.concatenate(edges_a); eb = np.concatenate(edges_b)
G = sparse.coo_matrix((np.ones(len(ea), np.int8), (ea, eb)), shape=(nV, nV)).tocsr()
ncomp, comp = connected_components(G, directed=False)
print("components %d (incl singletons) %.0fs" % (ncomp, time.time() - t0), flush=True)
csize = np.bincount(comp, minlength=ncomp)
# restrict entries to used sequences
ent_ok = use[ci]
r_e = ri[ent_ok]; c_e = comp[ci[ent_ok]]
cand_comp = np.where(csize >= 2)[0]
is_cand = np.zeros(ncomp, bool); is_cand[cand_comp] = True
m = is_cand[c_e]
key = np.unique(r_e[m].astype(np.int64) * ncomp + c_e[m])
rr = (key // ncomp).astype(np.int32); cc = (key % ncomp).astype(np.int64)
kcl = np.bincount(cc, minlength=ncomp)
keep = np.where(kcl >= 8)[0]; remap = -np.ones(ncomp, np.int64); remap[keep] = np.arange(len(keep))
mm = remap[cc] >= 0
M = sparse.csr_matrix((np.ones(mm.sum(), np.float32), (rr[mm], remap[cc[mm]])), shape=(320, len(keep)))
sparse.save_npz(C + "clusters_%s_k8.npz" % mode, M)
np.savez(C + "clusters_%s_meta.npz" % mode, comp_id=keep, size=csize[keep], k=kcl[keep])
# member listing (up to 5 members per candidate cluster, shortest-first by vocab order) for reporting
pos = np.where(np.isin(comp, keep))[0]
order = np.argsort(comp[pos], kind="stable"); pos = pos[order]
mem = {}
for p in pos:
    c = int(comp[p]); l = mem.setdefault(c, [])
    if len(l) < 5: l.append(vocab_list[p])
json.dump({str(k): v for k, v in mem.items()}, open(C + "clusters_%s_members.json" % mode, "w"))
tab = {"mode": mode, "n_sequences_used": int(use.sum()), "n_edges_hamming1_chain": int(n_edges), "n_hash_collisions_rejected": int(n_coll),
       "n_components_total": int(ncomp), "n_components_ge2_members": int((csize >= 2).sum()), "n_sequences_in_ge2_components": int(csize[csize >= 2].sum()),
       "largest_component_size": int(csize.max()),
       "size_quantiles_ge2_components": {q: float(np.percentile(csize[csize >= 2], q)) for q in (50, 90, 99, 99.9)},
       "n_clusters_ge2_members_k_ge_8": int(len(keep)), "candidate_cluster_size_max": int(csize[keep].max()),
       "candidate_cluster_size_median": float(np.median(csize[keep])), "candidate_k_max": int(kcl[keep].max()), "candidate_k_median": float(np.median(kcl[keep])),
       "n_candidates_with_k_eq_320_minus_small(k>=300)": int((kcl[keep] >= 300).sum()), "secs": time.time() - t0}
json.dump(tab, open("/workspace/results/statistics/r2_f3_clustering_summary_%s.json" % mode, "w"), indent=1)
print(tab)
