"""Label-free feasibility check of cross-repertoire exact sequence sharing (v2, fast)."""
import sys, numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, "/workspace/work/experiment_0_2a")
import tcr_common_v1 as tc

meta, seqs = tc.parse_all_sequences()
allseq = np.concatenate([np.asarray(s, dtype=object) for s in seqs])
rep = np.repeat(np.arange(len(seqs)), [len(s) for s in seqs])
codes, uniq = pd.factorize(allseq)
print("total rows:", allseq.size, "distinct sequences:", len(uniq), flush=True)

prev = np.bincount(codes, minlength=len(uniq))  # row counts
nrep = np.bincount(codes, minlength=len(uniq))  # placeholder
A = sp.coo_matrix((np.ones(allseq.size, dtype=np.int8), (codes, rep)),
                  shape=(len(uniq), len(seqs)))
A = (A.tocsr() > 0).astype(np.int8)
nrep = np.asarray(A.sum(axis=1)).ravel()
print("distinct sequences seen in >=2 repertoires:", int((nrep >= 2).sum()), flush=True)
for t in [2,3,5,10,20,30,40,50]:
    print(f"  seen in >={t} repertoires: {int((nrep>=t).sum())}", flush=True)
print("share of rows that are multi-repertoire sequences: %.5f" % (float(prev[nrep>=2].sum())/allseq.size), flush=True)

W = (A.T @ A).toarray(); np.fill_diagonal(W, 0)
iu = np.triu_indices(len(seqs), 1); w = W[iu]
print("pairwise shared exact sequences: mean %.2f median %.1f max %d; zero pairs %d/%d"
      % (w.mean(), np.median(w), w.max(), int((w==0).sum()), len(w)), flush=True)
print("pairs with >=5 shared:", int((w>=5).sum()), " >=20:", int((w>=20).sum()), flush=True)
np.save("/workspace/work/experiment_0_2a/cycle01_sharing_matrix.npy", W)
sp.save_npz("/workspace/work/experiment_0_2a/cache/seq_incidence.npz", A)
with open("/workspace/work/experiment_0_2a/cache/seq_index.npy","wb") as f:
    np.save(f, uniq)
print("prevalence distribution (n repertoires: count):", flush=True)
print(pd.Series(nrep).value_counts().sort_index().head(25).to_string(), flush=True)
