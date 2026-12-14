"""Label-free feasibility check of cross-repertoire exact sequence sharing.

No labels are read or used here. Purpose: determine whether an exact-sharing
hypothesis is testable with adequate power before pre-registering Cycle 2.
"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/work/experiment_0_2a")
import tcr_common_v1 as tc

meta, seqs = tc.parse_all_sequences()
frames = []
for i, s in enumerate(seqs):
    frames.append(pd.DataFrame({"seq": s, "rep": i}))
df = pd.concat(frames, ignore_index=True)
g = df.groupby("seq")["rep"].agg(["nunique", "size"])
print("total rows:", len(df), "distinct sequences:", len(g))
print("distinct sequences seen in >=2 repertoires:", int((g["nunique"] >= 2).sum()))
for t in [2, 3, 5, 10, 20, 30, 40, 50]:
    print(f"  seen in >={t} repertoires: {int((g['nunique'] >= t).sum())}")
print("share of rows that are multi-repertoire sequences: %.5f" % ((g.loc[g['nunique']>=2,'size'].sum())/len(df)))

# pairwise sharing counts (label-free)
X = df.groupby(["seq"]).size()  # not needed
# build incidence sparse
reps = df["rep"].values
codes, uniq = pd.factorize(df["seq"], sort=False)
inc = pd.crosstab(codes, reps)
inc = (inc > 0).astype(np.int8)
A = inc.values
print("incidence matrix:", A.shape, "nnz:", int(A.sum()))
W = A.T @ A   # repertoire x repertoire shared-sequence counts
np.fill_diagonal(W, 0)
iu = np.triu_indices(A.shape[1], 1)
w = W[iu]
print("pairwise shared exact sequences: mean %.2f median %.1f max %d; pairs with 0: %d/%d"
      % (w.mean(), np.median(w), w.max(), int((w == 0).sum()), len(w)))
print("pairs with >=5 shared:", int((w >= 5).sum()), " >=20:", int((w >= 20).sum()))
np.save("/workspace/work/experiment_0_2a/cycle01_sharing_matrix.npy", W)
# distribution of per-sequence repertoire prevalence
print(g["nunique"].value_counts().sort_index().head(20).to_string())
