"""
Cycle 1 (v1): Global sequence-composition association with the repertoire label.

Pre-registered in results/experiment_0_2a/experiment_log.md before execution.

Analysis:
  - repertoire-level k-mer (k=3,4) relative-frequency profiles, L2-normalised
  - cosine distance; one-way PERMANOVA, 9999 label permutations (seed 42)
  - Holm correction across the two pre-specified k values
  - descriptive within/between-label distances and 5-NN label agreement vs null
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, "/workspace/work/experiment_0_2a")
import tcr_common_v1 as tc

OUT = tc.RESULTS
t0 = time.time()

meta = tc.get_meta()
labels = meta["label"].values
print("n repertoires:", len(meta), "labels:", np.bincount(labels))

rows = []
dist_summaries = {}
for k in (3, 4):
    X = tc.get_kmer_matrix(k)
    print(f"k={k}: matrix {X.shape}, nnz {X.nnz}, density {X.nnz/np.prod(X.shape):.4f}")
    # relative frequencies per repertoire then L2 normalisation
    counts = np.asarray(X.sum(axis=1)).ravel()
    P = sp.diags(1.0 / counts) @ X
    Pn = tc.l2_rows(P)
    D = tc.cosine_distance_matrix(Pn)
    D2 = D ** 2
    res = tc.permanova(D2, labels, n_perm=9999, seed=42)
    print(f"k={k}: F={res['F']:.4f}  R2={res['R2']:.4f}  p={res['p']:.4f}  "
          f"null_mean={res['null_mean']:.4f} null_p95={res['null_p95']:.4f}")

    # descriptive within/between distances
    iu = np.triu_indices(len(labels), 1)
    dd = D[iu]
    same = labels[iu[0]] == labels[iu[1]]
    within_mean = float(dd[same].mean())
    between_mean = float(dd[~same].mean())
    # per-repertoire mean distance to same vs other label
    per_rep = []
    for i in range(len(labels)):
        m_same = labels == labels[i]
        m_same[i] = False
        m_diff = labels != labels[i]
        per_rep.append([D[i, m_same].mean(), D[i, m_diff].mean()])
    per_rep = np.array(per_rep)
    diff_paired = per_rep[:, 0] - per_rep[:, 1]
    # permutation null for the paired (same - other) difference
    rng = np.random.default_rng(42)
    null_diff = np.empty(999)
    for t in range(999):
        lab = rng.permutation(labels)
        vals = []
        for i in range(len(lab)):
            m_s = lab == lab[i]; m_s[i] = False
            m_d = lab != lab[i]
            vals.append(D[i, m_s].mean() - D[i, m_d].mean())
        null_diff[t] = np.mean(vals)
    p_diff = (1 + np.sum(null_diff <= np.mean(diff_paired))) / (1 + null_diff.size)

    agree = tc.nn_label_agreement(D, labels, k=5)
    nn_null = tc.permutation_nn_null(D, labels, k=5, n_perm=1999, seed=42)
    p_nn = (1 + np.sum(nn_null >= agree.mean())) / (1 + nn_null.size)

    print(f"k={k}: mean cosine dist within={within_mean:.5f} between={between_mean:.5f}")
    print(f"k={k}: mean per-repertoire (same-other) diff={diff_paired.mean():+.6f} p={p_diff:.4f}")
    print(f"k={k}: 5NN label agreement={agree.mean():.4f} null_mean={nn_null.mean():.4f} p={p_nn:.4f}")

    rows.append(dict(k=k, F=res["F"], R2=res["R2"], p=res["p"],
                     null_mean=res["null_mean"], null_p95=res["null_p95"],
                     within_mean=within_mean, between_mean=between_mean,
                     diff_mean=float(diff_paired.mean()), diff_p=p_diff,
                     nn_agree=float(agree.mean()), nn_null_mean=float(nn_null.mean()),
                     nn_p=p_nn))
    dist_summaries[k] = D
    np.save(os.path.join(tc.WORK, f"cycle01_cosine_distance_k{k}.npy"), D)

tab = pd.DataFrame(rows)
tab["p_holm"] = tc.holm(tab["p"].values)
tab.to_csv(os.path.join(OUT, "cycle01_permanova_results.csv"), index=False)
print("\n", tab.to_string(index=False))

with open(os.path.join(OUT, "cycle01_results_summary.json"), "w") as f:
    json.dump(dict(rows=rows, p_holm=tab["p_holm"].tolist(),
                   runtime_s=time.time() - t0), f, indent=2)
print("\nruntime %.1fs" % (time.time() - t0))
