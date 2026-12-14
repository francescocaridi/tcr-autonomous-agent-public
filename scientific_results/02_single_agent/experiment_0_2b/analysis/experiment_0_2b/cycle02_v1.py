"""Experiment 0.2B - Cycle 2.

H2 (pre-registered): positive-labelled repertoires share more sequence content with one
another than negative-labelled repertoires do, beyond label-permutation expectation.

Unit: repertoire (n=100). Pairwise similarities are dependent; inference permutes labels
and recomputes the full statistic.
"""
import gzip, os, json, itertools
from collections import Counter, defaultdict
import numpy as np
import pandas as pd
from scipy.stats import rankdata

SEED = 42
rng = np.random.default_rng(SEED)
B = 5000
IN = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2b"

meta = pd.read_csv(os.path.join(IN, "metadata.csv.gz")).sort_values("repertoire_id").reset_index(drop=True)
y = meta.label_positive.to_numpy().astype(int)
npos = int(y.sum()); nneg = len(y) - npos
print("n repertoires:", len(y), "pos/neg:", npos, nneg)

# ------------------------------------------------------------ load sequences
seq_sets = []
seq_lists = []
for fn in meta.filename:
    with gzip.open(os.path.join(IN, fn), "rt") as fh:
        fh.readline()
        seqs = [ln.rstrip("\n") for ln in fh if ln.strip() != ""]
    seq_lists.append(seqs)
    seq_sets.append(set(seqs))

uniq_n = np.array([len(s) for s in seq_sets])
print("unique seqs per repertoire: mean %.1f range %d-%d" % (uniq_n.mean(), uniq_n.min(), uniq_n.max()))

# global presence counts over repertoires (each sequence once per repertoire)
glob = Counter()
for s in seq_sets:
    glob.update(s)
print("total distinct sequences across all repertoires:", len(glob))
shared_seqs = {q for q, c in glob.items() if c >= 2}
print("sequences observed in >=2 repertoires:", len(shared_seqs),
      "| >=5:", sum(1 for c in glob.values() if c >= 5),
      "| >=8:", sum(1 for c in glob.values() if c >= 8))

# ------------------------------------------------------------ exact-sharing matrix
shared_sets = [s & shared_seqs for s in seq_sets]
M_exact = np.zeros((len(y), len(y)), dtype=float)
for i in range(len(y)):
    for j in range(i + 1, len(y)):
        inter = len(shared_sets[i] & shared_sets[j])
        denom = np.sqrt(uniq_n[i] * uniq_n[j])
        M_exact[i, j] = M_exact[j, i] = inter / denom
raw_inter = np.array([[len(shared_sets[i] & shared_sets[j]) for j in range(len(y))]
                      for i in range(len(y))])

# ------------------------------------------------------------ 3-mer cosine matrix
AAS = "ACDEFGHIKLMNPQRSTVWY"
vocab = [a + b + c for a in AAS for b in AAS for c in AAS]
vidx = {k: i for i, k in enumerate(vocab)}
K = np.zeros((len(y), len(vocab)), dtype=np.float32)
for i, seqs in enumerate(seq_lists):
    c = Counter()
    for s in seqs:
        for p in range(len(s) - 2):
            c[s[p:p+3]] += 1
    for kmer, v in c.items():
        K[i, vidx[kmer]] = v
    print("3-mer counted repertoire", i, "distinct", len(c), flush=True)
Kn = K / np.linalg.norm(K, axis=1, keepdims=True)
M_3mer = (Kn @ Kn.T).astype(float)

# ------------------------------------------------------------ statistics
def auc_score(scores, labels):
    r = rankdata(scores)
    n1 = labels.sum(); n0 = len(labels) - n1
    return (r[labels == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

def within_stats(M, labels):
    p = np.argsort(-labels, kind="mergesort")  # positives first
    Mp = M[np.ix_(p, p)]
    a = Mp[:npos, :npos].sum() - np.trace(Mp[:npos, :npos])
    b = Mp[npos:, npos:].sum() - np.trace(Mp[npos:, npos:])
    stat = a / (npos * (npos - 1)) - b / (nneg * (nneg - 1))
    return stat, a / (npos * (npos - 1)), b / (nneg * (nneg - 1))

def loo_auc(M, labels):
    p = np.argsort(-labels, kind="mergesort")
    Mp = M[np.ix_(p, p)]
    pos_block = Mp[:npos, :npos]
    neg_block = Mp[npos:, npos:]
    cross = Mp[:npos, npos:]
    score_pos = (pos_block.sum(axis=1) - np.diag(pos_block)) / (npos - 1) - cross.mean(axis=1)
    score_neg = (neg_block.sum(axis=1) - np.diag(neg_block)) / (nneg - 1) - cross.mean(axis=0)
    scores = np.concatenate([score_pos, score_neg])
    lab = np.concatenate([np.ones(npos), np.zeros(nneg)])
    return auc_score(scores, lab)

def run_tests(M, name):
    obs_stat, wp, wn = within_stats(M, y)
    obs_auc = loo_auc(M, y)
    ge_stat = 0; ge_auc = 0
    null_stat = np.empty(B); null_auc = np.empty(B)
    for b in range(B):
        yp = rng.permutation(y)
        s, _, _ = within_stats(M, yp)
        a = loo_auc(M, yp)
        null_stat[b] = s; null_auc[b] = a
        if abs(s) >= abs(obs_stat): ge_stat += 1
        if abs(a - 0.5) >= abs(obs_auc - 0.5): ge_auc += 1
    p_stat = (1 + ge_stat) / (1 + B)
    p_auc = (1 + ge_auc) / (1 + B)
    print("\n[%s] within-pos mean=%.6g within-neg mean=%.6g diff=%.6g  perm p=%.4f"
          % (name, wp, wn, obs_stat, p_stat))
    print("[%s] LOO sharing AUC=%.4f  perm(two-sided) p=%.4f" % (name, obs_auc, p_auc))
    print("[%s] null stat 2.5-97.5%%: %.6g .. %.6g | null AUC: %.3f .. %.3f"
          % (name, np.quantile(null_stat, .025), np.quantile(null_stat, .975),
             np.quantile(null_auc, .025), np.quantile(null_auc, .975)))
    return dict(within_pos=float(wp), within_neg=float(wn), diff=float(obs_stat),
                stat_perm_p=float(p_stat), loo_auc=float(obs_auc),
                auc_perm_p=float(p_auc),
                null_stat_q=[float(np.quantile(null_stat, .025)), float(np.quantile(null_stat, .975))],
                null_auc_q=[float(np.quantile(null_auc, .025)), float(np.quantile(null_auc, .975))])

res = {}
res["exact"] = run_tests(M_exact, "exact sharing")
res["3mer"] = run_tests(M_3mer, "3-mer cosine")

# descriptive between-group sharing
def group_means(M):
    iu = np.triu_indices(len(y), 1)
    vals = M[iu]
    lab_i, lab_j = y[iu[0]], y[iu[1]]
    within_p = vals[(lab_i == 1) & (lab_j == 1)]
    within_n = vals[(lab_i == 0) & (lab_j == 0)]
    between = vals[lab_i != lab_j]
    return (float(within_p.mean()), float(np.median(within_p)),
            float(within_n.mean()), float(np.median(within_n)),
            float(between.mean()), float(np.median(between)),
            len(within_p), len(within_n), len(between))

res["descriptive"] = dict(zip(
    ["exact_within_pos_mean", "exact_within_pos_median", "exact_within_neg_mean",
     "exact_within_neg_median", "exact_between_mean", "exact_between_median",
     "n_within_pos_pairs", "n_within_neg_pairs", "n_between_pairs"], group_means(M_exact)))
res["descriptive"]["raw_shared_mean"] = float(raw_inter[np.triu_indices(len(y), 1)].mean())
print("\n", json.dumps(res["descriptive"], indent=2))

# ------------------------------------------------------------ candidate sequences (exploratory)
# Only run if exact primary stat p < 0.05 (pre-registered trigger).
cand = None
if res["exact"]["stat_perm_p"] < 0.05:
    cand_seqs = [q for q, c in glob.items() if c >= 8]
    pres = np.array([[1 if q in s else 0 for s in seq_sets] for q in cand_seqs], dtype=np.int8)
    prev_pos = pres[:, y == 1].sum(axis=1); prev_neg = pres[:, y == 0].sum(axis=1)
    diff = prev_pos - prev_neg
    obs_max = np.abs(diff).max()
    ge = 0
    for b in range(B):
        yp = rng.permutation(y)
        d = pres[:, yp == 1].sum(axis=1) - pres[:, yp == 0].sum(axis=1)
        if np.abs(d).max() >= obs_max: ge += 1
    pmax = (1 + ge) / (1 + B)
    cand = pd.DataFrame(dict(sequence=cand_seqs, n_rep=pres.sum(axis=1),
                             prev_pos=prev_pos, prev_neg=prev_neg, diff=diff))
    cand = cand.reindex(cand["diff"].abs().sort_values(ascending=False).index)
    cand.to_csv(os.path.join(OUT, "c2_candidate_sequences.csv"), index=False)
    res["candidates"] = dict(n_candidate_seqs=int(len(cand_seqs)), max_abs_diff=int(obs_max),
                             maxstat_perm_p=float(pmax))
    print("\ncandidate max-stat perm p=%.4f; top rows:" % pmax)
    print(cand.head(15).to_string(index=False))

np.savez_compressed(os.path.join(OUT, "c2_similarity_matrices.npz"),
                    M_exact=M_exact, M_3mer=M_3mer, raw_inter=raw_inter,
                    uniq_n=uniq_n, y=y)
with open(os.path.join(OUT, "c2_results.json"), "w") as fh:
    json.dump(res, fh, indent=2)
print("\n", json.dumps({k: v for k, v in res.items() if k != "descriptive"}, indent=2))
