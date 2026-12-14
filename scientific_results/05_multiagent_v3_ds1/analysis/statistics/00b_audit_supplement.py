#!/usr/bin/env python
"""
00b_audit_supplement.py -- label-free supplementary checks for the V3 data audit.

1. Decomposition of pairwise shared-sequence counts by incidence stratum.
   A same-donor / duplicated-sample pair would show excess sharing of RARE
   sequences (incidence 2), whereas background overlap is dominated by
   highly public sequences. Incidence-2 sharing is compared with a
   Poisson/multinomial null (each incidence-2 sequence's pair placed
   uniformly over the 4950 pairs; reasonable here because all repertoires
   have identical depth), with a Bonferroni threshold over 4950 pairs.
2. Anatomy of non-canonical and very short junctions.
3. Row-order check (are files sorted by length / lexicographically?).
4. Most public sequences (incidence, length) -- local descriptive only.

Labels are NOT read or used in this script.
"""
import csv
import gzip
import io
import json
import os
import time
from collections import Counter

import numpy as np
from scipy import sparse, stats

DATA_DIR = "/workspace/data/benchmark_100"
META_PATH = os.path.join(DATA_DIR, "metadata.csv.gz")
OUT_DIR = "/workspace/results/statistics/00_data_audit"
T0 = time.perf_counter()

with gzip.open(META_PATH, "rt", encoding="utf-8", newline="") as fh:
    rows = list(csv.reader(fh))
hdr = rows[0]
rep_ids = [r[hdr.index("repertoire_id")] for r in rows[1:] if r]
fnames = [r[hdr.index("filename")] for r in rows[1:] if r]
n_rep = len(rep_ids)

seq_index = {}
rep_cols = []
first_noncanon = Counter()
last_noncanon = Counter()
n_noncanon = 0
n_short = Counter()          # length thresholds
n_short_noncanon = 0
n_bad_start_only = n_bad_end_only = n_bad_both = 0
order_rho = []
frac_lex_sorted = []
frac_len_nondecr = []
for fn in fnames:
    with gzip.open(os.path.join(DATA_DIR, fn), "rt", encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    if lines[-1] == "":
        lines = lines[:-1]
    assert lines[0] == "junction_aa"
    seqs = lines[1:]
    L = np.fromiter((len(s) for s in seqs), dtype=np.int32, count=len(seqs))
    order_rho.append(stats.spearmanr(np.arange(len(seqs)), L).statistic)
    frac_lex_sorted.append(np.mean([a <= b for a, b in zip(seqs[:-1], seqs[1:])]))
    frac_len_nondecr.append(float(np.mean(np.diff(L) >= 0)))
    for s in seqs:
        sc, ef = s[0] == "C", s[-1] in ("F", "W")
        if len(s) < 8:
            n_short["lt8"] += 1
            if not (sc and ef):
                n_short_noncanon += 1
        if len(s) < 5:
            n_short["lt5"] += 1
        if not (sc and ef):
            n_noncanon += 1
            if not sc and ef:
                n_bad_start_only += 1
                first_noncanon[s[0]] += 1
            elif sc and not ef:
                n_bad_end_only += 1
                last_noncanon[s[-1]] += 1
            else:
                n_bad_both += 1
                first_noncanon[s[0]] += 1
                last_noncanon[s[-1]] += 1
    cols = []
    for s in set(seqs):
        j = seq_index.get(s)
        if j is None:
            j = len(seq_index)
            seq_index[s] = j
        cols.append(j)
    rep_cols.append(np.array(sorted(cols), dtype=np.int64))

n_seq = len(seq_index)
indptr = np.zeros(n_rep + 1, dtype=np.int64)
indptr[1:] = np.cumsum([len(c) for c in rep_cols])
A = sparse.csr_matrix((np.ones(indptr[-1]), np.concatenate(rep_cols), indptr), shape=(n_rep, n_seq))
inc = np.asarray(A.sum(axis=0)).ravel().astype(np.int64)
iu = np.triu_indices(n_rep, 1)
n_pairs = len(iu[0])

# identity check: mean pairwise intersection == sum_j C(k_j,2) / n_pairs
I_all = (A @ A.T).toarray()[iu]
identity_lhs = float(I_all.mean())
identity_rhs = float((inc * (inc - 1) / 2).sum() / n_pairs)

strata = [(2, 2, "2"), (3, 5, "3-5"), (6, 10, "6-10"), (11, 50, "11-50"), (51, 10**9, ">50")]
decomp = {}
pair_counts = {}
for lo, hi, name in strata:
    m = (inc >= lo) & (inc <= hi)
    As = A[:, np.where(m)[0]]
    Is = (As @ As.T).toarray()[iu]
    pair_counts[name] = Is
    decomp[name] = {"n_sequences": int(m.sum()),
                    "expected_mean_shared_per_pair": float((inc[m] * (inc[m] - 1) / 2).sum() / n_pairs),
                    "observed_mean": float(Is.mean()), "sd": float(Is.std(ddof=1)),
                    "min": int(Is.min()), "median": float(np.median(Is)), "max": int(Is.max()),
                    "share_of_mean_total_intersection": float(Is.mean() / identity_lhs)}

# incidence-2 null: each incidence-2 sequence assigned to one pair; equal depths ->
# approx Poisson(lambda = n2 / n_pairs) per pair. Bonferroni over n_pairs.
c2 = pair_counts["2"]
lam = c2.sum() / n_pairs
pois_p = stats.poisson.sf(c2 - 1, lam)       # P(X >= observed)
bonf = np.minimum(1.0, pois_p * n_pairs)
var_ratio = float(c2.var(ddof=1) / c2.mean())
top2 = np.argsort(-c2)[:10]
top_inc2_pairs = [{"rep_a": rep_ids[iu[0][k]], "rep_b": rep_ids[iu[1][k]], "shared_incidence2": int(c2[k]),
                   "poisson_p": float(pois_p[k]), "bonferroni_p": float(bonf[k]),
                   "total_shared": int(I_all[k])} for k in top2]
# also low-incidence (2-5) combined, robust z
c25 = pair_counts["2"] + pair_counts["3-5"]
med25 = np.median(c25)
mad25 = np.median(np.abs(c25 - med25)) * 1.4826
rz25 = (c25 - med25) / mad25
top25 = np.argsort(-c25)[:5]

# decomposition of the pair flagged in 00_data_audit (highest Jaccard)
ia = rep_ids.index("c3db399bcaa57a640cfa2197d5889e90")
ib = rep_ids.index("8c458f7ea2d16143881c7f31a23981d3")
kflag = int(np.where((iu[0] == min(ia, ib)) & (iu[1] == max(ia, ib)))[0][0])
flag_decomp = {name: {"shared": int(pair_counts[name][kflag]),
                      "pair_percentile": float(stats.percentileofscore(pair_counts[name], pair_counts[name][kflag]))}
               for _, _, name in strata}
flag_decomp["incidence2_poisson_p"] = float(pois_p[kflag])
flag_decomp["incidence2_bonferroni_p"] = float(bonf[kflag])
flag_decomp["low_incidence_2to5_robust_z"] = float(rz25[kflag])
# per-repertoire count of >50-incidence sequences (publicness of a repertoire) for the flagged reps
m_pub = (inc > 50).astype(float)
pub_per_rep = np.asarray(A @ m_pub).ravel()
flag_decomp["n_seqs_incidence_gt50_in_rep_a"] = float(pub_per_rep[ia])
flag_decomp["n_seqs_incidence_gt50_in_rep_b"] = float(pub_per_rep[ib])
flag_decomp["n_seqs_incidence_gt50_per_rep_distribution"] = {
    "min": float(pub_per_rep.min()), "median": float(np.median(pub_per_rep)),
    "p95": float(np.percentile(pub_per_rep, 95)), "max": float(pub_per_rep.max())}
rank_a = int((pub_per_rep > pub_per_rep[ia]).sum()) + 1
rank_b = int((pub_per_rep > pub_per_rep[ib]).sum()) + 1
flag_decomp["publicness_rank_a_of_100"] = rank_a
flag_decomp["publicness_rank_b_of_100"] = rank_b

inv = {j: s for s, j in seq_index.items()}
top_pub = np.argsort(-inc)[:20]
top_public = [{"junction_aa": inv[int(j)], "incidence": int(inc[j]), "length": len(inv[int(j)])} for j in top_pub]
pub_len = np.array([len(inv[int(j)]) for j in np.where(inc > 50)[0]])
all_len_unique = np.fromiter((len(s) for s in seq_index), dtype=np.int32, count=n_seq)

out = {
    "labels_used": False,
    "intersection_identity_check": {"mean_pair_intersection": identity_lhs,
                                    "sum_C(k,2)/n_pairs": identity_rhs,
                                    "match": abs(identity_lhs - identity_rhs) < 1e-6},
    "pair_shared_count_by_incidence_stratum": decomp,
    "incidence2_null_test": {
        "null": "Poisson(lambda = total incidence-2 sequences / 4950) per pair; equal depth repertoires",
        "lambda": float(lam), "observed_variance_to_mean_ratio": var_ratio,
        "n_pairs_bonferroni_p_lt_0.05": int((bonf < 0.05).sum()),
        "min_bonferroni_p": float(bonf.min()), "top10_pairs": top_inc2_pairs},
    "low_incidence_2to5_shared": {"median": float(med25), "mad_scaled": float(mad25),
                                  "max": int(c25.max()), "max_robust_z": float(rz25.max()),
                                  "top5": [{"rep_a": rep_ids[iu[0][k]], "rep_b": rep_ids[iu[1][k]],
                                            "shared": int(c25[k]), "robust_z": float(rz25[k])} for k in top25]},
    "highest_jaccard_pair_decomposition": flag_decomp,
    "noncanonical_anatomy": {
        "n_noncanonical_rows": n_noncanon,
        "bad_start_only": n_bad_start_only, "bad_end_only": n_bad_end_only, "bad_both": n_bad_both,
        "first_residue_when_start_not_C": dict(first_noncanon.most_common()),
        "last_residue_when_end_not_FW": dict(last_noncanon.most_common()),
        "n_rows_len_lt8": n_short["lt8"], "n_rows_len_lt5": n_short["lt5"],
        "n_rows_len_lt8_and_noncanonical": n_short_noncanon},
    "row_order": {
        "spearman_rowindex_vs_length": {"min": float(np.min(order_rho)), "median": float(np.median(order_rho)),
                                        "max": float(np.max(order_rho))},
        "frac_adjacent_lex_sorted": {"min": float(np.min(frac_lex_sorted)), "median": float(np.median(frac_lex_sorted)),
                                     "max": float(np.max(frac_lex_sorted))},
        "frac_adjacent_length_nondecreasing": {"min": float(np.min(frac_len_nondecr)),
                                               "median": float(np.median(frac_len_nondecr)),
                                               "max": float(np.max(frac_len_nondecr))}},
    "public_sequences": {
        "top20_by_incidence": top_public,
        "length_of_incidence_gt50_sequences": {"n": int(len(pub_len)), "mean": float(pub_len.mean()),
                                               "median": float(np.median(pub_len))},
        "length_of_all_unique_sequences": {"mean": float(all_len_unique.mean()),
                                           "median": float(np.median(all_len_unique))}},
    "runtime_s": time.perf_counter() - T0,
}
with open(os.path.join(OUT_DIR, "data_audit_supplement.json"), "w") as fh:
    json.dump(out, fh, indent=2)

print(json.dumps({k: out[k] for k in ["intersection_identity_check", "pair_shared_count_by_incidence_stratum",
                                       "highest_jaccard_pair_decomposition", "noncanonical_anatomy", "row_order"]},
                 indent=1))
print("incidence2 null:", json.dumps({k: v for k, v in out["incidence2_null_test"].items() if k != "top10_pairs"}))
print("top3 inc2 pairs:", json.dumps(out["incidence2_null_test"]["top10_pairs"][:3]))
print("low-inc 2-5:", json.dumps({k: v for k, v in out["low_incidence_2to5_shared"].items() if k != "top5"}))
print("public:", json.dumps(out["public_sequences"]["length_of_incidence_gt50_sequences"]),
      json.dumps(out["public_sequences"]["length_of_all_unique_sequences"]))
print("top5 public:", json.dumps(out["public_sequences"]["top20_by_incidence"][:5]))
print(f"[done] {out['runtime_s']:.1f}s")
