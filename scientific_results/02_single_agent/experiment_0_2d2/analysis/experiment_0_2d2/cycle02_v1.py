#!/usr/bin/env python3
"""Experiment 0.2D2 — Cycle 2.

Hypothesis H2: exact shared CDR3 sequences are non-randomly distributed across
positive and negative repertoires.

Primary global statistic: S = sum_i z_i^2, where z_i is the standardized
deviation of the number of positive repertoires containing sequence i from the
hypergeometric mean given its prevalence. Permutation-calibrated (5,000 label
permutations, seed 42).

Secondary: family-wise max|z| threshold; candidate sequence table; pairwise
repertoire overlap descriptives.
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import hypergeom

SEED = 42
OUT = "/workspace/results/experiment_0_2d2"
DERIVED = os.path.join(OUT, "derived")
B = 5000


def bh_qvalues(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        val = p[i] * n / (rank + 1)
        prev = min(prev, val)
        q[i] = prev
    return np.clip(q, 0, 1)


def z_scores(npos, k):
    mean = k / 2.0
    var = k * 0.25 * (100.0 - k) / 99.0
    z = np.zeros_like(mean, dtype=float)
    ok = var > 0
    z[ok] = (npos[ok] - mean[ok]) / np.sqrt(var[ok])
    return z


def main():
    rng = np.random.default_rng(SEED)
    meta = pd.read_csv(os.path.join("/workspace/data/experiment_0_2_input",
                                    "metadata.csv.gz"))
    labels = meta["label_positive"].astype(int).to_numpy()
    assert len(labels) == 100 and labels.sum() == 50

    pres = pd.read_csv(os.path.join(DERIVED, "shared_sequence_presence_v1.tsv.gz"),
                       sep="\t")
    seq_codes, seq_uniques = pd.factorize(pres["junction_aa"], sort=False)
    rep_idx = pres["rep_index"].to_numpy(dtype=int)
    n_seq = len(seq_uniques)
    print(f"shared sequences: {n_seq}; presence entries: {len(pres)}")

    k = np.bincount(seq_codes, minlength=n_seq).astype(float)
    assert (k >= 2).all()
    assert int(k.sum()) == len(pres)

    # check prevalence against the independently saved prevalence table
    prev_df = pd.read_csv(os.path.join(DERIVED, "sequence_prevalence_v1.tsv.gz"),
                          sep="\t")
    prev_shared = prev_df[prev_df["n_repertoires"] >= 2].set_index("junction_aa")["n_repertoires"]
    checked = prev_shared.reindex(seq_uniques)
    assert checked.notna().all()
    assert np.array_equal(checked.to_numpy(dtype=int), k.astype(int))
    print("prevalence counts reproduce the inspection table exactly")

    # sparse incidence matrix: n_seq x 100
    Bmat = sparse.csr_matrix((np.ones(len(pres), dtype=float), (seq_codes, rep_idx)),
                             shape=(n_seq, 100))

    npos_obs = np.asarray(Bmat @ labels.astype(float)).ravel()
    z_obs = z_scores(npos_obs, k)
    S_obs = float(np.sum(z_obs ** 2))
    maxabs_obs = float(np.max(np.abs(z_obs)))

    # hand check: k=2, npos=2 -> mean=1, var=2*.25*98/99=0.49495, z=1.4213
    z_check = z_scores(np.array([2.0]), np.array([2.0]))[0]
    assert abs(z_check - 1.0 / np.sqrt(2 * 0.25 * 98 / 99)) < 1e-12

    # ---- permutations ----
    perm_S = np.empty(B)
    perm_max = np.empty(B)
    perm_D = np.empty(B)
    # pairwise overlap matrix from the same incidence
    overlap = np.asarray((Bmat.T @ Bmat).todense())
    iu = np.triu_indices(100, k=1)

    def pair_stats(lab):
        pp = (lab[iu[0]] == 1) & (lab[iu[1]] == 1)
        nn = (lab[iu[0]] == 0) & (lab[iu[1]] == 0)
        pn = ~(pp | nn)
        ov = overlap[iu]
        return ov[pp].mean(), ov[nn].mean(), ov[pn].mean()

    PP_obs, NN_obs, PN_obs = pair_stats(labels)
    D_obs = PP_obs - PN_obs

    for b in range(B):
        perm = rng.permutation(labels)
        npos = np.asarray(Bmat @ perm.astype(float)).ravel()
        z = z_scores(npos, k)
        perm_S[b] = np.sum(z ** 2)
        perm_max[b] = np.max(np.abs(z))
        pp, nn, pn = pair_stats(perm)
        perm_D[b] = pp - pn
        if (b + 1) % 1000 == 0:
            print(f"  permutations {b + 1}/{B}")

    # identity / swap checks
    S_identity = float(np.sum(z_scores(np.asarray(Bmat @ labels.astype(float)).ravel(), k) ** 2))
    assert abs(S_identity - S_obs) < 1e-8
    S_swap = float(np.sum(z_scores(np.asarray(Bmat @ (1 - labels).astype(float)).ravel(), k) ** 2))
    assert abs(S_swap - S_obs) < 1e-8

    p_S = (1.0 + np.sum(perm_S >= S_obs)) / (1.0 + B)
    p_D = (1.0 + np.sum(perm_D >= D_obs)) / (1.0 + B)
    fwer_95 = float(np.quantile(perm_max, 0.95))
    fwer_99 = float(np.quantile(perm_max, 0.99))

    # ---- per-sequence hypergeometric p and BH (descriptive) ----
    npos_int = npos_obs.astype(int)
    k_int = k.astype(int)
    # two-sided hypergeometric p; min(2*min(cdf, sf), 1)
    cdf = hypergeom.cdf(npos_int, 100, k_int, 50)
    sf = hypergeom.sf(npos_int - 1, 100, k_int, 50)
    p_hyp = np.minimum(1.0, 2.0 * np.minimum(cdf, sf))
    q_hyp = bh_qvalues(p_hyp)

    cand = pd.DataFrame({
        "junction_aa": seq_uniques,
        "n_repertoires": k_int,
        "n_positive": npos_int,
        "n_negative": k_int - npos_int,
        "z": z_obs,
        "direction": np.where(z_obs > 0, "positive", "negative"),
        "hypergeom_p_two_sided": p_hyp,
        "bh_q": q_hyp,
        "exceeds_fwer_95": np.abs(z_obs) > fwer_95,
        "exceeds_fwer_99": np.abs(z_obs) > fwer_99,
        "sequence_length": [len(s) for s in seq_uniques],
    })
    cand_sorted = cand.reindex(cand["z"].abs().sort_values(ascending=False).index)
    cand_sorted.to_csv(os.path.join(OUT, "cycle02_candidate_sequences_v1.tsv.gz"),
                       sep="\t", index=False, compression="gzip")

    top = cand_sorted.head(30).copy()

    res = {
        "cycle": "C2",
        "hypothesis": "exact shared sequences show label-associated prevalence skew",
        "n_shared_sequences": int(n_seq),
        "n_presence_entries": int(len(pres)),
        "n_permutations": B,
        "S_observed": S_obs,
        "S_perm_mean": float(perm_S.mean()),
        "S_perm_sd": float(perm_S.std(ddof=1)),
        "S_perm_median": float(np.median(perm_S)),
        "S_ratio_obs_to_median_null": float(S_obs / np.median(perm_S)),
        "p_S_one_sided": float(p_S),
        "maxabs_z_observed": maxabs_obs,
        "maxabs_z_null_95": fwer_95,
        "maxabs_z_null_99": fwer_99,
        "n_exceed_fwer_95": int(cand["exceeds_fwer_95"].sum()),
        "n_exceed_fwer_99": int(cand["exceeds_fwer_99"].sum()),
        "pairwise_PP_mean": float(PP_obs),
        "pairwise_NN_mean": float(NN_obs),
        "pairwise_PN_mean": float(PN_obs),
        "pairwise_D_PP_minus_PN": float(D_obs),
        "pairwise_D_perm_mean": float(perm_D.mean()),
        "pairwise_D_perm_sd": float(perm_D.std(ddof=1)),
        "pairwise_D_p_one_sided": float(p_D),
        "top_candidates": top.to_dict(orient="records"),
    }
    with open(os.path.join(OUT, "cycle02_results_v1.json"), "w") as fh:
        json.dump(res, fh, indent=2)

    lines = []
    lines.append("Cycle 2 results — exact shared-sequence prevalence")
    lines.append("=" * 60)
    lines.append(f"shared sequences analysed: {n_seq}; presence entries: {len(pres)}")
    lines.append("PRIMARY: S = sum z_i^2")
    lines.append(f"  S_obs = {S_obs:.3f}")
    lines.append(f"  permutation null: mean={perm_S.mean():.3f}, sd={perm_S.std(ddof=1):.3f}, "
                 f"median={np.median(perm_S):.3f}")
    lines.append(f"  ratio obs/median(null) = {S_obs/np.median(perm_S):.4f}")
    lines.append(f"  one-sided p = {p_S:.6g}")
    lines.append("")
    lines.append("FAMILY-WISE max|z|")
    lines.append(f"  observed max|z| = {maxabs_obs:.3f}")
    lines.append(f"  null 95th pct = {fwer_95:.3f}; 99th pct = {fwer_99:.3f}")
    lines.append(f"  sequences exceeding 95% threshold: {int(cand['exceeds_fwer_95'].sum())}")
    lines.append(f"  sequences exceeding 99% threshold: {int(cand['exceeds_fwer_99'].sum())}")
    lines.append("")
    lines.append("Top 15 candidates by |z|:")
    lines.append(top.head(15)[["junction_aa", "n_repertoires", "n_positive",
                               "n_negative", "z", "hypergeom_p_two_sided",
                               "bh_q", "exceeds_fwer_95"]].to_string(index=False))
    lines.append("")
    lines.append("SECONDARY pairwise exact-sequence overlap:")
    lines.append(f"  mean PP = {PP_obs:.3f}; NN = {NN_obs:.3f}; PN = {PN_obs:.3f}")
    lines.append(f"  D = PP - PN = {D_obs:.3f}; permutation mean={perm_D.mean():.3f}, "
                 f"sd={perm_D.std(ddof=1):.3f}, one-sided p={p_D:.6g}")
    lines.append("")
    lines.append("Checks passed: prevalence reproduced from incidence; identity permutation")
    lines.append("reproduces S; swapping labels leaves S unchanged; hand hypergeometric z check.")
    with open(os.path.join(OUT, "cycle02_results_v1.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
