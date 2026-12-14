#!/usr/bin/env python3
"""Experiment 0.2D2 — Cycle 2 post-hoc robustness checks.

These are sensitivity analyses performed AFTER observing the Cycle 2 result.
They are not pre-registered primary inference and cannot confirm the signal.
They ask whether the weak global S excess is concentrated in particular
prevalence strata, depends on the single top candidate or on very public
sequences, and whether a negative-direction pairwise overlap signal exists.
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd
from scipy import sparse

SEED = 42
B = 5000
OUT = "/workspace/results/experiment_0_2d2"
DERIVED = os.path.join(OUT, "derived")
TOP_CANDIDATE = "CAITRSTGNGEQYF"
BINS = [(2, 5), (6, 10), (11, 20), (21, 40), (41, 60), (61, 98)]


def z_scores(npos, k):
    mean = k / 2.0
    var = k * 0.25 * (100.0 - k) / 99.0
    z = np.zeros_like(mean, dtype=float)
    ok = var > 0
    z[ok] = (npos[ok] - mean[ok]) / np.sqrt(var[ok])
    return z


def main():
    rng = np.random.default_rng(SEED)
    meta = pd.read_csv("/workspace/data/experiment_0_2_input/metadata.csv.gz")
    labels = meta["label_positive"].astype(int).to_numpy()
    pres = pd.read_csv(os.path.join(DERIVED, "shared_sequence_presence_v1.tsv.gz"),
                       sep="\t")
    seq_codes, seq_uniques = pd.factorize(pres["junction_aa"], sort=False)
    rep_idx = pres["rep_index"].to_numpy(dtype=int)
    n_seq = len(seq_uniques)
    Bmat = sparse.csr_matrix((np.ones(len(pres), dtype=float), (seq_codes, rep_idx)),
                             shape=(n_seq, 100))
    k = np.bincount(seq_codes, minlength=n_seq).astype(float)
    npos_obs = np.asarray(Bmat @ labels.astype(float)).ravel()
    z_obs = z_scores(npos_obs, k)

    idx_top = int(np.where(seq_uniques == TOP_CANDIDATE)[0][0])
    mask_not_top = np.ones(n_seq, dtype=bool)
    mask_not_top[idx_top] = False
    mask_not_high = k <= 60

    overlap = np.asarray((Bmat.T @ Bmat).todense())
    iu = np.triu_indices(100, k=1)
    ov = overlap[iu]

    def dneg(lab):
        nn = (lab[iu[0]] == 0) & (lab[iu[1]] == 0)
        pn = (lab[iu[0]] != lab[iu[1]])
        return ov[nn].mean() - ov[pn].mean()

    bin_masks = [(lo, hi, (k >= lo) & (k <= hi)) for lo, hi in BINS]
    obs = {
        "S_total": float(np.sum(z_obs ** 2)),
        "S_not_top": float(np.sum(z_obs[mask_not_top] ** 2)),
        "S_not_highprev": float(np.sum(z_obs[mask_not_high] ** 2)),
        "n_z_gt3": int(np.sum(np.abs(z_obs) > 3)),
        "n_z_gt3.5": int(np.sum(np.abs(z_obs) > 3.5)),
        "n_z_gt4": int(np.sum(np.abs(z_obs) > 4)),
        "D_neg": float(dneg(labels)),
        "bin_S": {f"{lo}-{hi}": float(np.sum(z_obs[m] ** 2)) for lo, hi, m in bin_masks},
        "bin_n": {f"{lo}-{hi}": int(m.sum()) for lo, hi, m in bin_masks},
    }

    perm = {key: np.empty(B) for key in
            ["S_total", "S_not_top", "S_not_highprev", "n_z_gt3", "n_z_gt3.5",
             "n_z_gt4", "D_neg"] + [f"bin_{lo}_{hi}" for lo, hi, _ in bin_masks]}
    for b in range(B):
        lab = rng.permutation(labels)
        npos = np.asarray(Bmat @ lab.astype(float)).ravel()
        z = z_scores(npos, k)
        perm["S_total"][b] = np.sum(z ** 2)
        perm["S_not_top"][b] = np.sum(z[mask_not_top] ** 2)
        perm["S_not_highprev"][b] = np.sum(z[mask_not_high] ** 2)
        perm["n_z_gt3"][b] = np.sum(np.abs(z) > 3)
        perm["n_z_gt3.5"][b] = np.sum(np.abs(z) > 3.5)
        perm["n_z_gt4"][b] = np.sum(np.abs(z) > 4)
        perm["D_neg"][b] = dneg(lab)
        for lo, hi, m in bin_masks:
            perm[f"bin_{lo}_{hi}"][b] = np.sum(z[m] ** 2)
        if (b + 1) % 1000 == 0:
            print(f"  permutations {b + 1}/{B}")

    def p_upper(obs_val, null):
        return float((1.0 + np.sum(null >= obs_val)) / (1.0 + len(null)))

    res = {
        "note": "post-hoc robustness checks; not primary inference",
        "observed": obs,
        "permutation_mean": {key: float(v.mean()) for key, v in perm.items()},
        "permutation_sd": {key: float(v.std(ddof=1)) for key, v in perm.items()},
        "p_values": {
            "S_total": p_upper(obs["S_total"], perm["S_total"]),
            "S_not_top": p_upper(obs["S_not_top"], perm["S_not_top"]),
            "S_not_highprev": p_upper(obs["S_not_highprev"], perm["S_not_highprev"]),
            "n_z_gt3": p_upper(obs["n_z_gt3"], perm["n_z_gt3"]),
            "n_z_gt3.5": p_upper(obs["n_z_gt3.5"], perm["n_z_gt3.5"]),
            "n_z_gt4": p_upper(obs["n_z_gt4"], perm["n_z_gt4"]),
            "D_neg": p_upper(obs["D_neg"], perm["D_neg"]),
            "bins": {f"{lo}-{hi}": p_upper(obs["bin_S"][f"{lo}-{hi}"],
                                            perm[f"bin_{lo}_{hi}"])
                     for lo, hi, _ in bin_masks},
        },
        "n_permutations": B,
    }
    with open(os.path.join(OUT, "cycle02_robustness_v1.json"), "w") as fh:
        json.dump(res, fh, indent=2)

    lines = []
    lines.append("Cycle 2 post-hoc robustness checks (exploratory, not primary)")
    lines.append("=" * 70)
    lines.append(f"S_total: obs={obs['S_total']:.1f}, null mean={perm['S_total'].mean():.1f}, "
                 f"p={res['p_values']['S_total']:.4g}")
    lines.append(f"S excluding top candidate {TOP_CANDIDATE}: "
                 f"obs={obs['S_not_top']:.1f}, null mean={perm['S_not_top'].mean():.1f}, "
                 f"p={res['p_values']['S_not_top']:.4g}")
    lines.append(f"S excluding prevalence>60: obs={obs['S_not_highprev']:.1f}, "
                 f"null mean={perm['S_not_highprev'].mean():.1f}, "
                 f"p={res['p_values']['S_not_highprev']:.4g}")
    lines.append("")
    lines.append("Prevalence-stratified S:")
    for lo, hi, _ in bin_masks:
        key = f"{lo}-{hi}"
        lines.append(f"  {key:>7} (n={obs['bin_n'][key]:5d}): "
                     f"obs={obs['bin_S'][key]:9.1f}, "
                     f"null mean={perm[f'bin_{lo}_{hi}'].mean():9.1f}, "
                     f"p={res['p_values']['bins'][key]:.4g}")
    lines.append("")
    lines.append(f"Counts |z|>3: obs={obs['n_z_gt3']}, null mean={perm['n_z_gt3'].mean():.1f}, "
                 f"p={res['p_values']['n_z_gt3']:.4g}")
    lines.append(f"Counts |z|>3.5: obs={obs['n_z_gt3.5']}, null mean={perm['n_z_gt3.5'].mean():.1f}, "
                 f"p={res['p_values']['n_z_gt3.5']:.4g}")
    lines.append(f"Counts |z|>4: obs={obs['n_z_gt4']}, null mean={perm['n_z_gt4'].mean():.1f}, "
                 f"p={res['p_values']['n_z_gt4']:.4g}")
    lines.append("")
    lines.append(f"D_neg = mean(NN)-mean(PN): obs={obs['D_neg']:.3f}, "
                 f"null mean={perm['D_neg'].mean():.3f}, p={res['p_values']['D_neg']:.4g}")
    with open(os.path.join(OUT, "cycle02_robustness_v1.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
