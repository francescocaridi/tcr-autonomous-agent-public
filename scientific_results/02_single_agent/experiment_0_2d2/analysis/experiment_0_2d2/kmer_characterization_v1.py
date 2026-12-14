#!/usr/bin/env python3
"""Experiment 0.2D2 — label-independent k-mer characterization.

Purpose: describe the prevalence and saturation of short CDR3 k-mers across
the 100 repertoires, to choose a defensible representation for a later
motif-level scientific cycle. No labels are used or inspected here.
"""
from __future__ import annotations

import json
import os
from collections import Counter

import numpy as np
import pandas as pd

INPUT = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2d2"


def main():
    meta = pd.read_csv(os.path.join(INPUT, "metadata.csv.gz"))
    all_results = {}
    for k in [3, 4, 5]:
        global_prev = Counter()
        n_distinct_per_rep = []
        n_occ_per_rep = []
        for i, row in meta.iterrows():
            df = pd.read_csv(os.path.join(INPUT, row["filename"]), sep="\t",
                             compression="gzip", dtype=str)
            seqs = set(df["junction_aa"].dropna().astype(str))
            kmers = set()
            n_occ = 0
            for s in seqs:
                L = len(s)
                if L < k:
                    continue
                n_occ += L - k + 1
                for j in range(L - k + 1):
                    kmers.add(s[j:j + k])
            n_distinct_per_rep.append(len(kmers))
            n_occ_per_rep.append(n_occ)
            for km in kmers:
                global_prev[km] += 1
            if (i + 1) % 25 == 0:
                print(f"  k={k}: processed {i + 1}/100 repertoires")
        prev = np.array(list(global_prev.values()), dtype=int)
        q = {str(p): float(np.percentile(prev, p)) for p in [0, 1, 5, 25, 50, 75, 95, 99, 100]}
        res = {
            "k": k,
            "possible_kmer_space": 20 ** k,
            "distinct_kmers_observed": int(len(prev)),
            "fraction_of_possible_observed": float(len(prev) / (20 ** k)),
            "prevalence_quantiles": q,
            "fraction_ubiquitous_100": float(np.mean(prev == 100)),
            "fraction_present_ge2": float(np.mean(prev >= 2)),
            "fraction_present_in_1": float(np.mean(prev == 1)),
            "mean_distinct_kmers_per_repertoire": float(np.mean(n_distinct_per_rep)),
            "mean_kmer_occurrences_per_repertoire": float(np.mean(n_occ_per_rep)),
            "n_prevalence_1": int(np.sum(prev == 1)),
            "n_prevalence_2_5": int(np.sum((prev >= 2) & (prev <= 5))),
            "n_prevalence_6_20": int(np.sum((prev >= 6) & (prev <= 20))),
            "n_prevalence_21_60": int(np.sum((prev >= 21) & (prev <= 60))),
            "n_prevalence_61_99": int(np.sum((prev >= 61) & (prev <= 99))),
        }
        all_results[f"k{k}"] = res
        print(json.dumps(res, indent=2))

    with open(os.path.join(OUT, "kmer_characterization_v1.json"), "w") as fh:
        json.dump(all_results, fh, indent=2)

    lines = ["Label-independent k-mer characterization", "=" * 50]
    for k, r in all_results.items():
        lines.append(f"\n{k}: observed {r['distinct_kmers_observed']} distinct "
                     f"({100*r['fraction_of_possible_observed']:.2f}% of {r['possible_kmer_space']})")
        lines.append(f"  prevalence quantiles: {r['prevalence_quantiles']}")
        lines.append(f"  fraction ubiquitous (100/100): {r['fraction_ubiquitous_100']:.4f}")
        lines.append(f"  fraction present in >=2: {r['fraction_present_ge2']:.4f}")
        lines.append(f"  prevalence bins: 1={r['n_prevalence_1']}, 2-5={r['n_prevalence_2_5']}, "
                     f"6-20={r['n_prevalence_6_20']}, 21-60={r['n_prevalence_21_60']}, "
                     f"61-99={r['n_prevalence_61_99']}")
    with open(os.path.join(OUT, "kmer_characterization_v1.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
