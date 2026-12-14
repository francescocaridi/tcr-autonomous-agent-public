#!/usr/bin/env python3
"""
Experiment 0.2C - Cycle 2 preparatory QC (v1).
Label-independent k-mer prevalence and count summaries, used only to choose
a pre-registered recurrent-k-mer filter. No labels are read or used here.
"""
import os
import numpy as np
import pandas as pd

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {c: i for i, c in enumerate(AA)}
LUT = np.full(256, 255, dtype=np.uint8)
for c, i in AA_IDX.items():
    LUT[ord(c)] = i

DATA_DIR = "/workspace/data/experiment_0_2_input"
meta = pd.read_csv(os.path.join(DATA_DIR, "metadata.csv.gz"))
n = len(meta)

k3 = np.zeros((n, 20**3), dtype=np.int32)
k4 = np.zeros((n, 20**4), dtype=np.int32)
tot3 = np.zeros(n, dtype=np.int64)
tot4 = np.zeros(n, dtype=np.int64)

for i, row in meta.iterrows():
    df = pd.read_csv(os.path.join(DATA_DIR, row["filename"]), sep="\t",
                     dtype={"junction_aa": str})
    seqs = df["junction_aa"].tolist()
    joined = "\x00".join(seqs)
    arr = np.frombuffer(joined.encode("ascii", errors="replace"), dtype=np.uint8)
    codes = LUT[arr].astype(np.int64)
    a = codes[:-1]
    b = codes[1:]
    ok2 = (a < 20) & (b < 20)
    # triples
    a3 = codes[:-2]; b3 = codes[1:-1]; c3 = codes[2:]
    ok3 = (a3 < 20) & (b3 < 20) & (c3 < 20)
    code3 = (a3[ok3] * 400 + b3[ok3] * 20 + c3[ok3])
    k3[i] = np.bincount(code3, minlength=20**3)
    tot3[i] = ok3.sum()
    # quadruples
    a4 = codes[:-3]; b4 = codes[1:-2]; c4 = codes[2:-1]; d4 = codes[3:]
    ok4 = (a4 < 20) & (b4 < 20) & (c4 < 20) & (d4 < 20)
    code4 = (a4[ok4] * 8000 + b4[ok4] * 400 + c4[ok4] * 20 + d4[ok4])
    k4[i] = np.bincount(code4, minlength=20**4)
    tot4[i] = ok4.sum()
    if (i + 1) % 25 == 0:
        print(f"processed {i+1}/{n}")

np.savez_compressed("/workspace/work/experiment_0_2c/cycle02_kmer_counts.npz",
                    k3=k3, k4=k4, tot3=tot3, tot4=tot4)

for name, K, tot in [("3mer", k3, tot3), ("4mer", k4, tot4)]:
    present = (K > 0).sum(0)
    prev = present / n
    total = K.sum(0)
    print(f"\n{name}: possible={K.shape[1]}, observed={int((present>0).sum())}")
    print("prevalence quantiles (observed):",
          np.quantile(prev[present > 0], [0, .25, .5, .75, .9, .95, 1]))
    print("total-count quantiles (observed):",
          np.quantile(total[present > 0], [0, .25, .5, .75, .9, .95, 1]))
    for thr in [0.02, 0.05, 0.10, 0.20, 0.50, 0.90]:
        m = (prev >= thr) & (total >= 100)
        print(f"  prevalence>={thr:.2f} & total>=100: {int(m.sum())} k-mers")
