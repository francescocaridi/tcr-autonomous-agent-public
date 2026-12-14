#!/usr/bin/env python
"""D02 verification: compare vectorized k-mer / positional-class counts against a naive
pure-Python implementation on the first few files (label-free)."""
import os, sys, csv
from collections import Counter
import numpy as np

DATA = "/workspace/data/ds8"
OD = sys.argv[1] if len(sys.argv) > 1 else "/workspace/work/statistics/d02_repr_timingtest"
NFILES = int(sys.argv[2]) if len(sys.argv) > 2 else 3
AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i for i, a in enumerate(AA)}
STD = set(AA)


def cls11(p, q):
    m = min(p, q)
    if m >= 5:
        return 10
    return (5 if p > q else 0) + m


idx_rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(OD, "index_repertoires.tsv"))][1:]
k3u = np.load(os.path.join(OD, "k3_pos11_unique.npy"), mmap_mode="r")
k3t = np.load(os.path.join(OD, "k3_pos11_templates.npy"), mmap_mode="r")
k4u = np.load(os.path.join(OD, "k4_pos2_unique.npy"), mmap_mode="r")
k3all = np.load(os.path.join(OD, "k3_alljunctions_unique.npy"))
k1u = np.load(os.path.join(OD, "k1_pos11_unique.npy"))
vu = np.load(os.path.join(OD, "v_usage.npz"))
allok = True
sel_rows = idx_rows[:NFILES]
if len(sys.argv) > 3:
    sel_rows = [idx_rows[int(x)] for x in sys.argv[3].split(",")]
for r in sel_rows:
    i = int(r[0]); fn = r[2]
    c3 = Counter(); t3 = Counter(); c4 = Counter(); call = Counter(); c1 = Counter(); vc = Counter()
    with open(os.path.join(DATA, fn)) as fh:
        next(fh)
        for line in fh:
            j, v, jj, d, t = line.rstrip("\n").split("\t")
            t = int(t)
            vc[v] += 1
            L = len(j)
            for p in range(L - 2):
                s = j[p:p + 3]
                if set(s) <= STD:
                    call[IDX[s[0]] * 400 + IDX[s[1]] * 20 + IDX[s[2]]] += 1
            canon = L > 0 and set(j) <= STD and j[0] == "C" and j[-1] in "FW"
            if not canon:
                continue
            for p in range(L - 2):
                s = j[p:p + 3]
                code = IDX[s[0]] * 400 + IDX[s[1]] * 20 + IDX[s[2]]
                c = cls11(p, L - p - 3)
                c3[(c, code)] += 1
                t3[(c, code)] += t
            for p in range(L - 3):
                s = j[p:p + 4]
                code = IDX[s[0]] * 8000 + IDX[s[1]] * 400 + IDX[s[2]] * 20 + IDX[s[3]]
                c4[(1 if min(p, L - p - 4) >= 4 else 0, code)] += 1
            for p in range(L):
                c1[(cls11(p, L - p - 1), IDX[j[p]])] += 1
    A = np.zeros((11, 8000), dtype=np.int64); B = np.zeros((11, 8000), dtype=np.int64)
    for (c, code), x in c3.items():
        A[c, code] = x
    for (c, code), x in t3.items():
        B[c, code] = x
    C4 = np.zeros((2, 160000), dtype=np.int64)
    for (c, code), x in c4.items():
        C4[c, code] = x
    CA = np.zeros(8000, dtype=np.int64)
    for code, x in call.items():
        CA[code] = x
    C1 = np.zeros((11, 20), dtype=np.int64)
    for (c, code), x in c1.items():
        C1[c, code] = x
    vocab = list(vu["vocab"])
    vrow = {vocab[x]: int(vu["unique"][i, x]) for x in range(len(vocab)) if vu["unique"][i, x] > 0}
    checks = {
        "k3_unique": np.array_equal(A, k3u[i]), "k3_templates": np.array_equal(B, k3t[i]),
        "k4_unique": np.array_equal(C4, k4u[i]), "k3_alljunctions": np.array_equal(CA, k3all[i]),
        "k1_unique": np.array_equal(C1, k1u[i]), "v_usage": vrow == dict(vc),
    }
    print(fn, checks, "k3 total", A.sum())
    allok &= all(checks.values())
# spot-check an explicit example: CASSLGQGNTEAFF (L=14)
j = "CASSLGQGNTEAFF"
print("example", j, [(j[p:p + 3], ["N0", "N1", "N2", "N3", "N4", "C0", "C1", "C2", "C3", "C4", "CENT"][cls11(p, len(j) - p - 3)]) for p in range(len(j) - 2)])
print("ALL CHECKS PASSED" if allok else "SOME CHECK FAILED")
