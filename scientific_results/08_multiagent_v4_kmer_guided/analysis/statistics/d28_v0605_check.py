#!/usr/bin/env python
"""D28 label-free verification of a merged-array observation: per-V canonical junction length range for 3 V genes,
computed independently from the raw TSVs (plain Python parsing) for the first 3 files, and compared with the merged NLEN arrays."""
import os, json
import numpy as np
DATA = "/workspace/data/ds8"
AA = set("ACDEFGHIKLMNPQRSTVWY")
z = np.load("/workspace/work/statistics/d28_withinV_arrays.npz")
genes = list(z["genes"]); NL = z["NLEN"].astype(np.int64)
with open("/workspace/work/statistics/d02_repr/index_repertoires.tsv") as fh:
    fh.readline()
    idx = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
targets = ["TCRBV06-05", "TCRBV07-03", "TCRBV05-01"]
out = {}
for i in range(3):
    fn = idx[i][2]
    per = {g: [] for g in targets}
    with open(os.path.join(DATA, fn)) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[1] in per:
                j = p[0]
                if j and set(j) <= AA and j[0] == "C" and j[-1] in "FW":
                    per[p[1]].append(len(j))
    rec = {}
    for g in targets:
        L = np.array(per[g], dtype=np.int64); v = genes.index(g)
        hist = np.bincount(np.minimum(L, 60), minlength=61)
        rec[g] = {"n_canonical_raw": int(len(L)), "min_len": int(L.min()) if len(L) else None, "max_len": int(L.max()) if len(L) else None,
                  "n_len_ge17_raw": int((L >= 17).sum()), "n_len_ge17_merged": int(NL[i, v, 17:].sum()),
                  "hist_matches_merged_exactly": bool(np.array_equal(hist, NL[i, v]))}
    out[fn] = rec
print(json.dumps(out, indent=1))
