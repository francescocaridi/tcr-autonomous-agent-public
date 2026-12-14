#!/usr/bin/env python
"""D28 label-free diagnostic: which (V, length-bin) strata are empty (no canonical junction of that V in L 13-14 / 15-16 / >=17)."""
import json
import numpy as np
z = np.load("/workspace/work/statistics/d28_withinV_arrays.npz")
NL = z["NLEN"][:, :-1, :].astype(np.int64); genes = list(z["genes"])
B = np.stack([NL[:, :, 13:15].sum(2), NL[:, :, 15:17].sum(2), NL[:, :, 17:].sum(2)], 2)
Nv = z["C"].astype(np.int64).sum(2)
emp = (B == 0) & (Nv > 0)[:, :, None]
out = {}
for v, g in enumerate(genes):
    c = emp[:, v, :].sum(0)
    if c.sum():
        out[g] = {"reps_empty_bin_13-14": int(c[0]), "15-16": int(c[1]), ">=17": int(c[2]),
                  "median_canonical_rows": float(np.median(NL[:, v, :].sum(1)))}
print(json.dumps({"total_empty_strata": int(emp.sum()), "by_gene": out,
                  "empty_V_cells_by_gene": {g: int((Nv[:, v] == 0).sum()) for v, g in enumerate(genes) if (Nv[:, v] == 0).any()}}, indent=1))
