#!/usr/bin/env python
"""D02: possible technical-batch proxy -- repertoires with elevated non-F/W junction endings.
Label-free definition (threshold chosen from the label-free bimodal distribution: 0.5%), then a descriptive
cross-tab by study group, and inspection of example non-F/W junctions in the most affected file."""
import os, csv, json
from collections import Counter
import numpy as np

REPR = "/workspace/work/statistics/d02_repr"
DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
with open(os.path.join(REPR, "qc_per_repertoire.tsv")) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    rows = [l.rstrip("\n").split("\t") for l in fh]
c = {h: [r[i] for r in rows] for i, h in enumerate(hdr)}
f = np.array(c["frac_not_end_F_or_W"], dtype=float)
fc = np.array(c["frac_not_start_C"], dtype=float)
nrows = np.array(c["n_rows"], dtype=float)
out = {}
edges = [0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.06]
out["labelfree_hist_frac_not_end_FW"] = {f"{edges[i]}-{edges[i+1]}": int(((f >= edges[i]) & (f < edges[i + 1])).sum()) for i in range(len(edges) - 1)}
hi = f > 0.005
out["n_elevated_gt_0.5pct"] = int(hi.sum())
out["median_frac_not_start_C_elevated_vs_not"] = [float(np.median(fc[hi])), float(np.median(fc[~hi]))]
out["median_nrows_elevated_vs_not"] = [float(np.median(nrows[hi])), float(np.median(nrows[~hi]))]
with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    M = list(csv.DictReader(fh))
assert [m["repertoire_id"] for m in M] == c["repertoire_id"]
grp = np.array([m["study_group_description"] for m in M])
out["elevated_by_group_(n_elevated/n_group)"] = {g: f"{int((hi & (grp == g)).sum())}/{int((grp == g).sum())}" for g in ["T1D", "CTRL", "FDR", "SDR"]}
# inspect most affected file: last residues of non-F/W junctions
i = int(np.argmax(f))
fn = c["filename"][i]
ends = Counter(); ex = []; vj = Counter()
with open(os.path.join(DATA, fn)) as fh:
    next(fh)
    for line in fh:
        j, v, jj, d, t = line.rstrip("\n").split("\t")
        if j and j[-1] not in "FW":
            ends[j[-2:]] += 1; vj[jj] += 1
            if len(ex) < 12:
                ex.append(f"{j} {v} {jj} {t}")
out["most_affected_file_row"] = i
out["most_affected_last2_residues_top"] = dict(ends.most_common(10))
out["most_affected_jcall_top"] = dict(vj.most_common(8))
out["most_affected_examples"] = ex
with open(os.path.join(RES, "D02_batch_proxy_nonFW_endings.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
