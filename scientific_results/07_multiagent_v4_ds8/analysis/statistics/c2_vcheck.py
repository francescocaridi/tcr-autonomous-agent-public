"""C2 POSTHOC descriptive check (V4 DS8, D4): V-call dispersion and putative-batch membership of candidate
carriers vs incidence-matched background. Output: results/statistics/c2_vcheck.json"""
import csv
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, "/workspace/work/statistics")
import numpy as np
from scipy import stats

from c2_common import CACHE, RES, basic, load_meta

meta, summ = load_meta()
y, grp, age, n_rows = basic(meta, summ)
batch = np.array([float(s["frac_nonproductive_like"]) > 0.01 for s in summ])
cz = np.load(os.path.join(CACHE, "c2_candidates.npz"))
rows = defaultdict(list)
with open(os.path.join(CACHE, "c2_retrieved_rows.tsv"), newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        rows[int(r["col"])].append((int(r["row"]), r["v_call"]))


def fam(v):
    return v.split("-")[0].split("/")[0]


def col_stats(c):
    rr = rows[int(c)]
    vc = Counter(v for _, v in rr)
    fc = Counter(fam(v) for _, v in rr)
    reps = np.array([r for r, _ in rr])
    return dict(inc=len(rr), v_major_frac=vc.most_common(1)[0][1] / len(rr),
                vfam_major_frac=fc.most_common(1)[0][1] / len(rr), n_v_per_occ=len(vc) / len(rr),
                frac_batch=float(batch[reps].mean()), frac_T1D=float(y[reps].mean()))


out = {}
S = {k: [col_stats(c) for c in cz[k]] for k in ("A_up", "BG_up", "A_dn", "BG_dn")}
for a, b in (("A_up", "BG_up"), ("A_dn", "BG_dn")):
    d = {}
    for key in ("v_major_frac", "vfam_major_frac", "n_v_per_occ", "frac_batch"):
        x = np.array([s[key] for s in S[a]])
        z = np.array([s[key] for s in S[b]])
        d[key] = dict(mean_cand=float(x.mean()), mean_bg=float(z.mean()), MWU_p=float(stats.mannwhitneyu(x, z).pvalue))
    out[f"{a}_vs_{b}"] = d
# T1D-exclusive A_up candidates: batch fraction among carriers vs T1D baseline
excl = [s for s in S["A_up"] if s["frac_T1D"] == 1.0]
out["A_up_T1D_exclusive"] = dict(n=len(excl), mean_frac_batch_carriers=float(np.mean([s["frac_batch"] for s in excl])) if excl else None,
                                 T1D_baseline_frac_batch=float(batch[y].mean()),
                                 mean_v_major_frac=float(np.mean([s["v_major_frac"] for s in excl])) if excl else None)
print(json.dumps(out, indent=1))
with open(os.path.join(RES, "c2_vcheck.json"), "w") as fh:
    json.dump(out, fh, indent=1)
