"""C3r label-free diagnostic D1 (frozen plan section 3) + label-free H2 descriptives. NO LABELS READ.
Reads metadata age only (covariate), c1_repertoire_summary size fields, c3r caches."""
import csv
import json
import os

import numpy as np

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE = os.path.join(WORK, "c3r_cache")
with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    meta = [dict(repertoire_id=m["repertoire_id"], age=float(m["age"])) for m in csv.DictReader(fh)]
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
assert [m["repertoire_id"] for m in meta] == [s["repertoire_id"] for s in summ]
fam = np.load(os.path.join(CACHE, "c3r_fam_full.npz"))
rep = np.load(os.path.join(CACHE, "c3r_rep_full.npz"))
assert list(rep["rep_ids"]) == [m["repertoire_id"] for m in meta]
N = len(meta)
age = np.array([m["age"] for m in meta])
logT = np.log10([float(s["total_templates"]) for s in summ])
logn = np.log10([float(s["n_rows"]) for s in summ])
lognr = np.log10(rep["n_rare"].astype(float))


def rcs(x, knots):
    k = len(knots)
    t = knots
    out = [x]
    sc = (t[-1] - t[0]) ** 2
    for j in range(k - 2):
        out.append((np.clip(x - t[j], 0, None) ** 3 - np.clip(x - t[k - 2], 0, None) ** 3 * (t[k - 1] - t[j])
                    / (t[k - 1] - t[k - 2]) + np.clip(x - t[k - 1], 0, None) ** 3 * (t[k - 2] - t[j])
                    / (t[k - 1] - t[k - 2])) / sc)
    return np.column_stack(out)


A = rcs(age, np.percentile(age, [5, 27.5, 50, 72.5, 95]))


def ols(yv, x, extra=A):
    X = np.column_stack([np.ones(N), x, extra])
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ X.T @ yv
    e = yv - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    V = XtXi @ (X.T * (e ** 2 / (1 - h) ** 2)) @ X @ XtXi
    return float(b[1]), float(np.sqrt(V[1, 1]))


occ = fam["occ"]
conv = fam["conv"]
starts = np.zeros(len(occ) + 1, np.int64)
np.cumsum(occ, out=starts[1:])
idx = fam["idx"].astype(np.int64)
famid = np.repeat(np.arange(len(occ)), occ)
out = dict()
bins = [(10, 20), (20, 50), (50, 100), (100, 300), (300, 899)]
for setname, msk in [("conv", conv), ("loose", fam["loose"])]:
    ent = msk[famid]
    B = np.bincount(idx[ent], minlength=N).astype(float)
    b, se = ols(np.log(B), logT)
    b2, se2 = ols(np.log(B), lognr)
    b3, se3 = ols(np.log(B), logn)
    d = dict(n_families=int(msk.sum()), burden_min_med_max=[float(B.min()), float(np.median(B)), float(B.max())],
             slope_logB_on_log10T=[b, b - 1.96 * se, b + 1.96 * se],
             implied_label_shift=b * 0.045, D1_pass=bool(abs(b * 0.045) < 0.01),
             slope_logB_on_log10_nrare=[b2, b2 - 1.96 * se2, b2 + 1.96 * se2],
             slope_logB_on_log10_nrows=[b3, b3 - 1.96 * se3, b3 + 1.96 * se3], bins={})
    for lo, hi in bins:
        mb = msk & (occ >= lo) & (occ < hi)
        Bb = np.bincount(idx[mb[famid]], minlength=N).astype(float) + 0.5
        bb, sb = ols(np.log(Bb), logT)
        d["bins"][f"{lo}-{hi-1}"] = dict(n=int(mb.sum()), slope=[bb, bb - 1.96 * sb, bb + 1.96 * sb],
                                         implied=bb * 0.045, median_burden=float(np.median(Bb - 0.5)))
    out[setname] = d
    np.save(os.path.join(CACHE, f"c3r_burden_{setname}.npy"), B)
# H2 label-free descriptives
Ntot = float(rep["n_rare"].sum())
nr = rep["n_rare"].astype(float)
CI = np.log(rep["O"] / (rep["E_raw"] * nr / (Ntot - nr)))
CIne = np.log(rep["O_ne"] / (rep["E_ne"] * nr / (Ntot - nr)))
out["H2_labelfree"] = dict(
    CI_min_med_max=[float(CI.min()), float(np.median(CI)), float(CI.max())],
    CIne_min_med_max=[float(CIne.min()), float(np.median(CIne)), float(CIne.max())],
    nbfrac_min_med_max=[float(rep["nb_frac"].min()), float(np.median(rep["nb_frac"])), float(rep["nb_frac"].max())],
    corr_CI_CIne=float(np.corrcoef(CI, CIne)[0, 1]),
    slope_CI_on_log10T=ols(CI, logT), slope_CI_on_log10_nrare=ols(CI, lognr),
    slope_CI_on_frac_tpl_eq1=ols(CI, np.array([float(s["frac_templates_eq1"]) for s in summ])),
    spearman_CI_age=float(np.corrcoef(np.argsort(np.argsort(CI)), np.argsort(np.argsort(age)))[0, 1]))
np.save(os.path.join(CACHE, "c3r_H2_CI.npy"), np.column_stack([CI, CIne, rep["nb_frac"]]))
with open(os.path.join(RES, "c3_diag_labelfree.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
