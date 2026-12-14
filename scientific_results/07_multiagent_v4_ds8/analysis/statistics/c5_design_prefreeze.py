"""C5 PRE-FREEZE design inspection (V4 DS8, D17, cycle 5). NO label x TCR statistic is computed here.

Allowed content (coordinator brief): label counts per age stratum (positivity), metadata-only balance (age, sex,
study-group mix as DISPLAY, HLA carriage counts), and LABEL-FREE TCR diagnostics (bin-specific burdens and their
correlations with each other and with label-free repertoire covariates), plus a synthetic timing benchmark.
Labels are only cross-tabulated against metadata (age, sex, HLA, study group), never against TCR-derived quantities.
"""
import csv
import json
import os
import resource
import sys
import time

import numpy as np

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE = os.path.join(WORK, "c3r_cache")
sys.path.insert(0, WORK)
import c1x_common as cc  # noqa: E402

LOG = open(os.path.join(WORK, "c5_design_prefreeze.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    meta = list(csv.DictReader(fh))
N = len(meta)
y = np.array([m["label_positive"] == "True" for m in meta]).astype(int)
age = np.array([float(m["age"]) for m in meta])
sex = np.array([m["sex"] for m in meta])
grp = np.array([m["study_group_description"] for m in meta])  # DISPLAY ONLY
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
hla = [{L: cc.parse_hla(m[L]) for L in LOCI} for m in meta]
dq8 = [cc.carriage(h["DQB1"], lambda a: a == 302) for h in hla]
dq602 = [cc.carriage(h["DQB1"], lambda a: a == 602) for h in hla]
out = {}

p("== age distribution by label (design information) ==")
p("age min/max", age.min(), age.max(), "T1D min/max", age[y == 1].min(), age[y == 1].max())
edges = np.arange(0, 82, 2)
h1, _ = np.histogram(age[y == 1], edges)
h0, _ = np.histogram(age[y == 0], edges)
rows = []
for k in range(len(edges) - 1):
    if h1[k] + h0[k] > 0:
        gk = grp[(age >= edges[k]) & (age < edges[k + 1])]
        rows.append(dict(lo=int(edges[k]), hi=int(edges[k + 1]), T1D=int(h1[k]), NEG=int(h0[k]),
                         CTRL=int((gk == "CTRL").sum()), FDR=int((gk == "FDR").sum()), SDR=int((gk == "SDR").sum())))
        p(f"[{edges[k]:2d},{edges[k+1]:2d}) T1D {h1[k]:3d} NEG {h0[k]:3d}  (display: CTRL {rows[-1]['CTRL']}, "
          f"FDR {rows[-1]['FDR']}, SDR {rows[-1]['SDR']})")
out["age_hist_2y"] = rows

# candidate stratifications (fixed boundaries; evaluated on label counts and within-stratum age balance only)
cands = {
    "A_2y_to30_then": [0, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 35, 40, 50, 81],
    "B_1y_6to20_2y_to30": [0, 6] + list(range(7, 21)) + [22, 24, 26, 28, 30, 35, 40, 50, 81],
    "C_3y": [0, 5, 8, 11, 14, 17, 20, 23, 26, 30, 35, 40, 50, 81],
}
out["candidates"] = {}
for nm, e in cands.items():
    e = np.array(e, float)
    s = np.digitize(age, e[1:-1])
    info = []
    tot_inf = dict(T1D=0, NEG=0)
    wdiff = []
    for k in range(len(e) - 1):
        m = s == k
        n1, n0 = int((y[m] == 1).sum()), int((y[m] == 0).sum())
        d = float(age[m & (y == 1)].mean() - age[m & (y == 0)].mean()) if n1 and n0 else float("nan")
        info.append(dict(lo=float(e[k]), hi=float(e[k + 1]), T1D=n1, NEG=n0, age_diff_T1D_minus_NEG=d))
        if n1 >= 5 and n0 >= 5:
            tot_inf["T1D"] += n1
            tot_inf["NEG"] += n0
            # CMH-type weight n1 n0 / N
            wdiff.append((n1 * n0 / (n1 + n0), d))
    wd = np.array(wdiff)
    pooled = float((wd[:, 0] * wd[:, 1]).sum() / wd[:, 0].sum())
    out["candidates"][nm] = dict(strata=info, informative_ge5each=tot_inf, pooled_within_age_diff=pooled)
    p(f"\n-- candidate {nm}: strata with >=5 of each label: T1D {tot_inf['T1D']}, NEG {tot_inf['NEG']}; "
      f"CMH-weighted within-stratum age diff (T1D-NEG) {pooled:+.3f} y")
    for r in info:
        p(f"   [{r['lo']:4.0f},{r['hi']:4.0f}) T1D {r['T1D']:3d} NEG {r['NEG']:3d} age diff {r['age_diff_T1D_minus_NEG']:+.2f}")

p("\n== sex by label (metadata) ==")
for lab in (1, 0):
    m = y == lab
    p(f"label {lab}: F {int((sex[m]=='F').sum())} M {int((sex[m]=='M').sum())} missing {int((sex[m]=='').sum())}")

p("\n== DQ8 (DQB1*03:02) and DQB1*06:02 carriage by label and broad age (metadata) ==")
for nmh, st in (("DQ8", dq8), ("DQB1_0602", dq602)):
    st = np.array([np.nan if v is None else float(v) for v in st])
    for lab in (1, 0):
        for lo, hi in ((0, 12), (12, 18), (18, 30), (30, 81)):
            m = (y == lab) & (age >= lo) & (age < hi)
            p(f"{nmh} label {lab} age [{lo},{hi}): n {int(m.sum())}, determinable {int((~np.isnan(st[m])).sum())}, "
              f"carriers {int(np.nansum(st[m]))}")
    out[nmh + "_counts"] = dict(det_T1D=int((~np.isnan(st[y == 1])).sum()), car_T1D=int(np.nansum(st[y == 1])),
                                det_NEG=int((~np.isnan(st[y == 0])).sum()), car_NEG=int(np.nansum(st[y == 0])))
    p(nmh, out[nmh + "_counts"])

p("\n== LABEL-FREE TCR diagnostics ==")
fam = np.load(os.path.join(CACHE, "c3r_fam_full.npz"))
occ = fam["occ"].astype(np.int64)
conv = fam["conv"]
idx = fam["idx"]
st = np.zeros(len(occ) + 1, np.int64)
np.cumsum(occ, out=st[1:])
BINS = [10, 20, 50, 100, 300, 899]
fbin = np.digitize(occ, BINS[1:-1])
seg_bin = np.repeat(np.where(conv, fbin, -1), occ)
Bk = np.zeros((5, N))
for k in range(5):
    Bk[k] = np.bincount(idx[seg_bin == k].astype(np.int64), minlength=N)
Btot = Bk.sum(0)
bref = np.load(os.path.join(CACHE, "c3r_burden_conv.npy"))
p("FAM_CONV burden reproduces c3r_burden_conv.npy:", bool(np.allclose(Btot, bref)))
rep = np.load(os.path.join(CACHE, "c3r_rep_full.npz"))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
col = lambda k: np.array([float(s[k]) for s in summ])  # noqa: E731
lf = dict(logB_tot=np.log(Btot), **{f"logB_bin{k}": np.log(Bk[k]) for k in range(5)},
          log10_nrare=np.log10(rep["n_rare"].astype(float)), frac_tpl_eq1=col("frac_templates_eq1"),
          log10_max_tpl=np.log10(col("max_templates")), age=age)
ks = list(lf)
Cm = np.corrcoef(np.vstack([lf[k] for k in ks]))
p("label-free Pearson correlation matrix:")
p("            " + " ".join(f"{k[:10]:>10s}" for k in ks))
for a, k in enumerate(ks):
    p(f"{k[:11]:>11s} " + " ".join(f"{Cm[a, b]:10.3f}" for b in range(len(ks))))
out["labelfree_corr"] = dict(names=ks, C=Cm.tolist())
# label-free: residual SD of log bin burdens after regressing on logB_tot (do bins carry extra repertoire structure?)
for k in range(5):
    X = np.column_stack([np.ones(N), lf["logB_tot"]])
    b = np.linalg.lstsq(X, lf[f"logB_bin{k}"], rcond=None)[0]
    r = lf[f"logB_bin{k}"] - X @ b
    p(f"bin{k}: sd log B_bin {lf[f'logB_bin{k}'].std():.4f}; residual sd after log B_tot {r.std():.4f}; "
      f"slope {b[1]:.3f}")
np.save(os.path.join(WORK, "c5_cache_binburden.npy"), Bk)

p("\n== synthetic timing benchmark (no labels): one chunk 20,000 families x 908 @ R(908 x 3200) ==")
rng = np.random.default_rng(1)
R = rng.standard_normal((N, 3200)).astype(np.float32)
f0, f1 = 0, 20000
for rep_ in range(2):
    t = time.perf_counter()
    Xd = np.zeros((f1 - f0, N), np.float32)
    Xd[np.repeat(np.arange(f1 - f0), occ[f0:f1]), idx[st[f0]:st[f1]].astype(np.int64)] = 1.0
    P = Xd @ R
    tt = time.perf_counter() - t
    p(f"chunk matmul {tt:.2f}s (P {P.shape}); projected for {int(conv.sum()):,} FAM_CONV families: "
      f"{tt * conv.sum() / 20000 / 60:.1f} min (matmul only)")
    f0, f1 = 500000, 520000
p(f"peak RSS {rss():.0f} MB; elapsed {time.perf_counter() - T0:.1f}s")
with open(os.path.join(WORK, "c5_design_prefreeze.json"), "w") as fh:
    json.dump(out, fh, indent=1)
p("DONE")
