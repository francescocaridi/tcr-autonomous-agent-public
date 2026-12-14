"""C1x POST HOC part 2 - verification checks of c1x_posthoc2_aromatic.py outputs (D5; exploratory, post hoc).

Written after inspecting c1x_posthoc2_aromatic.log, to verify two suspicious/fragile outputs and to decompose the
key attenuation:
C1 HLA -> aromatic within label: the HC3 joint Wald (NEG W=124.9, df=10) is implausibly large relative to the
   individual t statistics; re-test with (a) classical nested F-test, (b) HC3 Wald excluding the two composite AND
   markers (DQ2.5_DQ8, DR3_DR4), (c) eigen-condition of the HC3 sub-covariance, (d) carrier counts.
C2 Fragility of high-dimensional decomposition fits: max leverage, label SE under HC3 / HC0 / classical, and which
   coefficients had negative HC3 variance (RuntimeWarning in S1 M3+VgeneJLEN_rawfrac).
C3 Component decomposition of the V-gene/J/length attenuation (M3 + each raw-fraction block alone and in pairs),
   plus R^2 of aromatic on the usage blocks within NEG only (descriptive, label-free within a label stratum).
No input data are re-read; only the existing c1x cache. study_group_description is not used here.
"""
import json
import os
import sys
import time

import numpy as np
from scipy import stats

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

LOG = open(os.path.join(cm.WORK, "c1x_posthoc2_checks.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


D = cm.load_all()
N, y, age = D["N"], D["y"], D["age"]
yf = y.astype(float)
z = np.load(os.path.join(cm.CACHE, "c1x_features_full.npz"))
aa = list(z["aa"])
ix = {a: k for k, a in enumerate(aa)}
f = z["aa_cen_u"].astype(float)
f = f / f.sum(1, keepdims=True)
arom = f[:, ix["F"]] + f[:, ix["W"]] + f[:, ix["Y"]]
za = (arom - arom.mean()) / arom.std(ddof=1)
out = {"status": "post hoc verification checks (D5)"}


def ols_full(yv, X):
    keep = [0] + [k for k in range(1, X.shape[1]) if np.ptp(X[:, k]) > 0]
    X = X[:, keep]
    n = len(yv)
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ X.T @ yv
    e = yv - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    rank = np.linalg.matrix_rank(X)
    df = n - rank
    V3 = XtXi @ (X.T * (e ** 2 / np.clip(1 - h, 1e-8, None) ** 2)) @ X @ XtXi
    V0 = XtXi @ (X.T * e ** 2) @ X @ XtXi
    Vc = XtXi * (e @ e / df)
    return dict(b=b, e=e, h=h, df=df, rank=rank, keep=keep, V3=V3, V0=V0, Vc=Vc, rss=float(e @ e), X=X)


# ---------------- C1 HLA -> aromatic within label ----------------
names = D["HLA_names"]
car_idx = [k for k, nm in enumerate(names) if nm.startswith("HLA_") and nm != "HLA_all_empty"]
noncomp = [k for k in car_idx if names[k] not in ("HLA_DQ2.5_DQ8", "HLA_DR3_DR4")]
other_idx = [k for k in range(len(names)) if k not in car_idx]
c1 = {}
for sub, sel in [("NEG", y == 0), ("T1D", y == 1)]:
    rows = np.flatnonzero(sel)
    Mc = np.column_stack([cm.rcs_basis(age[rows], cm.age_knots(age[rows])), D["sexF"][rows], D["sexNA"][rows],
                          D["log_nrows"][rows], D["log_templates"][rows], D["batch"][rows]])
    H = D["HLA"][rows]
    full = ols_full(za[rows], np.column_stack([np.ones(len(rows)), Mc, H]))
    red = ols_full(za[rows], np.column_stack([np.ones(len(rows)), Mc, H[:, other_idx]]))
    q = full["rank"] - red["rank"]
    F = ((red["rss"] - full["rss"]) / q) / (full["rss"] / full["df"])
    pF = float(stats.f.sf(F, q, full["df"]))
    red8 = ols_full(za[rows], np.column_stack([np.ones(len(rows)), Mc, H[:, other_idx + [k for k in car_idx if k not in noncomp]]]))
    q8 = full["rank"] - red8["rank"]
    F8 = ((red8["rss"] - full["rss"]) / q8) / (full["rss"] / full["df"])
    off = 1 + Mc.shape[1]
    res = dict(n=int(len(rows)), classical_F_10carriers=dict(F=float(F), df1=int(q), df2=int(full["df"]), p=pF),
               classical_F_8noncomposite=dict(F=float(F8), df1=int(q8), df2=int(full["df"]),
                                              p=float(stats.f.sf(F8, q8, full["df"]))),
               carriers={names[k]: int(H[:, k].sum()) for k in car_idx},
               max_leverage=float(full["h"].max()), n_leverage_gt_0p9=int((full["h"] > 0.9).sum()))
    for tag, ids in [("10carriers", car_idx), ("8noncomposite", noncomp)]:
        idx = [full["keep"].index(off + k) for k in ids if (off + k) in full["keep"]]
        bb = full["b"][idx]
        for vn in ["V3", "V0", "Vc"]:
            Vs = full[vn][np.ix_(idx, idx)]
            ev = np.linalg.eigvalsh((Vs + Vs.T) / 2)
            W = float(bb @ np.linalg.pinv(Vs) @ bb)
            res[f"wald_{tag}_{vn}"] = dict(W=W, df=len(idx), p=float(stats.chi2.sf(W, len(idx))),
                                           eig_min=float(ev.min()), eig_max=float(ev.max()))
    c1[sub] = res
    p(f"C1 {sub} (n={len(rows)}): classical nested F (10 carrier cols) F={F:.2f} df=({q},{full['df']}) p={pF:.3g}; "
      f"F (8 non-composite) p={res['classical_F_8noncomposite']['p']:.3g}; max leverage {full['h'].max():.3f}")
    for tag in ["10carriers", "8noncomposite"]:
        p("     " + "; ".join(f"Wald {tag} {vn}: W={res[f'wald_{tag}_{vn}']['W']:.2f} p={res[f'wald_{tag}_{vn}']['p']:.3g} "
                             f"eig[min,max]=[{res[f'wald_{tag}_{vn}']['eig_min']:.2e},{res[f'wald_{tag}_{vn}']['eig_max']:.2e}]"
                             for vn in ["V3", "V0", "Vc"]))
    p("     carriers: " + ", ".join(f"{k[4:]}={v}" for k, v in res["carriers"].items()))
out["C1_hla_within_label"] = c1

# ---------------- C2 / C3 decomposition fragility and components ----------------
M1 = np.column_stack([cm.rcs_basis(age, cm.age_knots(age)), D["sexF"], D["sexNA"], D["log_nrows"],
                      D["log_templates"], D["batch"]])
M2 = np.column_stack([M1, D["HLA"]])
M3 = np.column_stack([M2, D["HLA_alleles"]] + [v for v in D["covx_extra_raw"].values()])
VGf, Jf, Lf = D["VG"]["frac"][:, :-1], D["J"]["frac"][:, :-1], D["LEN"]["frac"][:, :-1]
VFf = D["VF"]["frac"][:, :-1]
VJL = np.column_stack([D["VF"]["clr"][:, :-1], D["J"]["clr"][:, :-1], D["LEN"]["clr"][:, :-1]])
sets = {"M3": M3, "M3+Vgene_rawfrac": np.column_stack([M3, VGf]), "M3+Vfam_rawfrac": np.column_stack([M3, VFf]),
        "M3+J_rawfrac": np.column_stack([M3, Jf]), "M3+LEN_rawfrac": np.column_stack([M3, Lf]),
        "M3+Vgene+J_rawfrac": np.column_stack([M3, VGf, Jf]), "M3+J+LEN_rawfrac": np.column_stack([M3, Jf, Lf]),
        "M3+Vgene+LEN_rawfrac": np.column_stack([M3, VGf, Lf]),
        "M3+VgeneJLEN_rawfrac": np.column_stack([M3, VGf, Jf, Lf]), "M3+VJ+LEN(clr)": np.column_stack([M3, VJL]),
        "M2+VgeneJLEN_rawfrac": np.column_stack([M2, VGf, Jf, Lf])}
c23 = {}
p("\nC2/C3 pooled label effect on central aromatic (SD units) by adjustment; label SE under HC3/HC0/classical:")
for an, C in sets.items():
    r = ols_full(za, np.column_stack([np.ones(N), yf, C]))
    i = r["keep"].index(1)
    se3, se0, sec = [float(np.sqrt(r[v][i, i])) for v in ["V3", "V0", "Vc"]]
    negdiag = int((np.diag(r["V3"]) < 0).sum())
    tq = stats.t.ppf(0.975, r["df"])
    b = float(r["b"][i])
    c23[an] = dict(beta_sd=b, se_hc3=se3, se_hc0=se0, se_classical=sec, lo_hc3=b - tq * se3, hi_hc3=b + tq * se3,
                   p_hc3=float(2 * stats.t.sf(abs(b / se3), r["df"])), df=int(r["df"]), n_cols=int(C.shape[1]),
                   max_leverage=float(r["h"].max()), n_leverage_gt_0p9=int((r["h"] > 0.9).sum()),
                   n_negative_hc3_diag=negdiag)
    p(f"   {an:24s} beta {b:+.3f} [{b - tq*se3:+.3f}, {b + tq*se3:+.3f}] p={c23[an]['p_hc3']:.2g} SE hc3/hc0/cl "
      f"{se3:.3f}/{se0:.3f}/{sec:.3f} max h {r['h'].max():.3f} (h>0.9: {(r['h'] > 0.9).sum()}) negdiag {negdiag}")
out["C2_C3_pooled_components"] = c23

# S1 non-batch fit that raised the RuntimeWarning
rows = np.flatnonzero(D["batch"] == 0)
kn = cm.age_knots(age[rows])
m1s = np.column_stack([cm.rcs_basis(age[rows], kn), D["sexF"][rows], D["sexNA"][rows], D["log_nrows"][rows],
                       D["log_templates"][rows], D["batch"][rows]])
m3s = np.column_stack([m1s, D["HLA"][rows], D["HLA_alleles"][rows]] + [v[rows] for v in D["covx_extra_raw"].values()])
r = ols_full(za[rows], np.column_stack([np.ones(len(rows)), yf[rows], m3s, VGf[rows], Jf[rows], Lf[rows]]))
i = r["keep"].index(1)
d3 = np.diag(r["V3"])
out["C2_S1_rawfrac_fit"] = dict(label_var_hc3=float(d3[i]), n_negative_diag=int((d3 < 0).sum()),
                                min_negative_diag=float(d3.min()), max_leverage=float(r["h"].max()),
                                rank=int(r["rank"]), n_cols_kept=len(r["keep"]))
p(f"\nC2 S1 M3+VgeneJLEN_rawfrac: label HC3 var {d3[i]:.3e} (>0); negative diag entries {(d3 < 0).sum()} "
  f"(min {d3.min():.2e}); rank {r['rank']} of {len(r['keep'])} kept cols; max leverage {r['h'].max():.3f}")

# descriptive: how much aromatic variance do usage blocks explain within NEG
neg = np.flatnonzero(y == 0)
r2 = {}
for an, C in [("Vgene", VGf), ("J", Jf), ("LEN", Lf), ("VgeneJLEN", np.column_stack([VGf, Jf, Lf])),
              ("M1", M1), ("M3", M3)]:
    rr = ols_full(za[neg], np.column_stack([np.ones(len(neg)), C[neg]]))
    tss = float(np.sum((za[neg] - za[neg].mean()) ** 2))
    r2[an] = dict(R2=1 - rr["rss"] / tss, adjR2=1 - (rr["rss"] / rr["df"]) / (tss / (len(neg) - 1)))
p("C3 within NEG, R^2 (adj) of central aromatic on: " + ", ".join(f"{k} {v['R2']:.3f} ({v['adjR2']:.3f})"
                                                              for k, v in r2.items()))
out["C3_R2_within_NEG"] = r2
out["runtime_s"] = time.perf_counter() - T0
json.dump(out, open(os.path.join(cm.RES, "c1x_posthoc2_checks.json"), "w"), indent=1, default=float)
p(f"\nchecks done in {time.perf_counter()-T0:.1f}s")
