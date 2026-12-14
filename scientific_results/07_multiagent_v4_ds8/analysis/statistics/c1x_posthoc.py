"""C1x POST-HOC checks (after real-label results; all labelled as deviations / post-hoc in c1x_results.md).

1. Fold identity vs the parallel analysis' c2_folds.tsv (column fold_seed20261205).
2. Subset CV bootstrap fix: the c1x_cv.py subset bootstrap pulled out-of-subset members of cross-group pairs (NaN CI
   for T1D vs CTRL). Re-run subset CV (deterministic) with members restricted to the subset.
3. LRT separation diagnostic: identify perfectly separating covariate columns; re-run block LRTs without them.
4. Differential-penalty CV sensitivity: the frozen joint-L2 model shares one C for covariates and TCR features;
   covariate columns are multiplied by s in {1,10,100} after scaling (penalty on covariates / s^2), s and C chosen by
   inner CV on the training fold only.
5. Decomposition of the aromatic-composition association (selected AFTER seeing results -> exploratory):
   extended covariates (COVX), V/J/length adjustment, template weighting, IMGT-CDR3 region, HLA association in NEG.
"""
import json
import os
import sys
import time
import warnings

import numpy as np
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)
LOG = open(os.path.join(cm.WORK, "c1x_posthoc.log"), "w")
T0 = time.perf_counter()
CS = np.logspace(-4, 2, 7)
SCALES = [1.0, 10.0, 100.0]


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


D = cm.load_all()
N, y, groups, grp, age = D["N"], D["y"], D["groups"], D["grp"], D["age"]
out = {}

# ---------------- 1. fold identity ----------------
folds = cm.shared_folds(y, groups, cm.SEED)
mine = {ln.split("\t")[0]: int(ln.split("\t")[1]) for ln in open(os.path.join(cm.RES, "c1x_folds.tsv")).read()
        .strip().split("\n")[1:]}
assert all(mine[D["ids"][i]] == folds[i] for i in range(N))
c2 = os.path.join(cm.RES, "c2_folds.tsv")
if os.path.exists(c2):
    rows = [ln.rstrip("\n").split("\t") for ln in open(c2)]
    h = rows[0]
    ii, fi = h.index("repertoire_id"), h.index("fold_seed20261205")
    m2 = {r[ii]: int(r[fi]) for r in rows[1:]}
    same = sum(m2.get(D["ids"][i]) == folds[i] for i in range(N))
    out["fold_identity"] = f"{same}/{N} identical to c2_folds.tsv column fold_seed20261205 (n rows in c2: {len(m2)})"
else:
    out["fold_identity"] = "c2_folds.tsv absent"
p("1.", out["fold_identity"])

# ---------------- CV machinery (same as c1x_cv.py, plus covariate scaling) ----------------
STATIC = {
    "SEX": np.column_stack([D["sexF"], D["sexNA"]]),
    "DEPTH": np.column_stack([D["log_nrows"], D["log_templates"], D["batch"]]),
    "HLA": D["HLA"],
    "COVXEXTRA": np.column_stack([D["HLA_alleles"]] + [v for v in D["covx_extra_raw"].values()]),
    "T_LEN": D["LEN"]["clr"], "T_AA": D["AA"]["clr"], "T_V": D["VF"]["clr"], "T_J": D["J"]["clr"],
}
COV = ["AGE", "SEX", "DEPTH", "HLA"]
COVX = COV + ["COVXEXTRA"]
H12 = ["T_LEN", "T_AA", "T_V", "T_J"]


def build(spec, tr, te):
    a, b, iscov = [], [], []
    for blk in spec:
        if blk == "AGE":
            kn = cm.age_knots(age[tr])
            a.append(cm.rcs_basis(age[tr], kn))
            b.append(cm.rcs_basis(age[te], kn))
        else:
            a.append(STATIC[blk][tr])
            b.append(STATIC[blk][te])
        iscov += [not blk.startswith("T_")] * a[-1].shape[1]
    return np.column_stack(a), np.column_stack(b), np.array(iscov)


_inner = {}


def inner_splits(tr, yv, key):
    if key not in _inner:
        sgk = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=cm.SEED)
        _inner[key] = list(sgk.split(np.zeros(len(tr)), yv[tr], groups[tr]))
    return _inner[key]


class Scaled:
    """StandardScaler then multiply covariate columns by s (differential L2 penalty), then logistic."""

    def __init__(self, C, s, iscov):
        self.C, self.s, self.iscov = C, s, iscov

    def fit(self, X, yv):
        self.sc = StandardScaler().fit(X)
        self.mult = np.where(self.iscov, self.s, 1.0)
        self.lr = LogisticRegression(C=self.C, max_iter=5000).fit(self.sc.transform(X) * self.mult, yv)
        return self

    def decision_function(self, X):
        return self.lr.decision_function(self.sc.transform(X) * self.mult)


def run_cv(spec, yv, fl, rows=None, key="main", scales=(1.0,)):
    rows = np.arange(N) if rows is None else rows
    oof = np.full(N, np.nan)
    chosen = []
    for k in range(5):
        tr = rows[fl[rows] != k]
        te = rows[fl[rows] == k]
        Xtr, Xte, iscov = build(spec, tr, te)
        spl = inner_splits(tr, yv, (key, k))
        best, bp = -1, None
        for s in scales:
            for C in CS:
                aa = []
                for itr, ite in spl:
                    m = Scaled(C, s, iscov).fit(Xtr[itr], yv[tr][itr])
                    aa.append(cm.auc(m.decision_function(Xtr[ite]), yv[tr][ite]))
                if np.mean(aa) > best + 1e-12:
                    best, bp = np.mean(aa), (C, s)
        m = Scaled(bp[0], bp[1], iscov).fit(Xtr, yv[tr])
        oof[te] = m.decision_function(Xte)
        chosen.append(bp)
    return oof, chosen


def grouped_boot(scores, rows, B=2000, seed=cm.SEED):
    rg = np.random.default_rng(seed)
    gsub = np.unique(groups[rows])
    mem = {g: rows[groups[rows] == g] for g in gsub}
    res = {k: np.empty(B) for k in scores}
    for b in range(B):
        gs = rg.choice(gsub, size=len(gsub), replace=True)
        idx = np.concatenate([mem[g] for g in gs])
        for k, v in scores.items():
            res[k][b] = cm.auc(v[idx], y[idx])
    return res


# ---------------- 2. subset CV with corrected bootstrap ----------------
t = time.perf_counter()
out["subsets"] = {}
for g in ["CTRL", "FDR"]:
    rows = np.flatnonzero((grp == "T1D") | (grp == g))
    so = {}
    for mname, spec in [("AGE", ["AGE"]), ("HLA", ["HLA"]), ("COV", COV), ("T_H12", H12), ("COV+T_H12", COV + H12)]:
        so[mname], _ = run_cv(spec, y, folds, rows=rows, key=f"sub{g}")
    so["COV+T_H12_diffpen"], ch = run_cv(COV + H12, y, folds, rows=rows, key=f"sub{g}", scales=SCALES)
    bt = grouped_boot({k: v for k, v in so.items()}, rows)
    r = {}
    for k, v in so.items():
        r[k] = dict(auc=cm.auc(v[rows], y[rows]), ci=[float(x) for x in np.percentile(bt[k], [2.5, 97.5])])
    for a in ["COV+T_H12", "COV+T_H12_diffpen"]:
        d = bt[a] - bt["COV"]
        r[f"delta_{a}_minus_COV"] = dict(delta=r[a]["auc"] - r["COV"]["auc"],
                                         ci=[float(x) for x in np.percentile(d, [2.5, 97.5])])
    r["diffpen_chosen"] = [(float(c), float(s)) for c, s in ch]
    out["subsets"][g] = r
    p(f"2. T1D vs {g} (n={len(rows)}): " + " ".join(f"{k}={v['auc']:.4f}[{v['ci'][0]:.3f},{v['ci'][1]:.3f}]"
                                                   for k, v in r.items() if "auc" in v and not k.startswith("delta")))
    for a in ["COV+T_H12", "COV+T_H12_diffpen"]:
        v = r[f"delta_{a}_minus_COV"]
        p(f"     dAUC {a} - COV = {v['delta']:+.4f} [{v['ci'][0]:+.4f}, {v['ci'][1]:+.4f}]")
p(f"   ({time.perf_counter()-t:.1f}s)")

# ---------------- 3. LRT separation diagnostic ----------------
COVM = np.column_stack([cm.rcs_basis(age, cm.age_knots(age)), D["sexF"], D["sexNA"], D["log_nrows"],
                        D["log_templates"], D["batch"], D["HLA"]])
covnames = ["age_lin", "age_s1", "age_s2", "age_s3", "sexF", "sexNA", "log_nrows", "log_templates", "batch"] + \
    D["HLA_names"]
COVXM = np.column_stack([COVM, D["HLA_alleles"]] + [v for v in D["covx_extra_raw"].values()])
covxnames = covnames + D["HLA_allele_names"] + list(D["covx_extra_raw"].keys())


def separating(M, names):
    bad = []
    for k in range(M.shape[1]):
        v = M[:, k]
        u = np.unique(v)
        if len(u) == 2:
            nz = v == u.max()
            if len(np.unique(y[nz])) == 1 or len(np.unique(y[~nz])) == 1:
                bad.append(names[k] + f"(n={int(nz.sum())},labels={np.unique(y[nz]).tolist()})")
    return bad


sepC = separating(COVM, covnames)
sepX = separating(COVXM, covxnames)
p(f"3. perfectly separating binary covariate columns: COV {sepC}; COVX extra {[s for s in sepX if s not in sepC]}")


def drop_sep(M, names):
    keep = [k for k in range(M.shape[1]) if not any(s.startswith(names[k] + "(") for s in separating(M, names))]
    # also drop exact duplicate columns (allele carriage == marker) for numerical stability; rank is unaffected
    U, idx = np.unique(M[:, keep].T, axis=0, return_index=True)
    keep2 = [keep[i] for i in sorted(idx)]
    return M[:, keep2]


BLOCKS = {"LEN": D["LEN"]["clr"][:, :-1], "AA": D["AA"]["clr"][:, :-1], "V": D["VF"]["clr"][:, :-1],
          "J": D["J"]["clr"][:, :-1]}
BLOCKS["H12"] = np.column_stack([BLOCKS[b] for b in ["LEN", "AA", "V", "J"]])
lrt2 = []
for bname, base in [("COV_nosep", drop_sep(COVM, covnames)), ("COVX_nosep", drop_sep(COVXM, covxnames))]:
    X0 = np.column_stack([np.ones(N), base])
    ll0, b0, c0, r0 = cm.logit_mle(X0, y.astype(float))
    for k, blk in BLOCKS.items():
        ll1, b1, c1, r1 = cm.logit_mle(np.column_stack([X0, blk]), y.astype(float))
        st = 2 * (ll1 - ll0)
        dfree = r1 - r0
        pv = stats.chi2.sf(st, dfree)
        lrt2.append(dict(base=bname, block=k, df=int(dfree), LR=float(st), p=float(pv), p_bonf5=float(min(1, 5 * pv)),
                         converged=bool(c0 and c1), max_abs_std_beta=float(np.max(np.abs(b1)))))
        p(f"   LRT base={bname:10s} block={k:4s} df={dfree:3d} LR={st:7.2f} p={pv:.3g} p_bonf={min(1, 5*pv):.3g} "
          f"conv={c0 and c1} max|b|={np.max(np.abs(b1)):.2f}")
out["lrt_nosep"] = lrt2

# ---------------- 4. differential-penalty CV (primary seed + repeats) ----------------
t = time.perf_counter()
prim = np.load(os.path.join(cm.CACHE, "c1x_oof_primary.npz"))
cvj = json.load(open(os.path.join(cm.RES, "c1x_cv.json")))
oof_cov, oof_covx = prim["COV"], prim["COVX"]
dp = {}
for mname, spec in [("COV+T_H12_diffpen", COV + H12), ("COV+T_AA_diffpen", COV + ["T_AA"]),
                    ("COV+T_LEN_diffpen", COV + ["T_LEN"]), ("COV+T_V_diffpen", COV + ["T_V"]),
                    ("COVX+T_H12_diffpen", COVX + H12)]:
    o, ch = run_cv(spec, y, folds, scales=SCALES)
    dp[mname] = dict(oof=o, chosen=[(float(c), float(s)) for c, s in ch])
    p(f"4. {mname:20s} OOF AUC={cm.auc(o, y):.4f} chosen (C,s)={dp[mname]['chosen']} ({time.perf_counter()-t:.1f}s)")
bt = grouped_boot({"COV": oof_cov, "COVX": oof_covx, **{k: v["oof"] for k, v in dp.items()}}, np.arange(N))
out["diffpen"] = {}
for k in dp:
    base = "COVX" if k.startswith("COVX") else "COV"
    d = bt[k] - bt[base]
    out["diffpen"][k] = dict(auc=cm.auc(dp[k]["oof"], y), ci=[float(x) for x in np.percentile(bt[k], [2.5, 97.5])],
                             delta_vs=base, delta=cm.auc(dp[k]["oof"], y) - cm.auc(prim[base], y),
                             delta_ci=[float(x) for x in np.percentile(d, [2.5, 97.5])],
                             P_boot_le0=float((d <= 0).mean()), chosen=dp[k]["chosen"])
    v = out["diffpen"][k]
    p(f"   {k:20s} AUC {v['auc']:.4f} [{v['ci'][0]:.4f},{v['ci'][1]:.4f}]  dAUC vs {base} {v['delta']:+.4f} "
      f"[{v['delta_ci'][0]:+.4f}, {v['delta_ci'][1]:+.4f}] P(d<=0)={v['P_boot_le0']:.3f}")
rep = {"COV+T_H12_diffpen": [out["diffpen"]["COV+T_H12_diffpen"]["auc"]],
       "COVX+T_H12_diffpen": [out["diffpen"]["COVX+T_H12_diffpen"]["auc"]]}
for s in range(cm.SEED + 1, cm.SEED + 10):
    f2 = cm.shared_folds(y, groups, s)
    for k, spec in [("COV+T_H12_diffpen", COV + H12), ("COVX+T_H12_diffpen", COVX + H12)]:
        o, _ = run_cv(spec, y, f2, key=f"rep{s}", scales=SCALES)
        rep[k].append(cm.auc(o, y))
    p(f"   repeat {s}: " + " ".join(f"{k}={v[-1]:.4f}" for k, v in rep.items()) + f" ({time.perf_counter()-t:.1f}s)")
for k, base in [("COV+T_H12_diffpen", "COV"), ("COVX+T_H12_diffpen", "COVX")]:
    d = np.array(rep[k]) - np.array(cvj["results"][base]["repeat_aucs"])
    out["diffpen"][k]["repeat_aucs"] = rep[k]
    out["diffpen"][k]["repeat_delta"] = dict(mean=float(d.mean()), sd=float(d.std(ddof=1)), min=float(d.min()),
                                             max=float(d.max()), n_positive=int((d > 0).sum()))
    p(f"   {k}: 10-repeat AUC mean {np.mean(rep[k]):.4f} SD {np.std(rep[k], ddof=1):.4f}; dAUC vs {base} mean "
      f"{d.mean():+.4f} SD {d.std(ddof=1):.4f} range [{d.min():+.4f}, {d.max():+.4f}] positive {int((d > 0).sum())}/10")

# ---------------- 5. aromatic decomposition (exploratory, post hoc) ----------------
z = np.load(os.path.join(cm.CACHE, "c1x_features_full.npz"))
aa = list(z["aa"])
ix = {a: k for k, a in enumerate(aa)}


def comp_feats(counts):
    f = counts / counts.sum(1, keepdims=True)
    lg = lambda v: np.log((v + 1e-9) / (1 - v))  # noqa: E731
    return {"aromatic": f[:, ix["F"]] + f[:, ix["W"]] + f[:, ix["Y"]], "logit_F": lg(f[:, ix["F"]]),
            "logit_W": lg(f[:, ix["W"]]), "logit_Y": lg(f[:, ix["Y"]]), "logit_G": lg(f[:, ix["G"]])}


variants = {"central_unique(primary)": comp_feats(z["aa_cen_u"].astype(float)),
            "central_templw": comp_feats(z["aa_cen_t"].astype(float)),
            "imgtCDR3_unique": comp_feats(z["aa_cdr_u"].astype(float)),
            "imgtCDR3_templw": comp_feats(z["aa_cdr_t"].astype(float))}
M1C = np.column_stack([cm.rcs_basis(age, cm.age_knots(age)), D["sexF"], D["sexNA"], D["log_nrows"],
                       D["log_templates"], D["batch"]])
M2C = np.column_stack([M1C, D["HLA"]])
M3C = np.column_stack([M2C, D["HLA_alleles"]] + [v for v in D["covx_extra_raw"].values()])
VJL = np.column_stack([D["VF"]["clr"][:, :-1], D["J"]["clr"][:, :-1], D["LEN"]["clr"][:, :-1]])
adjsets = {"M0": np.zeros((N, 0)), "M1": M1C, "M2": M2C, "M3=M2+COVXextra": M3C, "M2+VJ+LEN": np.column_stack([M2C, VJL]),
           "M3+VJ+LEN": np.column_stack([M3C, VJL])}
dec = []
yf = y.astype(float)
for vname, feats in variants.items():
    for fname, v in feats.items():
        zz = (v - v.mean()) / v.std(ddof=1)
        for an, C in adjsets.items():
            if vname != "central_unique(primary)" and an not in ("M0", "M1", "M2"):
                continue
            X = np.column_stack([np.ones(N), yf, C])
            b, se, df, keep = cm.ols_hc3(zz, X)
            i = keep.index(1)
            tq = stats.t.ppf(0.975, df)
            pv = 2 * stats.t.sf(abs(b[i] / se[i]), df)
            dec.append(dict(variant=vname, feature=fname, adjust=an, beta_sd=float(b[i]), lo=float(b[i] - tq * se[i]),
                            hi=float(b[i] + tq * se[i]), p=float(pv)))
p("\n5. Aromatic decomposition (label effect, SD units, HC3; exploratory post hoc):")
for r in dec:
    p(f"   {r['variant']:24s} {r['feature']:9s} {r['adjust']:16s} {r['beta_sd']:+.3f} [{r['lo']:+.3f}, {r['hi']:+.3f}] "
      f"p={r['p']:.2g}")
out["aromatic_decomposition"] = dec

# HLA association with aromatic fraction within NEG and within T1D (label held fixed)
arom = variants["central_unique(primary)"]["aromatic"]
za = (arom - arom.mean()) / arom.std(ddof=1)
hla_in = {}
for sub, sel in [("NEG", y == 0), ("T1D", y == 1)]:
    rows = np.flatnonzero(sel)
    Mc = np.column_stack([cm.rcs_basis(age[rows], cm.age_knots(age[rows])), D["sexF"][rows], D["sexNA"][rows],
                          D["log_nrows"][rows], D["log_templates"][rows], D["batch"][rows]])
    H = D["HLA"][rows]
    X = np.column_stack([np.ones(len(rows)), Mc, H])
    b, se, df, keep = cm.ols_hc3(za[rows], X)
    off = 1 + Mc.shape[1]
    res = {}
    for k, nm in enumerate(D["HLA_names"]):
        if not nm.startswith("HLA_") or nm == "HLA_all_empty":
            continue
        col = off + k
        if col in keep:
            i = keep.index(col)
            res[nm] = dict(beta_sd=float(b[i]), se=float(se[i]), p=float(2 * stats.t.sf(abs(b[i] / se[i]), df)))
    # joint Wald test of the 10 carrier columns (HC3)
    XtXi = np.linalg.pinv(X[:, keep].T @ X[:, keep])
    e = za[rows] - X[:, keep] @ b
    hh = np.einsum("ij,jk,ik->i", X[:, keep], XtXi, X[:, keep])
    V = XtXi @ (X[:, keep].T * (e ** 2 / (1 - hh) ** 2)) @ X[:, keep] @ XtXi
    idx = [keep.index(off + k) for k, nm in enumerate(D["HLA_names"])
           if nm.startswith("HLA_") and nm != "HLA_all_empty" and (off + k) in keep]
    bb = b[idx]
    W = float(bb @ np.linalg.pinv(V[np.ix_(idx, idx)]) @ bb)
    res["joint_wald"] = dict(W=W, df=len(idx), p=float(stats.chi2.sf(W, len(idx))))
    hla_in[sub] = res
    p(f"   HLA carriers -> aromatic within {sub} (n={len(rows)}; M1 covariates): joint Wald W={W:.2f} df={len(idx)} "
      f"p={res['joint_wald']['p']:.3g}; " + ", ".join(f"{k[4:]} {v['beta_sd']:+.3f}(p={v['p']:.2g})"
                                                     for k, v in res.items() if k != "joint_wald"))
out["hla_to_aromatic_within_label"] = hla_in

json.dump(out, open(os.path.join(cm.RES, "c1x_posthoc.json"), "w"), indent=1, default=float)
with open(os.path.join(cm.RES, "c1x_aromatic_decomposition_POSTHOC.tsv"), "w") as fh:
    fh.write("variant\tfeature\tadjust\tbeta_sd\tlo\thi\tp\n")
    for r in dec:
        fh.write(f"{r['variant']}\t{r['feature']}\t{r['adjust']}\t{r['beta_sd']:.4f}\t{r['lo']:.4f}\t{r['hi']:.4f}\t"
                 f"{r['p']:.4g}\n")
p(f"\npost-hoc done in {time.perf_counter()-T0:.1f}s")
