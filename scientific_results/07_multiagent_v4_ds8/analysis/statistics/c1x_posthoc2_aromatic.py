"""C1x POST HOC part 2 (delegation D5, continuation of the interrupted D3 post hoc run).

STATUS / SCOPE
- EXPLORATORY, POST HOC. The aromatic/central-composition follow-up was chosen AFTER real-label results were seen
  (c1x_assoc.py: aromatic_frac_central M2 +0.215 SD, q=0.0073). Nothing here is confirmatory; nominal CIs/p-values
  are reported for a single SELECTED effect and are not multiplicity-adjusted (they are robustness estimates).
- c1x_posthoc.py sections 1-4 are NOT re-run (their numbers exist only in c1x_posthoc.log; transcribed verbatim
  into the JSON here with provenance "inherited_log_only"). c1x_posthoc.py / c1x_posthoc.log are not touched.
- Uses only existing caches (c1x_features_full.npz, c1x_oof_primary.npz) and inherited result files. Input data
  are not re-read. study_group_description is used ONLY to define descriptive subsets, never as a feature.

PLAN (recorded 2026-12-05T09:20:13Z, before executing this script)
A. Exact replica of the never-executed c1x_posthoc.py section 5: label effect (OLS, HC3, outcome standardised by
   full-sample SD) on aromatic (F+W+Y) fraction and logit F/W/Y/G for central/IMGT-CDR3 x unique/template-weighted
   composition, adjustment sets M0, M1, M2, M3 (=M2+COVX extras), M2+VJ+LEN, M3+VJ+LEN; HLA carriers -> aromatic
   within NEG and within T1D (M1 covariates; HC3 joint Wald on 10 carrier columns).
   Verification: central-unique aromatic M0/M1/M2 must reproduce c1x_assoc.tsv (|diff| < 1e-3 SD).
B. Post hoc additions (cheap, existing cache) targeting alternative explanations:
   B1 germline flank: flank = IMGT-CDR3 minus central counts = junction positions {1,2,3} U {L-4,L-3,L-2}
      (V/J germline-dominated; also all residues of rare L<9 junctions). Label effect on flank aromatic; central
      aromatic adjusted for flank aromatic and for flank CLR composition.
   B2 germline-linear usage adjustment: M3 + raw fractions of V gene-level categories, J genes and length bins
      (a constant per-gene germline contribution is exactly linear in usage fractions).
   B3 flexible age/depth: M3 + age-decile indicators + RCS(log10 rows) + RCS(log10 templates) (+VJ+LEN).
   B4 rank-inverse-normal outcome (outlier robustness), M2 and M3+VJ+LEN.
   B5 subsets: S1 non-batch (n=780), T1D vs CTRL (n=429), T1D vs FDR (n=731) under M1/M2/M3/M3+VJ+LEN;
      within NEG, FDR vs CTRL (descriptive familial-gradient check) under M1/M2.
   B6 CV discrimination of the single selected scalar: COV vs COV+AROM with the frozen c1x_cv.py pipeline
      (StandardScaler + L2 logistic, inner-CV C), primary seed paired grouped bootstrap (2000, seed 20261205) and
      10 fold seeds (20261205-20261214). Selection bias favours an increment; a null is therefore informative,
      a positive is not interpretable. Also: binormal expected dAUC implied by the observed conditional effect.
   B7 post hoc contrast COVX+T_H12 vs COV from cached OOF scores (best model vs primary baseline; winner's curse).
   B8 large-coefficient diagnostic for the block LRT (max|std beta| ~50 persisted after removing sexNA).
   B9 differential-penalty repeats: NOT re-run; 6 available AUCs (primary + 5 repeats) parsed from the log.
   Pre-stated reading: an explanation is "supported" if adding it reduces the M2/M3 label effect by >50% with CI
   including 0; "not supported" if the effect stays within about +/-30% with CI excluding 0; else "partial".
Usage: python c1x_posthoc2_aromatic.py time|full
"""
import json
import os
import re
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
MODE = sys.argv[1] if len(sys.argv) > 1 else "time"
assert MODE in ("time", "full")
LOGP = os.path.join(cm.WORK, "c1x_posthoc2_aromatic.log" if MODE == "full" else "c1x_posthoc2_aromatic_time.log")
LOG = open(LOGP, "w")
T0 = time.perf_counter()
CS = np.logspace(-4, 2, 7)


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


D = cm.load_all()
N, y, groups, grp, age = D["N"], D["y"], D["groups"], D["grp"], D["age"]
yf = y.astype(float)
ALL = np.arange(N)
z = np.load(os.path.join(cm.CACHE, "c1x_features_full.npz"))
aa = list(z["aa"])
ix = {a: k for k, a in enumerate(aa)}


# ======================= A. replica of c1x_posthoc.py section 5 (identical definitions) =======================
def comp_feats(counts):
    f = counts / counts.sum(1, keepdims=True)
    lg = lambda v: np.log((v + 1e-9) / (1 - v))  # noqa: E731
    return {"aromatic": f[:, ix["F"]] + f[:, ix["W"]] + f[:, ix["Y"]], "logit_F": lg(f[:, ix["F"]]),
            "logit_W": lg(f[:, ix["W"]]), "logit_Y": lg(f[:, ix["Y"]]), "logit_G": lg(f[:, ix["G"]])}


variants = {"central_unique(primary)": comp_feats(z["aa_cen_u"].astype(float)),
            "central_templw": comp_feats(z["aa_cen_t"].astype(float)),
            "imgtCDR3_unique": comp_feats(z["aa_cdr_u"].astype(float)),
            "imgtCDR3_templw": comp_feats(z["aa_cdr_t"].astype(float))}
VJL = np.column_stack([D["VF"]["clr"][:, :-1], D["J"]["clr"][:, :-1], D["LEN"]["clr"][:, :-1]])
GLF = np.column_stack([D["VG"]["frac"][:, :-1], D["J"]["frac"][:, :-1], D["LEN"]["frac"][:, :-1]])
flank = z["aa_cdr_u"].astype(float) - z["aa_cen_u"].astype(float)
assert (flank >= 0).all(), "flank counts negative"
flank_arom = (flank[:, ix["F"]] + flank[:, ix["W"]] + flank[:, ix["Y"]]) / flank.sum(1)
fl = (flank + cm.PSEUDO) / (flank + cm.PSEUDO).sum(1, keepdims=True)
flank_clr = (np.log(fl) - np.log(fl).mean(1, keepdims=True))[:, :-1]
arom = variants["central_unique(primary)"]["aromatic"]
dec_q = np.percentile(age, np.arange(10, 100, 10))
agebin = np.digitize(age, dec_q)
AGEBINS = np.column_stack([(agebin == k).astype(float) for k in range(1, 10)])


def covsets(rows, extended=True):
    kn = cm.age_knots(age[rows])
    m1 = np.column_stack([cm.rcs_basis(age[rows], kn), D["sexF"][rows], D["sexNA"][rows], D["log_nrows"][rows],
                          D["log_templates"][rows], D["batch"][rows]])
    m2 = np.column_stack([m1, D["HLA"][rows]])
    m3 = np.column_stack([m2, D["HLA_alleles"][rows]] + [v[rows] for v in D["covx_extra_raw"].values()])
    s = {"M0": np.zeros((len(rows), 0)), "M1": m1, "M2": m2, "M3=M2+COVXextra": m3,
         "M2+VJ+LEN": np.column_stack([m2, VJL[rows]]), "M3+VJ+LEN": np.column_stack([m3, VJL[rows]])}
    if extended:
        dn, dt = D["log_nrows"][rows], D["log_templates"][rows]
        flex = np.column_stack([m3, AGEBINS[rows], cm.rcs_basis(dn, cm.age_knots(dn))[:, 1:],
                                cm.rcs_basis(dt, cm.age_knots(dt))[:, 1:]])
        s.update({
            "M3+flankArom": np.column_stack([m3, flank_arom[rows]]),
            "M3+VJ+LEN+flankArom": np.column_stack([m3, VJL[rows], flank_arom[rows]]),
            "M3+VJ+LEN+flankCLR": np.column_stack([m3, VJL[rows], flank_clr[rows]]),
            "M3+VgeneJLEN_rawfrac": np.column_stack([m3, GLF[rows]]),
            "M3flex(agebins+depthRCS)": flex,
            "M3flex+VJ+LEN": np.column_stack([flex, VJL[rows]]),
            "M3flex+VgeneJLEN_rawfrac+flankCLR": np.column_stack([flex, GLF[rows], flank_clr[rows]]),
        })
    return s


def std_full(v):
    return (v - v.mean()) / v.std(ddof=1)


def effect(zv, rows, C, lab=None):
    lab = yf if lab is None else lab
    X = np.column_stack([np.ones(len(rows)), lab[rows], C])
    b, se, df, keep = cm.ols_hc3(zv[rows], X)
    i = keep.index(1)
    tq = stats.t.ppf(0.975, df)
    e = zv[rows] - X[:, keep] @ b
    rsd = float(np.sqrt(np.sum(e ** 2) / df))
    return dict(n=int(len(rows)), n_pos=int(lab[rows].sum()), n_cov_cols=int(C.shape[1]), df=int(df),
                beta_sd=float(b[i]), se=float(se[i]), lo=float(b[i] - tq * se[i]), hi=float(b[i] + tq * se[i]),
                p=float(2 * stats.t.sf(abs(b[i] / se[i]), df)), resid_sd_over_marginal_sd=rsd / float(np.std(zv[rows], ddof=1)))


def fmt(r):
    return (f"{r['beta_sd']:+.3f} [{r['lo']:+.3f}, {r['hi']:+.3f}] p={r['p']:.2g} (n={r['n']}, pos={r['n_pos']}, "
            f"cov={r['n_cov_cols']}, df={r['df']})")


if MODE == "time":
    t = time.perf_counter()
    cs = covsets(ALL)
    r = effect(std_full(arom), ALL, cs["M3flex+VgeneJLEN_rawfrac+flankCLR"])
    p(f"timing: covsets + largest OLS fit ({cs['M3flex+VgeneJLEN_rawfrac+flankCLR'].shape[1]} cols): "
      f"{time.perf_counter()-t:.2f}s")

ROWS = []


def add(block, subset, variant, feature, adjust, r, prov):
    r = dict(block=block, subset=subset, variant=variant, feature=feature, adjust=adjust, provenance=prov, **r)
    ROWS.append(r)
    return r


out = {"status": "post hoc exploratory (selected after real-label results); D5 continuation", "mode": MODE,
       "plan_recorded_utc": "2026-12-05T09:20:13Z"}

if MODE == "full":
    # ---------------- A. replica ----------------
    cs_all = covsets(ALL, extended=True)
    A_ADJ = ["M0", "M1", "M2", "M3=M2+COVXextra", "M2+VJ+LEN", "M3+VJ+LEN"]
    p("A. Aromatic decomposition, replica of c1x_posthoc.py section 5 (label effect T1D-NEG, SD units, HC3; "
      "EXPLORATORY post hoc):")
    for vname, feats in variants.items():
        for fname, v in feats.items():
            zz = std_full(v)
            for an in A_ADJ:
                if vname != "central_unique(primary)" and an not in ("M0", "M1", "M2"):
                    continue
                r = add("A_section5_replica", "pooled", vname, fname, an, effect(zz, ALL, cs_all[an]),
                        "new_script_c1x_posthoc2_aromatic")
                p(f"   {vname:24s} {fname:9s} {an:16s} {fmt(r)}")
    # verification against c1x_assoc.tsv
    ref = {}
    for ln in open(os.path.join(cm.RES, "c1x_assoc.tsv")).read().strip().split("\n")[1:]:
        f_ = ln.split("\t")
        if f_[0] == "label_effect" and f_[1] == "pooled_T1D_vs_NEG" and f_[4] == "aromatic_frac_central":
            ref[f_[2]] = float(f_[8])
    chk = {}
    for m in ["M0", "M1", "M2"]:
        mine = [r for r in ROWS if r["variant"] == "central_unique(primary)" and r["feature"] == "aromatic"
                and r["adjust"] == m][0]["beta_sd"]
        chk[m] = dict(this_script=mine, c1x_assoc_tsv=ref[m], abs_diff=abs(mine - ref[m]))
        assert abs(mine - ref[m]) < 1e-3, (m, mine, ref[m])
    out["verification_vs_c1x_assoc"] = chk
    p("   verification vs c1x_assoc.tsv (aromatic_frac_central pooled): " +
      ", ".join(f"{m} {v['this_script']:+.4f} vs {v['c1x_assoc_tsv']:+.4f}" for m, v in chk.items()) + " -> OK")
    sd_arom = float(np.std(arom, ddof=1))
    out["aromatic_scale"] = dict(mean=float(arom.mean()), sd=sd_arom,
                                 mean_by_group={g: float(arom[grp == g].mean()) for g in cm.GROUPS4},
                                 univariate_insample_auc=float(cm.auc(arom, y)))
    p(f"   aromatic fraction (central, unique): mean {arom.mean():.5f}, SD {sd_arom:.5f}; group means " +
      ", ".join(f"{g} {arom[grp == g].mean():.5f}" for g in cm.GROUPS4) +
      f"; in-sample univariate AUC {cm.auc(arom, y):.4f} (marginal, descriptive)")

    # HLA carriers -> aromatic within label (identical to section 5)
    za = std_full(arom)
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
        XtXi = np.linalg.pinv(X[:, keep].T @ X[:, keep])
        e = za[rows] - X[:, keep] @ b
        hh = np.einsum("ij,jk,ik->i", X[:, keep], XtXi, X[:, keep])
        V = XtXi @ (X[:, keep].T * (e ** 2 / (1 - hh) ** 2)) @ X[:, keep] @ XtXi
        idx = [keep.index(off + k) for k, nm in enumerate(D["HLA_names"])
               if nm.startswith("HLA_") and nm != "HLA_all_empty" and (off + k) in keep]
        bb = b[idx]
        W = float(bb @ np.linalg.pinv(V[np.ix_(idx, idx)]) @ bb)
        res["joint_wald"] = dict(W=W, df=len(idx), p=float(stats.chi2.sf(W, len(idx))), n=int(len(rows)))
        hla_in[sub] = res
        p(f"   HLA carriers -> aromatic within {sub} (n={len(rows)}; M1 covariates): joint Wald W={W:.2f} df={len(idx)} "
          f"p={res['joint_wald']['p']:.3g}; " + ", ".join(f"{k[4:]} {v['beta_sd']:+.3f}(p={v['p']:.2g})"
                                                         for k, v in res.items() if k != "joint_wald"))
    out["hla_to_aromatic_within_label"] = hla_in

    # ---------------- B1-B4 pooled post hoc additions ----------------
    p("\nB. POST HOC additions (central unique aromatic unless stated; same estimand, SD units):")
    zf = std_full(flank_arom)
    for an in ["M0", "M1", "M2", "M3=M2+COVXextra"]:
        r = add("B1_flank", "pooled", "flank_unique", "flank_aromatic", an, effect(zf, ALL, cs_all[an]),
                "new_script_c1x_posthoc2_aromatic")
        p(f"   B1 flank aromatic (germline-dominated positions) {an:16s} {fmt(r)}")
    p(f"      flank aromatic mean {flank_arom.mean():.4f} SD {flank_arom.std(ddof=1):.4f}; "
      f"corr(central arom, flank arom) = {np.corrcoef(arom, flank_arom)[0, 1]:+.3f}")
    out["flank_summary"] = dict(mean=float(flank_arom.mean()), sd=float(flank_arom.std(ddof=1)),
                                corr_with_central_arom=float(np.corrcoef(arom, flank_arom)[0, 1]),
                                n_short_lt9_unique=int(z["len_pl_u"][:, :9].sum()),
                                frac_short_lt9=float(z["len_pl_u"][:, :9].sum() / z["len_pl_u"].sum()))
    for an in ["M3+flankArom", "M3+VJ+LEN+flankArom", "M3+VJ+LEN+flankCLR", "M3+VgeneJLEN_rawfrac",
               "M3flex(agebins+depthRCS)", "M3flex+VJ+LEN", "M3flex+VgeneJLEN_rawfrac+flankCLR"]:
        r = add("B1-B3_adjust", "pooled", "central_unique(primary)", "aromatic", an, effect(za, ALL, cs_all[an]),
                "new_script_c1x_posthoc2_aromatic")
        p(f"   {an:36s} {fmt(r)}")
    rk = stats.rankdata(arom)
    zint = std_full(stats.norm.ppf((rk - 0.5) / N))
    for an in ["M2", "M3+VJ+LEN"]:
        r = add("B4_rankINT", "pooled", "central_unique(primary)", "aromatic_rankINT", an,
                effect(zint, ALL, cs_all[an]), "new_script_c1x_posthoc2_aromatic")
        p(f"   B4 rank-INT aromatic {an:16s} {fmt(r)}")

    # ---------------- B5 subsets ----------------
    SUBS = {"S1_nonbatch": np.flatnonzero(D["batch"] == 0),
            "T1D_vs_CTRL": np.flatnonzero((grp == "T1D") | (grp == "CTRL")),
            "T1D_vs_FDR": np.flatnonzero((grp == "T1D") | (grp == "FDR"))}
    p("\n   B5 subsets (descriptive subset definition by study group; group never a feature):")
    for sname, rows in SUBS.items():
        css = covsets(rows, extended=(sname == "S1_nonbatch"))
        adjs = ["M0", "M1", "M2", "M3=M2+COVXextra", "M3+VJ+LEN"] + (
            ["M3+VgeneJLEN_rawfrac", "M3flex+VJ+LEN"] if sname == "S1_nonbatch" else [])
        for an in adjs:
            r = add("B5_subset", sname, "central_unique(primary)", "aromatic", an, effect(za, rows, css[an]),
                    "new_script_c1x_posthoc2_aromatic")
            p(f"   {sname:12s} {an:22s} {fmt(r)}")
    rows = np.flatnonzero((grp == "FDR") | (grp == "CTRL"))
    labF = (grp == "FDR").astype(float)
    css = covsets(rows, extended=False)
    for an in ["M0", "M1", "M2"]:
        r = add("B5_within_NEG", "NEG_FDR_vs_CTRL", "central_unique(primary)", "aromatic", an,
                effect(za, rows, css[an], lab=labF), "new_script_c1x_posthoc2_aromatic")
        p(f"   within NEG: FDR - CTRL {an:4s} {fmt(r).replace('pos=', 'FDR=')}")

    # attenuation summary relative to M2 and M3
    def get(subset, adj, feat="aromatic", variant="central_unique(primary)"):
        return [r for r in ROWS if r["subset"] == subset and r["adjust"] == adj and r["feature"] == feat
                and r["variant"] == variant][0]

    att = {}
    for an in ["M3=M2+COVXextra", "M2+VJ+LEN", "M3+VJ+LEN", "M3+flankArom", "M3+VJ+LEN+flankCLR",
               "M3+VgeneJLEN_rawfrac", "M3flex(agebins+depthRCS)", "M3flex+VJ+LEN",
               "M3flex+VgeneJLEN_rawfrac+flankCLR"]:
        att[an] = dict(ratio_vs_M2=get("pooled", an)["beta_sd"] / get("pooled", "M2")["beta_sd"],
                       ratio_vs_M3=get("pooled", an)["beta_sd"] / get("pooled", "M3=M2+COVXextra")["beta_sd"])
    att["M2_vs_M1"] = dict(ratio=get("pooled", "M2")["beta_sd"] / get("pooled", "M1")["beta_sd"])
    att["M1_vs_M0"] = dict(ratio=get("pooled", "M1")["beta_sd"] / get("pooled", "M0")["beta_sd"])
    out["attenuation_ratios_pooled"] = att
    p("\n   attenuation ratios (beta / beta_ref): " + "; ".join(
        f"{k}: " + ",".join(f"{a}={b:.2f}" for a, b in v.items()) for k, v in att.items()))

    # ---------------- B6 CV discrimination of the selected scalar ----------------
    t = time.perf_counter()
    STATIC = {"SEX": np.column_stack([D["sexF"], D["sexNA"]]),
              "DEPTH": np.column_stack([D["log_nrows"], D["log_templates"], D["batch"]]),
              "HLA": D["HLA"], "AROM": arom[:, None]}
    COV = ["AGE", "SEX", "DEPTH", "HLA"]

    def build(spec, tr, te):
        a_, b_ = [], []
        for blk in spec:
            if blk == "AGE":
                kn = cm.age_knots(age[tr])
                a_.append(cm.rcs_basis(age[tr], kn))
                b_.append(cm.rcs_basis(age[te], kn))
            else:
                a_.append(STATIC[blk][tr])
                b_.append(STATIC[blk][te])
        return np.column_stack(a_), np.column_stack(b_)

    _inner = {}

    def run_cv(spec, folds, key):
        oof = np.full(N, np.nan)
        ch = []
        for k in range(5):
            tr, te = np.flatnonzero(folds != k), np.flatnonzero(folds == k)
            Xtr, Xte = build(spec, tr, te)
            if (key, k) not in _inner:
                sgk = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=cm.SEED)
                _inner[(key, k)] = list(sgk.split(np.zeros(len(tr)), y[tr], groups[tr]))
            best, bC = -1, None
            for C in CS:
                a_ = []
                for itr, ite in _inner[(key, k)]:
                    m = make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=5000)).fit(Xtr[itr], y[tr][itr])
                    a_.append(cm.auc(m.decision_function(Xtr[ite]), y[tr][ite]))
                if np.mean(a_) > best + 1e-12:
                    best, bC = np.mean(a_), C
            m = make_pipeline(StandardScaler(), LogisticRegression(C=bC, max_iter=5000)).fit(Xtr, y[tr])
            oof[te] = m.decision_function(Xte)
            ch.append(float(bC))
        return oof, ch

    prim = np.load(os.path.join(cm.CACHE, "c1x_oof_primary.npz"))
    cvj = json.load(open(os.path.join(cm.RES, "c1x_cv.json")))
    folds = cm.shared_folds(y, groups, cm.SEED)
    assert (folds == prim["folds"]).all()
    oof_cov, ch_cov = run_cv(COV, folds, "main")
    maxdiff = float(np.max(np.abs(oof_cov - prim["COV"])))
    oof_ca, ch_ca = run_cv(COV + ["AROM"], folds, "main")
    p(f"\n   B6 CV (frozen pipeline): recomputed COV OOF vs cached c1x_oof_primary COV max|diff|={maxdiff:.2e}; "
      f"COV AUC {cm.auc(oof_cov, y):.4f} (C {ch_cov}); COV+AROM AUC {cm.auc(oof_ca, y):.4f} (C {ch_ca}) "
      f"({time.perf_counter()-t:.1f}s)")
    rg = np.random.default_rng(cm.SEED)
    ug = np.unique(groups)
    mem = {g: np.flatnonzero(groups == g) for g in ug}
    B = 2000
    bt = {k: np.empty(B) for k in ["COV", "COV+AROM", "COVX+T_H12"]}
    for b in range(B):
        idx = np.concatenate([mem[g] for g in rg.choice(ug, size=len(ug), replace=True)])
        bt["COV"][b] = cm.auc(oof_cov[idx], y[idx])
        bt["COV+AROM"][b] = cm.auc(oof_ca[idx], y[idx])
        bt["COVX+T_H12"][b] = cm.auc(prim["COVX_plus_T_H12"][idx], y[idx])
    d = bt["COV+AROM"] - bt["COV"]
    cvres = dict(cov_recompute_maxdiff=maxdiff, auc_cov=float(cm.auc(oof_cov, y)), auc_cov_arom=float(cm.auc(oof_ca, y)),
                 chosen_C_cov=ch_cov, chosen_C_cov_arom=ch_ca,
                 delta=float(cm.auc(oof_ca, y) - cm.auc(oof_cov, y)),
                 delta_ci=[float(x) for x in np.percentile(d, [2.5, 97.5])], P_boot_le0=float((d <= 0).mean()))
    rep = {"COV": [cvres["auc_cov"]], "COV+AROM": [cvres["auc_cov_arom"]]}
    for s in range(cm.SEED + 1, cm.SEED + 10):
        f2 = cm.shared_folds(y, groups, s)
        o1, _ = run_cv(COV, f2, f"rep{s}")
        o2, _ = run_cv(COV + ["AROM"], f2, f"rep{s}")
        rep["COV"].append(float(cm.auc(o1, y)))
        rep["COV+AROM"].append(float(cm.auc(o2, y)))
    cached = cvj["results"]["COV"]["repeat_aucs"]
    cvres["cov_repeat_match_cached_maxdiff"] = float(np.max(np.abs(np.array(rep["COV"]) - np.array(cached))))
    rd = np.array(rep["COV+AROM"]) - np.array(rep["COV"])
    cvres["repeat_aucs"] = rep
    cvres["repeat_delta"] = dict(mean=float(rd.mean()), sd=float(rd.std(ddof=1)), min=float(rd.min()),
                                 max=float(rd.max()), n_positive=int((rd > 0).sum()), values=rd.tolist())
    p(f"   COV+AROM - COV primary dAUC {cvres['delta']:+.4f} [{cvres['delta_ci'][0]:+.4f}, {cvres['delta_ci'][1]:+.4f}] "
      f"P(d<=0)={cvres['P_boot_le0']:.3f}; 10 seeds mean {rd.mean():+.4f} SD {rd.std(ddof=1):.4f} range "
      f"[{rd.min():+.4f}, {rd.max():+.4f}] positive {int((rd > 0).sum())}/10; COV repeat AUCs match cached "
      f"(max|diff| {cvres['cov_repeat_match_cached_maxdiff']:.1e}) ({time.perf_counter()-t:.1f}s)")
    # binormal expectation: base AUC a0, added independent feature with conditional separation d (residual-SD units)
    for an in ["M2", "M3+VJ+LEN"]:
        r = get("pooled", an)
        dres = r["beta_sd"] / r["resid_sd_over_marginal_sd"]
        a0 = cvres["auc_cov"]
        sep0 = np.sqrt(2) * stats.norm.ppf(a0)
        exp_auc = stats.norm.cdf(np.sqrt(sep0 ** 2 + dres ** 2) / np.sqrt(2))
        cvres[f"binormal_expected_delta_{an}"] = dict(d_resid=float(dres), expected_delta=float(exp_auc - a0))
        p(f"   binormal expectation ({an}): conditional d={dres:.3f} residual SD -> expected dAUC over {a0:.4f} "
          f"= {exp_auc - a0:+.4f}")
    out["cv_cov_plus_aromatic"] = cvres

    # ---------------- B7 COVX+T_H12 vs COV (post hoc; winner's curse) ----------------
    d7 = bt["COVX+T_H12"] - bt["COV"]
    rd7 = np.array(cvj["results"]["COVX+T_H12"]["repeat_aucs"]) - np.array(cached)
    out["posthoc_COVX+T_H12_vs_COV"] = dict(
        delta=float(cm.auc(prim["COVX_plus_T_H12"], y) - cm.auc(prim["COV"], y)),
        delta_ci=[float(x) for x in np.percentile(d7, [2.5, 97.5])], P_boot_le0=float((d7 <= 0).mean()),
        repeat_delta=dict(mean=float(rd7.mean()), sd=float(rd7.std(ddof=1)), min=float(rd7.min()), max=float(rd7.max()),
                          n_positive=int((rd7 > 0).sum())),
        caveat="best of 19 frozen models vs primary baseline; selected after results; conflates COVX extras and TCR")
    v = out["posthoc_COVX+T_H12_vs_COV"]
    p(f"\n   B7 POST HOC COVX+T_H12 - COV (cached OOF): {v['delta']:+.4f} [{v['delta_ci'][0]:+.4f}, {v['delta_ci'][1]:+.4f}] "
      f"P(d<=0)={v['P_boot_le0']:.3f}; 10 seeds mean {rd7.mean():+.4f} SD {rd7.std(ddof=1):.4f} range "
      f"[{rd7.min():+.4f}, {rd7.max():+.4f}] positive {int((rd7 > 0).sum())}/10")

    # ---------------- B8 large-coefficient diagnostic for the block LRT ----------------
    COVM = np.column_stack([cm.rcs_basis(age, cm.age_knots(age)), D["sexF"], D["sexNA"], D["log_nrows"],
                            D["log_templates"], D["batch"], D["HLA"]])
    covnames = ["age_lin", "age_s1", "age_s2", "age_s3", "sexF", "sexNA", "log_nrows", "log_templates", "batch"] + \
        D["HLA_names"]
    COVXM = np.column_stack([COVM, D["HLA_alleles"]] + [vv for vv in D["covx_extra_raw"].values()])
    covxnames = covnames + D["HLA_allele_names"] + list(D["covx_extra_raw"].keys())

    def separating(M, names):
        bad = []
        for k in range(M.shape[1]):
            u = np.unique(M[:, k])
            if len(u) == 2:
                nz = M[:, k] == u.max()
                if len(np.unique(y[nz])) == 1 or len(np.unique(y[~nz])) == 1:
                    bad.append(names[k])
        return bad

    def drop_sep(M, names):
        sep = set(separating(M, names))
        keep = [k for k in range(M.shape[1]) if names[k] not in sep]
        _, idx = np.unique(M[:, keep].T, axis=0, return_index=True)
        keep2 = [keep[i] for i in sorted(idx)]
        return M[:, keep2], [names[k] for k in keep2]

    diag = {}
    lenb = D["LEN"]["clr"][:, :-1]
    for bname, (M, nm) in [("COV_nosep", drop_sep(COVM, covnames)), ("COVX_nosep", drop_sep(COVXM, covxnames))]:
        for blk_name, blk, bn in [("base", np.zeros((N, 0)), []),
                                  ("base+LEN", lenb, [f"LENclr_{k}" for k in range(lenb.shape[1])])]:
            X = np.column_stack([np.ones(N), M, blk])
            names = ["intercept"] + nm + bn
            ll, beta, conv, rank = cm.logit_mle(X, yf)
            keep = [0] + [k for k in range(1, X.shape[1]) if np.ptp(X[:, k]) > 0]
            kn_ = [names[k] for k in keep]
            Xs = X[:, keep[1:]]
            Xs = (Xs - Xs.mean(0)) / Xs.std(0)
            sv = np.linalg.svd(Xs, compute_uv=False)
            top = np.argsort(-np.abs(beta))[:6]
            diag[f"{bname}|{blk_name}"] = dict(converged=bool(conv), rank=int(rank), n_cols=len(keep),
                                                cond_std=float(sv[0] / sv[-1]),
                                                top_abs_std_beta={kn_[i]: float(beta[i]) for i in top})
            p(f"   B8 {bname}|{blk_name}: conv={conv} rank={rank}/{len(keep)} cond(std X)={sv[0]/sv[-1]:.3g}; top |std beta|: "
              + ", ".join(f"{kn_[i]}={beta[i]:+.2f}" for i in top))
    out["lrt_large_coefficient_diagnostic"] = diag

    # ---------------- B9 differential-penalty repeats: transcription of inherited log ----------------
    lg = open(os.path.join(cm.WORK, "c1x_posthoc.log")).read().split("\n")
    out["inherited_c1x_posthoc_log_verbatim"] = dict(
        provenance="inherited_log_only: c1x_posthoc.py was interrupted during section 4 repeats; c1x_posthoc.json never "
                   "written. Lines transcribed verbatim, not recomputed.", lines=[ln for ln in lg if ln.strip()])
    prim_dp = {}
    for ln in lg:
        mm = re.match(r"^\s+(COVX?\+T_H12_diffpen)\s+AUC ([\d.]+) ", ln)
        if mm:
            prim_dp[mm.group(1)] = float(mm.group(2))
    reps = [(int(a), float(b), float(c)) for a, b, c in
            re.findall(r"repeat (\d+): COV\+T_H12_diffpen=([\d.]+) COVX\+T_H12_diffpen=([\d.]+)", "\n".join(lg))]
    seeds_done = [cm.SEED] + [r[0] for r in reps]
    dp = {"COV+T_H12_diffpen": [prim_dp["COV+T_H12_diffpen"]] + [r[1] for r in reps],
          "COVX+T_H12_diffpen": [prim_dp["COVX+T_H12_diffpen"]] + [r[2] for r in reps]}
    dps = dict(seeds_available=seeds_done, n_available=len(seeds_done), n_planned=10,
               seeds_missing=[s for s in range(cm.SEED, cm.SEED + 10) if s not in seeds_done],
               note="INCOMPLETE (primary + 5 of 9 repeats); deltas vs the frozen baselines' repeat AUCs in c1x_cv.json "
                    "(same fold seeds); not re-run in D5 (low expected information gain).")
    for k, base in [("COV+T_H12_diffpen", "COV"), ("COVX+T_H12_diffpen", "COVX")]:
        bvals = np.array(cvj["results"][base]["repeat_aucs"])[:len(seeds_done)]
        dd = np.array(dp[k]) - bvals
        dps[k] = dict(aucs=dp[k], base=base, base_aucs=bvals.tolist(), deltas=dd.tolist(), delta_mean=float(dd.mean()),
                      delta_sd=float(dd.std(ddof=1)), delta_min=float(dd.min()), delta_max=float(dd.max()),
                      n_positive=int((dd > 0).sum()), auc_mean=float(np.mean(dp[k])), auc_sd=float(np.std(dp[k], ddof=1)))
        p(f"   B9 {k} (log-parsed, {len(seeds_done)}/10 seeds): AUC mean {np.mean(dp[k]):.4f} SD {np.std(dp[k], ddof=1):.4f}; "
          f"dAUC vs {base} mean {dd.mean():+.4f} SD {dd.std(ddof=1):.4f} range [{dd.min():+.4f}, {dd.max():+.4f}] "
          f"positive {int((dd > 0).sum())}/{len(dd)}")
    out["diffpen_repeats_from_log"] = dps

    # ---------------- frozen H3 rule application (deterministic, from c1x_cv.json) ----------------
    fr = {}
    for comp in ["COV+T_H12 - COV", "COVX+T_H12 - COVX"]:
        dl = cvj["deltas"][comp]
        rm = cvj["repeat_delta"][comp]["mean"]
        lo, hi = dl["boot_ci"]
        fr[comp] = dict(delta=dl["delta_oof"], ci=[lo, hi], repeat_mean=rm,
                        outcome=("SUPPORTED" if (lo > 0 and rm > 0) else "WEAKENED" if hi < 0.02 else "INCONCLUSIVE"))
    out["frozen_H3_rule_application"] = fr
    p("\n   frozen H3 discrimination rule applied to c1x_cv.json: " +
      "; ".join(f"{k}: {v['delta']:+.4f} [{v['ci'][0]:+.4f}, {v['ci'][1]:+.4f}] repeat mean {v['repeat_mean']:+.4f} -> "
                f"{v['outcome']}" for k, v in fr.items()))

    # ---------------- outputs ----------------
    out["decomposition_rows"] = ROWS
    out["runtime_s"] = time.perf_counter() - T0
    json.dump(out, open(os.path.join(cm.RES, "c1x_posthoc2_aromatic.json"), "w"), indent=1, default=float)
    cols = ["block", "subset", "variant", "feature", "adjust", "n", "n_pos", "n_cov_cols", "df", "beta_sd", "se", "lo",
            "hi", "p", "resid_sd_over_marginal_sd", "provenance"]
    with open(os.path.join(cm.RES, "c1x_aromatic_decomposition_POSTHOC.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in ROWS:
            fh.write("\t".join(f"{r[c]:.5g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")

p(f"\nposthoc2 ({MODE}) done in {time.perf_counter()-T0:.1f}s")
