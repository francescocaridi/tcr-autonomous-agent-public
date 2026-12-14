"""C2 (a): nested, fold-internal predictive evaluation of public-sequence incidence features (V4 DS8, D4).

Frozen plan: /workspace/work/statistics/c2_plan_FROZEN.md, section 5.
Outputs: results/statistics/c2_folds.tsv, c2_cv_auc.tsv, c2_cv_oof.tsv, c2_cv_summary.json,
         work/statistics/c2_cache/c2_fold_selected.npz ; log work/statistics/c2_predict.log
"""
import json
import os
import resource
import sys
import time

sys.path.insert(0, "/workspace/work/statistics")
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from c2_common import (CACHE, RES, SEED, WORK, Incidence, age_band, auc, basic, cmh_EV, covariates,
                       hla_dq_group, hyper_tables, load_meta, make_folds, make_groups, parse_hla)

LOG = open(os.path.join(WORK, "c2_predict.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


meta, summ = load_meta()
hla = parse_hla(meta)
y, grp, age, n_rows = basic(meta, summ)
N = len(y)
Xcov, cov_names = covariates(meta, summ, hla)
dq = hla_dq_group(hla)
aband = age_band(age)
groups, pairs = make_groups(meta)
fold = make_folds(y, groups, SEED)
gstr, _ = make_groups(meta, as_string=True)
fold_str = make_folds(y, gstr, SEED)
fold_r2 = make_folds(y, groups, SEED + 1)
fold_r3 = make_folds(y, groups, SEED + 2)
for i, j in pairs:
    assert fold[i] == fold[j] and fold_r2[i] == fold_r2[j] and fold_r3[i] == fold_r3[j]
p("covariates:", cov_names)
p("folds (seed 20261205): sizes", np.bincount(fold).tolist(), "T1D per fold",
  [int(y[fold == k].sum()) for k in range(5)])
p("integer-group folds identical to repertoire_id-string-group folds:", bool(np.array_equal(fold, fold_str)),
  "; n differing assignments:", int((fold != fold_str).sum()))

inc, n_rows_inc, rep_ids = Incidence.load()
assert np.array_equal(n_rows_inc, n_rows) and list(rep_ids) == [m["repertoire_id"] for m in meta]
p(f"incidence loaded: {inc.ncol:,} columns, {inc.idx.shape[0]:,} nnz; maxrss {rss():.0f} MB")

# write folds file
with open(os.path.join(RES, "c2_folds.tsv"), "w") as fh:
    fh.write("row\trepertoire_id\tlabel_positive\tstudy_group_DESCRIPTIVE_ONLY\tgroup_id\tfold_seed20261205"
             "\tfold_seed20261205_stringgroups\tfold_seed20261206\tfold_seed20261207\n")
    for i, m in enumerate(meta):
        fh.write(f"{i}\t{m['repertoire_id']}\t{m['label_positive']}\t{grp[i]}\t{groups[i]}\t{fold[i]}"
                 f"\t{fold_str[i]}\t{fold_r2[i]}\t{fold_r3[i]}\n")

THRS = [1e-3, 1e-4, 1e-5]
TNAME = {1e-3: "p1e-3", 1e-4: "p1e-4", 1e-5: "p1e-5"}
_tables = {}


def tables(Nt, Kt):
    if (Nt, Kt) not in _tables:
        _tables[(Nt, Kt)] = hyper_tables(Nt, Kt, Nt)
    return _tables[(Nt, Kt)]


def select_marginal(I, train, ylab):
    n = I.colsum(train.astype(np.int16))
    a = I.colsum((train & ylab).astype(np.int16))
    TU, TD = tables(int(train.sum()), int((train & ylab).sum()))
    elig = n >= 5
    pu = TU[n, a]
    pd = TD[n, a]
    out = {}
    for t in THRS:
        out[(TNAME[t], "up")] = np.flatnonzero(elig & (pu < t))
        out[(TNAME[t], "dn")] = np.flatnonzero(elig & (pd < t))
    return out


def select_marginal_primary(I, train, ylab):
    s = select_marginal(I, train, ylab)
    return {k: v for k, v in s.items() if k[0] == "p1e-4"}


def select_cmh(I, train, ylab, zthr=3.719):
    lg = np.log10(n_rows)
    cut = np.quantile(lg[train], [1 / 3, 2 / 3])
    strata = aband * 3 + np.digitize(lg, cut)
    E, V = cmh_EV(I, strata, ylab, include=train)
    a = I.colsum((train & ylab).astype(np.int16)).astype(np.float64)
    n = I.colsum(train.astype(np.int16))
    z = np.zeros(I.ncol)
    ok = V > 0
    z[ok] = (a[ok] - E[ok]) / np.sqrt(V[ok])
    elig = n >= 5
    return {("cmh", "up"): np.flatnonzero(elig & (z > zthr)), ("cmh", "dn"): np.flatnonzero(elig & (z < -zthr))}


DIR = {"up": 0, "dn": 1}


def nested_features(I, ylab, fld, selector, tag):
    t = time.perf_counter()
    K = int(fld.max()) + 1
    out = []
    for k in range(K):
        tr = fld != k
        te = fld == k
        inner = make_folds(ylab, groups, SEED + k + 1, subset=tr)
        ftr, fte, nsel = {}, {}, {}
        for j in range(5):
            itr = tr & (inner != j)
            iva = tr & (inner == j)
            for (v, d), cols in selector(I, itr, ylab).items():
                h = I.hits(cols)
                ftr.setdefault(v, np.zeros((N, 2)))[iva, DIR[d]] = h[iva]
                fte.setdefault(v, np.zeros((N, 2)))[te, DIR[d]] += h[te] / 5.0
                nsel.setdefault((v, d), []).append(len(cols))
        full = selector(I, tr, ylab)
        out.append(dict(tr=tr, te=te, ftr=ftr, fte=fte, nsel_inner=nsel,
                        full={k_: v_ for k_, v_ in full.items()}))
    p(f"  nested features [{tag}] done in {time.perf_counter()-t:.1f}s; maxrss {rss():.0f} MB")
    return out


def fit_pred(Xtr, ytr, Xte):
    m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=5000))
    m.fit(Xtr, ytr)
    return m.predict_proba(Xte)[:, 1]


def evaluate(nf, ylab, fld, variant, models, extra=None):
    """models: list of names among M0, M1, M2, M3, M4. Returns dict model -> OOF prediction array."""
    preds = {m: np.full(N, np.nan) for m in models}
    for k, d in enumerate(nf):
        tr, te = d["tr"], d["te"]
        S_tr = np.log1p(d["ftr"][variant][tr]) if variant else None
        S_te = np.log1p(d["fte"][variant][te]) if variant else None
        for m in models:
            if m == "M0":
                A, B = Xcov[tr], Xcov[te]
            elif m == "M1":
                A, B = S_tr, S_te
            elif m == "M2":
                A, B = np.hstack([Xcov[tr], S_tr]), np.hstack([Xcov[te], S_te])
            elif m == "M3":
                lg = np.log10(n_rows)[:, None]
                A, B = np.hstack([S_tr, lg[tr]]), np.hstack([S_te, lg[te]])
            elif m == "M4":
                P = extra[k]
                A, B = np.hstack([Xcov[tr], P[tr]]), np.hstack([Xcov[te], P[te]])
            preds[m][te] = fit_pred(A, ylab[tr], B)
    return preds


def fold_aucs(pred, ylab, fld):
    return [auc(ylab[fld == k], pred[fld == k]) for k in range(int(fld.max()) + 1)]


def publicness(I, train, ks=(5, 50)):
    ct = I.colsum(train.astype(np.int16))
    other = np.repeat(ct, I.cnt) - train[I.idx].astype(np.int16)
    cols = []
    for k in ks:
        c = np.bincount(I.idx, weights=(other >= k), minlength=N)
        f = c / n_rows
        cols.append(np.log(f / (1 - f)))
    return np.column_stack(cols)


results = {}       # name -> dict(pred, ylab, fold)
nsel_report = {}

# ---------------- primary + threshold variants (marginal Fisher selection) ----------------
p("\n[1] primary nested CV, marginal Fisher selection, thresholds 1e-3/1e-4/1e-5")
nf = nested_features(inc, y, fold, select_marginal, "marginal")
pub = []
for k in range(5):
    pub.append(publicness(inc, fold != k))
p(f"  publicness features done; maxrss {rss():.0f} MB")
for v in ["p1e-3", "p1e-4", "p1e-5"]:
    models = ["M1", "M2"] + (["M0", "M3", "M4"] if v == "p1e-4" else [])
    pr = evaluate(nf, y, fold, v, models, extra=pub)
    for m, arr in pr.items():
        name = m if (m in ("M0", "M4")) else f"{m}_{v}"
        results[name] = dict(pred=arr, ylab=y, fold=fold)
    nsel_report[v] = {f"{d}_fold{k}": dict(full=int(len(nf[k]['full'][(v, d)])),
                                           inner=nf[k]["nsel_inner"][(v, d)])
                      for k in range(5) for d in ("up", "dn")}
# OOF test features (primary) for descriptive use
oof_hits = np.full((N, 2), np.nan)
for d in nf:
    oof_hits[d["te"]] = d["fte"]["p1e-4"][d["te"]]
# recurrence of full-outer-train selections (primary threshold)
rec = {}
for dname in ("up", "dn"):
    allc = np.concatenate([nf[k]["full"][("p1e-4", dname)] for k in range(5)])
    u, c = np.unique(allc, return_counts=True)
    rec[dname] = (u, c)
    p(f"  primary {dname}: union of full-train selections {len(u)}; selected in >=3 folds {(c >= 3).sum()}; "
      f"in 5 folds {(c == 5).sum()}")
rec_more = {}
for v in ("p1e-3", "p1e-5"):
    for dname in ("up", "dn"):
        allc = np.concatenate([nf[k]["full"][(v, dname)] for k in range(5)])
        u, c = np.unique(allc, return_counts=True)
        rec_more[f"{v}_{dname}"] = dict(union=int(len(u)), ge3=int((c >= 3).sum()), all5=int((c == 5).sum()))
np.savez(os.path.join(CACHE, "c2_fold_selected.npz"), up_cols=rec["up"][0], up_nfolds=rec["up"][1],
         dn_cols=rec["dn"][0], dn_nfolds=rec["dn"][1],
         **{f"fold{k}_{d}": nf[k]["full"][("p1e-4", d)] for k in range(5) for d in ("up", "dn")})
del nf

# ---------------- CMH (age x size) conditional selection ----------------
p("\n[2] nested CV, CMH age x size-stratified selection")
nfc = nested_features(inc, y, fold, select_cmh, "cmh")
pr = evaluate(nfc, y, fold, "cmh", ["M1", "M2"])
for m, arr in pr.items():
    results[f"{m}_cmh"] = dict(pred=arr, ylab=y, fold=fold)
nsel_report["cmh"] = {f"{d}_fold{k}": dict(full=int(len(nfc[k]['full'][('cmh', d)])),
                                           inner=nfc[k]["nsel_inner"][("cmh", d)])
                      for k in range(5) for d in ("up", "dn")}
del nfc

# ---------------- thinned (size-equalised) representation ----------------
p("\n[3] nested CV on R1-thin (size-equalised by Bernoulli thinning to n_min)")
q = n_rows.min() / n_rows
thin = inc.thin(q, np.random.default_rng(SEED))
p(f"  thinned: {thin.ncol:,} columns (incidence>=5 after thinning), {thin.idx.shape[0]:,} nnz; "
  f"per-rep kept nnz median {np.median(np.bincount(thin.idx, minlength=N)):.0f}")
nft = nested_features(thin, y, fold, select_marginal_primary, "thin")
pr = evaluate(nft, y, fold, "p1e-4", ["M1", "M2", "M3"])
for m, arr in pr.items():
    results[f"{m}_thin"] = dict(pred=arr, ylab=y, fold=fold)
nsel_report["thin"] = {f"{d}_fold{k}": dict(full=int(len(nft[k]['full'][('p1e-4', d)])),
                                            inner=nft[k]["nsel_inner"][("p1e-4", d)])
                       for k in range(5) for d in ("up", "dn")}
oof_hits_thin = np.full((N, 2), np.nan)
for d in nft:
    oof_hits_thin[d["te"]] = d["fte"]["p1e-4"][d["te"]]
del nft, thin

# ---------------- negative controls: permuted labels ----------------
p("\n[4] permuted-label negative controls (full nested M1 pipeline)")
for r in (101, 102):
    yp = np.random.default_rng(SEED + r).permutation(y)
    nfp = nested_features(inc, yp, fold, select_marginal_primary, f"perm{r}")
    pr = evaluate(nfp, yp, fold, "p1e-4", ["M1"])
    results[f"M1_permlabel_{r}"] = dict(pred=pr["M1"], ylab=yp, fold=fold)
    del nfp

# ---------------- repeats with other fold seeds ----------------
p("\n[5] repeated CV with fold seeds 20261206, 20261207 (primary pipeline)")
for nm, fr in (("r2", fold_r2), ("r3", fold_r3)):
    nfr = nested_features(inc, y, fr, select_marginal_primary, nm)
    pr = evaluate(nfr, y, fr, "p1e-4", ["M0", "M1", "M2"])
    for m, arr in pr.items():
        results[f"{m}_{nm}"] = dict(pred=arr, ylab=y, fold=fr)
    del nfr

# ---------------- metrics ----------------
p("\n[6] metrics")
rng = np.random.default_rng(SEED)
B = 2000
boot_idx = [rng.integers(0, N, N) for _ in range(B)]
rows = []
summary = {}
for name, r in results.items():
    pr, yl, fr = r["pred"], r["ylab"], r["fold"]
    fa = fold_aucs(pr, yl, fr)
    pooled = auc(yl, pr)
    bs = np.array([auc(yl[ii], pr[ii]) for ii in boot_idx])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    summary[name] = dict(pooled_auc=pooled, ci95=[lo, hi], fold_aucs=fa, fold_mean=float(np.mean(fa)),
                         fold_sd=float(np.std(fa, ddof=1)))
    r["boot"] = bs
    for k, a_ in enumerate(fa):
        rows.append((name, k, a_))
    p(f"  {name:22s} pooled AUC {pooled:.3f} [{lo:.3f}, {hi:.3f}]  folds "
      + " ".join(f"{x:.3f}" for x in fa) + f"  mean {np.mean(fa):.3f} sd {np.std(fa, ddof=1):.3f}")

deltas = {}
for a_, b_ in [("M2_p1e-4", "M0"), ("M2_p1e-3", "M0"), ("M2_p1e-5", "M0"), ("M2_cmh", "M0"),
               ("M2_thin", "M0"), ("M4", "M0"), ("M3_p1e-4", "M1_p1e-4"), ("M1_thin", "M1_p1e-4"),
               ("M2_r2", "M0_r2"), ("M2_r3", "M0_r3")]:
    A, Bm = results[a_], results[b_]
    assert np.array_equal(A["fold"], Bm["fold"])
    d = auc(y, A["pred"]) - auc(y, Bm["pred"])
    bd = A["boot"] - Bm["boot"]
    lo, hi = np.nanpercentile(bd, [2.5, 97.5])
    fd = np.array(summary[a_]["fold_aucs"]) - np.array(summary[b_]["fold_aucs"])
    deltas[f"{a_} - {b_}"] = dict(delta=d, ci95=[lo, hi], fold_deltas=fd.tolist(), n_folds_positive=int((fd > 0).sum()),
                                  boot_frac_le0=float((bd <= 0).mean()))
    p(f"  delta {a_} - {b_}: {d:+.4f} [{lo:+.4f}, {hi:+.4f}] folds " + " ".join(f"{x:+.3f}" for x in fd)
      + f" (positive {int((fd > 0).sum())}/5)")

# descriptive decomposition of OOF scores (primary)
dec = {}
for name in ("M1_p1e-4", "M2_p1e-4", "M0", "M1_thin"):
    pr = results[name]["pred"]
    dd = {}
    for g in ("CTRL", "FDR", "SDR"):
        m = (grp == "T1D") | (grp == g)
        dd[f"T1D_vs_{g}"] = auc(y[m], pr[m])
    for b, lab in enumerate(["age<18", "age18-30", "age>=30"]):
        m = aband == b
        dd[lab] = auc(y[m], pr[m])
        dd[lab + "_n_T1D_NEG"] = [int(y[m].sum()), int((~y[m]).sum())]
    for g in np.unique(dq):
        m = dq == g
        dd[f"HLA_{g}"] = auc(y[m], pr[m])
        dd[f"HLA_{g}_n_T1D_NEG"] = [int(y[m].sum()), int((~y[m]).sum())]
    dec[name] = dd
    p(f"  decomposition {name}: " + ", ".join(f"{k}={v:.3f}" for k, v in dd.items() if not k.endswith("NEG")))
grad = {}
rate_up = oof_hits[:, 0] / n_rows * 1e5
rate_dn = oof_hits[:, 1] / n_rows * 1e5
for g in ("CTRL", "SDR", "FDR", "T1D"):
    m = grp == g
    grad[g] = dict(n=int(m.sum()), median_hits_up=float(np.median(oof_hits[m, 0])),
                   median_hits_dn=float(np.median(oof_hits[m, 1])),
                   median_up_per1e5=float(np.median(rate_up[m])), median_dn_per1e5=float(np.median(rate_dn[m])),
                   mean_up_per1e5=float(np.mean(rate_up[m])), mean_dn_per1e5=float(np.mean(rate_dn[m])),
                   median_up_thin=float(np.median(oof_hits_thin[m, 0])),
                   median_dn_thin=float(np.median(oof_hits_thin[m, 1])))
    p(f"  gradient {g}: {grad[g]}")

with open(os.path.join(RES, "c2_cv_auc.tsv"), "w") as fh:
    fh.write("model\tfold\tauc\n")
    for name, k, a_ in rows:
        fh.write(f"{name}\t{k}\t{a_:.5f}\n")
    for name, s in summary.items():
        fh.write(f"{name}\tpooled\t{s['pooled_auc']:.5f}\n")
cols_out = ["M0", "M1_p1e-4", "M2_p1e-4", "M3_p1e-4", "M4", "M1_cmh", "M2_cmh", "M1_thin", "M2_thin"]
with open(os.path.join(RES, "c2_cv_oof.tsv"), "w") as fh:
    fh.write("row\trepertoire_id\tlabel_positive\tstudy_group_DESCRIPTIVE_ONLY\tfold\toof_hits_up_p1e-4"
             "\toof_hits_dn_p1e-4\toof_hits_up_thin\toof_hits_dn_thin\t" + "\t".join(f"pred_{c}" for c in cols_out) + "\n")
    for i in range(N):
        fh.write(f"{i}\t{meta[i]['repertoire_id']}\t{y[i]}\t{grp[i]}\t{fold[i]}\t{oof_hits[i,0]:.2f}\t{oof_hits[i,1]:.2f}"
                 f"\t{oof_hits_thin[i,0]:.2f}\t{oof_hits_thin[i,1]:.2f}\t"
                 + "\t".join(f"{results[c]['pred'][i]:.5f}" for c in cols_out) + "\n")
with open(os.path.join(RES, "c2_cv_summary.json"), "w") as fh:
    json.dump(dict(summary=summary, deltas=deltas, decomposition=dec, gradient=grad, n_selected=nsel_report,
                   recurrence_primary={d: dict(union=int(len(rec[d][0])), ge3=int((rec[d][1] >= 3).sum()),
                                               all5=int((rec[d][1] == 5).sum())) for d in rec},
                   recurrence_other=rec_more,
                   folds_identical_string_groups=bool(np.array_equal(fold, fold_str)),
                   covariates=cov_names, runtime_s=time.perf_counter() - T0, peak_rss_mb=rss()),
              fh, indent=1, default=float)
p(f"\nDONE total {time.perf_counter()-T0:.1f}s peak RSS {rss():.0f} MB")
