"""C5-3 descriptive characterisation of the within-cell aromatic axis d (D20).

Pre-specification: /workspace/work/statistics/c5ax_prespec.md (written 2026-12-06T01:56:20Z, before this script ran).
Outputs: /workspace/results/statistics/c5ax_results.json, log /workspace/work/statistics/c5ax_run.log.
EXPLORATORY; at least the sixth look at d; not a re-test of the T1D aromatic association.
Study group is used descriptively only (exposure of a descriptive regression in (c)); never as a label predictor.
"""
import json
import resource
import sys
import time

import numpy as np
from scipy import stats

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

T0 = time.time()
RES = "/workspace/results/statistics"
LOGF = open("/workspace/work/statistics/c5ax_run.log", "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOGF.write(s + "\n")
    LOGF.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


SEED = 20261205
D = cm.load_all()
N, y, grp, age = D["N"], D["y"].astype(float), D["grp"], D["age"]
dec = cm.read_tsv(f"{RES}/c4_repertoire_decomp.tsv")
assert [r["repertoire_id"] for r in dec] == D["ids"]
s_f = json.load(open(f"{RES}/c4_summary.json"))["s_f"]
assert abs(s_f - 0.004531210496358282) < 1e-15
d = np.array([float(r["d_primary"]) for r in dec]) / s_f
d_ds = np.array([float(r["d_DS_core"]) for r in dec]) / s_f
assert np.isfinite(d).all() and np.isfinite(d_ds).all()
Z = D["HLA"]  # M2 block, 21 columns
ZN = D["HLA_names"]
p(f"loaded N={N} pos={int(y.sum())} s_f={s_f:.6g}; M2 block {Z.shape}; maxRSS {rss():.0f} MB")

# ---------------- compact HLA markers (c1x conventions; no imputation)
loci = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
hla = [{L: cm.parse_hla(m[L]) for L in loci} for m in D["meta"]]
CMP = [("DQ8", "DQB1_0302"), ("DQ2.5", "DQB1_0201"), ("DR3/DR4", "DR3_DR4"), ("DQB1*06:02", "DQB1_0602")]
car, und = {}, {}
for lab, key in CMP:
    st = [cm.HLA_MARKERS[key](h) for h in hla]
    car[lab] = np.array([s is True for s in st], float)
    und[lab] = np.array([s is None for s in st], float)
    assert np.array_equal(car[lab], Z[:, ZN.index("HLA_" + key)])  # same as M2 carrier column
CC = np.all(np.column_stack([und[lab] == 0 for lab, _ in CMP]), axis=1)
ZC = np.column_stack([car[lab] for lab, _ in CMP])
ZC_mi = np.column_stack([car[lab] for lab, _ in CMP] + [und[lab] for lab, _ in CMP])
NEG, POS = np.flatnonzero(y == 0), np.flatnonzero(y == 1)
OUT = dict(prespec="work/statistics/c5ax_prespec.md (2026-12-06T01:56:20Z)", s_f=s_f,
           status="EXPLORATORY descriptive axis characterisation; >= sixth look at d; not a T1D re-test")


def ols_full(yv, X):
    """Same as c1x_common.ols_hc3 but also returns the HC3 covariance and fitted coefficients in X's column order."""
    keep = [0] + [k for k in range(1, X.shape[1]) if np.ptp(X[:, k]) > 0]
    Xk = X[:, keep]
    XtXi = np.linalg.pinv(Xk.T @ Xk)
    b = XtXi @ Xk.T @ yv
    e = yv - Xk @ b
    h = np.einsum("ij,jk,ik->i", Xk, XtXi, Xk)
    w = e ** 2 / np.clip(1 - h, 1e-8, None) ** 2
    V = XtXi @ (Xk.T * w) @ Xk @ XtXi
    df = len(yv) - np.linalg.matrix_rank(Xk)
    bf = np.zeros(X.shape[1])
    bf[keep] = b
    Vf = np.zeros((X.shape[1], X.shape[1]))
    Vf[np.ix_(keep, keep)] = V
    return bf, Vf, df, keep, np.linalg.matrix_rank(Xk) < len(keep)


def coef(bf, Vf, df, j):
    se = np.sqrt(Vf[j, j])
    tq = stats.t.ppf(0.975, df)
    pv = 2 * stats.t.sf(abs(bf[j] / se), df) if se > 0 else np.nan
    return dict(beta=float(bf[j]), se=float(se), lo=float(bf[j] - tq * se), hi=float(bf[j] + tq * se), p=float(pv))


def lincomb(bf, Vf, df, c):
    est = float(c @ bf)
    se = float(np.sqrt(c @ Vf @ c))
    tq = stats.t.ppf(0.975, df)
    return dict(beta=est, se=se, lo=est - tq * se, hi=est + tq * se, p=float(2 * stats.t.sf(abs(est / se), df)))


def wald(bf, Vf, df, idx):
    b = bf[idx]
    V = Vf[np.ix_(idx, idx)]
    q = len(idx)
    F = float(b @ np.linalg.pinv(V) @ b / q)
    return dict(F=F, df1=q, df2=int(df), p=float(stats.f.sf(F, q, df)))


def m1like(idx, age_only=False):
    A = cm.rcs_basis(age[idx], cm.age_knots(age[idx]))
    if age_only:
        return A
    return np.column_stack([A, D["sexF"][idx], D["sexNA"][idx], D["log_nrows"][idx], D["log_templates"][idx],
                            D["batch"][idx]])


def fmt(r):
    return f"{r['beta']:+.3f} [{r['lo']:+.3f}, {r['hi']:+.3f}] p={r['p']:.3g}"


# sanity check vs c1x_common.ols_hc3
Xchk = np.column_stack([np.ones(N), y, m1like(np.arange(N)), Z])
b1, se1, df1, k1 = cm.ols_hc3(d, Xchk)
bf, Vf, dfx, kx, _ = ols_full(d, Xchk)
assert np.allclose(bf[k1], b1) and np.allclose(np.sqrt(np.diag(Vf))[k1], se1) and dfx == df1
p(f"ols_full matches c1x ols_hc3; reproduced cycle-4 M2 beta_d = {bf[1]:+.4f} (expected +0.178)")

# ---------------- descriptives
desc = {}
for g in ["CTRL", "SDR", "FDR", "T1D"]:
    ii = np.flatnonzero(grp == g)
    desc[g] = dict(n=int(len(ii)), age_q=[float(x) for x in np.percentile(age[ii], [5, 25, 50, 75, 95])],
                   d_mean=float(d[ii].mean()), d_sd=float(d[ii].std(ddof=1)),
                   carriage={lab: [int(car[lab][ii].sum()), int((und[lab][ii] == 0).sum()),
                                   float(car[lab][ii][und[lab][ii] == 0].mean())] for lab, _ in CMP},
                   n_cc=int(CC[ii].sum()))
for nm, ii in [("NEG", NEG), ("T1D_label", POS)]:
    desc[nm] = dict(n=int(len(ii)), age_q=[float(x) for x in np.percentile(age[ii], [5, 25, 50, 75, 95])],
                    d_mean=float(d[ii].mean()), d_sd=float(d[ii].std(ddof=1)), n_cc=int(CC[ii].sum()),
                    carriage={lab: [int(car[lab][ii].sum()), int((und[lab][ii] == 0).sum()),
                                    float(car[lab][ii][und[lab][ii] == 0].mean())] for lab, _ in CMP})
OUT["descriptives"] = desc
p("\nDESCRIPTIVES (n; age 5/25/50/75/95 pct; mean d/s_f; carriage carriers/determined = frac)")
for g, v in desc.items():
    p(f"  {g:9s} n={v['n']:3d} ncc={v['n_cc']:3d} age {['%.1f' % a for a in v['age_q']]} d={v['d_mean']:+.3f} "
      f"(SD {v['d_sd']:.3f}) " + "; ".join(f"{k} {c[0]}/{c[1]}={c[2]:.3f}" for k, c in v["carriage"].items()))
p(f"  SD(d/s_f) overall = {d.std(ddof=1):.3f}")

# ================= (a) A1: HLA and d among NEG
p("\n(a) A1: NEG only, complete case on compact markers: d/s_f ~ M1-like + DQ8 + DQ2.5 + DR3/DR4 + DQB1*06:02")
A1 = {}


def a1_fit(idx, outcome, Zx, age_only=False, label=""):
    X = np.column_stack([np.ones(len(idx)), m1like(idx, age_only), Zx[idx]])
    bf, Vf, df, keep, rd = ols_full(outcome[idx], X)
    j0 = X.shape[1] - Zx.shape[1]
    res = dict(n=int(len(idx)), df=int(df), rank_deficient=bool(rd))
    for k, (lab, _) in enumerate(CMP):
        r = coef(bf, Vf, df, j0 + k)
        r["MDE80"] = 2.80 * r["se"]
        r["n_carriers"] = int(Zx[idx, k].sum())
        res[lab] = r
    res["joint_wald"] = wald(bf, Vf, df, list(range(j0, j0 + 4)))
    p(f"  {label} n={len(idx)}: joint F={res['joint_wald']['F']:.3f} p={res['joint_wald']['p']:.3g}; "
      + "; ".join(f"{lab} (n_car={res[lab]['n_carriers']}) {fmt(res[lab])} MDE80={res[lab]['MDE80']:.3f}"
                  for lab, _ in CMP))
    return res


negcc = np.flatnonzero((y == 0) & CC)
A1["primary"] = a1_fit(negcc, d, ZC, label="PRIMARY")
hp = cm.holm([A1["primary"][lab]["p"] for lab, _ in CMP])
for k, (lab, _) in enumerate(CMP):
    A1["primary"][lab]["p_holm4"] = float(hp[k])
p("  Holm over 4 markers: " + ", ".join(f"{lab} {hp[k]:.3g}" for k, (lab, _) in enumerate(CMP)))
A1["sens_age_only"] = a1_fit(negcc, d, ZC, age_only=True, label="sens(i) age RCS only")
A1["sens_missing_indicator"] = a1_fit(NEG, d, ZC_mi, label="sens(ii) missing-indicator, all NEG")
A1["sens_d_DS_core"] = a1_fit(negcc, d_ds, ZC, label="sens(iii) outcome d_DS_core")
one = {}
for k, (lab, _) in enumerate(CMP):
    ii = np.flatnonzero((y == 0) & (und[lab] == 0))
    X = np.column_stack([np.ones(len(ii)), m1like(ii), car[lab][ii]])
    bf, Vf, df, _, _ = ols_full(d[ii], X)
    one[lab] = dict(n=int(len(ii)), **coef(bf, Vf, df, X.shape[1] - 1))
p("  sens(iv) one marker at a time (+M1-like): " + "; ".join(f"{lab} n={v['n']} {fmt(v)}" for lab, v in one.items()))
A1["sens_one_at_a_time"] = one

# label-HLA association (direction check; label x metadata only)
dirc = {}
for k, (lab, _) in enumerate(CMP):
    ii = np.flatnonzero(und[lab] == 0)
    dirc[lab] = dict(T1D=float(car[lab][ii][y[ii] == 1].mean()), NEG=float(car[lab][ii][y[ii] == 0].mean()))
    dirc[lab]["T1D_minus_NEG"] = dirc[lab]["T1D"] - dirc[lab]["NEG"]
A1["label_hla_direction"] = dirc
p("  carriage T1D vs NEG (determined only): " + "; ".join(f"{lab} {v['T1D']:.3f} vs {v['NEG']:.3f}" for lab, v in dirc.items()))
OUT["A1"] = A1

# ================= (a) A2: attenuation accounting
p("\n(a) A2: exact OVB identity beta_M1 - beta_M2 = sum delta_k gamma_k (M2 block, 21 columns)")


def lsq(yv, X):
    return np.linalg.pinv(X) @ yv


def a2_point(idx, Zx):
    """Return dict of A_obs, A_NEG, A_T1D, betas, deltas, gammas for rows idx (may contain duplicates)."""
    yy, dd, Zi = y[idx], d[idx], Zx[idx]
    M1 = m1like(idx)
    Xa = np.column_stack([np.ones(len(idx)), yy, M1])
    bM1 = lsq(dd, Xa)[1]
    Xb = np.column_stack([Xa, Zi])
    gb = lsq(dd, Xb)
    bM2 = gb[1]
    gM2 = gb[Xa.shape[1]:]
    delta = (np.linalg.pinv(Xa) @ Zi)[1]
    out = dict(bM1=bM1, bM2=bM2, A_obs=bM1 - bM2, delta=delta, g_pooled=gM2, A_pooled=float(delta @ gM2))
    for nm, lv in [("NEG", 0), ("T1D", 1)]:
        jj = np.flatnonzero(yy == lv)
        Zs = Zi[jj]
        const = np.ptp(Zs, axis=0) == 0
        Xs = np.column_stack([np.ones(len(jj)), m1like(idx[jj]), Zs[:, ~const]])
        gs = np.zeros(Zx.shape[1])
        gs[~const] = lsq(dd[jj], Xs)[Xs.shape[1] - (~const).sum():]
        out["g_" + nm] = gs
        out["A_" + nm] = float(delta @ gs)
        out["const_" + nm] = [int(c) for c in np.flatnonzero(const)]
    return out


ALL = np.arange(N)
pt = a2_point(ALL, Z)
assert abs(pt["A_obs"] - pt["A_pooled"]) < 1e-8, (pt["A_obs"], pt["A_pooled"])
p(f"  beta_M1 {pt['bM1']:+.4f}  beta_M2 {pt['bM2']:+.4f}  A_obs {pt['A_obs']:+.4f}; identity check "
  f"sum delta*gamma_pooled = {pt['A_pooled']:+.4f} (|diff| {abs(pt['A_obs']-pt['A_pooled']):.1e})")
p(f"  A_NEG = {pt['A_NEG']:+.4f} (R = {pt['A_NEG']/pt['A_obs']:+.3f}); A_T1D = {pt['A_T1D']:+.4f} "
  f"(R_T1D = {pt['A_T1D']/pt['A_obs']:+.3f}); columns constant within NEG: {[ZN[c] for c in pt['const_NEG']]}; "
  f"within T1D: {[ZN[c] for c in pt['const_T1D']]}")
# per-marker contributions
mk = {}
for k, nm in enumerate(ZN):
    key = nm.replace("HLAundet_", "").replace("HLA_", "")
    mk.setdefault(key, []).append(k)
contrib = {}
for key, ks in mk.items():
    contrib[key] = dict(delta_carrier=float(pt["delta"][ks[0]]),
                        **{f"contrib_{v}": float(sum(pt["delta"][k] * pt["g_" + v][k] for k in ks))
                           for v in ["pooled", "NEG", "T1D"]},
                        **{f"gamma_carrier_{v}": float(pt["g_" + v][ks[0]]) for v in ["pooled", "NEG", "T1D"]})
p("  per-marker (carrier+undetermined cols): marker: delta_car | gamma_car pooled/NEG/T1D | contrib pooled/NEG/T1D")
for key, v in sorted(contrib.items(), key=lambda kv: -abs(kv[1]["contrib_pooled"])):
    p(f"    {key:12s} {v['delta_carrier']:+.3f} | {v['gamma_carrier_pooled']:+.3f} {v['gamma_carrier_NEG']:+.3f} "
      f"{v['gamma_carrier_T1D']:+.3f} | {v['contrib_pooled']:+.4f} {v['contrib_NEG']:+.4f} {v['contrib_T1D']:+.4f}")

# compact version (complete case on compact markers)
ccx = np.flatnonzero(CC)
ptc = a2_point(ccx, ZC)
assert abs(ptc["A_obs"] - ptc["A_pooled"]) < 1e-8
p(f"  COMPACT (complete case n={len(ccx)}): beta_M1 {ptc['bM1']:+.4f} beta_M1+4 {ptc['bM2']:+.4f} A_obs_c "
  f"{ptc['A_obs']:+.4f}; A_NEG_c {ptc['A_NEG']:+.4f} (R {ptc['A_NEG']/ptc['A_obs']:+.3f}); A_T1D_c "
  f"{ptc['A_T1D']:+.4f}")
p("    compact deltas " + ", ".join(f"{lab} {ptc['delta'][k]:+.3f}" for k, (lab, _) in enumerate(CMP))
  + " | gamma NEG " + ", ".join(f"{ptc['g_NEG'][k]:+.3f}" for k in range(4))
  + " | gamma pooled " + ", ".join(f"{ptc['g_pooled'][k]:+.3f}" for k in range(4)))

# bootstrap: stratified by label, relatedness groups kept together
gid = D["groups"]
units = {}
for i in range(N):
    units.setdefault(gid[i], []).append(i)
ulist = list(units.values())
# stratum = label pattern of the unit; a relatedness pair spanning both labels forms its own 'mixed' stratum
ulab = np.array(["|".join(str(int(v)) for v in sorted(set(y[u]))) for u in ulist])
p(f"  bootstrap units {len(ulist)}; strata " + ", ".join(f"{s}:{int((ulab == s).sum())}" for s in sorted(set(ulab))))
rng = np.random.default_rng(SEED + 5300)
B = 2000
bs = {k: [] for k in ["A_obs", "A_NEG", "A_T1D", "R", "R_T1D", "Ac_obs", "Ac_NEG", "Rc", "bM1", "bM2"]}
t1 = time.time()
for b in range(B):
    idx = []
    for lv in sorted(set(ulab)):
        pool = np.flatnonzero(ulab == lv)
        for u in rng.choice(pool, size=len(pool), replace=True):
            idx.extend(ulist[u])
    idx = np.array(idx)
    q = a2_point(idx, Z)
    bs["A_obs"].append(q["A_obs"]); bs["A_NEG"].append(q["A_NEG"]); bs["A_T1D"].append(q["A_T1D"])
    bs["R"].append(q["A_NEG"] / q["A_obs"]); bs["R_T1D"].append(q["A_T1D"] / q["A_obs"])
    bs["bM1"].append(q["bM1"]); bs["bM2"].append(q["bM2"])
    ic = idx[CC[idx]]
    qc = a2_point(ic, ZC)
    bs["Ac_obs"].append(qc["A_obs"]); bs["Ac_NEG"].append(qc["A_NEG"]); bs["Rc"].append(qc["A_NEG"] / qc["A_obs"])
    if b == 49:
        p(f"  bootstrap timing: 50 reps in {time.time()-t1:.1f}s")
ci = {k: [float(x) for x in np.percentile(np.array(v), [2.5, 97.5])] for k, v in bs.items()}
dfr = np.array(bs["A_obs"]) - np.array(bs["A_NEG"])
ci["A_obs_minus_A_NEG"] = [float(x) for x in np.percentile(dfr, [2.5, 97.5])]
p(f"  bootstrap (B={B}, seed {SEED+5300}) 95% CIs: " + "; ".join(f"{k} [{v[0]:+.3f}, {v[1]:+.3f}]" for k, v in ci.items()))
p(f"  bootstrap frac(A_obs <= 0) = {np.mean(np.array(bs['A_obs']) <= 0):.4f}; frac(A_NEG <= 0) = "
  f"{np.mean(np.array(bs['A_NEG']) <= 0):.4f}")
R = pt["A_NEG"] / pt["A_obs"]
if R >= 0.5 and ci["R"][0] > 0:
    readA2 = "accounts for most"
elif ci["R"][1] < 0.5:
    readA2 = "accounts for little"
else:
    readA2 = "indeterminate"
p(f"  READING (pre-specified) A2: R = {R:+.3f} [{ci['R'][0]:+.3f}, {ci['R'][1]:+.3f}] -> {readA2}")


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


OUT["A2"] = dict(point={k: v for k, v in pt.items()}, names=ZN, contrib=contrib, compact=ptc, bootstrap_ci=ci,
                 B=B, seed=SEED + 5300, R=R, reading=readA2)

# ================= (b) d-age slope by label
p("\n(b) B1: d/s_f ~ label + age10 + label x age10 + sex + sexNA + log_nrows + log_templates + batch")
oth = np.column_stack([D["sexF"], D["sexNA"], D["log_nrows"], D["log_templates"], D["batch"]])
a10 = age / 10


def b1_fit(idx, extra=None, label=""):
    cols = [np.ones(len(idx)), y[idx], a10[idx], y[idx] * a10[idx], oth[idx]]
    if extra is not None:
        cols.append(extra[idx])
    X = np.column_stack(cols)
    bf, Vf, df, _, _ = ols_full(d[idx], X)
    c_neg = np.zeros(X.shape[1]); c_neg[2] = 1
    c_pos = np.zeros(X.shape[1]); c_pos[2] = 1; c_pos[3] = 1
    r = dict(n=int(len(idx)), slope_NEG=lincomb(bf, Vf, df, c_neg), slope_T1D=lincomb(bf, Vf, df, c_pos),
             diff=coef(bf, Vf, df, 3))
    p(f"  {label} n={len(idx)}: slope NEG {fmt(r['slope_NEG'])}; slope T1D {fmt(r['slope_T1D'])}; "
      f"diff {fmt(r['diff'])}")
    return r


B1 = {"primary": b1_fit(ALL, label="PRIMARY")}
B1["sens_plus_M2_HLA"] = b1_fit(ALL, extra=Z, label="sens(i) + M2 HLA block")
lo_s = max(np.percentile(age[NEG], 5), np.percentile(age[POS], 5))
hi_s = min(np.percentile(age[NEG], 95), np.percentile(age[POS], 95))
sup = np.flatnonzero((age >= lo_s) & (age <= hi_s))
B1["sens_common_support"] = b1_fit(sup, label=f"sens(ii) common support [{lo_s:.1f}, {hi_s:.1f}]")
B1["sens_common_support"]["range"] = [float(lo_s), float(hi_s)]
pr = B1["primary"]
half = 0.5 * abs(pr["slope_NEG"]["beta"])
if pr["diff"]["lo"] > -half and pr["diff"]["hi"] < half:
    readB = "similar"
elif pr["diff"]["lo"] > 0 or pr["diff"]["hi"] < 0:
    readB = "different"
else:
    readB = "indeterminate (compatible with similar and with a difference)"
p(f"  READING (pre-specified) B1: diff CI [{pr['diff']['lo']:+.3f}, {pr['diff']['hi']:+.3f}] vs +/-0.5|slope_NEG| = "
  f"+/-{half:.3f} -> {readB}")
B1["reading"] = readB
# nonlinearity
kn = cm.age_knots(age)
RC = cm.rcs_basis(age, kn)
X = np.column_stack([np.ones(N), y, RC, y[:, None] * RC, oth])
bf, Vf, df, _, _ = ols_full(d, X)
jI = list(range(2 + RC.shape[1], 2 + 2 * RC.shape[1]))
B1["nonlin_interaction_wald"] = wald(bf, Vf, df, jI)
p(f"  sens(iii) label x RCS(age) joint Wald (pooled knots): F={B1['nonlin_interaction_wald']['F']:.3f} "
  f"df=({B1['nonlin_interaction_wald']['df1']},{df}) p={B1['nonlin_interaction_wald']['p']:.3g}")
pred = {}
grid = np.array([5, 10, 15, 20, 30, 40, 50], float)
for nm, ii in [("NEG", NEG), ("T1D", POS)]:
    kk = cm.age_knots(age[ii])
    X = np.column_stack([np.ones(len(ii)), cm.rcs_basis(age[ii], kk), oth[ii]])
    bf, Vf, df, _, _ = ols_full(d[ii], X)
    lo5, hi95 = np.percentile(age[ii], [5, 95])
    Xg = np.column_stack([np.ones(len(grid)), cm.rcs_basis(grid, kk), np.tile(oth.mean(0), (len(grid), 1))])
    vals = Xg @ bf
    ses = np.sqrt(np.einsum("ij,jk,ik->i", Xg, Vf, Xg))
    pred[nm] = {f"{int(a)}": (dict(fit=float(v), se=float(s)) if lo5 <= a <= hi95 else "outside 5-95 pct")
                for a, v, s in zip(grid, vals, ses)}
    p(f"  fitted d/s_f by age ({nm}, support {lo5:.1f}-{hi95:.1f}): "
      + ", ".join(f"{int(a)}: {v:+.3f}" + ("" if lo5 <= a <= hi95 else "*") for a, v in zip(grid, vals))
      + "  (* outside support)")
B1["fitted_by_age"] = pred
OUT["B1"] = B1

# ================= (c) FDR position
p("\n(c) C1: d/s_f ~ FDR + SDR + T1D (CTRL ref) + M1-like  [study group used DESCRIPTIVELY only]")
G = np.column_stack([(grp == g).astype(float) for g in ["FDR", "SDR", "T1D"]])
assert np.array_equal(G[:, 2], y)


def c1_fit(idx, adj, label=""):
    X = np.column_stack([np.ones(len(idx)), G[idx], adj])
    bf, Vf, df, _, _ = ols_full(d[idx], X)
    c_fc = np.zeros(X.shape[1]); c_fc[1] = 1
    c_tf = np.zeros(X.shape[1]); c_tf[3] = 1; c_tf[1] = -1
    c_tc = np.zeros(X.shape[1]); c_tc[3] = 1
    c_sc = np.zeros(X.shape[1]); c_sc[2] = 1
    r = dict(n=int(len(idx)), FDR_minus_CTRL=lincomb(bf, Vf, df, c_fc), T1D_minus_FDR=lincomb(bf, Vf, df, c_tf),
             T1D_minus_CTRL=lincomb(bf, Vf, df, c_tc), SDR_minus_CTRL=lincomb(bf, Vf, df, c_sc))
    r["rho"] = r["FDR_minus_CTRL"]["beta"] / r["T1D_minus_CTRL"]["beta"]
    p(f"  {label}: FDR-CTRL {fmt(r['FDR_minus_CTRL'])}; T1D-FDR {fmt(r['T1D_minus_FDR'])}; T1D-CTRL "
      f"{fmt(r['T1D_minus_CTRL'])}; SDR-CTRL {fmt(r['SDR_minus_CTRL'])}; rho {r['rho']:+.3f}")
    return r


C1 = {"primary": c1_fit(ALL, m1like(ALL), "PRIMARY (M1-like)")}
C1["sens_plus_M2_HLA"] = c1_fit(ALL, np.column_stack([m1like(ALL), Z]), "sens(i) M1-like + M2 HLA block")
C1["sens_age_only"] = c1_fit(ALL, m1like(ALL, age_only=True), "sens(ii) age RCS only")
# bootstrap rho, stratified by study group, relatedness groups kept together
ugrp = np.array(["|".join(sorted(set(grp[u]))) for u in ulist])
p(f"  rho bootstrap strata " + ", ".join(f"{s}:{int((ugrp == s).sum())}" for s in sorted(set(ugrp))))
rng2 = np.random.default_rng(SEED + 5301)
rhos, rhos_h = [], []
for b in range(B):
    idx = []
    for g in sorted(set(ugrp)):
        pool = np.flatnonzero(ugrp == g)
        for u in rng2.choice(pool, size=len(pool), replace=True):
            idx.extend(ulist[u])
    idx = np.array(idx)
    for adj, store in [(m1like(idx), rhos), (np.column_stack([m1like(idx), Z[idx]]), rhos_h)]:
        X = np.column_stack([np.ones(len(idx)), G[idx], adj])
        bb = lsq(d[idx], X)
        store.append(bb[1] / bb[3])
C1["rho_boot_ci"] = [float(x) for x in np.percentile(rhos, [2.5, 97.5])]
C1["rho_boot_ci_plus_HLA"] = [float(x) for x in np.percentile(rhos_h, [2.5, 97.5])]
p(f"  rho bootstrap 95% CI (B={B}, seed {SEED+5301}): M1-like [{C1['rho_boot_ci'][0]:+.3f}, "
  f"{C1['rho_boot_ci'][1]:+.3f}]; +HLA [{C1['rho_boot_ci_plus_HLA'][0]:+.3f}, {C1['rho_boot_ci_plus_HLA'][1]:+.3f}]")
OUT["C1"] = C1

# ================= multiplicity (primary family, Holm over 4)
pp = [A1["primary"]["joint_wald"]["p"], B1["primary"]["diff"]["p"], C1["primary"]["FDR_minus_CTRL"]["p"],
      C1["primary"]["T1D_minus_FDR"]["p"]]
hh = cm.holm(pp)
names = ["A1_joint_wald", "B1_slope_diff", "C1_FDR_minus_CTRL", "C1_T1D_minus_FDR"]
OUT["primary_family_holm"] = {n: dict(p=float(a), p_holm=float(b)) for n, a, b in zip(names, pp, hh)}
p("\nPRIMARY FAMILY (Holm over 4): " + "; ".join(f"{n} p={a:.3g} holm={b:.3g}" for n, a, b in zip(names, pp, hh)))
readA1 = "detectable" if hh[0] < 0.05 else "not detectable (not evidence of absence)"
fc, tf = C1["primary"]["FDR_minus_CTRL"], C1["primary"]["T1D_minus_FDR"]
if fc["beta"] > 0 and tf["beta"] > 0 and hh[2] < 0.05 and hh[3] < 0.05 and fc["lo"] > 0 and tf["lo"] > 0:
    readC = "intermediate (supported)"
elif fc["beta"] > 0 and tf["beta"] > 0:
    readC = "point-ordered CTRL < FDR < T1D, not resolved"
else:
    readC = ("not intermediate: " + ("FDR <= CTRL" if fc["beta"] <= 0 else "FDR >= T1D"))
p(f"READINGS: A1 HLA shift among NEG: {readA1}; A2: {readA2}; B1: {readB}; C1: {readC}")
OUT["readings"] = dict(A1=readA1, A2=readA2, B1=readB, C1=readC)
OUT["runtime_s"] = time.time() - T0
OUT["maxRSS_MB"] = rss()
json.dump(clean(OUT), open(f"{RES}/c5ax_results.json", "w"), indent=1)
p(f"done in {time.time()-T0:.1f}s; maxRSS {rss():.0f} MB")
