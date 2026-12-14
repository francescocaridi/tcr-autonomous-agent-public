"""C4 analysis: germline-matched (V x J x length) decomposition of the central-CDR3b aromatic shift.

V4 DS8, delegation D9, cycle 4, Statistics. Implements /workspace/work/statistics/c4_plan_FROZEN.md
(frozen 2026-12-05T09:42:46Z). EXPLORATORY follow-up of a finding selected on the same data (cycle-1 F1
aromatic_frac_central), not independent confirmation.

Modes:
  labelfree : builds every decomposition and runs all verification checks; prints SDs, dropped mass, timing, RSS
              and the label-free R^2. Computes NO label statistic.
  full      : labelfree content + all label analyses of the frozen plan; writes the c4_* outputs.
Reference compositions use no labels. study_group_description is used only to define subsets.

r1 (delegation D10, 2026-12-05): verbatim copy of c4_analysis.py (D9, never run in full mode) with ONLY these changes,
documented in work/statistics/c4_addendum_PRE_FULL.md (written before any real-label cycle-4 statistic):
  (a) log file name c4_analysis_r1_{mode}.log;
  (b) ADDENDUM A1 block (POST-FREEZE fixed-weight / direct-standardisation sensitivity; descriptive) after X3;
  (c) OUT["script"] records this file; (d) two label-free columns (d_DS_core, d_DS_support) appended to
      c4_repertoire_decomp.tsv.
No change to the frozen primary endpoint, covariates, categories, secondary family, sensitivities or X1-X4.
"""
import json
import os
import resource
import sys
import time
import warnings

import numpy as np
from scipy import sparse, stats

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
MODE = sys.argv[1] if len(sys.argv) > 1 else "labelfree"
assert MODE in ("labelfree", "full")
assert os.path.exists(os.path.join(cm.WORK, "c4_plan_FROZEN.md")), "frozen plan missing"
LOG = open(os.path.join(cm.WORK, f"c4_analysis_r1_{MODE}.log"), "w")  # r1 change (a)
T0 = time.perf_counter()
SEED = 20261205
THR = 20


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


# ------------------------------------------------------------------ load
D = cm.load_all()
N, ids = D["N"], D["ids"]
z1 = np.load(os.path.join(cm.CACHE, "c1x_features_full.npz"))
z4 = np.load(os.path.join(cm.WORK, "c4_cache", "c4_cells_full.npz"))
assert list(z4["ids"]) == ids
VVOC, JVOC, DVOC = list(z4["vvoc"]), list(z4["jvoc"]), list(z4["dvoc"])
NL, ND = int(z4["NL"]), int(z4["ND"])
nV, nJ = len(VVOC), len(JVOC)
NVJL = nV * nJ * NL
rep = z4["rep"].astype(np.int32)
keys = z4["keys"].astype(np.int64)
recs = z4["recs"]  # (nnz, 7) int32: n, M, F, W, Y, ILV, G
COL = {"n": 0, "M": 1, "F": 2, "W": 3, "Y": 4, "ILV": 5, "G": 6}
CLASSES = ["AROM", "F", "W", "Y", "ILV", "G"]
fdu_pl = z4["frac_d_unknown"]
p(f"loaded: nnz {len(keys)}; V {nV}, J {nJ}, D {DVOC}; maxRSS {rss():.0f} MB")

aa = list(z1["aa"])
cen = z1["aa_cen_u"].astype(float)
cfrac = cen / cen.sum(1, keepdims=True)
cyc1 = {"AROM": cfrac[:, aa.index("F")] + cfrac[:, aa.index("W")] + cfrac[:, aa.index("Y")],
        "F": cfrac[:, aa.index("F")], "W": cfrac[:, aa.index("W")], "Y": cfrac[:, aa.index("Y")],
        "ILV": cfrac[:, aa.index("I")] + cfrac[:, aa.index("L")] + cfrac[:, aa.index("V")],
        "G": cfrac[:, aa.index("G")]}
assert np.allclose(cyc1["AROM"], D["H1_scalar"]["aromatic_frac_central"])
SD = {c: float(np.std(v, ddof=1)) for c, v in cyc1.items()}
s_f = SD["AROM"]
p(f"cycle-1 SDs (ddof=1): " + ", ".join(f"{c} {v:.5f}" for c, v in SD.items()))

vv = keys // (ND * NL * nJ)
jj = (keys // (ND * NL)) % nJ
LL = (keys // ND) % NL


def unresolved_v(s):
    if s == "unknown" or s == "TCRBVA":
        return True
    core = s[len("TCRBV"):]
    return s.startswith("TCRBV") and not s.startswith("TCRBVA") and "-" not in core and "/" not in core


UNRES_V = np.array([unresolved_v(s) for s in VVOC])
UNRES_J = np.array([s == "TCRBJ02" for s in JVOC])
p("unresolved V contexts (SENS8): " + ", ".join(s for s, u in zip(VVOC, UNRES_V) if u))
MASK_GENE = ~UNRES_V[vv] & ~UNRES_J[jj]


def cell_ids(spec):
    return {"VJLD": (keys, nV * nJ * NL * ND), "VJL": (keys // ND, NVJL), "VJ": (keys // (ND * NL), nV * nJ),
            "V": (vv, nV), "J": (jj, nJ), "L": (LL, NL), "VL": (vv * NL + LL, nV * NL),
            "JL": (jj * NL + LL, nJ * NL)}[spec]


_AGG = {}


def aggregate(spec, mask=None):
    ck = (spec, mask is not None)
    if ck in _AGG:
        return _AGG[ck]
    cid, ncell = cell_ids(spec)
    r, vals = rep, recs
    if mask is not None:
        cid, r, vals = cid[mask], rep[mask], recs[mask]
    pair = r.astype(np.int64) * ncell + cid
    if np.all(pair[1:] >= pair[:-1]):
        b = np.r_[0, np.flatnonzero(pair[1:] != pair[:-1]) + 1]
        agg = np.add.reduceat(vals.astype(np.int64), b, axis=0)
        up = pair[b]
    else:
        up, inv = np.unique(pair, return_inverse=True)
        agg = np.column_stack([np.bincount(inv, weights=vals[:, k], minlength=len(up))
                               for k in range(vals.shape[1])]).round().astype(np.int64)
    res = ((up // ncell).astype(np.int32), (up % ncell).astype(np.int64), agg, ncell)
    if spec in ("VJL",):
        _AGG[ck] = res
    return res


def cls_counts(agg, c):
    if c == "AROM":
        return (agg[:, COL["F"]] + agg[:, COL["W"]] + agg[:, COL["Y"]]).astype(float)
    return agg[:, COL[c]].astype(float)


def decompose(spec, ref="LOO", thr=THR, mask=None, classes=CLASSES, want_pairs=False):
    """Observed f*, usage-expected e and within-cell deviation d per repertoire (fraction units)."""
    r, cid, agg, ncell = aggregate(spec, mask)
    n, M = agg[:, 0].astype(float), agg[:, 1].astype(float)
    Nc = np.bincount(cid, weights=n, minlength=ncell)
    Mc = np.bincount(cid, weights=M, minlength=ncell)
    elig = np.ones(len(n), bool) if thr is None else (Nc[cid] - n) >= thr
    Mr = np.bincount(r[elig], weights=M[elig], minlength=N)
    Mr_all = np.bincount(r, weights=M, minlength=N)
    out = {"Mr": Mr, "dropped_frac": 1 - Mr / Mr_all, "n_pairs": int(len(n)), "n_elig_pairs": int(elig.sum())}
    if ref == "EQW":
        w = 1.0 / Mr_all[r]
        Mwc = np.bincount(cid, weights=M * w, minlength=ncell)
    for c in classes:
        A = cls_counts(agg, c)
        Ac = np.bincount(cid, weights=A, minlength=ncell)
        if ref == "LOO":
            den = Mc[cid] - M
            pi = np.where(den > 0, (Ac[cid] - A) / np.where(den > 0, den, 1), np.nan)
        elif ref == "FULL":
            pi = Ac[cid] / Mc[cid]
        else:
            pi = np.bincount(cid, weights=A * w, minlength=ncell)[cid] / Mwc[cid]
        assert not np.isnan(pi[elig]).any()
        O = np.bincount(r[elig], weights=A[elig], minlength=N)
        E = np.bincount(r[elig], weights=(M * pi)[elig], minlength=N)
        out[c] = {"fstar": O / Mr, "e": E / Mr, "d": O / Mr - E / Mr}
        if want_pairs and c == "AROM":
            out["pairs"] = (r, cid, M, pi, Mr_all)
    return out


# ------------------------------------------------------------------ decompositions (label-free)
t = time.perf_counter()
DEC = {}
DEC["primary"] = decompose("VJL", "LOO", THR)
p(f"primary decomposition (VJL, LOO, thr {THR}): {time.perf_counter()-t:.1f}s; pairs {DEC['primary']['n_pairs']}, "
  f"eligible {DEC['primary']['n_elig_pairs']}; dropped residue fraction median "
  f"{np.median(DEC['primary']['dropped_frac']):.2e}, max {DEC['primary']['dropped_frac'].max():.2e}; maxRSS {rss():.0f} MB")
DEC["VJL_FULL"] = decompose("VJL", "FULL", THR)
DEC["VJL_EQW"] = decompose("VJL", "EQW", THR)
DEC["VJL_thr1"] = decompose("VJL", "LOO", 1, classes=["AROM"])
DEC["VJL_thr500"] = decompose("VJL", "LOO", 500, classes=["AROM"])
DEC["VJL_gene"] = decompose("VJL", "LOO", THR, mask=MASK_GENE, classes=["AROM"])
DEC["VJLD"] = decompose("VJLD", "LOO", THR, classes=["AROM"])
DEC["VJ"] = decompose("VJ", "LOO", THR, classes=["AROM"])
p(f"sensitivity/secondary decompositions done ({time.perf_counter()-t:.1f}s); maxRSS {rss():.0f} MB")
for k in ["VJL_thr1", "VJL_thr500", "VJL_gene", "VJLD", "VJ"]:
    p(f"   {k:12s} dropped residue fraction: median {np.median(DEC[k]['dropped_frac']):.3e}, "
      f"mean {DEC[k]['dropped_frac'].mean():.3e}, max {DEC[k]['dropped_frac'].max():.3e}")

# X1 usage characterisation: FULL reference, all residues (exact decomposition of cycle-1 f)
USAGE = {}
for spec in ["V", "J", "L", "VL", "JL", "VJ", "VJL", "VJLD"]:
    USAGE[spec] = decompose(spec, "FULL", None, classes=["AROM"], want_pairs=(spec in ("V", "J", "L", "VJL")))
    assert np.allclose(USAGE[spec]["AROM"]["fstar"], cyc1["AROM"], atol=1e-12), spec
p(f"usage decompositions done; f* (all residues) reproduces cycle-1 aromatic_frac_central exactly for all specs "
  f"({time.perf_counter()-t:.1f}s; maxRSS {rss():.0f} MB)")

# verification: primary exact additivity and near-identity of f* with cycle-1 f
pa = DEC["primary"]["AROM"]
assert np.allclose(pa["fstar"], pa["e"] + pa["d"])
chk = {"max_abs_fstar_minus_cycle1_f": float(np.max(np.abs(pa["fstar"] - cyc1["AROM"]))),
       "corr_fstar_cycle1_f": float(np.corrcoef(pa["fstar"], cyc1["AROM"])[0, 1])}
p(f"primary f* vs cycle-1 f: max|diff| {chk['max_abs_fstar_minus_cycle1_f']:.2e}, corr {chk['corr_fstar_cycle1_f']:.6f}")

# label-free descriptives
desc = {}
for k in ["primary", "VJL_FULL", "VJL_EQW", "VJLD", "VJ", "VJL_gene"]:
    a = DEC[k]["AROM"]
    desc[k] = dict(sd_fstar_over_sf=float(np.std(a["fstar"], ddof=1) / s_f), sd_e_over_sf=float(np.std(a["e"], ddof=1) / s_f),
                   sd_d_over_sf=float(np.std(a["d"], ddof=1) / s_f), mean_d_pp=float(a["d"].mean() * 100),
                   corr_e_d=float(np.corrcoef(a["e"], a["d"])[0, 1]),
                   R2_f_on_e_all=float(np.corrcoef(a["fstar"], a["e"])[0, 1] ** 2))
    p(f"   {k:10s} SD(f*)={desc[k]['sd_fstar_over_sf']:.3f} SD(e)={desc[k]['sd_e_over_sf']:.3f} "
      f"SD(d)={desc[k]['sd_d_over_sf']:.3f} (units of s_f); mean d {desc[k]['mean_d_pp']:+.4f} pp; corr(e,d) "
      f"{desc[k]['corr_e_d']:+.3f}; R^2(f* on e, all 908) {desc[k]['R2_f_on_e_all']:.3f}")
for spec in USAGE:
    a = USAGE[spec]["AROM"]
    desc["usage_" + spec] = dict(R2_f_on_e_all=float(np.corrcoef(a["fstar"], a["e"])[0, 1] ** 2),
                                 sd_e_over_sf=float(np.std(a["e"], ddof=1) / s_f))
p("   usage expectation R^2 (f on e^X, all 908, label-free): " +
  ", ".join(f"{s} {desc['usage_' + s]['R2_f_on_e_all']:.3f}" for s in USAGE))

# ------------------------------------------------------------------ positional (FULL reference, label-free)
r_, cid_, agg_, _ = aggregate("VJL")
nvals = agg_[:, 0].astype(float)
Nc_vjl = np.bincount(cid_, weights=nvals, minlength=NVJL)
Lcell = cid_ % NL
assert Lcell.max() <= int(z4["LPOS_MAX"])
Nmat = sparse.csr_matrix((nvals, (r_, cid_)), shape=(N, NVJL))
Nr_L = np.zeros((N, NL))
for L in range(9, 31):
    Nr_L[:, L] = np.bincount(r_[Lcell == L], weights=nvals[Lcell == L], minlength=N)
POS = {}
allL_cells = np.arange(NVJL) % NL
for cname, pooled, Oarr in [("AROM", z4["pooled_pos_arom"], z4["O_arom"]), ("ILV", z4["pooled_pos_ilv"], z4["O_ilv"])]:
    PI = pooled.reshape(NVJL, NL) / np.maximum(Nc_vjl, 1)[:, None]
    E = np.zeros((N, NL, NL))
    for L in range(9, 31):
        cols = np.flatnonzero(allL_cells == L)
        E[:, L, :] = np.asarray(Nmat[:, cols] @ PI[cols])
    O = Oarr.astype(float)
    POS[cname] = (O, E)
# verification: central-window sums of positional O/E equal the FULL VJL decomposition (all residues)
O, E = POS["AROM"]
Oc = sum(O[:, L, 4:L - 4].sum(1) for L in range(9, 31))
Ec = sum(E[:, L, 4:L - 4].sum(1) for L in range(9, 31))
Mr_all = USAGE["VJL"]["Mr"]
pos_chk = dict(max_abs_O=float(np.max(np.abs(Oc / Mr_all - USAGE["VJL"]["AROM"]["fstar"]))),
               max_abs_E=float(np.max(np.abs(Ec / Mr_all - USAGE["VJL"]["AROM"]["e"]))))
assert pos_chk["max_abs_O"] < 1e-12 and pos_chk["max_abs_E"] < 1e-9, pos_chk
p(f"positional arrays verified against the VJL/FULL decomposition (max|diff| O {pos_chk['max_abs_O']:.1e}, "
  f"E {pos_chk['max_abs_E']:.1e}); maxRSS {rss():.0f} MB")


def pos_profiles(cname):
    O, E = POS[cname]
    prof = {}
    for anchor in ["C", "end"]:
        for k in range(1, 16):
            num = np.zeros(N)
            den = np.zeros(N)
            on = np.zeros(N)
            for L in range(9, 31):
                kk = k if anchor == "C" else L - 1 - k
                if not (1 <= kk <= L - 2):
                    continue
                num += O[:, L, kk] - E[:, L, kk]
                on += O[:, L, kk]
                den += Nr_L[:, L]
            prof[(anchor, k)] = dict(dev=num / den, freq=on / den, pooled_freq=float(on.sum() / den.sum()))
    zones = {}
    for zn in ["Vflank[1,4)", "central[4,L-4)", "Jflank[L-4,L-1)"]:
        num, den = np.zeros(N), np.zeros(N)
        for L in range(9, 31):
            ks = {"Vflank[1,4)": range(1, 4), "central[4,L-4)": range(4, L - 4), "Jflank[L-4,L-1)": range(L - 4, L - 1)}[zn]
            for kk in ks:
                num += O[:, L, kk] - E[:, L, kk]
                den += Nr_L[:, L]
        zones[zn] = num / den
    return prof, zones


PROF = {c: pos_profiles(c) for c in ["AROM", "ILV"]}
p(f"label-free stage done in {time.perf_counter()-T0:.1f}s; maxRSS {rss():.0f} MB")

if MODE == "labelfree":
    p("labelfree mode: no label statistics computed.")
    sys.exit(0)

# ================================================================== LABEL ANALYSES (full mode only)
y, grp, age = D["y"], D["grp"], D["age"]
yf = y.astype(float)
ALL = np.arange(N)


def covsets(rows):
    kn = cm.age_knots(age[rows])
    m1 = np.column_stack([cm.rcs_basis(age[rows], kn), D["sexF"][rows], D["sexNA"][rows], D["log_nrows"][rows],
                          D["log_templates"][rows], D["batch"][rows]])
    m2 = np.column_stack([m1, D["HLA"][rows]])
    m3 = np.column_stack([m2, D["HLA_alleles"][rows]] + [v[rows] for v in D["covx_extra_raw"].values()])
    return {"M0": np.zeros((len(rows), 0)), "M1": m1, "M2": m2, "M3": m3}


def effect(zv, rows, C, lab=None):
    lab = yf if lab is None else lab
    X = np.column_stack([np.ones(len(rows)), lab[rows], C])
    b, se, df, keep = cm.ols_hc3(zv[rows], X)
    i = keep.index(1)
    tq = stats.t.ppf(0.975, df)
    return dict(n=int(len(rows)), n_pos=int(lab[rows].sum()), df=int(df), beta=float(b[i]), se=float(se[i]),
                lo=float(b[i] - tq * se[i]), hi=float(b[i] + tq * se[i]),
                p=float(2 * stats.t.sf(abs(b[i] / se[i]), df)))


ROWS = []


def rec(family, endpoint, cells, ref, thr, subset, adjust, r, scale, note=""):
    d = dict(family=family, endpoint=endpoint, cells=cells, reference=ref, threshold=thr, subset=subset, adjust=adjust,
             **r, beta_pp=r["beta"] * scale * 100, lo_pp=r["lo"] * scale * 100, hi_pp=r["hi"] * scale * 100, q="",
             note=note)
    ROWS.append(d)
    return d


def fmt(r):
    return f"{r['beta']:+.3f} [{r['lo']:+.3f}, {r['hi']:+.3f}] p={r['p']:.2g} (n={r['n']})"


def category(bd, be, B):
    if bd["lo"] > 0:
        return "INTRINSIC" if bd["beta"] >= 0.5 * B else "PARTLY INTRINSIC"
    if bd["hi"] < 0:
        return "OPPOSITE"
    if bd["hi"] < 0.5 * B and be["lo"] > 0:
        return "USAGE-MEDIATED"
    return "INCONCLUSIVE"


CS_ALL = covsets(ALL)
OUT = {"mode": MODE, "plan": "work/statistics/c4_plan_FROZEN.md (frozen 2026-12-05T09:42:46Z)",
       "status": "EXPLORATORY follow-up of a finding selected on the same data; not independent confirmation",
       "verification": dict(chk, positional=pos_chk), "s_f": s_f, "class_sd": SD, "descriptives": desc}

# ---------------- primary + decomposition triplet (M0..M3)
p("\nPRIMARY decomposition (VJL cells, LOO reference, n_c^(-r) >= 20; units = SD of cycle-1 aromatic fraction):")
TRIP = {}
for adj in ["M0", "M1", "M2", "M3"]:
    for comp in ["fstar", "e", "d"]:
        r = effect(pa[comp] / s_f, ALL, CS_ALL[adj])
        TRIP[(adj, comp)] = r
        rec("primary_triplet" if not (adj == "M2" and comp == "d") else "PRIMARY", f"AROM_{comp}", "VJL", "LOO", THR,
            "pooled", adj, r, s_f)
    p(f"   {adj}: f* {fmt(TRIP[(adj, 'fstar')])} = e {TRIP[(adj, 'e')]['beta']:+.3f} [{TRIP[(adj, 'e')]['lo']:+.3f}, "
      f"{TRIP[(adj, 'e')]['hi']:+.3f}] + d {TRIP[(adj, 'd')]['beta']:+.3f} [{TRIP[(adj, 'd')]['lo']:+.3f}, "
      f"{TRIP[(adj, 'd')]['hi']:+.3f}] p_d={TRIP[(adj, 'd')]['p']:.3g}")
    assert abs(TRIP[(adj, "fstar")]["beta"] - TRIP[(adj, "e")]["beta"] - TRIP[(adj, "d")]["beta"]) < 1e-9
bd, be, B = TRIP[("M2", "d")], TRIP[("M2", "e")], TRIP[("M2", "fstar")]["beta"]
cat = category(bd, be, B)
sd_d = np.std(pa["d"], ddof=1)
OUT["primary"] = dict(beta_d_M2=bd, beta_e_M2=be, beta_fstar_M2=TRIP[("M2", "fstar")], B=B, half_B=0.5 * B,
                      category=cat, beta_d_in_SDd_units=bd["beta"] * s_f / sd_d,
                      beta_d_pp=bd["beta"] * s_f * 100, beta_e_pp=be["beta"] * s_f * 100,
                      triplet={f"{a}|{c}": v for (a, c), v in TRIP.items()})
p(f"   PRIMARY beta_d (M2) = {bd['beta']:+.4f} [{bd['lo']:+.4f}, {bd['hi']:+.4f}] SD(f) units, p={bd['p']:.3g}; "
  f"= {bd['beta']*s_f*100:+.4f} pp; = {bd['beta']*s_f/sd_d:+.3f} SD(d). B = {B:+.4f}, 0.5B = {0.5*B:+.4f}; "
  f"beta_e = {be['beta']:+.4f} [{be['lo']:+.4f}, {be['hi']:+.4f}] -> CATEGORY: {cat}")

# ---------------- X4 bootstrap of the share
rg = np.random.default_rng(SEED)
gids = D["groups"]
ug = np.unique(gids)
mem = {g: np.flatnonzero(gids == g) for g in ug}
X2 = np.column_stack([np.ones(N), yf, CS_ALL["M2"]])
Yb = np.column_stack([pa["fstar"] / s_f, pa["d"] / s_f, pa["e"] / s_f])
shares, bds = [], []
for b in range(2000):
    idx = np.concatenate([mem[g] for g in rg.choice(ug, size=len(ug), replace=True)])
    coef = np.linalg.lstsq(X2[idx], Yb[idx], rcond=None)[0]
    shares.append(coef[1, 1] / coef[1, 0])
    bds.append(coef[1, 1])
shares = np.array(shares)
OUT["share_bootstrap"] = dict(share=bd["beta"] / B, ci=[float(x) for x in np.percentile(shares, [2.5, 97.5])],
                              boot_beta_d_ci=[float(x) for x in np.percentile(bds, [2.5, 97.5])], B=2000, seed=SEED)
p(f"   X4 share beta_d/beta_f* (M2) = {bd['beta']/B:+.3f}, bootstrap 95% CI [{OUT['share_bootstrap']['ci'][0]:+.3f}, "
  f"{OUT['share_bootstrap']['ci'][1]:+.3f}] (bootstrap beta_d CI {OUT['share_bootstrap']['boot_beta_d_ci']})")

# ---------------- secondary family (BH over 8 at M2)
p("\nSECONDARY family (M2; BH over 8):")
SEC = []
for adj in ["M0", "M1", "M2"]:
    r = effect(pa["e"] / s_f, ALL, CS_ALL[adj])  # duplicate of triplet for the S-a row
    if adj == "M2":
        SEC.append(rec("secondary", "S-a AROM_e (usage component)", "VJL", "LOO", THR, "pooled", adj, r, s_f))
    for c, lab_ in [("F", "S-b"), ("Y", "S-c"), ("W", "S-d"), ("ILV", "S-e"), ("G", "S-f")]:
        r = effect(DEC["primary"][c]["d"] / SD[c], ALL, CS_ALL[adj])
        rr = rec("secondary" if adj == "M2" else "secondary_nontest", f"{lab_} {c}_d (within-cell)", "VJL", "LOO", THR,
                 "pooled", adj, r, SD[c], note=f"units: SD of cycle-1 central {c} fraction")
        if adj == "M2":
            SEC.append(rr)
    for k, lab_ in [("VJLD", "S-g"), ("VJ", "S-h")]:
        r = effect(DEC[k]["AROM"]["d"] / s_f, ALL, CS_ALL[adj])
        rr = rec("secondary" if adj == "M2" else "secondary_nontest", f"{lab_} AROM_d", k, "LOO", THR, "pooled", adj, r, s_f)
        if adj == "M2":
            SEC.append(rr)
qs = cm.bh([r["p"] for r in SEC])
for r, q in zip(SEC, qs):
    r["q"] = float(q)
    p(f"   {r['endpoint']:34s} [{r['cells']}] {fmt(r)} q={q:.3g}  ({r['beta_pp']:+.4f} pp)")
for k in ["VJLD", "VJ"]:
    for comp in ["fstar", "e"]:
        r = effect(DEC[k]["AROM"][comp] / s_f, ALL, CS_ALL["M2"])
        rec("secondary_context", f"AROM_{comp}", k, "LOO", THR, "pooled", "M2", r, s_f)
OUT["secondary"] = SEC

# ---------------- sensitivity analyses (primary endpoint)
p("\nSENSITIVITY (primary endpoint d unless stated; B and beta_e recomputed in the same rows/covariates):")
SENS = {}


def sens(name, dec, rows, adj, lab=None, cs=None):
    cs = covsets(rows) if cs is None else cs
    a = dec["AROM"]
    res = {comp: effect(a[comp] / s_f, rows, cs[adj], lab) for comp in ["fstar", "e", "d"]}
    ct = category(res["d"], res["e"], res["fstar"]["beta"])
    for comp in res:
        rec("sensitivity", f"AROM_{comp}", name.split("|")[0], name, "", name, adj, res[comp], s_f)
    SENS[f"{name}|{adj}"] = dict(d=res["d"], e=res["e"], fstar=res["fstar"], category=ct)
    p(f"   {name:28s} {adj}: d {fmt(res['d'])}; e {res['e']['beta']:+.3f}; f* {res['fstar']['beta']:+.3f} -> {ct}")
    return ct


nonb = np.flatnonzero(D["batch"] == 0)
cats_q = {}
cats_q["SENS1_nonbatch"] = sens("SENS1_nonbatch", DEC["primary"], nonb, "M2")
for nm, sel in [("SENS2_T1D_vs_CTRL", (grp == "T1D") | (grp == "CTRL")), ("SENS3_T1D_vs_FDR", (grp == "T1D") | (grp == "FDR"))]:
    rows = np.flatnonzero(sel)
    for adj in ["M1", "M2"]:
        sens(nm, DEC["primary"], rows, adj)
sens("SENS4_HLA_complete", DEC["primary"], np.flatnonzero(D["hla_allempty"] == 0), "M2")
drop = {j for _, j in D["pairs"]}
sens("SENS5_drop_pair_member", DEC["primary"], np.array([i for i in ALL if i not in drop]), "M2")
sens("SENS6_thr1", DEC["VJL_thr1"], ALL, "M2", cs=CS_ALL)
sens("SENS6_thr500", DEC["VJL_thr500"], ALL, "M2", cs=CS_ALL)
cats_q["SENS7_ref_FULL"] = sens("SENS7_ref_FULL", DEC["VJL_FULL"], ALL, "M2", cs=CS_ALL)
cats_q["SENS7_ref_EQW"] = sens("SENS7_ref_EQW", DEC["VJL_EQW"], ALL, "M2", cs=CS_ALL)
cats_q["SENS8_gene_resolved_V"] = sens("SENS8_gene_resolved_V", DEC["VJL_gene"], ALL, "M2", cs=CS_ALL)
cats_q["SENS9_M3"] = sens("SENS9_M3", DEC["primary"], ALL, "M3", cs=CS_ALL)
rk = stats.rankdata(pa["d"])
zint = stats.norm.ppf((rk - 0.5) / N)
zint = (zint - zint.mean()) / zint.std(ddof=1)
r = effect(zint, ALL, CS_ALL["M2"])
rec("sensitivity", "AROM_d_rankINT", "VJL", "LOO", THR, "SENS10_rankINT", "M2", r, np.nan, note="units: SD of INT(d)")
p(f"   SENS10 rank-INT(d)            M2: {fmt(r)} (units: SD of INT(d))")
SENS["SENS10_rankINT|M2"] = dict(d=r)
for nm, sel in [("SENS11_age_lt18", age < 18), ("SENS11_age_ge18", age >= 18)]:
    sens(nm, DEC["primary"], np.flatnonzero(sel), "M1")
robust = all(v == cat for v in cats_q.values())
OUT["sensitivity"] = SENS
OUT["robustness_qualifier"] = dict(primary_category=cat, qualifier_categories=cats_q,
                                   reading="robust" if robust else "category-sensitive",
                                   disagreeing=[k for k, v in cats_q.items() if v != cat])
p(f"   robustness qualifier: {'robust' if robust else 'category-sensitive'} {cats_q}")

# ---------------- X1 usage characterisation
p("\nX1 usage-implied expectation e^X (FULL reference, all residues; SD(f) units):")
X1 = {}
for spec in USAGE:
    a = USAGE[spec]["AROM"]
    res = {adj: effect(a["e"] / s_f, ALL, CS_ALL[adj]) for adj in ["M0", "M2"]}
    resd = {adj: effect(a["d"] / s_f, ALL, CS_ALL[adj]) for adj in ["M0", "M2"]}
    for adj in res:
        rec("X1_usage", "AROM_e", spec, "FULL", "none", "pooled", adj, res[adj], s_f)
        rec("X1_usage", "AROM_d", spec, "FULL", "none", "pooled", adj, resd[adj], s_f)
    negR2 = float(np.corrcoef(a["fstar"][y == 0], a["e"][y == 0])[0, 1] ** 2)
    X1[spec] = dict(e_M0=res["M0"], e_M2=res["M2"], d_M0=resd["M0"], d_M2=resd["M2"],
                    R2_all=desc["usage_" + spec]["R2_f_on_e_all"], R2_NEG=negR2)
    p(f"   e^{spec:5s} M0 {res['M0']['beta']:+.3f} [{res['M0']['lo']:+.3f}, {res['M0']['hi']:+.3f}]  M2 {fmt(res['M2'])}; "
      f"d^{spec} M2 {resd['M2']['beta']:+.3f} [{resd['M2']['lo']:+.3f}, {resd['M2']['hi']:+.3f}]; R^2(f on e) all "
      f"{X1[spec]['R2_all']:.3f}, NEG {negR2:.3f}")
OUT["X1_usage"] = X1

# exact additive contributions to beta(e) at M2
CONTRIB = []


def contributions(spec, group_of, names, label):
    r, cid, M, pi, Mrall = USAGE[spec]["pairs"]
    pibar = float(np.sum(M * pi) / np.sum(M))
    g = group_of(cid)
    G = len(names)
    w = M / Mrall[r]
    Cm = np.bincount(r * G + g, weights=w * (pi - pibar), minlength=N * G).reshape(N, G) / s_f
    W = np.bincount(r * G + g, weights=w, minlength=N * G).reshape(N, G)
    tot = 0.0
    rows_ = []
    for k in range(G):
        if W[:, k].max() == 0:
            continue
        rM2 = effect(Cm[:, k], ALL, CS_ALL["M2"])
        rM0 = effect(Cm[:, k], ALL, CS_ALL["M0"])
        tot += rM2["beta"]
        piG = float(np.sum((M * pi)[g == k]) / np.sum(M[g == k]))
        rows_.append(dict(decomposition=label, group=names[k], mean_residue_share=float(W[:, k].mean()),
                          group_pooled_arom_pp=piG * 100, contrib_M0=rM0["beta"], contrib_M2=rM2["beta"],
                          contrib_M2_lo=rM2["lo"], contrib_M2_hi=rM2["hi"], contrib_M2_p=rM2["p"]))
    tgt = effect(USAGE[spec]["AROM"]["e"] / s_f, ALL, CS_ALL["M2"])["beta"]
    assert abs(tot - tgt) < 1e-8, (label, tot, tgt)
    rows_.sort(key=lambda d: -abs(d["contrib_M2"]))
    CONTRIB.extend(rows_)
    p(f"   {label}: sum of contributions {tot:+.4f} = beta(e) {tgt:+.4f}; top: " +
      ", ".join(f"{d['group']} {d['contrib_M2']:+.3f}" for d in rows_[:6]))


Lnames = [f"L{L}" for L in range(NL)]
contributions("V", lambda c: c, VVOC, "e^V by V context")
contributions("J", lambda c: c, JVOC, "e^J by J")
contributions("L", lambda c: c, Lnames, "e^L by length")
contributions("VJL", lambda c: c // (nJ * NL), VVOC, "e^VJL by V context")
contributions("VJL", lambda c: (c // NL) % nJ, JVOC, "e^VJL by J")
contributions("VJL", lambda c: c % NL, Lnames, "e^VJL by length")

# ---------------- X2 positional
p("\nX2 positional within-cell deviation (FULL reference; label effect in pp at M2):")
POSROWS = []
for c in ["AROM", "ILV"]:
    prof, zones = PROF[c]
    for (anchor, k), v in prof.items():
        r = effect(v["dev"] * 100, ALL, CS_ALL["M2"])
        r0 = effect(v["freq"] * 100, ALL, CS_ALL["M2"])
        POSROWS.append(dict(cls=c, anchor=anchor, k=k, pooled_freq_pp=v["pooled_freq"] * 100,
                            observed_freq_effect_pp_M2=r0["beta"], **{f"dev_{kk}": vv_ for kk, vv_ in r.items()}))
    for zn, v in zones.items():
        r = effect(v * 100, ALL, CS_ALL["M2"])
        rec("X2_zone", f"{c}_d_{zn}", "VJL", "FULL", "none", "pooled", "M2", r, 0.01, note="beta in pp")
        p(f"   zone {c} {zn:16s}: {r['beta']:+.4f} pp [{r['lo']:+.4f}, {r['hi']:+.4f}] p={r['p']:.2g}")
qpos = cm.bh([r["dev_p"] for r in POSROWS])
for r, q in zip(POSROWS, qpos):
    r["dev_q"] = float(q)
for c in ["AROM", "ILV"]:
    for anchor in ["C", "end"]:
        sel = [r for r in POSROWS if r["cls"] == c and r["anchor"] == anchor]
        p(f"   {c} from {anchor:3s}: " + " ".join(f"k{r['k']}:{r['dev_beta']:+.3f}{'*' if r['dev_q'] < 0.05 else ''}"
                                               for r in sel))
OUT["X2_n_q_lt_0.05"] = int(sum(q < 0.05 for q in qpos))

# ---------------- X3 D/N relation
p("\nX3 relation to frac_D_unknown (PL, L>=9; from c4 pass):")
X3 = {}
zfdu = (fdu_pl - fdu_pl.mean()) / fdu_pl.std(ddof=1)
zd = (pa["d"] - pa["d"].mean()) / pa["d"].std(ddof=1)
for nm, sel in [("NEG", y == 0), ("T1D", y == 1)]:
    rows = np.flatnonzero(sel)
    cs = covsets(rows)
    X = np.column_stack([np.ones(len(rows)), zfdu[rows], cs["M1"]])
    b, se, df, keep = cm.ols_hc3(zd[rows], X)
    i = keep.index(1)
    tq = stats.t.ppf(0.975, df)
    X3[f"d_on_fdu_within_{nm}"] = dict(n=int(len(rows)), beta_std=float(b[i]), lo=float(b[i] - tq * se[i]),
                                       hi=float(b[i] + tq * se[i]), p=float(2 * stats.t.sf(abs(b[i] / se[i]), df)))
    p(f"   within {nm}: std(d) ~ std(fracDunk) + M1: {b[i]:+.3f} [{b[i]-tq*se[i]:+.3f}, {b[i]+tq*se[i]:+.3f}] "
      f"p={X3[f'd_on_fdu_within_{nm}']['p']:.2g}")
r = effect(pa["d"] / s_f, ALL, np.column_stack([CS_ALL["M2"], fdu_pl]))
rec("X3", "AROM_d", "VJL", "LOO", THR, "pooled", "M2+fracDunk", r, s_f)
X3["beta_d_M2_plus_fdu"] = r
r2 = effect(zfdu, ALL, CS_ALL["M2"])
X3["label_effect_on_fdu_M2_SD"] = r2
X3["primary_minus_Sg"] = bd["beta"] - [s for s in SEC if s["endpoint"].startswith("S-g")][0]["beta"]
p(f"   beta_d at M2 + fracDunk: {fmt(r)}; label effect on fracDunk (M2, SD units): {fmt(r2)}; "
  f"PRIMARY - S-g = {X3['primary_minus_Sg']:+.4f}")
OUT["X3"] = X3

# ================================================================== r1 change (b): ADDENDUM A1
# POST-FREEZE sensitivity, specified in work/statistics/c4_addendum_PRE_FULL.md before full mode. Descriptive only:
# does not change the primary endpoint, categories, secondary family or robustness qualifier.
p("\nADDENDUM A1 (POST-FREEZE sensitivity, descriptive): fixed-weight (direct-standardisation) within-cell deviation, "
  "VJL cells, LOO reference, SD(f) units")
ra_, ca_, aga_, _ = aggregate("VJL")
na_, Ma_ = aga_[:, 0].astype(float), aga_[:, 1].astype(float)
Aa_ = cls_counts(aga_, "AROM")
Mc_a = np.bincount(ca_, weights=Ma_, minlength=NVJL)
Nc_a = np.bincount(ca_, weights=na_, minlength=NVJL)
Ac_a = np.bincount(ca_, weights=Aa_, minlength=NVJL)
nrep_a = np.bincount(ca_, minlength=NVJL)
wstar = Mc_a / Mc_a.sum()  # label-free standard weights (pooled residue share)
pi_a = (Ac_a[ca_] - Aa_) / np.maximum(Mc_a[ca_] - Ma_, 1)  # LOO reference (as primary)
elig_a = (Nc_a[ca_] - na_) >= THR
core_cells = nrep_a >= N
assert int(core_cells.sum()) == 1423, int(core_cells.sum())  # matches the label-free check in the addendum
ADD = {"spec": "work/statistics/c4_addendum_PRE_FULL.md", "status": "POST-FREEZE sensitivity; descriptive",
       "n_core_cells": int(core_cells.sum()),
       "core_pooled_residue_coverage": float(Mc_a[core_cells].sum() / Mc_a.sum())}
DSDEC = {}


def ds_reading(r, B_):
    if r["lo"] > 0:
        return "fixed-weight within-cell shift"
    if r["hi"] < 0:
        return "fixed-weight opposite"
    if r["hi"] < 0.5 * B_:
        return "fixed-weight shift below 0.5B"
    return "indeterminate"


for nm, sel in [("DS_core_all908", core_cells[ca_] & elig_a), ("DS_support_elig", elig_a)]:
    Wr = np.bincount(ra_[sel], weights=wstar[ca_][sel], minlength=N)
    assert (Wr > 0).all()
    fds = np.bincount(ra_[sel], weights=(wstar[ca_] * Aa_ / Ma_)[sel], minlength=N) / Wr
    eds = np.bincount(ra_[sel], weights=(wstar[ca_] * pi_a)[sel], minlength=N) / Wr
    dds = fds - eds
    if nm == "DS_core_all908":
        assert np.ptp(Wr) < 1e-12  # identical cell set and weights for every repertoire
    DSDEC[nm] = dict(f=fds, e=eds, d=dds)
    lf = dict(std_weight_mass_min=float(Wr.min()), std_weight_mass_median=float(np.median(Wr)),
              sd_d_over_sf=float(np.std(dds, ddof=1) / s_f), sd_e_over_sf=float(np.std(eds, ddof=1) / s_f),
              corr_d_DS_primary_d=float(np.corrcoef(dds, pa["d"])[0, 1]),
              corr_d_DS_primary_e=float(np.corrcoef(dds, pa["e"])[0, 1]))
    res = {}
    for adj in ["M0", "M1", "M2"]:
        trip = {}
        for comp in ["f", "e", "d"]:
            r = effect(DSDEC[nm][comp] / s_f, ALL, CS_ALL[adj])
            trip[comp] = r
            rec("addendum_DS_POSTFREEZE", f"AROM_{comp}_DS", "VJL", "LOO", "core_all908" if "core" in nm else THR, nm,
                adj, r, s_f, note="POST-FREEZE sensitivity; descriptive; c4_addendum_PRE_FULL.md")
        assert abs(trip["f"]["beta"] - trip["e"]["beta"] - trip["d"]["beta"]) < 1e-9
        res[adj] = trip
        p(f"   {nm:16s} {adj}: f_DS {fmt(trip['f'])} = e_DS {trip['e']['beta']:+.4f} + d_DS {trip['d']['beta']:+.3f} "
          f"[{trip['d']['lo']:+.3f}, {trip['d']['hi']:+.3f}] p_d={trip['d']['p']:.3g}")
    rd = ds_reading(res["M2"]["d"], B)
    ADD[nm] = dict(labelfree=lf, effects={f"{a}|{c}": v for a, t in res.items() for c, v in t.items()},
                   reading_M2=rd, d_hi_over_B=res["M2"]["d"]["hi"] / B, d_over_B=res["M2"]["d"]["beta"] / B)
    p(f"   {nm}: label-free SD(d_DS) {lf['sd_d_over_sf']:.3f} s_f, corr with primary d {lf['corr_d_DS_primary_d']:+.3f}; "
      f"M2 reading (B={B:+.4f}, 0.5B={0.5*B:+.4f}): {rd}")
ADD["primary_beta_d_hi_over_B"] = bd["hi"] / B
ADD["primary_beta_d_lo_over_B"] = bd["lo"] / B
p(f"   primary beta_d 95% CI as fraction of B: [{bd['lo']/B:+.3f}, {bd['hi']/B:+.3f}] (reporting addition iii)")
OUT["addendum_DS_POSTFREEZE"] = ADD
OUT["script"] = "work/statistics/c4_analysis_r1.py"  # r1 change (c)

# ---------------- outputs
cols = ["family", "endpoint", "cells", "reference", "threshold", "subset", "adjust", "n", "n_pos", "df", "beta", "se",
        "lo", "hi", "p", "q", "beta_pp", "lo_pp", "hi_pp", "note"]
with open(os.path.join(cm.RES, "c4_effects.tsv"), "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in ROWS:
        fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
pc = ["cls", "anchor", "k", "pooled_freq_pp", "observed_freq_effect_pp_M2", "dev_beta", "dev_lo", "dev_hi", "dev_p",
      "dev_q", "dev_n"]
with open(os.path.join(cm.RES, "c4_positional.tsv"), "w") as fh:
    fh.write("\t".join(pc) + "\n")
    for r in POSROWS:
        fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in pc) + "\n")
cc = ["decomposition", "group", "mean_residue_share", "group_pooled_arom_pp", "contrib_M0", "contrib_M2",
      "contrib_M2_lo", "contrib_M2_hi", "contrib_M2_p"]
with open(os.path.join(cm.RES, "c4_usage_contrib.tsv"), "w") as fh:
    fh.write("\t".join(cc) + "\n")
    for r in CONTRIB:
        fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in cc) + "\n")
with open(os.path.join(cm.RES, "c4_repertoire_decomp.tsv"), "w") as fh:
    hdr = ["repertoire_id", "f_cycle1", "fstar_primary", "e_primary", "d_primary", "dropped_frac_primary",
           "e_VJL_FULL_all", "d_VJLD", "d_VJ", "d_gene_resolved", "frac_D_unknown_PL_L9",
           "d_DS_core", "d_DS_support"]  # r1 change (d): two label-free columns appended
    fh.write("\t".join(hdr) + "\n")
    for i in range(N):
        fh.write("\t".join([ids[i]] + [f"{v:.8g}" for v in [
            cyc1["AROM"][i], pa["fstar"][i], pa["e"][i], pa["d"][i], DEC["primary"]["dropped_frac"][i],
            USAGE["VJL"]["AROM"]["e"][i], DEC["VJLD"]["AROM"]["d"][i], DEC["VJ"]["AROM"]["d"][i],
            DEC["VJL_gene"]["AROM"]["d"][i], fdu_pl[i],
            DSDEC["DS_core_all908"]["d"][i], DSDEC["DS_support_elig"]["d"][i]]]) + "\n")
OUT["runtime_s"] = time.perf_counter() - T0
OUT["maxRSS_MB"] = rss()
json.dump(OUT, open(os.path.join(cm.RES, "c4_summary.json"), "w"), indent=1, default=float)
p(f"\nc4 analysis ({MODE}) done in {time.perf_counter()-T0:.1f}s; maxRSS {rss():.0f} MB")
