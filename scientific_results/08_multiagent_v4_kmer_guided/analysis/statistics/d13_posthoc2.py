#!/usr/bin/env python
"""D13 POST-HOC block 2: PH1b (tail counts under depth-decile strata) and PH6 (HVVW descriptive profile).
See results/statistics/D13_plan_addendum_posthoc.md. Output: results/statistics/D13_posthoc2_results.json"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, "/workspace/work/statistics")
import json, time, datetime
from collections import Counter
import numpy as np
from scipy.stats import fisher_exact
import d09_common as dc

T0 = time.time(); RES = "/workspace/results/statistics"; WORK = "/workspace/work/statistics"
res = {"start_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), "status": "POST-HOC exploratory"}
M = dc.load_meta(); n = M["n"]; y = M["y"]; yf = y.astype(np.float32)
PR = np.load(os.path.join(WORK, "d13_prep.npz")); SA = np.load(os.path.join(WORK, "d13_scan_arrays.npz"))
JN = np.load(os.path.join(WORK, "d13_junctions.npz"))
wc = PR["wc"]; scan = SA["scan"]; rare_mask = wc[scan] <= 90
k4 = np.load(os.path.join(dc.REPR, "k4_pos2_unique.npy"), mmap_mode="r")
Cc = np.ascontiguousarray(k4[:, 1, :])
X = (Cc[:, scan] > 0).astype(np.float32)


def strat_EV(strata, Xm):
    us, inv = np.unique(strata, return_inverse=True)
    S = np.zeros((len(us), n), np.float32); S[inv, np.arange(n)] = 1
    ns = S.sum(1).astype(float); n1 = S @ y; n0 = ns - n1; m = (S @ Xm).astype(np.float64)
    E = (n1 / ns) @ m
    Vv = ((np.where(ns > 1, n1 * n0 / (ns ** 2 * np.maximum(ns - 1, 1)), 0.0))[:, None] * m * (ns[:, None] - m)).sum(0)
    sd = np.sqrt(Vv); sd[sd <= 0] = np.inf
    return E, sd


def zc(Xm, Ycols, E, sd):
    Z = ((Xm.T @ Ycols).astype(np.float64) - E[:, None]) / sd[:, None]; Z[~np.isfinite(Z)] = 0; return Z


ld = np.log10(M["n_rows"]); dec = np.digitize(ld, np.quantile(ld, np.arange(1, 10) / 10))
strD = M["ageband"] * 1000 + M["sexcat"] * 100 + dec
E, sd = strat_EV(strD, X)
z2 = zc(X, yf[:, None], E, sd)[:, 0]
Yd = dc.strat_perms(y, strD, 2000, 2026121320).astype(np.float32)
thr = [3.0, 3.5, 4.0]
cn = {}
for c0 in range(0, 2000, 250):
    Zp = zc(X, Yd[:, c0:c0 + 250], E, sd)
    for t in thr:
        for sub, mk in (("all", slice(None)), ("rare", rare_mask)):
            cn.setdefault(f"ge{t}_{sub}", []).extend((Zp[mk] >= t).sum(0)); cn.setdefault(f"le{t}_{sub}", []).extend((Zp[mk] <= -t).sum(0))
    del Zp
ph = {}
for t in thr:
    for sub, mk in (("all", slice(None)), ("rare", rare_mask)):
        for s, obs in (("ge", int((z2[mk] >= t).sum())), ("le", int((z2[mk] <= -t).sum()))):
            nv = np.array(cn[f"{s}{t}_{sub}"])
            ph[f"{s}{t}_{sub}"] = {"real": obs, "null_mean": float(nv.mean()), "null_q95": float(np.percentile(nv, 95)),
                                    "p_one_sided": float((1 + (nv >= obs).sum()) / (1 + len(nv)))}
res["PH1b_tail_counts_depth_decile"] = ph
cT = (X.T @ yf).astype(int)
o = np.argsort(-np.abs(z2))[:15]
res["PH1b_top15_depth_decile"] = [{"kmer": dc.kmer_str(int(scan[j])), "carriers_T1D": int(cT[j]), "carriers_neg": int(wc[scan[j]] - cT[j]),
                                   "z_decile": float(z2[j]), "z_SA": float(SA["zA"][j]), "D09_CS": bool(np.isin(scan[j], np.r_[PR["CS_enr"], PR["CS_dep"]]))}
                                  for j in o]
print(f"PH1b {time.time() - T0:.1f}s", flush=True)
# ---------------- PH6 HVVW ----------------
code = 0
for ch in "HVVW":
    code = code * 20 + dc.AA.index(ch)
x = Cc[:, code] > 0; neg = y == 0
ph6 = {"carriers_T1D": int(x[~neg].sum()), "carriers_neg": int(x[neg].sum()),
       "neg_subgroup_carriers": {g: [int((x & (M["group"] == g)).sum()), int((M["group"] == g).sum())] for g in ["CTRL", "FDR", "SDR"]}}
for mkn in dc.CHECK_MARKERS:
    v = M["mk"][mkn]; d = {}
    for cls, nm in ((neg, "neg"), (~neg, "T1D")):
        s = cls & (v != -1)
        a = int((x & s & (v == 1)).sum()); b = int((x & s & (v == 0)).sum()); c = int((~x & s & (v == 1)).sum()); e = int((~x & s & (v == 0)).sum())
        orr, pf = fisher_exact([[a, b], [c, e]])
        d[nm] = {"carriers_marker+": a, "carriers_marker-": b, "noncarriers_marker+": c, "noncarriers_marker-": e, "OR": float(orr), "p": float(pf)}
    ph6[mkn] = d
mk3 = M["mk"]["DR3_any(DRB1*03)"]; mk4 = M["mk"]["DR4_any(DRB1*04)"]
drg = np.where((mk3 == -1) | (mk4 == -1), 4, (mk3 == 1).astype(int) + 2 * (mk4 == 1).astype(int))
strH = strD * 10 + drg
xm = x.astype(np.float32)[:, None]
Eh, sdh = strat_EV(strH, xm)
zobs = float(zc(xm, yf[:, None], Eh, sdh)[0, 0])
YH = dc.strat_perms(y, strH, 10000, 2026121321).astype(np.float32)
zn = zc(xm, YH, Eh, sdh)[0]
ph6["z_decile_x_DR3DR4_strata"] = zobs
ph6["p_two_sided_unadjusted"] = float((1 + (np.abs(zn) >= abs(zobs) - 1e-12).sum()) / (1 + len(zn)))
hc = JN["hit_code"]; hj = JN["hit_jid"]
jid = np.unique(hj[hc == code])
jv = JN["j_v"][jid]; jj = JN["j_j"][jid]; jt = JN["j_tmpl"][jid]; jl = np.char.str_len(JN["j_aa"][jid]); jr = JN["j_rep"][jid].astype(int)
ph6["carrying_junctions"] = {"n": int(len(jid)), "n_distinct_strings": int(len(np.unique(JN["j_aa"][jid]))),
                             "V_family_counts": dict(Counter(v[:7].decode() for v in jv).most_common()),
                             "J_counts": dict(Counter(v.decode() for v in jj).most_common()),
                             "length_counts": dict(sorted(Counter(int(v) for v in jl).items())),
                             "templates_counts": dict(sorted(Counter(int(v) for v in jt).items())),
                             "T1D_junctions": int(y[jr].sum())}
pct = lambda v: [float(np.mean(v[~neg] <= q)) for q in []]
ph6["carrier_age_median_T1D_vs_allT1D"] = [float(np.median(M["age"][x & ~neg])), float(np.median(M["age"][~neg]))]
ph6["carrier_age_median_neg_vs_allneg"] = [float(np.median(M["age"][x & neg])), float(np.median(M["age"][neg]))]
ph6["carrier_log10nrows_median_T1D_vs_allT1D"] = [float(np.median(ld[x & ~neg])), float(np.median(ld[~neg]))]
ph6["carrier_log10nrows_median_neg_vs_allneg"] = [float(np.median(ld[x & neg])), float(np.median(ld[neg]))]
res["PH6_HVVW"] = ph6
res["seconds_total"] = round(time.time() - T0, 1)
res["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
with open(os.path.join(RES, "D13_posthoc2_results.json"), "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))
