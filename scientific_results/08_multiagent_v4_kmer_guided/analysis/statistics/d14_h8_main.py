#!/usr/bin/env python
"""D14 H8 main run (frozen plan D14_frozen_plan.md). T1D vs all negatives, n=908, R=10 x 5-fold (seeds 20261211+r).
Models M0-M6; metrics strat (within-HLA-stratum pairs), pooled, per-stratum. Nulls: pboot B0+Hx P=1000 (seed 20261401),
within-cell permutation (stratum x age band x sex) P=500 (seed 20261402), pboot B0+Hxs P=200 (seed 20261403).
Bootstrap B=1000 seed 20261213. Usage: d14_h8_main.py R P_HX P_PERM P_HXS"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d14_common as d14
import d08_common as dc
import numpy as np

R = int(sys.argv[1]); PHX = int(sys.argv[2]); PPM = int(sys.argv[3]); PHS = int(sys.argv[4])
CORR = len(sys.argv) > 5 and sys.argv[5] == "corrected"   # DEV-1: re-residualized masked kernel; outputs tagged H8c
TAG = "H8c" if CORR else "H8"
T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
logf = open(os.path.join(dc.WORK, f"d14_{TAG.lower()}_main.log"), "w")


def log(s):
    logf.write(s + "\n"); logf.flush()


D = d14.load_all(need_S=False)
n = D["n"]; y = D["y"]; s = D["stratum"]; rows = np.arange(n); NS = 5
log(f"loaded {time.time() - T0:.1f}s; first real-label step (pboot fit) at {datetime.datetime.now().isoformat(timespec='seconds')}")
Yhx, info_hx = d14.pboot2(D, "B0+Hx", y, PHX, 20261401)
cells = s * 1000 + D["ageband"] * 10 + D["sexcat"]
Yp = dc.strat_perms(y, cells, PPM, 20261402)
Yhs, info_hs = d14.pboot2(D, "B0+Hxs", y, PHS, 20261403)
Yall = np.hstack([y[:, None], Yhx, Yp, Yhs])
pbhx = np.arange(1, 1 + PHX); perm = np.arange(1 + PHX, 1 + PHX + PPM); pbhs = np.arange(1 + PHX + PPM, 1 + PHX + PPM + PHS)
c_main = np.r_[0, pbhx, perm]; c_hs = np.r_[0, pbhs]
blocks = {"Kc": dc.KmerBlock(D["Cc"]), "Kcs": d14.Masked("Kc", s, reresid=CORR)}
models = [{"name": "M0_B0+Hx", "Z": "B0+Hx", "blocks": [], "cols": c_main},
          {"name": "M1_B0+Hx+Kc", "Z": "B0+Hx", "blocks": ["Kc"], "cols": c_main},
          {"name": "M2_B0+Hx+Kcs", "Z": "B0+Hx", "blocks": ["Kcs"], "cols": c_main},
          {"name": "M3_B0+Hx+Kc+Kcs", "Z": "B0+Hx", "blocks": ["Kc", "Kcs"], "cols": c_main},
          {"name": "M4_B0+Hxs", "Z": "B0+Hxs", "blocks": [], "cols": c_hs},
          {"name": "M5_B0+Hxs+Kc", "Z": "B0+Hxs", "blocks": ["Kc"], "cols": c_hs},
          {"name": "M6_B0+Hxs+Kc+Kcs", "Z": "B0+Hxs", "blocks": ["Kc", "Kcs"], "cols": c_hs}]
Mb = {M["name"]: M for M in models}
key = (y * 10 + D["ageband"]).astype(int)
folds = dc.make_folds(key, R, 20261211)
t1 = time.time()
MET, OOF, HYP, tf = d14.run_engine2(D, rows, Yall, models, blocks, folds, d14.make_metric_fn(s, NS), log=log)
t_engine = time.time() - t1
W = dc.boot_counts(y, 1000, 20261213)


def S(full, base, metric, nulls):
    return d14.summarize(MET, OOF, Mb[full], Mb[base], metric, nulls, y, W, s, NS)


res = {"start": start, "tag": TAG, "masked_kernel_reresidualized_DEV1": bool(CORR), "R": R, "P_pboot_Hx": PHX, "P_perm_cells": PPM, "P_pboot_Hxs": PHS, "seconds_engine": round(t_engine, 1),
       "n": int(n), "n_pos": int(y.sum()), "pboot_models": {"B0+Hx": info_hx, "B0+Hxs": info_hs}, "strata": d14.STRATA_NAMES}
res["stratum_label_counts_descriptive"] = {d14.STRATA_NAMES[k]: {"n": int((s == k).sum()), "T1D": int(((s == k) & (y == 1)).sum()),
                                                                 "neg": int(((s == k) & (y == 0)).sum())} for k in range(NS)}
res["single_model_auc_real"] = {nm: {met: [float(np.mean(v[:, 0])), float(v[:, 0].min()), float(v[:, 0].max())] for met, v in MET[nm].items()}
                                for nm in MET}
P = {}
P["PRIMARY_H8_strat_M3_vs_M1_pbootHx"] = S("M3_B0+Hx+Kc+Kcs", "M1_B0+Hx+Kc", "strat", pbhx)
P["Sg_ref_strat_M3_vs_M1_permcells"] = S("M3_B0+Hx+Kc+Kcs", "M1_B0+Hx+Kc", "strat", perm)
P["Sa_strat_M2_vs_M0_pbootHx"] = S("M2_B0+Hx+Kcs", "M0_B0+Hx", "strat", pbhx)
P["Sb_strat_M1_vs_M0_pbootHx"] = S("M1_B0+Hx+Kc", "M0_B0+Hx", "strat", pbhx)
P["Sb_pooled_M1_vs_M0_pbootHx"] = S("M1_B0+Hx+Kc", "M0_B0+Hx", "pooled", pbhx)
P["Sc_strat_M3_vs_M0_pbootHx"] = S("M3_B0+Hx+Kc+Kcs", "M0_B0+Hx", "strat", pbhx)
P["Sc_pooled_M3_vs_M0_pbootHx"] = S("M3_B0+Hx+Kc+Kcs", "M0_B0+Hx", "pooled", pbhx)
P["Sd_pooled_M3_vs_M1_pbootHx"] = S("M3_B0+Hx+Kc+Kcs", "M1_B0+Hx+Kc", "pooled", pbhx)
P["Sa_pooled_M2_vs_M0_pbootHx"] = S("M2_B0+Hx+Kcs", "M0_B0+Hx", "pooled", pbhx)
P["Sf_strat_M6_vs_M5_pbootHxs"] = S("M6_B0+Hxs+Kc+Kcs", "M5_B0+Hxs+Kc", "strat", pbhs)
P["Sf_strat_M6_vs_M4_pbootHxs"] = S("M6_B0+Hxs+Kc+Kcs", "M4_B0+Hxs", "strat", pbhs)
P["Sf_strat_M5_vs_M4_pbootHxs"] = S("M5_B0+Hxs+Kc", "M4_B0+Hxs", "strat", pbhs)
P["ref_strat_M4_vs_M0_Hxs_over_Hx"] = S("M4_B0+Hxs", "M0_B0+Hx", "strat", None)
res["pairs"] = P
# S-e per-stratum, Holm across S1-S4 within each contrast
se = {}
for cname, (f, b) in {"M3_vs_M1": ("M3_B0+Hx+Kc+Kcs", "M1_B0+Hx+Kc"), "M2_vs_M0": ("M2_B0+Hx+Kcs", "M0_B0+Hx")}.items():
    per = {d14.STRATA_NAMES[k]: S(f, b, f"s{k}", pbhx) for k in range(NS)}
    ps = np.array([per[d14.STRATA_NAMES[k]]["p_one_sided"] for k in range(4)])
    o = np.argsort(ps); adj = np.empty(4); run = 0.0
    for i, j in enumerate(o):
        run = max(run, min(1.0, (4 - i) * ps[j])); adj[j] = run
    for k in range(4):
        per[d14.STRATA_NAMES[k]]["p_holm_S1to4"] = float(adj[k])
    per[d14.STRATA_NAMES[4]]["p_holm_S1to4"] = "descriptive (S5 excluded from Holm)"
    se[cname] = per
res["Se_per_stratum"] = se
# Se1: main OOF evaluated within T1D vs CTRL / FDR / SDR (descriptive)
se1 = {}
for g in ["CTRL", "FDR", "SDR"]:
    sel = np.nonzero((y == 1) | (D["group"] == g))[0]; ys = y[sel]; ss = s[sel]; Wg = dc.boot_counts(ys, 1000, 20261213); sub = {}
    mf = d14.make_metric_fn(ss, NS)
    for f, b in [("M3_B0+Hx+Kc+Kcs", "M1_B0+Hx+Kc"), ("M3_B0+Hx+Kc+Kcs", "M0_B0+Hx"), ("M1_B0+Hx+Kc", "M0_B0+Hx")]:
        af = np.array([mf(OOF[f][r][sel][:, None], ys[:, None])["strat"][0] for r in range(R)])
        ab = np.array([mf(OOF[b][r][sel][:, None], ys[:, None])["strat"][0] for r in range(R)])
        bf = np.mean([d14.boot_strat(OOF[f][r][sel], ys, Wg, ss, NS)[0] for r in range(R)], 0)
        bb = np.mean([d14.boot_strat(OOF[b][r][sel], ys, Wg, ss, NS)[0] for r in range(R)], 0)
        sub[f"{f}_vs_{b}_strat"] = {"auc_full": float(af.mean()), "auc_base": float(ab.mean()), "dAUC": float((af - ab).mean()),
                                    "dAUC_boot95": [float(np.nanpercentile(bf - bb, 2.5)), float(np.nanpercentile(bf - bb, 97.5))]}
    se1[f"T1D_vs_{g}(n={len(sel)})"] = sub
res["Se1_subgroup_eval_of_main_OOF"] = se1
res["hyper_real_column"] = d14.hyp_summary2(HYP)
res["seconds_per_fold_mean"] = float(np.mean(tf))
res["end"] = datetime.datetime.now().isoformat(timespec="seconds"); res["seconds_total"] = round(time.time() - T0, 1)
json.dump(res, open(os.path.join(dc.RES, f"D14_{TAG}_main_results.json"), "w"), indent=1)
np.savez_compressed(os.path.join(dc.RES, f"D14_{TAG}_main_oof.npz"), **{f"oof__{k}": v for k, v in OOF.items()}, rid=D["rid"], stratum=s)
np.savez_compressed(os.path.join(dc.WORK, f"d14_{TAG.lower()}_null_metric_matrices.npz"),
                    **{f"{nm}__{met}": v for nm, d in MET.items() for met, v in d.items()}, pbhx=pbhx, perm=perm, pbhs=pbhs,
                    cols_main=c_main, cols_hs=c_hs)
with open(os.path.join(dc.RES, f"D14_{TAG}_dauc_table.tsv"), "w") as fh:
    fh.write("contrast\tauc_full\tauc_base\tdAUC\trep_min\trep_max\tboot95_lo\tboot95_hi\tnull_P\tp_one_sided\tp_at_floor\tnull_mean\tnull_q95\tnull_q99\tp_holm\n")
    rowsout = list(P.items()) + [(f"Se_{c}_{st}", v) for c, d in se.items() for st, v in d.items()]
    for k, v in rowsout:
        fh.write(f"{k}\t{v['auc_full']:.4f}\t{v['auc_base']:.4f}\t{v['dAUC']:.4f}\t{v['dAUC_rep_min']:.4f}\t{v['dAUC_rep_max']:.4f}\t"
                 f"{v['dAUC_boot95'][0]:.4f}\t{v['dAUC_boot95'][1]:.4f}\t{v.get('null_P', '')}\t{v.get('p_one_sided', '')}\t"
                 f"{v.get('p_at_floor', '')}\t{v.get('null_mean', '')}\t{v.get('null_q95', '')}\t{v.get('null_q99', '')}\t{v.get('p_holm_S1to4', '')}\n")
print(json.dumps({k: res[k] for k in ["seconds_engine", "seconds_total", "pboot_models", "stratum_label_counts_descriptive"]}, indent=1))
print(json.dumps(dc.r4(res["single_model_auc_real"]), indent=0))
print(open(os.path.join(dc.RES, f"D14_{TAG}_dauc_table.tsv")).read())
print(json.dumps(dc.r4(se1), indent=1))
print(json.dumps({k: {kk: v[kk] for kk in ["lam_median", "n_at_lower_bound", "n_at_upper_bound", "weights_selected_counts"]} for k, v in res["hyper_real_column"].items()}, indent=0))
logf.close()
