#!/usr/bin/env python
"""D29 H12 PRIMARY (frozen plan results/statistics/D29_frozen_plan.md). Rows: CTRL (y=0) vs FDR (y=1) among label-negatives (564).
Models M0 B0, M1 B0+Kc, M2 B0+H, M3 B0+H+Kc, M4 B0+Hx, M5 B0+Hx+Kc, M6 B0+I, M7 B0+I+Kc, Kc-only (int+Kc, real column only).
Nulls: PA (age band x sex x depth tertile; seed 202612292) for P1/S2a/S3; PB (HLA DR3/DR4 stratum x age band; seed 202612293) for
P2/S1/S2b. Folds R x 5 StratifiedKFold key outcome x age band, seeds 202612290+r. Bootstrap B=1000 seed 202612291. Imprint inner
KFold seeds 202612295+10r+f.  Usage: d29_main.py {timing|full} R PA PB"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d29_common as c29
import numpy as np
from sklearn.metrics import roc_auc_score
dc = c29.dc; d14 = c29.d14

mode = sys.argv[1]; R = int(sys.argv[2]); PA = int(sys.argv[3]); PB = int(sys.argv[4])
T0 = time.time(); start = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
D = c29.load()
rows, y = c29.select_rows(D, ("FDR",))
n = len(rows)
D["Hrich"], D["Hrich_names"] = c29.hrich_for_rows(D, rows)
cellsA = c29.perm_cells_A(D, rows); cellsB = c29.perm_cells_B(D, rows)
YA = dc.strat_perms(y, cellsA, PA, 202612292); YB = dc.strat_perms(y, cellsB, PB, 202612293)
Yall = np.column_stack([y, YA, YB])
idxA = np.arange(1, 1 + PA); idxB = np.arange(1 + PA, 1 + PA + PB); allc = np.arange(Yall.shape[1])
folds = dc.make_folds((y * 10 + D["ageband"][rows]).astype(int), R, 202612290)
kb = dc.KmerBlock(D["Cc"])
desc = {"n_rows": int(n), "n_FDR": int(y.sum()), "n_CTRL": int((1 - y).sum()),
        "n_hla_all_empty": {"CTRL": int(D["hla_all_empty"][rows][y == 0].sum()), "FDR": int(D["hla_all_empty"][rows][y == 1].sum())},
        "n_Hrich_cols": int(D["Hrich"].shape[1]),
        "permcellsA_n_cells": int(len(np.unique(cellsA))), "permcellsA_n_informative_cells": int(sum(len(np.unique(y[cellsA == c])) == 2 for c in np.unique(cellsA))),
        "permcellsB_n_cells": int(len(np.unique(cellsB))), "permcellsB_n_informative_cells": int(sum(len(np.unique(y[cellsB == c])) == 2 for c in np.unique(cellsB))),
        "hla_stratum_counts_CTRL_FDR": {d14.STRATA_NAMES[k]: [int(((D["stratum"][rows] == k) & (y == 0)).sum()), int(((D["stratum"][rows] == k) & (y == 1)).sum())] for k in range(5)}}
g = D["hla_ident_group"][rows]; gs = {k: v for k, v in zip(*np.unique(g, return_counts=True))}
multi = [k for k, v in gs.items() if v > 1]
desc["hla_identical_components_multi_member_in_rows"] = int(len(multi))
desc["hla_identical_rows_in_multi_components"] = int(sum(gs[k] for k in multi))
desc["hla_identical_mixed_CTRL_FDR_components"] = int(sum(len(np.unique(y[g == k])) == 2 for k in multi))
print(json.dumps(desc), flush=True)

t1 = time.time()
ISC, idiag = c29.imprint_scores(D, rows, folds, kb, 202612295)
t_imp = time.time() - t1
print(f"imprint {t_imp:.1f}s", json.dumps(c29.r4(idiag)), flush=True)

spec = [("M0_B0", "B0", [], allc), ("M1_B0+Kc", "B0", ["Kc"], allc), ("M2_B0+H", "B0+H", [], allc), ("M3_B0+H+Kc", "B0+H", ["Kc"], allc),
        ("M4_B0+Hx", "B0+Hx", [], allc), ("M5_B0+Hx+Kc", "B0+Hx", ["Kc"], allc), ("M6_B0+I", "B0+I", [], allc),
        ("M7_B0+I+Kc", "B0+I", ["Kc"], allc), ("Kc_only", "int", ["Kc"], np.array([0]))]
mods = [{"name": a, "Z": b, "blocks": c, "cols": d} for a, b, c, d in spec]
Mb = {M["name"]: M for M in mods}
t2 = time.time()
MET, OOF, HYP, tfold = d14.run_engine2(D, rows, Yall, mods, {"Kc": kb}, folds, d14.pooled_metric_fn, log=lambda s: None,
                                       zextra=lambda r, f: ISC[(r, f)])
t_eng = time.time() - t2
print(f"engine {t_eng:.1f}s ({len(tfold)} folds)", flush=True)

W = dc.boot_counts(y, 1000, 202612291)
res = {"delegation": "D29", "mode": mode, "start_utc": start, "R": R, "PA": PA, "PB": PB, "desc": desc, "imprint_diag": idiag,
       "seconds_imprint": round(t_imp, 1), "seconds_engine": round(t_eng, 1),
       "seeds": {"folds": "202612290+r", "boot": 202612291, "permA": 202612292, "permB": 202612293, "imprint_inner": "202612295+10r+f"},
       "single_auc_real": {nm: [float(MET[nm]["pooled"][:, 0].mean()), float(MET[nm]["pooled"][:, 0].min()), float(MET[nm]["pooled"][:, 0].max())] for nm in MET}}
P = {}
P["P1_Kc_over_B0__permA"] = c29.pair(MET, OOF, Mb, "M1_B0+Kc", "M0_B0", y, W, idxA)
P["P2_Kc_beyond_B0+H__permB"] = c29.pair(MET, OOF, Mb, "M3_B0+H+Kc", "M2_B0+H", y, W, idxB)
P["P2ref_Kc_beyond_B0+H__permA(reference only)"] = c29.pair(MET, OOF, Mb, "M3_B0+H+Kc", "M2_B0+H", y, W, idxA)
P["S1_Kc_beyond_B0+Hx__permB"] = c29.pair(MET, OOF, Mb, "M5_B0+Hx+Kc", "M4_B0+Hx", y, W, idxB)
P["S2a_I_over_B0__permA"] = c29.pair(MET, OOF, Mb, "M6_B0+I", "M0_B0", y, W, idxA)
P["S2b_Kc_beyond_B0+I__permB"] = c29.pair(MET, OOF, Mb, "M7_B0+I+Kc", "M6_B0+I", y, W, idxB)
P["S3a_H_over_B0__permA"] = c29.pair(MET, OOF, Mb, "M2_B0+H", "M0_B0", y, W, idxA)
P["S3b_Hx_over_B0__permA"] = c29.pair(MET, OOF, Mb, "M4_B0+Hx", "M0_B0", y, W, idxA)
P["S3c_H+Kc_over_B0(desc)"] = c29.pair(MET, OOF, Mb, "M3_B0+H+Kc", "M0_B0", y, W, None)
res["pairs"] = P
bv = {nm: c29.boot_vec(OOF, nm, y, W) for nm in ["M0_B0", "M1_B0+Kc", "M2_B0+H", "M3_B0+H+Kc", "M4_B0+Hx", "M5_B0+Hx+Kc", "M6_B0+I"]}
dm = bv["M1_B0+Kc"] - bv["M0_B0"]
dH = bv["M3_B0+H+Kc"] - bv["M2_B0+H"]; dHx = bv["M5_B0+Hx+Kc"] - bv["M4_B0+Hx"]; dI = bv["M6_B0+I"] - bv["M0_B0"]
d_m = P["P1_Kc_over_B0__permA"]["dAUC"]
A = {}
for nm, num_b, key in [("A_H", dH, "P2_Kc_beyond_B0+H__permB"), ("A_Hx", dHx, "S1_Kc_beyond_B0+Hx__permB")]:
    ci, nfin = c29.ratio_ci(num_b, dm)
    A[nm] = {"point": 1 - P[key]["dAUC"] / d_m, "boot95": [1 - ci[1], 1 - ci[0]], "n_finite_boot": nfin,
             "boot_frac_marginal_le_0": float((dm <= 0).mean())}
ci, nfin = c29.ratio_ci(dI, dm)
A["imprint_share"] = {"point": P["S2a_I_over_B0__permA"]["dAUC"] / d_m, "boot95": ci, "n_finite_boot": nfin}
A["note"] = "ratios of AUC increments on matched baselines; percentile bootstrap over repertoires (paired; ignores training variability); unstable if marginal gain ~0"
res["attenuation"] = A
res["T1D_reference_saved_artifacts"] = {"D03_marginal_M2vsM0": 0.0392, "D03_marginal_boot95": [0.0267, 0.0527],
                                        "D03_HLAcond_M4vsM3": 0.0047, "D03_HLAcond_boot95": [0.0004, 0.0092], "D03_attenuation_H": 0.88,
                                        "D03_A3_Hrich_cond": -0.0011, "D14_imprint_share": 0.997, "D14_imprint_share_boot95": [0.777, 1.261],
                                        "source": "results/statistics/D03_key_results_and_deviations.json; D14_H9_imprint_results.json (no new T1D-label fitting)"}
p1 = P["P1_Kc_over_B0__permA"]; p2 = P["P2_Kc_beyond_B0+H__permB"]; aH = A["A_H"]["point"]
if p1["p_one_sided"] > 0.05:
    cat = "G1 No detectable marginal relative-vs-control k-mer separation"
elif p1["dAUC"] >= 0.010 and aH >= 0.5 and p2["p_one_sided"] > 0.05:
    cat = "G2 Detected and HLA-attenuated (corroborates genetic-background reading)"
elif p1["dAUC"] >= 0.010 and aH < 0.5 and p2["p_one_sided"] <= 0.05:
    cat = "G3 Detected and not attenuated (residual reading favoured)"
else:
    cat = "G4 Detected, attenuation indeterminate/partial (or detectable but small)"
res["decision_category_primary_before_modifiers"] = cat
res["hyper"] = d14.hyp_summary2(HYP)
# verification: engine AUC vs sklearn on saved OOF (real column)
mx = 0.0
for nm in MET:
    for r in range(R):
        mx = max(mx, abs(roc_auc_score(y, OOF[nm][r]) - MET[nm]["pooled"][r, 0]))
res["verify_max_abs_engine_vs_sklearn_auc"] = mx
res["verify_null_dAUC_means"] = {k: v.get("null_mean") for k, v in P.items()}
res["seconds_total"] = round(time.time() - T0, 1); res["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
tag = "D29_primary_results.json" if mode == "full" else "D29_timing_unit.json"
json.dump(res, open(os.path.join(dc.RES, tag), "w"), indent=1)
if mode == "full":
    nA = lambda f, b: np.nanmean(MET[f]["pooled"][:, c29.d14.colpos(Mb[f], idxA)], 0) - np.nanmean(MET[b]["pooled"][:, c29.d14.colpos(Mb[b], idxA)], 0)
    nB = lambda f, b: np.nanmean(MET[f]["pooled"][:, c29.d14.colpos(Mb[f], idxB)], 0) - np.nanmean(MET[b]["pooled"][:, c29.d14.colpos(Mb[b], idxB)], 0)
    np.savez_compressed("/workspace/work/statistics/d29_primary_oof.npz", rows=rows, y=y, rid=D["rid"][rows],
                        **{f"oof_{k}": v for k, v in OOF.items()},
                        null_P1_permA=nA("M1_B0+Kc", "M0_B0"), null_P2_permB=nB("M3_B0+H+Kc", "M2_B0+H"),
                        null_S1_permB=nB("M5_B0+Hx+Kc", "M4_B0+Hx"), null_S3a_permA=nA("M2_B0+H", "M0_B0"),
                        boot_dAUC_marg=dm, boot_dAUC_H=dH, boot_dAUC_Hx=dHx, boot_dAUC_I=dI)
print(json.dumps(c29.r4({k: {kk: v[kk] for kk in ["auc_base", "auc_full", "dAUC", "dAUC_boot95"] + (["p_one_sided", "null_q95"] if "p_one_sided" in v else [])} for k, v in P.items()}), indent=0))
print(json.dumps(c29.r4(A)), "\n", cat, "\nverify", mx, "\nseconds", res["seconds_total"], flush=True)
