#!/usr/bin/env python
"""D03 main run: T1D vs all negatives, models M0-M12 on identical folds (frozen plan D03_frozen_plan.md).
Usage: d03_run_main.py MODE R P_STRAT P_UNRES P_PB0 P_PBH
  MODE=timing -> runs repeat 0 only, writes timing JSON only (no AUCs printed/saved).
  MODE=full   -> full run, writes results.
Seeds: folds 20261211+r; bootstrap 20261213; strat perms 20261214; unrestricted 20261215; pboot B0+H 20261216;
pboot B0 20261217; thinning 20261212."""
import sys, os, json, time, datetime
import numpy as np
sys.path.insert(0, "/workspace/work/statistics")
import d03_common as dc
from sklearn.linear_model import LogisticRegression

MODE = sys.argv[1]; R = int(sys.argv[2]); PS = int(sys.argv[3]); PU = int(sys.argv[4]); PB0 = int(sys.argv[5]); PBH = int(sys.argv[6])
T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
logf = open(os.path.join(dc.WORK, f"d03_run_main_{MODE}.log"), "w")


def log(s):
    logf.write(s + "\n"); logf.flush()


D = dc.load_data(need_k3=True, need_thin=True)
n = D["n"]; y = D["y"]; rows = np.arange(n)
log(f"loaded {time.time() - T0:.1f}s thin_target={D['thin_target']}")
# ---- outcome columns ----
cols = [y[:, None]]
Ys = dc.strat_perms(y, D["strata"], PS, 20261214); cols.append(Ys)
rng = np.random.default_rng(20261215)
Yu = np.column_stack([rng.permutation(y) for _ in range(PU)]) if PU else np.zeros((n, 0)); cols.append(Yu)
Zg = dc.global_B0(D)
lr0 = LogisticRegression(C=1e6, max_iter=10000).fit(Zg[:, 1:], y)
p0 = lr0.predict_proba(Zg[:, 1:])[:, 1]
rng = np.random.default_rng(20261217); Yb0 = (rng.random((n, PB0)) < p0[:, None]).astype(float); cols.append(Yb0)
ZgH = dc.make_Z(D, "B0H", rows, rows)
lrH = LogisticRegression(C=1e6, max_iter=10000).fit(ZgH[:, 1:], y)
pH = lrH.predict_proba(ZgH[:, 1:])[:, 1]
rng = np.random.default_rng(20261216); YbH = (rng.random((n, PBH)) < pH[:, None]).astype(float); cols.append(YbH)
Yall = np.hstack(cols)
i0 = 1; strat = np.arange(i0, i0 + PS); i0 += PS
unres = np.arange(i0, i0 + PU); i0 += PU
pb0 = np.arange(i0, i0 + PB0); i0 += PB0
pbH = np.arange(i0, i0 + PBH)
sec = strat[:200]
colsets = {"prim": np.r_[0, strat, pb0], "marg": np.r_[0, unres], "hla": np.r_[0, pbH], "sec": np.r_[0, sec], "real": np.array([0])}
blocks = {"Kc": dc.KmerBlock(D["Cc"]), "Kf": dc.KmerBlock(D["Cf"]), "Kfull": dc.KmerBlock(D["Cfull"]),
          "Kthin": dc.KmerBlock(D["Cthin"]), "S": dc.SBlock(D), "S2": dc.SBlock(D, with_k2=True)}
models = [
    {"name": "M0_B0", "Z": "B0", "blocks": [], "cols": "prim"},
    {"name": "M1_Kc_only", "Z": "int", "blocks": ["Kc"], "cols": "marg"},
    {"name": "M2_B0+Kc", "Z": "B0", "blocks": ["Kc"], "cols": "prim"},
    {"name": "M3_B0+H", "Z": "B0H", "blocks": [], "cols": "hla"},
    {"name": "M4_B0+H+Kc", "Z": "B0H", "blocks": ["Kc"], "cols": "hla"},
    {"name": "M5_B0+S", "Z": "B0", "blocks": ["S"], "cols": "sec"},
    {"name": "M6_B0+S+Kc", "Z": "B0", "blocks": ["S", "Kc"], "cols": "sec"},
    {"name": "M7_B0+S2", "Z": "B0", "blocks": ["S2"], "cols": "sec"},
    {"name": "M8_B0+S2+Kc", "Z": "B0", "blocks": ["S2", "Kc"], "cols": "sec"},
    {"name": "M9_B0+Kf", "Z": "B0", "blocks": ["Kf"], "cols": "sec"},
    {"name": "M10_B0+Kf+Kc", "Z": "B0", "blocks": ["Kf", "Kc"], "cols": "sec"},
    {"name": "M11_B0+Kfull", "Z": "B0", "blocks": ["Kfull"], "cols": "real"},
    {"name": "M12_B0+Kthin", "Z": "B0", "blocks": ["Kthin"], "cols": "real"},
]
key = (y * 10 + D["ageband"]).astype(int)
folds = dc.make_folds(key, R, 20261211)
if MODE == "timing":
    folds = folds[:1]
log(f"setup done {time.time() - T0:.1f}s; Yall {Yall.shape}")
t1 = time.time()
AUC, OOF, HYP, tfold = dc.run_engine(D, rows, Yall, colsets, models, blocks, folds, log=log, logistic_ref=True)
t_engine = time.time() - t1
if MODE == "timing":
    out = {"start": start, "mode": "timing", "repeats_timed": 1, "seconds_engine_one_repeat": round(t_engine, 1),
           "seconds_per_fold": [round(x, 1) for x in tfold], "projected_full_seconds_R10": round(t_engine * 10, 0),
           "Yall_cols": int(Yall.shape[1]), "note": "timing only; no AUCs inspected or saved"}
    with open(os.path.join(dc.RES, "D03_timing_main.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1)); sys.exit(0)

# ---------------- summaries ----------------
W = dc.boot_counts(y, 1000, 20261213)
res = {"start": start, "R": R, "P_strat": PS, "P_unres": PU, "P_pboot_B0": PB0, "P_pboot_B0H": PBH,
       "seconds_engine": round(t_engine, 1), "n": int(n), "n_pos": int(y.sum())}
single = {}
for nm in AUC:
    cs = None
    if nm == "M1_Kc_only":
        cs = unres
    single[nm] = dc.summarize_single(AUC, OOF, nm, y, W, cs)
res["single_model_auc"] = single
pairs = {
    "PRIMARY_dAUC_M2_vs_M0_stratperm": ("M2_B0+Kc", "M0_B0", strat),
    "S3_dAUC_M2_vs_M0_pboot": ("M2_B0+Kc", "M0_B0", pb0),
    "S2_HLAcond_dAUC_M4_vs_M3_pboot": ("M4_B0+H+Kc", "M3_B0+H", pbH),
    "S4_H5_dAUC_M6_vs_M5": ("M6_B0+S+Kc", "M5_B0+S", sec),
    "S4_H5_dAUC_M8_vs_M7": ("M8_B0+S2+Kc", "M7_B0+S2", sec),
    "S4_H5_dAUC_M5_vs_M0(S_over_B0)": ("M5_B0+S", "M0_B0", sec),
    "S4_H5_dAUC_M7_vs_M0(S2_over_B0)": ("M7_B0+S2", "M0_B0", sec),
    "S5_H2_dAUC_M9_vs_M0(flank)": ("M9_B0+Kf", "M0_B0", sec),
    "S5_H2_dAUC_M10_vs_M9(central_beyond_flank)": ("M10_B0+Kf+Kc", "M9_B0+Kf", sec),
    "S5_H2_dAUC_M10_vs_M2(flank_beyond_central)": ("M10_B0+Kf+Kc", "M2_B0+Kc", sec),
    "Se4_dAUC_M11_vs_M0(all_positions)": ("M11_B0+Kfull", "M0_B0", None),
    "Se4_dAUC_M12_vs_M0(thinned_central)": ("M12_B0+Kthin", "M0_B0", None),
    "ref_dAUC_M3_vs_M0(HLA_over_B0)": ("M3_B0+H", "M0_B0", None),
    "ref_dAUC_M4_vs_M2(HLA_over_B0+Kc)": ("M4_B0+H+Kc", "M2_B0+Kc", None),
    "ref_M1_vs_M0(Konly_minus_B0)": ("M1_Kc_only", "M0_B0", None),
}
res["pairs"] = {k: dc.summarize_pair(AUC, OOF, f, b, y, W, cs) for k, (f, b, cs) in pairs.items()}
# Se1: OOF evaluation within negative subgroups
se1 = {}
for g in ["CTRL", "FDR", "SDR"]:
    sel = (y == 1) | (D["group"] == g)
    ys = y[sel]; Wg = dc.boot_counts(ys, 1000, 20261213)
    sub = {}
    for full, base in [("M2_B0+Kc", "M0_B0"), ("M1_Kc_only", "M0_B0")]:
        a_f = np.array([dc.auc_cols(OOF[full][r][sel][:, None], ys[:, None])[0] for r in range(R)])
        a_b = np.array([dc.auc_cols(OOF[base][r][sel][:, None], ys[:, None])[0] for r in range(R)])
        bf = np.mean([dc.boot_auc(OOF[full][r][sel], ys, Wg) for r in range(R)], 0)
        bb = np.mean([dc.boot_auc(OOF[base][r][sel], ys, Wg) for r in range(R)], 0)
        sub[f"{full}_vs_{base}"] = {"auc_full": float(a_f.mean()), "auc_base": float(a_b.mean()), "dAUC": float((a_f - a_b).mean()),
                                    "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))],
                                    "auc_full_boot95": [float(np.percentile(bf, 2.5)), float(np.percentile(bf, 97.5))]}
    se1[f"T1D_vs_{g}(n={int(sel.sum())})"] = sub
res["Se1_subgroup_eval_of_allneg_models"] = se1
# hyperparameters chosen (real column)
res["hyper_real_column"] = {k: {"theta": [h[0] for h in v], "lambda": [h[1] for h in v]} for k, v in HYP.items() if v}
res["parametric_null_models"] = {"B0_logistic_insample_auc": float(dc.auc_cols(p0[:, None], y[:, None])[0]),
                                 "B0H_logistic_insample_auc": float(dc.auc_cols(pH[:, None], y[:, None])[0])}
res["end"] = datetime.datetime.now().isoformat(timespec="seconds"); res["seconds_total"] = round(time.time() - T0, 1)
with open(os.path.join(dc.RES, "D03_main_cv_results.json"), "w") as fh:
    json.dump(res, fh, indent=1)
np.savez_compressed(os.path.join(dc.RES, "D03_main_oof_and_auc.npz"), **{f"oof__{k}": v for k, v in OOF.items()},
                    **{f"aucreal__{k}": v[:, 0] for k, v in AUC.items()}, rid=D["rid"])
np.savez_compressed(os.path.join(dc.WORK, "d03_main_null_auc_matrices.npz"), **{f"auc__{k}": v for k, v in AUC.items()},
                    strat=strat, unres=unres, pb0=pb0, pbH=pbH)
# flat table
with open(os.path.join(dc.RES, "D03_main_auc_table.tsv"), "w") as fh:
    fh.write("model\tauc_mean_over_repeats\tauc_min\tauc_max\tboot95_lo\tboot95_hi\n")
    for k, v in single.items():
        fh.write(f"{k}\t{v['auc_mean']:.4f}\t{v['auc_min']:.4f}\t{v['auc_max']:.4f}\t{v['auc_boot95'][0]:.4f}\t{v['auc_boot95'][1]:.4f}\n")
with open(os.path.join(dc.RES, "D03_main_dauc_table.tsv"), "w") as fh:
    fh.write("contrast\tauc_full\tauc_base\tdAUC_mean\tdAUC_rep_min\tdAUC_rep_max\tboot95_lo\tboot95_hi\tperm_P\tperm_p\tnull_mean\tnull_q95\n")
    for k, v in res["pairs"].items():
        fh.write(f"{k}\t{v['auc_full_mean']:.4f}\t{v['auc_base_mean']:.4f}\t{v['dAUC_mean_over_repeats']:.4f}\t{v['dAUC_per_repeat_min']:.4f}\t"
                 f"{v['dAUC_per_repeat_max']:.4f}\t{v['dAUC_boot95'][0]:.4f}\t{v['dAUC_boot95'][1]:.4f}\t{v.get('perm_P', '')}\t"
                 f"{v.get('perm_p_one_sided', '')}\t{v.get('null_dAUC_mean', '')}\t{v.get('null_dAUC_q95', '')}\n")
print(json.dumps({k: res[k] for k in ["seconds_engine", "seconds_total"]}, indent=1))
print(open(os.path.join(dc.RES, "D03_main_auc_table.tsv")).read())
print(open(os.path.join(dc.RES, "D03_main_dauc_table.tsv")).read())
print(json.dumps(res["Se1_subgroup_eval_of_allneg_models"], indent=1))
logf.close()
