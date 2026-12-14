#!/usr/bin/env python
"""D08 Part B: H6 main run (frozen plan D08_frozen_plan.md). T1D vs all negatives, models E0-E17 on identical folds.
Usage: d08_h6_main.py MODE R P_HX P_STRAT P_H P_HR   (MODE = timing -> repeat 0 only, timing JSON only, no AUCs)
Seeds: folds 20261211+r; bootstrap 20261213; thinning 20261243; t1-matched 20261244; pboot Hx 20261245; pboot H 20261246;
pboot Hrich 20261247; strat perms 20261248."""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np

MODE = sys.argv[1]; R = int(sys.argv[2]); PHX = int(sys.argv[3]); PS = int(sys.argv[4]); PH = int(sys.argv[5]); PHR = int(sys.argv[6])
T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
logf = open(os.path.join(dc.WORK, f"d08_h6_main_{MODE}.log"), "w")


def log(s):
    logf.write(s + "\n"); logf.flush()


D = dc.load_data(need_k3=True, need_exp=True, need_S=False)
n = D["n"]; y = D["y"]; rows = np.arange(n)
log(f"loaded {time.time() - T0:.1f}s thin_target={D['thin_target']}")
Yhx, info_hx = dc.pboot(D, "B0e+Hx", y, PHX, 20261245)
Ys = dc.strat_perms(y, D["strata"], PS, 20261248)
Yh, info_h = dc.pboot(D, "B0e+H", y, PH, 20261246)
Yhr, info_hr = dc.pboot(D, "B0e+Hrich", y, PHR, 20261247)
Yall = np.hstack([y[:, None], Yhx, Ys, Yh, Yhr])
i0 = 1
pbhx = np.arange(i0, i0 + PHX); i0 += PHX
strat = np.arange(i0, i0 + PS); i0 += PS
pbh = np.arange(i0, i0 + PH); i0 += PH
pbhr = np.arange(i0, i0 + PHR)
colsets = {"prim": np.r_[0, pbhx, strat], "hxsec": np.r_[0, pbhx[:200]], "marg": np.r_[0, strat], "margsec": np.r_[0, strat[:200]],
           "h": np.r_[0, pbh], "hr": np.r_[0, pbhr], "real": np.array([0])}
blocks = {"Kc": dc.KmerBlock(D["Cc"]), "Kexp": dc.KmerBlock(D["Cexp"]), "Kt1m": dc.KmerBlock(D["Ct1m"]),
          "Kexpw": dc.KmerBlock(D["Cexpw"]), "Kt3": dc.KmerBlock(D["Ct3"]), "Kthin": dc.KmerBlock(D["Cexp_thin"])}
models = [
    {"name": "E0_B0e", "Z": "B0e", "blocks": [], "cols": "marg"},
    {"name": "E1_B0e+Kexp", "Z": "B0e", "blocks": ["Kexp"], "cols": "marg"},
    {"name": "E2_B0e+Hx", "Z": "B0e+Hx", "blocks": [], "cols": "prim"},
    {"name": "E3_B0e+Hx+Kexp", "Z": "B0e+Hx", "blocks": ["Kexp"], "cols": "prim"},
    {"name": "E4_B0e+Hx+Kc", "Z": "B0e+Hx", "blocks": ["Kc"], "cols": "hxsec"},
    {"name": "E5_B0e+Hx+Kc+Kexp", "Z": "B0e+Hx", "blocks": ["Kc", "Kexp"], "cols": "hxsec"},
    {"name": "E6_B0e+Kc", "Z": "B0e", "blocks": ["Kc"], "cols": "margsec"},
    {"name": "E7_B0e+Kc+Kexp", "Z": "B0e", "blocks": ["Kc", "Kexp"], "cols": "margsec"},
    {"name": "E8_B0e+H", "Z": "B0e+H", "blocks": [], "cols": "h"},
    {"name": "E9_B0e+H+Kexp", "Z": "B0e+H", "blocks": ["Kexp"], "cols": "h"},
    {"name": "E10_B0e+Hrich", "Z": "B0e+Hrich", "blocks": [], "cols": "hr"},
    {"name": "E11_B0e+Hrich+Kexp", "Z": "B0e+Hrich", "blocks": ["Kexp"], "cols": "hr"},
    {"name": "E12_B0e+Hx+Kt1m", "Z": "B0e+Hx", "blocks": ["Kt1m"], "cols": "hxsec"},
    {"name": "E13_B0e+Hx+Kexp_w", "Z": "B0e+Hx", "blocks": ["Kexpw"], "cols": "hxsec"},
    {"name": "E14_B0e+Hx+Kexp_t3", "Z": "B0e+Hx", "blocks": ["Kt3"], "cols": "hxsec"},
    {"name": "E15_B0e+Hx+Kexp_thin", "Z": "B0e+Hx", "blocks": ["Kthin"], "cols": "hxsec"},
    {"name": "E16_Kexp_only", "Z": "int", "blocks": ["Kexp"], "cols": "real"},
    {"name": "E17_B0", "Z": "B0", "blocks": [], "cols": "real"},
]
key = (y * 10 + D["ageband"]).astype(int)
folds = dc.make_folds(key, R, 20261211)
if MODE == "timing":
    folds = folds[:1]
log(f"setup done {time.time() - T0:.1f}s; Yall {Yall.shape}")
t1 = time.time()
AUC, OOF, HYP, tfold = dc.run_engine(D, rows, Yall, colsets, models, blocks, folds, log=log)
t_engine = time.time() - t1
if MODE == "timing":
    out = {"start": start, "mode": "timing", "seconds_engine_one_repeat": round(t_engine, 1), "seconds_per_fold": [round(x, 1) for x in tfold],
           "projected_full_seconds_R10": round(t_engine * 10, 0), "Yall_cols": int(Yall.shape[1]), "note": "timing only; no AUCs inspected or saved"}
    json.dump(out, open(os.path.join(dc.WORK, "d08_h6_timing.json"), "w"), indent=1)
    print(json.dumps(out, indent=1)); sys.exit(0)

W = dc.boot_counts(y, 1000, 20261213)
res = {"start": start, "R": R, "P_pboot_Hx": PHX, "P_strat": PS, "P_pboot_H": PH, "P_pboot_Hrich": PHR, "seconds_engine": round(t_engine, 1),
       "n": int(n), "n_pos": int(y.sum()), "thin_target_Kexp": int(D["thin_target"]),
       "pboot_models": {"B0e+Hx": info_hx, "B0e+H": info_h, "B0e+Hrich": info_hr}}
res["single_model_auc"] = {k: dc.summarize_single(AUC, OOF, k, y, W) for k in AUC}
pairs = {
    "PRIMARY_H6_E3_vs_E2_pbootHx": ("E3_B0e+Hx+Kexp", "E2_B0e+Hx", pbhx),
    "PRIMARY_H6_E3_vs_E2_stratperm_reference": ("E3_B0e+Hx+Kexp", "E2_B0e+Hx", strat),
    "B1_marginal_E1_vs_E0_stratperm": ("E1_B0e+Kexp", "E0_B0e", strat),
    "B2_beyondKc_HxCond_E5_vs_E4_pbootHx200": ("E5_B0e+Hx+Kc+Kexp", "E4_B0e+Hx+Kc", pbhx[:200]),
    "B2_beyondKc_marginal_E7_vs_E6_strat200": ("E7_B0e+Kc+Kexp", "E6_B0e+Kc", strat[:200]),
    "B3_Kexp_vs_depthmatched_singletons_E3_vs_E12": ("E3_B0e+Hx+Kexp", "E12_B0e+Hx+Kt1m", pbhx[:200]),
    "B3_ref_singletons_HxCond_E12_vs_E2_pbootHx200": ("E12_B0e+Hx+Kt1m", "E2_B0e+Hx", pbhx[:200]),
    "B4_coarseH_E9_vs_E8_pbootH": ("E9_B0e+H+Kexp", "E8_B0e+H", pbh),
    "B4_HrichOnly_E11_vs_E10_pbootHrich": ("E11_B0e+Hrich+Kexp", "E10_B0e+Hrich", pbhr),
    "B5_weighted_E13_vs_E2_pbootHx200": ("E13_B0e+Hx+Kexp_w", "E2_B0e+Hx", pbhx[:200]),
    "B5_t3_E14_vs_E2_pbootHx200": ("E14_B0e+Hx+Kexp_t3", "E2_B0e+Hx", pbhx[:200]),
    "B5_thinned_E15_vs_E2_pbootHx200": ("E15_B0e+Hx+Kexp_thin", "E2_B0e+Hx", pbhx[:200]),
    "ref_Kc_HxCond_E4_vs_E2_pbootHx200": ("E4_B0e+Hx+Kc", "E2_B0e+Hx", pbhx[:200]),
    "ref_Kc_marginal_E6_vs_E0_strat200": ("E6_B0e+Kc", "E0_B0e", strat[:200]),
    "ref_Hx_over_B0e_E2_vs_E0": ("E2_B0e+Hx", "E0_B0e", None),
    "ref_B0e_vs_B0_E0_vs_E17": ("E0_B0e", "E17_B0", None),
    "ref_Kexp_only_vs_B0e_E16_vs_E0": ("E16_Kexp_only", "E0_B0e", None),
}
res["pairs"] = {k: dc.summarize_pair(AUC, OOF, f, b, y, W, cs) for k, (f, b, cs) in pairs.items()}
# Se1: evaluation of main OOF within negative subgroups
se1 = {}
for g in ["CTRL", "FDR", "SDR"]:
    sel = (y == 1) | (D["group"] == g); ys = y[sel]; Wg = dc.boot_counts(ys, 1000, 20261213); sub = {}
    for full, base in [("E3_B0e+Hx+Kexp", "E2_B0e+Hx"), ("E1_B0e+Kexp", "E0_B0e")]:
        a_f = np.array([dc.auc_cols(OOF[full][r][sel][:, None], ys[:, None])[0] for r in range(R)])
        a_b = np.array([dc.auc_cols(OOF[base][r][sel][:, None], ys[:, None])[0] for r in range(R)])
        bf = np.mean([dc.boot_auc(OOF[full][r][sel], ys, Wg) for r in range(R)], 0)
        bb = np.mean([dc.boot_auc(OOF[base][r][sel], ys, Wg) for r in range(R)], 0)
        sub[f"{full}_vs_{base}"] = {"auc_full": float(a_f.mean()), "auc_base": float(a_b.mean()), "dAUC": float((a_f - a_b).mean()),
                                    "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))]}
    se1[f"T1D_vs_{g}(n={int(sel.sum())})"] = sub
res["Se1_subgroup_eval_of_main_OOF"] = se1
res["hyper_real_column"] = dc.hyp_summary(HYP)
res["end"] = datetime.datetime.now().isoformat(timespec="seconds"); res["seconds_total"] = round(time.time() - T0, 1)
json.dump(res, open(os.path.join(dc.RES, "D08_H6_main_results.json"), "w"), indent=1)
np.savez_compressed(os.path.join(dc.RES, "D08_H6_main_oof.npz"), **{f"oof__{k}": v for k, v in OOF.items()},
                    **{f"aucreal__{k}": v[:, 0] for k, v in AUC.items()}, rid=D["rid"])
np.savez_compressed(os.path.join(dc.WORK, "d08_h6_null_auc_matrices.npz"), **{f"auc__{k}": v for k, v in AUC.items()},
                    pbhx=pbhx, strat=strat, pbh=pbh, pbhr=pbhr)
with open(os.path.join(dc.RES, "D08_H6_dauc_table.tsv"), "w") as fh:
    fh.write("contrast\tauc_full\tauc_base\tdAUC_mean\tdAUC_rep_min\tdAUC_rep_max\tboot95_lo\tboot95_hi\tnull_P\tp_one_sided\tp_at_floor\tnull_mean\tnull_q95\tnull_q99\n")
    for k, v in res["pairs"].items():
        fh.write(f"{k}\t{v['auc_full_mean']:.4f}\t{v['auc_base_mean']:.4f}\t{v['dAUC_mean_over_repeats']:.4f}\t{v['dAUC_per_repeat_min']:.4f}\t"
                 f"{v['dAUC_per_repeat_max']:.4f}\t{v['dAUC_boot95'][0]:.4f}\t{v['dAUC_boot95'][1]:.4f}\t{v.get('perm_P', '')}\t"
                 f"{v.get('perm_p_one_sided', '')}\t{v.get('p_at_floor', '')}\t{v.get('null_dAUC_mean', '')}\t{v.get('null_dAUC_q95', '')}\t{v.get('null_dAUC_q99', '')}\n")
with open(os.path.join(dc.RES, "D08_H6_auc_table.tsv"), "w") as fh:
    fh.write("model\tauc_mean\tauc_min\tauc_max\tboot95_lo\tboot95_hi\n")
    for k, v in res["single_model_auc"].items():
        fh.write(f"{k}\t{v['auc_mean']:.4f}\t{v['auc_min']:.4f}\t{v['auc_max']:.4f}\t{v['auc_boot95'][0]:.4f}\t{v['auc_boot95'][1]:.4f}\n")
print(json.dumps({k: res[k] for k in ["seconds_engine", "seconds_total", "pboot_models"]}, indent=1))
print(open(os.path.join(dc.RES, "D08_H6_auc_table.tsv")).read())
print(open(os.path.join(dc.RES, "D08_H6_dauc_table.tsv")).read())
print(json.dumps(dc.r4(se1), indent=1))
print(json.dumps(res["hyper_real_column"], indent=1))
logf.close()
