#!/usr/bin/env python
"""D24 A1 (POST-HOC CORRECTION of reviewed D08, per D23 M-a): descriptive marginal model E18 = B0e + Kt1m
(depth-matched singleton central 3-mers, rebuilt exactly as D08, seed 20261244) vs E0 (B0e) and E1 (B0e+Kexp).
Same engine/folds/bootstrap/strat-perm columns as D08 B1 (folds 20261211+r, R=10; bootstrap 20261213; strat perms
P=1000 seed 20261248). Plan: results/statistics/D24_frozen_plan.md (A1). Output: results/statistics/D24_A1_E18_results.json"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np

T0 = time.time(); start = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
D = dc.load_data(need_k3=True, need_exp=True, need_S=False)
t_load = time.time() - T0
n = D["n"]; y = D["y"]; rows = np.arange(n)
Ys = dc.strat_perms(y, D["strata"], 1000, 20261248)
Yall = np.hstack([y[:, None], Ys])
strat = np.arange(1, 1001)
colsets = {"marg": np.r_[0, strat]}
blocks = {"Kc": dc.KmerBlock(D["Cc"]), "Kexp": dc.KmerBlock(D["Cexp"]), "Kt1m": dc.KmerBlock(D["Ct1m"])}
models = [{"name": "E0_B0e", "Z": "B0e", "blocks": [], "cols": "marg"},
          {"name": "E1_B0e+Kexp", "Z": "B0e", "blocks": ["Kexp"], "cols": "marg"},
          {"name": "E18_B0e+Kt1m", "Z": "B0e", "blocks": ["Kt1m"], "cols": "marg"},
          {"name": "E6_B0e+Kc", "Z": "B0e", "blocks": ["Kc"], "cols": "marg"}]
key = (y * 10 + D["ageband"]).astype(int)
folds = dc.make_folds(key, 10, 20261211)
t1 = time.time()
AUC, OOF, HYP, tf = dc.run_engine(D, rows, Yall, colsets, models, blocks, folds, log=lambda s: None)
t_eng = time.time() - t1
W = dc.boot_counts(y, 1000, 20261213)
res = {"start_utc": start, "status": "POST-HOC CORRECTION (D23 M-a); descriptive", "seconds_load_incl_Kt1m_rebuild": round(t_load, 1),
       "seconds_engine": round(t_eng, 1), "Kt1m_total_equals_Kexp_total_per_repertoire": bool(np.array_equal(D["Ct1m"].sum(1), D["Cexp"].sum(1))),
       "Kt1m_min_total": float(D["Ct1m"].sum(1).min()), "Kt1m_median_total": float(np.median(D["Ct1m"].sum(1))),
       "single_model_auc": {k: dc.summarize_single(AUC, OOF, k, y, W) for k in AUC}}
pairs = {"verify_D08_B1_E1_vs_E0_stratperm": ("E1_B0e+Kexp", "E0_B0e", strat),
         "A1_E18_vs_E0_stratperm": ("E18_B0e+Kt1m", "E0_B0e", strat),
         "A1_E1_vs_E18_paired_boot_only": ("E1_B0e+Kexp", "E18_B0e+Kt1m", None),
         "ref_E6_vs_E0_stratperm": ("E6_B0e+Kc", "E0_B0e", strat),
         "ref_E6_vs_E18_paired_boot_only": ("E6_B0e+Kc", "E18_B0e+Kt1m", None)}
res["pairs"] = {k: dc.summarize_pair(AUC, OOF, f, b, y, W, cs) for k, (f, b, cs) in pairs.items()}
# fraction of the Kexp marginal gain reproduced by Kt1m, with paired bootstrap CI
bm = {k: np.mean([dc.boot_auc(OOF[k][r], y, W) for r in range(10)], 0) for k in ["E0_B0e", "E1_B0e+Kexp", "E18_B0e+Kt1m"]}
g1 = bm["E1_B0e+Kexp"] - bm["E0_B0e"]; g18 = bm["E18_B0e+Kt1m"] - bm["E0_B0e"]
ratio_obs = res["pairs"]["A1_E18_vs_E0_stratperm"]["dAUC_mean_over_repeats"] / res["pairs"]["verify_D08_B1_E1_vs_E0_stratperm"]["dAUC_mean_over_repeats"]
ok = g1 > 0.002
res["ratio_E18gain_over_E1gain"] = {"point": ratio_obs, "boot_q025_q975_where_E1gain>0.002": [float(np.percentile(g18[ok] / g1[ok], 2.5)), float(np.percentile(g18[ok] / g1[ok], 97.5))],
                                    "n_boot_used": int(ok.sum())}
# subgroup evaluation (descriptive, as D08 Se1)
se = {}
for g in ["CTRL", "FDR", "SDR"]:
    sel = (y == 1) | (D["group"] == g); ys = y[sel]; Wg = dc.boot_counts(ys, 1000, 20261213); sub = {}
    for full, base in [("E1_B0e+Kexp", "E0_B0e"), ("E18_B0e+Kt1m", "E0_B0e"), ("E1_B0e+Kexp", "E18_B0e+Kt1m")]:
        a_f = np.array([dc.auc_cols(OOF[full][r][sel][:, None], ys[:, None])[0] for r in range(10)])
        a_b = np.array([dc.auc_cols(OOF[base][r][sel][:, None], ys[:, None])[0] for r in range(10)])
        bf = np.mean([dc.boot_auc(OOF[full][r][sel], ys, Wg) for r in range(10)], 0)
        bb = np.mean([dc.boot_auc(OOF[base][r][sel], ys, Wg) for r in range(10)], 0)
        sub[f"{full}_vs_{base}"] = {"dAUC": float((a_f - a_b).mean()), "boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))]}
    se[f"T1D_vs_{g}(n={int(sel.sum())})"] = sub
res["subgroup_eval_descriptive"] = se
res["hyper_real_column"] = dc.hyp_summary(HYP)
# verification against D08 saved real-column AUCs
d08 = np.load("/workspace/results/statistics/D08_H6_main_oof.npz")
res["verify_vs_D08_saved"] = {"E0_max_abs_diff_auc": float(np.abs(AUC["E0_B0e"][:, 0] - d08["aucreal__E0_B0e"]).max()),
                              "E1_max_abs_diff_auc": float(np.abs(AUC["E1_B0e+Kexp"][:, 0] - d08["aucreal__E1_B0e+Kexp"]).max()),
                              "E6_max_abs_diff_auc": float(np.abs(AUC["E6_B0e+Kc"][:, 0] - d08["aucreal__E6_B0e+Kc"]).max()),
                              "E1_oof_max_abs_diff": float(np.abs(OOF["E1_B0e+Kexp"] - d08["oof__E1_B0e+Kexp"]).max())}
res["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"); res["seconds_total"] = round(time.time() - T0, 1)
json.dump(res, open(os.path.join(dc.RES, "D24_A1_E18_results.json"), "w"), indent=1)
np.savez_compressed(os.path.join(dc.WORK, "d24_a1_oof_auc.npz"), **{f"oof__{k}": v for k, v in OOF.items()}, **{f"auc__{k}": v for k, v in AUC.items()})
print(json.dumps(dc.r4({k: res[k] for k in ["seconds_load_incl_Kt1m_rebuild", "seconds_engine", "Kt1m_total_equals_Kexp_total_per_repertoire",
                                            "verify_vs_D08_saved", "ratio_E18gain_over_E1gain"]}), indent=1))
for k, v in res["pairs"].items():
    print(k, json.dumps(dc.r4({kk: v[kk] for kk in v if kk in ("auc_full_mean", "auc_base_mean", "dAUC_mean_over_repeats", "dAUC_boot95", "perm_p_one_sided", "null_dAUC_q95")})))
print(json.dumps(dc.r4(se), indent=0))
print(json.dumps({k: (v["lam_median"], v["n_at_upper_bound"], v["n_at_lower_bound"]) for k, v in res["hyper_real_column"].items()}))
