#!/usr/bin/env python
"""D08 Part B sensitivities (frozen plan): R=5 (seeds 20261211+r) refits of E0,E1,E2,E3 in T1D vs CTRL, T1D vs FDR, age<20;
grouped CV on HLA-identical components; label-free (w.r.t. disease) positive control among negatives with HLA-marker outcomes
(Kexp-only, Kt1m-only, Kc-only; B0e vs B0e+Kexp). Bootstrap CIs (B=1000, seed 20261213); no nulls (descriptive)."""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
D = dc.load_data(need_k3=True, need_exp=True, need_S=False)
n = D["n"]; y = D["y"]
blocks = {"Kexp": dc.KmerBlock(D["Cexp"]), "Kt1m": dc.KmerBlock(D["Ct1m"]), "Kc": dc.KmerBlock(D["Cc"])}
mods = [{"name": "E0_B0e", "Z": "B0e", "blocks": [], "cols": "real"}, {"name": "E1_B0e+Kexp", "Z": "B0e", "blocks": ["Kexp"], "cols": "real"},
        {"name": "E2_B0e+Hx", "Z": "B0e+Hx", "blocks": [], "cols": "real"}, {"name": "E3_B0e+Hx+Kexp", "Z": "B0e+Hx", "blocks": ["Kexp"], "cols": "real"}]


def run(rows, yy, models, groups=None, key=None, R=5):
    key = (yy * 10 + D["ageband"][rows]).astype(int) if key is None else key
    folds = dc.make_folds(key, R, 20261211, groups=groups)
    AUC, OOF, HYP, _ = dc.run_engine(D, rows, yy[:, None], {"real": np.array([0])}, models, blocks, folds, log=lambda s: None)
    W = dc.boot_counts(yy, 1000, 20261213)
    return AUC, OOF, HYP, W


def pair(AUC, OOF, f, b, yy, W):
    r = dc.summarize_pair(AUC, OOF, f, b, yy, W)
    return {"auc_full": r["auc_full_mean"], "auc_base": r["auc_base_mean"], "dAUC": r["dAUC_mean_over_repeats"],
            "dAUC_rep_range": [r["dAUC_per_repeat_min"], r["dAUC_per_repeat_max"]], "dAUC_boot95": r["dAUC_boot95"]}


out = {"start": start, "status": "pre-specified sensitivity (descriptive, no nulls)"}
sub = {}
for lab, sel in [("T1D_vs_CTRL", (y == 1) | (D["group"] == "CTRL")), ("T1D_vs_FDR", (y == 1) | (D["group"] == "FDR")), ("age_lt20", D["age"] < 20)]:
    rows = np.nonzero(sel)[0]; yy = y[rows]
    AUC, OOF, HYP, W = run(rows, yy, mods)
    sub[lab] = {"n": int(len(rows)), "n_pos": int(yy.sum()), "HxCond_E3_vs_E2": pair(AUC, OOF, "E3_B0e+Hx+Kexp", "E2_B0e+Hx", yy, W),
                "marginal_E1_vs_E0": pair(AUC, OOF, "E1_B0e+Kexp", "E0_B0e", yy, W),
                "Hx_over_B0e_E2_vs_E0": pair(AUC, OOF, "E2_B0e+Hx", "E0_B0e", yy, W), "hyper": dc.hyp_summary(HYP)}
rows = np.arange(n)
AUC, OOF, HYP, W = run(rows, y, mods, groups=D["hla_ident_group"], key=y.astype(int))
sub["grouped_cv_hla_identical"] = {"n": n, "HxCond_E3_vs_E2": pair(AUC, OOF, "E3_B0e+Hx+Kexp", "E2_B0e+Hx", y, W),
                                   "marginal_E1_vs_E0": pair(AUC, OOF, "E1_B0e+Kexp", "E0_B0e", y, W), "hyper": dc.hyp_summary(HYP)}
out["subsets_and_grouped"] = sub
out["seconds_subsets"] = round(time.time() - T0, 1)
pc = {}
pmods = [{"name": "B0e", "Z": "B0e", "blocks": [], "cols": "real"}, {"name": "B0e+Kexp", "Z": "B0e", "blocks": ["Kexp"], "cols": "real"},
         {"name": "Kexp_only", "Z": "int", "blocks": ["Kexp"], "cols": "real"}, {"name": "Kt1m_only", "Z": "int", "blocks": ["Kt1m"], "cols": "real"},
         {"name": "Kc_only", "Z": "int", "blocks": ["Kc"], "cols": "real"}]
for m in ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQB1*06:02(protective)"]:
    v = D["mk"][m]; sel = np.nonzero((y == 0) & (v != -1))[0]; ym = (v[sel] == 1).astype(float)
    key = (ym * 10 + D["ageband"][sel]).astype(int)
    AUC, OOF, HYP, W = run(sel, ym, pmods, key=key)
    pc[m] = {"n": int(len(sel)), "n_pos": int(ym.sum()),
             **{f"AUC_{k}": dc.summarize_single(AUC, OOF, k, ym, W) for k in ["Kexp_only", "Kt1m_only", "Kc_only", "B0e"]},
             "B0e_vs_B0e+Kexp": pair(AUC, OOF, "B0e+Kexp", "B0e", ym, W),
             "Kexp_only_minus_Kt1m_only": pair(AUC, OOF, "Kexp_only", "Kt1m_only", ym, W), "hyper": dc.hyp_summary(HYP)}
out["posctrl_negatives_HLA_marker"] = pc
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds"] = round(time.time() - T0, 1)
json.dump(out, open(os.path.join(dc.RES, "D08_H6_sensitivity_posctrl.json"), "w"), indent=1)
brief = {k: {kk: (dc.r4(vv) if kk != "hyper" else {m: (h["n_at_lower_bound"], h["n_at_upper_bound"]) for m, h in vv.items()}) for kk, vv in v.items()} for k, v in sub.items()}
print(json.dumps(brief, indent=1))
for m, v in pc.items():
    print(m, v["n"], v["n_pos"], {k: dc.r4(v[k]["auc_mean"]) for k in ["AUC_Kexp_only", "AUC_Kt1m_only", "AUC_Kc_only", "AUC_B0e"]},
          {k: dc.r4(v[k]["auc_boot95"]) for k in ["AUC_Kexp_only", "AUC_Kt1m_only", "AUC_Kc_only"]},
          "B0e->B0e+Kexp", dc.r4(v["B0e_vs_B0e+Kexp"]), "Kexp-Kt1m", dc.r4(v["Kexp_only_minus_Kt1m_only"]["dAUC"]), dc.r4(v["Kexp_only_minus_Kt1m_only"]["dAUC_boot95"]),
          {mm: (h["n_at_lower_bound"], h["n_at_upper_bound"]) for mm, h in v["hyper"].items()})
print("seconds", out["seconds"])
