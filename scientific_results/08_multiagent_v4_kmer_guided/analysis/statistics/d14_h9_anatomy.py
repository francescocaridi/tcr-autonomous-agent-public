#!/usr/bin/env python
"""D14 H9 (frozen plan): anatomy of the HLA imprint among NEGATIVES (label used only to select negatives; T1D never a target).
Targets: DR3_any, DR4_any, DQB1*06:02 (class II primary set); A*02:01, DPB1*04:01 (comparators; raw-code decoding unverified).
Blocks G (length+V+J), S (G+1-mers), Kf (flank 3-mers), Kc (central trim-4), Kd (deep-central CENT). Z = B0. R=5 x 5-fold
(seeds 20261211+r; key target x age band). Bootstrap B=1000 seed 20261213. Grouped CV (HLA-identical components) R=3 for class II.
Checkpoint after each target: results/statistics/D14_H9_anatomy_results.json (status field)."""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d14_common as d14
import d08_common as dc
import numpy as np

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
D = d14.load_all(need_S=True)
n = D["n"]; y = D["y"]; neg = y == 0
blocks = {"G": d14.GBlock(D), "S": dc.SBlock(D), "Kf": dc.KmerBlock(D["Cf"]), "Kc": dc.KmerBlock(D["Cc"]), "Kd": dc.KmerBlock(D["Cd"])}
c0 = np.array([0])
base_models = [("B0", "B0", []), ("G", "B0", ["G"]), ("S", "B0", ["S"]), ("Kf", "B0", ["Kf"]), ("Kc", "B0", ["Kc"]), ("Kd", "B0", ["Kd"]),
               ("S+Kf", "B0", ["S", "Kf"]), ("S+Kf+Kd", "B0", ["S", "Kf", "Kd"]), ("S+Kf+Kc", "B0", ["S", "Kf", "Kc"]), ("S+Kc", "B0", ["S", "Kc"]),
               ("Kf+Kd", "B0", ["Kf", "Kd"]), ("G+Kd", "B0", ["G", "Kd"])]
comp_models = [("H", "B0+H", []), ("H+Kc", "B0+H", ["Kc"])]
TARGETS = ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQB1*06:02(protective)", "A*02:01(A_201)", "DPB1*04:01(DPB1_401)"]
CLASS2 = TARGETS[:3]
CONTRASTS = {"PRIMARY_Kd_beyond_S+Kf": ("S+Kf+Kd", "S+Kf"), "Kc_beyond_S+Kf": ("S+Kf+Kc", "S+Kf"), "Kc_beyond_S": ("S+Kc", "S"),
             "Kd_beyond_Kf": ("Kf+Kd", "Kf"), "Kd_beyond_G": ("G+Kd", "G"), "germline_beyond_Kd(S+Kf+Kd_vs_Kd)": ("S+Kf+Kd", "Kd"),
             "Kf_beyond_S": ("S+Kf", "S"), "S_beyond_G": ("S", "G"), "Kc_minus_Kd": ("Kc", "Kd"), "G_over_B0": ("G", "B0")}
out = {"start": start, "status": "in progress", "targets": {}}
path = os.path.join(dc.RES, "D14_H9_anatomy_results.json")
for tg in TARGETS:
    t1 = time.time()
    v = D["mk"][tg]; r_ = np.nonzero(neg & (v != -1))[0]; T = (v[r_] == 1).astype(float)
    mods = [{"name": nm, "Z": z, "blocks": b, "cols": c0} for nm, z, b in base_models + (comp_models if tg not in CLASS2 else [])]
    Mb = {M["name"]: M for M in mods}
    folds = dc.make_folds((T * 10 + D["ageband"][r_]).astype(int), 5, 20261211)
    MET, OOF, HYP, _ = d14.run_engine2(D, r_, T[:, None], mods, blocks, folds, d14.pooled_metric_fn, log=lambda x: None)
    W = dc.boot_counts(T, 1000, 20261213)
    res = {"n": int(len(r_)), "n_pos": int(T.sum()), "single_auc": {}, "contrasts": {}}
    for M in mods:
        nm = M["name"]; a = MET[nm]["pooled"][:, 0]
        b = np.mean([dc.boot_auc(OOF[nm][r], T, W) for r in range(5)], 0)
        res["single_auc"][nm] = {"auc": float(a.mean()), "rep_range": [float(a.min()), float(a.max())],
                                 "boot95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]}
    cons = dict(CONTRASTS)
    if tg not in CLASS2:
        cons.update({"H_over_B0(classII_LD_ref)": ("H", "B0"), "Kc_beyond_H": ("H+Kc", "H"), "Kc_over_B0": ("Kc", "B0")})
    for cn, (f, b) in cons.items():
        c = d14.summarize(MET, OOF, Mb[f], Mb[b], "pooled", None, T, W)
        c["share_of_residual_discrimination"] = c["dAUC"] / max(1e-9, 1 - c["auc_base"])
        res["contrasts"][cn] = c
    # descriptive subgroup evaluation of main OOF within CTRL and FDR negatives
    sg = {}
    for gname in ["CTRL", "FDR"]:
        ii = np.nonzero(D["group"][r_] == gname)[0]
        if T[ii].sum() < 5 or (len(ii) - T[ii].sum()) < 5:
            sg[gname] = "too few"; continue
        Wg = dc.boot_counts(T[ii], 1000, 20261213); sub = {"n": int(len(ii)), "n_pos": int(T[ii].sum())}
        for f, b in [("S+Kf+Kd", "S+Kf"), ("Kc", "S")]:
            af = np.array([dc.auc_cols(OOF[f][r][ii][:, None], T[ii][:, None])[0] for r in range(5)])
            ab = np.array([dc.auc_cols(OOF[b][r][ii][:, None], T[ii][:, None])[0] for r in range(5)])
            bf = np.mean([dc.boot_auc(OOF[f][r][ii], T[ii], Wg) for r in range(5)], 0)
            bb = np.mean([dc.boot_auc(OOF[b][r][ii], T[ii], Wg) for r in range(5)], 0)
            sub[f"{f}_vs_{b}"] = {"auc_full": float(af.mean()), "auc_base": float(ab.mean()), "dAUC": float((af - ab).mean()),
                                  "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))]}
        sg[gname] = sub
    res["subgroup_eval_negatives_descriptive"] = sg
    # grouped CV on HLA-identical components (class II only), R=3
    if tg in CLASS2:
        gm = [Mb["S+Kf"], Mb["S+Kf+Kd"], Mb["Kd"]]
        gf = dc.make_folds(T.astype(int), 3, 20261211, groups=D["hla_ident_group"][r_])
        MG, OG, HG, _ = d14.run_engine2(D, r_, T[:, None], gm, blocks, gf, d14.pooled_metric_fn, log=lambda x: None)
        res["grouped_cv_R3"] = {"PRIMARY_Kd_beyond_S+Kf": d14.summarize(MG, OG, Mb["S+Kf+Kd"], Mb["S+Kf"], "pooled", None, T, W),
                                "Kd_auc": float(MG["Kd"]["pooled"][:, 0].mean())}
    res["hyper"] = d14.hyp_summary2(HYP); res["seconds"] = round(time.time() - t1, 1)
    out["targets"][tg] = res
    json.dump(out, open(path, "w"), indent=1)
    p = res["contrasts"]["PRIMARY_Kd_beyond_S+Kf"]
    print(tg, res["n"], res["n_pos"], "sec", res["seconds"], flush=True)
    print("  AUC", {k: round(v["auc"], 4) for k, v in res["single_auc"].items()}, flush=True)
    for cn, c in res["contrasts"].items():
        print("  ", cn, round(c["auc_base"], 4), "->", round(c["auc_full"], 4), "d", round(c["dAUC"], 4), [round(x, 4) for x in c["dAUC_boot95"]],
              "rep", [round(c["dAUC_rep_min"], 4), round(c["dAUC_rep_max"], 4)], "share", round(c["share_of_residual_discrimination"], 3), flush=True)
    print("  subgroups", json.dumps(dc.r4(sg)), flush=True)
    if "grouped_cv_R3" in res:
        g = res["grouped_cv_R3"]["PRIMARY_Kd_beyond_S+Kf"]
        print("  grouped", round(g["auc_base"], 4), round(g["auc_full"], 4), round(g["dAUC"], 4), [round(x, 4) for x in g["dAUC_boot95"]], flush=True)
    print("  weights S+Kf+Kd", res["hyper"]["S+Kf+Kd"]["weights_selected_counts"], flush=True)
out["status"] = "complete"; out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds"] = round(time.time() - T0, 1)
json.dump(out, open(path, "w"), indent=1)
print("seconds", out["seconds"])
