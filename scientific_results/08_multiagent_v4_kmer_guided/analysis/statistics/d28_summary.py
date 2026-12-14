#!/usr/bin/env python
"""D28: read-only compact summary of results/statistics/D28_H10_results.json (no computation on data)."""
import json, os
import numpy as np
RES = "/workspace/results/statistics"
d = json.load(open(os.path.join(RES, "D28_H10_results.json")))
print("status", d["status"], "ladder", d["reduction_ladder"], "decision", d["decision"]["category"], d["updated"])
for tg, t in d["targets"].items():
    print("==", tg, t["status"])
    if "stageA" in t:
        a = t["stageA"]
        print(" n", a["n"], a["n_pos"], "share", round(a["share_dAUC1_over_dAUC(G+P_vs_G)_descriptive"], 3), "secA", a["stageA_seconds"],
              "noisefloor", {k: round(v, 4) for k, v in a["perm_noise_floor_dAUC1_reference_only"].items()})
        print(" G perm", {k: round(v, 4) for k, v in a["perm_null_G_alone"].items()})
        for g, s in a["subgroup_eval_negatives_descriptive"].items():
            if isinstance(s, dict):
                print("  sub", g, s["n"], s["n_pos"], {k: (round(v["dAUC"], 4), [round(x, 4) for x in v["dAUC_boot95"]], round(v["auc_base"], 4), round(v["auc_full"], 4))
                                                      for k, v in s.items() if isinstance(v, dict)})
            else:
                print("  sub", g, s)
        hy = a["hyper"]
        print("  grid-bound hits (lower/upper of", hy["G"]["n_folds"], "folds):", {k: (v["n_at_lower_bound"], v["n_at_upper_bound"]) for k, v in hy.items()
                                                                               if v["n_at_lower_bound"] or v["n_at_upper_bound"]})
        print("  weights G+W", hy["G+W"]["weights_selected_counts"], "GX+W", hy["GX+W"]["weights_selected_counts"])
        print("  weights G+W+Kd", hy["G+W+Kd"]["weights_selected_counts"])
    if "stageB_pboot" in t:
        b = t["stageB_pboot"]
        for k in ["pboot_dAUC1_G+W_vs_G", "pboot_dAUC2_GX+W_vs_GX"]:
            v = b[k]; print(" ", k, round(v["dAUC"], 4), "p", round(v["p_one_sided"], 4), "null mean/q95/max", round(v["null_mean"], 4), round(v["null_q95"], 4), round(v["null_max"], 4))
    if "comparator" in t:
        c = t["comparator"]; print(" comparator hyper bounds", {k: (v["n_at_lower_bound"], v["n_at_upper_bound"]) for k, v in c["hyper"].items()})
for tg, p in d.get("per_V_readout", {}).items():
    print("perV", tg, "nV p<=.05", p["n_V_perm_p<=0.05"], "maxT<=.05", p["n_V_maxT_adj_p<=0.05"], "median AUC", round(float(np.median([x["auc"] for x in p["per_V"].values()])), 3),
          "min/max", round(min(x["auc"] for x in p["per_V"].values()), 3), round(max(x["auc"] for x in p["per_V"].values()), 3))
for f in sorted(os.listdir(RES)):
    if f.startswith("D28_"):
        print("artifact", f, os.path.getsize(os.path.join(RES, f)))
