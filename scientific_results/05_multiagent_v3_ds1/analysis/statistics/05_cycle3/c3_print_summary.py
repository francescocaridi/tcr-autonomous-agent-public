"""Print compact label-free summaries for the preregistration (no labels)."""
import json
import numpy as np

R = "/workspace/results/statistics/05_cycle3_design/"
pw = json.load(open(R + "power_simulation_cycle3.json"))
adj = json.load(open(R + "p5adj_simulation.json"))
lf = json.load(open(R + "label_free_scores_summary.json"))
t = pw["table"]["FINAL"]
print("N0", pw["N0"])
print("scenario | P5 x/n power [CP] | comp power g_ind1 g_tail l5_tail | signature d/sd0 (frac>0)")
for s, v in sorted(t["per_scenario"].items()):
    cp = [t["component_power"][c][s]["power"] for c in t["components"]]
    sg = adj["signatures"][s]
    print(f"{s:14s} {v['x']:2d}/{v['n']} {v['power']:.3f} [{v['cp95'][0]:.3f},{v['cp95'][1]:.3f}] | "
          + " ".join(f"{x:.2f}" for x in cp) + " | "
          + " ".join(f"{d:+.2f}({f:.2f})" for d, f in zip(sg["mean_d_over_base_sd"], sg["frac_positive"])))
print("mismatch", adj["label_vector_regeneration_mismatches"])
for k in ("component_mean", "component_sd", "component_min", "component_max", "component_spearman",
          "c2_pcs_variance_fraction", "strong_partner_logOE_threshold_q99", "diagnostics_pooled", "score_compute_s", "maxrss_mb"):
    print(k, json.dumps(lf[k]))
for c, d in lf["spearman_component_vs_covariates"].items():
    print(c, {k: round(v, 3) for k, v in d.items()})
print(dict(zip(lf["diag_names"], np.round(lf["diag_mean"], 5))))
fe = json.load(open(R + "feasibility.json"))
print("feas", fe["full_score_s"], fe["timing"], fe["maxrss_mb_after_base"], fe["apply_s"], fe["make_s"],
      fe["full_recompute_s"], fe["validation_max_abs_diff"], fe["maxrss_mb_end"])
ps = json.load(open(R + "pilot_selection.json"))
print("pilot", ps["selected"], ps["selected_components"], ps["selection_score"])
