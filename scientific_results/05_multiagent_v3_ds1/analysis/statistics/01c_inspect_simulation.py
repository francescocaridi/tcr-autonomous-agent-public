#!/usr/bin/env python
"""Compact table of the random-label power simulation (01_h1_h3_pipeline.py --mode simulate)."""
import json

import numpy as np

r = json.load(open("/workspace/results/statistics/01_design/power_simulation_random_labels.json"))
names = r["variant_names"]
print("n_null", r["n_null"], "n_rep", r["n_rep"], "R_sim", r["R_sim"], r["critical_level"])
print("null H1 mean/sd per variant:", {n: (round(m, 3), round(s, 3)) for n, m, s in
                                       zip(names, r["null_h1_mean"], r["null_h1_sd"])})
print("null corr [H1 v0, K0.01, TPM, H3 T]:", np.round(np.array(r["null_corr_h1primary_K_TPM_T"]), 2).tolist())
print("null K mean/sd", round(r["null_K_mean"], 1), round(r["null_K_sd"], 1), "TPM mean/sd",
      round(r["null_TPM_mean"], 1), round(r["null_TPM_sd"], 1), "T mean/sd", round(r["null_T_mean"], 5),
      round(r["null_T_sd"], 5))
show = [n for n in names if not n.endswith("dir_only")]
idx = [names.index(s) for s in show]
print("scenario|M|p1|p0|wit/rep|" + "|".join(show) + "|K0.01|K0.05|TPM|H3")
for sc in r["scenarios"]:
    cells = [f"{sc['h1_power'][i]:.2f}({sc['h1_median_stat'][i]:.2f})" for i in idx]
    print(f"{sc['name']}|{sc['M']}|{sc['p1']}|{sc['p0']}|{sc['witness_per_signal_rep']:.1f}|" + "|".join(cells)
          + f"|{sc['K_power']:.2f}|{sc['K05_power']:.2f}|{sc['TPM_power']:.2f}|{sc['T_power_two_sided']:.2f}")
P = np.array([[sc["h1_power"][i] for i in idx] for sc in r["scenarios"]])
print("mean power over scenarios per variant:", {s: round(v, 3) for s, v in zip(show, P.mean(0))})
