#!/usr/bin/env python
"""Print a compact summary of a RANDOM-LABEL pipeline run (sanity check of outputs).
Usage: python 01b_inspect_random_run.py <results.json>"""
import json
import sys

path = sys.argv[1] if len(sys.argv) > 1 else \
    "/workspace/work/statistics/01_pipeline/random_label_timing_run/results.json"
r = json.load(open(path))
assert r["label_mode"].startswith("random"), "this inspector is for random-label runs only"
print("status", r["status"], "B", r["B"], r["universe_exactness_min_selectable_train_incidence"])
h = r["H1_pred"]
print("P1 auc", round(h["observed_mean_auc"], 3), "p", round(h["p_perm_upper"], 3),
      "null mean/sd", round(h["null"]["mean"], 3), round(h["null"]["sd"], 3),
      "boot CI", [round(x, 3) for x in h["bootstrap95_test_sampling_only"]], "repeat sd", round(h["repeat_sd"], 3))
for k, v in h["variants"].items():
    print("   ", k, round(v["observed"], 3), "p", round(v["p_raw"], 3), "adj", round(v["p_minP_adj"], 3),
          "null", round(v["null_mean"], 3), "nsel/fold", [round(x, 1) for x in v["mean_n_selected_pos_neg_per_fold"]])
s = h["stability"]
print("stability obs", s["n_stable_pos_obs"], s["n_stable_neg_obs"], "null mean", round(s["null_pos"]["mean"], 1),
      round(s["null_neg"]["mean"], 1))
a = r["H1_assoc"]
print("P2 K", a["observed"], "p", round(a["p_perm_upper"], 3), "null mean/sd", round(a["null"]["mean"], 1),
      round(a["null"]["sd"], 1))
for k, v in a["variants"].items():
    print("   ", k, v["observed"], "null mean", round(v["null_mean"], 1))
c = a["perm_fdr_curve"]
print("fdr tail thresholds", [f"{x:.2g}" for x in c["threshold"][-6:]], "obs", c["observed_count"][-6:],
      "fdr", [round(x, 2) for x in c["fdr_hat"][-6:]])
h3 = r["H3"]
print("P3 T", round(h3["observed"], 5), "p", round(h3["p_perm_two_sided"], 3), "null mean/sd",
      round(h3["null"]["mean"], 5), round(h3["null"]["sd"], 5))
for k, v in h3["variants"].items():
    print("   ", k, round(v["observed"], 5), "p", round(v["p_raw_two_sided"], 3), "null sd", round(v["null_sd"], 5))
print("   decomposition 2-5", {k: round(v, 4) for k, v in h3["decomposition"]["2-5"].items()})
pf = r["primary_family"]
print("family p_raw", [round(x, 3) for x in pf["p_raw"]], "holm", [round(x, 3) for x in pf["p_holm"]])
print("null correlations P1/P2/P3", [[round(x, 2) for x in row] for row in pf["null_correlations"]])
print("H4", {k: (round(v["observed"], 3), round(v["p_raw"], 3)) for k, v in r["H4"]["variants"].items()})
ps = r["H1_partner_sensitivity"]
print("partner", {k: v for k, v in ps.items() if "per_repeat" not in k})
print("timing", {k: v for k, v in r["timing_s"].items()})
