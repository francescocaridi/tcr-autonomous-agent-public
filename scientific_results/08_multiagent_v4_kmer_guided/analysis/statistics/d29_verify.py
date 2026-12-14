#!/usr/bin/env python
"""D29 verification: recompute primary P1/P2 from saved OOF + null arrays (sklearn AUC), row integrity vs metadata.csv,
lambda bound hits, timestamps; POST-HOC descriptive cross-contrast ratios from saved JSONs only (no fitting)."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import json, csv, datetime
import numpy as np
from sklearn.metrics import roc_auc_score

RES = "/workspace/results/statistics"
pr = json.load(open(os.path.join(RES, "D29_primary_results.json")))
rb = json.load(open(os.path.join(RES, "D29_robustness_results.json")))
z = np.load("/workspace/work/statistics/d29_primary_oof.npz")
y = z["y"]; rid = z["rid"]
out = {}
with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    M = {m["repertoire_id"]: m for m in csv.DictReader(fh)}
lab = [M[r]["label_positive"] for r in rid]; grp = [M[r]["study_group_description"] for r in rid]
out["rows_all_label_negative"] = all(l == "False" for l in lab)
out["rows_groups"] = {g: grp.count(g) for g in sorted(set(grp))}
out["y_matches_group_FDR"] = bool(((np.array(grp) == "FDR").astype(float) == y).all())
out["no_T1D_or_SDR_rows"] = not any(g in ("T1D", "SDR") for g in grp)


def mean_auc(name):
    O = z[f"oof_{name}"]
    return np.mean([roc_auc_score(y, O[r]) for r in range(O.shape[0])])


d1 = mean_auc("M1_B0+Kc") - mean_auc("M0_B0"); d2 = mean_auc("M3_B0+H+Kc") - mean_auc("M2_B0+H")
n1 = z["null_P1_permA"]; n2 = z["null_P2_permB"]
out["recomputed"] = {"P1_dAUC": d1, "P1_json": pr["pairs"]["P1_Kc_over_B0__permA"]["dAUC"],
                     "P1_p": float((1 + (n1 >= d1).sum()) / (1 + len(n1))), "P1_p_json": pr["pairs"]["P1_Kc_over_B0__permA"]["p_one_sided"],
                     "P2_dAUC": d2, "P2_json": pr["pairs"]["P2_Kc_beyond_B0+H__permB"]["dAUC"],
                     "P2_p": float((1 + (n2 >= d2).sum()) / (1 + len(n2))), "P2_p_json": pr["pairs"]["P2_Kc_beyond_B0+H__permB"]["p_one_sided"],
                     "A_H_point": 1 - d2 / d1, "null_P1_mean_sd_q95_max": [float(n1.mean()), float(n1.std()), float(np.percentile(n1, 95)), float(n1.max())],
                     "null_P2_mean_sd_q95_max": [float(n2.mean()), float(n2.std()), float(np.percentile(n2, 95)), float(n2.max())],
                     "boot_P1_frac_le_0": float((z["boot_dAUC_marg"] <= 0).mean())}
out["max_abs_diff_P1_P2"] = max(abs(d1 - out["recomputed"]["P1_json"]), abs(d2 - out["recomputed"]["P2_json"]))
out["lambda_bounds_primary"] = {k: {kk: v[kk] for kk in ["lam_median", "n_at_lower_bound", "n_at_upper_bound", "n_folds"]} for k, v in pr["hyper"].items()}
out["single_auc_real_mean_min_max"] = pr["single_auc_real"]
plan = os.path.join(RES, "D29_frozen_plan.md")
out["timestamps_utc"] = {"plan_mtime": datetime.datetime.fromtimestamp(os.path.getmtime(plan), datetime.timezone.utc).isoformat(timespec="seconds"),
                         "primary_start": pr["start_utc"], "primary_end": pr["end_utc"],
                         "timing_unit_mtime": datetime.datetime.fromtimestamp(os.path.getmtime(os.path.join(RES, "D29_timing_unit.json")), datetime.timezone.utc).isoformat(timespec="seconds"),
                         "robustness_sections_end": {k: v.get("end_utc") for k, v in rb["sections"].items()}}
# POST-HOC descriptive cross-contrast ratios (saved artifacts only; no CIs; different n and contrasts)
d14 = json.load(open(os.path.join(RES, "D14_H9_imprint_results.json")))["pairs"]
P = pr["pairs"]
out["POSTHOC_descriptive_cross_contrast"] = {
    "note": "added after viewing D29 results; ratios of point estimates from saved artifacts; T1D = D14 H9 (T1D vs all negatives, R=5); not inferential",
    "H12_Kc_over_B0__div__H_over_B0": P["P1_Kc_over_B0__permA"]["dAUC"] / P["S3a_H_over_B0__permA"]["dAUC"],
    "T1D_Kc_over_B0__div__H_over_B0": d14["Kc_over_B0"]["dAUC"] / d14["H_over_B0"]["dAUC"],
    "H12_I_over_B0__div__H_over_B0": P["S2a_I_over_B0__permA"]["dAUC"] / P["S3a_H_over_B0__permA"]["dAUC"],
    "T1D_I_over_B0__div__H_over_B0": d14["I_over_B0"]["dAUC"] / d14["H_over_B0"]["dAUC"],
    "H12_values": {k: P[k]["dAUC"] for k in ["P1_Kc_over_B0__permA", "S2a_I_over_B0__permA", "S3a_H_over_B0__permA"]},
    "T1D_values": {k: d14[k]["dAUC"] for k in ["Kc_over_B0", "I_over_B0", "H_over_B0"]}}
p1 = rb["sections"]["R1_adults_age_ge20"]["pairs"]["marg_Kc_over_B0"]; r3 = rb["sections"]["R3_grouped_HLA_identical"]["pairs"]["marg_Kc_over_B0"]
d_m = P["P1_Kc_over_B0__permA"]["dAUC"]
out["frozen_modifiers"] = {
    "AGE_R1_ratio": p1["dAUC"] / d_m, "AGE_R1_ci": p1["dAUC_boot95"],
    "AGE_flag": "not explained by FDR age bimodality" if p1["dAUC"] >= 0.5 * d_m else (
        "age-composition dependent; age/diversity reading not excluded" if p1["dAUC_boot95"][0] <= 0 else "R1 < 50% but CI excludes 0 (no frozen flag)"),
    "DEP_R3_ratio": r3["dAUC"] / d_m, "DEP_flag": "dependence-sensitive" if r3["dAUC"] < 0.5 * d_m else "not dependence-sensitive (weak proxy: 13 grouped rows)"}
out["decision_category_primary"] = pr["decision_category_primary_before_modifiers"]
json.dump(out, open(os.path.join(RES, "D29_verify.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
