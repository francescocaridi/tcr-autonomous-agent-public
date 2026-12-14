#!/usr/bin/env python
"""Compile D29 key results + deviations from saved D29 artifacts (no computation beyond reading JSON)."""
import json, os
RES = "/workspace/results/statistics"
L = lambda f: json.load(open(os.path.join(RES, f)))
pr = L("D29_primary_results.json"); rb = L("D29_robustness_results.json")["sections"]; vf = L("D29_verify.json")
kx = L("D29_optional_Kexp_results.json"); ph = L("D29_posthoc_direction_results.json"); tu = L("D29_timing_unit.json")


def s(p, keys=("auc_base", "auc_full", "dAUC", "dAUC_boot95", "p_one_sided", "null_q95", "null_P")):
    return {k: (round(p[k], 4) if isinstance(p.get(k), float) else ([round(x, 4) for x in p[k]] if isinstance(p.get(k), list) else p.get(k)))
            for k in keys if k in p}


P = pr["pairs"]
out = {
 "delegation": "D29 (cycle 5), tcr-ma-statistics; H12 CTRL vs relatives among label-negatives",
 "frozen_plan": "/workspace/results/statistics/D29_frozen_plan.md (mtime 2026-12-11T21:29:13Z; first outcome-using computation = timing unit ~21:31:13Z)",
 "execution_log": [
  {"step": "timing unit R=1, PA=PB=1000", "script": "work/statistics/d29_main.py timing 1 1000 1000", "seconds": tu["seconds_total"], "end_utc": tu["end_utc"], "exit": 0},
  {"step": "PRIMARY R=10, PA=PB=1000", "script": "work/statistics/d29_main.py full 10 1000 1000", "start_utc": pr["start_utc"], "end_utc": pr["end_utc"], "seconds": pr["seconds_total"], "exit": 0},
  {"step": "robustness R1,R2,R3,R3b(post-hoc),SP,S5 (R=10, P=500 for R1)", "script": "work/statistics/d29_robust.py 10 500 R1,R2,R3,R3b,SP,S5", "exit": 0,
   "section_end_utc": {k: v.get("end_utc") for k, v in rb.items()}},
  {"step": "verification", "script": "work/statistics/d29_verify.py", "exit": 0, "max_abs_diff_P1_P2_recomputed": vf["max_abs_diff_P1_P2"]},
  {"step": "OPTIONAL Kexp (R=10, P=500)", "script": "work/statistics/d29_optional_cexp.py 10 500", "start_utc": kx["start_utc"], "end_utc": kx["end_utc"], "exit": 0},
  {"step": "POST-HOC directional check on saved D03 OOF (no fitting)", "script": "work/statistics/d29_posthoc_direction.py", "start_utc": ph["start_utc"], "exit": 0}],
 "rows": pr["desc"],
 "primary": {"P1_marginal_Kc_over_B0": s(P["P1_Kc_over_B0__permA"]), "P2_Kc_beyond_B0+H": s(P["P2_Kc_beyond_B0+H__permB"]),
             "A_H": {k: (round(v, 4) if isinstance(v, float) else [round(x, 4) for x in v] if isinstance(v, list) else v) for k, v in pr["attenuation"]["A_H"].items()},
             "decision_category": pr["decision_category_primary_before_modifiers"], "modifiers": vf["frozen_modifiers"]},
 "secondary": {"S1_Kc_beyond_B0+Hx": s(P["S1_Kc_beyond_B0+Hx__permB"]), "A_Hx": pr["attenuation"]["A_Hx"],
               "S2a_imprint_I_over_B0": s(P["S2a_I_over_B0__permA"]), "S2b_Kc_beyond_B0+I": s(P["S2b_Kc_beyond_B0+I__permB"]),
               "imprint_share": pr["attenuation"]["imprint_share"], "S3a_H_over_B0": s(P["S3a_H_over_B0__permA"]),
               "S3b_Hx_over_B0": s(P["S3b_Hx_over_B0__permA"]), "imprint_own_marker_OOF_auc": pr["imprint_diag"]["imprint_oof_auc_own_marker_mean_min_max"],
               "single_auc": {k: round(v[0], 4) for k, v in pr["single_auc_real"].items()}},
 "robustness": {"R1_adults_ge20": {k: s(v) for k, v in rb["R1_adults_age_ge20"]["pairs"].items()},
                "R2_richer_base": {k: s(v) for k, v in rb["R2_richer_base"]["pairs"].items()},
                "R3_grouped_HLA_identical": {k: s(v) for k, v in rb["R3_grouped_HLA_identical"]["pairs"].items()},
                "R3b_grouped_q999_POSTHOC": {k: s(v) for k, v in rb["R3b_grouped_HLA_q999_POSTHOC"]["pairs"].items()},
                "SP_pooled_CTRL_vs_FDR+SDR": {k: s(v) for k, v in rb["SP_pooled_relatives"]["pairs"].items()},
                "SP_subgroup_CTRL_vs_SDR": rb["SP_pooled_relatives"]["subgroup_CTRL_vs_SDR_from_pooled_OOF"],
                "S5_QC_block_over_B0": s(rb["S5_technical_QC_block"]["pairs"]["QC_over_B0"])},
 "optional_Kexp": {k: s(v) for k, v in kx["pairs"].items()},
 "optional_Kexp_attenuation": kx["attenuation_H"],
 "posthoc_direction": {k: ph[k] for k in ["CTRL_vs_FDR", "CTRL_vs_SDR"]},
 "posthoc_cross_contrast": vf["POSTHOC_descriptive_cross_contrast"],
 "T1D_reference": pr["T1D_reference_saved_artifacts"],
 "deviations": [
  {"id": "DEV-1", "type": "post-hoc addition", "what": "R3b grouped CV with D02 q999 HLA-similarity components (35 multi-member groups, 186 rows, largest 49)",
   "why": "pre-specified R3 grouped only 13 rows (6 HLA-identical components) -> nearly uninformative dependence check", "when": "after primary results"},
  {"id": "DEV-2", "type": "post-hoc addition", "what": "directional check on saved cycle-1 T1D OOF scores (Kc component), no new T1D fitting", "when": "after primary results"},
  {"id": "DEV-3", "type": "post-hoc descriptive", "what": "cross-contrast ratios Kc/H and I/H (H12 vs D14 T1D) from saved point estimates; no CIs", "when": "after primary results"},
  {"id": "DEV-4", "type": "specification detail", "what": "fold seeds not fixed in plan: R1 202612310+r, R3 202612320+r, R3b 202612330+r, SP 202612340+r; chosen in code before those sections ran"},
  {"id": "DEV-5", "type": "specification detail", "what": "optional Kexp used base B0e (D08 compartment-size adjustment; B0 version descriptive) and PA/PB nulls P=500; secondary, outside the frozen decision rule"},
  {"id": "DEV-6", "type": "implementation detail", "what": "imprint inner folds = plain KFold (outcome-free) instead of D14's label-stratified inner folds, so I is outcome-free and valid for all null columns"},
  {"id": "NOTE-1", "what": "P2 p: 0.5315 (engine, strict >=) vs 0.5325 (recomputed) = one floating-point tie among 1000 nulls; immaterial"},
  {"id": "NOTE-2", "what": "sklearn warning: one CTRL age<10 row makes a 1-member stratification class (outcome x age band); folds still valid"}],
 "artifacts": {"plan": f"{RES}/D29_frozen_plan.md", "primary": f"{RES}/D29_primary_results.json", "timing": f"{RES}/D29_timing_unit.json",
               "robustness": f"{RES}/D29_robustness_results.json", "verify": f"{RES}/D29_verify.json", "optional_Kexp": f"{RES}/D29_optional_Kexp_results.json",
               "posthoc_direction": f"{RES}/D29_posthoc_direction_results.json", "oof_and_nulls": "/workspace/work/statistics/d29_primary_oof.npz",
               "code": ["/workspace/work/statistics/d29_common.py", "/workspace/work/statistics/d29_main.py", "/workspace/work/statistics/d29_robust.py",
                        "/workspace/work/statistics/d29_verify.py", "/workspace/work/statistics/d29_optional_cexp.py",
                        "/workspace/work/statistics/d29_posthoc_direction.py", "/workspace/work/statistics/d29_inspect_d03oof.py",
                        "/workspace/work/statistics/d29_summary.py"]}}
json.dump(out, open(os.path.join(RES, "D29_key_results_and_deviations.json"), "w"), indent=1)
print("written", len(json.dumps(out)))
