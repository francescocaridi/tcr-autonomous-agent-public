#!/usr/bin/env python
"""D27: D24 frozen plan items A2 (pboot calibration check from SAVED null matrices) and A4 (H8 shrinkage check from SAVED
outputs). No new model fitting. Implementation details: results/statistics/D27_continuation_addendum.md section 3.
Outputs: results/statistics/D27_A2_A4_results.json"""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
import sys
sys.path.insert(0, "/workspace/work/statistics")
import json, time, datetime, math
import numpy as np
from scipy.stats import spearmanr
import d09_common as d9

T0 = time.time()
START = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
W = "/workspace/work/statistics"; R = "/workspace/results/statistics"
res = {"start_utc": START, "delegation": "D27", "plan": "results/statistics/D24_frozen_plan.md (A2, A4)",
       "addendum": "results/statistics/D27_continuation_addendum.md", "new_model_fitting": False}

H6 = np.load(os.path.join(W, "d08_h6_null_auc_matrices.npz"))
A2f = np.load(os.path.join(W, "d08_a2_oof_null.npz"))
H8 = np.load(os.path.join(W, "d14_h8c_null_metric_matrices.npz"))
J_H6 = json.load(open(os.path.join(R, "D08_H6_main_results.json")))
J_A2 = json.load(open(os.path.join(R, "D08_A2_S_mediation.json")))
J_H8 = json.load(open(os.path.join(R, "D14_H8c_main_results.json")))


def colmean(M, cols):
    return np.nanmean(M[:, cols], 0)


def pone(null, obs):
    return float((1 + int((null >= obs).sum())) / (1 + len(null)))


def q(v, p):
    return float(np.percentile(v, p))


# ---------------- family definitions: (generator baseline matrix, null cols) ----------------
fam = {
    "D08_pboot_B0e+Hx": (H6["auc__E2_B0e+Hx"], H6["pbhx"], J_H6["pboot_models"]["B0e+Hx"]["insample_auc"]),
    "D08_pboot_B0e+H": (H6["auc__E8_B0e+H"], H6["pbh"], J_H6["pboot_models"]["B0e+H"]["insample_auc"]),
    "D08_pboot_B0e+Hrich": (H6["auc__E10_B0e+Hrich"], H6["pbhr"], J_H6["pboot_models"]["B0e+Hrich"]["insample_auc"]),
    "A2_pboot_B0+H": (A2f["auc__B0+H"], np.arange(201, 701), J_A2["pboot_models"]["B0+H"]["insample_auc"]),
    "A2_pboot_B0+Hrich": (A2f["auc__B0+Hrich"], np.arange(701, 1201), J_A2["pboot_models"]["B0+Hrich"]["insample_auc"]),
    "D14_H8c_pboot_B0+Hx(M0_pooled)": (H8["M0_B0+Hx__pooled"], H8["pbhx"], J_H8["pboot_models"]["B0+Hx"]["insample_auc"]),
}
# sanity: null columns are finite for generator, NaN-free
A = {}
for k, (Mb, cols, ins) in fam.items():
    base_null = colmean(Mb, cols); base_real = float(np.mean(Mb[:, 0]))
    assert np.all(np.isfinite(base_null)), k
    A[k] = {"P": int(len(cols)), "generator_insample_auc": ins, "real_baseline_cv_auc": base_real,
            "null_baseline_mean": float(base_null.mean()), "null_baseline_sd": float(base_null.std()),
            "null_baseline_q05": q(base_null, 5), "null_baseline_q95": q(base_null, 95),
            "frac_null_ge_real": float((base_null >= base_real).mean()),
            "real_below_null_q05": bool(base_real < q(base_null, 5))}
# D14 strat-metric baseline (sensitivity)
bs = colmean(H8["M0_B0+Hx__strat"], H8["pbhx"]); br = float(np.mean(H8["M0_B0+Hx__strat"][:, 0]))
A["D14_H8c_pboot_B0+Hx(M0_strat_metric_sensitivity)"] = {
    "P": int(len(bs)), "real_baseline": br, "null_baseline_mean": float(bs.mean()), "null_baseline_sd": float(bs.std()),
    "null_baseline_q05": q(bs, 5), "null_baseline_q95": q(bs, 95), "frac_null_ge_real": float((bs >= br).mean()),
    "real_below_null_q05": bool(br < q(bs, 5))}
res["A2a_baseline_check"] = A

# ---------------- contrasts ----------------
C = {  # name: (full matrix, base matrix, family key, baseline matrix for conditioning, perm cols or None, saved p for check, in_plan)
    "D08_E3-E2_PRIMARY_H6": (H6["auc__E3_B0e+Hx+Kexp"], H6["auc__E2_B0e+Hx"], "D08_pboot_B0e+Hx", H6["auc__E2_B0e+Hx"], H6["strat"],
                             (J_H6["pairs"]["PRIMARY_H6_E3_vs_E2_pbootHx"]["perm_p_one_sided"] if "pairs" in J_H6 else None), True),
    "A2_S|H": (A2f["auc__B0+H+S"], A2f["auc__B0+H"], "A2_pboot_B0+H", A2f["auc__B0+H"], None,
               J_A2["pairs"]["S|H (B0+H+S vs B0+H)"]["perm_p_one_sided"], True),
    "A2_Kc|H": (A2f["auc__B0+H+Kc"], A2f["auc__B0+H"], "A2_pboot_B0+H", A2f["auc__B0+H"], None,
                J_A2["pairs"]["Kc|H (B0+H+Kc vs B0+H) [E1-fixed]"]["perm_p_one_sided"], True),
    "A2_S|Hrich": (A2f["auc__B0+Hrich+S"], A2f["auc__B0+Hrich"], "A2_pboot_B0+Hrich", A2f["auc__B0+Hrich"], None,
                   J_A2["pairs"]["S|Hrich (B0+Hrich+S vs B0+Hrich)"]["perm_p_one_sided"], True),
    "A2_Kc|Hrich": (A2f["auc__B0+Hrich+Kc"], A2f["auc__B0+Hrich"], "A2_pboot_B0+Hrich", A2f["auc__B0+Hrich"], None,
                    J_A2["pairs"]["Kc|Hrich (B0+Hrich+Kc vs B0+Hrich) [null for cycle-1 A3]"]["perm_p_one_sided"], True),
    "D14_H8c_M3-M1_strat_PRIMARY_H8": (H8["M3_B0+Hx+Kc+Kcs__strat"], H8["M1_B0+Hx+Kc__strat"], "D14_H8c_pboot_B0+Hx(M0_pooled)",
                                       H8["M0_B0+Hx__pooled"], H8["perm"],
                                       J_H8["pairs"]["PRIMARY_H8_strat_M3_vs_M1_pbootHx"]["p_one_sided"] if "pairs" in J_H8 else None, True),
    "D08_E9-E8_B4_additional": (H6["auc__E9_B0e+H+Kexp"], H6["auc__E8_B0e+H"], "D08_pboot_B0e+H", H6["auc__E8_B0e+H"], None, None, False),
    "D08_E11-E10_B4_additional": (H6["auc__E11_B0e+Hrich+Kexp"], H6["auc__E10_B0e+Hrich"], "D08_pboot_B0e+Hrich", H6["auc__E10_B0e+Hrich"], None, None, False),
}


def find_saved_p(J, name_sub, key):
    for sec in J.values():
        if isinstance(sec, dict):
            for kk, vv in sec.items():
                if isinstance(vv, dict) and name_sub in kk and key in vv:
                    return vv[key]
    return None


Bo = {}
for nm, (Mf, Mbm, fk, Mcond, pcols, saved_p, inplan) in C.items():
    cols = fam[fk][1]
    d_obs = float(np.mean(Mf[:, 0] - Mbm[:, 0]))
    nd = colmean(Mf, cols) - colmean(Mbm, cols)
    assert np.all(np.isfinite(nd)), nm
    p_unc = pone(nd, d_obs)
    bnull = colmean(Mcond, cols); breal = float(np.mean(Mcond[:, 0]))
    rho, rho_p = spearmanr(bnull, nd)
    nsub = int(math.ceil(0.2 * len(cols)))
    sub = np.argsort(np.abs(bnull - breal), kind="stable")[:nsub]
    p_cond = pone(nd[sub], d_obs)
    o = {"in_plan_list": inplan, "family": fk, "real_dAUC": d_obs, "P": int(len(cols)), "p_unconditional": p_unc,
         "null_q95": q(nd, 95), "null_mean": float(nd.mean()), "spearman_rho_baseline_vs_dAUC": float(rho),
         "spearman_p": float(rho_p), "conditional_subset_n": nsub,
         "conditional_subset_baseline_range": [float(bnull[sub].min()), float(bnull[sub].max())],
         "p_conditional": p_cond, "null_q95_conditional": q(nd[sub], 95)}
    # saved p check
    if nm.startswith("D08_E3"):
        sp = find_saved_p(J_H6, "PRIMARY_H6_E3_vs_E2_pbootHx", "perm_p_one_sided")
    elif nm.startswith("D14"):
        sp = find_saved_p(J_H8, "PRIMARY_H8_strat_M3_vs_M1_pbootHx", "p_one_sided")
    elif nm.startswith("D08_E9"):
        sp = find_saved_p(J_H6, "B4_coarseH_E9_vs_E8_pbootH", "perm_p_one_sided")
    elif nm.startswith("D08_E11"):
        sp = find_saved_p(J_H6, "B4_HrichOnly_E11_vs_E10_pbootHrich", "perm_p_one_sided")
    else:
        sp = saved_p
    o["saved_p_unconditional"] = sp
    o["reproduces_saved_p"] = (sp is not None) and abs(sp - p_unc) < 1e-12
    if pcols is not None:
        ndp = colmean(Mf, pcols) - colmean(Mbm, pcols)
        o["permutation"] = {"P": int(len(pcols)), "p": pone(ndp, d_obs), "null_q95": q(ndp, 95), "null_mean": float(ndp.mean())}
    if nm.startswith("D14"):  # sensitivity: condition on M0 strat-metric baseline
        bn2 = colmean(H8["M0_B0+Hx__strat"], cols); br2 = float(np.mean(H8["M0_B0+Hx__strat"][:, 0]))
        rho2, _ = spearmanr(bn2, nd); sub2 = np.argsort(np.abs(bn2 - br2), kind="stable")[:nsub]
        o["sensitivity_condition_on_M0_strat"] = {"spearman_rho": float(rho2), "p_conditional": pone(nd[sub2], d_obs),
                                                   "null_q95_conditional": q(nd[sub2], 95)}
    # frozen decision rule
    below = A[fk]["real_below_null_q05"]
    cond_flag = (p_cond > 2 * p_unc) or (p_unc <= 0.05 < p_cond)
    perm_flag = ("permutation" in o) and (p_unc <= 0.05 < o["permutation"]["p"])
    flag = (below and cond_flag) or perm_flag
    o["rule_components"] = {"(i)_real_baseline_below_null_q05": below, "(ii)_cond_p_gt_2x_or_crosses_0.05": bool(cond_flag),
                            "perm_p_crosses_0.05": bool(perm_flag)}
    o["A2_reading"] = "possibly anti-conservative" if flag else "no evidence of anti-conservativeness from saved nulls"
    Bo[nm] = o
res["A2bc_contrasts"] = Bo
res["A2_note"] = ("Limited check: misspecification of the HLA generator model cannot be detected from saved nulls; permutation "
                  "nulls destroy the HLA-label association too and test a broader null (scale indication only).")

# ---------------- A4 ----------------
f = "strat"
m0 = H8[f"M0_B0+Hx__{f}"]; m1 = H8[f"M1_B0+Hx+Kc__{f}"]; m3 = H8[f"M3_B0+Hx+Kc+Kcs__{f}"]
cols = H8["pbhx"]
d10 = colmean(m1, cols) - colmean(m0, cols); d31 = colmean(m3, cols) - colmean(m1, cols)
d10_obs = float(np.mean(m1[:, 0] - m0[:, 0])); d31_obs = float(np.mean(m3[:, 0] - m1[:, 0]))
rho, rp = spearmanr(d10, d31)
ns5 = int(math.ceil(0.05 * len(cols)))
low = np.argsort(d10, kind="stable")[:ns5]
p_c = pone(d31[low], d31_obs)
a4 = {"metric": "strat", "P_pboot": int(len(cols)), "real_M1-M0": d10_obs, "p_real_M1-M0_upper": pone(d10, d10_obs),
      "frac_null_M1-M0_le_real": float((d10 <= d10_obs).mean()), "real_M3-M1": d31_obs, "p_unconditional_M3-M1": pone(d31, d31_obs),
      "spearman_rho_(M1-M0)_vs_(M3-M1)": float(rho), "spearman_p": float(rp), "lowest5pct_n": ns5,
      "lowest5pct_M1-M0_range": [float(d10[low].min()), float(d10[low].max())],
      "p_conditional_lowest5pct": p_c, "null_q95_M3-M1_lowest5pct": q(d31[low], 95), "null_mean_M3-M1_lowest5pct": float(d31[low].mean()),
      "null_q95_M3-M1_all": q(d31, 95)}
if rho <= -0.2 and p_c > 0.10:
    rd = "shrinkage artefact supported"
elif p_c <= 0.05 and abs(rho) < 0.1:
    rd = "shrinkage artefact refuted"
else:
    rd = "indeterminate"
a4["A4i_reading_frozen_rule"] = rd
# (ii) fold level
OO = np.load(os.path.join(R, "D14_H8c_main_oof.npz"))
M = d9.load_meta()
assert np.array_equal(OO["rid"], M["rid"])
y = M["y"]
import d08_common as d8
folds = d8.make_folds((y * 10 + M["ageband"]).astype(int), 10, 20261211)
o0 = OO["oof__M0_B0+Hx"]; o1 = OO["oof__M1_B0+Hx+Kc"]; o3 = OO["oof__M3_B0+Hx+Kc+Kcs"]
per = []
for r in range(10):
    act = []; actk = []
    cover = np.zeros(len(y), int)
    for tr, te in folds[r]:
        cover[te] += 1
        act.append(bool(np.max(np.abs(o1[r, te] - o0[r, te])) > 1e-6)); actk.append(bool(np.max(np.abs(o3[r, te] - o1[r, te])) > 1e-6))
    assert np.all(cover == 1)
    per.append({"repeat": r, "M1_vs_M0_active_folds": int(sum(act)), "Kcs_active_folds_(M3_vs_M1)": int(sum(actk)),
                "M1-M0_strat": float(m1[r, 0] - m0[r, 0]), "M3-M1_strat": float(m3[r, 0] - m1[r, 0]),
                "M3-M0_strat": float(m3[r, 0] - m0[r, 0])})
na = np.array([p["M1_vs_M0_active_folds"] for p in per]); dd = np.array([p["M3-M1_strat"] for p in per])
d1r = np.array([p["M1-M0_strat"] for p in per])
a4["A4ii_fold_level"] = {"per_repeat": per, "total_active_folds_M1vsM0": int(na.sum()), "of_folds": 50,
                         "total_Kcs_active_folds": int(sum(p["Kcs_active_folds_(M3_vs_M1)"] for p in per)),
                         "spearman_active_vs_M3-M1_across_repeats": (float(spearmanr(na, dd)[0]) if na.std() > 0 else None),
                         "spearman_M1-M0_vs_M3-M1_across_repeats": float(spearmanr(d1r, dd)[0]),
                         "note": "descriptive; 10 repeats share data, not independent"}
res["A4"] = a4
res["seconds"] = round(time.time() - T0, 1)
res["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
with open(os.path.join(R, "D27_A2_A4_results.json"), "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1)[:12000])
