#!/usr/bin/env python
"""D27: summarise H7b checkpoints (d27_h7b_core.npz, d27_h7b_pseudo_*.npz, optional d27_h7b_pch_*.npz) with the frozen
readouts and decision rule of D24_frozen_plan.md part B (details: D27_continuation_addendum.md s3). No new permutations.
Outputs: results/statistics/D27_H7b_results.json, results/statistics/D27_H7b_top_motifs.tsv"""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys
sys.path.insert(0, "/workspace/work/statistics")
import json, glob, datetime
import numpy as np
import d09_common as d9

W = "/workspace/work/statistics"; R = "/workspace/results/statistics"
NOW = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
CELLS = ["all_Z>=3.0", "all_Z>=3.5", "rare_Z>=3.0", "rare_Z>=3.5"]
DCELLS = ["all_Z<=-3.0", "all_Z<=-3.5", "rare_Z<=-3.0", "rare_Z<=-3.5"]
C = np.load(os.path.join(W, "d27_h7b_core.npz"))
meta = json.loads(str(C["meta_json"]))
res = {"delegation": "D27", "hypothesis": "H7b (D24 frozen plan part B); POST-HOC EXPLORATORY, hypothesis-generating only",
       "plan": "results/statistics/D24_frozen_plan.md", "addendum": "results/statistics/D27_continuation_addendum.md",
       "core_run_utc": [meta["start_utc"], meta["end_utc"]], "summary_utc": NOW, "core_peak_rss_MB": meta["peak_rss_MB"]}

# ---------------- reproduction checks vs D13 ----------------
ph1b = json.load(open(os.path.join(R, "D13_posthoc2_results.json")))["PH1b_tail_counts_depth_decile"]
ph1 = json.load(open(os.path.join(R, "D13_posthoc_results.json")))["PH1_tail_counts_SA"]
rep = {}
for nm, ref in (("baseD", ph1b), ("baseA", ph1)):
    mine = meta[f"{nm}_d13table"]; bad = []
    for k, v in ref.items():
        m = mine[k]
        if not (m["real"] == v["real"] and abs(m["null_mean"] - v["null_mean"]) < 1e-9 and m["null_q95"] == v["null_q95"]
                and abs(m["p_one_sided"] - v["p_one_sided"]) < 1e-12):
            bad.append({"cell": k, "d27": m, "d13": v})
    rep[nm] = {"reference": "D13 PH1b (posthoc2)" if nm == "baseD" else "D13 PH1 (posthoc)", "n_cells_compared": len(ref),
               "all_identical": len(bad) == 0, "mismatches": bad,
               "key_cells": {k: [mine[k]["real"], round(mine[k]["null_mean"], 4)] for k in ("ge3.0_all", "ge3.5_rare")}}
res["reproduction_checks"] = rep


def base_block(nm):
    obs = C[f"{nm}__obs"]; mu = C[f"{nm}__mu"]; nul = C[f"{nm}__null_counts"]
    od = C[f"{nm}__obs_dep"]; nd = C[f"{nm}__null_dep"]
    TE = float(C[f"{nm}__TE"]); TEn = C[f"{nm}__TE_null"]
    return {"TE": TE, "p_TE_one_sided": float((1 + (TEn >= TE).sum()) / (1 + len(TEn))), "P": int(len(TEn)),
            "per_cell": {c: {"obs": int(obs[i]), "null_mean": float(mu[i]), "O/E": float(obs[i] / mu[i]), "e_std": float(C[f"{nm}__e_obs"][i]),
                             "p_one_sided": float((1 + (nul[i] >= obs[i]).sum()) / (1 + nul.shape[1]))} for i, c in enumerate(CELLS)},
            "depleted_descriptive": {c: {"obs": int(od[i]), "null_mean": float(nd[i].mean()),
                                         "p_one_sided_upper": float((1 + (nd[i] >= od[i]).sum()) / (1 + nd.shape[1]))} for i, c in enumerate(DCELLS)}}


res["base_D"] = base_block("baseD"); res["base_A"] = base_block("baseA")
res["base_D"]["generator"] = "d09_common.strat_perms seed 2026121320 (D13 PH1b)"
res["base_A"]["generator"] = "d09_common.strat_perms seed 2026121310 (D13 PH1 / S-A)"
res["base_D"]["cells"] = meta["baseD_info"]; res["base_A"]["cells"] = meta["baseA_info"]
res["execution"] = {"scripts": ["work/statistics/d27_h7b.py (modes core, pseudo, pch)", "work/statistics/d27_h7b_summarize.py",
                                "work/statistics/d24_common.py (inherited, imported read-only, unchanged)"],
                    "checkpoints": ["work/statistics/d27_h7b_core.npz", "work/statistics/d27_h7b_pseudo_{D1,D2,D3}_*.npz",
                                    "work/statistics/d27_h7b_pch_*.npz"],
                    "seeds": {"P1": 2026122411, "P2_realHLA": 2026122412, "pseudo_group": "2026122500+k", "pseudo_perm": "2026122600+k",
                              "baseD_repro": 2026121320, "baseA_repro": 2026121310,
                              "PC-H": "y* 2026122700+m; baseD 2026122800+m; D1 2026122810+m; group 2026124000+100m+k; perm 2026125000+100m+k"},
                    "threads": "BLAS 2 threads (OMP/OPENBLAS/MKL), single process", "peak_rss_MB_per_process": meta["peak_rss_MB"],
                    "deviations_from_frozen_plan": "none (implementation details fixed in D27_continuation_addendum.md before real-label H7b runs)"}


def load_pseudo(D):
    fs = sorted(glob.glob(os.path.join(W, f"d27_h7b_pseudo_{D}_*.npz")))
    parts = [np.load(f) for f in fs]
    k = np.concatenate([p["k"] for p in parts]); o = np.argsort(k)
    out = {key: np.concatenate([p[key] for p in parts])[o] for key in ("TE", "e_obs", "obs", "mu", "z", "n_cells")}
    out["k"] = k[o]; out["files"] = [os.path.basename(f) for f in fs]
    return out


PS = {}
designs = {"D1": ("baseD", "base_D x HLA5 (PRIMARY)", 100), "D2": ("baseA", "base_A x HLA5 (secondary)", 40),
           "D3": ("baseA", "base_A x HLA9 (secondary)", 40)}
DR = {}
for D, (bnm, desc, Kexp) in designs.items():
    ps = load_pseudo(D); PS[D] = ps
    K = len(ps["TE"])
    assert K == Kexp and np.array_equal(ps["k"], np.arange(K)), (D, K)
    assert np.all(ps["n_cells"] == meta[f"{D}_info"]["n_strata"])
    TE1 = float(C[f"{D}__P1__TE"]); TEn1 = C[f"{D}__P1__TE_null"]
    TE2 = float(C[f"{D}__P2__TE"])
    p_persist = float((1 + (TEn1 >= TE1).sum()) / (1 + len(TEn1)))
    p_attr = float((1 + (ps["TE"] <= TE2).sum()) / (1 + K))
    obs = C[f"{D}__P1__obs"]; mu = C[f"{D}__P1__mu"]; nul = C[f"{D}__P1__null_counts"]
    od = C[f"{D}__P1__obs_dep"]; ndp = C[f"{D}__P1__null_dep"]
    TEb = res["base_D" if bnm == "baseD" else "base_A"]["TE"]
    DR[D] = {"design": desc, "cells": meta[f"{D}_info"],
             "P1_persistence": {"TE_HLA_P2000": TE1, "P": int(len(TEn1)), "null_TE_q95": float(np.percentile(TEn1, 95)),
                                "p_persist": p_persist},
             "P2_attribution": {"TE_HLA_P500": TE2, "K_pseudo": K, "pseudo_TE_mean": float(ps["TE"].mean()), "pseudo_TE_sd": float(ps["TE"].std()),
                                "pseudo_TE_q05_q50_q95": [float(np.percentile(ps["TE"], q)) for q in (5, 50, 95)],
                                "n_pseudo_le_TE_HLA": int((ps["TE"] <= TE2).sum()), "p_attr": p_attr,
                                "p_attr_floor": float(1 / (1 + K)),
                                "mc_se_p_attr_approx": float(np.sqrt(p_attr * (1 - p_attr) / K))},
             "per_cell_real_HLA": {c: {"obs": int(obs[i]), "null_mean": float(mu[i]), "O/E": float(obs[i] / mu[i]),
                                       "e_std": float(C[f"{D}__P1__e_obs"][i]),
                                       "p_one_sided": float((1 + (nul[i] >= obs[i]).sum()) / (1 + nul.shape[1])),
                                       "pseudo_obs_mean": float(ps["obs"][:, i].mean()), "pseudo_null_mean_mean": float(ps["mu"][:, i].mean()),
                                       "pseudo_e_std_mean": float(ps["e_obs"][:, i].mean())} for i, c in enumerate(CELLS)},
             "depleted_descriptive": {c: {"obs": int(od[i]), "null_mean": float(ndp[i].mean()),
                                          "p_one_sided_upper": float((1 + (ndp[i] >= od[i]).sum()) / (1 + ndp.shape[1]))} for i, c in enumerate(DCELLS)},
             "fraction_of_base_excess_retained": {"base": bnm, "TE_base": TEb, "TE_HLA_P2000/TE_base": TE1 / TEb,
                                                  "TE_HLA_P500/TE_base": TE2 / TEb, "mean_TE_pseudo/TE_base": float(ps["TE"].mean()) / TEb},
             "pseudo_files": ps["files"]}

# Holm across the 3 attribution p-values
names = ["D1", "D2", "D3"]; pv = np.array([DR[d]["P2_attribution"]["p_attr"] for d in names])
o = np.argsort(pv); adj = np.empty(3); run = 0.0
for r, i in enumerate(o):
    run = max(run, min(1.0, (3 - r) * pv[i])); adj[i] = run
for d, a in zip(names, adj):
    DR[d]["P2_attribution"]["p_attr_Holm_D1toD3"] = float(a)


def category(p_attr, p_persist):
    if p_attr <= 0.05 and p_persist > 0.05:
        return "HLA attribution supported"
    if p_attr <= 0.05 and p_persist <= 0.05:
        return "Partial HLA attribution"
    if p_attr > 0.05 and p_persist <= 0.05:
        return "Persists conditional on HLA class II group (hypothesis-generating)"
    return "Inconclusive (efficiency loss alone can explain loss of significance)"


for d in names:
    pa = DR[d]["P2_attribution"]; pp = DR[d]["P1_persistence"]["p_persist"]
    DR[d]["category_unadjusted_p_attr"] = category(pa["p_attr"], pp)
    DR[d]["category_Holm_p_attr"] = category(pa["p_attr_Holm_D1toD3"], pp)
res["designs"] = DR
res["FROZEN_CATEGORY_H7b_PRIMARY_D1"] = DR["D1"]["category_unadjusted_p_attr"]
res["D1_category_changes_under_Holm"] = DR["D1"]["category_unadjusted_p_attr"] != DR["D1"]["category_Holm_p_attr"]

# ---------------- secondary descriptive: HVVW + top-10 base_D motifs ----------------
PR = np.load(os.path.join(W, "d13_prep.npz")); scan = PR["scan"]; wc = PR["wc"]
SA = np.load(os.path.join(W, "d13_scan_arrays.npz")); cT = SA["cT"]
assert np.array_equal(SA["scan"], scan)
zb = C["baseD__z"]; za = C["baseA__z"]; z1 = C["D1__P1__z"]; z2 = C["D2__P1__z"]; z3 = C["D3__P1__z"]
assert np.allclose(za, SA["zA"], atol=1e-6)  # base_A Z identical to D13 S-A Z
code = 0
for ch in "HVVW":
    code = code * 20 + d9.AA.index(ch)
jh = int(np.nonzero(scan == code)[0][0])
top = list(np.argsort(-zb, kind="stable")[:10])
sel = top + ([jh] if jh not in top else [])
rows = []
for j in sel:
    r = {"kmer": d9.kmer_str(int(scan[j])), "global_carriers": int(wc[scan[j]]), "carriers_T1D": int(cT[j]),
         "carriers_neg": int(wc[scan[j]] - cT[j]), "rare": bool(wc[scan[j]] <= 90), "top10_baseD_rank": (top.index(j) + 1) if j in top else None,
         "z_baseD": float(zb[j]), "z_baseA": float(za[j]), "z_D1": float(z1[j]), "z_D2": float(z2[j]), "z_D3": float(z3[j])}
    for D, zr in (("D1", z1), ("D2", z2), ("D3", z3)):
        zp = PS[D]["z"][:, j].astype(np.float64)
        r[f"pseudo_{D}_z_mean"] = float(zp.mean()); r[f"pct_realHLA_z_within_pseudo_{D}"] = float((zp <= zr[j]).mean())
    rows.append(r)
ref = np.nonzero((wc[scan] >= 28) & (wc[scan] <= 38) & (zb >= 2.5))[0]
ref = ref[ref != jh]
rat1 = z1[ref] / zb[ref]; rat2 = z2[ref] / zb[ref]
rp1 = PS["D1"]["z"][:, ref].astype(np.float64).mean(0) / zb[ref]
hv = {"ratio_zD1/zbaseD": float(z1[jh] / zb[jh]), "ratio_zD2/zbaseD": float(z2[jh] / zb[jh]),
      "ratio_pseudoD1mean/zbaseD": float(PS["D1"]["z"][:, jh].mean() / zb[jh])}
res["secondary_descriptive_HVVW_top10"] = {
    "status": "DESCRIPTIVE ONLY; HVVW was selected on the same data (winner's curse); top-10 by base_D Z (enriched)",
    "motifs": rows,
    "count_matched_reference": {"definition": "global carriers 28-38 AND base_D Z >= 2.5, HVVW excluded", "n_ref": int(len(ref)),
                                "ratio_zD1/zbaseD": {"mean": float(rat1.mean()), "q05_q50_q95": [float(np.percentile(rat1, q)) for q in (5, 50, 95)]},
                                "ratio_zD2/zbaseD": {"mean": float(rat2.mean()), "q05_q50_q95": [float(np.percentile(rat2, q)) for q in (5, 50, 95)]},
                                "ratio_pseudoD1mean/zbaseD": {"mean": float(rp1.mean()), "q05_q50_q95": [float(np.percentile(rp1, q)) for q in (5, 50, 95)]},
                                "HVVW": hv,
                                "HVVW_percentile_ratio_D1_in_ref": float((rat1 <= hv["ratio_zD1/zbaseD"]).mean()),
                                "HVVW_percentile_ratio_D2_in_ref": float((rat2 <= hv["ratio_zD2/zbaseD"]).mean())}}
with open(os.path.join(R, "D27_H7b_top_motifs.tsv"), "w") as fh:
    keys = list(rows[0].keys())
    fh.write("\t".join(keys) + "\n")
    for r in rows:
        fh.write("\t".join(f"{r[k]:.4f}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")

# ---------------- PC-H (if run) ----------------
pf = sorted(glob.glob(os.path.join(W, "d27_h7b_pch_*.npz")))
if pf:
    dd = {}
    for f in pf:
        dd.update(json.loads(str(np.load(f)["js"])))
    ms = sorted(dd, key=int)
    res["PC_H"] = {"status": "RUN", "n_draws": len(ms), "files": [os.path.basename(f) for f in pf], "draws": {m: dd[m] for m in ms},
                   "mean_TE_baseD": float(np.mean([dd[m]["TE_baseD"] for m in ms])),
                   "mean_TE_D1": float(np.mean([dd[m]["TE_D1"] for m in ms])),
                   "mean_TE_pseudo": float(np.mean([dd[m]["TE_pseudo_mean"] for m in ms])),
                   "n_draws_p_attr_le_0.05": int(sum(dd[m]["p_attr"] <= 0.05 for m in ms)),
                   "n_draws_p_baseD_le_0.05": int(sum(dd[m]["p_baseD"] <= 0.05 for m in ms)),
                   "note": "synthetic y* ~ Bernoulli(pi[HLA5]); P=300; K=19 (p_attr floor 0.05)"}
else:
    res["PC_H"] = {"status": "NOT RUN"}
with open(os.path.join(R, "D27_H7b_results.json"), "w") as fh:
    json.dump(res, fh, indent=1)
short = {"reproduction_all_identical": {k: v["all_identical"] for k, v in rep.items()},
         "TE_baseD": res["base_D"]["TE"], "p_TE_baseD": res["base_D"]["p_TE_one_sided"], "TE_baseA": res["base_A"]["TE"],
         "p_TE_baseA": res["base_A"]["p_TE_one_sided"],
         "designs": {d: {"TE_P2000": DR[d]["P1_persistence"]["TE_HLA_P2000"], "p_persist": DR[d]["P1_persistence"]["p_persist"],
                         "TE_P500": DR[d]["P2_attribution"]["TE_HLA_P500"], "pseudo_mean": DR[d]["P2_attribution"]["pseudo_TE_mean"],
                         "pseudo_q05_q50_q95": DR[d]["P2_attribution"]["pseudo_TE_q05_q50_q95"],
                         "p_attr": DR[d]["P2_attribution"]["p_attr"], "p_attr_Holm": DR[d]["P2_attribution"]["p_attr_Holm_D1toD3"],
                         "cat": DR[d]["category_unadjusted_p_attr"], "cat_Holm": DR[d]["category_Holm_p_attr"],
                         "retained": DR[d]["fraction_of_base_excess_retained"]} for d in names},
         "FROZEN_CATEGORY": res["FROZEN_CATEGORY_H7b_PRIMARY_D1"], "PC_H": res["PC_H"].get("status")}
print(json.dumps(short, indent=1))
