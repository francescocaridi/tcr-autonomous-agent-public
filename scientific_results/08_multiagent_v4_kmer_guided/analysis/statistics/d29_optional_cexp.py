#!/usr/bin/env python
"""D29 OPTIONAL (frozen plan s5, run because time permitted): multi-template (templates>=2) central 3-mers Kexp
(D08 'cent_t2' from work/statistics/d08_k3c_multi.npz; KmerBlock default filter as in D08) on primary rows CTRL vs FDR.
Base designs B0e (= B0 + log10 n canonical templates>=2 junctions, the D08 compartment-size adjustment) and B0 for continuity.
Models: M0 B0e, M1 B0e+Kexp, M2 B0e+H, M3 B0e+H+Kexp; plus B0+Kexp vs B0 (desc). Same primary folds (seeds 202612290+r).
Nulls PA/PB P each (seeds 202612292/202612293 regenerated on the same cells => identical permutations to primary first P columns).
Bootstrap B=1000 seed 202612291. Usage: d29_optional_cexp.py R P"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d29_common as c29
import numpy as np
from sklearn.metrics import roc_auc_score
dc = c29.dc; d14 = c29.d14

R = int(sys.argv[1]); P = int(sys.argv[2]); T0 = time.time()
start = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
D = c29.load()
z = np.load(os.path.join(dc.WORK, "d08_k3c_multi.npz")); assert list(z["rid"]) == list(D["rid"])
kx = dc.KmerBlock(z["cent_t2"].astype(np.float64))
rows, y = c29.select_rows(D, ("FDR",))
D["Hrich"], _ = c29.hrich_for_rows(D, rows)
YA = dc.strat_perms(y, c29.perm_cells_A(D, rows), P, 202612292); YB = dc.strat_perms(y, c29.perm_cells_B(D, rows), P, 202612293)
Yall = np.column_stack([y, YA, YB]); iA = np.arange(1, 1 + P); iB = np.arange(1 + P, 1 + 2 * P); allc = np.arange(Yall.shape[1])
folds = dc.make_folds((y * 10 + D["ageband"][rows]).astype(int), R, 202612290)


def make_Z2_ext(D_, kind, rows_, tr):
    return dc.make_Z(D_, kind, rows_, tr)


orig = d14.make_Z2
d14.make_Z2 = lambda D_, kind, rows_, tr: dc.make_Z(D_, kind, rows_, tr) if kind.startswith("B0e") else orig(D_, kind, rows_, tr)
spec = [("M0_B0e", "B0e", [], allc), ("M1_B0e+Kexp", "B0e", ["Kexp"], allc), ("M2_B0e+H", "B0e+H", [], allc),
        ("M3_B0e+H+Kexp", "B0e+H", ["Kexp"], allc), ("B0", "B0", [], np.array([0])), ("B0+Kexp", "B0", ["Kexp"], np.array([0]))]
mods = [{"name": a, "Z": b, "blocks": c, "cols": d} for a, b, c, d in spec]; Mb = {M["name"]: M for M in mods}
MET, OOF, HYP, tf = d14.run_engine2(D, rows, Yall, mods, {"Kexp": kx}, folds, d14.pooled_metric_fn, log=lambda s: None)
d14.make_Z2 = orig
W = dc.boot_counts(y, 1000, 202612291)
pairs = {"marg_Kexp_over_B0e__permA": c29.pair(MET, OOF, Mb, "M1_B0e+Kexp", "M0_B0e", y, W, iA),
         "cond_Kexp_beyond_B0e+H__permB": c29.pair(MET, OOF, Mb, "M3_B0e+H+Kexp", "M2_B0e+H", y, W, iB),
         "H_over_B0e__permA": c29.pair(MET, OOF, Mb, "M2_B0e+H", "M0_B0e", y, W, iA),
         "Kexp_over_B0(desc)": c29.pair(MET, OOF, Mb, "B0+Kexp", "B0", y, W, None)}
bm = c29.boot_vec(OOF, "M1_B0e+Kexp", y, W) - c29.boot_vec(OOF, "M0_B0e", y, W)
bc = c29.boot_vec(OOF, "M3_B0e+H+Kexp", y, W) - c29.boot_vec(OOF, "M2_B0e+H", y, W)
ci, nf = c29.ratio_ci(bc, bm)
att = {"point": 1 - pairs["cond_Kexp_beyond_B0e+H__permB"]["dAUC"] / pairs["marg_Kexp_over_B0e__permA"]["dAUC"], "boot95": [1 - ci[1], 1 - ci[0]],
       "boot_frac_marginal_le_0": float((bm <= 0).mean())}
mx = max(abs(roc_auc_score(y, OOF[nm][r]) - MET[nm]["pooled"][r, 0]) for nm in MET for r in range(R))
res = {"delegation": "D29", "component": "OPTIONAL Kexp (multi-template central 3-mers), secondary/descriptive; not part of the frozen decision rule",
       "start_utc": start, "R": R, "P": P, "pairs": pairs, "attenuation_H": att, "hyper": d14.hyp_summary2(HYP), "verify": mx,
       "D08_reference_note": "D08 R5 subset refits (T1D label) gave marginal multi-template gain +0.021 vs CTRL, +0.003 vs FDR (D08_key_results_and_deviations.json)",
       "seconds": round(time.time() - T0, 1), "end_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")}
json.dump(res, open(os.path.join(dc.RES, "D29_optional_Kexp_results.json"), "w"), indent=1)
print(json.dumps(c29.r4({k: {kk: v[kk] for kk in ["auc_base", "auc_full", "dAUC", "dAUC_boot95"] + (["p_one_sided"] if "p_one_sided" in v else [])} for k, v in pairs.items()}), indent=0))
print(json.dumps(c29.r4(att)), "verify", mx, "seconds", res["seconds"])
print({k: (v["lam_median"], v["n_at_upper_bound"]) for k, v in res["hyper"].items()})
