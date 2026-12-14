#!/usr/bin/env python
"""D08 Part A2 (frozen plan): HLA mediation of the S block (length, 1-mers, V, J) + E1-fixed reference Kc models.
Main folds R=10 (seeds 20261211+r), T1D vs all negatives. Nulls: strat perms (200, seed 20261251) for S|B0 and Kc|B0;
pboot from B0+H (500, seed 20261249) for S|H, Kc|H; pboot from B0+Hrich (500, seed 20261250) for S|Hrich, Kc|Hrich.
Bootstrap B=1000 seed 20261213. Output: results/statistics/D08_A2_S_mediation.json, D08_A2_dauc_table.tsv"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np

R = int(sys.argv[1]) if len(sys.argv) > 1 else 10
T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
logf = open(os.path.join(dc.WORK, "d08_a2.log"), "w")
D = dc.load_data(need_k3=True, need_exp=False, need_S=True)
n = D["n"]; y = D["y"]; rows = np.arange(n)
Ys = dc.strat_perms(y, D["strata"], 200, 20261251)
Yh, ih = dc.pboot(D, "B0+H", y, 500, 20261249)
Yr, ir = dc.pboot(D, "B0+Hrich", y, 500, 20261250)
Yall = np.hstack([y[:, None], Ys, Yh, Yr])
st = np.arange(1, 201); ph = np.arange(201, 701); pr = np.arange(701, 1201)
colsets = {"s": np.r_[0, st], "h": np.r_[0, ph], "r": np.r_[0, pr]}
blocks = {"S": dc.SBlock(D), "Kc": dc.KmerBlock(D["Cc"])}
models = [{"name": "B0", "Z": "B0", "blocks": [], "cols": "s"}, {"name": "B0+S", "Z": "B0", "blocks": ["S"], "cols": "s"},
          {"name": "B0+Kc", "Z": "B0", "blocks": ["Kc"], "cols": "s"},
          {"name": "B0+H", "Z": "B0+H", "blocks": [], "cols": "h"}, {"name": "B0+H+S", "Z": "B0+H", "blocks": ["S"], "cols": "h"},
          {"name": "B0+H+Kc", "Z": "B0+H", "blocks": ["Kc"], "cols": "h"},
          {"name": "B0+Hrich", "Z": "B0+Hrich", "blocks": [], "cols": "r"}, {"name": "B0+Hrich+S", "Z": "B0+Hrich", "blocks": ["S"], "cols": "r"},
          {"name": "B0+Hrich+Kc", "Z": "B0+Hrich", "blocks": ["Kc"], "cols": "r"}]
key = (y * 10 + D["ageband"]).astype(int)
folds = dc.make_folds(key, R, 20261211)
AUC, OOF, HYP, tf = dc.run_engine(D, rows, Yall, colsets, models, blocks, folds, log=lambda s: (logf.write(s + "\n"), logf.flush()))
W = dc.boot_counts(y, 1000, 20261213)
pairs = {"S|B0 (B0+S vs B0)": ("B0+S", "B0", st), "S|H (B0+H+S vs B0+H)": ("B0+H+S", "B0+H", ph),
         "S|Hrich (B0+Hrich+S vs B0+Hrich)": ("B0+Hrich+S", "B0+Hrich", pr),
         "Kc|B0 (B0+Kc vs B0) [E1-fixed]": ("B0+Kc", "B0", st), "Kc|H (B0+H+Kc vs B0+H) [E1-fixed]": ("B0+H+Kc", "B0+H", ph),
         "Kc|Hrich (B0+Hrich+Kc vs B0+Hrich) [null for cycle-1 A3]": ("B0+Hrich+Kc", "B0+Hrich", pr),
         "H|B0 (B0+H vs B0)": ("B0+H", "B0", None), "Hrich|B0 (B0+Hrich vs B0)": ("B0+Hrich", "B0", None)}
res = {"start": start, "R": R, "pboot_models": {"B0+H": ih, "B0+Hrich": ir},
       "single": {k: dc.summarize_single(AUC, OOF, k, y, W) for k in AUC},
       "pairs": {k: dc.summarize_pair(AUC, OOF, f, b, y, W, cs) for k, (f, b, cs) in pairs.items()},
       "hyper_real_column": dc.hyp_summary(HYP), "seconds_per_fold_mean": float(np.mean(tf))}
p = res["pairs"]
d0 = p["S|B0 (B0+S vs B0)"]["dAUC_mean_over_repeats"]
res["approx_mediated_share_of_S_increment"] = {
    "by_H": 1 - p["S|H (B0+H+S vs B0+H)"]["dAUC_mean_over_repeats"] / d0,
    "by_Hrich": 1 - p["S|Hrich (B0+Hrich+S vs B0+Hrich)"]["dAUC_mean_over_repeats"] / d0,
    "note": "approximate: increments on different baselines (AUC not additive)"}
# bootstrap CI for the difference of increments S|B0 - S|Hrich (paired over repertoires)
def bmean(nm):
    return np.mean([dc.boot_auc(OOF[nm][r], y, W) for r in range(R)], 0)
bS0 = bmean("B0+S") - bmean("B0"); bSr = bmean("B0+Hrich+S") - bmean("B0+Hrich"); bSh = bmean("B0+H+S") - bmean("B0+H")
res["diff_increments_boot95"] = {"S|B0 - S|H": [float(np.percentile(bS0 - bSh, q)) for q in (2.5, 97.5)],
                                 "S|B0 - S|Hrich": [float(np.percentile(bS0 - bSr, q)) for q in (2.5, 97.5)]}
res["end"] = datetime.datetime.now().isoformat(timespec="seconds"); res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(os.path.join(dc.RES, "D08_A2_S_mediation.json"), "w"), indent=1)
np.savez_compressed(os.path.join(dc.WORK, "d08_a2_oof_null.npz"), **{f"oof__{k}": v for k, v in OOF.items()}, **{f"auc__{k}": v for k, v in AUC.items()})
with open(os.path.join(dc.RES, "D08_A2_dauc_table.tsv"), "w") as fh:
    fh.write("contrast\tauc_full\tauc_base\tdAUC_mean\tdAUC_rep_min\tdAUC_rep_max\tboot95_lo\tboot95_hi\tnull_P\tp_one_sided\tp_at_floor\tnull_q95\n")
    for k, v in p.items():
        fh.write(f"{k}\t{v['auc_full_mean']:.4f}\t{v['auc_base_mean']:.4f}\t{v['dAUC_mean_over_repeats']:.4f}\t{v['dAUC_per_repeat_min']:.4f}\t"
                 f"{v['dAUC_per_repeat_max']:.4f}\t{v['dAUC_boot95'][0]:.4f}\t{v['dAUC_boot95'][1]:.4f}\t{v.get('perm_P', '')}\t"
                 f"{v.get('perm_p_one_sided', '')}\t{v.get('p_at_floor', '')}\t{v.get('null_dAUC_q95', '')}\n")
print(open(os.path.join(dc.RES, "D08_A2_dauc_table.tsv")).read())
print(json.dumps({k: res[k] for k in ["approx_mediated_share_of_S_increment", "diff_increments_boot95", "pboot_models", "seconds", "seconds_per_fold_mean"]}, indent=1))
print({k: (v["lam_median"], v["n_at_lower_bound"], v["n_at_upper_bound"]) for k, v in res["hyper_real_column"].items()})
