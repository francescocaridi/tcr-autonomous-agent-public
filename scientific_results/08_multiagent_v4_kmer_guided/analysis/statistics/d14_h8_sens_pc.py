#!/usr/bin/env python
"""D14 H8 sensitivity + positive controls (frozen plan + addendum DEV-1: corrected re-residualized masked kernel).
(1) Grouped CV (StratifiedGroupKFold, 19 HLA-identical components, key label, R=5, seeds 20261211+r): M0-M3, real only.
(2) Positive controls among NEGATIVES (label-free w.r.t. T1D): Z = B0+Hs; P0 B0+Hs | P1 +Kc | P2 +Kcs | P3 +Kc+Kcs; R=5;
    null: within-cell permutation (stratum x age band x sex) P=200 (seed 20261404); attenuation flips f in {.1,.2,.3,.4} x 20
    (seed 20261405). PC-A DQB1*06:02; PC-A2 DQ8; PC-B composite (06:02 in S1/S2, non-06:02 in S4; rows S1,S2,S4).
Bootstrap B=1000 seed 20261213. Output: results/statistics/D14_H8_sensitivity_posctrl.json"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d14_common as d14
import d08_common as dc
import numpy as np

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
D = d14.load_all(need_S=False)
n = D["n"]; y = D["y"]; s = D["stratum"]; NS = 5
blocks = {"Kc": dc.KmerBlock(D["Cc"]), "Kcs": d14.Masked("Kc", s, reresid=True)}
out = {"start": start, "masked_kernel_reresidualized_DEV1": True}


def mk_models(zk, cols, pref):
    return [{"name": f"{pref}0", "Z": zk, "blocks": [], "cols": cols}, {"name": f"{pref}1", "Z": zk, "blocks": ["Kc"], "cols": cols},
            {"name": f"{pref}2", "Z": zk, "blocks": ["Kcs"], "cols": cols}, {"name": f"{pref}3", "Z": zk, "blocks": ["Kc", "Kcs"], "cols": cols}]


# (1) grouped CV
rows = np.arange(n); mods = mk_models("B0+Hx", np.array([0]), "M")
Mb = {M["name"]: M for M in mods}
folds = dc.make_folds(y.astype(int), 5, 20261211, groups=D["hla_ident_group"])
MET, OOF, HYP, _ = d14.run_engine2(D, rows, y[:, None], mods, blocks, folds, d14.make_metric_fn(s, NS), log=lambda x: None)
W = dc.boot_counts(y, 1000, 20261213)
g = {}
for f, b in [("M3", "M1"), ("M2", "M0"), ("M1", "M0"), ("M3", "M0")]:
    for met in ["strat", "pooled"]:
        g[f"{f}_vs_{b}_{met}"] = d14.summarize(MET, OOF, Mb[f], Mb[b], met, None, y, W, s, NS)
out["grouped_cv_hla_identical_R5"] = {"contrasts": g, "hyper": d14.hyp_summary2(HYP)}
print("grouped", json.dumps({k: [round(v["dAUC"], 4), [round(x, 4) for x in v["dAUC_boot95"]]] for k, v in g.items()}), flush=True)

# (2) positive controls
neg = y == 0
m602 = D["mk"]["DQB1*06:02(protective)"]; mdq8 = D["mk"]["DQ8(DQB1*03:02)"]
pcs = {"PC-A_DQB1*06:02": (m602.astype(float), neg & (m602 != -1)),
       "PC-A2_DQ8(DQB1*03:02)": (mdq8.astype(float), neg & (mdq8 != -1)),
       "PC-B_composite_opposite_direction": (np.where(s == 3, 1 - m602, m602).astype(float), neg & (m602 != -1) & np.isin(s, [0, 1, 3]))}
FS = [0.1, 0.2, 0.3, 0.4]; NF = 20; PP = 200
pcout = {}
for name, (T, sel) in pcs.items():
    t1 = time.time()
    r_ = np.nonzero(sel)[0]; Tt = T[r_]; ss = s[r_]
    rng = np.random.default_rng(20261405)
    Yf = np.column_stack([np.where(rng.random(len(r_)) < f, 1 - Tt, Tt) for f in FS for _ in range(NF)])
    cells = ss * 1000 + D["ageband"][r_] * 10 + D["sexcat"][r_]
    Yp = dc.strat_perms(Tt, cells, PP, 20261404)
    Yall = np.hstack([Tt[:, None], Yf, Yp])
    fl = np.arange(1, 1 + len(FS) * NF); pm = np.arange(1 + len(FS) * NF, 1 + len(FS) * NF + PP)
    cols = np.arange(Yall.shape[1])
    mods = mk_models("B0+Hs", cols, "P"); Mb = {M["name"]: M for M in mods}
    key = (Tt * 10 + D["ageband"][r_]).astype(int)
    folds = dc.make_folds(key, 5, 20261211)
    MET, OOF, HYP, _ = d14.run_engine2(D, r_, Yall, mods, blocks, folds, d14.make_metric_fn(ss, NS), log=lambda x: None)
    Wt = dc.boot_counts(Tt, 1000, 20261213)
    res = {"n": int(len(r_)), "n_target_pos": int(Tt.sum()),
           "by_stratum_pos_neg": {d14.STRATA_NAMES[k]: [int(Tt[ss == k].sum()), int((ss == k).sum() - Tt[ss == k].sum())] for k in range(NS)},
           "auc_real": {nm: {met: float(np.mean(v[:, 0])) for met, v in MET[nm].items()} for nm in MET}}
    con = {}
    for f, b in [("P1", "P0"), ("P2", "P0"), ("P3", "P1"), ("P3", "P0")]:
        c = d14.summarize(MET, OOF, Mb[f], Mb[b], "strat", pm, Tt, Wt, ss, NS)
        att = {}
        for i, fr in enumerate(FS):
            idx = fl[i * NF:(i + 1) * NF]
            d = MET[f]["strat"][:, idx].mean(0) - MET[b]["strat"][:, idx].mean(0)
            att[str(fr)] = {"dAUC_median": float(np.median(d)), "dAUC_q10_q90": [float(np.percentile(d, 10)), float(np.percentile(d, 90))],
                            "detect_rate_gt_null_q95": float((d > c["null_q95"]).mean()),
                            "base_strat_auc_mean": float(MET[b]["strat"][:, idx].mean()), "full_strat_auc_mean": float(MET[f]["strat"][:, idx].mean())}
        c["attenuation"] = att
        con[f"{f}_vs_{b}_strat"] = c
    con["P1_vs_P0_pooled"] = d14.summarize(MET, OOF, Mb["P1"], Mb["P0"], "pooled", pm, Tt, Wt, ss, NS)
    res["contrasts"] = con; res["hyper_real"] = d14.hyp_summary2(HYP); res["seconds"] = round(time.time() - t1, 1)
    pcout[name] = res
    print(name, res["n"], res["n_target_pos"], json.dumps(res["by_stratum_pos_neg"]), flush=True)
    for k, v in con.items():
        print("  ", k, round(v["auc_base"], 4), round(v["auc_full"], 4), "d", round(v["dAUC"], 4), [round(x, 4) for x in v["dAUC_boot95"]],
              "p", round(v["p_one_sided"], 4), "nullq95", round(v["null_q95"], 4),
              {fr: (round(a["dAUC_median"], 4), a["detect_rate_gt_null_q95"]) for fr, a in v.get("attenuation", {}).items()}, flush=True)
out["posctrl_negatives"] = pcout
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds"] = round(time.time() - T0, 1)
json.dump(out, open(os.path.join(dc.RES, "D14_H8_sensitivity_posctrl.json"), "w"), indent=1)
print("seconds", out["seconds"])
