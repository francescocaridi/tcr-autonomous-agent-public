#!/usr/bin/env python
"""D09 DV-1 (post-hoc corrected estimator; D09_frozen_plan_addendum_DV1.md): cross-fitted burden coefficients.
Pipelines B0 (strat-perm null) and B0HX (pboot null), R=5 (first 5 main fold sets), nulls = first P columns of the main
null sets (identical seeds/generation). Usage: d09_run_dv1.py R P"""
import os, sys, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d09_common as dc
import d09_crossfit as cf
import numpy as np
from sklearn.linear_model import LogisticRegressionCV
from sklearn.model_selection import StratifiedKFold
from scipy.stats import spearmanr

R = int(sys.argv[1]); P = int(sys.argv[2])
T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
logf = open(os.path.join(dc.WORK, "d09_run_dv1.log"), "w")


def log(s):
    logf.write(s + "\n"); logf.flush()


M = dc.load_meta(); n = M["n"]; rows = np.arange(n); y = M["y"].copy()
C, T, w = dc.load_k4_central()
sup, CT = dc.superset(C, w, *dc.SUPERSET); del C
logT = np.log(T)
XT = np.log(CT + np.float32(0.5)) - logT[None, :].astype(np.float32)
# identical null generation as main run (then take the first P columns)
Ys = dc.strat_perms(y, M["strata"], 400, 20261290)[:, :P]
Zg = dc.make_Z(M, "B0HX", rows, rows)[:, 1:]
mu = Zg.mean(0); sd = Zg.std(0); sd[sd == 0] = 1
lr = LogisticRegressionCV(Cs=[0.01, 0.03, 0.1, 0.3, 1, 3, 10], cv=StratifiedKFold(5, shuffle=True, random_state=20261294),
                          scoring="neg_log_loss", max_iter=5000).fit((Zg - mu) / sd, y)
ph = lr.predict_proba((Zg - mu) / sd)[:, 1]
YbX = (np.random.default_rng(20261292).random((n, 600)) < ph[:, None]).astype(float)[:, :P]
Y = np.column_stack([y, Ys, YbX])
pipes = [{"name": "B0", "Z": "B0", "cols": np.r_[0, np.arange(1, 1 + P)]},
         {"name": "B0HX", "Z": "B0HX", "cols": np.r_[0, np.arange(1 + P, 1 + 2 * P)]}]
key = (y * 10 + M["ageband"]).astype(int)
folds = dc.make_folds(key, 10, 20261211)[:R]
Zfun = lambda kind, tr: dc.make_Z(M, kind, rows, tr)
log(f"setup {time.time() - T0:.1f}s C_pboot={lr.C_[0]}")
out, tf = cf.crossfit_engine(Zfun, XT, CT, logT, Y, pipes, folds, key, log=log)
W = dc.boot_counts(y, 1000, 20261213)
res = {"start": start, "status": "POST-HOC DV-1 (corrected estimator; exploratory)", "R": R, "P_each": P,
       "seconds_engine": round(sum(tf), 1), "pboot_C": float(lr.C_[0])}
res["dAUC_table"] = cf.summarize(out, y, R, W)
neg = y == 0
hla = {}; sub = {}; dep = {}
for nm, O in out.items():
    s = O["s_raw"]
    lab = np.array([dc.auc_cols(s[r].astype(float), np.repeat(y[:, None], s.shape[2], 1)) for r in range(R)]).mean(0)
    hla[nm] = {"burden_component_label_AUC_real": float(lab[0]), "null_label_AUC_mean": float(lab[1:].mean()),
               "null_label_AUC_q975": float(np.percentile(lab[1:], 97.5)),
               "p_label_AUC_real_ge_null": float((1 + (lab[1:] >= lab[0]).sum()) / len(lab))}
    for mk in dc.CHECK_MARKERS:
        v = M["mk"][mk]; sel = neg & (v != -1); yy = (v[sel] == 1).astype(float)
        a = np.array([dc.auc_cols(s[r][sel].astype(float), np.repeat(yy[:, None], s.shape[2], 1)) for r in range(R)]).mean(0)
        dv = np.abs(a - 0.5)
        hla[nm][mk] = {"AUC_real": float(a[0]), "null_absdev_q95": float(np.percentile(dv[1:], 95)),
                       "p_absdev_real_ge_null": float((1 + (dv[1:] >= dv[0]).sum()) / len(dv))}
    Oo = O["OOF_real"]; sub[nm] = {}
    for g in ["CTRL", "FDR", "SDR"]:
        sel = (y == 1) | (M["group"] == g); ys = y[sel]; Wg = dc.boot_counts(ys, 1000, 20261213)
        af = np.array([dc.auc_cols(Oo["m100"][r][sel][:, None], ys[:, None])[0] for r in range(R)])
        ab = np.array([dc.auc_cols(Oo["base"][r][sel][:, None], ys[:, None])[0] for r in range(R)])
        bf = np.mean([dc.boot_auc(Oo["m100"][r][sel], ys, Wg) for r in range(R)], 0)
        bb = np.mean([dc.boot_auc(Oo["base"][r][sel], ys, Wg) for r in range(R)], 0)
        sub[nm][f"T1D_vs_{g}(n={int(sel.sum())})"] = {"auc_base": float(ab.mean()), "auc_m100": float(af.mean()),
                                                     "dAUC": float((af - ab).mean()),
                                                     "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))]}
    sm = s[:, :, 0].mean(0)
    dep[nm] = {"spearman_s_vs_nrows_all": float(spearmanr(sm, M["n_rows"])[0]), "spearman_s_vs_nrows_neg": float(spearmanr(sm[neg], M["n_rows"][neg])[0]),
               "spearman_s_vs_age_neg": float(spearmanr(sm[neg], M["age"][neg])[0])}
res["burden_component_label_and_HLA_AUC"] = hla
res["subgroup_eval_m100"] = sub
res["depth_age_dependence"] = dep
res["end"] = datetime.datetime.now().isoformat(timespec="seconds"); res["seconds_total"] = round(time.time() - T0, 1)
with open(os.path.join(dc.RES, "D09_DV1_crossfit_results.json"), "w") as fh:
    json.dump(res, fh, indent=1)
np.savez_compressed(os.path.join(dc.WORK, "d09_dv1_arrays.npz"),
                    **{f"oof__{p}__{k}": v for p in out for k, v in out[p]["OOF_real"].items()},
                    **{f"auc__{p}__{k}": v for p in out for k, v in out[p]["AUC"].items()},
                    **{f"Bh_real__{p}": out[p]["Bh_real"] for p in out}, **{f"gamma_real__{p}": out[p]["gamma_real"] for p in out}, y=y)
with open(os.path.join(dc.RES, "D09_DV1_dauc_table.tsv"), "w") as fh:
    fh.write("pipeline\tmodel\tauc_base\tauc_full\tdAUC\trep_min\trep_max\tboot95_lo\tboot95_hi\tnull_P\tp_one_sided\tp_floor\tnull_mean\tnull_q975\n")
    for nm, t in res["dAUC_table"].items():
        for mo in ["m25", "m100", "m400", "enr100", "dep100"]:
            v = t[mo]
            fh.write(f"{nm}\t{mo}\t{t['auc_base_real']:.4f}\t{v['auc_full_real']:.4f}\t{v['dAUC']:.4f}\t{v['dAUC_rep_min']:.4f}\t{v['dAUC_rep_max']:.4f}\t"
                     f"{v['dAUC_boot95'][0]:.4f}\t{v['dAUC_boot95'][1]:.4f}\t{v['null_P']}\t{v['p_one_sided']:.4f}\t{v['p_floor']:.4f}\t"
                     f"{v['null_mean']:.4f}\t{v['null_q975']:.4f}\n")
print(json.dumps({k: res[k] for k in ["seconds_engine", "seconds_total"]}))
print(open(os.path.join(dc.RES, "D09_DV1_dauc_table.tsv")).read())
print(json.dumps({k: res[k] for k in ["burden_component_label_and_HLA_AUC", "subgroup_eval_m100", "depth_age_dependence"]}, indent=0))
logf.close()
