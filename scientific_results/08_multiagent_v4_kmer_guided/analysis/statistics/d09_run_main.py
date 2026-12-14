#!/usr/bin/env python
"""D09 main run (H3, cycle 2): sparse central 4-mer motif-carrier burden, in-fold selection, three pipelines
(B0 marginal-secondary; B0+H coarse-HLA sensitivity; B0+HX = B0+H+Hrich PRIMARY), nulls re-run the full pipeline.
Usage: d09_run_main.py MODE R P_B0 P_H P_HX
  MODE=timing -> SYNTHETIC random labels (no real labels used), 1 fold, verification asserts, timing JSON only.
  MODE=full   -> frozen analysis (D09_frozen_plan.md).
Seeds: folds 20261211+r; bootstrap 20261213; strat perms 20261290; pboot B0+H 20261291; pboot B0+HX 20261292;
pboot logistic CV split 20261294; synthetic timing labels 777."""
import os, sys, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d09_common as dc
import numpy as np
from sklearn.linear_model import LogisticRegressionCV
from sklearn.model_selection import StratifiedKFold

MODE = sys.argv[1]; R = int(sys.argv[2]); PB0 = int(sys.argv[3]); PH = int(sys.argv[4]); PHX = int(sys.argv[5])
T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
logf = open(os.path.join(dc.WORK, f"d09_run_main_{MODE}.log"), "w")


def log(s):
    logf.write(s + "\n"); logf.flush()


M = dc.load_meta(); n = M["n"]; rows = np.arange(n)
C, T, w = dc.load_k4_central()
sup, CT = dc.superset(C, w, *dc.SUPERSET); del C
logT = np.log(T)
XT = np.log(CT + np.float32(0.5)) - logT[None, :].astype(np.float32)
log(f"loaded {time.time() - T0:.1f}s; superset {len(sup)}")
y = M["y"].copy()

if MODE == "timing":
    rng = np.random.default_rng(777)
    y_syn = (rng.random(n) < 0.33).astype(float)
    ncol = 1 + PB0 + PH + PHX
    Y = np.column_stack([y_syn] + [rng.permutation(y_syn) for _ in range(ncol - 1)])
    key = (y_syn * 10 + M["ageband"]).astype(int)
else:
    Ys = dc.strat_perms(y, M["strata"], PB0, 20261290)

    def pboot(kind, P, seed):
        Zg = dc.make_Z(M, kind, rows, rows)[:, 1:]
        mu = Zg.mean(0); sd = Zg.std(0); sd[sd == 0] = 1
        lr = LogisticRegressionCV(Cs=[0.01, 0.03, 0.1, 0.3, 1, 3, 10], cv=StratifiedKFold(5, shuffle=True, random_state=20261294),
                                  scoring="neg_log_loss", max_iter=5000).fit((Zg - mu) / sd, y)
        ph = lr.predict_proba((Zg - mu) / sd)[:, 1]
        rg = np.random.default_rng(seed)
        return (rg.random((n, P)) < ph[:, None]).astype(float), float(lr.C_[0]), float(dc.auc_cols(ph[:, None], y[:, None])[0])

    YbH, C_H, aucH = pboot("B0H", PH, 20261291)
    YbX, C_X, aucX = pboot("B0HX", PHX, 20261292)
    Y = np.column_stack([y, Ys, YbH, YbX])
    key = (y * 10 + M["ageband"]).astype(int)
i0 = 1
cB0 = np.r_[0, np.arange(i0, i0 + PB0)]; i0 += PB0
cH = np.r_[0, np.arange(i0, i0 + PH)]; i0 += PH
cX = np.r_[0, np.arange(i0, i0 + PHX)]
pipes = [{"name": "B0", "Z": "B0", "cols": cB0}, {"name": "B0H", "Z": "B0H", "cols": cH}, {"name": "B0HX", "Z": "B0HX", "cols": cX}]
folds = dc.make_folds(key, R, 20261211)
Zfun = lambda kind, tr: dc.make_Z(M, kind, rows, tr)
if MODE == "timing":
    folds = [folds[0][:1]]
log(f"setup done {time.time() - T0:.1f}s; Y {Y.shape}")
t1 = time.time()
out, tfold = dc.burden_engine(Zfun, XT, CT, logT, Y, pipes, folds, log=log, verify=(MODE == "timing"))
t_eng = time.time() - t1
import resource
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
if MODE == "timing":
    res = {"start": start, "mode": "timing (synthetic labels; no real-label outcome computed)", "ncol": int(Y.shape[1]),
           "seconds_one_fold_all_pipelines": round(t_eng, 1), "projected_engine_seconds": round(t_eng * 5 * 10, 0),
           "projection_note": "x5 folds x R=10", "peak_rss_MB": round(rss), "superset_size": int(len(sup)),
           "band_size_fold0": out["B0"]["band_size"][0], "verify": "score and OLS asserts passed"}
    with open(os.path.join(dc.RES, "D09_timing_main.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1)); sys.exit(0)

# ======================= summaries (full mode) =======================
W = dc.boot_counts(y, 1000, 20261213)
res = {"start": start, "R": R, "P_B0_stratperm": PB0, "P_H_pboot": PH, "P_HX_pboot": PHX, "seconds_engine": round(t_eng, 1),
       "peak_rss_MB": round(rss), "superset_size": int(len(sup)),
       "pboot_models": {"B0H": {"C": C_H, "insample_auc": aucH}, "B0HX": {"C": C_X, "insample_auc": aucX}},
       "band_size": {k: [int(np.min(v["band_size"])), int(np.max(v["band_size"]))] for k, v in out.items()},
       "Hrich_n_columns": int(M["Hrich"].shape[1])}
models = ["m25", "m100", "m400", "enr100", "dep100"]
tab = {}
for P in pipes:
    nm = P["name"]; O = out[nm]; A = O["AUC"]
    bb = np.mean([dc.boot_auc(O["OOF_real"]["base"][r], y, W) for r in range(R)], 0)
    tab[nm] = {"auc_base_real": float(A["base"][:, 0].mean()), "auc_base_boot95": [float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))]}
    for mo in models:
        d_rep = A[mo][:, 0] - A["base"][:, 0]; d_obs = float(d_rep.mean())
        nd = (A[mo][:, 1:] - A["base"][:, 1:]).mean(0)
        bf = np.mean([dc.boot_auc(O["OOF_real"][mo][r], y, W) for r in range(R)], 0)
        tab[nm][mo] = {"auc_full_real": float(A[mo][:, 0].mean()), "dAUC": d_obs, "dAUC_rep_min": float(d_rep.min()),
                       "dAUC_rep_max": float(d_rep.max()),
                       "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))],
                       "null_P": int(len(nd)), "p_one_sided": float((1 + (nd >= d_obs).sum()) / (1 + len(nd))),
                       "p_floor": float(1 / (1 + len(nd))),
                       "null_mean": float(nd.mean()), "null_sd": float(nd.std()), "null_q95": float(np.percentile(nd, 95)),
                       "null_q975": float(np.percentile(nd, 97.5)), "null_q99": float(np.percentile(nd, 99))}
res["dAUC_table"] = tab
# ---- stability of selected motif sets (m=100) ----
stab = {}
for P in pipes:
    nm = P["name"]; S = out[nm]["sets"]; Rr, F, c = S.shape[:3]; K = Rr * F
    ov = np.zeros((c, 2))
    for j in range(c):
        for d in range(2):
            u, cnt = np.unique(S[:, :, j, d, :].reshape(-1), return_counts=True)
            ov[j, d] = (cnt * (cnt - 1) / 2).sum() / (K * (K - 1) / 2) / S.shape[-1]
    stab[nm] = {}
    for d, dn in enumerate(["T1D_enriched", "T1D_depleted"]):
        stab[nm][dn] = {"mean_pairwise_overlap_real": float(ov[0, d]), "null_mean": float(ov[1:, d].mean()),
                        "null_q95": float(np.percentile(ov[1:, d], 95)), "null_max": float(ov[1:, d].max()),
                        "p_real_ge_null": float((1 + (ov[1:, d] >= ov[0, d]).sum()) / c)}
res["stability_m100_mean_pairwise_overlap_fraction_over_50_fold_sets"] = stab
# ---- HLA predictivity of the OOF burden component among negatives (D05 'weakens' criterion) ----
neg = y == 0
hla = {}
for P in pipes:
    nm = P["name"]; s = out[nm]["s_raw"]  # (R, n, c)
    lab_auc = np.mean([dc.auc_cols(s[r][:, [0]].astype(float), y[:, None])[0] for r in range(R)])
    hla[nm] = {"burden_component_label_AUC_real": float(lab_auc)}
    for mk in dc.CHECK_MARKERS:
        v = M["mk"][mk]; sel = neg & (v != -1); yy = (v[sel] == 1).astype(float)
        a = np.mean([dc.auc_cols(s[r][sel].astype(float), np.repeat(yy[:, None], s.shape[2], 1)) for r in range(R)], 0)
        dev = np.abs(a - 0.5)
        hla[nm][mk] = {"n": int(sel.sum()), "n_carriers": int(yy.sum()), "AUC_real": float(a[0]),
                       "null_absdev_mean": float(dev[1:].mean()), "null_absdev_q95": float(np.percentile(dev[1:], 95)),
                       "p_absdev_real_ge_null": float((1 + (dev[1:] >= dev[0]).sum()) / len(dev))}
res["HLA_predictivity_of_burden_among_negatives"] = hla
# ---- subgroup evaluation of OOF (study group used for evaluation only) ----
sub = {}
for P in pipes:
    nm = P["name"]; O = out[nm]["OOF_real"]; sub[nm] = {}
    for g in ["CTRL", "FDR", "SDR"]:
        sel = (y == 1) | (M["group"] == g); ys = y[sel]; Wg = dc.boot_counts(ys, 1000, 20261213)
        af = np.array([dc.auc_cols(O["m100"][r][sel][:, None], ys[:, None])[0] for r in range(R)])
        ab = np.array([dc.auc_cols(O["base"][r][sel][:, None], ys[:, None])[0] for r in range(R)])
        bf = np.mean([dc.boot_auc(O["m100"][r][sel], ys, Wg) for r in range(R)], 0)
        bb = np.mean([dc.boot_auc(O["base"][r][sel], ys, Wg) for r in range(R)], 0)
        sub[nm][f"T1D_vs_{g}(n={int(sel.sum())})"] = {"auc_base": float(ab.mean()), "auc_m100": float(af.mean()),
                                                     "dAUC": float((af - ab).mean()),
                                                     "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))]}
res["subgroup_eval_m100"] = sub
# ---- depth dependence of the OOF burden component ----
from scipy.stats import spearmanr
dep = {}
for P in pipes:
    nm = P["name"]; sm = out[nm]["s_raw"][:, :, 0].mean(0)
    dep[nm] = {"spearman_s_vs_log_nrows_all": float(spearmanr(sm, M["n_rows"])[0]),
               "spearman_s_vs_log_nrows_neg": float(spearmanr(sm[neg], M["n_rows"][neg])[0]),
               "spearman_s_vs_age_neg": float(spearmanr(sm[neg], M["age"][neg])[0])}
res["depth_age_dependence_of_burden_component"] = dep
# ---- motif tables (real column; EXPLORATORY, adaptively selected on the discovery set) ----
Call = None
k4 = np.load(os.path.join(dc.REPR, "k4_pos2_unique.npy"), mmap_mode="r")
mot = {}
rows_out = []
for P in ["B0", "B0HX"]:
    sets = out[P]["real_sets400"]; K = len(sets)
    for d, dn in enumerate(["T1D_enriched", "T1D_depleted"]):
        u, cnt = np.unique(np.concatenate([s[d][:dc.M_PRIMARY] for s in sets]), return_counts=True)
        o = np.argsort(-cnt)
        mot[f"{P}::{dn}"] = {"n_distinct_selected": int(len(u)), "n_selected_in_ge_50pct_folds": int((cnt >= K / 2).sum()),
                             "n_selected_in_all_folds": int((cnt == K).sum()), "max_freq": float(cnt.max() / K)}
        for j in o[:40]:
            gi = int(sup[u[j]]); xc = np.asarray(k4[:, 1, gi], dtype=float)
            rate = xc / T * 1e6
            row = {"pipeline": P, "direction": dn, "kmer": dc.kmer_str(gi), "sel_freq": round(cnt[j] / K, 3),
                   "witness_all": round(float((xc > 0).mean()), 4), "witness_T1D": round(float((xc[y == 1] > 0).mean()), 4),
                   "witness_neg": round(float((xc[neg] > 0).mean()), 4),
                   "rate_per_M_T1D": round(float(rate[y == 1].mean()), 3), "rate_per_M_neg": round(float(rate[neg].mean()), 3)}
            for mk in dc.CHECK_MARKERS:
                v = M["mk"][mk]; sel = neg & (v != -1)
                row[f"AUCneg_{mk.split('(')[0]}"] = round(float(dc.auc_cols(np.log(xc[sel] + 0.5)[:, None] - logT[sel][:, None],
                                                                            (v[sel] == 1).astype(float)[:, None])[0]), 3)
            rows_out.append(row)
res["motif_selection_summary_real"] = mot
with open(os.path.join(dc.RES, "D09_motif_candidates_EXPLORATORY.tsv"), "w") as fh:
    ks = list(rows_out[0].keys()); fh.write("\t".join(ks) + "\n")
    for r_ in rows_out:
        fh.write("\t".join(str(r_[k]) for k in ks) + "\n")
res["end"] = datetime.datetime.now().isoformat(timespec="seconds"); res["seconds_total"] = round(time.time() - T0, 1)
with open(os.path.join(dc.RES, "D09_main_results.json"), "w") as fh:
    json.dump(res, fh, indent=1)
np.savez_compressed(os.path.join(dc.WORK, "d09_main_arrays.npz"),
                    **{f"auc__{p}__{k}": v for p in out for k, v in out[p]["AUC"].items()},
                    **{f"oof__{p}__{k}": v for p in out for k, v in out[p]["OOF_real"].items()},
                    **{f"realB100__{p}": out[p]["real_B100"] for p in out},
                    **{f"sraw_real__{p}": out[p]["s_raw"][:, :, 0] for p in out},
                    **{f"realsets400__{p}": np.array([np.stack(s) for s in out[p]["real_sets400"]]) for p in out},
                    sup=sup, y=y, rid=M["rid"])
with open(os.path.join(dc.RES, "D09_main_dauc_table.tsv"), "w") as fh:
    fh.write("pipeline\tmodel\tauc_base\tauc_full\tdAUC\trep_min\trep_max\tboot95_lo\tboot95_hi\tnull_P\tp_one_sided\tp_floor\tnull_mean\tnull_q975\n")
    for nm, t in tab.items():
        for mo in models:
            v = t[mo]
            fh.write(f"{nm}\t{mo}\t{t['auc_base_real']:.4f}\t{v['auc_full_real']:.4f}\t{v['dAUC']:.4f}\t{v['dAUC_rep_min']:.4f}\t"
                     f"{v['dAUC_rep_max']:.4f}\t{v['dAUC_boot95'][0]:.4f}\t{v['dAUC_boot95'][1]:.4f}\t{v['null_P']}\t"
                     f"{v['p_one_sided']:.4f}\t{v['p_floor']:.4f}\t{v['null_mean']:.4f}\t{v['null_q975']:.4f}\n")
print(json.dumps({k: res[k] for k in ["seconds_engine", "seconds_total", "peak_rss_MB"]}, indent=1))
print(open(os.path.join(dc.RES, "D09_main_dauc_table.tsv")).read())
logf.close()
