#!/usr/bin/env python
"""D09 sensitivity analyses with the DV-1 (cross-fitted) estimator, REAL label only (addendum DV-1/DV-2):
D8 positive control (negatives; DR3_any / DR4_any; Z=B0; R=3), D5 grouped CV (HLA-identical components; R=3),
D7 common band (w in (0.5,1]; R=5), D6 beyond dense central 3-mers Kc (kernel ridge; R=5; uses DV-1 honest burdens),
D4 binomial thinning to min central total (seed 20261293; R=3). Plus diagnostic of frozen-null calibration (base AUC under
null labels). Checkpoints JSON after every section."""
import os, sys, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d09_common as dc
import d09_crossfit as cf
import numpy as np

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
OUTF = os.path.join(dc.RES, "D09_sensitivity_results.json")
logf = open(os.path.join(dc.WORK, "d09_sens.log"), "w")


def log(s):
    logf.write(s + "\n"); logf.flush()


res = {"start": start, "status": "DV-1 estimator; real label only unless stated; descriptive (bootstrap CIs)"}


def ckpt():
    res["seconds_so_far"] = round(time.time() - T0, 1)
    with open(OUTF, "w") as fh:
        json.dump(res, fh, indent=1)


M = dc.load_meta(); n = M["n"]; rows = np.arange(n); y = M["y"].copy()
key = (y * 10 + M["ageband"]).astype(int)
W = dc.boot_counts(y, 1000, 20261213)
main_folds = dc.make_folds(key, 10, 20261211)

# ---- diagnostic: frozen-null calibration (base-model AUC under null labels vs real) ----
A = np.load(os.path.join(dc.WORK, "d09_main_arrays.npz"))
diag = {}
for p in ["B0", "B0H", "B0HX"]:
    b = A[f"auc__{p}__base"]; m = A[f"auc__{p}__m100"]
    diag[p] = {"base_auc_real": float(b[:, 0].mean()), "base_auc_null_mean": float(b[:, 1:].mean()),
               "base_auc_null_q025_q975": [float(np.percentile(b[:, 1:].mean(0), 2.5)), float(np.percentile(b[:, 1:].mean(0), 97.5))],
               "frozen_dAUC_null_corr_with_null_base_auc": float(np.corrcoef(b[:, 1:].mean(0), (m - b)[:, 1:].mean(0))[0, 1])}
res["diag_frozen_null_calibration"] = diag
ckpt()

C, T, w = dc.load_k4_central()
Tmin = float(T.min())


def prep(lo, hi):
    sup, CT = dc.superset(C, w, lo, hi)
    logT = np.log(T)
    XT = np.log(CT + np.float32(0.5)) - logT[None, :].astype(np.float32)
    return XT, CT, logT


def pair(out, nm, yy, Wb, R, mo="m100"):
    O = out[nm]; Aa = O["AUC"]
    bb = np.mean([dc.boot_auc(O["OOF_real"]["base"][r], yy, Wb) for r in range(R)], 0)
    bf = np.mean([dc.boot_auc(O["OOF_real"][mo][r], yy, Wb) for r in range(R)], 0)
    d = Aa[mo][:, 0] - Aa["base"][:, 0]
    return {"auc_base": round(float(Aa["base"][:, 0].mean()), 4), "auc_full": round(float(Aa[mo][:, 0].mean()), 4),
            "dAUC": round(float(d.mean()), 4), "dAUC_rep_range": [round(float(d.min()), 4), round(float(d.max()), 4)],
            "dAUC_boot95": [round(float(np.percentile(bf - bb, 2.5)), 4), round(float(np.percentile(bf - bb, 97.5)), 4)],
            "gamma_mean[enr,dep]": [round(float(x), 4) for x in O["gamma_real"].reshape(-1, 2).mean(0)]}


XT, CT, logT = prep(*dc.SUPERSET)
Zfun = lambda kind, tr: dc.make_Z(M, kind, rows, tr)
pipes2 = [{"name": "B0", "Z": "B0", "cols": np.array([0])}, {"name": "B0HX", "Z": "B0HX", "cols": np.array([0])}]
# ---- D8 positive control (negatives only; disease-label-free) ----
d8 = {}
for mk in ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)"]:
    v = M["mk"][mk]; rs = np.nonzero((y == 0) & (v != -1))[0]; ym = (v[rs] == 1).astype(float)
    ks = (ym * 10 + M["ageband"][rs]).astype(int)
    fo = dc.make_folds(ks, 3, 20261211)
    out, tf = cf.crossfit_engine(lambda kind, tr: dc.make_Z(M, kind, rs, tr), XT[:, rs], CT[:, rs], logT[rs], ym[:, None],
                                 [{"name": "B0", "Z": "B0", "cols": np.array([0])}], fo, ks, log=log)
    d8[mk] = {"n": int(len(rs)), "n_carriers": int(ym.sum()), "B0_vs_B0+burden_m100": pair(out, "B0", ym, dc.boot_counts(ym, 1000, 20261213), 3),
              "B0_vs_B0+burden_m400": pair(out, "B0", ym, dc.boot_counts(ym, 1000, 20261213), 3, "m400"),
              "seconds": round(sum(tf), 1)}
    log(f"D8 {mk} done")
res["D8_positive_control_negatives"] = d8; ckpt()
# ---- D5 grouped CV (HLA-identical components) ----
fo = dc.make_folds(key, 3, 20261211, groups=M["hla_ident_group"])
out, tf = cf.crossfit_engine(Zfun, XT, CT, logT, y[:, None], pipes2, fo, key, log=log)
res["D5_grouped_cv_hla_identical"] = {nm: pair(out, nm, y, W, 3) for nm in ["B0", "B0HX"]}
res["D5_grouped_cv_hla_identical"]["seconds"] = round(sum(tf), 1); ckpt()
del XT, CT
# ---- D7 common band ----
XT, CT, logT = prep(0.4, 1.0)
out7, tf = cf.crossfit_engine(Zfun, XT, CT, logT, y[:, None], pipes2, main_folds[:5], key, band=(0.5 + 1e-9, 1.0), log=log)
DV = np.load(os.path.join(dc.WORK, "d09_dv1_arrays.npz"))
d7 = {}
for nm in ["B0", "B0HX"]:
    d7[nm] = pair(out7, nm, y, W, 5)
    bs = np.mean([dc.boot_auc(DV[f"oof__{nm}__m100"][r], y, W) for r in range(5)], 0)
    bc = np.mean([dc.boot_auc(out7[nm]["OOF_real"]["m100"][r], y, W) for r in range(5)], 0)
    sp = DV[f"auc__{nm}__m100"][:, 0] - out7[nm]["AUC"]["m100"][:, 0]
    d7[nm]["sparse_minus_common_full_auc"] = round(float(sp.mean()), 4)
    d7[nm]["sparse_minus_common_boot95"] = [round(float(np.percentile(bs - bc, 2.5)), 4), round(float(np.percentile(bs - bc, 97.5)), 4)]
d7["band_size_range"] = [int(min(out7["B0"]["band"])), int(max(out7["B0"]["band"]))]
d7["seconds"] = round(sum(tf), 1)
res["D7_common_band_contrast"] = d7; ckpt()
del XT, CT
# ---- D6 beyond dense central 3-mers (Kc) ----
k3 = np.load(os.path.join(dc.REPR, "k3_pos11_unique.npy"), mmap_mode="r")
Cc = np.asarray(k3[:, [4, 9, 10], :].sum(1), dtype=np.float64)
d6 = {}
t6 = time.time()
for nm in ["B0", "B0HX"]:
    Bh = DV[f"Bh_real__{nm}"]  # (5, 5, n, 2)
    preds = {k: np.zeros((5, n)) for k in ["Z", "Z+Kc", "Z+B+Kc", "Z+B"]}
    lams = []
    for r in range(5):
        for f, (tr, te) in enumerate(main_folds[r]):
            Z = dc.make_Z(M, nm, rows, tr); ZB = np.column_stack([Z, Bh[r, f]])
            G = dc.kc_gram(Cc, tr)
            preds["Z"][r, te] = Z[te] @ (np.linalg.pinv(Z[tr]) @ y[tr])
            preds["Z+B"][r, te] = ZB[te] @ (np.linalg.pinv(ZB[tr]) @ y[tr])
            p, l1 = dc.kr_predict(G, Z, tr, te, y); preds["Z+Kc"][r, te] = p
            p, l2 = dc.kr_predict(G, ZB, tr, te, y); preds["Z+B+Kc"][r, te] = p
            lams += [l1, l2]
    au = {k: np.array([dc.auc_cols(v[r][:, None], y[:, None])[0] for r in range(5)]) for k, v in preds.items()}
    bo = {k: np.mean([dc.boot_auc(v[r], y, W) for r in range(5)], 0) for k, v in preds.items()}
    d6[nm] = {k: round(float(v.mean()), 4) for k, v in au.items()}
    for a_, b_ in [("Z+B+Kc", "Z+Kc"), ("Z+Kc", "Z"), ("Z+B", "Z")]:
        d6[nm][f"dAUC[{a_} - {b_}]"] = round(float((au[a_] - au[b_]).mean()), 4)
        d6[nm][f"boot95[{a_} - {b_}]"] = [round(float(np.percentile(bo[a_] - bo[b_], 2.5)), 4), round(float(np.percentile(bo[a_] - bo[b_], 97.5)), 4)]
    d6[nm]["lambda_range"] = [float(min(lams)), float(max(lams))]
d6["seconds"] = round(time.time() - t6, 1)
res["D6_beyond_dense_Kc"] = d6; ckpt()
del Cc
# ---- D4 thinning ----
del C
C, T, w = dc.load_k4_central(thin=(Tmin, 20261293))
res["D4_thin_target"] = Tmin; res["D4_thinned_T_range"] = [float(T.min()), float(T.max())]
XT, CT, logT = prep(*dc.SUPERSET)
out4, tf = cf.crossfit_engine(Zfun, XT, CT, logT, y[:, None], pipes2, main_folds[:3], key, log=log)
d4 = {nm: pair(out4, nm, y, W, 3) for nm in ["B0", "B0HX"]}
for nm in ["B0", "B0HX"]:
    d4[nm]["unthinned_DV1_same3repeats_dAUC"] = round(float((DV[f"auc__{nm}__m100"][:3, 0] - DV[f"auc__{nm}__base"][:3, 0]).mean()), 4)
d4["seconds"] = round(sum(tf), 1)
res["D4_thinned"] = d4
res["end"] = datetime.datetime.now().isoformat(timespec="seconds")
ckpt()
print(json.dumps(res, indent=1))
logf.close()
