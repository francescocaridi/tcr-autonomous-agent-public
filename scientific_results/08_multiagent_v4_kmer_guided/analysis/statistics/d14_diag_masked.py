#!/usr/bin/env python
"""D14 DEV-1 diagnostic (LABEL-FREE: disease label/study group deleted; synthetic Bernoulli(0.33) outcomes, seed 20261406).
Compares the frozen-literal masked kernel (Gr o mask, not orthogonal to Z) with the corrected re-residualized masked kernel:
orthogonality to Z, GCV-selected lambda, effective df vs n_train, and null behaviour of OOF stratified AUC increments.
Output: /workspace/results/statistics/D14_DEV1_masked_kernel_diagnostic.json"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d14_common as d14
import d08_common as dc
import numpy as np

T0 = time.time()
D = d14.load_all(need_S=False)
del D["y"]; del D["group"]
n = D["n"]; s = D["stratum"]; rows = np.arange(n)
rng = np.random.default_rng(20261406)
Y = (rng.random((n, 201)) < 0.33).astype(float)
cols = np.arange(201)
blocks = {"Kc": dc.KmerBlock(D["Cc"]), "Kcs_u": d14.Masked("Kc", s, reresid=False), "Kcs_c": d14.Masked("Kc", s, reresid=True)}
out = {"start": datetime.datetime.now().isoformat(timespec="seconds")}
# (1) single-fold algebra: orthogonality, df at GCV optimum, primal equivalence of corrected kernel
folds = dc.make_folds(s, 2, 20261211)
tr, te = folds[0][0]
Z = d14.make_Z2(D, "B0+Hx", rows, tr); A = np.linalg.pinv(Z[tr]); rk = np.linalg.matrix_rank(Z[tr])
X = blocks["Kc"].X(rows, tr); G = X @ X.T
Gr = dc.resid_gram(G, Z, A, tr); M = (s[:, None] == s[None, :]).astype(float)
Gu = Gr * M; Gu = Gu / (np.trace(Gu[np.ix_(tr, tr)]) / len(tr)); Gc = dc.resid_gram(Gr * M, Z, A, tr)
alg = {"n_train": int(len(tr)), "rank_Z": int(rk)}
for nm, K in [("unmasked", Gr), ("masked_uncorrected", Gu), ("masked_corrected", Gc)]:
    Ktt = K[np.ix_(tr, tr)]
    e = np.linalg.eigvalsh(Ktt); e = e[e > 1e-9 * e.max()]
    orth = float(np.abs(Z[tr].T @ Ktt).max() / np.abs(Ktt).max())
    yv = Y[tr, 0]; beta = A @ Y[:, 0][tr] if False else A @ yv; r0 = yv - Z[tr] @ beta
    ee, U = np.linalg.eigh(Ktt); kp = ee > 1e-9 * ee.max(); ee = ee[kp]; U = U[:, kp]
    c2 = (U.T @ r0) ** 2
    rss = (r0 ** 2).sum() - c2.sum() + ((dc.LAMS[:, None] / (ee[None, :] + dc.LAMS[:, None])) ** 2 @ c2)
    df = rk + (ee[None, :] / (ee[None, :] + dc.LAMS[:, None])).sum(1)
    gcv = len(tr) * rss / (len(tr) - df) ** 2
    li = int(gcv.argmin())
    alg[nm] = {"kernel_rank_train": int(len(e)), "max_rel_|Z'K|": orth, "gcv_lambda": float(dc.LAMS[li]), "df_at_gcv_lambda": float(df[li]),
               "df_max(lambda->0)": float(rk + len(ee)), "df_exceeds_n_train_possible": bool(rk + len(ee) > len(tr))}
# primal equivalence of the corrected kernel: stratum-expanded residualized features, residualized on Z again
Xr = X - Z @ (A @ X[tr])
Xe = np.hstack([Xr * (s == k)[:, None] for k in range(5)])
Xe = Xe - Z @ (A @ Xe[tr])
Kp = Xe @ Xe.T; Kp = Kp / (np.trace(Kp[np.ix_(tr, tr)]) / len(tr))
alg["corrected_vs_primal_expanded_resid_max_abs_diff"] = float(np.abs(Kp - Gc).max())
del Xe, Kp
out["single_fold_algebra"] = alg
print(json.dumps(alg, indent=1), flush=True)
# (2) null behaviour on synthetic outcomes, R=2
mods = [{"name": "M0", "Z": "B0+Hx", "blocks": [], "cols": cols}, {"name": "M1", "Z": "B0+Hx", "blocks": ["Kc"], "cols": cols},
        {"name": "M2u", "Z": "B0+Hx", "blocks": ["Kcs_u"], "cols": cols}, {"name": "M2c", "Z": "B0+Hx", "blocks": ["Kcs_c"], "cols": cols},
        {"name": "M3u", "Z": "B0+Hx", "blocks": ["Kc", "Kcs_u"], "cols": cols}, {"name": "M3c", "Z": "B0+Hx", "blocks": ["Kc", "Kcs_c"], "cols": cols}]
MET, OOF, HYP, tf = d14.run_engine2(D, rows, Y, mods, blocks, folds, d14.make_metric_fn(s, 5), log=lambda x: None)
nb = {}
for f, b in [("M1", "M0"), ("M2u", "M0"), ("M2c", "M0"), ("M3u", "M1"), ("M3c", "M1")]:
    d = MET[f]["strat"].mean(0) - MET[b]["strat"].mean(0)
    nb[f"{f}-{b}"] = {"mean": float(d.mean()), "sd": float(d.std()), "q05": float(np.percentile(d, 5)), "q95": float(np.percentile(d, 95))}
out["synthetic_null_strat_dAUC_over_201_cols_R2"] = nb
out["hyper_col0"] = d14.hyp_summary2(HYP)
out["seconds"] = round(time.time() - T0, 1)
json.dump(out, open(os.path.join(dc.RES, "D14_DEV1_masked_kernel_diagnostic.json"), "w"), indent=1)
print(json.dumps(nb, indent=1))
print(json.dumps({k: (v["lam_median"], v["weights_selected_counts"]) for k, v in out["hyper_col0"].items()}, indent=0))
