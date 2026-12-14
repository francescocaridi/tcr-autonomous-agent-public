"""Observed-data run: repeated repertoire-level CV for all pre-specified endpoints.

Writes:
  predictions.csv          per-repertoire out-of-fold scores (all endpoints x repeats)
  observed_metrics.csv     AUC, bootstrap CI, score-difference CI, delta vs B3
  contributions.npz        per-feature |w| mass for the primary endpoint (sparsity diag)
  planted_control.csv      positive-control check that the code can detect signal
"""
import json, time, sys
import numpy as np
import pandas as pd

import tcr_ml as M
from endpoints import load_features, build_endpoints, OBS_SEEDS

t0 = time.time()
OUT = "/workspace/work/statistics"
f = load_features()
y = f["labels"].astype(int)
rep = list(f["rep_ids"])

ep = build_endpoints(f, "unique")
print("endpoints:", list(ep))

# ------------------------------------------------------------------ repeated CV
pred_rows, auc_rows = [], []
oof_store = {}
contrib = None
for name, spec in ep.items():
    X = spec["X"]; mg = M.M_GRID
    for seed in OBS_SEEDS:
        r = M.cv_run(X, y, seed, M_grid=mg, screen_ok=spec["screen_ok"],
                     return_contrib=(name == "P_JNC34" and seed == 0))
        a = M.auc_score(y, r["oof"])
        auc_rows.append(dict(endpoint=name, seed=seed, auc=a,
                             mean_pos=float(r["oof"][y == 1].mean()),
                             mean_neg=float(r["oof"][y == 0].mean()),
                             n_sel_mean=float(np.mean([s["n_sel"] for s in r["fold_sels"]])),
                             M_mean=float(np.mean([s["M"] for s in r["fold_sels"]])),
                             c_mean=float(np.mean([s["c"] for s in r["fold_sels"]]))))
        oof_store[(name, seed)] = r["oof"]
        pred_rows.append(pd.DataFrame(dict(endpoint=name, seed=seed, repertoire_id=rep,
                                           y_true=y, score=r["oof"])))
        if name == "P_JNC34" and seed == 0:
            contrib = r["contrib"]
        print(f"{name:10s} seed={seed} auc={a:.4f}  t={time.time()-t0:.1f}s", flush=True)

aucdf = pd.DataFrame(auc_rows)
preddf = pd.concat(pred_rows, ignore_index=True)
preddf.to_csv(f"{OUT}/predictions.csv", index=False)

# ------------------------------------------------------------------ bootstrap CIs
rng = np.random.default_rng(20261116)
B = 2000
idx_boot = np.array([rng.integers(0, len(y), len(y)) for _ in range(B)])


def boot_ci(score, ytrue, stat=lambda yy, ss: M.auc_score(yy, ss)):
    vals = np.array([stat(ytrue[ix], score[ix]) for ix in idx_boot])
    vals = vals[np.isfinite(vals)]
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


rows = []
for name in ep:
    a_by_seed = aucdf.loc[aucdf.endpoint == name, "auc"].to_numpy()
    s0 = oof_store[(name, 0)]
    lo, hi = boot_ci(s0, y)
    # score difference positive - negative, bootstrap over repertoires
    dvals = []
    for ix in idx_boot:
        yy = y[ix]; ss = s0[ix]
        if yy.sum() in (0, len(yy)):
            continue
        dvals.append(ss[yy == 1].mean() - ss[yy == 0].mean())
    dvals = np.array(dvals)
    sd0 = float(s0[y == 1].mean() - s0[y == 0].mean())
    rows.append(dict(endpoint=name, role=ep[name]["role"], family=ep[name]["family"],
                     n_features=int(ep[name]["X"].shape[1]),
                     auc_mean_5seeds=float(a_by_seed.mean()),
                     auc_sd_5seeds=float(a_by_seed.std(ddof=1)),
                     auc_seed0=float(a_by_seed[0]),
                     auc_ci_lo=lo, auc_ci_hi=hi,
                     score_diff=sd0,
                     score_diff_ci_lo=float(np.percentile(dvals, 2.5)),
                     score_diff_ci_hi=float(np.percentile(dvals, 97.5))))
mdf = pd.DataFrame(rows)

# ------------------------------------------------------------------ delta vs B3
b3_scores = {s: oof_store[("B3", s)] for s in OBS_SEEDS}
dl = []
for name in ("F_JNC34", "P_JNC34", "P_JNC3", "P_JNC4", "P_ANC34", "B1", "B2", "F_DENSE"):
    per = [M.auc_score(y, oof_store[(name, s)]) - M.auc_score(y, b3_scores[s])
           for s in OBS_SEEDS]
    # paired bootstrap of the difference on seed 0
    dv = []
    for ix in idx_boot:
        yy = y[ix]
        if yy.sum() in (0, len(yy)):
            continue
        dv.append(M.auc_score(yy, oof_store[(name, 0)][ix]) -
                  M.auc_score(yy, b3_scores[0][ix]))
    dv = np.array(dv)
    dl.append(dict(endpoint=name, delta_auc_mean_5seeds=float(np.mean(per)),
                   delta_auc_sd=float(np.std(per, ddof=1)),
                   delta_ci_lo=float(np.percentile(dv, 2.5)),
                   delta_ci_hi=float(np.percentile(dv, 97.5))))
ddf = pd.DataFrame(dl)
mdf = mdf.merge(ddf, on="endpoint", how="left")
mdf.to_csv(f"{OUT}/observed_metrics.csv", index=False)
print(mdf.to_string(index=False))

# ------------------------------------------------------------------ sparsity diag
if contrib is not None:
    order = np.argsort(-contrib)
    tot = contrib.sum()
    top1 = contrib[order[:max(1, int(0.01 * (contrib > 0).sum()))]].sum()
    np.savez_compressed(f"{OUT}/contributions.npz", contrib=contrib,
                        order=order[:2000],
                        top1_mass_share=np.array(top1 / tot if tot > 0 else np.nan),
                        n_selected=int((contrib > 0).sum()))

# ------------------------------------------------------------------ positive control
# Plant a label-correlated repertoire-level feature: a k=4 column replaced by
# y*0.5 + noise. Confirms the pipeline + CV can recover an effect of known size.
Xp = ep["P_JNC34"]["X"].copy()
rng2 = np.random.default_rng(7)
col = 0
Xp[:, col] = 0.5 * (2 * y - 1) + rng2.normal(0, 0.5, len(y))
Xp[0, :] = Xp[0, :]  # no-op, keeps shape
r = M.cv_run(Xp, y, 0, M_grid=(200, 1000), screen_ok=True)
pc = pd.DataFrame([dict(check="planted_effect_0.5sd_in_one_column",
                        auc=M.auc_score(y, r["oof"]),
                        note="screening has 100k+ competitors; single planted column")])
# second control: replace 200 columns with y-correlated structure (denser signal)
Xp2 = ep["P_JNC34"]["X"].copy()
for j in range(200):
    Xp2[:, j] = 0.4 * (2 * y - 1) + rng2.normal(0, 0.5, len(y))
r2 = M.cv_run(Xp2, y, 0, M_grid=(200, 1000), screen_ok=True)
pc = pd.concat([pc, pd.DataFrame([dict(check="planted_effect_200_columns_0.4sd",
                                       auc=M.auc_score(y, r2["oof"]), note="dense planted")])],
               ignore_index=True)
pc.to_csv(f"{OUT}/planted_control.csv", index=False)
print(pc.to_string(index=False))
print("total elapsed %.1f s" % (time.time() - t0))
