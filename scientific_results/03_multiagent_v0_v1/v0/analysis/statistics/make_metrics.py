"""Merge observed metrics + permutation nulls -> metrics.csv; run sensitivity variants."""
import json, time
import numpy as np
import pandas as pd

import tcr_ml as M
from endpoints import load_features, build_endpoints, OBS_SEEDS

OUT = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
B = 2000
rng = np.random.default_rng(20261116)

obs = pd.read_csv(f"{OUT}/observed_metrics.csv")
null = pd.read_csv(f"{OUT}/null_distribution.csv")
nperm = len(null)
summ = json.load(open(f"{OUT}/null_summary.json"))

f = load_features()
y = f["labels"].astype(int)
pred = pd.read_csv(f"{OUT}/predictions.csv")

oidx = np.array([rng.integers(0, len(y), len(y)) for _ in range(B)])


def boot_ci(score, ytrue, stat=M.auc_score):
    v = np.array([stat(ytrue[ix], score[ix]) for ix in oidx])
    v = v[np.isfinite(v)]
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def perm_p(null_vals, obs_val):
    return (1.0 + float(np.sum(null_vals >= obs_val))) / (nperm + 1.0)


obs_seed0 = dict(zip(obs.endpoint, obs.auc_seed0))
rows = []
for _, r in obs.iterrows():
    d = dict(endpoint=r.endpoint, role=r.role, family=r.family,
             n_features=int(r.n_features),
             auc_mean_5seeds=r.auc_mean_5seeds, auc_sd_5seeds=r.auc_sd_5seeds,
             auc_seed0=r.auc_seed0, auc_ci_lo=r.auc_ci_lo, auc_ci_hi=r.auc_ci_hi,
             score_diff=r.score_diff, score_diff_ci_lo=r.score_diff_ci_lo,
             score_diff_ci_hi=r.score_diff_ci_hi,
             delta_auc_vs_B3=r.delta_auc_mean_5seeds,
             delta_ci_lo=r.delta_ci_lo, delta_ci_hi=r.delta_ci_hi,
             n_perm=int(nperm), p_perm=np.nan, p_perm_delta=np.nan,
             mc_resolution=round(1.0 / (nperm + 1.0), 5))
    if "auc_%s" % r.endpoint in null.columns:
        d["p_perm"] = perm_p(null["auc_%s" % r.endpoint].to_numpy(), r.auc_seed0)
    if r.endpoint != "B3":
        d["p_perm_delta"] = perm_p(null["delta_F_minus_B3"].to_numpy(),
                                   obs_seed0["F_JNC34"] - obs_seed0["B3"]) \
            if r.endpoint == "F_JNC34" else np.nan
    rows.append(d)
m = pd.DataFrame(rows)

# ------------- sensitivity variants: row-weighted and equal-unique-count subsample
extra = []
for variant, tag in (("row", "S_ROW"), ("sub", "S_SUB")):
    ep = build_endpoints(f, variant)
    name34 = f"{tag}_JNC34"
    eps = [name34, f"{tag}_JNC3", f"{tag}_JNC4"]
    for name in eps:
        aucs = []
        s0 = None
        for s in OBS_SEEDS:
            r = M.cv_run(ep[name]["X"], y, s, screen_ok=ep[name]["screen_ok"])
            a = M.auc_score(y, r["oof"])
            aucs.append(a)
            if s == 0:
                s0 = r["oof"]
        lo, hi = boot_ci(s0, y)
        per = [a - obs_seed0["B3"] for a in aucs]
        extra.append(dict(endpoint=name, role="sensitivity", family=tag,
                          n_features=int(ep[name]["X"].shape[1]),
                          auc_mean_5seeds=float(np.mean(aucs)),
                          auc_sd_5seeds=float(np.std(aucs, ddof=1)),
                          auc_seed0=float(aucs[0]), auc_ci_lo=lo, auc_ci_hi=hi,
                          score_diff=np.nan, score_diff_ci_lo=np.nan,
                          score_diff_ci_hi=np.nan,
                          delta_auc_vs_B3=float(np.mean(per)),
                          delta_ci_lo=np.nan, delta_ci_hi=np.nan,
                          n_perm=0, p_perm=np.nan, p_perm_delta=np.nan,
                          mc_resolution=np.nan))
        print("sensitivity", name, round(float(np.mean(aucs)), 4), flush=True)
m = pd.concat([m, pd.DataFrame(extra)], ignore_index=True)

# ------------- influence of the most extreme repertoires (no refit; seed 0 OOF)
inf = []
for name in ("P_JNC34", "B3"):
    s = pred[(pred.endpoint == name) & (pred.seed == 0)].sort_values("repertoire_id")
    sc = s.score.to_numpy(); yy = s.y_true.to_numpy()
    z = (sc - np.where(yy == 1, sc[yy == 1].mean(), sc[yy == 0].mean()))
    z = z / np.where(yy == 1, sc[yy == 1].std(), sc[yy == 0].std())
    drop = np.argsort(-np.abs(z))[:5]
    keep = np.setdiff1d(np.arange(len(yy)), drop)
    inf.append(dict(endpoint=name, auc_full=M.auc_score(yy, sc),
                    auc_drop5_extreme=M.auc_score(yy[keep], sc[keep]),
                    n_dropped=5))
pd.DataFrame(inf).to_csv(f"{OUT}/influence_check.csv", index=False)
print(pd.DataFrame(inf).to_string(index=False))

# ------------- BH over the two pre-registered tests (primary, paired delta)
def bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = np.empty_like(p)
    q[order] = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)

prim = m.loc[m.endpoint == "P_JNC34"].iloc[0]
dlt = m.loc[m.endpoint == "F_JNC34"].iloc[0]
qs = bh([prim.p_perm, dlt.p_perm_delta])
m["q_bh_primary_family"] = np.nan
m.loc[m.endpoint == "P_JNC34", "q_bh_primary_family"] = qs[0]
m.loc[m.endpoint == "F_JNC34", "q_bh_primary_family"] = qs[1]

m.to_csv(f"{RES}/metrics.csv", index=False)
print(m[["endpoint", "auc_seed0", "auc_ci_lo", "auc_ci_hi", "delta_auc_vs_B3",
         "delta_ci_lo", "delta_ci_hi", "p_perm", "p_perm_delta",
         "q_bh_primary_family"]].to_string(index=False))
print(summ)
