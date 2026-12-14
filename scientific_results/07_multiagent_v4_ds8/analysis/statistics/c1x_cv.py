"""C1x H3 cross-validated discrimination: covariates vs TCR repertoire-level features (V4 DS8, D3).

Frozen plan: /workspace/work/statistics/c1x_plan_FROZEN.md (section 5).
Usage: python c1x_cv.py time     -> times one representative model (COV+T_H12) on the primary folds
       python c1x_cv.py full     -> all models, repeats, bootstrap, permutation check, subsets
Seeds: shared folds 20261205; repeats 20261206-20261214; inner CV 20261205; bootstrap/permutation 20261205.
"""
import json
import os
import sys
import time
import warnings

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)
MODE = sys.argv[1] if len(sys.argv) > 1 else "time"
LOG = open(os.path.join(cm.WORK, f"c1x_cv_{MODE}.log"), "w")
T0 = time.perf_counter()
CS = np.logspace(-4, 2, 7)
N_PERM = int(sys.argv[2]) if len(sys.argv) > 2 else 100


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


D = cm.load_all()
N, y, groups = D["N"], D["y"], D["groups"]
grp = D["grp"]
STATIC = {
    "SEX": np.column_stack([D["sexF"], D["sexNA"]]),
    "DEPTH": np.column_stack([D["log_nrows"], D["log_templates"], D["batch"]]),
    "HLA": D["HLA"],
    "HLAMISS": D["hla_allempty"][:, None],
    "COVXEXTRA": np.column_stack([D["HLA_alleles"]] + [v for v in D["covx_extra_raw"].values()]),
    "T_LEN": D["LEN"]["clr"], "T_AA": D["AA"]["clr"], "T_V": D["VF"]["clr"], "T_J": D["J"]["clr"],
    "T_VGENE": D["VG"]["clr"],
}
COV = ["AGE", "SEX", "DEPTH", "HLA"]  # HLA block already contains the all-empty indicator
COVX = COV + ["COVXEXTRA"]
H12 = ["T_LEN", "T_AA", "T_V", "T_J"]
MODELS = {
    "AGE": ["AGE"], "SEX": ["SEX"], "DEPTH": ["DEPTH"], "HLA": ["HLA"], "HLAMISS": ["HLAMISS"],
    "COV": COV, "COVX": COVX,
    "T_LEN": ["T_LEN"], "T_AA": ["T_AA"], "T_V": ["T_V"], "T_J": ["T_J"], "T_VGENE": ["T_VGENE"], "T_H12": H12,
    "COV+T_LEN": COV + ["T_LEN"], "COV+T_AA": COV + ["T_AA"], "COV+T_V": COV + ["T_V"], "COV+T_J": COV + ["T_J"],
    "COV+T_H12": COV + H12, "COVX+T_H12": COVX + H12,
}
REPEAT_MODELS = list(MODELS)  # timing (3-6 s per model CV) allowed repeats for all models
COMPARISONS = [("COV+T_H12", "COV"), ("COV+T_LEN", "COV"), ("COV+T_AA", "COV"), ("COV+T_V", "COV"),
               ("COV+T_J", "COV"), ("COVX+T_H12", "COVX"), ("COV", "AGE"), ("COVX", "COV")]


def build(spec, tr, te):
    parts_tr, parts_te = [], []
    for b in spec:
        if b == "AGE":
            kn = cm.age_knots(D["age"][tr])
            parts_tr.append(cm.rcs_basis(D["age"][tr], kn))
            parts_te.append(cm.rcs_basis(D["age"][te], kn))
        else:
            parts_tr.append(STATIC[b][tr])
            parts_te.append(STATIC[b][te])
    return np.column_stack(parts_tr), np.column_stack(parts_te)


def nfeat(spec):
    return sum(4 if b == "AGE" else STATIC[b].shape[1] for b in spec)


_inner_cache = {}


def inner_splits(tr, yv, key):
    if key not in _inner_cache:
        sgk = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=cm.SEED)
        _inner_cache[key] = list(sgk.split(np.zeros(len(tr)), yv[tr], groups[tr]))
    return _inner_cache[key]


def fit_model(C):
    return make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=5000))


def run_cv(spec, yv, folds, rows=None, key="main"):
    rows = np.arange(N) if rows is None else rows
    oof = np.full(N, np.nan)
    chosen = []
    fold_auc = []
    for k in range(5):
        tr = rows[folds[rows] != k]
        te = rows[folds[rows] == k]
        Xtr, Xte = build(spec, tr, te)
        spl = inner_splits(tr, yv, (key, k))
        best, bestC = -1, None
        for C in CS:
            a = []
            for itr, ite in spl:
                m = fit_model(C).fit(Xtr[itr], yv[tr][itr])
                a.append(cm.auc(m.decision_function(Xtr[ite]), yv[tr][ite]))
            if np.mean(a) > best + 1e-12:
                best, bestC = np.mean(a), C
        m = fit_model(bestC).fit(Xtr, yv[tr])
        oof[te] = m.decision_function(Xte)
        chosen.append(float(bestC))
        fold_auc.append(cm.auc(oof[te], yv[te]))
    return oof, chosen, fold_auc


folds = cm.shared_folds(y, groups, cm.SEED)
p(f"N={N}; fold sizes {np.bincount(folds).tolist()}; positives per fold "
  f"{[int(y[folds == k].sum()) for k in range(5)]}; pairs kept together: "
  f"{all(folds[i] == folds[j] for i, j in D['pairs'])}")
p("feature counts: " + ", ".join(f"{m}={nfeat(s)}" for m, s in MODELS.items()))

if MODE == "time":
    t = time.perf_counter()
    oof, ch, fa = run_cv(MODELS["COV+T_H12"], y, folds)
    p(f"COV+T_H12 primary-seed CV: {time.perf_counter()-t:.1f}s; chosen C {ch}")
    t = time.perf_counter()
    oof, ch, fa = run_cv(MODELS["T_H12"], y, folds)
    p(f"T_H12 primary-seed CV: {time.perf_counter()-t:.1f}s")
    p("(timing only; AUC values intentionally not printed in time mode)")
    sys.exit(0)

# ---------------- fold file + comparison with parallel analysis ----------------
with open(os.path.join(cm.RES, "c1x_folds.tsv"), "w") as fh:
    fh.write("repertoire_id\tfold\tgroup_id\n")
    for i in range(N):
        fh.write(f"{D['ids'][i]}\t{folds[i]}\t{groups[i]}\n")
c2 = os.path.join(cm.RES, "c2_folds.tsv")
fold_check = "c2_folds.tsv not present at run time"
if os.path.exists(c2):
    rows = [ln.rstrip("\n").split("\t") for ln in open(c2)]
    hdr = rows[0]
    try:
        ii, fi = hdr.index("repertoire_id"), hdr.index("fold")
        m2 = {r[ii]: int(r[fi]) for r in rows[1:]}
        same = sum(m2.get(D["ids"][i]) == folds[i] for i in range(N))
        fold_check = f"c2_folds.tsv present: {same}/{N} identical fold assignments"
    except ValueError:
        fold_check = f"c2_folds.tsv present but header {hdr} not parseable"
p("fold identity check:", fold_check)

# ---------------- primary seed, all models ----------------
res = {}
oofs = {}
for name, spec in MODELS.items():
    t = time.perf_counter()
    oof, ch, fa = run_cv(spec, y, folds)
    oofs[name] = oof
    res[name] = dict(n_features=nfeat(spec), auc_oof=cm.auc(oof, y), fold_auc=fa, chosen_C=ch)
    p(f"  {name:12s} nfeat={nfeat(spec):4d} OOF AUC={res[name]['auc_oof']:.4f} folds "
      f"{np.mean(fa):.4f}+/-{np.std(fa, ddof=1):.4f} C={ch} ({time.perf_counter()-t:.1f}s)")
np.savez(os.path.join(cm.CACHE, "c1x_oof_primary.npz"), folds=folds, **{k.replace("+", "_plus_"): v
                                                                       for k, v in oofs.items()})

# ---------------- grouped bootstrap ----------------
rng = np.random.default_rng(cm.SEED)
ug = np.unique(groups)
members = {g: np.flatnonzero(groups == g) for g in ug}
B = 2000
boot_auc = {m: np.empty(B) for m in MODELS}
for b in range(B):
    gs = rng.choice(ug, size=len(ug), replace=True)
    idx = np.concatenate([members[g] for g in gs])
    for m in MODELS:
        boot_auc[m][b] = cm.auc(oofs[m][idx], y[idx])
for m in MODELS:
    lo, hi = np.percentile(boot_auc[m], [2.5, 97.5])
    res[m]["boot_ci"] = [float(lo), float(hi)]
deltas = {}
for a, b_ in COMPARISONS:
    d = boot_auc[a] - boot_auc[b_]
    deltas[f"{a} - {b_}"] = dict(delta_oof=res[a]["auc_oof"] - res[b_]["auc_oof"],
                                 boot_ci=[float(x) for x in np.percentile(d, [2.5, 97.5])],
                                 boot_frac_le0=float((d <= 0).mean()),
                                 fold_deltas=[x - z for x, z in zip(res[a]["fold_auc"], res[b_]["fold_auc"])])
p("\nPaired grouped bootstrap of dAUC (primary seed):")
for k, v in deltas.items():
    p(f"  {k:24s} dAUC={v['delta_oof']:+.4f} 95% CI [{v['boot_ci'][0]:+.4f}, {v['boot_ci'][1]:+.4f}] "
      f"P_boot(d<=0)={v['boot_frac_le0']:.3f} fold deltas {np.round(v['fold_deltas'], 4).tolist()}")

# ---------------- descriptive: OOF score by study group (H5 display) ----------------
grp_auc = {}
for m in MODELS:
    grp_auc[m] = {}
    for g in ["CTRL", "FDR", "SDR"]:
        sel = (grp == "T1D") | (grp == g)
        grp_auc[m][f"T1D_vs_{g}"] = cm.auc(oofs[m][sel], y[sel])
p("\nPooled-model OOF AUC restricted to T1D vs each negative group (descriptive):")
for m in MODELS:
    p(f"  {m:12s} " + " ".join(f"{k}={v:.3f}" for k, v in grp_auc[m].items()))
# S1 / S8 evaluation-subset sensitivity
sens_eval = {}
drop2 = np.ones(N, bool)
for i, j in D["pairs"]:
    drop2[j] = False
nb = D["batch"] == 0
for m in ["COV", "T_H12", "COV+T_H12", "COVX", "COVX+T_H12"]:
    sens_eval[m] = dict(drop_pair_member=cm.auc(oofs[m][drop2], y[drop2]),
                        nonbatch_only=cm.auc(oofs[m][nb], y[nb]),
                        batch_only=cm.auc(oofs[m][~nb], y[~nb]))
p("\nEvaluation-subset sensitivity (S8 drop 2nd pair member; S1 non-batch / batch only):")
for m, v in sens_eval.items():
    p(f"  {m:12s} " + " ".join(f"{k}={x:.4f}" for k, x in v.items()))

# ---------------- repeats ----------------
rep = {m: [res[m]["auc_oof"]] for m in REPEAT_MODELS}
for s in range(cm.SEED + 1, cm.SEED + 10):
    f2 = cm.shared_folds(y, groups, s)
    t = time.perf_counter()
    for m in REPEAT_MODELS:
        oof, _, _ = run_cv(MODELS[m], y, f2, key=f"rep{s}")
        rep[m].append(cm.auc(oof, y))
    p(f"  repeat seed {s}: " + " ".join(f"{m}={rep[m][-1]:.4f}" for m in REPEAT_MODELS)
      + f" ({time.perf_counter()-t:.1f}s)")
for m in REPEAT_MODELS:
    v = np.array(rep[m])
    res[m]["repeat_aucs"] = v.tolist()
p("\n10-repeat summary (mean, SD, min, max):")
for m in REPEAT_MODELS:
    v = np.array(rep[m])
    p(f"  {m:12s} {v.mean():.4f} {v.std(ddof=1):.4f} {v.min():.4f} {v.max():.4f}")
rep_delta = {}
for a, b_ in COMPARISONS:
    d = np.array(rep[a]) - np.array(rep[b_])
    rep_delta[f"{a} - {b_}"] = dict(mean=float(d.mean()), sd=float(d.std(ddof=1)), min=float(d.min()),
                                    max=float(d.max()), values=d.tolist())
    p(f"  repeat dAUC {a} - {b_}: mean {d.mean():+.4f} SD {d.std(ddof=1):.4f} range [{d.min():+.4f}, {d.max():+.4f}]")

# ---------------- subsets (refit within subset, shared fold ids) ----------------
subsets = {}
for g in ["CTRL", "FDR"]:
    rows = np.flatnonzero((grp == "T1D") | (grp == g))
    subsets[g] = {}
    so = {}
    for m in ["COV", "T_H12", "COV+T_H12", "AGE", "HLA"]:
        oof, ch, fa = run_cv(MODELS[m], y, folds, rows=rows, key=f"sub{g}")
        so[m] = oof
        subsets[g][m] = dict(auc_oof=cm.auc(oof[rows], y[rows]), fold_auc=fa, chosen_C=ch)
    bd = np.empty(B)
    ba = {m: np.empty(B) for m in so}
    rg = np.random.default_rng(cm.SEED)
    gsub = np.unique(groups[rows])
    mem = {gg: np.flatnonzero(groups == gg) for gg in gsub}
    for b in range(B):
        gs = rg.choice(gsub, size=len(gsub), replace=True)
        idx = np.concatenate([mem[gg] for gg in gs])
        for m in so:
            ba[m][b] = cm.auc(so[m][idx], y[idx])
    for m in so:
        subsets[g][m]["boot_ci"] = [float(x) for x in np.percentile(ba[m], [2.5, 97.5])]
    d = ba["COV+T_H12"] - ba["COV"]
    subsets[g]["delta_COV+T_H12_minus_COV"] = dict(
        delta=subsets[g]["COV+T_H12"]["auc_oof"] - subsets[g]["COV"]["auc_oof"],
        boot_ci=[float(x) for x in np.percentile(d, [2.5, 97.5])])
    p(f"\nSubset T1D vs {g} (n={len(rows)}; refit within subset): " +
      " ".join(f"{m}={subsets[g][m]['auc_oof']:.4f} [{subsets[g][m]['boot_ci'][0]:.3f},"
               f"{subsets[g][m]['boot_ci'][1]:.3f}]" for m in so) +
      f" | dAUC(COV+T_H12-COV)={subsets[g]['delta_COV+T_H12_minus_COV']['delta']:+.4f} "
      f"CI {np.round(subsets[g]['delta_COV+T_H12_minus_COV']['boot_ci'], 4).tolist()}")

# ---------------- permutation calibration (T_H12) ----------------
t = time.perf_counter()
prng = np.random.default_rng(cm.SEED)
null = []
for b in range(N_PERM):
    yp = prng.permutation(y)
    fp = cm.shared_folds(yp, groups, cm.SEED)
    oof, _, _ = run_cv(MODELS["T_H12"], yp, fp, key=f"perm{b}")
    null.append(cm.auc(oof, yp))
    if b == 4:
        p(f"  permutation timing: {(time.perf_counter()-t)/5:.1f}s per permutation")
null = np.array(null)
obs = res["T_H12"]["auc_oof"]
perm = dict(n=N_PERM, null_mean=float(null.mean()), null_sd=float(null.std(ddof=1)),
            null_q95=float(np.percentile(null, 95)), null_max=float(null.max()), observed=obs,
            p_emp=float((1 + (null >= obs).sum()) / (N_PERM + 1)), null=null.tolist())
p(f"\nPermutation check T_H12 ({N_PERM} perms): null mean {perm['null_mean']:.4f} SD {perm['null_sd']:.4f} "
  f"q95 {perm['null_q95']:.4f} max {perm['null_max']:.4f}; observed {obs:.4f}; p_emp {perm['p_emp']:.4f} "
  f"({time.perf_counter()-t:.1f}s)")

# ---------------- outputs ----------------
with open(os.path.join(cm.RES, "c1x_cv_auc.tsv"), "w") as fh:
    fh.write("model\tblocks\tn_features\tauc_oof_primary\tboot_ci_lo\tboot_ci_hi\tfold_mean\tfold_sd\t"
             "repeat_mean\trepeat_sd\trepeat_min\trepeat_max\tauc_T1D_vs_CTRL_desc\tauc_T1D_vs_FDR_desc\t"
             "auc_T1D_vs_SDR_desc\tchosen_C\n")
    for m, v in res.items():
        r = v.get("repeat_aucs")
        rs = ("\t".join(f"{x:.4f}" for x in [np.mean(r), np.std(r, ddof=1), np.min(r), np.max(r)])
              if r else "NA\tNA\tNA\tNA")
        fh.write(f"{m}\t{'+'.join(MODELS[m])}\t{v['n_features']}\t{v['auc_oof']:.4f}\t{v['boot_ci'][0]:.4f}\t"
                 f"{v['boot_ci'][1]:.4f}\t{np.mean(v['fold_auc']):.4f}\t{np.std(v['fold_auc'], ddof=1):.4f}\t{rs}\t"
                 f"{grp_auc[m]['T1D_vs_CTRL']:.4f}\t{grp_auc[m]['T1D_vs_FDR']:.4f}\t{grp_auc[m]['T1D_vs_SDR']:.4f}\t"
                 f"{','.join(f'{c:g}' for c in v['chosen_C'])}\n")
with open(os.path.join(cm.RES, "c1x_cv_delta.tsv"), "w") as fh:
    fh.write("comparison\tdelta_auc_oof_primary\tboot_ci_lo\tboot_ci_hi\tP_boot_le0\tfold_deltas\t"
             "repeat_mean\trepeat_sd\trepeat_min\trepeat_max\n")
    for k, v in deltas.items():
        rd = rep_delta.get(k)
        rs = (f"{rd['mean']:.4f}\t{rd['sd']:.4f}\t{rd['min']:.4f}\t{rd['max']:.4f}" if rd else "NA\tNA\tNA\tNA")
        fh.write(f"{k}\t{v['delta_oof']:.4f}\t{v['boot_ci'][0]:.4f}\t{v['boot_ci'][1]:.4f}\t"
                 f"{v['boot_frac_le0']:.4f}\t{','.join(f'{x:.4f}' for x in v['fold_deltas'])}\t{rs}\n")
json.dump(dict(fold_check=fold_check, models={m: MODELS[m] for m in MODELS}, results=res, deltas=deltas,
               repeat_delta=rep_delta, group_auc_desc=grp_auc, sens_eval=sens_eval, subsets=subsets,
               permutation=perm, Cs=CS.tolist(), seeds=dict(folds=cm.SEED, repeats=list(range(cm.SEED + 1, cm.SEED + 10)),
                                                           inner=cm.SEED, bootstrap=cm.SEED, permutation=cm.SEED),
               runtime_s=time.perf_counter() - T0),
          open(os.path.join(cm.RES, "c1x_cv.json"), "w"), indent=1, default=float)
p(f"\nCV done in {time.perf_counter()-T0:.1f}s")
