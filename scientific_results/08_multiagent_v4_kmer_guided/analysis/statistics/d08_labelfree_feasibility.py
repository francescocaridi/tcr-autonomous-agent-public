#!/usr/bin/env python
"""D08 label-free feasibility of expanded-compartment (multi-template) central 3-mer representations.
NO disease labels or study groups are read (only age and sex columns of d02_covariates.tsv, and QC).
Output: results/statistics/D08_labelfree_feasibility.json"""
import os, csv, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy import stats
from sklearn.model_selection import KFold

WORK = "/workspace/work/statistics"; REPR = f"{WORK}/d02_repr"; RES = "/workspace/results/statistics"
T0 = time.time()
z = np.load(f"{WORK}/d08_k3c_multi.npz")
age = []; sex = []
with open(f"{WORK}/d02_covariates.tsv") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        age.append(float(r["age"])); sex.append(r["sex"])
age = np.array(age); sex = np.array(sex)
assert len(age) == 908
k3u = np.load(f"{REPR}/k3_pos11_unique.npy", mmap_mode="r"); k3t = np.load(f"{REPR}/k3_pos11_templates.npy", mmap_mode="r")
Cc = np.asarray(k3u[:, [4, 9, 10], :].sum(1), dtype=float)
Cw = np.asarray(k3t[:, [4, 9, 10], :].sum(1), dtype=float)
Cexpw = Cw - Cc  # sum (templates-1) x occurrences (DEC-03 definition)
C2 = z["cent_t2"].astype(float); C3 = z["cent_t3"].astype(float); C1 = z["cent_t1"].astype(float)
assert np.allclose(C1 + C2, Cc)
nrows = z["n_rows"].astype(float); n2 = z["n_canon_t2"].astype(float); n3 = z["n_canon_t3"].astype(float)
ncan = z["n_canon"].astype(float); tm = z["tmpl_total"].astype(float)
assert (Cexpw >= 0).all()


def q(x):
    return {f"q{p}": float(np.percentile(x, p)) for p in [0, 1, 5, 10, 25, 50, 75, 90, 95, 99, 100]}


out = {"note": "label-free; no disease labels read"}
out["per_repertoire_counts"] = {
    "n_canon": q(ncan), "n_canon_t2(templates>=2)": q(n2), "n_canon_t3": q(n3), "frac_canon_t2": q(n2 / ncan),
    "central3mer_total_t2": q(C2.sum(1)), "central3mer_total_t3": q(C3.sum(1)), "central3mer_total_Kc": q(Cc.sum(1)),
    "central3mer_total_expw(sum(t-1))": q(Cexpw.sum(1)),
    "n_repertoires_n_t2_lt_1000": int((n2 < 1000).sum()), "n_repertoires_n_t2_lt_2000": int((n2 < 2000).sum()),
    "n_repertoires_n_t2_lt_500": int((n2 < 500).sum()),
}
# effective number of contributing junctions for weighted version: share of expw mass from top junction not available;
# use ratio of totals as a crude concentration index
out["per_repertoire_counts"]["expw_total_over_t2_total"] = q(Cexpw.sum(1) / np.maximum(C2.sum(1), 1))
for nm, C in [("t2", C2), ("t3", C3), ("expw", Cexpw), ("Kc", Cc)]:
    med = np.median(C, 0)
    out.setdefault("n_kmers_global_median_ge5", {})[nm] = int((med >= 5).sum())
    out.setdefault("n_kmers_global_median_ge1", {})[nm] = int((med >= 1).sum())
ld = np.log10(nrows); l2 = np.log10(np.maximum(n2, 1)); lt = np.log10(tm)
sp = lambda a, b: float(stats.spearmanr(a, b).statistic)
out["spearman_scalars"] = {"log_n_t2_vs_log_nrows": sp(l2, ld), "log_n_t2_vs_log_templates": sp(l2, lt), "log_n_t2_vs_age": sp(l2, age),
                           "frac_t2_vs_age": sp(n2 / ncan, age), "frac_t2_vs_log_nrows": sp(n2 / ncan, ld),
                           "log_templates_vs_log_nrows": sp(lt, ld), "frac_t2_vs_templates_per_row": sp(n2 / ncan, tm / nrows)}
fs = np.array([1.0 if s == "F" else (0.0 if s == "M" else np.nan) for s in sex])
ok = ~np.isnan(fs)
out["sex_coding"] = {"F": int((sex == "F").sum()), "M": int((sex == "M").sum()), "other_values": sorted(set(sex) - {"F", "M"}),
                     "n_other": int((~ok).sum())}
out["frac_t2_by_sex_median"] = {"F": float(np.median((n2 / ncan)[sex == "F"])), "M": float(np.median((n2 / ncan)[sex == "M"]))}


def logfreq(C):
    return np.log((C + 0.5) / C.sum(1, keepdims=True))


def stdz(X):
    s = X.std(0); return (X - X.mean(0)) / np.where(s > 0, s, 1)


reps = {}
for nm, C in [("Kexp_t2", C2), ("Kexp_t3", C3), ("Kexp_w", Cexpw), ("Kc", Cc), ("Ksingleton_t1", C1)]:
    keep = np.median(C, 0) >= 5
    reps[nm] = (stdz(logfreq(C)[:, keep]), keep)
# label-free PCA: PC correlations with nuisance
pcs = {}
for nm, (X, keep) in reps.items():
    U, s, Vt = np.linalg.svd(X - X.mean(0), full_matrices=False)
    P = U[:, :5] * s[:5]
    ev = s ** 2 / (s ** 2).sum()
    pcs[nm] = P
    out.setdefault("labelfree_pca", {})[nm] = {
        "n_features": int(keep.sum()), "var_explained_pc1_5": [round(float(v), 4) for v in ev[:5]],
        "spearman_pc_vs_log_nrows": [round(sp(P[:, i], ld), 3) for i in range(5)],
        "spearman_pc_vs_log_n_t2": [round(sp(P[:, i], l2), 3) for i in range(5)],
        "spearman_pc_vs_log_templates": [round(sp(P[:, i], lt), 3) for i in range(5)],
        "spearman_pc_vs_age": [round(sp(P[:, i], age), 3) for i in range(5)]}
# canonical-correlation-like: R2 of each Kexp PC regressed on Kc top-20 PCs
Xc = reps["Kc"][0]; Uc, sc, _ = np.linalg.svd(Xc - Xc.mean(0), full_matrices=False); Pc20 = Uc[:, :20]
for nm in ["Kexp_t2", "Kexp_t3", "Kexp_w"]:
    P = pcs[nm]; Pz = P - P.mean(0)
    r2 = [float(1 - ((Pz[:, i] - Pc20 @ (Pc20.T @ Pz[:, i])) ** 2).sum() / (Pz[:, i] ** 2).sum()) for i in range(5)]
    out.setdefault("R2_of_rep_PC1_5_on_Kc_top20PCs", {})[nm] = [round(v, 3) for v in r2]
# within-repertoire correlation between expanded and singleton compositions (common Kc-filtered k-mers)
kk = reps["Kc"][1]
L1 = logfreq(C1)[:, kk]; L2 = logfreq(C2)[:, kk]
wr = np.array([np.corrcoef(L1[i], L2[i])[0, 1] for i in range(908)])
out["within_rep_pearson_logfreq_t1_vs_t2_on_Kc_kmers"] = q(wr)
out["spearman_within_rep_corr_vs_log_n_t2"] = sp(wr, l2)


# label-free CV R2 of predicting age and log depth from each representation (kernel ridge, GCV lambda, in-fold std/filter)
LAMS = 10.0 ** np.linspace(-3, 7, 41)


def cv_r2(C, target, seed=20261230):
    kf = KFold(5, shuffle=True, random_state=seed)
    pred = np.zeros(908)
    L = logfreq(C)
    for tr, te in kf.split(L):
        keep = np.median(C[tr], 0) >= 5
        X = L[:, keep]; mu = X[tr].mean(0); sd = X[tr].std(0); sd[sd == 0] = 1; X = (X - mu) / sd
        G = X @ X.T; G /= np.trace(G[np.ix_(tr, tr)]) / len(tr)
        yt = target[tr] - target[tr].mean()
        e, U = np.linalg.eigh(G[np.ix_(tr, tr)]); kp = e > 1e-9 * e.max(); e = e[kp]; U = U[:, kp]
        c = U.T @ yt; best = (np.inf, None)
        for lam in LAMS:
            f = lam / (e + lam); rss = ((yt - U @ (c * (1 - f))) ** 2).sum(); df = 1 + (e / (e + lam)).sum()
            g = len(tr) * rss / (len(tr) - df) ** 2
            if g < best[0]:
                best = (g, lam)
        lam = best[1]
        pred[te] = target[tr].mean() + G[np.ix_(te, tr)] @ U @ (c / (e + lam))
    return float(1 - ((target - pred) ** 2).sum() / ((target - target.mean()) ** 2).sum())


out["labelfree_cv_R2"] = {}
for nm, C in [("Kexp_t2", C2), ("Kexp_t3", C3), ("Kexp_w", Cexpw), ("Kc", Cc)]:
    out["labelfree_cv_R2"][nm] = {"age": round(cv_r2(C, age), 4), "log10_nrows": round(cv_r2(C, ld), 4),
                                  "log10_n_t2": round(cv_r2(C, l2), 4)}
out["seconds"] = round(time.time() - T0, 1)
json.dump(out, open(f"{RES}/D08_labelfree_feasibility.json", "w"), indent=1)
print(json.dumps(out, indent=1))
