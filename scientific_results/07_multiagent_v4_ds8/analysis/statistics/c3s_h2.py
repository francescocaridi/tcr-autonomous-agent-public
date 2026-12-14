"""C3s H2 (within-repertoire convergence) + S3 (D1 within negatives) + POST HOC burden check (V4 DS8, D13).
Frozen plan section 4 (H2) / 5 (decision) / 6 (S3). CI per repertoire from c3r_cache/c3r_H2_CI.npy, columns
[CI, CI_noexp, nb_frac] (written by c3r_diag.py: CI = log(O / (E_raw * n'/(N'tot - n'))), same for the no-expanded-run
version; nb_frac from c3r_build.py).
Tests: logistic LRT of the standardised predictor (standardised over all 908, label-free); marginal y ~ x and
conditional y ~ Z + x (Z = the 34-column covariate matrix stored by the screen). Near-unpenalised MLE (ridge 1e-8);
Wald 95% CI from the observed information.
Frozen H2 rule: SUPPORTED if conditional LRT p < 0.05; WEAKENED if p >= 0.05 and the 95% CI of the standardised
conditional log-OR lies within (-0.2, 0.2); else INCONCLUSIVE.
study_group_description is read ONLY for descriptive group medians (display), never as a feature or outcome.
"""
import json
import os

import numpy as np
from scipy.special import expit
from scipy.stats import chi2

from c3s_common import CACHE, RES, Logger, load_screen, read_meta

L = Logger("c3s_h2.log")
S = load_screen()
y = S["y"]
Z = S["Z"]
N = len(y)
H = np.load(os.path.join(CACHE, "c3r_H2_CI.npy"))
rep = np.load(os.path.join(CACHE, "c3r_rep_full.npz"))
meta = read_meta()
assert list(rep["rep_ids"]) == [m["repertoire_id"] for m in meta]
# recompute CI from the raw accumulators as a check of the stored file
nr = rep["n_rare"].astype(float)
Ntot = nr.sum()
CI_chk = np.log(rep["O"] / (rep["E_raw"] * nr / (Ntot - nr)))
CIne_chk = np.log(rep["O_ne"] / (rep["E_ne"] * nr / (Ntot - nr)))
L(f"stored CI vs recomputed: max diff {np.max(np.abs(H[:, 0] - CI_chk)):.2e}, CI_noexp {np.max(np.abs(H[:, 1] - CIne_chk)):.2e},"
  f" nb_frac {np.max(np.abs(H[:, 2] - rep['nb_frac'])):.2e}")


RIDGE = 1e-8
DIAG = []


def logit_fit(X, yv, ridge=None):
    """Newton-Raphson; converged if max|step| < 1e-10 OR (max|gradient| < 1e-8 and loglik change < 1e-10)."""
    ridge = RIDGE if ridge is None else ridge
    beta = np.zeros(X.shape[1])
    beta[0] = np.log(yv.mean() / (1 - yv.mean()))
    conv = False
    llold = -np.inf
    for it in range(200):
        p = expit(X @ beta)
        w = p * (1 - p)
        g = X.T @ (yv - p) - ridge * beta
        Hm = (X.T * w) @ X + ridge * np.eye(X.shape[1])
        step = np.linalg.solve(Hm, g)
        beta += step
        pp = np.clip(expit(X @ beta), 1e-12, 1 - 1e-12)
        ll = float(np.sum(yv * np.log(pp) + (1 - yv) * np.log(1 - pp)))
        if np.max(np.abs(step)) < 1e-10 or (np.max(np.abs(g)) < 1e-8 and abs(ll - llold) < 1e-10):
            conv = True
            break
        llold = ll
    p = np.clip(expit(X @ beta), 1e-12, 1 - 1e-12)
    ll = float(np.sum(yv * np.log(p) + (1 - yv) * np.log(1 - p)))
    gfin = X.T @ (yv - p) - ridge * beta
    Hf = (X.T * (p * (1 - p))) @ X
    cov = np.linalg.inv(Hf)
    DIAG.append(dict(k=X.shape[1], iters=it + 1, max_step=float(np.max(np.abs(step))), max_grad=float(np.max(np.abs(gfin))),
                     cond_H=float(np.linalg.cond(Hf)), min_p=float(p.min()), max_p=float(p.max()), conv=conv))
    return ll, beta, cov, conv


def lrt(x, base, ridge=None):
    xs = (x - x.mean()) / x.std()
    ll0, _, _, c0 = logit_fit(base, y, ridge)
    ll1, b, cov, c1 = logit_fit(np.column_stack([base, xs]), y, ridge)
    stat = 2 * (ll1 - ll0)
    se = float(np.sqrt(cov[-1, -1]))
    return dict(beta_std=float(b[-1]), se=se, ci95=[float(b[-1] - 1.96 * se), float(b[-1] + 1.96 * se)],
                OR_per_sd=float(np.exp(b[-1])), LRT=float(stat), p=float(chi2.sf(stat, 1)), converged=bool(c0 and c1))


ones = np.ones((N, 1))
preds = dict(CI=H[:, 0], CI_noexp=H[:, 1], nb_frac=H[:, 2])
out = dict(H2={})
for nm, x in preds.items():
    r = dict(marginal=lrt(x, ones), conditional=lrt(x, Z))
    out["H2"][nm] = r
    for k in ("marginal", "conditional"):
        v = r[k]
        L(f"H2 {nm} {k}: beta/SD {v['beta_std']:.4f} [{v['ci95'][0]:.4f}, {v['ci95'][1]:.4f}] OR {v['OR_per_sd']:.3f} "
          f"LRT {v['LRT']:.3f} p {v['p']:.4g} conv {v['converged']}")
for d in DIAG[-12:]:
    L("  fit diag:", d)
# ridge sensitivity of the conditional fits (numerical check; decision uses ridge 1e-8)
out["H2_ridge_sensitivity"] = {}
for rg in (1e-6, 1e-3):
    out["H2_ridge_sensitivity"][str(rg)] = {nm: lrt(x, Z, rg) for nm, x in preds.items()}
    for nm, v in out["H2_ridge_sensitivity"][str(rg)].items():
        L(f"  ridge {rg} {nm} conditional: beta/SD {v['beta_std']:.4f} [{v['ci95'][0]:.4f}, {v['ci95'][1]:.4f}] "
          f"LRT {v['LRT']:.4f} p {v['p']:.4g} conv {v['converged']}")
pc = out["H2"]["CI"]["conditional"]
if pc["p"] < 0.05:
    cat = f"SUPPORTED (sign {'+' if pc['beta_std'] > 0 else '-'})"
elif pc["ci95"][0] > -0.2 and pc["ci95"][1] < 0.2:
    cat = "WEAKENED"
else:
    cat = "INCONCLUSIVE"
out["H2_category"] = cat
L(f"H2 frozen category (conditional LRT of standardised CI): {cat}")

# descriptive medians (study group DISPLAY only)
grp = np.array([m["study_group_description"] for m in meta])
desc = {}
for nm, x in preds.items():
    desc[nm] = {g: dict(n=int((grp == g).sum()), median=float(np.median(x[grp == g])),
                        iqr=[float(np.percentile(x[grp == g], 25)), float(np.percentile(x[grp == g], 75))])
                for g in sorted(set(grp))}
    desc[nm]["label_pos"] = float(np.median(x[y == 1]))
    desc[nm]["label_neg"] = float(np.median(x[y == 0]))
    L(f"medians {nm} (DISPLAY): " + ", ".join(f"{g} {d['median']:.4f} (n {d['n']})" for g, d in desc[nm].items()
                                              if isinstance(d, dict)) +
      f" | pos {desc[nm]['label_pos']:.4f} neg {desc[nm]['label_neg']:.4f}")
out["descriptive_medians_DISPLAY_ONLY"] = desc

# ---------------- S3: D1 within negatives (labels used only to subset) ----------------
summ_T = None
import csv  # noqa: E402

summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
logT = np.log10([float(s["total_templates"]) for s in summ])
lognr = np.log10(nr)
age = np.array([float(m["age"]) for m in meta])


def rcs(x, knots):
    k = len(knots)
    t = knots
    o = [x]
    sc = (t[-1] - t[0]) ** 2
    for j in range(k - 2):
        o.append((np.clip(x - t[j], 0, None) ** 3 - np.clip(x - t[k - 2], 0, None) ** 3 * (t[k - 1] - t[j])
                  / (t[k - 1] - t[k - 2]) + np.clip(x - t[k - 1], 0, None) ** 3 * (t[k - 2] - t[j])
                  / (t[k - 1] - t[k - 2])) / sc)
    return np.column_stack(o)


A = rcs(age, np.percentile(age, [5, 27.5, 50, 72.5, 95]))  # knots from all 908 (as in c3r_diag D1)


def ols_hc3(yv, x, extra, m):
    X = np.column_stack([np.ones(m.sum()), x[m], extra[m]])
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ X.T @ yv[m]
    e = yv[m] - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    V = XtXi @ (X.T * (e ** 2 / (1 - h) ** 2)) @ X @ XtXi
    return float(b[1]), float(np.sqrt(V[1, 1]))


s3 = {}
for setname in ("conv", "loose"):
    B = np.load(os.path.join(CACHE, f"c3r_burden_{setname}.npy"))
    s3[setname] = {}
    for sub, m in (("all_908_check", np.ones(N, bool)), ("negatives_610", y == 0)):
        b, se = ols_hc3(np.log(B), logT, A, m)
        b2, se2 = ols_hc3(np.log(B), lognr, A, m)
        s3[setname][sub] = dict(n=int(m.sum()), slope_logB_log10T=[b, b - 1.96 * se, b + 1.96 * se],
                                implied_shift=b * 0.045, D1_pass=bool(abs(b * 0.045) < 0.01),
                                slope_logB_log10_nrare=[b2, b2 - 1.96 * se2, b2 + 1.96 * se2])
        L(f"S3 D1 {setname} {sub}: slope log B ~ log10 T {b:.4f} [{b-1.96*se:.4f}, {b+1.96*se:.4f}] implied "
          f"{b*0.045:.4f} pass {abs(b*0.045) < 0.01}; slope on log10 n_rare {b2:.3f}")
out["S3_D1_within_negatives"] = s3

# ---------------- POST HOC (not in frozen plan): FAM_CONV burden vs label ----------------
names = json.load(open(os.path.join(CACHE, "c3r_screen_meta.json")))["names"]
ix = {n: k for k, n in enumerate(names)}
Bc = np.load(os.path.join(CACHE, "c3r_burden_conv.npy"))
logB = np.log(Bc)
ph = dict(mean_logB_pos=float(logB[y == 1].mean()), mean_logB_neg=float(logB[y == 0].mean()),
          ratio_geomean_pos_neg=float(np.exp(logB[y == 1].mean() - logB[y == 0].mean())),
          mean_log10_nrare_pos=float(lognr[y == 1].mean()), mean_log10_nrare_neg=float(lognr[y == 0].mean()))
agecols = [ix[f"age_rcs{q}"] for q in range(4)]
bases = {"marginal": ones, "age_RCS": np.column_stack([ones, Z[:, agecols]]),
         "log10_nrare": np.column_stack([ones, Z[:, ix["log10_n_rare"]]]),
         "age_RCS+log10_nrare": np.column_stack([ones, Z[:, agecols], Z[:, ix["log10_n_rare"]]]),
         "full_Z": Z}
ph["logB_LRT"] = {k: lrt(logB, b) for k, b in bases.items()}
for k, v in ph["logB_LRT"].items():
    L(f"POST HOC log FAM_CONV burden | base {k}: beta/SD {v['beta_std']:.4f} [{v['ci95'][0]:.4f}, {v['ci95'][1]:.4f}] "
      f"p {v['p']:.3g}")
L(f"POST HOC burden geo-mean ratio pos/neg {ph['ratio_geomean_pos_neg']:.4f}; mean log10 n_rare pos "
  f"{ph['mean_log10_nrare_pos']:.4f} neg {ph['mean_log10_nrare_neg']:.4f}")
out["POSTHOC_burden"] = ph
with open(os.path.join(RES, "c3_h2_s3.json"), "w") as fh:
    json.dump(out, fh, indent=1)
L(f"DONE c3s_h2 {L.el():.1f}s")
