#!/usr/bin/env python
"""D29 (H12) helpers. Imports inherited engines d08_common / d14_common (NOT modified).
Rows: label-negative repertoires only (label_positive used ONLY for row selection). Outcome among negatives defined from
study_group_description ONLY (never a feature). All rules (Hrich column filter, depth tertiles) recomputed on the analysis rows.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"; os.environ["OPENBLAS_NUM_THREADS"] = "2"; os.environ["MKL_NUM_THREADS"] = "2"
import sys, csv, time
sys.path.insert(0, "/workspace/work/statistics")
from collections import Counter
import numpy as np
import d08_common as dc
import d14_common as d14
from sklearn.model_selection import KFold

MARK = ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQ8(DQB1*03:02)", "DQ2(DQB1*02:01)", "DQB1*06:02(protective)"]
AGE_EDGES = dc.AGE_EDGES


def load():
    D = dc.load_data(need_k3=True, need_exp=False, need_S=False)
    D["stratum"] = d14.hla_strata(D)
    with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
        M = list(csv.DictReader(fh))
    assert [m["repertoire_id"] for m in M] == list(D["rid"])
    sg = np.array([m["study_group_description"] for m in M])
    lp = np.array([m["label_positive"] for m in M])
    assert (sg == D["group"]).all(), "study group mismatch covariates vs metadata"
    assert set(lp) == {"True", "False"}
    assert ((lp == "True") == (D["y"] == 1)).all()
    D["meta"] = M
    D["neg"] = (lp == "False")
    with open(os.path.join(dc.REPR, "qc_per_repertoire.tsv")) as fh:
        q = list(csv.DictReader(fh, delimiter="\t"))
    D["qcf"] = {k: np.array([float(r[k]) for r in q]) for k in
                ["frac_templates_eq1", "top10_template_share", "frac_canonical", "frac_not_start_C", "frac_not_end_F_or_W",
                 "frac_nonstd_char", "len_mean", "len_sd"]}
    D["T1D_y_backup"] = D["y"].copy()
    D["y"] = None  # T1D label is not used by any D29 model; guard against accidental use
    return D


def select_rows(D, pos_groups, neg_groups=("CTRL",), min_age=None):
    """Analysis rows among label-negatives: y=1 if study group in pos_groups, 0 if in neg_groups."""
    g = D["group"]
    sel = D["neg"] & (np.isin(g, pos_groups) | np.isin(g, neg_groups))
    if min_age is not None:
        sel &= D["age"] >= min_age
    rows = np.nonzero(sel)[0]
    assert (D["T1D_y_backup"][rows] == 0).all()
    y = np.isin(g[rows], pos_groups).astype(float)
    return rows, y


def hrich_for_rows(D, rows, min_carriers=10):
    """Hrich (inherited rule) with the >=min_carriers allele filter recomputed on the analysis rows only (label-free)."""
    M = D["meta"]
    cols = []; names = []
    rs = set(rows.tolist())
    for L in ["DRB1", "DQA1", "DQB1"]:
        toks = [m[L].split(";") if m[L] else [] for m in M]
        good = [[t for t in tk if t.isdigit() and t != "9901"] for tk in toks]
        cnt = Counter(a for i, gd in enumerate(good) if i in rs for a in set(gd))
        for a, c in sorted(cnt.items()):
            if c >= min_carriers:
                cols.append(np.array([gd.count(a) for gd in good], float)); names.append(f"{L}*{a}")
        cols.append(np.array([2 - len(gd) if tk else 2 for tk, gd in zip(toks, good)], float)); names.append(f"{L}_n_undecodable")
    cols.append(D["hla_all_empty"].astype(float)); names.append("hla_all_empty")
    return np.column_stack(cols), names


def perm_cells_A(D, rows):
    """age band x sex x depth tertile (tertiles of log10 n_rows over the analysis rows)."""
    ld = np.log10(D["n_rows"][rows])
    dt = np.digitize(ld, np.quantile(ld, [1 / 3, 2 / 3]))
    return D["ageband"][rows] * 100 + D["sexcat"][rows] * 10 + dt


def perm_cells_B(D, rows):
    """D14 HLA DR3/DR4 stratum (S1-S5) x age band."""
    return D["stratum"][rows] * 10 + D["ageband"][rows]


def kr_fit_predict(G, fit, pred, yfit, nrow):
    ones = np.ones((nrow, 1))
    A = np.linalg.pinv(ones[fit]); Gr = dc.resid_gram(G, ones, A, fit)
    beta = float(yfit.mean()); r0 = yfit - beta
    e, U = np.linalg.eigh(Gr[np.ix_(fit, fit)]); k = e > 1e-9 * e.max(); e = e[k]; U = U[:, k]
    c = U.T @ r0; c2 = c ** 2
    rss = (r0 ** 2).sum() - c2.sum() + ((dc.LAMS[:, None] / (e[None, :] + dc.LAMS[:, None])) ** 2) @ c2
    df = 1 + (e[None, :] / (e[None, :] + dc.LAMS[:, None])).sum(1)
    li = int((len(fit) * rss / (len(fit) - df) ** 2).argmin())
    return beta + Gr[np.ix_(pred, fit)] @ U @ (c / (e + dc.LAMS[li])), li


def imprint_scores(D, rows, folds, kb, seed0):
    """D14 H9 logic on the analysis rows. For each outer (r,f): imprint scores for the 5 class II markers, Kc-only kernel ridge
    trained on outer-TRAINING rows with known marker status (target = marker, never the outcome); training rows cross-fitted
    over 5 inner KFolds (outcome-free split, seed seed0+10r+f); test rows = mean of the 5 inner models. Returns dict and diag."""
    n = len(rows); ISC = {}; lam = []; own = {m: [] for m in MARK}
    for r, fr in enumerate(folds):
        oof = np.zeros((n, len(MARK)))
        for f, (tr, te) in enumerate(fr):
            I = np.zeros((n, len(MARK))); acc = np.zeros((len(te), len(MARK)))
            kf = KFold(5, shuffle=True, random_state=seed0 + 10 * r + f)
            for a, b in kf.split(tr):
                itr = tr[a]; iho = tr[b]
                X = kb.X(rows, itr); G = X @ X.T
                for j, m in enumerate(MARK):
                    v = D["mk"][m][rows]; fit = itr[v[itr] != -1]; yfit = (v[fit] == 1).astype(float)
                    pr, li = kr_fit_predict(G, fit, np.r_[iho, te], yfit, n); lam.append(li)
                    I[iho, j] = pr[:len(iho)]; acc[:, j] += pr[len(iho):] / 5.0
            I[te] = acc; ISC[(r, f)] = I; oof[te] = acc
        for j, m in enumerate(MARK):
            v = D["mk"][m][rows]; ii = np.nonzero(v != -1)[0]
            own[m].append(float(dc.auc_cols(oof[ii, j][:, None], (v[ii] == 1).astype(float)[:, None])[0]))
    diag = {"imprint_oof_auc_own_marker_mean_min_max": {m: [float(np.mean(v)), float(min(v)), float(max(v))] for m, v in own.items()},
            "lambda_idx_lower_upper_total": [int(sum(i == 0 for i in lam)), int(sum(i == len(dc.LAMS) - 1 for i in lam)), len(lam)]}
    return ISC, diag


def boot_vec(OOF, name, y, W):
    return np.mean([dc.boot_auc(OOF[name][r], y, W) for r in range(OOF[name].shape[0])], 0)


def pair(MET, OOF, Mb, full, base, y, W, null_idx=None):
    res = d14.summarize(MET, OOF, Mb[full], Mb[base], "pooled", null_idx, y, W)
    return res


def ratio_ci(num_b, den_b):
    with np.errstate(divide="ignore", invalid="ignore"):
        q = num_b / den_b
    q = q[np.isfinite(q)]
    return [float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))], int(len(q))


def r4(x):
    return dc.r4(x)
