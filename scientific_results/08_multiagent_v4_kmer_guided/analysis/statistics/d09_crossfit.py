#!/usr/bin/env python
"""D09 deviation DV-1 engine: sparse-motif burden with CROSS-FITTED burden coefficients (see D09_frozen_plan_addendum_DV1.md).
Selection/scoring identical to the frozen engine (d09_common.burden_engine); only the coefficient estimation changes:
training-row burdens come from inner 3-fold cross-fitting within the outer training fold (selection never sees the row it
scores); test-row burdens use motifs selected on the full outer training fold."""
import os, sys, time
sys.path.insert(0, "/workspace/work/statistics")
import d09_common as dc
import numpy as np
from scipy import sparse
from sklearn.model_selection import StratifiedKFold


def sel_and_burden(XT, CT, logT, Yc, Z, fit, band, m_grid, m_prim=100, chunk=260):
    """Select top/bottom motifs for every column of Yc using rows `fit` only; return burdens for all rows."""
    w = (CT[:, fit] > 0).mean(1)
    bidx = np.nonzero((w >= band[0]) & (w <= band[1]))[0]
    Xb = XT[np.ix_(bidx, fit)]
    Xb -= Xb.mean(1, keepdims=True)
    Q = dc.orth_basis(Z[fit]).astype(np.float32)
    Rx = Xb - (Xb @ Q) @ Q.T
    del Xb
    sx = np.sqrt((Rx.astype(np.float64) ** 2).sum(1)); sx[sx < 1e-8] = np.inf
    Yf = Yc[fit].astype(np.float32)
    c = Yc.shape[1]; mmax = max(m_grid)
    top_all = np.zeros((mmax, c), np.int64); bot_all = np.zeros((mmax, c), np.int64)
    for s0 in range(0, c, chunk):
        s1 = min(c, s0 + chunk)
        S = (Rx @ Yf[:, s0:s1]).astype(np.float64) / sx[:, None]
        tp = np.argpartition(-S, mmax - 1, axis=0)[:mmax]
        o = np.argsort(-np.take_along_axis(S, tp, 0), 0, kind="stable"); top_all[:, s0:s1] = np.take_along_axis(tp, o, 0)
        bt = np.argpartition(S, mmax - 1, axis=0)[:mmax]
        o = np.argsort(np.take_along_axis(S, bt, 0), 0, kind="stable"); bot_all[:, s0:s1] = np.take_along_axis(bt, o, 0)
        del S
    del Rx
    CTb = CT[bidx]
    B = {}
    for direc, idxs in (("enr", top_all), ("dep", bot_all)):
        for m in m_grid:
            rr = np.repeat(np.arange(c), m); cc = idxs[:m].T.ravel()
            Ssp = sparse.csr_matrix((np.ones(len(rr), np.float32), (rr, cc)), shape=(c, len(bidx)))
            Bc = np.asarray(Ssp @ CTb)
            B[(direc, m)] = np.log(Bc.T.astype(np.float64) + 0.5) - logT[:, None]
    return B, bidx[top_all[:m_prim]].T, bidx[bot_all[:m_prim]].T, len(bidx)


def crossfit_engine(Zfun, XT, CT, logT, Y, pipes, folds, ykey, band=dc.BAND, m_grid=dc.M_GRID, m_prim=dc.M_PRIMARY,
                    inner_seed=20261295, n_inner=3, log=print):
    n = Y.shape[0]; R = len(folds); F = len(folds[0])
    models = [f"m{m}" for m in m_grid] + [f"enr{m_prim}", f"dep{m_prim}"]
    out = {}
    for P in pipes:
        c = len(P["cols"])
        out[P["name"]] = {"AUC": {k: np.full((R, c), np.nan) for k in ["base"] + models},
                          "OOF_real": {k: np.zeros((R, n)) for k in ["base"] + models},
                          "s_raw": np.zeros((R, n, c), np.float32), "gamma_real": np.zeros((R, F, 2)),
                          "Bh_real": np.zeros((R, F, n, 2)), "band": []}
    tf = []
    for r, fl in enumerate(folds):
        preds = {P["name"]: {k: np.zeros((n, len(P["cols"]))) for k in ["base"] + models} for P in pipes}
        for f, (tr, te) in enumerate(fl):
            t0 = time.time()
            inner = list(StratifiedKFold(n_inner, shuffle=True, random_state=inner_seed).split(np.zeros(len(tr)), ykey[tr]))
            for P in pipes:
                nm = P["name"]; cols = P["cols"]; c = len(cols); O = out[nm]
                Z = Zfun(P["Z"], tr); A = np.linalg.pinv(Z[tr]); Yc = Y[:, cols]
                Bh = {}
                for itr, ite in inner:
                    Bi, _, _, _ = sel_and_burden(XT, CT, logT, Yc, Z, tr[itr], band, m_grid, m_prim)
                    for k, v in Bi.items():
                        if k not in Bh:
                            Bh[k] = np.zeros((n, c))
                        Bh[k][tr[ite]] = v[tr[ite]]
                Bo, se, sd_, nb = sel_and_burden(XT, CT, logT, Yc, Z, tr, band, m_grid, m_prim)
                O["band"].append(nb)
                for k, v in Bo.items():
                    Bh[k][te] = v[te]
                p, _ = dc.ols_eval(Z, A, tr, te, Yc, []); preds[nm]["base"][te] = p
                for m in m_grid:
                    p, g = dc.ols_eval(Z, A, tr, te, Yc, [Bh[("enr", m)], Bh[("dep", m)]]); preds[nm][f"m{m}"][te] = p
                    if m == m_prim:
                        O["s_raw"][r][te] = (Bh[("enr", m)][te] * g[0] + Bh[("dep", m)][te] * g[1]).astype(np.float32)
                        O["gamma_real"][r, f] = [g[0][0], g[1][0]]
                O["Bh_real"][r, f, :, 0] = Bh[("enr", m_prim)][:, 0]; O["Bh_real"][r, f, :, 1] = Bh[("dep", m_prim)][:, 0]
                p, _ = dc.ols_eval(Z, A, tr, te, Yc, [Bh[("enr", m_prim)]]); preds[nm][f"enr{m_prim}"][te] = p
                p, _ = dc.ols_eval(Z, A, tr, te, Yc, [Bh[("dep", m_prim)]]); preds[nm][f"dep{m_prim}"][te] = p
            tf.append(time.time() - t0)
            log(f"  rep {r} fold {f} {tf[-1]:.1f}s")
        for P in pipes:
            nm = P["name"]; Yc = Y[:, P["cols"]]
            for k, pr in preds[nm].items():
                out[nm]["AUC"][k][r] = dc.auc_cols(pr, Yc)
                out[nm]["OOF_real"][k][r] = pr[:, 0]
    return out, tf


def summarize(out, y, R, W, models=("m25", "m100", "m400", "enr100", "dep100")):
    tab = {}
    for nm, O in out.items():
        A = O["AUC"]
        bb = np.mean([dc.boot_auc(O["OOF_real"]["base"][r], y, W) for r in range(R)], 0)
        tab[nm] = {"auc_base_real": float(A["base"][:, 0].mean()),
                   "gamma_real_mean[enr,dep]": [float(x) for x in O["gamma_real"].reshape(-1, 2).mean(0)],
                   "gamma_real_frac_positive[enr,dep]": [float(x) for x in (O["gamma_real"].reshape(-1, 2) > 0).mean(0)]}
        for mo in models:
            d_rep = A[mo][:, 0] - A["base"][:, 0]
            bf = np.mean([dc.boot_auc(O["OOF_real"][mo][r], y, W) for r in range(R)], 0)
            v = {"auc_full_real": float(A[mo][:, 0].mean()), "dAUC": float(d_rep.mean()), "dAUC_rep_min": float(d_rep.min()),
                 "dAUC_rep_max": float(d_rep.max()),
                 "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))]}
            if A[mo].shape[1] > 1:
                nd = (A[mo][:, 1:] - A["base"][:, 1:]).mean(0)
                v.update({"null_P": int(len(nd)), "p_one_sided": float((1 + (nd >= v["dAUC"]).sum()) / (1 + len(nd))),
                          "p_floor": float(1 / (1 + len(nd))), "null_mean": float(nd.mean()), "null_sd": float(nd.std()),
                          "null_q975": float(np.percentile(nd, 97.5))})
            tab[nm][mo] = v
    return tab
