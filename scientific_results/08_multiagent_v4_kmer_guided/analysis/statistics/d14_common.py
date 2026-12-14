#!/usr/bin/env python
"""D14 engine extensions. Imports the E1-fixed d08_common (inherited file NOT modified) and adds:
 - HLA strata (label-blind; DRB1 DR3/DR4 carriage from D02 markers): S1 DR3+DR4-, S2 DR3-DR4+, S3 DR3+DR4+, S4 DR3-DR4-,
   S5 DR3 or DR4 status unknown (incl. 44 all-HLA-empty rows; kept, explicitly flagged; no imputation).
 - Covariate designs: B0+Hs (B0 + stratum indicators), B0+Hxs (B0+Hx + stratum x DRB1-dosage products for S1/S2 with >=10
   non-zero rows; label-free rule), and the inherited int/B0/B0+H/B0+Hx designs (dc.make_Z).
 - Masked (stratum-specific) kernel block: residualized Gram (in-fold, on Z) Hadamard-multiplied by the same-stratum
   indicator matrix = k-mer x stratum interaction kernel (PSD by Schur product theorem).
 - Generalized kernel-ridge engine: 1-3 blocks with weight grid tuned by GCV on training rows; per-column metric function
   (pooled AUC, within-stratum-pair 'stratified' AUC, per-stratum AUC) evaluated for real and null outcome columns.
 - Extra blocks: G (V usage, J usage, CDR3 length), Kf (flank 3-mers, classes N0-N3/C0-C3), Kd (deep-central CENT, m>=5).
All learned preprocessing (k-mer filter, standardization, spline knots, residualization on Z, Gram normalization, GCV
tuning) is fit on TRAINING rows of each fold only; null columns pass through the identical pipeline.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys, csv, time
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np
from scipy.stats import rankdata

STRATA_NAMES = ["S1_DR3+DR4-", "S2_DR3-DR4+", "S3_DR3+DR4+", "S4_DR3-DR4-", "S5_DR3orDR4_unknown"]
SPECIAL = {"NA", "9901"}


def hla_strata(D):
    d3 = D["mk"]["DR3_any(DRB1*03)"]; d4 = D["mk"]["DR4_any(DRB1*04)"]
    s = np.full(D["n"], 4)
    k = (d3 != -1) & (d4 != -1)
    s[k & (d3 == 1) & (d4 == 0)] = 0
    s[k & (d3 == 0) & (d4 == 1)] = 1
    s[k & (d3 == 1) & (d4 == 1)] = 2
    s[k & (d3 == 0) & (d4 == 0)] = 3
    return s


def hs_cols(D, rows):
    s = D["stratum"][rows]
    return [(s == k).astype(float) for k in (0, 1, 2, 4)]  # reference S4


def build_hxs_extra(D, min_rows=10):
    """Stratum (S1, S2) x DRB1 raw-code dosage products (Hrich DRB1 columns); keep if >= min_rows non-zero (label-free)."""
    cols = []; names = []
    s = D["stratum"]
    for k in (0, 1):
        for j, nm in enumerate(D["Hrich_names"]):
            if not nm.startswith("DRB1*"):
                continue
            v = (s == k) * D["Hrich"][:, j]
            if (v > 0).sum() >= min_rows:
                cols.append(v); names.append(f"{STRATA_NAMES[k]}x{nm}")
    return np.column_stack(cols), names


def make_Z2(D, kind, rows, tr):
    if kind in ("int", "B0", "B0+H", "B0+Hx", "B0+Hrich"):
        return dc.make_Z(D, kind, rows, tr)
    if kind == "B0+Hs":
        Z = dc.make_Z(D, "B0", rows, tr)
        return np.column_stack([Z] + [c[:, None] for c in hs_cols(D, rows)])
    if kind == "B0+H+Hs":
        Z = dc.make_Z(D, "B0+H", rows, tr)
        return np.column_stack([Z] + [c[:, None] for c in hs_cols(D, rows)])
    if kind == "B0+Hxs":
        Z = dc.make_Z(D, "B0+Hx", rows, tr)
        return np.column_stack([Z, D["Hxs_extra"][rows]])
    raise ValueError(kind)


def pboot2(D, kind, y, P, seed, rows=None):
    """As dc.pboot (L2 logistic C=1 on globally standardized design columns), for make_Z2 designs."""
    from sklearn.linear_model import LogisticRegression
    rows = np.arange(D["n"]) if rows is None else rows
    Z = make_Z2(D, kind, rows, np.arange(len(rows)))[:, 1:]
    sd = Z.std(0); keep = sd > 1e-12
    Zs = (Z[:, keep] - Z[:, keep].mean(0)) / sd[keep]
    lr = LogisticRegression(C=1.0, max_iter=20000).fit(Zs, y)
    p = lr.predict_proba(Zs)[:, 1]
    rng = np.random.default_rng(seed)
    Yb = (rng.random((len(rows), P)) < p[:, None]).astype(float)
    info = {"kind": kind, "n_cols": int(keep.sum()), "insample_auc": float(dc.auc_cols(p[:, None], y[:, None])[0]),
            "max_abs_coef_sd_units": float(np.abs(lr.coef_).max()), "n_iter": int(lr.n_iter_[0])}
    return Yb, info


def strat_perms_cells(y, cells, P, seed):
    return dc.strat_perms(y, cells, P, seed)


class GBlock:
    """Germline-usage summary: CDR3 length fractions + log V freq + log J freq (in-fold keep mean freq >= 0.001)."""
    def __init__(self, D):
        self.D = D

    def X(self, rows, tr):
        D = self.D
        vkeep = D["vfreq"][rows[tr]].mean(0) >= 0.001
        jkeep = D["jfreq"][rows[tr]].mean(0) >= 0.001
        parts = [D["lenfrac"][rows], np.log(D["vfreq"][rows][:, vkeep] + 1e-4), np.log(D["jfreq"][rows][:, jkeep] + 1e-4)]
        return dc._std(np.column_stack(parts), tr)


class Masked:
    """reresid=False: frozen-plan literal definition (residualized Gram o same-stratum mask) — NOT orthogonal to Z (engine
    error found in D14 run 1: two-step fit inexact, GCV df double-counts). reresid=True (DEV-1 correction): the masked Gram is
    re-residualized on Z with training-fit coefficients (= primal: stratum-expanded features residualized on Z)."""
    def __init__(self, base, strata, reresid=False):
        self.base = base; self.strata = strata; self.reresid = reresid

    def mask(self, rows):
        s = self.strata[rows]
        return (s[:, None] == s[None, :]).astype(float)


def weight_grid(k):
    if k == 1:
        return [(1.0,)]
    if k == 2:
        return [(t, 1 - t) for t in dc.THETAS]
    if k == 3:
        g = [(a / 10, b / 10, (10 - a - b) / 10) for a in range(1, 9) for b in range(1, 9) if 10 - a - b >= 1]
        return g + [(0.9, 0.05, 0.05), (0.05, 0.9, 0.05), (0.05, 0.05, 0.9)]
    raise ValueError(k)


def safe_auc(S, Y):
    with np.errstate(divide="ignore", invalid="ignore"):
        Rk = rankdata(S, axis=0)
        n1 = Y.sum(0); n0 = Y.shape[0] - n1
        a = ((Rk * Y).sum(0) - n1 * (n1 + 1) / 2) / (n1 * n0)
    a[(n1 == 0) | (n0 == 0)] = np.nan
    return a


def make_metric_fn(strata_rows, n_strata):
    """Returns f(P, Y) -> dict: pooled AUC, stratified AUC (within-stratum pairs, weights n1s*n0s), per-stratum AUC."""
    idx = [np.nonzero(strata_rows == k)[0] for k in range(n_strata)]

    def f(P, Y):
        out = {"pooled": safe_auc(P, Y)}
        num = np.zeros(Y.shape[1]); den = np.zeros(Y.shape[1])
        for k, ii in enumerate(idx):
            if len(ii) == 0:
                out[f"s{k}"] = np.full(Y.shape[1], np.nan); continue
            a = safe_auc(P[ii], Y[ii]); out[f"s{k}"] = a
            n1 = Y[ii].sum(0); n0 = len(ii) - n1; w = n1 * n0
            ok = np.isfinite(a)
            num[ok] += (a * w)[ok]; den[ok] += w[ok]
        with np.errstate(invalid="ignore", divide="ignore"):
            out["strat"] = num / den
        return out
    return f


def pooled_metric_fn(P, Y):
    return {"pooled": safe_auc(P, Y)}


def run_engine2(D, rows, Yall, models, blocks, folds_by_rep, metric_fn, log=print, zextra=None):
    """Generalized dc.run_engine. models: dicts {name, Z (make_Z2 kind), blocks [names], cols (sorted global col idx, 0 first)}.
    zextra: optional callable (r, f) -> (len(rows) x k) fold-specific unpenalized columns appended to Z kinds ending in '+I'
    (columns must be computed without using that fold's test labels).
    Returns MET[name][metric] (R x len(cols)), OOF[name] (R x n, real column), HYP[name] list, tfold."""
    n = len(rows); R = len(folds_by_rep)
    MET = {M["name"]: {} for M in models}
    OOF = {M["name"]: np.zeros((R, n)) for M in models}
    HYP = {M["name"]: [] for M in models}
    zkinds = sorted({M["Z"] for M in models})
    used = sorted({b for M in models for b in M["blocks"]})
    base = sorted({(blocks[b].base if isinstance(blocks[b], Masked) else b) for b in used})
    masks = {b: blocks[b].mask(rows) for b in used if isinstance(blocks[b], Masked)}
    tfold = []
    for r, folds in enumerate(folds_by_rep):
        preds = {M["name"]: np.zeros((n, len(M["cols"]))) for M in models}
        for f, (tr, te) in enumerate(folds):
            t0 = time.time()
            Zs = {}
            for k in zkinds:
                if k.endswith("+I"):
                    Zs[k] = np.column_stack([make_Z2(D, k[:-2], rows, tr), zextra(r, f)])
                else:
                    Zs[k] = make_Z2(D, k, rows, tr)
            As = {k: np.linalg.pinv(Zs[k][tr]) for k in zkinds}
            rk = {k: np.linalg.matrix_rank(Zs[k][tr]) for k in zkinds}
            G = {b: dc.gram_block(blocks[b], rows, tr)[0] for b in base}
            Gr = {}

            def get_gr(b, zk):
                if (b, zk) not in Gr:
                    if b in masks:
                        g = get_gr(blocks[b].base, zk) * masks[b]
                        if blocks[b].reresid:
                            Gr[(b, zk)] = dc.resid_gram(g, Zs[zk], As[zk], tr)
                        else:
                            Gr[(b, zk)] = g / (np.trace(g[np.ix_(tr, tr)]) / len(tr))
                    else:
                        Gr[(b, zk)] = dc.resid_gram(G[b], Zs[zk], As[zk], tr)
                return Gr[(b, zk)]

            for M in models:
                nm = M["name"]; cols = M["cols"]; zk = M["Z"]
                Z = Zs[zk]; A = As[zk]
                Ytr = Yall[np.ix_(tr, cols)]
                beta = A @ Ytr
                pz = Z[te] @ beta
                if not M["blocks"]:
                    preds[nm][te] = pz; continue
                grs = [get_gr(b, zk) for b in M["blocks"]]
                r0 = Ytr - Z[tr] @ beta; My2 = (r0 ** 2).sum(0)
                ntr = len(tr)
                best_g = np.full(len(cols), np.inf); best_p = np.zeros((len(te), len(cols)))
                best_h = (None, None, None)
                for w in weight_grid(len(grs)):
                    Gc = grs[0] * w[0]
                    for wk, gk in zip(w[1:], grs[1:]):
                        Gc = Gc + wk * gk
                    e, U = np.linalg.eigh(Gc[np.ix_(tr, tr)])
                    keep = e > 1e-9 * e.max(); e = e[keep]; U = U[:, keep]
                    c = U.T @ Ytr; c2 = c ** 2; cs = c2.sum(0)
                    Fm = (dc.LAMS[:, None] / (e[None, :] + dc.LAMS[:, None])) ** 2
                    rss = My2[None, :] - cs[None, :] + Fm @ c2
                    df = rk[zk] + (e[None, :] / (e[None, :] + dc.LAMS[:, None])).sum(1)
                    gcv = ntr * rss / (ntr - df[:, None]) ** 2
                    li = gcv.argmin(0); gb = gcv[li, np.arange(len(cols))]
                    upd = gb < best_g
                    if upd.any():
                        Q = Gc[np.ix_(te, tr)] @ U
                        for l in np.unique(li[upd]):
                            cc = np.nonzero(upd & (li == l))[0]
                            best_p[:, cc] = Q @ (c[:, cc] / (e + dc.LAMS[l])[:, None])
                        best_g[upd] = gb[upd]
                        if upd[0]:
                            best_h = (tuple(round(x, 3) for x in w), float(dc.LAMS[li[0]]), int(li[0]))
                preds[nm][te] = pz + best_p
                HYP[nm].append(best_h)
            tfold.append(time.time() - t0)
            log(f"  rep {r} fold {f} done {tfold[-1]:.1f}s")
        for M in models:
            nm = M["name"]; cols = M["cols"]
            met = metric_fn(preds[nm], Yall[:, cols])
            for k, v in met.items():
                MET[nm].setdefault(k, np.full((R, len(cols)), np.nan))[r] = v
            OOF[nm][r] = preds[nm][:, 0]
    return MET, OOF, HYP, tfold


def hyp_summary2(HYP):
    out = {}
    for k, v in HYP.items():
        if not v:
            continue
        lam = [h[1] for h in v]; li = [h[2] for h in v]
        ws = {}
        for h in v:
            ws[str(h[0])] = ws.get(str(h[0]), 0) + 1
        out[k] = {"lam_min": float(min(lam)), "lam_median": float(np.median(lam)), "lam_max": float(max(lam)), "n_folds": len(v),
                  "n_at_lower_bound": int(sum(i == 0 for i in li)), "n_at_upper_bound": int(sum(i == len(dc.LAMS) - 1 for i in li)),
                  "weights_selected_counts": ws}
    return out


def colpos(M, gidx):
    """positions of global column indices gidx within model M's column list."""
    pos = np.searchsorted(M["cols"], gidx)
    assert (M["cols"][pos] == gidx).all()
    return pos


def boot_strat(s, y, W, strata, n_strata):
    """bootstrap (weights W, B x n) of stratified AUC (within-stratum pairs) and per-stratum AUCs."""
    num = np.zeros(W.shape[0]); den = np.zeros(W.shape[0]); per = {}
    for k in range(n_strata):
        ii = np.nonzero(strata == k)[0]
        if len(ii) == 0 or y[ii].sum() == 0 or y[ii].sum() == len(ii):
            continue
        a = dc.boot_auc(s[ii], y[ii], W[:, ii]); per[k] = a
        w = (W[:, ii] @ y[ii]) * (W[:, ii] @ (1 - y[ii]))
        num += a * w; den += w
    return num / den, per


def summarize(MET, OOF, Mfull, Mbase, metric, null_idx, y, W, strata=None, n_strata=None):
    """dAUC (mean over repeats) for a metric; one-sided p vs null columns (pipeline re-run); bootstrap CI over repertoires."""
    nf, nb = Mfull["name"], Mbase["name"]
    a_f = MET[nf][metric][:, 0]; a_b = MET[nb][metric][:, 0]
    d_rep = a_f - a_b; d_obs = float(np.mean(d_rep))
    R = OOF[nf].shape[0]
    if metric == "pooled":
        bf = np.mean([dc.boot_auc(OOF[nf][r], y, W) for r in range(R)], 0)
        bb = np.mean([dc.boot_auc(OOF[nb][r], y, W) for r in range(R)], 0)
    elif metric == "strat":
        bf = np.mean([boot_strat(OOF[nf][r], y, W, strata, n_strata)[0] for r in range(R)], 0)
        bb = np.mean([boot_strat(OOF[nb][r], y, W, strata, n_strata)[0] for r in range(R)], 0)
    else:  # per-stratum metric 'sK'
        k = int(metric[1:]); ii = np.nonzero(strata == k)[0]
        bf = np.mean([dc.boot_auc(OOF[nf][r][ii], y[ii], W[:, ii]) for r in range(R)], 0)
        bb = np.mean([dc.boot_auc(OOF[nb][r][ii], y[ii], W[:, ii]) for r in range(R)], 0)
    db = bf - bb
    res = {"auc_full": float(np.mean(a_f)), "auc_base": float(np.mean(a_b)), "dAUC": d_obs,
           "dAUC_rep_min": float(d_rep.min()), "dAUC_rep_max": float(d_rep.max()),
           "dAUC_boot95": [float(np.nanpercentile(db, 2.5)), float(np.nanpercentile(db, 97.5))],
           "auc_full_boot95": [float(np.nanpercentile(bf, 2.5)), float(np.nanpercentile(bf, 97.5))]}
    if null_idx is not None and len(null_idx):
        nd = np.nanmean(MET[nf][metric][:, colpos(Mfull, null_idx)], 0) - np.nanmean(MET[nb][metric][:, colpos(Mbase, null_idx)], 0)
        nd = nd[np.isfinite(nd)]
        P = len(nd); kk = int((nd >= d_obs).sum())
        res.update({"null_P": P, "p_one_sided": float((1 + kk) / (1 + P)), "p_floor": float(1 / (1 + P)), "p_at_floor": bool(kk == 0),
                    "null_mean": float(nd.mean()), "null_sd": float(nd.std()), "null_q95": float(np.percentile(nd, 95)),
                    "null_q99": float(np.percentile(nd, 99)), "null_max": float(nd.max())})
    return res


def target_carrier(locus, code):
    """Carrier of raw code (e.g. A '201') at locus from metadata.csv; 1 carrier, 0 non-carrier (both tokens decodable), -1 unknown.
    Same rule as D02 carrier(); raw-code decoding (e.g. '201' -> A*02:01) UNVERIFIED."""
    with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
        M = list(csv.DictReader(fh))
    out = []
    for m in M:
        v = m[locus]
        t = v.split(";") if v else []
        t = (t + [None, None])[:2]
        dec = [x for x in t if x is not None and x not in SPECIAL and x.isdigit() and len(x) in (3, 4)]
        if code in dec:
            out.append(1)
        elif len(dec) == 2:
            out.append(0)
        else:
            out.append(-1)
    return np.array(out), [m["repertoire_id"] for m in M]


def load_all(need_S=True):
    D = dc.load_data(need_k3=True, need_exp=False, need_S=need_S)
    k3 = np.load(os.path.join(dc.REPR, "k3_pos11_unique.npy"), mmap_mode="r")
    D["Cf"] = np.asarray(k3[:, dc.FLANK_IDX, :].sum(1), dtype=np.float64)
    D["Cd"] = np.asarray(k3[:, 10, :], dtype=np.float64)
    D["stratum"] = hla_strata(D)
    D["Hxs_extra"], D["Hxs_names"] = build_hxs_extra(D)
    for nm, (L, code) in {"A*02:01(A_201)": ("A", "201"), "DPB1*04:01(DPB1_401)": ("DPB1", "401")}.items():
        v, rid = target_carrier(L, code)
        assert rid == list(D["rid"])
        D["mk"][nm] = v
    return D
