#!/usr/bin/env python
"""D03 shared engine (imported by d03_run_main.py / d03_run_sens.py / d03_perkmer.py).

Repertoire-level kernel ridge (regularized linear discriminant on 0/1 outcome) with an UNPENALIZED covariate
design Z. All learned preprocessing (k-mer prevalence filter, standardization, spline knots, residualization on Z,
Gram normalization, lambda/theta tuning by GCV) is fit on TRAINING rows of each fold only.
Because predictions are linear in y given the training design, many outcome columns (real label + permuted /
parametric-bootstrap labels) are pushed through the identical pipeline at once.
"""
import os, csv, time
import numpy as np
from scipy.stats import rankdata
from sklearn.preprocessing import SplineTransformer

REPR = "/workspace/work/statistics/d02_repr"
WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
AA = "ACDEFGHIKLMNPQRSTVWY"
LAMS = 10.0 ** np.linspace(-1, 5, 25)
THETAS = [0.05, 0.2, 0.4, 0.6, 0.8, 0.95]
HLA_MARKERS = ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQ8(DQB1*03:02)", "DQ2(DQB1*02:01)",
               "DQB1*06:02(protective)", "DR3/DR4_any(both carried)", "DQ2/DQ8(both carried)"]
AGE_EDGES = [10, 15, 20, 30, 40]
CENT_IDX = [4, 9, 10]
FLANK_IDX = [0, 1, 2, 3, 5, 6, 7, 8]


def kmer_str(code, k=3):
    s = []
    for _ in range(k):
        s.append(AA[code % 20]); code //= 20
    return "".join(reversed(s))


def load_data(need_k3=True, need_thin=False, thin_seed=20261212):
    D = {}
    with open(os.path.join(WORK, "d02_covariates.tsv")) as fh:
        rd = csv.DictReader(fh, delimiter="\t"); rows = list(rd)
    n = len(rows); D["n"] = n
    D["rid"] = np.array([r["repertoire_id"] for r in rows])
    assert [int(r["row"]) for r in rows] == list(range(n))
    D["y"] = np.array([int(r["label_positive"]) for r in rows], dtype=float)
    D["group"] = np.array([r["study_group"] for r in rows])
    D["sex"] = np.array([r["sex"] for r in rows])
    D["age"] = np.array([float(r["age"]) for r in rows])
    D["hla_all_empty"] = np.array([int(r["hla_all_empty"]) for r in rows])
    D["mk"] = {m: np.array([int(r[m]) for r in rows]) for m in HLA_MARKERS}
    with open(os.path.join(REPR, "qc_per_repertoire.tsv")) as fh:
        rd = csv.DictReader(fh, delimiter="\t"); q = list(rd)
    assert [r["repertoire_id"] for r in q] == list(D["rid"]), "qc order mismatch"
    D["n_rows"] = np.array([float(r["n_rows"]) for r in q])
    D["templates"] = np.array([float(r["total_templates"]) for r in q])
    D["canon_len_mean"] = np.array([float(r["canon_len_mean"]) for r in q])
    with open(os.path.join(WORK, "d02_relatedness_groups.tsv")) as fh:
        rd = csv.DictReader(fh, delimiter="\t"); g = list(rd)
    assert [r["repertoire_id"] for r in g] == list(D["rid"])
    D["hla_ident_group"] = np.array([int(r["group_hla_identical_component"]) for r in g])
    with open(os.path.join(REPR, "index_repertoires.tsv")) as fh:
        first = fh.readline()
        idx_rows = [l.rstrip("\n").split("\t") for l in fh]
    D["ageband"] = np.digitize(D["age"], AGE_EDGES)
    D["sexcat"] = np.where(D["sex"] == "F", 0, np.where(D["sex"] == "M", 1, 2))
    ld = np.log10(D["n_rows"])
    D["depth_tert"] = np.digitize(ld, np.quantile(ld, [1 / 3, 2 / 3]))  # label-free global tertiles
    D["strata"] = D["ageband"] * 100 + D["sexcat"] * 10 + D["depth_tert"]
    if need_k3:
        k3 = np.load(os.path.join(REPR, "k3_pos11_unique.npy"), mmap_mode="r")
        D["Cc"] = np.asarray(k3[:, CENT_IDX, :].sum(1), dtype=np.float64)
        D["Cf"] = np.asarray(k3[:, FLANK_IDX, :].sum(1), dtype=np.float64)
        D["Cfull"] = D["Cc"] + D["Cf"]
        if need_thin:
            rng = np.random.default_rng(thin_seed)
            ci = D["Cc"].astype(np.int64); tgt = int(ci.sum(1).min())
            D["Cthin"] = np.stack([rng.multivariate_hypergeometric(ci[i], tgt) for i in range(n)]).astype(np.float64)
            D["thin_target"] = tgt
    # simple summaries
    H = np.load(os.path.join(REPR, "junction_length_hist_canonical.npy")).astype(float)
    Hf = H / H.sum(1, keepdims=True)
    D["lenfrac"] = np.column_stack([Hf[:, :10].sum(1)] + [Hf[:, L] for L in range(10, 21)] + [Hf[:, 21:].sum(1)])
    k1 = np.load(os.path.join(REPR, "k1_pos11_unique.npy")).astype(float)
    c1 = k1[:, CENT_IDX, :].sum(1); f1 = k1[:, FLANK_IDX, :].sum(1)
    D["aa1"] = np.column_stack([np.log((c1 + 0.5) / c1.sum(1, keepdims=True)), np.log((f1 + 0.5) / f1.sum(1, keepdims=True))])
    v = np.load(os.path.join(REPR, "v_usage.npz"), allow_pickle=True)
    j = np.load(os.path.join(REPR, "j_usage.npz"), allow_pickle=True)
    V = v["canonical_unique"].astype(float); J = j["canonical_unique"].astype(float)
    D["vfreq"] = V / V.sum(1, keepdims=True); D["jfreq"] = J / J.sum(1, keepdims=True)
    D["vvocab"] = [str(x) for x in v["vocab"]]; D["jvocab"] = [str(x) for x in j["vocab"]]
    k2 = np.load(os.path.join(REPR, "k2_pos11_unique.npy"), mmap_mode="r")
    c2 = np.asarray(k2[:, CENT_IDX, :].sum(1), dtype=float)
    D["k2c"] = np.log((c2 + 0.5) / c2.sum(1, keepdims=True))
    return D


# ---------------- blocks (in-fold preprocessing) ----------------
def _std(X, tr):
    mu = X[tr].mean(0); sd = X[tr].std(0)
    ok = sd > 1e-12
    return (X[:, ok] - mu[ok]) / sd[ok]


class KmerBlock:
    def __init__(self, C, min_med=5.0):
        self.C = C; self.min_med = min_med
        self.L = np.log((C + 0.5) / C.sum(1, keepdims=True))

    def X(self, rows, tr):
        keep = np.median(self.C[rows[tr]], 0) >= self.min_med
        return _std(self.L[np.ix_(rows, np.nonzero(keep)[0])], tr)


class SBlock:
    def __init__(self, D, with_k2=False):
        self.D = D; self.with_k2 = with_k2

    def X(self, rows, tr):
        D = self.D
        vkeep = D["vfreq"][rows[tr]].mean(0) >= 0.001
        jkeep = D["jfreq"][rows[tr]].mean(0) >= 0.001
        parts = [D["lenfrac"][rows], D["aa1"][rows], np.log(D["vfreq"][rows][:, vkeep] + 1e-4),
                 np.log(D["jfreq"][rows][:, jkeep] + 1e-4)]
        if self.with_k2:
            parts.append(D["k2c"][rows])
        return _std(np.column_stack(parts), tr)


def gram_block(block, rows, tr):
    X = block.X(rows, tr)
    return X @ X.T, X.shape[1]


# ---------------- covariate designs ----------------
def make_Z(D, kind, rows, tr):
    n = len(rows)
    cols = [np.ones(n)]
    if kind in ("B0", "B0H"):
        st = SplineTransformer(n_knots=5, degree=3, knots="quantile", extrapolation="linear", include_bias=False)
        a = D["age"][rows][:, None]
        st.fit(a[tr]); cols.append(st.transform(a))
        cols += [(D["sex"][rows] == "F").astype(float), (D["sex"][rows] == "").astype(float),
                 np.log10(D["n_rows"][rows]), np.log10(D["templates"][rows])]
    if kind == "B0H":
        for m in HLA_MARKERS:
            v = D["mk"][m][rows]
            cols += [(v == 1).astype(float), (v == -1).astype(float)]
        cols.append(D["hla_all_empty"][rows].astype(float))
    if kind == "B0len":
        raise ValueError
    Z = np.column_stack([c if c.ndim == 2 else c[:, None] for c in cols])
    return Z


def resid_gram(G, Z, A, tr):
    W = G[:, tr] @ A.T
    core = A @ W[tr]
    Gr = G - W @ Z.T - Z @ W.T + Z @ core @ Z.T
    Gr = 0.5 * (Gr + Gr.T)
    return Gr / (np.trace(Gr[np.ix_(tr, tr)]) / len(tr))


# ---------------- AUC utilities ----------------
def auc_cols(S, Y):
    Rk = rankdata(S, axis=0)
    n1 = Y.sum(0); n0 = Y.shape[0] - n1
    return ((Rk * Y).sum(0) - n1 * (n1 + 1) / 2) / (n1 * n0)


def boot_counts(y, B, seed):
    rng = np.random.default_rng(seed)
    pos = np.nonzero(y == 1)[0]; neg = np.nonzero(y == 0)[0]
    W = np.zeros((B, len(y)))
    for b in range(B):
        W[b] += np.bincount(rng.choice(pos, len(pos)), minlength=len(y))
        W[b] += np.bincount(rng.choice(neg, len(neg)), minlength=len(y))
    return W


def boot_auc(s, y, W):
    o = np.argsort(s, kind="mergesort"); ss = s[o]; yy = y[o]; Wo = W[:, o]
    starts = np.r_[0, np.nonzero(np.diff(ss))[0] + 1]
    Wp = np.add.reduceat(Wo * yy, starts, axis=1); Wn = np.add.reduceat(Wo * (1 - yy), starts, axis=1)
    cumn = np.cumsum(Wn, 1) - Wn
    return (Wp * (cumn + 0.5 * Wn)).sum(1) / (Wp.sum(1) * Wn.sum(1))


def strat_perms(y, strata, P, seed):
    rng = np.random.default_rng(seed)
    out = np.empty((len(y), P))
    groups = [np.nonzero(strata == s)[0] for s in np.unique(strata)]
    for p in range(P):
        yp = y.copy()
        for g in groups:
            yp[g] = y[rng.permutation(g)]
        out[:, p] = yp
    return out


# ---------------- engine ----------------
def run_engine(D, rows, Yall, colsets, models, blocks, folds_by_rep, log=print, logistic_ref=False):
    """rows: global indices; Yall: (len(rows), m_all) outcome columns (col 0 = real);
    colsets: name -> array of global column indices; models: list of dict(name, Z, blocks, cols);
    blocks: name -> block object; folds_by_rep: list (repeats) of list of (tr, te) local index arrays.
    Returns AUC dict name->(R, m_all) (nan where unused), OOF real dict name->(R, n), hyper dict."""
    n = len(rows); R = len(folds_by_rep); m_all = Yall.shape[1]
    AUC = {M["name"]: np.full((R, m_all), np.nan) for M in models}
    OOF = {M["name"]: np.zeros((R, n)) for M in models}
    HYP = {M["name"]: [] for M in models}
    if logistic_ref:
        from sklearn.linear_model import LogisticRegression
        AUC["M0L"] = np.full((R, m_all), np.nan); OOF["M0L"] = np.zeros((R, n))
    zkinds = sorted({M["Z"] for M in models}); bnames = sorted({b for M in models for b in M["blocks"]})
    tfold = []
    for r, folds in enumerate(folds_by_rep):
        preds = {M["name"]: np.zeros((n, len(colsets[M["cols"]]))) for M in models}
        for f, (tr, te) in enumerate(folds):
            t0 = time.time()
            Zs = {k: make_Z(D, k, rows, tr) for k in zkinds}
            As = {k: np.linalg.pinv(Zs[k][tr]) for k in zkinds}
            rk = {k: np.linalg.matrix_rank(Zs[k][tr]) for k in zkinds}
            G = {b: gram_block(blocks[b], rows, tr)[0] for b in bnames}
            Gr = {}
            if logistic_ref:
                from sklearn.linear_model import LogisticRegression
                Zb = Zs["B0"][:, 1:]; mu = Zb[tr].mean(0); sd = Zb[tr].std(0); sd[sd == 0] = 1
                lr = LogisticRegression(C=1e4, max_iter=5000).fit((Zb[tr] - mu) / sd, Yall[tr, 0])
                OOF["M0L"][r, te] = lr.decision_function((Zb[te] - mu) / sd)
            for M in models:
                nm = M["name"]; cols = colsets[M["cols"]]; zk = M["Z"]
                Z = Zs[zk]; A = As[zk]
                Ytr = Yall[np.ix_(tr, cols)]
                beta = A @ Ytr
                pz = Z[te] @ beta
                if not M["blocks"]:
                    preds[nm][te] = pz; continue
                for b in M["blocks"]:
                    if (b, zk) not in Gr:
                        Gr[(b, zk)] = resid_gram(G[b], Z, A, tr)
                ths = [1.0] if len(M["blocks"]) == 1 else THETAS
                r0 = Ytr - Z[tr] @ beta; My2 = (r0 ** 2).sum(0)
                ntr = len(tr)
                best_g = np.full(len(cols), np.inf); best_p = np.zeros((len(te), len(cols)))
                best_h = (None, None)
                for th in ths:
                    if len(M["blocks"]) == 1:
                        Gc = Gr[(M["blocks"][0], zk)]
                    else:
                        Gc = th * Gr[(M["blocks"][0], zk)] + (1 - th) * Gr[(M["blocks"][1], zk)]
                    e, U = np.linalg.eigh(Gc[np.ix_(tr, tr)])
                    keep = e > 1e-9 * e.max(); e = e[keep]; U = U[:, keep]
                    c = U.T @ Ytr; c2 = c ** 2; cs = c2.sum(0)
                    Fm = (LAMS[:, None] / (e[None, :] + LAMS[:, None])) ** 2
                    rss = My2[None, :] - cs[None, :] + Fm @ c2
                    df = rk[zk] + (e[None, :] / (e[None, :] + LAMS[:, None])).sum(1)
                    gcv = ntr * rss / (ntr - df[:, None]) ** 2
                    li = gcv.argmin(0); gb = gcv[li, np.arange(len(cols))]
                    upd = gb < best_g
                    if upd.any():
                        Q = Gc[np.ix_(te, tr)] @ U
                        for l in np.unique(li[upd]):
                            cc = np.nonzero(upd & (li == l))[0]
                            best_p[:, cc] = Q @ (c[:, cc] / (e + LAMS[l])[:, None])
                        best_g[upd] = gb[upd]
                        if upd[0]:
                            best_h = (th, float(LAMS[li[0]]))
                preds[nm][te] = pz + best_p
                HYP[nm].append(best_h)
            tfold.append(time.time() - t0)
            log(f"  rep {r} fold {f} done {tfold[-1]:.1f}s")
        for M in models:
            nm = M["name"]; cols = colsets[M["cols"]]
            AUC[nm][r, cols] = auc_cols(preds[nm], Yall[:, cols])
            OOF[nm][r] = preds[nm][:, 0]
        if logistic_ref:
            AUC["M0L"][r, 0] = auc_cols(OOF["M0L"][r][:, None], Yall[:, [0]])[0]
    return AUC, OOF, HYP, tfold


def make_folds(strat_key, R, seed0, groups=None):
    from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
    out = []
    for r in range(R):
        if groups is None:
            skf = StratifiedKFold(5, shuffle=True, random_state=seed0 + r)
            out.append([(tr, te) for tr, te in skf.split(np.zeros(len(strat_key)), strat_key)])
        else:
            sgk = StratifiedGroupKFold(5, shuffle=True, random_state=seed0 + r)
            out.append([(tr, te) for tr, te in sgk.split(np.zeros(len(strat_key)), strat_key, groups)])
    return out


def global_B0(D, rows=None, extra=None):
    rows = np.arange(D["n"]) if rows is None else rows
    return make_Z(D, "B0", rows, np.arange(len(rows)))


def summarize_pair(AUC, OOF, full, base, y, W, colset_idx=None, one_sided=True):
    """observed mean-over-repeats dAUC, bootstrap CI (paired), permutation p over colset_idx (global cols)."""
    obs_full = np.nanmean(AUC[full][:, 0]); obs_base = np.nanmean(AUC[base][:, 0])
    d_obs = obs_full - obs_base
    bf = np.mean([boot_auc(OOF[full][r], y, W) for r in range(OOF[full].shape[0])], 0)
    bb = np.mean([boot_auc(OOF[base][r], y, W) for r in range(OOF[base].shape[0])], 0)
    d_b = bf - bb
    res = {"auc_full_mean": obs_full, "auc_full_min": float(np.min(AUC[full][:, 0])), "auc_full_max": float(np.max(AUC[full][:, 0])),
           "auc_base_mean": obs_base, "dAUC_mean_over_repeats": d_obs,
           "dAUC_per_repeat_min": float(np.min(AUC[full][:, 0] - AUC[base][:, 0])),
           "dAUC_per_repeat_max": float(np.max(AUC[full][:, 0] - AUC[base][:, 0])),
           "dAUC_boot95": [float(np.percentile(d_b, 2.5)), float(np.percentile(d_b, 97.5))],
           "auc_full_boot95": [float(np.percentile(bf, 2.5)), float(np.percentile(bf, 97.5))]}
    if colset_idx is not None and len(colset_idx):
        nd = np.nanmean(AUC[full][:, colset_idx], 0) - np.nanmean(AUC[base][:, colset_idx], 0)
        res.update({"perm_P": int(len(nd)), "perm_p_one_sided": float((1 + (nd >= d_obs).sum()) / (1 + len(nd))),
                    "null_dAUC_mean": float(nd.mean()), "null_dAUC_q95": float(np.percentile(nd, 95)),
                    "null_dAUC_q99": float(np.percentile(nd, 99))})
    return res


def summarize_single(AUC, OOF, name, y, W, colset_idx=None):
    obs = float(np.nanmean(AUC[name][:, 0]))
    b = np.mean([boot_auc(OOF[name][r], y, W) for r in range(OOF[name].shape[0])], 0)
    res = {"auc_mean": obs, "auc_min": float(np.min(AUC[name][:, 0])), "auc_max": float(np.max(AUC[name][:, 0])),
           "auc_boot95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]}
    if colset_idx is not None and len(colset_idx):
        nd = np.nanmean(AUC[name][:, colset_idx], 0)
        res.update({"perm_P": int(len(nd)), "perm_p_one_sided": float((1 + (nd >= obs).sum()) / (1 + len(nd))),
                    "null_auc_mean": float(nd.mean()), "null_auc_q95": float(np.percentile(nd, 95))})
    return res
