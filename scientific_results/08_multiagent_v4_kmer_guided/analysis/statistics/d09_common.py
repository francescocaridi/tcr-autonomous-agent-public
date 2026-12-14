#!/usr/bin/env python
"""D09 shared module for H3 (sparse central 4-mer motif-carrier burden), cycle 2.

Logic copied/adapted (NOT imported) from cycle-1 d03_common.py / d03_followup.py, with fixes:
  * E1 fix: sex category = F / M / MISSING (any value not in {F, M}, e.g. "EMPTY") -> explicit MISSING indicator.
  * Hrich (50 columns, defined in cycle-1 post-hoc A3) rebuilt from metadata.csv with identical rule.
All learned preprocessing is fit on TRAINING rows of each fold only. Threads limited to 1 (concurrent D08 run).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import csv, time
from collections import Counter
import numpy as np
from scipy import sparse
from scipy.stats import rankdata
from sklearn.preprocessing import SplineTransformer

REPR = "/workspace/work/statistics/d02_repr"
WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
AA = "ACDEFGHIKLMNPQRSTVWY"
HLA_MARKERS = ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQ8(DQB1*03:02)", "DQ2(DQB1*02:01)",
               "DQB1*06:02(protective)", "DR3/DR4_any(both carried)", "DQ2/DQ8(both carried)"]
CHECK_MARKERS = ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQ8(DQB1*03:02)", "DQ2(DQB1*02:01)", "DQB1*06:02(protective)"]
AGE_EDGES = [10, 15, 20, 30, 40]
BAND = (0.02, 0.5)          # in-fold witness-rate band (sparse candidates)
SUPERSET = (0.015, 0.6)     # global label-free superset guaranteeing the in-fold band is contained
M_GRID = (25, 100, 400)
M_PRIMARY = 100
LAMS = 10.0 ** np.linspace(-2, 6, 33)


def kmer_str(code, k=4):
    s = []
    for _ in range(k):
        s.append(AA[code % 20]); code //= 20
    return "".join(reversed(s))


def load_meta():
    M = {}
    with open(os.path.join(WORK, "d02_covariates.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    n = len(rows); M["n"] = n
    assert [int(r["row"]) for r in rows] == list(range(n))
    M["rid"] = np.array([r["repertoire_id"] for r in rows])
    M["y"] = np.array([int(r["label_positive"]) for r in rows], dtype=float)
    M["group"] = np.array([r["study_group"] for r in rows])
    M["sex"] = np.array([r["sex"] for r in rows])
    M["age"] = np.array([float(r["age"]) for r in rows])
    M["hla_all_empty"] = np.array([int(r["hla_all_empty"]) for r in rows])
    M["mk"] = {m: np.array([int(r[m]) for r in rows]) for m in HLA_MARKERS}
    with open(os.path.join(REPR, "qc_per_repertoire.tsv")) as fh:
        q = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["repertoire_id"] for r in q] == list(M["rid"])
    M["n_rows"] = np.array([float(r["n_rows"]) for r in q])
    M["templates"] = np.array([float(r["total_templates"]) for r in q])
    with open(os.path.join(WORK, "d02_relatedness_groups.tsv")) as fh:
        g = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["repertoire_id"] for r in g] == list(M["rid"])
    M["hla_ident_group"] = np.array([int(r["group_hla_identical_component"]) for r in g])
    M["ageband"] = np.digitize(M["age"], AGE_EDGES)
    M["sexcat"] = np.where(M["sex"] == "F", 0, np.where(M["sex"] == "M", 1, 2))  # 2 = MISSING (E1 fix)
    ld = np.log10(M["n_rows"])
    M["depth_tert"] = np.digitize(ld, np.quantile(ld, [1 / 3, 2 / 3]))
    M["strata"] = M["ageband"] * 100 + M["sexcat"] * 10 + M["depth_tert"]
    # Hrich exactly as cycle-1 A3 (d03_followup.py): DRB1/DQA1/DQB1 allele-code dosages with >=10 carriers,
    # tokens NA/9901/empty not decoded, per-locus count of undecodable alleles, all-empty flag.
    with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
        md = list(csv.DictReader(fh))
    assert [m["repertoire_id"] for m in md] == list(M["rid"])
    cols = []; names = []
    for L in ["DRB1", "DQA1", "DQB1"]:
        toks = [m[L].split(";") if m[L] else [] for m in md]
        good = [[t for t in tk if t.isdigit() and t != "9901"] for tk in toks]
        cnt = Counter(a for gg in good for a in set(gg))
        for a, c in sorted(cnt.items()):
            if c >= 10:
                cols.append(np.array([gg.count(a) for gg in good], float)); names.append(f"{L}*{a}")
        cols.append(np.array([2 - len(gg) if tk else 2 for tk, gg in zip(toks, good)], float)); names.append(f"{L}_n_undecodable")
    cols.append(M["hla_all_empty"].astype(float)); names.append("hla_all_empty")
    M["Hrich"] = np.column_stack(cols); M["Hrich_names"] = names
    return M


def load_k4_central(thin=None):
    """Returns sup (global indices of superset 4-mers), CT (psup x n float32 counts), T (n,) central totals.
    thin = (target, seed) -> binomial thinning of every central 4-mer count with p_i = target / T_i (label-free)."""
    k4 = np.load(os.path.join(REPR, "k4_pos2_unique.npy"), mmap_mode="r")
    C = np.ascontiguousarray(k4[:, 1, :])
    if thin is not None:
        tgt, seed = thin
        rng = np.random.default_rng(seed)
        T0 = C.sum(1, dtype=np.int64)
        for i in range(C.shape[0]):
            C[i] = rng.binomial(C[i].astype(np.int64), tgt / T0[i]).astype(np.uint32)
    T = C.sum(1, dtype=np.int64).astype(np.float64)
    w = (C > 0).mean(0)
    return C, T, w


def superset(C, w, lo, hi):
    sup = np.nonzero((w >= lo) & (w <= hi))[0]
    CT = np.ascontiguousarray(C[:, sup].T.astype(np.float32))
    return sup, CT


def make_Z(M, kind, rows, tr):
    n = len(rows)
    cols = [np.ones((n, 1))]
    if kind == "int":
        return cols[0]
    st = SplineTransformer(n_knots=5, degree=3, knots="quantile", extrapolation="linear", include_bias=False)
    a = M["age"][rows][:, None]
    st.fit(a[tr]); cols.append(st.transform(a))
    sx = M["sex"][rows]
    cols += [(sx == "F").astype(float)[:, None], (~np.isin(sx, ["F", "M"])).astype(float)[:, None],
             np.log10(M["n_rows"][rows])[:, None], np.log10(M["templates"][rows])[:, None]]
    if kind in ("B0H", "B0HX"):
        for m in HLA_MARKERS:
            v = M["mk"][m][rows]
            cols += [(v == 1).astype(float)[:, None], (v == -1).astype(float)[:, None]]
        cols.append(M["hla_all_empty"][rows].astype(float)[:, None])
    if kind == "B0HX":
        cols.append(M["Hrich"][rows])
    return np.hstack(cols)


def orth_basis(Zt):
    U, s, _ = np.linalg.svd(Zt, full_matrices=False)
    return U[:, s > 1e-10 * s.max()]


# ---------------- AUC utilities (copied from d03_common) ----------------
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


# ---------------- vectorised OLS evaluation with per-column burden features ----------------
def ols_eval(Z, A, tr, te, Y, Blist):
    """OLS of y on [Z, B_1..B_k] (k in {0,1,2}) fitted on training rows, separately for every column.
    Y: (n,c); Blist: list of (n,c) feature matrices (column j of B belongs to outcome column j).
    Exact OLS via Frisch-Waugh (B residualised on Z with training coefficients). Returns test preds, gammas."""
    beta = A @ Y[tr]
    pred = Z[te] @ beta
    if not Blist:
        return pred, None
    r = Y[tr] - Z[tr] @ beta
    Br = [B - Z @ (A @ B[tr]) for B in Blist]
    if len(Br) == 1:
        g11 = (Br[0][tr] ** 2).sum(0) + 1e-12
        g = (Br[0][tr] * r).sum(0) / g11
        return pred + Br[0][te] * g, (g,)
    b1, b2 = Br[0][tr], Br[1][tr]
    g11 = (b1 ** 2).sum(0); g22 = (b2 ** 2).sum(0); g12 = (b1 * b2).sum(0)
    h1 = (b1 * r).sum(0); h2 = (b2 * r).sum(0)
    det = g11 * g22 - g12 ** 2
    det = np.where(det > 1e-12 * (g11 * g22 + 1e-30), det, np.inf)
    ga = (g22 * h1 - g12 * h2) / det; gb = (g11 * h2 - g12 * h1) / det
    return pred + Br[0][te] * ga + Br[1][te] * gb, (ga, gb)


# ---------------- main burden engine ----------------
def burden_engine(Zfun, XT, CT, logT, Y, pipes, folds, band=BAND, m_grid=M_GRID, m_prim=M_PRIMARY,
                  chunk=260, store_sets=True, log=print, verify=False):
    """Sparse-motif burden pipeline, vectorised over outcome columns.
    Zfun(kind, tr) -> Z (n,q) local design (spline knots fit on tr). XT: (psup,n) float32 log-rates;
    CT: (psup,n) float32 counts; logT (n,) log central total. Y: (n, ncol) outcome columns.
    pipes: list of dict(name, Z, cols). folds: list (repeats) of list of (tr, te) local arrays.
    Per fold & pipeline & column: in-fold band (training witness rate), partial-correlation score of each candidate
    with y given Z (training rows only), top-m enriched / depleted motifs, burden = log((sum counts + 0.5)/T),
    OLS evaluation [Z] vs [Z + burden(s)] on held-out rows."""
    n = Y.shape[0]; R = len(folds); mmax = max(m_grid)
    models = [f"m{m}" for m in m_grid] + [f"enr{m_prim}", f"dep{m_prim}"]
    out = {}
    for P in pipes:
        c = len(P["cols"])
        out[P["name"]] = {"AUC": {k: np.full((R, c), np.nan) for k in ["base"] + models},
                          "OOF_real": {k: np.zeros((R, n)) for k in ["base"] + models},
                          "s_raw": np.zeros((R, n, c), np.float32),
                          "sets": np.zeros((R, len(folds[0]), c, 2, m_prim), np.int32) if store_sets else None,
                          "real_sets400": [], "real_scores400": [], "real_B100": np.zeros((R, len(folds[0]), n, 2)),
                          "band_size": []}
    tfold = []
    for r, fl in enumerate(folds):
        preds = {P["name"]: {k: np.zeros((n, len(P["cols"]))) for k in ["base"] + models} for P in pipes}
        for f, (tr, te) in enumerate(fl):
            t0 = time.time()
            w_tr = (CT[:, tr] > 0).mean(1)
            bidx = np.nonzero((w_tr >= band[0]) & (w_tr <= band[1]))[0]
            Xb = XT[np.ix_(bidx, tr)]  # (pb, ntr) float32
            Xb -= Xb.mean(1, keepdims=True)
            CTb = CT[bidx]
            for P in pipes:
                nm = P["name"]; cols = P["cols"]; c = len(cols); O = out[nm]
                O["band_size"].append(int(len(bidx)))
                Z = Zfun(P["Z"], tr); A = np.linalg.pinv(Z[tr]); Q = orth_basis(Z[tr]).astype(np.float32)
                Rx = Xb - (Xb @ Q) @ Q.T  # residualised on Z (training rows)
                sx = np.sqrt((Rx.astype(np.float64) ** 2).sum(1)); sx[sx < 1e-8] = np.inf
                Ytr = Y[np.ix_(tr, cols)].astype(np.float32)
                Bfeat = {}
                top_all = np.zeros((mmax, c), np.int64); bot_all = np.zeros((mmax, c), np.int64)
                for s0 in range(0, c, chunk):
                    s1 = min(c, s0 + chunk)
                    S = (Rx @ Ytr[:, s0:s1]).astype(np.float64) / sx[:, None]
                    tp = np.argpartition(-S, mmax - 1, axis=0)[:mmax]
                    o = np.argsort(-np.take_along_axis(S, tp, 0), 0, kind="stable"); tp = np.take_along_axis(tp, o, 0)
                    bt = np.argpartition(S, mmax - 1, axis=0)[:mmax]
                    o = np.argsort(np.take_along_axis(S, bt, 0), 0, kind="stable"); bt = np.take_along_axis(bt, o, 0)
                    top_all[:, s0:s1] = tp; bot_all[:, s0:s1] = bt
                    if s0 == 0:
                        O["real_sets400"].append((bidx[tp[:, 0]].astype(np.int32), bidx[bt[:, 0]].astype(np.int32)))
                        O["real_scores400"].append((S[tp[:, 0], 0].astype(np.float32), S[bt[:, 0], 0].astype(np.float32)))
                    del S
                if verify and r == 0 and f == 0:
                    # direct check of the partial-correlation score for a few motifs on column 0
                    yv = Y[tr, cols[0]]; Qd = orth_basis(Z[tr]); ry = yv - Qd @ (Qd.T @ yv)
                    for j in top_all[:3, 0]:
                        xv = XT[bidx[j], tr].astype(np.float64); rx = xv - Qd @ (Qd.T @ xv)
                        sc_direct = rx @ ry / np.sqrt(rx @ rx)
                        sc_eng = float((Rx[j].astype(np.float64) @ yv) / sx[j])
                        assert abs(sc_direct - sc_eng) < 1e-3 * max(1, abs(sc_direct)), (sc_direct, sc_eng)
                    log("  verify: score check passed")
                for direc, idxs in (("enr", top_all), ("dep", bot_all)):
                    for m in m_grid:
                        rr = np.repeat(np.arange(c), m); cc = idxs[:m].T.ravel()
                        Ssp = sparse.csr_matrix((np.ones(len(rr), np.float32), (rr, cc)), shape=(c, len(bidx)))
                        Bc = np.asarray(Ssp @ CTb)  # (c, n) summed counts of selected motifs
                        Bfeat[(direc, m)] = np.log((Bc.T.astype(np.float64) + 0.5)) - logT[:, None]
                if store_sets:
                    O["sets"][r, f, :, 0, :] = bidx[top_all[:m_prim]].T
                    O["sets"][r, f, :, 1, :] = bidx[bot_all[:m_prim]].T
                O["real_B100"][r, f, :, 0] = Bfeat[("enr", m_prim)][:, 0]
                O["real_B100"][r, f, :, 1] = Bfeat[("dep", m_prim)][:, 0]
                Yc = Y[:, cols]
                p, _ = ols_eval(Z, A, tr, te, Yc, []); preds[nm]["base"][te] = p
                for m in m_grid:
                    p, g = ols_eval(Z, A, tr, te, Yc, [Bfeat[("enr", m)], Bfeat[("dep", m)]])
                    preds[nm][f"m{m}"][te] = p
                    if m == m_prim:
                        O["s_raw"][r][te] = (Bfeat[("enr", m)][te] * g[0] + Bfeat[("dep", m)][te] * g[1]).astype(np.float32)
                        if verify and r == 0 and f == 0:
                            Xd = np.column_stack([Z, Bfeat[("enr", m)][:, 0], Bfeat[("dep", m)][:, 0]])
                            bl = np.linalg.lstsq(Xd[tr], Yc[tr, 0], rcond=None)[0]
                            assert np.allclose(Xd[te] @ bl, p[:, 0], atol=1e-6), "OLS check failed"
                            log("  verify: OLS check passed")
                p, _ = ols_eval(Z, A, tr, te, Yc, [Bfeat[("enr", m_prim)]]); preds[nm][f"enr{m_prim}"][te] = p
                p, _ = ols_eval(Z, A, tr, te, Yc, [Bfeat[("dep", m_prim)]]); preds[nm][f"dep{m_prim}"][te] = p
                del Rx, Bfeat
            tfold.append(time.time() - t0)
            log(f"  rep {r} fold {f} band {len(bidx)} {tfold[-1]:.1f}s")
        for P in pipes:
            nm = P["name"]; Yc = Y[:, P["cols"]]
            for k, pr in preds[nm].items():
                out[nm]["AUC"][k][r] = auc_cols(pr, Yc)
                out[nm]["OOF_real"][k][r] = pr[:, 0]
    return out, tfold


# ---------------- kernel ridge with unpenalised Z (single real column; copied/adapted from d03 engine) ----------------
def resid_gram(G, Z, A, tr):
    W = G[:, tr] @ A.T
    core = A @ W[tr]
    Gr = G - W @ Z.T - Z @ W.T + Z @ core @ Z.T
    Gr = 0.5 * (Gr + Gr.T)
    return Gr / (np.trace(Gr[np.ix_(tr, tr)]) / len(tr))


def kr_predict(G, Z, tr, te, y):
    A = np.linalg.pinv(Z[tr]); rk = np.linalg.matrix_rank(Z[tr])
    beta = A @ y[tr]; pz = Z[te] @ beta
    Gc = resid_gram(G, Z, A, tr)
    e, U = np.linalg.eigh(Gc[np.ix_(tr, tr)])
    keep = e > 1e-9 * e.max(); e = e[keep]; U = U[:, keep]
    r0 = y[tr] - Z[tr] @ beta
    cvec = U.T @ y[tr]; c2 = cvec ** 2; ntr = len(tr)
    Fm = (LAMS[:, None] / (e[None, :] + LAMS[:, None])) ** 2
    rss = (r0 ** 2).sum() - c2.sum() + Fm @ c2
    df = rk + (e[None, :] / (e[None, :] + LAMS[:, None])).sum(1)
    gcv = ntr * rss / (ntr - df) ** 2
    l = int(gcv.argmin())
    return pz + Gc[np.ix_(te, tr)] @ U @ (cvec / (e + LAMS[l])), float(LAMS[l])


def kc_gram(Cc, tr, min_med=5.0):
    """Dense central 3-mer block exactly as cycle 1 (log((c+0.5)/total), in-fold median>=5 filter, in-fold std)."""
    L = np.log((Cc + 0.5) / Cc.sum(1, keepdims=True))
    keep = np.median(Cc[tr], 0) >= min_med
    X = L[:, keep]; mu = X[tr].mean(0); sd = X[tr].std(0); ok = sd > 1e-12
    X = (X[:, ok] - mu[ok]) / sd[ok]
    return X @ X.T
