"""Shared loading, representations, covariates, folds and inference utilities for c1x (V4 DS8, D3).

All representations are label-free per-repertoire transforms (dataset-wide label-free pooling thresholds only,
as frozen in /workspace/work/statistics/c1x_plan_FROZEN.md). Learned preprocessing (age-spline knots, scaling,
regularisation strength) is fitted inside training folds in c1x_cv.py.
"""
import csv
import os

import numpy as np
from scipy import stats
from scipy.special import expit

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
CACHE = os.path.join(WORK, "c1x_cache")
C1CACHE = os.path.join(WORK, "c1_cache")
SEED = 20261205
GROUPS4 = ["CTRL", "SDR", "FDR", "T1D"]
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9,
          F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
PSEUDO = 0.5
RARE = 0.0005


def v_family(s):
    if s == "unknown":
        return "unknown"
    if "-or" in s:
        return "orphon"
    if s.startswith("TCRBVA"):
        return "VA"
    core = s[len("TCRBV"):]
    fams = {a.split("-")[0] for a in core.split("/")}
    assert len(fams) == 1
    return "TCRBV" + fams.pop()


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def comp_block(counts, names, prefix, rare_thr=RARE, pool_names=()):
    """Counts -> (fractions, clr, logit, names) with label-free pooling of rare / designated categories."""
    counts = np.asarray(counts, float)
    tot = counts.sum(1, keepdims=True)
    frac = counts / tot
    mean_frac = frac.mean(0)
    pool = np.array([(m < rare_thr) or (n in pool_names) for m, n in zip(mean_frac, names)])
    keep_names = [n for n, pl in zip(names, pool) if not pl]
    C = counts[:, ~pool]
    pooled_label = None
    if pool.any():
        C = np.column_stack([C, counts[:, pool].sum(1)])
        pooled_label = prefix + "pooled(" + "+".join(n for n, pl in zip(names, pool) if pl) + ")"
        keep_names.append(pooled_label)
    Cp = C + PSEUDO
    F = Cp / Cp.sum(1, keepdims=True)
    lg = np.log(F)
    clr = lg - lg.mean(1, keepdims=True)
    logit = np.log(F / (1 - F))
    return dict(frac=C / C.sum(1, keepdims=True), clr=clr, logit=logit, names=keep_names, pooled=pooled_label)


def rcs_basis(x, knots):
    """Harrell restricted cubic spline: linear + (k-2) nonlinear terms."""
    k = len(knots)
    t = knots
    out = [x]
    sc = (t[-1] - t[0]) ** 2
    for j in range(k - 2):
        term = (np.clip(x - t[j], 0, None) ** 3
                - np.clip(x - t[k - 2], 0, None) ** 3 * (t[k - 1] - t[j]) / (t[k - 1] - t[k - 2])
                + np.clip(x - t[k - 1], 0, None) ** 3 * (t[k - 2] - t[j]) / (t[k - 1] - t[k - 2]))
        out.append(term / sc)
    return np.column_stack(out)


def age_knots(a):
    return np.percentile(a, [5, 27.5, 50, 72.5, 95])


def parse_hla(field):
    f = field.strip()
    if f == "":
        return None
    return tuple(None if t == "NA" else int(t) for t in f.split(";"))


def carriage(g, pred):
    if g is None:
        return None
    if any(a is not None and pred(a) for a in g):
        return True
    if all(a is not None for a in g):
        return False
    return None


def AND(x, y):
    if x is True and y is True:
        return True
    if x is False or y is False:
        return False
    return None


HLA_MARKERS = {
    "DQB1_0201": lambda h: carriage(h["DQB1"], lambda a: a == 201),
    "DQB1_0302": lambda h: carriage(h["DQB1"], lambda a: a == 302),
    "DQB1_0602": lambda h: carriage(h["DQB1"], lambda a: a == 602),
    "DRB1_03": lambda h: carriage(h["DRB1"], lambda a: 300 <= a < 400),
    "DRB1_04": lambda h: carriage(h["DRB1"], lambda a: 400 <= a < 500),
    "DRB1_15": lambda h: carriage(h["DRB1"], lambda a: 1500 <= a < 1600),
    "DQA1_03": lambda h: carriage(h["DQA1"], lambda a: 300 <= a < 400),
    "DQA1_05": lambda h: carriage(h["DQA1"], lambda a: 500 <= a < 600),
    "DQ2.5_DQ8": lambda h: AND(carriage(h["DQB1"], lambda a: a == 201), carriage(h["DQB1"], lambda a: a == 302)),
    "DR3_DR4": lambda h: AND(carriage(h["DRB1"], lambda a: 300 <= a < 400),
                             carriage(h["DRB1"], lambda a: 400 <= a < 500)),
}
HIGHRISK = lambda h: carriage(h["DQB1"], lambda a: a in (201, 302))  # noqa: E731


def load_all():
    with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
        meta = list(csv.DictReader(fh))
    summ = read_tsv(os.path.join(RES, "c1_repertoire_summary.tsv"))
    z = np.load(os.path.join(CACHE, "c1x_features_full.npz"))
    ids = [m["repertoire_id"] for m in meta]
    assert ids == [s["repertoire_id"] for s in summ] == list(z["ids"])
    N = len(ids)
    D = dict(meta=meta, ids=ids, N=N)
    D["y"] = np.array([m["label_positive"] == "True" for m in meta]).astype(int)
    D["grp"] = np.array([m["study_group_description"] for m in meta])  # DESCRIPTIVE / SUBSETS ONLY
    D["age"] = np.array([float(m["age"]) for m in meta])
    sex = np.array([m["sex"] for m in meta])
    D["sexF"] = (sex == "F").astype(float)
    D["sexNA"] = (sex == "").astype(float)
    col = lambda name: np.array([float(s[name]) for s in summ])  # noqa: E731
    D["log_nrows"] = np.log10(col("n_rows"))
    D["log_templates"] = np.log10(col("total_templates"))
    D["batch"] = (col("frac_nonproductive_like") > 0.01).astype(float)
    D["covx_extra_raw"] = dict(
        mean_templates=col("mean_templates"), frac_templates_eq1=col("frac_templates_eq1"),
        log10_max_templates=np.log10(col("max_templates")), frac_v_family_only=col("frac_v_family_only"),
        frac_v_slash=col("frac_v_ambiguous_slash"), frac_v_unknown=col("frac_v_unresolved"),
        frac_d_unknown=np.load(os.path.join(C1CACHE, "c1_frac_d_unknown.npy")),
        n_distinct_v=col("n_distinct_v_call"))
    D["junction_len_mean_allrows"] = col("junction_len_mean")

    # ---------------- HLA ----------------
    loci = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
    hla = [{L: parse_hla(m[L]) for L in loci} for m in meta]
    allempty = np.array([all(h[L] is None for L in loci) for h in hla]).astype(float)
    hcols, hnames = [], []
    for name, fn in HLA_MARKERS.items():
        st = [fn(h) for h in hla]
        car = np.array([s is True for s in st], float)
        und = np.array([s is None for s in st], float)
        hcols.append(car)
        hnames.append("HLA_" + name)
        pu = und * (1 - allempty)
        hcols.append(pu)
        hnames.append("HLAundet_" + name)
    hcols.append(allempty)
    hnames.append("HLA_all_empty")
    D["HLA"] = np.column_stack(hcols)
    D["HLA_names"] = hnames
    D["hla_allempty"] = allempty
    hr = [HIGHRISK(h) for h in hla]
    D["highrisk"] = np.array([np.nan if s is None else float(s) for s in hr])
    # class II allele carriage (COVX)
    acol, anames = [], []
    for L in ["DRB1", "DQA1", "DQB1"]:
        toks = sorted({a for h in hla if h[L] is not None for a in h[L] if a is not None})
        for a in toks:
            v = np.array([float(h[L] is not None and a in h[L]) for h in hla])
            if v.sum() >= 20:
                acol.append(v)
                anames.append(f"{L}_{a}")
    D["HLA_alleles"] = np.column_stack(acol)
    D["HLA_allele_names"] = anames

    # ---------------- TCR representations (label-free) ----------------
    len_u = z["len_pl_u"].astype(float)
    n_pl = len_u.sum(1)
    Ls = np.arange(len_u.shape[1])
    mean_len = (len_u * Ls).sum(1) / n_pl
    sd_len = np.sqrt((len_u * (Ls[None, :] - mean_len[:, None]) ** 2).sum(1) / n_pl)
    len_t = z["len_pl_t"].astype(float)
    mean_len_t = (len_t * Ls).sum(1) / len_t.sum(1)
    bins = [len_u[:, :11].sum(1)] + [len_u[:, L] for L in range(11, 20)] + [len_u[:, 20:].sum(1)]
    bnames = ["len_le10"] + [f"len_{L}" for L in range(11, 20)] + ["len_ge20"]
    LEN = comp_block(np.column_stack(bins), bnames, "len_", rare_thr=0)
    # V/J-adjusted mean length
    vfj = z["vfj_len"].astype(float)
    n_fj = vfj.sum(3)
    s_fj = (vfj * Ls).sum(3)
    mu = s_fj.sum(0) / np.maximum(n_fj.sum(0), 1)
    expct = (n_fj * mu[None]).sum((1, 2)) / n_fj.sum((1, 2))
    adj_len = mean_len - expct
    # AA central composition
    aa = list(z["aa"])
    AAc = z["aa_cen_u"].astype(float)
    aaf = AAc / AAc.sum(1, keepdims=True)
    kd = (aaf * np.array([KD[a] for a in aa])).sum(1)
    ix = {a: k for k, a in enumerate(aa)}
    charge = aaf[:, ix["K"]] + aaf[:, ix["R"]] - aaf[:, ix["D"]] - aaf[:, ix["E"]]
    arom = aaf[:, ix["F"]] + aaf[:, ix["W"]] + aaf[:, ix["Y"]]
    AAB = comp_block(AAc, ["aa_" + a for a in aa], "aa_", rare_thr=0)
    # V family
    vvoc = list(z["vvoc"])
    vraw = z["vraw_pl"].astype(float)
    fams = sorted({v_family(s) for s in vvoc} - {"unknown"})
    fam_counts = np.column_stack([vraw[:, [k for k, s in enumerate(vvoc) if v_family(s) == f]].sum(1)
                                  for f in fams])
    VF = comp_block(fam_counts, fams, "Vfam_")
    known = [k for k, s in enumerate(vvoc) if s != "unknown"]
    vg_names = []
    for k in known:
        s = vvoc[k]
        core = s[len("TCRBV"):] if s.startswith("TCRBV") else s
        tag = s + ("_famonly" if ("-" not in core and "/" not in core and s.startswith("TCRBV")
                                  and not s.startswith("TCRBVA")) else "")
        vg_names.append(tag)
    VG = comp_block(vraw[:, known], vg_names, "Vgene_")
    jvoc = list(z["jvoc"])
    JB = comp_block(z["jraw_pl"].astype(float), jvoc, "J_", rare_thr=0, pool_names=("TCRBJ02", "TCRBJ02-02P"))
    D.update(LEN=LEN, AA=AAB, VF=VF, VG=VG, J=JB)
    D["H1_scalar"] = dict(mean_len_pl=mean_len, sd_len_pl=sd_len, mean_len_pl_templw=mean_len_t,
                          mean_len_pl_VJadj=adj_len, kd_hydrophobicity_central=kd,
                          net_charge_central=charge, aromatic_frac_central=arom)
    D["n_pl"] = n_pl
    D["frac_nonpl"] = 1 - n_pl / z["n_rows"]
    D["len_npl_u"] = z["len_npl_u"].astype(float)

    # ---------------- groups for folds ----------------
    pairs = read_tsv(os.path.join(RES, "c1_relatedness_top_pairs.tsv"))[:3]
    gid = np.arange(N)
    pos = {r: k for k, r in enumerate(ids)}
    D["pairs"] = []
    for r in pairs:
        i, j = pos[r["rep_i"]], pos[r["rep_j"]]
        gid[j] = gid[i]
        D["pairs"].append((i, j))
    D["groups"] = gid
    return D


def shared_folds(y, groups, seed=SEED):
    from sklearn.model_selection import StratifiedGroupKFold
    f = np.full(len(y), -1)
    sgk = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    for k, (_, te) in enumerate(sgk.split(np.zeros(len(y)), y, groups)):
        f[te] = k
    assert (f >= 0).all()
    return f


# ---------------- inference utilities ----------------
def ols_hc3(yv, X):
    """OLS with HC3 SEs. X must include intercept. Drops constant non-intercept and all-zero columns."""
    keep = [0] + [k for k in range(1, X.shape[1]) if np.ptp(X[:, k]) > 0]
    X = X[:, keep]
    n = len(yv)
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ X.T @ yv
    e = yv - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    w = e ** 2 / np.clip(1 - h, 1e-8, None) ** 2
    V = XtXi @ (X.T * w) @ X @ XtXi
    se = np.sqrt(np.diag(V))
    rank = np.linalg.matrix_rank(X)
    df = n - rank
    return b, se, df, keep


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return q
    o = np.argsort(pv)
    r = pv[o] * m / np.arange(1, m + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(m)
    out[o] = np.minimum(r, 1)
    q[ok] = out
    return q


def holm(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    m = len(pv)
    o = np.argsort(pv)
    adj = np.maximum.accumulate(pv[o] * (m - np.arange(m)))
    out = np.empty(m)
    out[o] = np.minimum(adj, 1)
    q[ok] = out
    return q


def logit_mle(X, yv, ridge=1e-8, maxit=200):
    """Unpenalised (tiny ridge) logistic MLE by Newton-Raphson. X includes intercept. Returns loglik, beta, conv."""
    keep = [0] + [k for k in range(1, X.shape[1]) if np.ptp(X[:, k]) > 0]
    X = X[:, keep]
    mu_, sd_ = X[:, 1:].mean(0), X[:, 1:].std(0)
    Xs = np.column_stack([X[:, 0], (X[:, 1:] - mu_) / sd_])
    beta = np.zeros(Xs.shape[1])
    conv = False
    for _ in range(maxit):
        pr = expit(Xs @ beta)
        W = pr * (1 - pr)
        g = Xs.T @ (yv - pr) - ridge * beta
        H = (Xs.T * W) @ Xs + ridge * np.eye(len(beta))
        step = np.linalg.solve(H, g)
        beta += step
        if np.max(np.abs(step)) < 1e-9:
            conv = True
            break
    pr = np.clip(expit(Xs @ beta), 1e-12, 1 - 1e-12)
    ll = float(np.sum(yv * np.log(pr) + (1 - yv) * np.log(1 - pr)))
    return ll, beta, conv, np.linalg.matrix_rank(Xs)


def auc(score, yv):
    r = stats.rankdata(score)
    n1 = yv.sum()
    n0 = len(yv) - n1
    return (r[yv == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
