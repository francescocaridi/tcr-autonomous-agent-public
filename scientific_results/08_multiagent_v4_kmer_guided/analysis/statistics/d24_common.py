#!/usr/bin/env python
"""D24 shared helpers (new file; inherited d08/d09/d13/d14 files are imported read-only, never edited).
Stratified carriage Z (identical algebra to d13_scan.py / d13_posthoc2.py), fast vectorised within-stratum permutations,
HLA class II group definitions (no imputation; unknown = own category)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys
sys.path.insert(0, "/workspace/work/statistics")
import numpy as np
from scipy import sparse
import d09_common as d9

WORK = "/workspace/work/statistics"; RES = "/workspace/results/statistics"
THR = (3.0, 3.5)
CELLS = [("all", 3.0), ("all", 3.5), ("rare", 3.0), ("rare", 3.5)]


def load_X():
    """Binary carriage matrix (n x 78,927 scan motifs, float32) exactly as d13_scan.py; rare = global carriers <= 90."""
    PR = np.load(os.path.join(WORK, "d13_prep.npz"))
    scan = PR["scan"]; wc = PR["wc"]
    k4 = np.load(os.path.join(d9.REPR, "k4_pos2_unique.npy"), mmap_mode="r")
    C = np.ascontiguousarray(k4[:, 1, :])
    X = (C[:, scan] > 0).astype(np.float32)
    del C
    assert np.array_equal(X.sum(0).astype(int), wc[scan])
    rare = wc[scan] <= 90
    return X, scan, wc, rare, PR


def hla5(M):
    """DR3/DR4 group: 0 DR3+DR4-, 1 DR3-DR4+, 2 DR3+DR4+, 3 DR3-DR4-, 4 unknown (either marker -1; includes all-HLA-empty rows)."""
    d3 = M["mk"]["DR3_any(DRB1*03)"]; d4 = M["mk"]["DR4_any(DRB1*04)"]
    s = np.full(M["n"], 4)
    k = (d3 != -1) & (d4 != -1)
    s[k & (d3 == 1) & (d4 == 0)] = 0; s[k & (d3 == 0) & (d4 == 1)] = 1
    s[k & (d3 == 1) & (d4 == 1)] = 2; s[k & (d3 == 0) & (d4 == 0)] = 3
    return s


def hla9(M, dq602):
    """HLA5 known groups x DQB1*06:02 carriage (dq602: 1/0/-1). Unknown (HLA5==4 or dq602==-1) = single own category 8."""
    h = hla5(M)
    out = np.where((h == 4) | (dq602 == -1), 8, h * 2 + (dq602 == 1).astype(int))
    return out


def base_strata(M, kind):
    if kind == "A":   # frozen D13 S-A: age band x sex(F/M/MISSING) x global log10 n_rows tertile
        return M["strata"].astype(np.int64)
    if kind == "D":   # D13 PH1b post-hoc: age band x sex x global log10 n_rows decile
        ld = np.log10(M["n_rows"]); dec = np.digitize(ld, np.quantile(ld, np.arange(1, 10) / 10))
        return (M["ageband"] * 1000 + M["sexcat"] * 100 + dec).astype(np.int64)
    raise ValueError(kind)


def strat_EV(strata, y, X):
    """Stratified hypergeometric moments of S_j = sum_i X_ij y_i under within-stratum permutation (as d13_scan.py)."""
    n = len(y)
    us, inv = np.unique(strata, return_inverse=True)
    S = sparse.csr_matrix((np.ones(n, np.float32), (inv, np.arange(n))), shape=(len(us), n))
    ns = np.asarray(S.sum(1)).ravel().astype(float); n1 = S @ y.astype(np.float64); n0 = ns - n1
    m = np.asarray((S @ X)).astype(np.float64)
    E = (n1 / ns) @ m
    Vv = ((np.where(ns > 1, n1 * n0 / (ns ** 2 * np.maximum(ns - 1, 1)), 0.0))[:, None] * m * (ns[:, None] - m)).sum(0)
    sd = np.sqrt(Vv); sd[sd <= 0] = np.inf
    info = {"n_strata": int(len(us)), "n_informative_strata": int(((n1 > 0) & (n0 > 0)).sum()),
            "n_rows_in_informative_strata": int(ns[(n1 > 0) & (n0 > 0)].sum()),
            "sum_n1n0_over_ns_informative_pairs_weight": float((n1 * n0 / ns).sum())}
    return E, sd, info


def zcols(X, Ycols, E, sd):
    Z = ((X.T @ Ycols.astype(np.float32)).astype(np.float64) - E[:, None]) / sd[:, None]
    Z[~np.isfinite(Z)] = 0
    return Z


def fast_strat_perms(y, strata, P, seed):
    """Within-stratum label permutations (vectorised): rows grouped by stratum; random order inside each stratum."""
    rng = np.random.default_rng(seed)
    n = len(y)
    _, sr = np.unique(strata, return_inverse=True)
    base = np.argsort(sr, kind="stable")
    out = np.empty((n, P), np.float32)
    for p in range(P):
        o = np.lexsort((rng.random(n), sr))
        out[base, p] = y[o]
    return out


def tail_counts(Z, rare):
    """Counts of T1D-enriched (Z >= t) motifs for the 4 pre-specified cells; Z (p x m)."""
    out = np.zeros((len(CELLS), Z.shape[1]))
    for k, (sub, t) in enumerate(CELLS):
        Zs = Z if sub == "all" else Z[rare]
        out[k] = (Zs >= t).sum(0)
    return out


def null_tail(X, rare, Yp, E, sd, chunk=250):
    cn = []
    for c0 in range(0, Yp.shape[1], chunk):
        Zp = zcols(X, Yp[:, c0:c0 + chunk], E, sd)
        cn.append(tail_counts(Zp, rare)); del Zp
    return np.hstack(cn)  # (4, P)


def te_stat(obs_counts, null_counts):
    """Standardised tail excess per cell + TE = mean over the 4 cells; also each null replicate's TE (same mu/sd)."""
    mu = null_counts.mean(1); sdv = null_counts.std(1); sdv[sdv <= 0] = np.inf
    e_obs = (obs_counts - mu) / sdv
    e_null = (null_counts - mu[:, None]) / sdv[:, None]
    return e_obs, float(e_obs.mean()), e_null.mean(0), mu, sdv


def pseudo_group(group, base, y, seed):
    """Efficiency-matched pseudo-HLA: permute the HLA group among repertoires sharing the same base stratum AND label.
    Preserves (base stratum, label, group) counts exactly -> identical cell label margins; breaks group-content link."""
    rng = np.random.default_rng(seed)
    key = base * 2 + y.astype(np.int64)
    g = group.copy()
    for k in np.unique(key):
        ii = np.nonzero(key == k)[0]
        g[ii] = group[rng.permutation(ii)]
    return g
