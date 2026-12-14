"""Cycle 2 (H2') shared core: label-free data loading, featurisation, statistics engine.

V3 Continuation 2, Delegation 12 (design). NO label is read in this module except in
load_labels_real(), which is called ONLY by c2_run.py with --labels real.

Design summary (see results/statistics/03_cycle2_design/design_preregistration_cycle2.md):
  universe   : private junctions (incidence 1 over all 100 repertoires, label-free, transductive),
               canonical (C...F/W), standard 20 aa, length >= 11.
  region     : central = junction[4 : len-4]  (fixed, label-free; same rule for C2 flanks).
  features   : position-free k-mers inside the central region, 4 pre-declared representations
               exact3, exact4, red8_4, red8_5 (Murphy-type 8-letter alphabet).
               value = sqrt(#eligible private junctions carrying the feature / #eligible private
               junctions in the repertoire); receptor-level presence (a junction counts once).
  filter     : feature present in >= 10 repertoires (label-free).
  standardise: over all 100 repertoires (label-free) -> d_f = mean_pos - mean_neg of standardised
               feature; |d_f| is a monotone transform of the pooled two-sample t.
  components : per representation, M_g = max_f |d_f| and T_g = sum of the 25 largest d_f^2.
  P4         : single-step minP over the 8 components, whole-pipeline label permutation.
"""
import os
import csv
import gzip
import json
import time
import resource
from collections import Counter

import numpy as np
from scipy import stats as sstats

DATA_DIR = "/workspace/data/benchmark_100"
META = os.path.join(DATA_DIR, "metadata.csv.gz")
NREP = 100
ROWS_PER_REP = 25000
AA = "ACDEFGHIKLMNPQRSTVWY"
AASET_DEL = str.maketrans("", "", AA)
LUT = np.full(256, 255, dtype=np.uint8)
for _i, _c in enumerate(AA):
    LUT[ord(_c)] = _i
# Murphy et al. (2000)-type 8-letter reduced alphabet
RED8_GROUPS = ["LVIMC", "AG", "ST", "P", "FYW", "EDNQ", "KR", "H"]
RED8 = np.zeros(20, dtype=np.int64)
for _g, _grp in enumerate(RED8_GROUPS):
    for _c in _grp:
        RED8[AA.index(_c)] = _g
IDENT = np.arange(20, dtype=np.int64)
REPS = [("exact3", IDENT, 20, 3), ("exact4", IDENT, 20, 4),
        ("red8_4", RED8, 8, 4), ("red8_5", RED8, 8, 5)]
REP_NAMES = [r[0] for r in REPS]
NFLANK = 4
CFLANK = 4
MIN_LEN = 11
MIN_REPS = 10
TOPK = 25
LEN_BINS = [(11, 12), (13, 13), (14, 14), (15, 15), (16, 16), (17, 17), (18, 999)]
N_C2_POS = (NFLANK + CFLANK) * 20
N_C2 = N_C2_POS + len(LEN_BINS)
N_C2_PCS = 5
SIGMA_D = 0.2  # exact permutation SD of d_f for standardised features with n1 = n0 = 50
Z_THRESH = (3.29, 3.89)
COMPONENTS = [f"{n}:{a}" for n in REP_NAMES for a in ("max", "top25")]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def maxrss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def to_py(o):
    if isinstance(o, dict):
        return {str(k): to_py(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_py(v) for v in o]
    if isinstance(o, np.ndarray):
        return to_py(o.tolist())
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


# ----------------------------------------------------------------------------
# Loading (label-free)
# ----------------------------------------------------------------------------
def read_metadata_ids():
    """Repertoire ids and filenames only (no labels)."""
    with gzip.open(META, "rt", encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.reader(fh) if r]
    ci = {c: i for i, c in enumerate(rows[0])}
    return [r[ci["repertoire_id"]] for r in rows[1:]], [r[ci["filename"]] for r in rows[1:]]


def load_labels_real(rep_ids):
    """ONLY code path reading label_positive. Called only by c2_run.py --labels real."""
    with gzip.open(META, "rt", encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.reader(fh) if r]
    ci = {c: i for i, c in enumerate(rows[0])}
    m = {"true": 1, "false": 0}
    lab = {r[ci["repertoire_id"]]: m[r[ci["label_positive"]].strip().lower()] for r in rows[1:]}
    return np.array([lab[r] for r in rep_ids], dtype=np.int64)


def random_labels(seed, n=NREP):
    rng = np.random.default_rng(seed)
    return rng.permutation(np.r_[np.ones(n // 2, dtype=np.int64), np.zeros(n - n // 2, dtype=np.int64)])


def is_eligible(s):
    return (len(s) >= MIN_LEN and s[0] == "C" and s[-1] in "FW" and s.translate(AASET_DEL) == "")


def load_base():
    """Label-free base structures shared by simulation and the real-label run."""
    t0 = time.perf_counter()
    rep_ids, fnames = read_metadata_ids()
    reps = []
    for fn in fnames:
        with gzip.open(os.path.join(DATA_DIR, fn), "rt", encoding="utf-8") as fh:
            lines = fh.read().split("\n")
        assert lines[0].strip() == "junction_aa", fn
        rows = [s.strip() for s in lines[1:] if s.strip()]
        assert len(rows) == ROWS_PER_REP, (fn, len(rows))
        reps.append(sorted(set(rows)))
    inc = Counter()
    for u in reps:
        inc.update(u)
    n_unique = np.array([len(u) for u in reps], dtype=np.int64)
    n_private = np.zeros(NREP, dtype=np.int64)
    priv_elig, shared = [], []
    for r, u in enumerate(reps):
        pe, sh = [], []
        for s in u:
            if inc[s] == 1:
                n_private[r] += 1
                if is_eligible(s):
                    pe.append(s)
            else:
                sh.append(s)
        priv_elig.append(pe)
        shared.append(sh)
    base = {"rep_ids": rep_ids, "fnames": fnames, "inc": inc, "n_unique": n_unique,
            "n_private": n_private, "priv_elig": priv_elig, "shared": shared,
            "n_global_unique": len(inc), "load_s": time.perf_counter() - t0}
    return base


def incidence2_oe(base):
    """Label-free incidence-2 pair sharing log(O/E) with rank-1 degree expectation."""
    holders = {}
    for r, sh in enumerate(base["shared"]):
        for s in sh:
            if base["inc"][s] == 2:
                holders.setdefault(s, []).append(r)
    O = np.zeros((NREP, NREP))
    for s in sorted(holders):
        i, j = holders[s]
        O[i, j] += 1
        O[j, i] += 1
    d = O.sum(1)
    E = np.outer(d, d) / max(d.sum() - 1.0, 1.0)
    return np.log((O + 0.5) / (E + 0.5)), O


# ----------------------------------------------------------------------------
# Featurisation (vectorised, label-free)
# ----------------------------------------------------------------------------
def featurize(strings, rep_idx, want_lensum_feat=False):
    """Count, per repertoire, eligible junctions carrying each central-region feature.

    strings : list of eligible junctions; rep_idx : int array (repertoire of each junction).
    Returns dict with per-representation (NREP x F) int64 counts, 'c2' (NREP x N_C2) counts,
    'nel' (NREP,) junction counts, 'lensum' (NREP,) junction length sums and optionally
    pooled per-feature carrier-length sums.
    """
    rep_idx = np.asarray(rep_idx, dtype=np.int64)
    n = len(strings)
    out = {}
    lens = np.fromiter(map(len, strings), dtype=np.int64, count=n)
    out["nel"] = np.bincount(rep_idx, minlength=NREP).astype(np.int64)
    out["lensum"] = np.bincount(rep_idx, weights=lens, minlength=NREP)
    keys = {name: [] for name in REP_NAMES}
    lkeys = {name: [] for name in REP_NAMES}
    lw = {name: [] for name in REP_NAMES}
    c2keys = []
    lb = np.zeros(n, dtype=np.int64)
    for b, (lo, hi) in enumerate(LEN_BINS):
        lb[(lens >= lo) & (lens <= hi)] = b
    c2keys.append(rep_idx * N_C2 + N_C2_POS + lb)
    for L in np.unique(lens):
        idx = np.where(lens == L)[0]
        buf = "".join([strings[i] for i in idx]).encode("ascii")
        A = LUT[np.frombuffer(buf, dtype=np.uint8)].reshape(len(idx), L).astype(np.int64)
        rr = rep_idx[idx]
        pos_cols = list(range(NFLANK)) + list(range(L - CFLANK, L))
        for p, col in enumerate(pos_cols):
            c2keys.append(rr * N_C2 + p * 20 + A[:, col])
        C = A[:, NFLANK:L - CFLANK]
        Lc = C.shape[1]
        for name, amap, base_, k in REPS:
            if Lc < k:
                continue
            nwin = Lc - k + 1
            codes = np.zeros((len(idx), nwin), dtype=np.int64)
            for j in range(k):
                codes = codes * base_ + amap[C[:, j:j + nwin]]
            codes.sort(axis=1)
            keep = np.ones(codes.shape, dtype=bool)
            keep[:, 1:] = codes[:, 1:] != codes[:, :-1]
            F = base_ ** k
            keys[name].append((rr[:, None] * F + codes)[keep])
            if want_lensum_feat:
                lkeys[name].append(codes[keep])
                lw[name].append(np.full(int(keep.sum()), float(L)))
    for name, amap, base_, k in REPS:
        F = base_ ** k
        kk = np.concatenate(keys[name]) if keys[name] else np.zeros(0, dtype=np.int64)
        out[name] = np.bincount(kk, minlength=NREP * F).reshape(NREP, F).astype(np.int64)
        if want_lensum_feat:
            lk = np.concatenate(lkeys[name]) if lkeys[name] else np.zeros(0, dtype=np.int64)
            ww = np.concatenate(lw[name]) if lw[name] else np.zeros(0)
            out[name + "_lensum_feat"] = np.bincount(lk, weights=ww, minlength=F)
    out["c2"] = np.bincount(np.concatenate(c2keys), minlength=NREP * N_C2).reshape(NREP, N_C2).astype(np.int64)
    return out


def base_features(base):
    strings, ridx = [], []
    for r, pe in enumerate(base["priv_elig"]):
        strings.extend(pe)
        ridx.extend([r] * len(pe))
    return featurize(strings, np.array(ridx, dtype=np.int64), want_lensum_feat=True)


def decode_feature(name, code):
    amap_name = name.startswith("red8")
    k = int(name[-1])
    base_ = 8 if amap_name else 20
    out = []
    for _ in range(k):
        out.append(code % base_)
        code //= base_
    out = out[::-1]
    if amap_name:
        return "".join("[" + RED8_GROUPS[c] + "]" for c in out)
    return "".join(AA[c] for c in out)


# ----------------------------------------------------------------------------
# Label-free preparation (filter, transform, standardise, residualise)
# ----------------------------------------------------------------------------
def standardise(X):
    X = X - X.mean(0)
    sd = X.std(0, ddof=1)
    ok = sd > 1e-10
    return (X[:, ok] / sd[ok]), ok


def prepare(feat, pf):
    """Return dict of label-free standardised matrices for H2', P4-adj, C2 and B0."""
    nel = feat["nel"].astype(float)
    P = {"keep": {}, "X": {}, "Xadj": {}}
    for name in REP_NAMES:
        Cn = feat[name]
        keep = np.where((Cn > 0).sum(0) >= MIN_REPS)[0]
        X = np.sqrt(Cn[:, keep] / nel[:, None])
        Xs, ok = standardise(X)
        P["keep"][name] = keep[ok]
        P["X"][name] = Xs.astype(np.float32)
    c2 = feat["c2"] / nel[:, None]
    X2, ok2 = standardise(c2)
    P["c2_cols"] = np.where(ok2)[0]
    P["X2"] = X2.astype(np.float32)
    # label-free covariates for P4-adj
    U, S, Vt = np.linalg.svd(X2 - X2.mean(0), full_matrices=False)
    pcs = U[:, :N_C2_PCS] * S[:N_C2_PCS]
    meanlen = feat["lensum"] / nel
    Z = np.column_stack([np.ones(NREP), pf, meanlen, pcs])
    P["Z"] = Z
    Q, _ = np.linalg.qr(Z)
    for name in REP_NAMES:
        X = P["X"][name].astype(np.float64)
        R = X - Q @ (Q.T @ X)
        Rs, ok = standardise(R)
        P["Xadj"][name] = Rs.astype(np.float32)
    pfs, _ = standardise(pf[:, None].astype(float))
    P["pf_std"] = pfs.astype(np.float32)
    return P


def weights_from_labels(Y):
    Y = np.atleast_2d(Y).astype(np.float64)
    n1 = Y.sum(1, keepdims=True)
    n0 = Y.shape[1] - n1
    return (Y / n1 - (1.0 - Y) / n0).astype(np.float32)


# ----------------------------------------------------------------------------
# Statistics engine (label-dependent part; vectorised over label vectors)
# ----------------------------------------------------------------------------
def comp_stats(W, Xd):
    """8 components: per representation max|d| and sum of top-25 d^2."""
    out = np.empty((W.shape[0], 2 * len(REP_NAMES)))
    for g, name in enumerate(REP_NAMES):
        D = W @ Xd[name]
        D2 = np.square(D, out=D)
        out[:, 2 * g] = np.sqrt(D2.max(1))
        kk = min(TOPK, D2.shape[1])
        out[:, 2 * g + 1] = np.partition(D2, D2.shape[1] - kk, axis=1)[:, -kk:].sum(1)
    return out


def c2_stats(W, X2):
    D = W @ X2
    return np.column_stack([np.abs(D).max(1), np.square(D).mean(1)])


def b0_stat(W, pf_std):
    return np.abs(W @ pf_std).ravel()


def all_stats(W, P):
    return {"P4": comp_stats(W, P["X"]), "P4adj": comp_stats(W, P["Xadj"]),
            "C2": c2_stats(W, P["X2"]), "B0": b0_stat(W, P["pf_std"])}


# ----------------------------------------------------------------------------
# Permutation inference helpers
# ----------------------------------------------------------------------------
def col_pvals_upper(M):
    """Per-row, per-column upper-tail permutation p using all rows as reference (row 0 = observed)."""
    M = np.atleast_2d(M)
    if M.ndim == 1:
        M = M[:, None]
    Bp1 = M.shape[0]
    P = np.empty_like(M, dtype=float)
    for k in range(M.shape[1]):
        srt = np.sort(M[:, k])
        tol = 1e-9 * max(1.0, float(np.abs(srt).max()))
        P[:, k] = (Bp1 - np.searchsorted(srt, M[:, k] - tol, side="left")) / Bp1
    return P


def minp_test(M):
    """Single-step minP over columns; row 0 observed, rows 1.. permutations.
    Returns omnibus p, raw per-component p, single-step adjusted per-component p."""
    M = np.asarray(M, float)
    if M.ndim == 1:
        M = M[:, None]
    P = col_pvals_upper(M)
    minp = P.min(1)
    p_omni = float(np.mean(minp <= minp[0] + 1e-12))
    adj = np.array([np.mean(minp <= P[0, k] + 1e-12) for k in range(M.shape[1])])
    return p_omni, P[0], adj


def mc_ci(p, B, level=0.95):
    """Two-sided Clopper-Pearson interval for a permutation p = (c+1)/(B+1)."""
    c = int(round(p * (B + 1) - 1))
    c = max(0, min(B, c))
    lo = sstats.beta.ppf((1 - level) / 2, c, B - c + 1) if c > 0 else 0.0
    hi = sstats.beta.ppf(1 - (1 - level) / 2, c + 1, B - c) if c < B else 1.0
    return [float(lo), float(hi)]


def holm(pvals):
    p = np.asarray(pvals, float)
    order = np.argsort(p, kind="mergesort")
    adj = np.zeros_like(p)
    running = 0.0
    m = len(p)
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * p[i])
        adj[i] = min(1.0, running)
    return adj


def binom_se(k, n):
    p = k / n
    return float(np.sqrt(p * (1 - p) / n))
