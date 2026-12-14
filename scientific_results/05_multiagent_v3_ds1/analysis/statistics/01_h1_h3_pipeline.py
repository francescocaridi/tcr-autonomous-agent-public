#!/usr/bin/env python
"""
01_h1_h3_pipeline.py -- V3 Cycle 1 pre-registered pipeline (statistics role).

Design document: /workspace/results/statistics/01_design/design_preregistration.md

Hypotheses
  H1  (primary)   label-differential incidence of exact junction_aa sequences.
      P1  out-of-fold AUC of a training-fold-selected, |logOR|-weighted,
          two-directional burden score (alpha_sel = 0.05; repeated stratified
          5-fold CV x 10; whole-pipeline label permutation).
      P2  truncated-product statistic TPM = sum of -log p over sequences with
          two-sided Fisher p <= 0.05 on all 100 repertoires (label permutation;
          dependence absorbed by permutation). K-counts are secondary.
  H3  (companion) label alignment of pairwise rare sharing (incidence 2-5).
      P3  T = mean(within-class pair log O/E) - mean(between-class pair log O/E),
          degree-corrected (label-free quasi-independence fit); node-label permutation.
  H4  (secondary sentinel) low-dimensional composition shift; shrinkage-LDA OOF AUC.

Modes
  --mode timing    random labels ONLY; times one CV repeat, one permutation
                   replicate and a few permutations; extrapolates the total cost.
  --mode simulate  random labels ONLY + implanted synthetic features: power /
                   detectable-effect orientation and positive control.
  --mode run --labels random|real
                   full execution with B permutations. '--labels real' is the only
                   code path that reads label_positive, and must only be used after
                   the design has been frozen (later delegation).

All label-informed steps (feature selection, thresholds, weights, standardisation,
LDA) are fitted inside training folds. Nothing is tuned on outcomes: alpha
variants are parallel pre-declared configurations whose multiplicity is handled
with Westfall-Young minP over the same permutation draws.
"""
import os

# honour the ~2-CPU feasibility target (set before numpy import)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")

import argparse
import csv
import gzip
import json
import platform
import resource
import sys
import time

import numpy as np
import scipy
import sklearn
from scipy import sparse, stats
from sklearn.covariance import ledoit_wolf
from sklearn.model_selection import StratifiedKFold

DATA_DIR = "/workspace/data/benchmark_100"
META = os.path.join(DATA_DIR, "metadata.csv.gz")
WORK_DIR = "/workspace/work/statistics/01_pipeline"
DESIGN_DIR = "/workspace/results/statistics/01_design"
REAL_RUN_DIR = "/workspace/results/statistics/02_cycle1_primary"

# ----------------------------------------------------------------------------
# Pre-registered configuration (frozen in design_preregistration.md)
# ----------------------------------------------------------------------------
CFG = {
    "master_seed": 20261127,
    "cv_folds": 5,
    "cv_repeats": 10,
    "cv_seed_base": 202611270,          # repeat r -> StratifiedKFold(random_state=base + r)
    "perm_seed": 202611271,
    "n_perm": 1999,
    "random_label_seed": 202611279,     # timing / random-label runs only
    "sim_seed": 202611273,
    "boot_seed": 202611274,
    "n_boot": 2000,
    "partner_seed": 202611275,
    "alpha_sel_grid": [0.005, 0.01, 0.05, 0.10],
    "alpha_sel_primary": 0.05,
    "alpha_assoc_grid": [0.001, 0.01, 0.05],
    "alpha_assoc_primary": 0.01,          # reference level for K-count decompositions (secondary)
    "assoc_primary": "TPM_tau0.05",       # P2 primary statistic
    "train_inc_strata": [[4, 10], [11, 40], [41, 80]],
    "assoc_inc_strata": [[6, 10], [11, 50], [51, 100]],
    "h3_strata": {"2": [2, 2], "3-5": [3, 5], "2-5": [2, 5], "6-10": [6, 10],
                  "11-50": [11, 50], ">50": [51, 100]},
    "h3_primary": "2-5",
    "h3_pseudocount": 1.0,
    "partner_oe_threshold": 2.0,
    "partner_repeats": 10,
    "partner_n_perm": 99,
    "stability_threshold": 0.5,
    "h1_universe_min_full_incidence": 3,
    "fdr_grid": np.logspace(-8, np.log10(0.05), 41).tolist(),
    "fwer_alpha": 0.05,
    "checkpoint_every": 100,
}

# Primary (index 0) frozen after the label-free power simulation (design doc section 6/8).
H1_VARIANTS = [
    {"name": "a0.05_weighted_logOR_primary", "alpha": 0.05, "weighted": True},
    {"name": "a0.01_weighted_logOR", "alpha": 0.01, "weighted": True},
    {"name": "a0.10_weighted_logOR", "alpha": 0.10, "weighted": True},
    {"name": "a0.05_unweighted", "alpha": 0.05},
    {"name": "a0.005_unweighted", "alpha": 0.005},
    {"name": "a0.01_unweighted", "alpha": 0.01},
    {"name": "a0.10_unweighted", "alpha": 0.10},
    {"name": "a0.05_weighted_canonical_only", "alpha": 0.05, "weighted": True, "canonical": True},
    {"name": "a0.05_weighted_traininc_4-10", "alpha": 0.05, "weighted": True, "tinc": (4, 10)},
    {"name": "a0.05_weighted_traininc_11-40", "alpha": 0.05, "weighted": True, "tinc": (11, 40)},
    {"name": "a0.05_weighted_traininc_41-80", "alpha": 0.05, "weighted": True, "tinc": (41, 80)},
    {"name": "a0.05_weighted_posdir_only", "alpha": 0.05, "weighted": True, "direction": "pos"},
    {"name": "a0.05_weighted_negdir_only", "alpha": 0.05, "weighted": True, "direction": "neg"},
]
H4_VARIANTS = ["all29_primary", "length8", "centralAA20", "publicness5"]
AA = "ACDEFGHIKLMNPQRSTVWY"
LEN_BINS = [(0, 11), (12, 12), (13, 13), (14, 14), (15, 15), (16, 16), (17, 17), (18, 999)]
PUB_STRATA = [(2, 2), (3, 5), (6, 10), (11, 50), (51, 100)]
EPS = 1e-9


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


def maxrss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ----------------------------------------------------------------------------
# Data loading (label-free)
# ----------------------------------------------------------------------------
def h4_features(seqs):
    L = np.fromiter((len(s) for s in seqs), dtype=np.int64, count=len(seqs))
    lenf = [float(np.mean((L >= lo) & (L <= hi))) for lo, hi in LEN_BINS]
    central = "".join(s[4:-4] for s in seqs if len(s) >= 10)
    cnt = np.bincount(np.frombuffer(central.encode("ascii"), dtype=np.uint8), minlength=128)
    aa = np.array([cnt[ord(c)] for c in AA], dtype=float)
    aa /= aa.sum()
    nonc = float(np.mean([not (s[0] == "C" and s[-1] in "FW") for s in seqs]))
    return np.r_[lenf, aa, nonc]


def load_data():
    t0 = time.perf_counter()
    with gzip.open(META, "rt", encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.reader(fh) if r]
    hdr = rows[0]
    ci = {c: i for i, c in enumerate(hdr)}
    rep_ids = [r[ci["repertoire_id"]] for r in rows[1:]]
    fnames = [r[ci["filename"]] for r in rows[1:]]
    seq_index = {}
    rep_cols, feats = [], []
    for fn in fnames:
        with gzip.open(os.path.join(DATA_DIR, fn), "rt", encoding="utf-8") as fh:
            lines = fh.read().split("\n")
        assert lines[0].strip() == "junction_aa", fn
        uniq = list(set(s for s in lines[1:] if s))
        cols = np.fromiter((seq_index.setdefault(s, len(seq_index)) for s in uniq),
                           dtype=np.int64, count=len(uniq))
        rep_cols.append(np.sort(cols))
        feats.append(h4_features(uniq))
    n = len(rep_ids)
    indptr = np.zeros(n + 1, dtype=np.int64)
    indptr[1:] = np.cumsum([len(c) for c in rep_cols])
    A = sparse.csr_matrix((np.ones(indptr[-1], dtype=np.float32), np.concatenate(rep_cols), indptr),
                          shape=(n, len(seq_index)))
    inc = np.asarray(A.sum(axis=0)).ravel().astype(np.int64)
    # label-free repertoire 'publicness' profile (fraction of a repertoire's unique
    # sequences in each full-data incidence stratum; transductive but label-free)
    nuniq = np.asarray(A.sum(axis=1)).ravel()
    pub = np.column_stack([np.asarray(A[:, np.where((inc >= lo) & (inc <= hi))[0]].sum(axis=1)).ravel() / nuniq
                           for lo, hi in PUB_STRATA])
    feats = np.hstack([np.array(feats), pub])
    univ = np.where(inc >= CFG["h1_universe_min_full_incidence"])[0]
    keys = list(seq_index.keys())
    univ_seqs = np.array([keys[j] for j in univ], dtype=object)
    del keys, seq_index
    Xu = A[:, univ].toarray().astype(np.float32)
    canon = np.array([s[0] == "C" and s[-1] in "FW" for s in univ_seqs], dtype=bool)
    lens = np.array([len(s) for s in univ_seqs], dtype=np.int64)
    data = {"rep_ids": rep_ids, "fnames": fnames, "A": A, "inc": inc, "univ": univ,
            "univ_seqs": univ_seqs, "Xu": Xu, "inc_u": inc[univ], "canon": canon, "lens_u": lens,
            "F": feats, "load_s": time.perf_counter() - t0}
    return data


def load_labels_real(rep_ids):
    """ONLY code path that reads label_positive. Called only with --mode run --labels real."""
    with gzip.open(META, "rt", encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.reader(fh) if r]
    ci = {c: i for i, c in enumerate(rows[0])}
    m = {"true": 1, "1": 1, "false": 0, "0": 0}
    lab = {r[ci["repertoire_id"]]: m[r[ci["label_positive"]].strip().lower()] for r in rows[1:]}
    return np.array([lab[r] for r in rep_ids], dtype=np.int64)


def random_labels(seed, n=100):
    rng = np.random.default_rng(seed)
    return rng.permutation(np.r_[np.ones(n // 2, dtype=np.int64), np.zeros(n - n // 2, dtype=np.int64)])


# ----------------------------------------------------------------------------
# H3: label-free pair matrices
# ----------------------------------------------------------------------------
def fit_quasi_independence(O, iters=20000, tol=1e-13):
    d = O.sum(axis=1)
    t = d / np.sqrt(d.sum())
    for _ in range(iters):
        s = t.sum() - t
        t_new = np.sqrt(t * (d / s))
        if np.max(np.abs(t_new - t)) < tol * np.max(t):
            t = t_new
            break
        t = t_new
    E = np.outer(t, t)
    np.fill_diagonal(E, 0.0)
    return E


def pair_residual(O, pc):
    E = fit_quasi_independence(O)
    R = np.log((O + pc) / (E + pc))
    np.fill_diagonal(R, 0.0)
    return E, R


def build_h3(data):
    Acsc = data["A"].tocsc()
    inc = data["inc"]
    out = {}
    for name, (lo, hi) in CFG["h3_strata"].items():
        cols = np.where((inc >= lo) & (inc <= hi))[0]
        As = Acsc[:, cols]
        O = (As @ As.T).toarray().astype(np.float64)
        np.fill_diagonal(O, 0.0)
        E, R = pair_residual(O, CFG["h3_pseudocount"])
        out[name] = {"O": O, "E": E, "R": R, "n_seq": int(len(cols))}
    O2, E2 = out["2"]["O"], out["2"]["E"]
    oe2 = np.divide(O2, E2, out=np.zeros_like(O2), where=E2 > 0)
    strong = oe2 > CFG["partner_oe_threshold"]
    np.fill_diagonal(strong, False)
    return out, oe2, strong


def _T(Rm, Mm, Z):
    """T = mean within-class pair value - mean between-class pair value, for rows of Z (+-1)."""
    S = Rm.sum() / 2.0
    Np = Mm.sum() / 2.0
    q = ((Z @ Rm) * Z).sum(1) / 2.0
    m = ((Z @ Mm) * Z).sum(1) / 2.0
    return (S + q) / (Np + m) - (S - q) / (Np - m)


def auc_rows_Y(S, Y):
    """Row-wise AUC = P(score_pos > score_neg) with ties 1/2; Y rows are 0/1."""
    r = stats.rankdata(S, axis=1)
    n1 = Y.sum(1)
    n0 = Y.shape[1] - n1
    return ((r * Y).sum(1) - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def h3_block(Y, h3, strong):
    """All H3 statistics for every row (labelling) of Y (k x 100, 0/1)."""
    n = Y.shape[1]
    Z = 2.0 * Y - 1.0
    off = 1.0 - np.eye(n)
    res = {}
    for name in CFG["h3_strata"]:
        res[f"T_{name}"] = _T(h3[name]["R"], off, Z)
    Rp = h3[CFG["h3_primary"]]["R"]
    ms = strong.astype(float)
    mw = off * (1.0 - ms)
    res["T_primary_excl_strong_pairs"] = _T(Rp * mw, mw, Z)
    res["T_primary_strong_pairs_only"] = _T(Rp * ms, ms, Z)
    Yf = Y.astype(float)
    s = (Yf @ Rp) / (Yf @ off) - ((1 - Yf) @ Rp) / ((1 - Yf) @ off)
    res["LOO_partner_label_auc_primary"] = auc_rows_Y(s, Y)
    return res


def h3_decomposition(y, h3, strong):
    n = len(y)
    off = 1.0 - np.eye(n)
    u = y.astype(float)
    v = 1 - u
    out = {}
    for name in CFG["h3_strata"]:
        R = h3[name]["R"]
        O, E = h3[name]["O"], h3[name]["E"]
        pp = (u @ R @ u) / (u @ off @ u)
        nn = (v @ R @ v) / (v @ off @ v)
        pn = (u @ R @ v) / (u @ off @ v)
        ratio_w = ((u @ O @ u + v @ O @ v) / (u @ E @ u + v @ E @ v))
        ratio_b = (u @ O @ v) / (u @ E @ v)
        out[name] = {"mean_logOE_PP": pp, "mean_logOE_NN": nn, "mean_logOE_PN": pn,
                     "aggregate_OE_within": ratio_w, "aggregate_OE_between": ratio_b,
                     "n_sequences": h3[name]["n_seq"]}
    Rp = h3[CFG["h3_primary"]]["R"]
    s = (u @ Rp) / (u @ off) - (v @ Rp) / (v @ off)
    out["LOO_partner_label_score_primary"] = s
    return out


# ----------------------------------------------------------------------------
# H1 machinery
# ----------------------------------------------------------------------------
class Ctx:
    def __init__(self, Xu, canon, variants):
        self.Xu = Xu
        self.canon = canon
        self.variants = variants
        self.alphas = sorted(set(v["alpha"] for v in variants))
        self.iprim = 0
        assert variants[0]["name"].endswith("primary")
        self._tabs = {}
        self._kmin = {}

    def kmin(self, n1, n0, alpha=None):
        """Smallest training incidence at which either one-sided p can be <= alpha."""
        alpha = max(self.alphas) if alpha is None else alpha
        key = (int(n1), int(n0), alpha)
        if key not in self._kmin:
            k1 = min_selectable_train_incidence(self, n1, n0, alpha)
            k0 = min_selectable_train_incidence(self, n0, n1, alpha)
            ks = [k for k in (k1, k0) if k is not None]
            self._kmin[key] = min(ks) if ks else n1 + n0 + 1
        return self._kmin[key]

    def ptab(self, n1, n0):
        key = (int(n1), int(n0))
        if key not in self._tabs:
            M = n1 + n0
            a = np.arange(n1 + 1)[:, None]
            b = np.arange(n0 + 1)[None, :]
            k = a + b
            ppos = stats.hypergeom.sf(a - 1, M, n1, k)
            pneg = stats.hypergeom.sf(b - 1, M, n0, k)
            self._tabs[key] = (np.clip(ppos, 0, 1), np.clip(pneg, 0, 1))
        return self._tabs[key]


def min_selectable_train_incidence(ctx, n1, n0, alpha):
    ppos, _ = ctx.ptab(n1, n0)
    for k in range(1, n1 + n0 + 1):
        if k <= n1 and ppos[k, 0] <= alpha * (1 + EPS):
            return k
    return None


def make_folds(y, r):
    skf = StratifiedKFold(n_splits=CFG["cv_folds"], shuffle=True, random_state=CFG["cv_seed_base"] + r)
    return list(skf.split(np.zeros(len(y)), y))


def build_W(pp, pn, a, b, t, n1, n0, ctx, canon, want_counts=False):
    U = len(pp)
    V = len(ctx.variants)
    W = np.zeros((U, V), dtype=np.float32)
    sel = {al: (pp <= al * (1 + EPS), pn <= al * (1 + EPS)) for al in ctx.alphas}
    lor = None
    counts = np.zeros((V, 2), dtype=np.int64) if want_counts else None
    for v, spec in enumerate(ctx.variants):
        sp, sn = sel[spec["alpha"]]
        if spec.get("canonical"):
            sp = sp & canon
            sn = sn & canon
        if spec.get("tinc"):
            lo, hi = spec["tinc"]
            m = (t >= lo) & (t <= hi)
            sp = sp & m
            sn = sn & m
        if spec.get("weighted"):
            if lor is None:
                lor = np.abs(np.log((a + 0.5) * (n0 - b + 0.5) / ((b + 0.5) * (n1 - a + 0.5)))).astype(np.float32)
            wp = np.where(sp, lor, 0).astype(np.float32)
            wn = np.where(sn, lor, 0).astype(np.float32)
        else:
            wp = sp.astype(np.float32)
            wn = sn.astype(np.float32)
        d = spec.get("direction", "both")
        col = np.zeros(U, dtype=np.float32)
        if d in ("both", "pos"):
            s = wp.sum()
            if s > 0:
                col += wp / s
        if d in ("both", "neg"):
            s = wn.sum()
            if s > 0:
                col -= wn / s
        W[:, v] = col
        if want_counts:
            counts[v] = (int(sp.sum()), int(sn.sum()))
    pa = CFG["alpha_sel_primary"]
    return W, sel[pa][0], sel[pa][1], counts


def h1_full(y, ctx, R, keep=False, shortcut=True):
    Xu = ctx.Xu
    n, U = Xu.shape
    V = len(ctx.variants)
    aucs = np.zeros((R, V))
    foldauc = np.zeros(R)
    selp = np.zeros(U, dtype=np.int32)
    seln = np.zeros(U, dtype=np.int32)
    oof_all = np.zeros((R, V, n)) if keep else None
    counts_all = [] if keep else None
    yf = y.astype(np.float32)
    for r in range(R):
        folds = make_folds(y, r)
        oof = np.zeros((V, n))
        fa = []
        for tr, te in folds:
            trm = np.zeros(n, dtype=np.float32)
            trm[tr] = 1.0
            n1 = int(y[tr].sum())
            n0 = len(tr) - n1
            t_all = trm @ Xu
            # exact shortcut: only features whose training incidence can reach the
            # largest alpha in the grid for this (n1, n0) can ever be selected
            cols = np.where(t_all >= (ctx.kmin(n1, n0) if shortcut else 0))[0]
            a = ((yf * trm) @ Xu)[cols]
            t = t_all[cols]
            b = t - a
            ppt, pnt = ctx.ptab(n1, n0)
            ai = a.astype(np.int64)
            bi = b.astype(np.int64)
            W, sp, sn, cnt = build_W(ppt[ai, bi], pnt[ai, bi], a, b, t, n1, n0, ctx, ctx.canon[cols],
                                     want_counts=keep)
            S = Xu[te][:, cols] @ W
            oof[:, te] = S.T
            selp[cols] += sp
            seln[cols] += sn
            fa.append(auc_rows_Y(S[:, ctx.iprim][None, :], y[te][None, :])[0])
            if keep:
                counts_all.append(cnt)
        aucs[r] = auc_rows_Y(oof, np.broadcast_to(y, oof.shape))
        foldauc[r] = np.mean(fa)
        if keep:
            oof_all[r] = oof
    nfit = R * CFG["cv_folds"]
    out = {"aucs": aucs, "stat": aucs.mean(0), "foldauc_mean": foldauc.mean(),
           "selfreq_pos": selp / nfit, "selfreq_neg": seln / nfit,
           "n_stable_pos": int((selp / nfit >= CFG["stability_threshold"] - EPS).sum()),
           "n_stable_neg": int((seln / nfit >= CFG["stability_threshold"] - EPS).sum())}
    if keep:
        out["oof"] = oof_all
        out["sel_counts"] = np.array(counts_all)
    return out


def h1_partner(y, ctx, strong, R, rng=None, shortcut=True):
    """Partner-removal sensitivity at the primary alpha.

    For each test repertoire i, training = fold training set minus i's strong
    sharing partners (label-free incidence-2 O/E > threshold). Control (if rng
    given): remove the same number of randomly chosen non-partner training
    repertoires instead."""
    Xu_full = ctx.Xu
    n, U = Xu_full.shape
    alpha = CFG["alpha_sel_primary"]
    yf = y.astype(np.float32)
    aucp = np.zeros(R)
    aucr = np.zeros(R) if rng is not None else None
    n_removed = []
    # exact shortcut: removal only lowers training counts, so a feature whose
    # fold-training incidence is below the smallest incidence selectable for any
    # (n1, n0) actually produced by this fold's removal sets can never be selected
    kmins = []

    def score_i(i, Rm, a_f, t_f, n1f, n0f, Xs):
        if len(Rm):
            XR = Xs[Rm]
            a = a_f - yf[Rm] @ XR
            t = t_f - XR.sum(0)
            k1 = int(y[Rm].sum())
            n1 = n1f - k1
            n0 = n0f - (len(Rm) - k1)
        else:
            a, t, n1, n0 = a_f, t_f, n1f, n0f
        b = t - a
        ppt, pnt = ctx.ptab(n1, n0)
        ai = a.astype(np.int64)
        bi = b.astype(np.int64)
        sp = ppt[ai, bi] <= alpha * (1 + EPS)
        sn = pnt[ai, bi] <= alpha * (1 + EPS)
        x = Xs[i]
        # same score as the primary variant: |logOR|-weighted two-directional burden
        lor = np.abs(np.log((a + 0.5) * (n0 - b + 0.5) / ((b + 0.5) * (n1 - a + 0.5))))
        s = 0.0
        if sp.any():
            s += (x[sp] * lor[sp]).sum() / lor[sp].sum()
        if sn.any():
            s -= (x[sn] * lor[sn]).sum() / lor[sn].sum()
        return s

    for r in range(R):
        folds = make_folds(y, r)
        sp_s = np.zeros(n)
        sr_s = np.zeros(n)
        for tr, te in folds:
            trm = np.zeros(n, dtype=np.float32)
            trm[tr] = 1.0
            n1f = int(y[tr].sum())
            n0f = len(tr) - n1f
            rem_p, rem_q = {}, {}
            for i in te:
                P = tr[strong[i, tr]]
                rem_p[i] = P
                n_removed.append(len(P))
                if rng is not None:
                    pool = np.setdiff1d(tr, P)
                    rem_q[i] = rng.choice(pool, size=len(P), replace=False)
            sizes = set()
            for Rm in list(rem_p.values()) + list(rem_q.values()):
                k1 = int(y[Rm].sum())
                sizes.add((n1f - k1, n0f - (len(Rm) - k1)))
            kmin = min(ctx.kmin(a_, b_, alpha) for a_, b_ in sizes) if shortcut else 0
            kmins.append(kmin)
            t_full = trm @ Xu_full
            Xs = Xu_full[:, t_full >= kmin]
            a_f = (yf * trm) @ Xs
            t_f = trm @ Xs
            for i in te:
                sp_s[i] = score_i(i, rem_p[i], a_f, t_f, n1f, n0f, Xs)
                if rng is not None:
                    sr_s[i] = score_i(i, rem_q[i], a_f, t_f, n1f, n0f, Xs)
        aucp[r] = auc_rows_Y(sp_s[None, :], y[None, :])[0]
        if rng is not None:
            aucr[r] = auc_rows_Y(sr_s[None, :], y[None, :])[0]
    return {"auc_partner_removed": aucp, "auc_random_removed": aucr,
            "n_removed_mean": float(np.mean(n_removed)), "n_removed_min": int(np.min(n_removed)),
            "n_removed_max": int(np.max(n_removed)), "kmin_shortcut": [int(min(kmins)), int(max(kmins))]}


def h1b_block(Y, ctx, inc_u, chunk=200):
    """P2 and variants for rows of Y (k x 100, 0/1): full-data two-sided Fisher counts."""
    Xu = ctx.Xu
    n = Xu.shape[0]
    n1 = int(Y[0].sum())
    ppt, pnt = ctx.ptab(n1, n - n1)
    grid = np.array(CFG["fdr_grid"])
    names = [f"K_a{a}" for a in CFG["alpha_assoc_grid"]]
    pa = CFG["alpha_assoc_primary"]
    names += [f"K_a{pa}_inc{lo}-{hi}" for lo, hi in CFG["assoc_inc_strata"]]
    names += [f"K_a{pa}_posdir", f"K_a{pa}_negdir"]
    out = {nm: np.zeros(Y.shape[0], dtype=np.int64) for nm in names}
    out["TPM_tau0.05"] = np.zeros(Y.shape[0], dtype=np.float64)
    fdr_counts = np.zeros((Y.shape[0], len(grid)), dtype=np.int64)
    for s in range(0, Y.shape[0], chunk):
        Yc = Y[s:s + chunk].astype(np.float32)
        a = (Yc @ Xu).astype(np.int64)
        b = inc_u[None, :] - a
        pp = ppt[a, b]
        pn = pnt[a, b]
        p2 = np.minimum(1.0, 2.0 * np.minimum(pp, pn))
        for al in CFG["alpha_assoc_grid"]:
            out[f"K_a{al}"][s:s + chunk] = (p2 <= al * (1 + EPS)).sum(1)
        hit = p2 <= pa * (1 + EPS)
        for lo, hi in CFG["assoc_inc_strata"]:
            m = (inc_u >= lo) & (inc_u <= hi)
            out[f"K_a{pa}_inc{lo}-{hi}"][s:s + chunk] = (hit & m[None, :]).sum(1)
        out[f"K_a{pa}_posdir"][s:s + chunk] = (hit & (pp < pn)).sum(1)
        out[f"K_a{pa}_negdir"][s:s + chunk] = (hit & (pn < pp)).sum(1)
        # truncated product statistic (Zaykin et al. 2002): sum of -log p over p <= 0.05
        out["TPM_tau0.05"][s:s + chunk] = np.where(p2 <= 0.05 * (1 + EPS), -np.log(np.maximum(p2, 1e-300)), 0.0).sum(1)
        idx = np.searchsorted(grid, p2, side="left")   # p2 <= grid[j]  <=> idx <= j
        for row in range(idx.shape[0]):
            bc = np.bincount(idx[row], minlength=len(grid) + 1)[:len(grid)]
            fdr_counts[s + row] = np.cumsum(bc)
    return out, fdr_counts


# ----------------------------------------------------------------------------
# H4: shrinkage LDA on per-repertoire composition summaries
# ----------------------------------------------------------------------------
H4_COLS = {"all29_primary": np.arange(29), "length8": np.arange(8), "centralAA20": np.arange(8, 28),
           "publicness5": np.arange(29, 34)}


def lw_cov(Xc):
    """Ledoit-Wolf shrunk covariance of already-centred data (same estimator as
    sklearn.covariance.ledoit_wolf(assume_centered=True); verified at start-up)."""
    n, p = Xc.shape
    S = Xc.T @ Xc / n
    mu = np.trace(S) / p
    I = np.eye(p)
    d2 = ((S - mu * I) ** 2).sum()
    x2 = (Xc ** 2).sum(1)
    b2 = ((x2 ** 2).sum() - n * (S ** 2).sum()) / n ** 2
    b2 = min(b2, d2)
    sh = 0.0 if b2 == 0 else b2 / d2
    return (1.0 - sh) * S + sh * mu * I, sh


def lda_scores(Ftr, ytr, Fte):
    mu = Ftr.mean(0)
    sd = Ftr.std(0)
    sd[sd == 0] = 1.0
    Ztr = (Ftr - mu) / sd
    Zte = (Fte - mu) / sd
    m1 = Ztr[ytr == 1].mean(0)
    m0 = Ztr[ytr == 0].mean(0)
    Xc = np.vstack([Ztr[ytr == 1] - m1, Ztr[ytr == 0] - m0])
    S, _ = lw_cov(Xc)
    w = np.linalg.solve(S, m1 - m0)
    return Zte @ w


def check_lw_against_sklearn(F, seed=1):
    rng = np.random.default_rng(seed)
    Xc = F[rng.permutation(len(F))[:80]]
    Xc = (Xc - Xc.mean(0)) / Xc.std(0)
    Xc = Xc - Xc.mean(0)
    S1, s1 = lw_cov(Xc)
    S2, s2 = ledoit_wolf(Xc, assume_centered=True)
    return float(np.max(np.abs(S1 - S2))), float(s1), float(s2)


def h4_full(y, F, R, keep=False):
    n = len(y)
    aucs = np.zeros((R, len(H4_VARIANTS)))
    oof_all = np.zeros((R, len(H4_VARIANTS), n)) if keep else None
    for r in range(R):
        oof = np.zeros((len(H4_VARIANTS), n))
        for tr, te in make_folds(y, r):
            for v, nm in enumerate(H4_VARIANTS):
                c = H4_COLS[nm]
                oof[v, te] = lda_scores(F[tr][:, c], y[tr], F[te][:, c])
        aucs[r] = auc_rows_Y(oof, np.broadcast_to(y, oof.shape))
        if keep:
            oof_all[r] = oof
    out = {"aucs": aucs, "stat": aucs.mean(0)}
    if keep:
        out["oof"] = oof_all
    return out


# ----------------------------------------------------------------------------
# Inference helpers
# ----------------------------------------------------------------------------
def p_upper(obs, null):
    return (1.0 + np.sum(null >= obs - 1e-12)) / (len(null) + 1.0)


def p_lower(obs, null):
    return (1.0 + np.sum(null <= obs + 1e-12)) / (len(null) + 1.0)


def p_two(obs, null):
    return min(1.0, 2.0 * min(p_upper(obs, null), p_lower(obs, null)))


def _col_p(C, two_sided):
    """Per-column permutation p-values for every row of C (row 0 = observed)."""
    Bp1 = C.shape[0]
    P = np.zeros_like(C, dtype=float)
    for v in range(C.shape[1]):
        srt = np.sort(C[:, v])
        ge = Bp1 - np.searchsorted(srt, C[:, v] - 1e-12, side="left")
        if two_sided:
            le = np.searchsorted(srt, C[:, v] + 1e-12, side="right")
            P[:, v] = np.minimum(1.0, 2.0 * np.minimum(ge, le) / Bp1)
        else:
            P[:, v] = ge / Bp1
    return P


def minp_adjust(obs, null, two_sided=False):
    """Westfall-Young single-step minP adjusted p-values over variants (columns)."""
    C = np.vstack([obs[None, :], null])
    P = _col_p(C, two_sided)
    minp = P.min(axis=1)
    return np.array([np.mean(minp <= P[0, v] + 1e-12) for v in range(C.shape[1])]), P[0]


def mc_ci(p, B, level=0.95):
    """Clopper-Pearson interval for the Monte-Carlo permutation p (count c = p*(B+1)-1 of B)."""
    c = int(round(p * (B + 1) - 1))
    lo = stats.beta.ppf((1 - level) / 2, c, B - c + 1) if c > 0 else 0.0
    hi = stats.beta.ppf(1 - (1 - level) / 2, c + 1, B - c) if c < B else 1.0
    return [float(lo), float(hi)]


def holm(pvals):
    p = np.asarray(pvals, float)
    order = np.argsort(p)
    adj = np.zeros_like(p)
    m = len(p)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * p[i])
        adj[i] = min(1.0, running)
    return adj


def null_summary(null):
    null = np.asarray(null, float)
    return {"mean": null.mean(), "sd": null.std(ddof=1) if len(null) > 1 else None,
            "q50": np.quantile(null, 0.5), "q95": np.quantile(null, 0.95),
            "q98.33": np.quantile(null, 1 - 0.05 / 3), "q99": np.quantile(null, 0.99),
            "q2.5": np.quantile(null, 0.025), "max": null.max(), "min": null.min(), "n": len(null)}


def boot_auc_ci(oof_prim, y, n_boot, seed):
    """Stratified repertoire bootstrap of OOF scores (no refitting); per draw the
    AUC is averaged over CV repeats. Captures test-sampling variability only."""
    rng = np.random.default_rng(seed)
    pos = np.where(y == 1)[0]
    neg = np.where(y == 0)[0]
    idx = np.hstack([rng.choice(pos, (n_boot, len(pos))), rng.choice(neg, (n_boot, len(neg)))])
    Yb = y[idx]
    vals = np.zeros(n_boot)
    for r in range(oof_prim.shape[0]):
        vals += auc_rows_Y(oof_prim[r][idx], Yb)
    vals /= oof_prim.shape[0]
    return np.quantile(vals, [0.025, 0.975]), vals


# ----------------------------------------------------------------------------
# Full run
# ----------------------------------------------------------------------------
def run(data, h3pack, y, label_mode, B, B_partner, out_dir, write_candidates):
    h3, oe2, strong = h3pack
    os.makedirs(out_dir, exist_ok=True)
    R = CFG["cv_repeats"]
    ctx = Ctx(data["Xu"], data["canon"], H1_VARIANTS)
    T = {}
    # exactness of the universe shortcut: features with full incidence < min
    # universe incidence can never be selected in any training set used here
    max_rm = int(strong.sum(1).max())
    mins = {"main_40_40_max_alpha": ctx.kmin(40, 40),
            "partner_worst_case_primary_alpha": min(
                ctx.kmin(n1, n0, CFG["alpha_sel_primary"])
                for n1 in range(40 - max_rm, 41) for n0 in range(40 - max_rm, 41)),
            "max_partners_removed": max_rm}
    assert min(mins["main_40_40_max_alpha"], mins["partner_worst_case_primary_alpha"]) \
        > CFG["h1_universe_min_full_incidence"] - 1, mins

    # ---------------- observed ----------------
    t0 = time.perf_counter()
    obs_h1 = h1_full(y, ctx, R, keep=True)
    T["observed_h1_all_repeats_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    h1_full(y, ctx, 1)
    T["one_cv_repeat_h1_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    obs_h4 = h4_full(y, data["F"], R, keep=True)
    T["observed_h4_all_repeats_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    obs_partner = h1_partner(y, ctx, strong, CFG["partner_repeats"],
                             rng=np.random.default_rng(CFG["partner_seed"]))
    T["observed_partner_all_repeats_s"] = time.perf_counter() - t0
    log(f"observed done: H1 {T['observed_h1_all_repeats_s']:.2f}s, H4 {T['observed_h4_all_repeats_s']:.2f}s, "
        f"partner {T['observed_partner_all_repeats_s']:.2f}s")

    # ---------------- permutations ----------------
    prng = np.random.default_rng(CFG["perm_seed"])
    perms = np.array([prng.permutation(y) for _ in range(B)], dtype=np.int64)
    V = len(H1_VARIANTS)
    null_h1 = np.full((B, V), np.nan)
    null_h1_fold = np.full(B, np.nan)
    null_stab = np.full((B, 2), np.nan)
    null_h4 = np.full((B, len(H4_VARIANTS)), np.nan)
    null_partner = np.full(B_partner, np.nan)
    t_perm = []
    t_part = []
    ck = os.path.join(WORK_DIR, f"checkpoint_{label_mode}.npz")
    for b in range(B):
        t0 = time.perf_counter()
        hb = h1_full(perms[b], ctx, R)
        null_h1[b] = hb["stat"]
        null_h1_fold[b] = hb["foldauc_mean"]
        null_stab[b] = (hb["n_stable_pos"], hb["n_stable_neg"])
        null_h4[b] = h4_full(perms[b], data["F"], R)["stat"]
        t_perm.append(time.perf_counter() - t0)
        if (b + 1) % CFG["checkpoint_every"] == 0 or b + 1 == B:
            np.savez_compressed(ck, n_done=b + 1, B=B, null_h1=null_h1, null_h4=null_h4,
                                null_stab=null_stab, status="incomplete" if b + 1 < B else "complete")
            log(f"perm {b + 1}/{B}: mean {np.mean(t_perm):.3f}s/perm (H1+H4)")
    T["perm_replicate_h1_h4_s"] = {"mean": float(np.mean(t_perm)), "min": float(np.min(t_perm)),
                                   "max": float(np.max(t_perm)), "n": len(t_perm)}

    # vectorised blocks: H1-B and H3 on observed + all permutations
    t0 = time.perf_counter()
    Yall = np.vstack([y[None, :], perms])
    h1b, fdrc = h1b_block(Yall, ctx, data["inc_u"])
    T["h1b_vectorised_all_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    h3s = h3_block(Yall, h3, strong)
    T["h3_vectorised_all_s"] = time.perf_counter() - t0

    # ---------------- inference ----------------
    res = {"label_mode": label_mode, "B": B, "B_partner": B_partner, "cfg": CFG,
           "h1_variants": H1_VARIANTS, "universe_exactness_min_selectable_train_incidence": mins,
           "n_universe_features": int(data["Xu"].shape[1])}
    # P1
    p1_obs = obs_h1["stat"][0]
    P1 = p_upper(p1_obs, null_h1[:, 0])
    adj_h1, raw_h1 = minp_adjust(obs_h1["stat"], null_h1, two_sided=False)
    ci, _ = boot_auc_ci(obs_h1["oof"][:, 0, :], y, CFG["n_boot"], CFG["boot_seed"])
    res["H1_pred"] = {
        "primary_statistic": "mean over CV repeats of pooled OOF AUC, alpha_sel=0.05 |logOR|-weighted two-directional burden",
        "observed_mean_auc": p1_obs,
        "per_repeat_auc": obs_h1["aucs"][:, 0], "repeat_sd": obs_h1["aucs"][:, 0].std(ddof=1),
        "repeat_min": obs_h1["aucs"][:, 0].min(), "repeat_max": obs_h1["aucs"][:, 0].max(),
        "bootstrap95_test_sampling_only": ci,
        "null": null_summary(null_h1[:, 0]), "null_centered_auc": p1_obs - np.mean(null_h1[:, 0]),
        "p_perm_upper": P1,
        "p_perm_lower_diagnostic_only": p_lower(p1_obs, null_h1[:, 0]),
        "per_fold_mean_auc_observed": obs_h1["foldauc_mean"], "per_fold_mean_auc_null": null_summary(null_h1_fold),
        "per_fold_mean_auc_p": p_upper(obs_h1["foldauc_mean"], null_h1_fold),
        "variants": {v["name"]: {"observed": obs_h1["stat"][i], "p_raw": raw_h1[i], "p_minP_adj": adj_h1[i],
                                 "null_mean": np.mean(null_h1[:, i]), "null_q95": np.quantile(null_h1[:, i], 0.95),
                                 "mean_n_selected_pos_neg_per_fold": obs_h1["sel_counts"][:, i, :].mean(0)}
                     for i, v in enumerate(H1_VARIANTS)},
        "stability": {"n_stable_pos_obs": obs_h1["n_stable_pos"], "n_stable_neg_obs": obs_h1["n_stable_neg"],
                      "null_pos": null_summary(null_stab[:, 0]), "null_neg": null_summary(null_stab[:, 1]),
                      "p_total_upper": p_upper(obs_h1["n_stable_pos"] + obs_h1["n_stable_neg"],
                                               null_stab.sum(1))},
    }
    # P2
    pa = CFG["alpha_assoc_primary"]
    k_names = list(h1b.keys())
    Kobs = np.array([h1b[k][0] for k in k_names], float)
    Knull = np.array([h1b[k][1:] for k in k_names], float).T
    adj_k, raw_k = minp_adjust(Kobs, Knull, two_sided=False)
    p2key = CFG["assoc_primary"]
    P2 = p_upper(h1b[p2key][0], h1b[p2key][1:])
    grid = np.array(CFG["fdr_grid"])
    fdr_hat = fdrc[1:].mean(0) / np.maximum(fdrc[0], 1)
    res["H1_assoc"] = {
        "primary_statistic": "TPM = sum of -log(two-sided Fisher p) over sequences with p <= 0.05 (all 100 repertoires)",
        "observed": h1b[p2key][0], "null": null_summary(h1b[p2key][1:]),
        "excess_over_null_mean": h1b[p2key][0] - np.mean(h1b[p2key][1:]),
        "p_perm_upper": P2,
        "variants": {k: {"observed": Kobs[i], "p_raw": raw_k[i], "p_minP_adj": adj_k[i],
                         "null_mean": Knull[:, i].mean(), "null_q95": np.quantile(Knull[:, i], 0.95)}
                     for i, k in enumerate(k_names)},
        "perm_fdr_curve": {"threshold": grid, "observed_count": fdrc[0], "null_mean_count": fdrc[1:].mean(0),
                           "fdr_hat": fdr_hat},
    }
    # P3
    h3_names = list(h3s.keys())
    Hobs = np.array([h3s[k][0] for k in h3_names])
    Hnull = np.array([h3s[k][1:] for k in h3_names]).T
    adj_h3, raw_h3 = minp_adjust(Hobs, Hnull, two_sided=True)
    prim = f"T_{CFG['h3_primary']}"
    P3 = p_two(h3s[prim][0], h3s[prim][1:])
    res["H3"] = {
        "primary_statistic": "T = mean within-class pair log((O+1)/(E+1)) - mean between-class, incidence 2-5",
        "observed": h3s[prim][0], "null": null_summary(h3s[prim][1:]), "p_perm_two_sided": P3,
        "variants": {k: {"observed": Hobs[i], "p_raw_two_sided": raw_h3[i], "p_minP_adj": adj_h3[i],
                         "null_mean": Hnull[:, i].mean(), "null_sd": Hnull[:, i].std(ddof=1)}
                     for i, k in enumerate(h3_names)},
        "decomposition": {k: v for k, v in h3_decomposition(y, h3, strong).items()
                          if k != "LOO_partner_label_score_primary"},
    }
    # Holm over the primary family
    pf = [P1, P2, P3]
    # secondary multiplicity view exploiting the joint permutation distribution
    Pu = _col_p(np.column_stack([np.r_[p1_obs, null_h1[:, 0]], h1b[p2key].astype(float)]), two_sided=False)
    Pt = _col_p(h3s[prim][:, None], two_sided=True)
    Pj = np.column_stack([Pu, Pt])
    mp = Pj.min(axis=1)
    minp_adj = [float(np.mean(mp <= Pj[0, j] + 1e-12)) for j in range(3)]
    res["primary_family"] = {"tests": ["P1_H1_pred_auc_weighted_a0.05", "P2_H1_assoc_TPM_tau0.05", "P3_H3_T_2-5"],
                             "p_raw": pf, "p_holm": holm(pf),
                             "p_minP_single_step_joint_secondary": minp_adj,
                             "monte_carlo_min_p": 1.0 / (B + 1),
                             "p_monte_carlo_ci95_clopper_pearson": [mc_ci(p, B) for p in pf],
                             "null_correlations": np.corrcoef(np.vstack([null_h1[:, 0], h1b[p2key][1:],
                                                                         h3s[prim][1:]])).tolist()}
    # H4 (secondary)
    adj_h4, raw_h4 = minp_adjust(obs_h4["stat"], null_h4, two_sided=False)
    res["H4"] = {"primary_statistic": "mean OOF AUC, shrinkage LDA on 29 composition features",
                 "variants": {nm: {"observed": obs_h4["stat"][i], "repeat_sd": obs_h4["aucs"][:, i].std(ddof=1),
                                   "p_raw": raw_h4[i], "p_minP_adj": adj_h4[i],
                                   "null_mean": null_h4[:, i].mean(), "null_q95": np.quantile(null_h4[:, i], 0.95)}
                              for i, nm in enumerate(H4_VARIANTS)}}
    # Partner sensitivity (secondary, descriptive)
    res["H1_partner_sensitivity"] = {
        "auc_partner_removed_mean": obs_partner["auc_partner_removed"].mean(),
        "auc_partner_removed_per_repeat": obs_partner["auc_partner_removed"],
        "auc_random_removed_mean": obs_partner["auc_random_removed"].mean(),
        "auc_random_removed_per_repeat": obs_partner["auc_random_removed"],
        "delta_partner_minus_random": obs_partner["auc_partner_removed"].mean() - obs_partner["auc_random_removed"].mean(),
        "n_removed": {k: obs_partner[k] for k in ("n_removed_mean", "n_removed_min", "n_removed_max")},
        "null_partner_removed": "PENDING (secondary loop runs after primary results are written)",
    }
    res["status"] = "primary complete; partner-null pending"
    res["timing_s"] = T
    res["max_rss_mb"] = maxrss_mb()

    # ---------------- outputs (primary results first: recoverable checkpoint) ----------------
    def save_nulls(null_partner):
        np.savez_compressed(os.path.join(out_dir, "null_distributions.npz"), perms=perms, null_h1=null_h1,
                            null_h1_fold=null_h1_fold, null_stab=null_stab, null_h4=null_h4,
                            null_partner=null_partner, h1b_names=np.array(k_names),
                            Kall=np.array([h1b[k] for k in k_names]),
                            h3_names=np.array(h3_names), H3all=np.array([h3s[k] for k in h3_names]), fdr_counts=fdrc)

    def save_json():
        with open(os.path.join(out_dir, "results.json"), "w") as fh:
            json.dump(to_py(res), fh, indent=1)

    save_nulls(np.full(0, np.nan))
    dec = h3_decomposition(y, h3, strong)
    np.savez_compressed(os.path.join(out_dir, "oof_scores.npz"), rep_ids=np.array(data["rep_ids"]),
                        h1_oof=obs_h1["oof"], h4_oof=obs_h4["oof"],
                        h3_loo_score=dec["LOO_partner_label_score_primary"],
                        h1_variant_names=np.array([v["name"] for v in H1_VARIANTS]))
    if write_candidates:
        res["candidates_file"] = write_candidate_table(data, y, obs_h1, strong, oe2, fdr_hat, grid, out_dir,
                                                       label_mode)
    save_json()
    log("primary results written; starting secondary partner-removal null")

    # ---------------- secondary: partner-removal null (first B_partner permutations) ----------------
    null_partner = np.full(B_partner, np.nan)
    t_part = []
    for b in range(B_partner):
        t0 = time.perf_counter()
        null_partner[b] = h1_partner(perms[b], ctx, strong, CFG["partner_repeats"])["auc_partner_removed"].mean()
        t_part.append(time.perf_counter() - t0)
        if (b + 1) % 50 == 0 or b + 1 == B_partner:
            log(f"partner perm {b + 1}/{B_partner}: {np.mean(t_part):.3f}s/perm")
    T["perm_replicate_partner_s"] = ({"mean": float(np.mean(t_part)), "n": len(t_part)} if t_part else None)
    ps = res["H1_partner_sensitivity"]
    ps["null_partner_removed"] = null_summary(null_partner) if B_partner > 1 else None
    ps["p_partner_removed_upper"] = (p_upper(obs_partner["auc_partner_removed"].mean(), null_partner)
                                     if B_partner > 0 else None)
    res["status"] = "complete"
    res["timing_s"] = T
    res["max_rss_mb"] = maxrss_mb()
    save_nulls(null_partner)
    save_json()
    return res


def write_candidate_table(data, y, obs_h1, strong, oe2, fdr_hat, grid, out_dir, label_mode):
    Xu = data["Xu"]
    thr = CFG["stability_threshold"] - EPS
    fp, fn = obs_h1["selfreq_pos"], obs_h1["selfreq_neg"]
    idx = np.where((fp >= thr) | (fn >= thr))[0]
    a = (y.astype(np.float32) @ Xu[:, idx]).astype(int)
    k = data["inc_u"][idx]
    b = k - a
    ctx = Ctx(Xu, data["canon"], H1_VARIANTS)
    ppt, pnt = ctx.ptab(int(y.sum()), len(y) - int(y.sum()))
    p2 = np.minimum(1.0, 2.0 * np.minimum(ppt[a, b], pnt[a, b]))
    rows = []
    iu = np.triu_indices(len(y), 1)
    bg_strong = strong[iu].mean()
    for j, col in enumerate(idx):
        holders = np.where(Xu[:, col] > 0)[0]
        sub = strong[np.ix_(holders, holders)]
        npairs = len(holders) * (len(holders) - 1) / 2
        sfrac = (sub.sum() / 2) / npairs if npairs else float("nan")
        gi = int(np.searchsorted(grid, p2[j], side="left"))
        fdr = float(fdr_hat[gi]) if gi < len(grid) else float("nan")
        direction = "pos_enriched" if fp[col] >= fn[col] else "neg_enriched"
        rows.append((data["univ_seqs"][col], direction, max(fp[col], fn[col]), a[j], b[j], k[j], p2[j], fdr,
                     data["lens_u"][col], bool(data["canon"][col]), sfrac))
    rows.sort(key=lambda r: (-r[2], r[6]))
    fname = os.path.join(out_dir, f"candidates_{label_mode}_labels.tsv")
    with open(fname, "w") as fh:
        fh.write("# EXPLORATORY candidate hypotheses; selection-biased; not validated. "
                 f"label_mode={label_mode}; background strong-pair fraction={bg_strong:.4f}\n")
        fh.write("junction_aa\tdirection\tselection_freq\tn_pos\tn_neg\tincidence\tfisher_p2_full_descriptive\t"
                 "perm_fdr_hat_at_grid\tlength\tcanonical\tholder_strong_pair_frac\n")
        for r in rows:
            fh.write("\t".join(str(x) if not isinstance(x, float) else f"{x:.4g}" for x in r) + "\n")
    return fname


# ----------------------------------------------------------------------------
# Simulation (random labels + implanted synthetic features)
# ----------------------------------------------------------------------------
SIM_SCENARIOS = [
    # name, M (number of witness sequences), p1 (presence prob. in signal class), p0 (other class)
    ("exclusive_intermediate", 10, 0.16, 0.0),
    ("exclusive_intermediate", 30, 0.16, 0.0),
    ("exclusive_intermediate", 100, 0.16, 0.0),
    ("enriched_public", 10, 0.5, 0.3),
    ("enriched_public", 30, 0.5, 0.3),
    ("enriched_public", 100, 0.5, 0.3),
    ("rare_exclusive", 300, 0.04, 0.0),
    ("rare_exclusive", 1000, 0.04, 0.0),
    ("rare_exclusive", 3000, 0.04, 0.0),
    ("ubiquitous_shift", 30, 0.85, 0.65),
    ("ubiquitous_shift", 100, 0.85, 0.65),
    ("bidirectional_exclusive", 60, 0.16, 0.0),   # half enriched in each class
]


def simulate(data, h3pack, n_null, n_rep, R_sim, out_path):
    h3, oe2, strong = h3pack
    rng = np.random.default_rng(CFG["sim_seed"])
    ctx = Ctx(data["Xu"], data["canon"], H1_VARIANTS)
    prim = CFG["h3_primary"]
    lo, hi = CFG["h3_strata"][prim]
    O_base = h3[prim]["O"]
    pa = CFG["alpha_assoc_primary"]
    t0 = time.perf_counter()
    # null reference (no implant; random labelings)
    Ynull = np.array([rng.permutation(np.r_[np.ones(50, int), np.zeros(50, int)]) for _ in range(n_null)])
    null_h1 = np.array([h1_full(Ynull[i], ctx, R_sim)["stat"] for i in range(n_null)])
    kb, _ = h1b_block(Ynull, ctx, data["inc_u"])
    null_K = kb[f"K_a{pa}"]
    null_TPM = kb["TPM_tau0.05"]
    null_K05 = kb["K_a0.05"]
    null_T = h3_block(Ynull, h3, strong)[f"T_{prim}"]
    t_null = time.perf_counter() - t0
    log(f"simulation null ({n_null}) done in {t_null:.1f}s")
    crit = {"h1": np.quantile(null_h1, 1 - 0.05 / 3, axis=0), "K": np.quantile(null_K, 1 - 0.05 / 3),
            "TPM": np.quantile(null_TPM, 1 - 0.05 / 3), "K05": np.quantile(null_K05, 1 - 0.05 / 3),
            "T_abs": np.quantile(np.abs(null_T - null_T.mean()), 1 - 0.05 / 3)}
    out = {"n_null": n_null, "n_rep": n_rep, "R_sim": R_sim, "critical_level": "alpha=0.05/3 (Holm worst case)",
           "null_h1_mean": null_h1.mean(0), "null_h1_sd": null_h1.std(0, ddof=1), "null_K_mean": null_K.mean(),
           "null_K_sd": null_K.std(ddof=1), "null_TPM_mean": null_TPM.mean(), "null_TPM_sd": null_TPM.std(ddof=1),
           "null_T_mean": null_T.mean(), "null_T_sd": null_T.std(ddof=1),
           "null_corr_h1primary_K_TPM_T": np.corrcoef(np.vstack([null_h1[:, 0], null_K, null_TPM, null_T])),
           "scenarios": []}
    for name, M, p1, p0 in SIM_SCENARIOS:
        res = {"name": name, "M": M, "p1": p1, "p0": p0, "h1_stat": [], "K": [], "TPM": [], "K05": [], "T": [],
               "witness_per_signal_rep": M * p1}
        for rep in range(n_rep):
            y = rng.permutation(np.r_[np.ones(50, int), np.zeros(50, int)])
            pr = np.where(y[:, None] == 1, p1, p0) * np.ones((1, M))
            if name.startswith("bidirectional"):
                pr[:, M // 2:] = np.where(y[:, None] == 1, p0, p1)
            imp = (rng.random((100, M)) < pr).astype(np.float32)
            Xs = np.hstack([data["Xu"], imp])
            cs = np.r_[data["canon"], np.ones(M, bool)]
            ctx_s = Ctx(Xs, cs, H1_VARIANTS)
            ctx_s._tabs = ctx._tabs
            inc_s = np.r_[data["inc_u"], imp.sum(0).astype(np.int64)]
            res["h1_stat"].append(h1_full(y, ctx_s, R_sim)["stat"])
            kb, _ = h1b_block(y[None, :], ctx_s, inc_s)
            res["K"].append(kb[f"K_a{pa}"][0])
            res["TPM"].append(kb["TPM_tau0.05"][0])
            res["K05"].append(kb["K_a0.05"][0])
            ki = imp.sum(0)
            Ai = imp[:, (ki >= lo) & (ki <= hi)].astype(np.float64)
            O = O_base + Ai @ Ai.T
            np.fill_diagonal(O, 0.0)
            _, Rr = pair_residual(O, CFG["h3_pseudocount"])
            h3s = dict(h3)
            h3s[prim] = {"R": Rr}
            Z = (2.0 * y - 1.0)[None, :]
            res["T"].append(_T(Rr, 1.0 - np.eye(100), Z)[0])
        H = np.array(res["h1_stat"])
        res["h1_median_stat"] = np.median(H, 0)
        res["h1_power"] = (H > crit["h1"][None, :]).mean(0)
        res["K_median"] = float(np.median(res["K"]))
        res["K_power"] = float(np.mean(np.array(res["K"]) > crit["K"]))
        res["TPM_power"] = float(np.mean(np.array(res["TPM"]) > crit["TPM"]))
        res["K05_power"] = float(np.mean(np.array(res["K05"]) > crit["K05"]))
        res["T_median"] = float(np.median(res["T"]))
        res["T_power_two_sided"] = float(np.mean(np.abs(np.array(res["T"]) - null_T.mean()) > crit["T_abs"]))
        out["scenarios"].append(res)
        log(f"sim {name} M={M}: H1 v0 power {res['h1_power'][0]:.2f} (median AUC {res['h1_median_stat'][0]:.3f}); "
            f"K power {res['K_power']:.2f}; TPM power {res['TPM_power']:.2f}; H3 power {res['T_power_two_sided']:.2f}")
    out["variant_names"] = [v["name"] for v in H1_VARIANTS]
    out["runtime_s"] = time.perf_counter() - t0
    with open(out_path, "w") as fh:
        json.dump(to_py(out), fh, indent=1)
    return out


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["timing", "simulate", "run"], required=True)
    ap.add_argument("--labels", choices=["random", "real"], default="random")
    ap.add_argument("--n-perm", type=int, default=None)
    ap.add_argument("--n-partner-perm", type=int, default=None)
    ap.add_argument("--timing-perms", type=int, default=10)
    ap.add_argument("--sim-null", type=int, default=199)
    ap.add_argument("--sim-rep", type=int, default=10)
    ap.add_argument("--sim-repeats", type=int, default=10)
    args = ap.parse_args()
    if args.mode != "run" and args.labels == "real":
        sys.exit("real labels are only permitted in --mode run")
    os.makedirs(WORK_DIR, exist_ok=True)
    os.makedirs(DESIGN_DIR, exist_ok=True)
    T0 = time.perf_counter()
    env = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
           "sklearn": sklearn.__version__, "platform": platform.platform(), "cpus": os.cpu_count()}
    data = load_data()
    log(f"loaded {len(data['rep_ids'])} repertoires in {data['load_s']:.1f}s; universe features "
        f"(full incidence >= {CFG['h1_universe_min_full_incidence']}): {data['Xu'].shape[1]}")
    t0 = time.perf_counter()
    h3pack = build_h3(data)
    t_h3 = time.perf_counter() - t0
    log(f"H3 label-free matrices built in {t_h3:.1f}s")

    if args.mode == "timing":
        y = random_labels(CFG["random_label_seed"])
        # implementation checks (random labels): LW estimator and partner shortcut exactness
        lw_check = check_lw_against_sklearn(data["F"])
        ctx_chk = Ctx(data["Xu"], data["canon"], H1_VARIANTS)
        pa_fast = h1_partner(y, ctx_chk, h3pack[2], 1, rng=np.random.default_rng(5), shortcut=True)
        pa_slow = h1_partner(y, ctx_chk, h3pack[2], 1, rng=np.random.default_rng(5), shortcut=False)
        # partner-analysis score with nothing removed must equal the primary OOF score
        no_partner = h1_partner(y, ctx_chk, np.zeros_like(h3pack[2]), 1)["auc_partner_removed"][0]
        prim_one = h1_full(y, ctx_chk, 1)["aucs"][0, 0]
        assert abs(no_partner - prim_one) < 1e-9, (no_partner, prim_one)
        h_fast = h1_full(y, ctx_chk, 2, keep=True, shortcut=True)
        h_slow = h1_full(y, ctx_chk, 2, keep=True, shortcut=False)
        main_diff = float(np.max(np.abs(h_fast["oof"] - h_slow["oof"])))
        assert main_diff < 1e-6 and np.array_equal(h_fast["selfreq_pos"], h_slow["selfreq_pos"])
        checks = {"partner_score_without_removal_equals_primary_auc": [no_partner, prim_one],
                  "main_shortcut_max_abs_oof_diff": main_diff,
                  "main_kmin_40_40": ctx_chk.kmin(40, 40),
                  "lw_max_abs_diff_vs_sklearn": lw_check[0], "lw_shrinkage_ours_sklearn": lw_check[1:],
                  "partner_shortcut_auc_fast_slow": [pa_fast["auc_partner_removed"][0], pa_slow["auc_partner_removed"][0],
                                                     pa_fast["auc_random_removed"][0], pa_slow["auc_random_removed"][0]],
                  "partner_kmin": pa_fast["kmin_shortcut"]}
        assert lw_check[0] < 1e-10
        assert np.allclose(checks["partner_shortcut_auc_fast_slow"][0], checks["partner_shortcut_auc_fast_slow"][1])
        assert np.allclose(checks["partner_shortcut_auc_fast_slow"][2], checks["partner_shortcut_auc_fast_slow"][3])
        log(f"implementation checks: {checks}")
        Bt = args.timing_perms
        Bp = min(2, Bt)
        res = run(data, h3pack, y, "random_timing", Bt, Bp, os.path.join(WORK_DIR, "random_label_timing_run"),
                  write_candidates=True)
        T = res["timing_s"]
        B = CFG["n_perm"]
        Bpart = CFG["partner_n_perm"]
        t_perm = T["perm_replicate_h1_h4_s"]["mean"]
        t_part = T["perm_replicate_partner_s"]["mean"]
        scale_vec = (B + 1) / (Bt + 1)
        est = {
            "load_s": data["load_s"], "h3_build_s": t_h3,
            "observed_s": T["observed_h1_all_repeats_s"] + T["observed_h4_all_repeats_s"]
            + T["observed_partner_all_repeats_s"],
            "main_permutations_s": B * t_perm,
            "partner_permutations_s": Bpart * t_part,
            "vectorised_h1b_h3_s": (T["h1b_vectorised_all_s"] + T["h3_vectorised_all_s"]) * scale_vec,
        }
        est["total_s"] = sum(est.values())
        counts = {
            "h1_fold_fits_main": (B + 1) * CFG["cv_repeats"] * CFG["cv_folds"],
            "h4_lda_fits_main": (B + 1) * CFG["cv_repeats"] * CFG["cv_folds"] * len(H4_VARIANTS),
            "partner_refits": (Bpart + 1) * CFG["partner_repeats"] * 100 + CFG["partner_repeats"] * 100,
            "h1b_h3_labelings": B + 1,
            "nested_tuning_fits": 0,
        }
        out = {"labels": "RANDOM (seed %d); no real labels read" % CFG["random_label_seed"], "env": env,
               "blas_threads": os.environ.get("OPENBLAS_NUM_THREADS"), "implementation_checks": checks,
               "measured": {"one_cv_repeat_h1_s": T["one_cv_repeat_h1_s"],
                            "one_permutation_replicate_h1_h4_s": T["perm_replicate_h1_h4_s"],
                            "one_permutation_replicate_partner_s": T["perm_replicate_partner_s"],
                            "observed_all_repeats_s": {k: T[k] for k in T if k.startswith("observed")},
                            "vectorised_blocks_for_%d_labelings_s" % (Bt + 1):
                                {"h1b": T["h1b_vectorised_all_s"], "h3": T["h3_vectorised_all_s"]},
                            "load_s": data["load_s"], "h3_build_s": t_h3, "max_rss_mb": maxrss_mb()},
               "planned": {"n_perm": B, "cv_repeats": CFG["cv_repeats"], "cv_folds": CFG["cv_folds"],
                           "partner_n_perm": Bpart, "partner_repeats": CFG["partner_repeats"], "execution_counts": counts},
               "extrapolated_s": est, "extrapolated_min": est["total_s"] / 60.0,
               "timing_script_wall_s": time.perf_counter() - T0}
        with open(os.path.join(DESIGN_DIR, "feasibility_timing.json"), "w") as fh:
            json.dump(to_py(out), fh, indent=1)
        log(json.dumps(to_py(out), indent=1))
    elif args.mode == "simulate":
        out = simulate(data, h3pack, args.sim_null, args.sim_rep, args.sim_repeats,
                       os.path.join(DESIGN_DIR, "power_simulation_random_labels.json"))
        log(f"simulation finished in {out['runtime_s']:.1f}s")
    else:
        B = args.n_perm if args.n_perm is not None else CFG["n_perm"]
        Bp = args.n_partner_perm if args.n_partner_perm is not None else CFG["partner_n_perm"]
        if args.labels == "real":
            y = load_labels_real(data["rep_ids"])
            out_dir = REAL_RUN_DIR
        else:
            y = random_labels(CFG["random_label_seed"])
            out_dir = os.path.join(WORK_DIR, "random_label_full_run")
        assert y.sum() == 50 and len(y) == 100
        res = run(data, h3pack, y, args.labels, B, Bp, out_dir, write_candidates=True)
        log(f"primary family: {json.dumps(to_py(res['primary_family']))}")
        log(f"total wall {time.perf_counter() - T0:.1f}s")


if __name__ == "__main__":
    main()
