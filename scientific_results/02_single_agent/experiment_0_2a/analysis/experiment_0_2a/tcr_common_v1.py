"""
Shared utilities for Experiment 0.2A (v1).

Read-only access to /workspace/data/experiment_0_2_input.
Provides repertoire-level k-mer count matrices (cached), length and AA-composition
matrices, and PERMANOVA / permutation helpers.

All matrices are indexed by the metadata row order (repertoire as statistical unit).
"""
import gzip
import os
from collections import Counter

import numpy as np
import pandas as pd
import scipy.sparse as sp

INPUT = "/workspace/data/experiment_0_2_input"
WORK = "/workspace/work/experiment_0_2a"
RESULTS = "/workspace/results/experiment_0_2a"
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AA)}
CACHE = os.path.join(WORK, "cache")


def get_meta():
    meta = pd.read_csv(os.path.join(INPUT, "metadata.csv.gz"))
    assert len(meta) == 100
    meta["label"] = meta["label_positive"].astype(int).values
    return meta


def _lut():
    lut = np.full(256, 20, dtype=np.uint8)  # 20 == separator / invalid
    for a, i in AA_IDX.items():
        lut[ord(a)] = i
    return lut


_LUT = _lut()


def load_sequences(filename):
    """Return list of junction_aa strings for one repertoire."""
    with gzip.open(os.path.join(INPUT, filename), "rt") as f:
        f.readline()
        return [ln.rstrip("\n") for ln in f if ln.strip() != ""]


def parse_all_sequences():
    """Return (meta, list_of_sequence_lists) in metadata order (cached in memory only)."""
    meta = get_meta()
    seqs = [load_sequences(fn) for fn in meta["filename"]]
    return meta, seqs


def kmer_components(seqs):
    """Concatenate sequences with 'X' separators, return uint8 codes array."""
    joined = "X".join(seqs)
    raw = np.frombuffer(joined.encode("ascii"), dtype=np.uint8)
    return _LUT[raw]


def kmer_counts(codes, k):
    """Return int64 count vector of length 20**k for one repertoire (separator-aware)."""
    n = codes.size - k + 1
    if n <= 0:
        return np.zeros(20 ** k, dtype=np.int64)
    idx = np.zeros(n, dtype=np.int32)
    valid = np.ones(n, dtype=bool)
    for j in range(k):
        c = codes[j:j + n]
        idx += c.astype(np.int32) * (20 ** (k - 1 - j))
        valid &= c < 20
    idx = idx[valid]
    return np.bincount(idx, minlength=20 ** k).astype(np.int64)


def get_kmer_matrix(k, seqs=None, force=False):
    """Sparse csr matrix (n_repertoires x 20**k) of raw k-mer counts, cached."""
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, f"kmer{k}_counts.npz")
    if os.path.exists(path) and not force:
        return sp.load_npz(path)
    if seqs is None:
        _, seqs = parse_all_sequences()
    rows = []
    for s in seqs:
        codes = kmer_components(s)
        rows.append(kmer_counts(codes, k))
    X = sp.csr_matrix(np.vstack(rows))
    sp.save_npz(path, X)
    return X


def get_length_matrix(seqs=None):
    """Per-repertoire histogram of CDR3 lengths 1..30 (counts of sequence rows)."""
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, "length_hist.npz")
    if os.path.exists(path):
        return sp.load_npz(path)
    if seqs is None:
        _, seqs = parse_all_sequences()
    L = np.zeros((len(seqs), 30), dtype=np.int64)
    for i, s in enumerate(seqs):
        lens = np.array([len(x) for x in s])
        lens = lens[(lens >= 1) & (lens <= 30)]
        L[i] = np.bincount(lens - 1, minlength=30)
    L = sp.csr_matrix(L)
    sp.save_npz(path, L)
    return L


def get_aa_matrix(seqs=None):
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, "aa_counts.npz")
    if os.path.exists(path):
        return sp.load_npz(path)
    if seqs is None:
        _, seqs = parse_all_sequences()
    A = np.zeros((len(seqs), 20), dtype=np.int64)
    for i, s in enumerate(seqs):
        joined = "".join(s)
        for a, j in AA_IDX.items():
            A[i, j] = joined.count(a)
    A = sp.csr_matrix(A)
    sp.save_npz(path, A)
    return A


def l2_rows(X):
    """L2-normalise rows of a sparse matrix; returns csr."""
    norms = np.sqrt(np.asarray(X.multiply(X).sum(axis=1)).ravel())
    norms[norms == 0] = 1.0
    D = sp.diags(1.0 / norms)
    return (D @ X).tocsr()


def cosine_distance_matrix(Xn):
    """Cosine distance from L2-normalised rows."""
    S = np.asarray((Xn @ Xn.T).todense()) if sp.issparse(Xn) else Xn @ Xn.T
    S = np.clip(S, -1.0, 1.0)
    np.fill_diagonal(S, 1.0)
    return 1.0 - S


def permanova(D2, labels, n_perm=9999, seed=42):
    """One-way PERMANOVA on a squared-distance matrix.

    Returns dict with F, R2, p (permutation), plus null summary.
    """
    labels = np.asarray(labels)
    N = labels.size
    groups = np.unique(labels)
    g = groups.size
    total_ss = D2.sum() / (2.0 * N)

    def within_ss(lab):
        s = 0.0
        for u in groups:
            idx = np.where(lab == u)[0]
            ng = idx.size
            if ng > 1:
                s += D2[np.ix_(idx, idx)].sum() / (2.0 * ng)
        return s

    w_obs = within_ss(labels)
    b_obs = total_ss - w_obs
    F_obs = (b_obs / (g - 1)) / (w_obs / (N - g))
    R2_obs = b_obs / total_ss

    rng = np.random.default_rng(seed)
    F_null = np.empty(n_perm)
    for i in range(n_perm):
        lab = rng.permutation(labels)
        w = within_ss(lab)
        b = total_ss - w
        F_null[i] = (b / (g - 1)) / (w / (N - g))
    p = (1.0 + np.sum(F_null >= F_obs)) / (1.0 + n_perm)
    return dict(F=F_obs, R2=R2_obs, p=p, n_perm=n_perm,
                null_mean=float(F_null.mean()), null_p95=float(np.percentile(F_null, 95)),
                null_max=float(F_null.max()), total_ss=float(total_ss))


def nn_label_agreement(D, labels, k=5):
    """For each repertoire, fraction of its k nearest neighbours sharing its label."""
    labels = np.asarray(labels)
    D = D.copy()
    np.fill_diagonal(D, np.inf)
    order = np.argsort(D, axis=1)[:, :k]
    agree = (labels[order] == labels[:, None]).mean(axis=1)
    return agree


def permutation_nn_null(D, labels, k=5, n_perm=9999, seed=42):
    rng = np.random.default_rng(seed)
    vals = np.empty(n_perm)
    for i in range(n_perm):
        lab = rng.permutation(labels)
        vals[i] = nn_label_agreement(D, lab, k=k).mean()
    return vals


def holm(pvals):
    """Holm correction; returns adjusted p-values in input order."""
    p = np.asarray(pvals, dtype=float)
    order = np.argsort(p)
    m = p.size
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        val = (m - rank) * p[i]
        running = max(running, val)
        adj[i] = min(1.0, running)
    return adj
