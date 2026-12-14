"""C3s shared helpers (V4 DS8, D13, cycle 3 completion). Read-only use of inherited c3r caches.
Frozen plan: /workspace/work/statistics/c3_plan_FROZEN.md. Nothing here reads study_group_description."""
import csv
import os
import sys
import time

import numpy as np
from scipy.special import expit

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE = os.path.join(WORK, "c3r_cache")
SEED = 20261205
THR = np.array([3.090, 3.719, 4.265])
TPRIM = 1  # index of the primary threshold 3.719
sys.path.insert(0, WORK)
import c1x_common as cc  # noqa: E402


class Logger:
    def __init__(self, name):
        self.fh = open(os.path.join(WORK, name), "w")
        self.t0 = time.perf_counter()

    def __call__(self, *a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        self.fh.write(s + "\n")
        self.fh.flush()

    def el(self):
        return time.perf_counter() - self.t0


def load_screen():
    return np.load(os.path.join(CACHE, "c3r_screen_final.npz"))


def load_fam(fields=("occ", "conv", "idx")):
    z = np.load(os.path.join(CACHE, "c3r_fam_full.npz"))
    out = {k: z[k] for k in fields}
    if "occ" in out:
        st = np.zeros(len(out["occ"]) + 1, np.int64)
        np.cumsum(out["occ"].astype(np.int64), out=st[1:])
        out["starts"] = st
    return out


def fit_null(Z, yv, mask, ridge=1e-3):
    """Identical to c3r_screen.fit_null (ridge on non-intercept standardised columns)."""
    KZ = Z.shape[1]
    Zm, ym = Z[mask], yv[mask]
    pen = np.full(KZ, ridge)
    pen[0] = 0.0
    beta = np.zeros(KZ)
    beta[0] = np.log(ym.mean() / (1 - ym.mean()))
    conv = False
    for _ in range(200):
        pr = expit(Zm @ beta)
        w = pr * (1 - pr)
        g = Zm.T @ (ym - pr) - pen * beta
        H = (Zm.T * w) @ Zm + np.diag(pen)
        step = np.linalg.solve(H, g)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            conv = True
            break
    pa = expit(Z @ beta)
    wa = pa * (1 - pa)
    pa = np.where(mask, pa, 0.0)
    wa = np.where(mask, wa, 0.0)
    ZWZ = (Z[mask].T * wa[mask]) @ Z[mask]
    H = ZWZ + np.diag(pen)
    Hi = np.linalg.inv(H)
    Q = 2 * Hi - Hi @ ZWZ @ Hi
    G = Z @ Hi
    return dict(beta=beta, p=pa, w=wa, Q=Q, G=G, conv=conv, mask=mask)


def project(Z, fit, E):
    m = fit["mask"]
    E = np.where(m[:, None], E, 0.0)
    return E - fit["w"][:, None] * (fit["G"] @ (Z.T @ E))


def presence_matrix(fam, fidx, N=908):
    """Dense float64 presence matrix (len(fidx) x N) for the given family indices."""
    X = np.zeros((len(fidx), N))
    st = fam["starts"]
    for r, f in enumerate(fidx):
        X[r, fam["idx"][st[f]:st[f + 1]].astype(np.int64)] = 1.0
    return X


def count_present(fam, fidx, N=908):
    """Per-repertoire number of the given families present."""
    if len(fidx) == 0:
        return np.zeros(N)
    st = fam["starts"]
    segs = [fam["idx"][st[f]:st[f + 1]] for f in fidx]
    return np.bincount(np.concatenate(segs).astype(np.int64), minlength=N).astype(float)


def zM_exact(X, yv, mask=None):
    if mask is None:
        mask = np.ones(len(yv), bool)
    Xm = X[:, mask]
    ym = yv[mask]
    Nt = float(mask.sum())
    pbar = ym.mean()
    n = Xm.sum(1)
    a = Xm @ ym
    v = n * pbar * (1 - pbar) * (Nt - n) / (Nt - 1)
    return (a - n * pbar) / np.sqrt(v)


def zC_exact(X, Z, yv, fit):
    r = project(Z, fit, (yv - fit["p"])[:, None])[:, 0]
    a_ = X @ (fit["w"][:, None] * Z)
    V = X @ fit["w"] - np.einsum("ij,jk,ik->i", a_, fit["Q"], a_)
    return (X @ r) / np.sqrt(V)


def read_meta():
    with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
        return list(csv.DictReader(fh))
