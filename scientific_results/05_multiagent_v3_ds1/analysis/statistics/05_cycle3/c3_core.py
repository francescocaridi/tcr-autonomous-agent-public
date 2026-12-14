"""Cycle 3 (H6, within-repertoire convergence) shared core.

V3 Continuation 4, Delegation D21 (design). NO label is read in this module except in
load_labels_real(), which is called ONLY by c3_run.py with --labels real.

Label-free score (per repertoire r, unique junction_aa strings):
  link types   g  : Hamming distance 1 between equal-length junctions (any position; all junctions,
                    including short and non-canonical; any non-standard character = one 'other' symbol)
               lK : sharing >= 1 exact K-mer inside junction[3:L-3] (local, position/length-free),
                    junctions without a K-mer window are not eligible for lK
  per junction O_j = # linked junctions inside its own repertoire (link incidences)
               X_j = # linked junction occurrences in the other 99 repertoires; E_j = X_j / 99
               (label-free leave-one-out expectation; identical strings are never linked)
  aggregations ind1 = mean_j 1(O_j>=1) - mean_j (1 - exp(-E_j))
               ind2 = mean_j 1(O_j>=2) - mean_j P(Pois(E_j) >= 2)
               lr   = log((sum_j O_j + 1) / (sum_j E_j + 1))
               tail = mean_j 1(O_j >= Q_j) - mean_j P(Pois(E_j) >= Q_j), Q_j = smallest q >= 1 with
                      P(Pois(E_j) >= q) <= 0.001
FROZEN P5 components (D21 pilot selection S07): g_ind1, g_tail, l5_tail.
Exact counting via masked-key grouping (g: L masked keys per junction, 64-bit hashed; lK: exact codes).
Incremental exact update engine for simulation (validated against full recomputation).
"""
import os
import csv
import gzip
import json
import time
import hashlib
import resource

import numpy as np

DATA_DIR = "/workspace/data/benchmark_100"
META = os.path.join(DATA_DIR, "metadata.csv.gz")
NREP = 100
ROWS_PER_REP = 25000
AA = "ACDEFGHIKLMNPQRSTVWY"
AASET = set(AA)
OTHER = 20
WILD = 21
LUT = np.full(256, OTHER, dtype=np.uint8)
for _i, _c in enumerate(AA):
    LUT[ord(_c)] = _i
FLANK = 3                      # local region and implant region: junction[3:L-3]
HASH_SEED = 20261300
_hr = np.random.default_rng(HASH_SEED).bit_generator.random_raw(400).astype(np.uint64) | np.uint64(1)
PPOS = _hr[:128]
SALT = _hr[128:256]
FULLSALT = _hr[256]
PREP = _hr[257]
AGGS = ("ind1", "ind2", "lr", "tail")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def maxrss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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
    """ONLY code path reading label_positive. Called only by c3_run.py --labels real."""
    with gzip.open(META, "rt", encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.reader(fh) if r]
    ci = {c: i for i, c in enumerate(rows[0])}
    m = {"true": 1, "false": 0}
    lab = {r[ci["repertoire_id"]]: m[r[ci["label_positive"]].strip().lower()] for r in rows[1:]}
    return np.array([lab[r] for r in rep_ids], dtype=np.int64)


def random_labels(seed, n=NREP):
    rng = np.random.default_rng(seed)
    return rng.permutation(np.r_[np.ones(n // 2, dtype=np.int64), np.zeros(n - n // 2, dtype=np.int64)])


def load_repertoires():
    rep_ids, fnames = read_metadata_ids()
    reps = []
    for fn in fnames:
        with gzip.open(os.path.join(DATA_DIR, fn), "rt", encoding="utf-8") as fh:
            lines = fh.read().split("\n")
        assert lines[0].strip() == "junction_aa", fn
        rows = [s.strip() for s in lines[1:] if s.strip()]
        assert len(rows) == ROWS_PER_REP, (fn, len(rows))
        reps.append(sorted(set(rows)))
    return rep_ids, fnames, reps


def is_canonical(s):
    return len(s) >= 2 and s[0] == "C" and s[-1] in "FW" and set(s) <= AASET


# ----------------------------------------------------------------------------
# Featurisation (input strings must be sorted by length)
# ----------------------------------------------------------------------------
def _blocks(lens):
    if len(lens) == 0:
        return []
    b = np.flatnonzero(np.diff(lens)) + 1
    st = np.r_[0, b]
    en = np.r_[b, len(lens)]
    return [(int(s), int(e), int(lens[s])) for s, e in zip(st, en)]


def _encode(strs):
    L = len(strs[0])
    buf = "".join(strs).encode("ascii", "replace")
    return LUT[np.frombuffer(buf, dtype=np.uint8)].reshape(len(strs), L)


def _hbase(A):
    H = np.zeros(A.shape[0], dtype=np.uint64)
    for p in range(A.shape[1]):
        H += (A[:, p].astype(np.uint64) + np.uint64(1)) * PPOS[p]
    return H


def full_hash(strs, lens):
    out = np.zeros(len(strs), dtype=np.uint64)
    for s0, s1, L in _blocks(lens):
        if L == 0:
            out[s0:s1] = SALT[0] + FULLSALT
            continue
        A = _encode(strs[s0:s1])
        out[s0:s1] = _hbase(A) + SALT[L] + FULLSALT
    return out


def featurize(strs, lens, kind):
    """Return (keys uint64, off int64[n+1]) with each junction's link keys contiguous."""
    assert np.all(np.diff(lens) >= 0)
    n = len(strs)
    cnt = np.zeros(n, dtype=np.int64)
    parts = []
    for s0, s1, L in _blocks(lens):
        if L == 0:
            continue
        A = _encode(strs[s0:s1])
        if kind == "g":
            Hb = _hbase(A)
            K = np.empty((s1 - s0, L), dtype=np.uint64)
            for i in range(L):
                K[:, i] = Hb + (np.uint64(WILD) - A[:, i].astype(np.uint64)) * PPOS[i] + SALT[L]
            parts.append(K.ravel())
            cnt[s0:s1] = L
        else:
            k = int(kind[1:])
            W = L - 2 * FLANK - k + 1
            if W <= 0:
                continue
            C = np.zeros((s1 - s0, W), dtype=np.uint64)
            for q in range(k):
                C = C * np.uint64(21) + A[:, FLANK + q:FLANK + q + W].astype(np.uint64)
            C.sort(axis=1)
            keep = np.ones(C.shape, dtype=bool)
            keep[:, 1:] = C[:, 1:] != C[:, :-1]
            parts.append(C[keep])
            cnt[s0:s1] = keep.sum(1)
    keys = np.concatenate(parts) if parts else np.zeros(0, dtype=np.uint64)
    off = np.r_[0, np.cumsum(cnt)].astype(np.int64)
    return keys, off


def _group_counts_sorted(s):
    n = len(s)
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    flag = np.empty(n, dtype=bool)
    flag[0] = True
    np.not_equal(s[1:], s[:-1], out=flag[1:])
    st = np.flatnonzero(flag)
    c = np.diff(np.r_[st, n])
    return np.repeat(c, c)


def gather_ranges(lo, hi):
    lo = np.asarray(lo, dtype=np.int64)
    hi = np.asarray(hi, dtype=np.int64)
    c = hi - lo
    tot = int(c.sum())
    if tot == 0:
        return np.zeros(0, dtype=np.int64), c
    starts = np.r_[0, np.cumsum(c)[:-1]]
    idx = np.repeat(lo - starts, c) + np.arange(tot, dtype=np.int64)
    return idx, c


def sorted_count(s, q):
    return np.searchsorted(s, q, "right") - np.searchsorted(s, q, "left")


def lookup(T, D, q):
    if len(T) == 0 or len(q) == 0:
        return np.zeros(len(q), dtype=np.float64)
    i = np.searchsorted(T, q)
    i = np.minimum(i, len(T) - 1)
    return np.where(T[i] == q, D[i], 0.0)


class LinkIndex:
    def __init__(self, keys, off, occ_rep, inc):
        n_occ = len(off) - 1
        c = np.diff(off)
        self.off = off
        self.keys = keys
        self.el_occ = np.repeat(np.arange(n_occ, dtype=np.int32), c)
        order = np.argsort(keys, kind="stable")
        self.gs = keys[order]
        cnt_el = np.empty(len(keys), dtype=np.int64)
        cnt_el[order] = _group_counts_sorted(self.gs)
        self.order = order.astype(np.int32)
        del order
        k2 = keys + (occ_rep[self.el_occ].astype(np.uint64) + np.uint64(1)) * PREP
        o2 = np.argsort(k2)
        self.w2s = k2[o2]
        cnt2_el = np.empty(len(keys), dtype=np.int64)
        cnt2_el[o2] = _group_counts_sorted(self.w2s)
        del o2, k2
        self.N = np.bincount(self.el_occ, weights=(cnt_el - inc[self.el_occ]), minlength=n_occ)
        self.O = np.bincount(self.el_occ, weights=(cnt2_el - 1), minlength=n_occ)
        self.elig = c > 0
        self.n_el = len(keys)


def _counts_with_delta(idx, k, rep_of_el, Tg, Dg, T2, D2):
    cg = sorted_count(idx.gs, k) + lookup(Tg, Dg, k)
    k2 = k + (rep_of_el.astype(np.uint64) + np.uint64(1)) * PREP
    cw = sorted_count(idx.w2s, k2) + lookup(T2, D2, k2)
    return cg, cw


class Base:
    """Label-free base structures (occurrences in length-sorted order)."""

    def __init__(self, reps, kinds=("g", "l5")):
        t0 = time.perf_counter()
        strs, rep = [], []
        for r, u in enumerate(reps):
            strs.extend(u)
            rep.extend([r] * len(u))
        lens = np.fromiter(map(len, strs), dtype=np.int64, count=len(strs))
        o = np.argsort(lens, kind="stable")
        self.str = [strs[i] for i in o]
        self.rep = np.asarray(rep, dtype=np.int32)[o]
        self.len = lens[o]
        del strs, rep, o
        self.n_occ = len(self.str)
        self.fh = full_hash(self.str, self.len)
        self.fh_order = np.argsort(self.fh, kind="stable")
        self.fhs = self.fh[self.fh_order]
        self.inc = sorted_count(self.fhs, self.fh)
        self.n_global_unique = int(np.count_nonzero(np.r_[True, self.fhs[1:] != self.fhs[:-1]]))
        self.timing = {"prep_s": time.perf_counter() - t0}
        self.kinds = tuple(kinds)
        self.idx = {}
        for kd in kinds:
            t1 = time.perf_counter()
            keys, off = featurize(self.str, self.len, kd)
            self.idx[kd] = LinkIndex(keys, off, self.rep, self.inc)
            self.timing[f"index_{kd}_s"] = time.perf_counter() - t1

    def base_scores(self):
        return {kd: scores_from(self.idx[kd].O, self.idx[kd].N, self.rep, self.idx[kd].elig)
                for kd in self.kinds}

    def apply(self, rem_occ, add_strs, add_rep):
        """Exact incremental update. rem_occ: base occurrence ids removed; add_strs/add_rep: new
        (globally novel, unique) junctions. Returns {kind: (100 x 3) score matrix}."""
        rem_occ = np.asarray(rem_occ, dtype=np.int64)
        add_rep = np.asarray(add_rep, dtype=np.int32)
        alens = np.fromiter(map(len, add_strs), dtype=np.int64, count=len(add_strs))
        ao = np.argsort(alens, kind="stable")
        add_strs = [add_strs[i] for i in ao]
        add_rep = add_rep[ao]
        alens = alens[ao]
        fa = full_hash(add_strs, alens)
        # full-string (incidence) deltas
        dk = np.r_[fa, self.fh[rem_occ]]
        dv = np.r_[np.ones(len(fa)), -np.ones(len(rem_occ))]
        Tf, inv = np.unique(dk, return_inverse=True)
        Df = np.bincount(inv.ravel(), weights=dv, minlength=len(Tf))
        inc_add = sorted_count(self.fhs, fa) + lookup(Tf, Df, fa)
        rem_mask = np.zeros(self.n_occ, dtype=bool)
        rem_mask[rem_occ] = True
        nz = Df != 0
        flo = np.searchsorted(self.fhs, Tf[nz], "left")
        fhi = np.searchsorted(self.fhs, Tf[nz], "right")
        fpos, fc = gather_ranges(flo, fhi)
        dinc_occ = self.fh_order[fpos]
        dinc_val = np.repeat(Df[nz], fc)
        out = {}
        for kd in self.kinds:
            idx = self.idx[kd]
            ka, offa = featurize(add_strs, alens, kd)
            ra_el = np.repeat(add_rep, np.diff(offa))
            rem_el, rc = gather_ranges(idx.off[rem_occ], idx.off[rem_occ + 1])
            kr = idx.keys[rem_el]
            rr_el = np.repeat(self.rep[rem_occ], rc)
            dk = np.r_[ka, kr]
            dv = np.r_[np.ones(len(ka)), -np.ones(len(kr))]
            Tg, inv = np.unique(dk, return_inverse=True)
            Dg = np.bincount(inv.ravel(), weights=dv, minlength=len(Tg))
            dk2 = dk + (np.r_[ra_el, rr_el].astype(np.uint64) + np.uint64(1)) * PREP
            T2, inv2 = np.unique(dk2, return_inverse=True)
            D2 = np.bincount(inv2.ravel(), weights=dv, minlength=len(T2))
            # base elements whose key is touched: exact delta update
            # N_j' = N_j + sum_e dcnt(k_e) - n_el(j) * dinc_j ; O_j' = O_j + sum_e dcnt_r(k_e)
            lo = np.searchsorted(idx.gs, Tg, "left")
            hi = np.searchsorted(idx.gs, Tg, "right")
            pos, pc = gather_ranges(lo, hi)
            e = idx.order[pos]
            eo = idx.el_occ[e]
            dg = np.repeat(Dg, pc)
            k2 = idx.keys[e] + (self.rep[eo].astype(np.uint64) + np.uint64(1)) * PREP
            dw = lookup(T2, D2, k2)
            dN = np.bincount(eo, weights=dg, minlength=self.n_occ)
            dO = np.bincount(eo, weights=dw, minlength=self.n_occ)
            dN[dinc_occ] -= np.diff(idx.off)[dinc_occ] * dinc_val
            O = idx.O + dO
            N = idx.N + dN
            oa = np.repeat(np.arange(len(add_strs)), np.diff(offa))
            cg, cw = _counts_with_delta(idx, ka, ra_el, Tg, Dg, T2, D2)
            N_add = np.bincount(oa, weights=cg - inc_add[oa], minlength=len(add_strs))
            O_add = np.bincount(oa, weights=cw - 1, minlength=len(add_strs))
            elig = idx.elig & ~rem_mask
            O = np.r_[O, O_add]
            N = np.r_[N, N_add]
            elig = np.r_[elig, np.diff(offa) > 0]
            rep_all = np.r_[self.rep, add_rep]
            out[kd] = scores_from(O, N, rep_all, elig)
        return out


_TAIL = {"Q": np.zeros(0, dtype=np.int64), "p": np.zeros(0)}
TAIL_ALPHA = 1e-3


def _tail_tables(xmax):
    """Q[X] = smallest q >= 1 with P(Pois(X/99) >= q) <= TAIL_ALPHA; p[X] = P(Pois(X/99) >= Q[X])."""
    if len(_TAIL["Q"]) <= xmax:
        from scipy.stats import poisson
        n = max(int(xmax) + 1, 2 * len(_TAIL["Q"]), 4096)
        lam = np.arange(n) / (NREP - 1)
        Q = np.maximum(poisson.isf(TAIL_ALPHA, lam).astype(np.int64) + 1, 1)
        p = poisson.sf(Q - 1, lam)
        _TAIL["Q"], _TAIL["p"] = Q, p
    return _TAIL["Q"], _TAIL["p"]


def scores_from(O, N, rep, elig):
    w = elig.astype(np.float64)
    X = np.rint(N - O).astype(np.int64)
    Qt, pt = _tail_tables(int(X.max()) if len(X) else 0)
    tail_o = np.bincount(rep, weights=w * (O >= Qt[X]), minlength=NREP)
    tail_e = np.bincount(rep, weights=w * pt[X], minlength=NREP)
    E = (N - O) / (NREP - 1)
    n_r = np.bincount(rep, weights=w, minlength=NREP)
    eE = np.exp(-E)
    ind1 = (np.bincount(rep, weights=w * (O >= 1), minlength=NREP)
            - np.bincount(rep, weights=w * (1 - eE), minlength=NREP)) / n_r
    ind2 = (np.bincount(rep, weights=w * (O >= 2), minlength=NREP)
            - np.bincount(rep, weights=w * (1 - eE * (1 + E)), minlength=NREP)) / n_r
    sO = np.bincount(rep, weights=w * O, minlength=NREP)
    sE = np.bincount(rep, weights=w * E, minlength=NREP)
    lr = np.log((sO + 1.0) / (sE + 1.0))
    tail = (tail_o - tail_e) / n_r
    return np.column_stack([ind1, ind2, lr, tail])


# ----------------------------------------------------------------------------
# Permutation engine (single-step minP over components, two-sided |mean difference|)
# ----------------------------------------------------------------------------
def perm_labels(y, B, seed):
    rng = np.random.default_rng(seed)
    return rng.permuted(np.tile(np.asarray(y, dtype=np.int64), (B, 1)), axis=1)


def minp_test(S, y, Yperm):
    """S: (n x K) fixed label-free score matrix. Returns dict with P (omnibus minP p, observed
    included), component raw p, component minP-adjusted p, observed d (pos - neg)."""
    S = np.asarray(S, dtype=np.float64)
    Yall = np.vstack([np.asarray(y)[None, :], Yperm]).astype(np.float64)
    n1 = Yall.sum(1, keepdims=True)
    n0 = Yall.shape[1] - n1
    D = (Yall @ S) / n1 - ((1 - Yall) @ S) / n0
    T = np.abs(D)
    Bp1 = T.shape[0]
    P = np.empty_like(T)
    for k in range(T.shape[1]):
        tol = 1e-9 * max(np.max(T[:, k]), 1e-300)
        srt = np.sort(T[:, k])
        P[:, k] = (Bp1 - np.searchsorted(srt, T[:, k] - tol, "left")) / Bp1
    mp = P.min(1)
    p_omni = float(np.mean(mp <= mp[0] + 1e-12))
    adj = np.array([float(np.mean(mp <= P[0, k] + 1e-12)) for k in range(T.shape[1])])
    return {"P": p_omni, "comp_raw_p": P[0], "comp_adj_p": adj, "d_obs": D[0], "B": Bp1 - 1}


def clopper_pearson(x, n, alpha=0.05):
    from scipy.stats import beta
    lo = 0.0 if x == 0 else float(beta.ppf(alpha / 2, x, n - x + 1))
    hi = 1.0 if x == n else float(beta.ppf(1 - alpha / 2, x + 1, n - x))
    return [lo, hi]


# ----------------------------------------------------------------------------
# Implant generators (label-free; class assignment is a RANDOM balanced vector)
# ----------------------------------------------------------------------------
_CODON = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"


def snv_reachable():
    b = "TCAG"
    cod = {}
    i = 0
    for x in b:
        for y_ in b:
            for z in b:
                cod[x + y_ + z] = _CODON[i]
                i += 1
    reach = {a: set() for a in AA}
    for c, a in cod.items():
        if a == "*":
            continue
        for p in range(3):
            for nb in b:
                if nb == c[p]:
                    continue
                c2 = c[:p] + nb + c[p + 1:]
                a2 = cod[c2]
                if a2 != "*" and a2 != a:
                    reach[a].add(a2)
    return {a: "".join(sorted(v)) for a, v in reach.items()}


SNV = snv_reachable()


class Implanter:
    def __init__(self, base):
        self.b = base
        self.strset = set(base.str)
        self.by_rep = [np.flatnonzero(base.rep == r) for r in range(NREP)]
        can = np.fromiter((is_canonical(s) for s in base.str), dtype=bool, count=base.n_occ)
        self.can = can
        priv = base.inc == 1
        L = base.len
        self.seedpool = [ids[priv[ids] & can[ids] & (L[ids] >= 12) & (L[ids] <= 17)] for ids in self.by_rep]
        self.motifpool = [ids[priv[ids] & can[ids] & (L[ids] >= 11)] for ids in self.by_rep]
        self.sharedpool = [ids[(base.inc[ids] >= 2) & can[ids] & (L[ids] >= 8)] for ids in self.by_rep]
        Og = base.idx["g"].O
        self.linkedpool = [ids[Og[ids] >= 1] for ids in self.by_rep]
        self.parentpool = [ids[can[ids] & (L[ids] >= 8)] for ids in self.by_rep]
        self.srcpool = np.flatnonzero(priv & can & (L >= 11))
        cc = np.zeros(20)
        for i in self.srcpool[::7]:
            s = base.str[i]
            for ch in s[FLANK:len(s) - FLANK]:
                cc[AA.index(ch)] += 1
        self.cfreq = cc / cc.sum()
        self.ccdf = np.cumsum(self.cfreq)
        self.ccdf[-1] = 1.0

    def _res(self, rng, exclude):
        while True:
            a = AA[int(np.searchsorted(self.ccdf, rng.random(), "right"))]
            if a != exclude:
                return a

    def _sub(self, s, rng, nsub, lo, hi, used, tries=200):
        for _ in range(tries):
            pos = lo + rng.permutation(hi - lo)[:nsub]
            c = list(s)
            for p in pos:
                c[p] = self._res(rng, s[p])
            t = "".join(c)
            if t not in self.strset and t not in used:
                used.add(t)
                return t
        return None

    def _variants(self, seed, w, rng, used):
        out = []
        L = len(seed)
        while len(out) < w:
            t = self._sub(seed, rng, int(rng.integers(1, 3)), FLANK, L - FLANK, used, tries=20)
            if t is not None:
                out.append(t)
        return out

    def _remove_random(self, r, n, rng, excl):
        ids = self.by_rep[r]
        cand = ids[~np.isin(ids, np.fromiter(excl, dtype=np.int64, count=len(excl)))] if excl else ids
        return list(rng.choice(cand, n, replace=False))

    def _write_motif(self, r, motif, w, rng, used):
        k = len(motif)
        pool = self.motifpool[r]
        pool = pool[self.b.len[pool] >= 2 * FLANK + k]
        pick = rng.permutation(pool)
        rem, add = [], []
        for i in pick:
            if len(add) == w:
                break
            s = self.b.str[i]
            st = int(rng.integers(FLANK, len(s) - FLANK - k + 1))
            t = s[:st] + motif + s[st + k:]
            if t == s or t in self.strset or t in used:
                continue
            used.add(t)
            rem.append(int(i))
            add.append(t)
        return rem, add

    def make(self, sc, y, rng):
        """Return rem_occ, add_strs, add_rep, carriers for scenario dict sc."""
        typ = sc["type"]
        used = set()
        rem, add, arep = [], [], []
        pos = np.flatnonzero(np.asarray(y) == 1)
        ncar = sc.get("ncar", 50)
        if sc.get("label_independent", False):
            carriers = np.sort(rng.choice(NREP, ncar, replace=False))
        else:
            carriers = np.sort(rng.choice(pos, ncar, replace=False))
        w = sc.get("w", 0)
        if typ in ("SM1", "SM3"):
            if typ == "SM1":
                groups = [[c] for c in rng.permutation(carriers)]
            else:
                G, k = sc["G"], sc["k"]
                pc = rng.permutation(carriers)
                groups = [list(pc[g * k:(g + 1) * k]) for g in range(G)]
            for grp in groups:
                si = int(rng.choice(self.seedpool[grp[0]]))
                seed = self.b.str[si]
                for r in grp:
                    v = self._variants(seed, w, rng, used)
                    add += v
                    arep += [r] * len(v)
                    rem += self._remove_random(r, len(v), rng, {si})
        elif typ == "SM4":
            for r in carriers:
                tot = 0
                seeds = rng.permutation(self.seedpool[r])
                si_used = set()
                j = 0
                while tot < w:
                    si = int(seeds[j])
                    j += 1
                    si_used.add(si)
                    m = min(int(rng.integers(1, 5)), w - tot)
                    v = self._variants(self.b.str[si], m, rng, used)
                    add += v
                    arep += [r] * len(v)
                    tot += len(v)
                rem += self._remove_random(r, tot, rng, si_used)
        elif typ in ("SM0", "SM2"):
            k = sc["k"]
            gmotif = "".join(self._res(rng, None) for _ in range(k))
            for r in carriers:
                motif = gmotif if typ == "SM0" else "".join(self._res(rng, None) for _ in range(k))
                rr, aa = self._write_motif(r, motif, w, rng, used)
                rem += rr
                add += aa
                arep += [r] * len(aa)
        elif typ == "SM5":
            m = sc["m"]
            for r in carriers:
                lp = self.linkedpool[r]
                chosen = rng.choice(lp, min(m, len(lp)), replace=False)
                for i in chosen:
                    while True:
                        src = self.b.str[int(rng.choice(self.srcpool))]
                        t = self._sub(src, rng, 2, FLANK, len(src) - FLANK, used)
                        if t is not None:
                            break
                    rem.append(int(i))
                    add.append(t)
                    arep.append(r)
        elif typ == "CC1":
            m = sc["m"]
            for r in carriers:
                chosen = rng.choice(self.sharedpool[r], m, replace=False)
                for i in chosen:
                    s = self.b.str[int(i)]
                    t = self._sub(s, rng, 1, FLANK, len(s) - FLANK, used)
                    if t is None:
                        continue
                    rem.append(int(i))
                    add.append(t)
                    arep.append(r)
        elif typ == "CC2":
            m, star = sc["m"], sc.get("star", 8)
            for r in carriers:
                parents = rng.choice(self.parentpool[r], m // star, replace=False)
                nadd = 0
                for pi in parents:
                    s = self.b.str[int(pi)]
                    got = 0
                    for _ in range(500):
                        if got == star:
                            break
                        p = int(rng.integers(0, len(s)))
                        opts = SNV[s[p]]
                        t = s[:p] + opts[int(rng.integers(0, len(opts)))] + s[p + 1:]
                        if t in self.strset or t in used:
                            continue
                        used.add(t)
                        add.append(t)
                        arep.append(r)
                        got += 1
                    nadd += got
                rem += self._remove_random(r, nadd, rng, set(int(x) for x in parents))
        elif typ == "NONE":
            pass
        else:
            raise ValueError(typ)
        return np.asarray(rem, dtype=np.int64), add, np.asarray(arep, dtype=np.int32), carriers


def modified_reps(base, rem_occ, add_strs, add_rep):
    """Repertoire string lists after a modification (for full-recompute validation)."""
    rem = set(int(i) for i in rem_occ)
    reps = [[] for _ in range(NREP)]
    for i, (s, r) in enumerate(zip(base.str, base.rep)):
        if i not in rem:
            reps[r].append(s)
    for s, r in zip(add_strs, add_rep):
        reps[int(r)].append(s)
    return [sorted(set(u)) for u in reps]
