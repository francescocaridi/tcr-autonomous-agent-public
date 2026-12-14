"""Cycle 4 (H7 / P6) core: label-free cross-repertoire near-identity family occupancy.

V3 Continuation 5, Delegation D26 (design). NO label is read in this module except in
load_labels_real(), which is called ONLY by h7_run.py with --labels real.

Families (label-free, transductive over all 100 repertoires; unit = repertoire):
  ball1 : Hamming-1 ball (equal length, any position, exact alphabet) around every junction_aa
          string observed in >= 2 repertoires (centroid); members of any incidence.
  red8  : reduced-alphabet identity class (Murphy-type 8-letter alphabet, reused from Cycle 2),
          i.e. strings identical after mapping LVIMC/AG/ST/P/FYW/EDNQ/KR/H; members of any incidence.
Occupancy O[r, f] = 1 if repertoire r contains >= 1 member of family f.
Universe: families with occupancy n_f in [NLO, NHI] (label-free).
Sharedness normalisation: independence expectation E[r, f] = rowsum_r * n_f / sum(rowsum), where
  rowsum_r = number of universe families occupied by r (label-free).  For label vector y
  (n1 = n0 = 50): s_f = sum_{r: y=1} (O - E)[r, f] = a_f - n_f * pi(y), pi(y) = sum_{y=1} rowsum / sum rowsum,
  z_f = s_f / sqrt(VF * SS_f), SS_f = sum_r (O - E)[r, f]^2, VF = n1 n0 / (n (n - 1)) (exact
  permutation variance of s_f).
Statistic per geometry (two-sided via |T|): signed tail asymmetry
  T = sum_f sign(z_f) * max(|z_f| - C, 0)^2,  C = 2.
Logged (non-primary) variant: symmetric tail  T_even = sum_f max(|z_f| - C, 0)^2.
P6 = single-step minP over the 2 geometries (ball1, red8), B label permutations.
"""
import os
import sys
import time
import zlib
import numpy as np

sys.path.insert(0, "/workspace/work/statistics/05_cycle3")
import c3_core as C3  # read-only reuse (frozen Cycle 3 module; not modified)

NREP = 100
NLO, NHI = 5, 95
CTHR = 2.0
VF = 50.0 * 50.0 / (100.0 * 99.0)
RED8_GROUPS = ["LVIMC", "AG", "ST", "P", "FYW", "EDNQ", "KR", "H"]
RED_TABLE = str.maketrans({c: "abcdefgh"[g] for g, grp in enumerate(RED8_GROUPS) for c in grp})
COMPS = ("ball1", "red8")
AA = C3.AA
log = C3.log
maxrss_mb = C3.maxrss_mb
sha256_file = C3.sha256_file
to_py = C3.to_py
clopper_pearson = C3.clopper_pearson
read_metadata_ids = C3.read_metadata_ids
load_repertoires = C3.load_repertoires
random_labels = C3.random_labels

# BLOSUM62 positive off-diagonal pairs (conservative substitutions for SM-F4 simulation only)
BLOSUM_POS = {"A": "S", "R": "KQ", "N": "DSH", "D": "NE", "C": "", "Q": "REK", "E": "DQK", "G": "",
              "H": "NY", "I": "VLM", "L": "IMV", "K": "RQE", "M": "ILV", "F": "YW", "P": "",
              "S": "ANT", "T": "S", "W": "FY", "Y": "HFW", "V": "ILM"}


def load_labels_real(rep_ids):
    """ONLY code path reading label_positive. Called only by h7_run.py --labels real."""
    return C3.load_labels_real(rep_ids)


def popcnt(M):
    return np.bitwise_count(M).sum(-1).astype(np.int64)


def unpack(M):
    """(F, 2) uint64 repertoire bitmasks -> (100, F) uint8 occupancy."""
    M = np.ascontiguousarray(M, dtype=np.uint64)
    if len(M) == 0:
        return np.zeros((NREP, 0), dtype=np.uint8)
    b = np.unpackbits(M.view(np.uint8).reshape(-1, 16), axis=1, bitorder="little")[:, :NREP]
    return np.ascontiguousarray(b.T)


def masks_from(uid, rep, n):
    M = np.zeros((n, 2), dtype=np.uint64)
    uid = np.asarray(uid, dtype=np.int64)
    rep = np.asarray(rep, dtype=np.int64)
    w = rep // 64
    v = np.left_shift(np.uint64(1), (rep % 64).astype(np.uint64))
    for k in (0, 1):
        s = w == k
        col = np.zeros(n, dtype=np.uint64)
        np.bitwise_or.at(col, uid[s], v[s])
        M[:, k] = col
    return M


def or_reduce_segments(V, starts, nseg_total=None):
    """OR-reduce rows of V (m, 2) over contiguous segments beginning at starts (non-empty)."""
    if len(V) == 0:
        return np.zeros((0, 2), dtype=np.uint64)
    return np.bitwise_or.reduceat(V, starts, axis=0)


class H7Base:
    """Label-free base structures. build_index=False gives a light object (implanter only)."""

    def __init__(self, reps, build_index=True):
        t0 = time.perf_counter()
        uid_of = {}
        occ_uid, occ_rep = [], []
        for r, u in enumerate(reps):
            for s in u:
                occ_uid.append(uid_of.setdefault(s, len(uid_of)))
            occ_rep.extend([r] * len(u))
        strs = list(uid_of)
        del uid_of
        lens0 = np.fromiter(map(len, strs), dtype=np.int64, count=len(strs))
        o = np.argsort(lens0, kind="stable")
        newid = np.empty(len(o), dtype=np.int64)
        newid[o] = np.arange(len(o))
        self.U = [strs[i] for i in o]
        del strs
        self.n = len(self.U)
        self.uid = {s: i for i, s in enumerate(self.U)}
        self.len = lens0[o]
        occ_uid = newid[np.asarray(occ_uid, dtype=np.int64)]
        occ_rep = np.asarray(occ_rep, dtype=np.int64)
        self.occ_uid = occ_uid
        self.occ_rep = occ_rep
        self.rep_start = np.r_[0, np.cumsum(np.bincount(occ_rep, minlength=NREP))]
        self.M = masks_from(occ_uid, occ_rep, self.n)
        self.inc = popcnt(self.M)
        self.timing = {"prep_s": time.perf_counter() - t0}
        if build_index:
            self._build_ball()
            self._build_red()
            self._universe()

    # ---------------- ball1 ----------------
    def _build_ball(self):
        t1 = time.perf_counter()
        assert self.len.min() >= 1
        keys, off = C3.featurize(self.U, self.len, "g")
        assert np.all(np.diff(off) > 0)
        self.off = off
        n_el = len(keys)
        el_str = np.repeat(np.arange(self.n, dtype=np.int32), np.diff(off))
        order = np.argsort(keys, kind="stable").astype(np.int32)
        gs = keys[order]
        del keys
        flag = np.empty(n_el, dtype=bool)
        flag[0] = True
        np.not_equal(gs[1:], gs[:-1], out=flag[1:])
        starts = np.flatnonzero(flag)
        self.KU = gs[starts]
        del gs
        gid_sorted = (np.cumsum(flag, dtype=np.int64) - 1).astype(np.int32)
        del flag
        self.gid_el = np.empty(n_el, dtype=np.int32)
        self.gid_el[order] = gid_sorted
        del gid_sorted
        self.gstart = np.r_[starts, n_el].astype(np.int64)
        self.el_str_sorted = el_str[order]
        del el_str, order
        self.GM = np.bitwise_or.reduceat(self.M[self.el_str_sorted], starts, axis=0)
        self.BM = np.bitwise_or.reduceat(self.GM[self.gid_el], off[:-1], axis=0)
        self.nB = popcnt(self.BM)
        self.timing["ball_s"] = time.perf_counter() - t1
        self.n_el = n_el

    # ---------------- red8 ----------------
    def _build_red(self):
        t1 = time.perf_counter()
        rid = {}
        self.rcls = np.fromiter((rid.setdefault(s.translate(RED_TABLE), len(rid)) for s in self.U),
                                dtype=np.int64, count=self.n)
        self.rid = rid
        self.n_rc = len(rid)
        ro = np.argsort(self.rcls, kind="stable")
        rs = self.rcls[ro]
        st = np.flatnonzero(np.r_[True, rs[1:] != rs[:-1]])
        assert len(st) == self.n_rc
        self.r_members = ro
        self.r_start = np.r_[st, self.n].astype(np.int64)
        self.RM = np.bitwise_or.reduceat(self.M[ro], st, axis=0)
        self.nR = popcnt(self.RM)
        self.timing["red_s"] = time.perf_counter() - t1

    def _universe(self):
        self.colB = np.flatnonzero((self.inc >= 2) & (self.nB >= NLO) & (self.nB <= NHI))
        self.colR = np.flatnonzero((self.nR >= NLO) & (self.nR <= NHI))
        self.O = {"ball1": unpack(self.BM[self.colB]), "red8": unpack(self.RM[self.colR])}

    # ---------------- exact incremental update ----------------
    def update(self, rem_pairs, add_pairs):
        """rem_pairs: (uid array, rep array) of base occurrences removed.
        add_pairs: (list of strings, rep array) added (strings not already in that repertoire).
        Returns {comp: (removed_base_col_positions, O_new (100 x F_new uint8))} plus info."""
        rem_uid = np.asarray(rem_pairs[0], dtype=np.int64)
        rem_rep = np.asarray(rem_pairs[1], dtype=np.int64)
        add_strs, add_rep = list(add_pairs[0]), np.asarray(add_pairs[1], dtype=np.int64)
        # map added strings to base uid or new ids
        new_of = {}
        add_uid = np.empty(len(add_strs), dtype=np.int64)
        for i, s in enumerate(add_strs):
            u = self.uid.get(s)
            if u is None:
                u = new_of.setdefault(s, self.n + len(new_of))
            add_uid[i] = u
        new_strs = list(new_of)
        nn = len(new_strs)
        isb = add_uid < self.n
        # modified masks of changed base strings
        chg = np.unique(np.r_[rem_uid, add_uid[isb]])
        Mc = self.M[chg].copy()
        pos_r = np.searchsorted(chg, rem_uid)
        w = rem_rep // 64
        v = np.left_shift(np.uint64(1), (rem_rep % 64).astype(np.uint64))
        for k in (0, 1):
            s = w == k
            colv = Mc[:, k].copy()
            np.bitwise_and.at(colv, pos_r[s], ~v[s])
            Mc[:, k] = colv
        pos_a = np.searchsorted(chg, add_uid[isb])
        ra = add_rep[isb]
        w = ra // 64
        v = np.left_shift(np.uint64(1), (ra % 64).astype(np.uint64))
        for k in (0, 1):
            s = w == k
            colv = Mc[:, k].copy()
            np.bitwise_or.at(colv, pos_a[s], v[s])
            Mc[:, k] = colv
        Mnew = masks_from(add_uid[~isb] - self.n, add_rep[~isb], nn)

        def mask_of(u):
            """current mask for uid array u (base or new)."""
            out = np.empty((len(u), 2), dtype=np.uint64)
            b = u < self.n
            ub = u[b]
            out[b] = self.M[ub]
            p = np.searchsorted(chg, ub)
            p = np.minimum(p, max(len(chg) - 1, 0))
            hit = (len(chg) > 0) & (chg[p] == ub) if len(chg) else np.zeros(len(ub), dtype=bool)
            tmp = out[b]
            tmp[hit] = Mc[p[hit]]
            out[b] = tmp
            out[~b] = Mnew[u[~b] - self.n]
            return out

        inc_new_chg = popcnt(Mc)
        inc_new_new = popcnt(Mnew)
        res = {}
        # ---------- ball1 ----------
        nlen = np.fromiter(map(len, new_strs), dtype=np.int64, count=nn)
        no = np.argsort(nlen, kind="stable")
        new_sorted = [new_strs[i] for i in no]
        nks, noff = C3.featurize(new_sorted, nlen[no], "g") if nn else (np.zeros(0, np.uint64), np.zeros(1, np.int64))
        new_el_uid = np.repeat(self.n + no, np.diff(noff))  # uid of each new element
        # touched keys: keys of changed base strings + keys of new strings
        eb, _ = C3.gather_ranges(self.off[chg], self.off[chg + 1])
        tk_base_gid = np.unique(self.gid_el[eb])
        TK = np.unique(np.r_[self.KU[tk_base_gid], nks])
        # base members of touched keys
        gpos = np.searchsorted(self.KU, TK)
        gpos_c = np.minimum(gpos, len(self.KU) - 1)
        inb = self.KU[gpos_c] == TK
        tg = gpos_c[inb]
        mpos, mc = C3.gather_ranges(self.gstart[tg], self.gstart[tg + 1])
        mem_uid = self.el_str_sorted[mpos].astype(np.int64)
        TKM = np.zeros((len(TK), 2), dtype=np.uint64)
        if len(mem_uid):
            mm = mask_of(mem_uid)
            segst = np.r_[0, np.cumsum(mc)[:-1]]
            TKM[np.flatnonzero(inb)] = np.bitwise_or.reduceat(mm, segst, axis=0)
        if nn:
            kp = np.searchsorted(TK, nks)
            nm = mask_of(new_el_uid)
            for k in (0, 1):
                colv = TKM[:, k].copy()
                np.bitwise_or.at(colv, kp, nm[:, k])
                TKM[:, k] = colv
        # affected base centroids: base strings holding any touched base key
        aff_b = np.unique(mem_uid)
        ea, ec = C3.gather_ranges(self.off[aff_b], self.off[aff_b + 1])
        g = self.gid_el[ea]
        vals = self.GM[g]
        tgs = np.sort(tg)
        tmap = np.flatnonzero(inb)[np.argsort(tg)]
        p = np.searchsorted(tgs, g)
        p = np.minimum(p, max(len(tgs) - 1, 0))
        hit = tgs[p] == g if len(tgs) else np.zeros(len(g), dtype=bool)
        vals[hit] = TKM[tmap[p[hit]]]
        segst = np.r_[0, np.cumsum(ec)[:-1]]
        ball_b = np.bitwise_or.reduceat(vals, segst, axis=0) if len(vals) else np.zeros((0, 2), np.uint64)
        if nn:
            vn = TKM[np.searchsorted(TK, nks)]
            ball_n = np.bitwise_or.reduceat(vn, noff[:-1], axis=0)
            new_uid_sorted = self.n + no
        else:
            ball_n = np.zeros((0, 2), np.uint64)
            new_uid_sorted = np.zeros(0, np.int64)
        # inc of affected
        inc_b = self.inc[aff_b].copy()
        pc = np.searchsorted(chg, aff_b)
        pc = np.minimum(pc, max(len(chg) - 1, 0))
        hitc = chg[pc] == aff_b if len(chg) else np.zeros(len(aff_b), dtype=bool)
        inc_b[hitc] = inc_new_chg[pc[hitc]]
        inc_n = inc_new_new[new_uid_sorted - self.n] if nn else np.zeros(0, np.int64)
        nb_b = popcnt(ball_b)
        nb_n = popcnt(ball_n)
        el_b = (inc_b >= 2) & (nb_b >= NLO) & (nb_b <= NHI)
        el_n = (inc_n >= 2) & (nb_n >= NLO) & (nb_n <= NHI)
        rmB = np.flatnonzero(np.isin(self.colB, aff_b, assume_unique=True))
        res["ball1"] = (rmB, unpack(np.r_[ball_b[el_b], ball_n[el_n]]))
        # ---------- red8 ----------
        rc_chg = self.rcls[chg]
        new_rc = np.empty(nn, dtype=np.int64)
        extra = {}
        for i, s in enumerate(new_strs):
            t = s.translate(RED_TABLE)
            c = self.rid.get(t)
            if c is None:
                c = extra.setdefault(t, self.n_rc + len(extra))
            new_rc[i] = c
        aff_rc = np.unique(np.r_[rc_chg, new_rc])
        ab = aff_rc[aff_rc < self.n_rc]
        mpos, mc = C3.gather_ranges(self.r_start[ab], self.r_start[ab + 1])
        mem = self.r_members[mpos]
        RMa = np.zeros((len(aff_rc), 2), dtype=np.uint64)
        if len(mem):
            segst = np.r_[0, np.cumsum(mc)[:-1]]
            RMa[:len(ab)] = np.bitwise_or.reduceat(mask_of(mem), segst, axis=0)
        if nn:
            kp = np.searchsorted(aff_rc, new_rc)
            for k in (0, 1):
                colv = RMa[:, k].copy()
                np.bitwise_or.at(colv, kp, Mnew[:, k])
                RMa[:, k] = colv
        nr = popcnt(RMa)
        el_r = (nr >= NLO) & (nr <= NHI)
        rmR = np.flatnonzero(np.isin(self.colR, ab, assume_unique=True))
        res["red8"] = (rmR, unpack(RMa[el_r]))
        res["info"] = {"n_changed_base": int(len(chg)), "n_new": nn, "n_touched_keys": int(len(TK)),
                       "n_aff_centroids": int(len(aff_b) + nn), "n_aff_red": int(len(aff_rc))}
        return res


# ----------------------------------------------------------------------------
# Statistic
# ----------------------------------------------------------------------------
def tail_stats(A, piv, n, SS, w=None, c=CTHR, chunk=20000):
    """A: (K, F) class-1 occupancy counts per label vector; piv (K,); n, SS (F,).
    Returns (T_odd, T_even) arrays of length K."""
    K, F = A.shape
    inv = np.zeros(F, dtype=np.float32)
    ok = SS > 0
    inv[ok] = (1.0 / np.sqrt(VF * SS[ok])).astype(np.float32)
    if w is not None:
        inv *= w.astype(np.float32)
    piv = piv.astype(np.float32)[:, None]
    n32 = n.astype(np.float32)
    To = np.zeros(K, dtype=np.float64)
    Te = np.zeros(K, dtype=np.float64)
    for j0 in range(0, F, chunk):
        j1 = min(F, j0 + chunk)
        Z = A[:, j0:j1].astype(np.float32)
        Z -= piv * n32[None, j0:j1]
        Z *= inv[None, j0:j1]
        P = np.maximum(Z - c, 0.0)
        N = np.maximum(-Z - c, 0.0)
        P *= P
        N *= N
        To += P.sum(1, dtype=np.float64) - N.sum(1, dtype=np.float64)
        Te += P.sum(1, dtype=np.float64) + N.sum(1, dtype=np.float64)
    return To, Te


def family_moments(O, rowsum):
    """n_f and SS_f for occupancy O (100 x F) given rowsum (100,)."""
    n = O.sum(0, dtype=np.int64).astype(np.float64)
    Tt = rowsum.sum()
    Q = (rowsum ** 2).sum()
    m = rowsum.astype(np.float64) @ O.astype(np.float64) if O.shape[1] else np.zeros(0)
    SS = n - 2.0 * (n / Tt) * m + (n / Tt) ** 2 * Q
    return n, SS


def stats_fixed(O, Ylab, chunk_rows=1000):
    """Statistic for a fixed occupancy matrix O and label rows Ylab (K x 100). Returns (To, Te)."""
    rowsum = O.sum(1, dtype=np.int64).astype(np.float64)
    n, SS = family_moments(O, rowsum)
    Of = O.astype(np.float32)
    To, Te = [], []
    for i0 in range(0, len(Ylab), chunk_rows):
        Y = Ylab[i0:i0 + chunk_rows].astype(np.float32)
        A = Y @ Of
        piv = (Y.astype(np.float64) @ rowsum) / rowsum.sum()
        a, b = tail_stats(A, piv, n, SS)
        To.append(a)
        Te.append(b)
    return np.concatenate(To), np.concatenate(Te)


class Cache:
    """Per-component cache of base occupancy and permutation products for fast simulation."""

    def __init__(self, base, Pi):
        self.Pi = Pi.astype(np.float32)
        self.comp = {}
        for c in COMPS:
            O = base.O[c]
            Of = O.astype(np.float32)
            A = (self.Pi @ Of).astype(np.int8)
            self.comp[c] = {"O": O, "Of": Of, "A": A, "rowsum": O.sum(1, dtype=np.int64).astype(np.float64),
                            "n": O.sum(0, dtype=np.int64).astype(np.float64)}

    def replicate(self, upd, y):
        """Return {comp: (T_odd (B+1,), T_even (B+1,))}, row 0 = observed y."""
        out = {}
        y32 = y.astype(np.float32)
        Yall = np.vstack([y32[None, :], self.Pi])
        for c in COMPS:
            cc = self.comp[c]
            rmv, On = upd[c]
            O, Of = cc["O"], cc["Of"]
            w = np.ones(O.shape[1], dtype=np.float32)
            w[rmv] = 0.0
            rowsum = cc["rowsum"] - O[:, rmv].sum(1, dtype=np.int64) + On.sum(1, dtype=np.int64)
            Tt = rowsum.sum()
            Q = (rowsum ** 2).sum()
            n = cc["n"]
            m = rowsum @ O
            SS = n - 2.0 * (n / Tt) * m + (n / Tt) ** 2 * Q
            piv = (Yall.astype(np.float64) @ rowsum) / Tt
            a0 = (y32 @ Of)[None, :]
            To0, Te0 = tail_stats(a0, piv[:1], n, SS, w)
            To1, Te1 = tail_stats(cc["A"], piv[1:], n, SS, w)
            nn_, SSn = family_moments(On, rowsum)
            An = Yall @ On.astype(np.float32)
            Ton, Ten = tail_stats(An, piv, nn_, SSn)
            out[c] = (np.r_[To0, To1] + Ton, np.r_[Te0, Te1] + Ten)
        return out


def perm_matrix(B, seed):
    y0 = np.r_[np.ones(50, dtype=np.int64), np.zeros(50, dtype=np.int64)]
    return C3.perm_labels(y0, B, seed)


def pvals_minp(Tdict, comps=COMPS, two_sided=True):
    """Tdict: {comp: (B+1,) statistic, row 0 observed}. Returns per-component p and minP omnibus p."""
    P = []
    for c in comps:
        t = np.abs(Tdict[c]) if two_sided else Tdict[c]
        tol = 1e-9 * max(np.max(np.abs(t)), 1e-300)
        srt = np.sort(t)
        P.append((len(t) - np.searchsorted(srt, t - tol, "left")) / len(t))
    P = np.column_stack(P)
    mp = P.min(1)
    p_omni = float(np.mean(mp <= mp[0] + 1e-12))
    return p_omni, P[0]


# ----------------------------------------------------------------------------
# P3-type kernel (for CC-POP sizing; label-free)
# ----------------------------------------------------------------------------
def p3_kernel(base):
    sel = np.flatnonzero((base.inc >= 2) & (base.inc <= 5))
    A = unpack(base.M[sel]).astype(np.float64)
    O = A @ A.T
    np.fill_diagonal(O, 0.0)
    d = O.sum(1)
    t = d / np.sqrt(d.sum())
    for _ in range(20000):
        s = t.sum() - t
        tn = np.sqrt(t * (d / s))
        if np.max(np.abs(tn - t)) < 1e-13 * np.max(t):
            t = tn
            break
        t = tn
    E = np.outer(t, t)
    np.fill_diagonal(E, 0.0)
    R = np.log((O + 1.0) / (E + 1.0))
    np.fill_diagonal(R, 0.0)
    return R


def p3_T(R, Ylab):
    Z = 2.0 * np.atleast_2d(Ylab).astype(np.float64) - 1.0
    off = 1.0 - np.eye(R.shape[0])
    S = R.sum() / 2.0
    Np = off.sum() / 2.0
    q = ((Z @ R) * Z).sum(1) / 2.0
    m = ((Z @ off) * Z).sum(1) / 2.0
    return (S + q) / (Np + m) - (S - q) / (Np - m)


# ----------------------------------------------------------------------------
# Implanter (label-free; class assignment is a RANDOM balanced vector)
# ----------------------------------------------------------------------------
class Implanter7:
    def __init__(self, base):
        self.b = base
        U, inc, L = base.U, base.inc, base.len
        self.can = np.fromiter((C3.is_canonical(s) for s in U), dtype=bool, count=base.n)
        can = self.can
        self.mid_pool = np.flatnonzero(can & (inc >= 3) & (inc <= 15) & (L >= 12) & (L <= 17))
        self.hub_pool = np.flatnonzero(can & (inc >= 30) & (inc <= 60) & (L >= 10))
        self.priv11 = np.flatnonzero(can & (inc == 1) & (L >= 11))
        self.by_rep = [base.occ_uid[base.rep_start[r]:base.rep_start[r + 1]] for r in range(NREP)]
        self.shared_rep = [u[(inc[u] >= 2) & can[u] & (L[u] >= 8)] for u in self.by_rep]
        self.priv_rep8 = [u[(inc[u] == 1) & can[u] & (L[u] >= 8)] for u in self.by_rep]
        self.seed_rep = [u[(inc[u] == 1) & can[u] & (L[u] >= 12) & (L[u] <= 17)] for u in self.by_rep]
        cc = np.zeros(20)
        for i in self.priv11[::7]:
            s = U[i]
            for ch in s[3:len(s) - 3]:
                cc[AA.index(ch)] += 1
        self.cdf = np.cumsum(cc / cc.sum())
        self.cdf[-1] = 1.0

    def has(self, s, r):
        u = self.b.uid.get(s)
        if u is None:
            return False
        r = int(r)
        return bool((int(self.b.M[u, r // 64]) >> (r % 64)) & 1)

    def _res(self, rng, exclude):
        while True:
            a = AA[int(np.searchsorted(self.cdf, rng.random(), "right"))]
            if a != exclude:
                return a

    def sub(self, s, rng, k=1, conservative=False):
        L = len(s)
        cand = list(range(3, L - 3))
        if conservative:
            cand = [p for p in cand if BLOSUM_POS.get(s[p], "")]
        if len(cand) < k:
            return None
        pos = rng.permutation(cand)[:k]
        c = list(s)
        for p in pos:
            if conservative:
                opts = BLOSUM_POS[s[p]]
                c[p] = opts[int(rng.integers(0, len(opts)))]
            else:
                c[p] = self._res(rng, s[p])
        return "".join(c)

    def novel(self, t, used):
        return t is not None and t not in self.b.uid and t not in used

    def _remove(self, r, k, rng, excl_uids):
        u = self.by_rep[r]
        if excl_uids:
            u = u[~np.isin(u, np.fromiter(excl_uids, dtype=np.int64, count=len(excl_uids)))]
        return rng.choice(u, k, replace=False)

    def make(self, sc, y, rng):
        typ = sc["type"]
        pos = np.flatnonzero(np.asarray(y) == 1)
        rem_u, rem_r, add_s, add_r = [], [], [], []
        used = set()
        U = self.b.U
        if typ in ("SMF1", "SMF2", "SMF4"):
            if typ == "SMF2":
                G, k = sc["G"], sc["k"]
                pc = rng.permutation(pos)[:G * k]
                groups = [pc[g * k:(g + 1) * k] for g in range(G)]
            else:
                groups = [np.sort(rng.choice(pos, sc["ncar"], replace=False))]
            F = max(1, sc["w"] // 2)
            for grp in groups:
                seeds = rng.choice(self.mid_pool, F, replace=False)
                for r in grp:
                    mine = set()
                    for si in seeds:
                        s = U[si]
                        nm = int(rng.integers(1, 4))
                        mem = []
                        if typ != "SMF4" and rng.random() < 0.5 and not self.has(s, r):
                            mem.append(s)
                        tries = 0
                        while len(mem) < nm and tries < 60:
                            tries += 1
                            if typ == "SMF4":
                                t = self.sub(s, rng, int(rng.integers(1, 3)), conservative=True)
                            else:
                                t = self.sub(s, rng, 1)
                            if t is None or t == s or t in mem or t in mine or self.has(t, r):
                                continue
                            mem.append(t)
                        mine.update(mem)
                    mine = list(mine)
                    add_s += mine
                    add_r += [int(r)] * len(mine)
                    rr = self._remove(r, len(mine), rng, set(int(x) for x in seeds))
                    rem_u += list(rr)
                    rem_r += [int(r)] * len(rr)
        elif typ == "SMF3":
            car = np.sort(rng.choice(pos, sc["ncar"], replace=False))
            seeds = rng.choice(self.hub_pool, sc["F"], replace=False)
            for r in car:
                mine = [U[si] for si in seeds if (not self.has(U[si], r)) and rng.random() < sc["q"]]
                add_s += mine
                add_r += [int(r)] * len(mine)
                rr = self._remove(r, len(mine), rng, set(int(x) for x in seeds))
                rem_u += list(rr)
                rem_r += [int(r)] * len(rr)
        elif typ == "SM1":
            car = np.sort(rng.choice(pos, sc["ncar"], replace=False))
            for r in car:
                si = int(rng.choice(self.seed_rep[r]))
                s = U[si]
                v = []
                while len(v) < sc["w"]:
                    t = self.sub(s, rng, int(rng.integers(1, 3)))
                    if self.novel(t, used):
                        used.add(t)
                        v.append(t)
                add_s += v
                add_r += [int(r)] * len(v)
                rr = self._remove(r, len(v), rng, {si})
                rem_u += list(rr)
                rem_r += [int(r)] * len(rr)
        elif typ in ("CC1a", "CC1b", "CC3"):
            car = np.sort(rng.choice(pos, sc["ncar"], replace=False))
            m = sc["m"]
            for r in car:
                pool = self.priv_rep8[r] if typ == "CC3" else self.shared_rep[r]
                chosen = rng.choice(pool, m, replace=False)
                for i in chosen:
                    s = U[int(i)]
                    t = None
                    for _ in range(200):
                        if typ == "CC1a":
                            t = self.sub(s, rng, 1)
                        elif typ == "CC1b":
                            src = U[int(rng.choice(self.priv11))]
                            t = self.sub(src, rng, 2)
                        else:
                            p = int(rng.integers(3, len(s) - 2))
                            t = s[:p] + self._res(rng, None) + s[p:]
                        if self.novel(t, used):
                            break
                        t = None
                    if t is None:
                        continue
                    used.add(t)
                    rem_u.append(int(i))
                    rem_r.append(int(r))
                    add_s.append(t)
                    add_r.append(int(r))
        elif typ == "NONE":
            pass
        else:
            raise ValueError(typ)
        return (np.asarray(rem_u, dtype=np.int64), np.asarray(rem_r, dtype=np.int64)), \
            (add_s, np.asarray(add_r, dtype=np.int64))


def modified_reps(base, rem, add):
    reps = [set(base.U[i] for i in base.occ_uid[base.rep_start[r]:base.rep_start[r + 1]]) for r in range(NREP)]
    for u, r in zip(*rem):
        reps[int(r)].discard(base.U[int(u)])
    for s, r in zip(*add):
        reps[int(r)].add(s)
    return [sorted(x) for x in reps]


SCEN = {
    # signal models (Biology 05 section 4.4); w = target added rows per carrier (25,000 rows)
    "SMF1_p50_w25": {"type": "SMF1", "ncar": 25, "w": 25},
    "SMF1_p50_w100": {"type": "SMF1", "ncar": 25, "w": 100},
    "SMF1_p20_w100": {"type": "SMF1", "ncar": 10, "w": 100},
    "SMF1_p50_w10": {"type": "SMF1", "ncar": 25, "w": 10},
    "SMF2_10x5_w100": {"type": "SMF2", "G": 10, "k": 5, "w": 100},
    "SMF2_5x10_w100": {"type": "SMF2", "G": 5, "k": 10, "w": 100},
    "SMF2_5x10_w25": {"type": "SMF2", "G": 5, "k": 10, "w": 25},
    "SMF4_p50_w100": {"type": "SMF4", "ncar": 25, "w": 100},
    "SMF4_p50_w25": {"type": "SMF4", "ncar": 25, "w": 25},
    "SMF3_p50_F200": {"type": "SMF3", "ncar": 25, "F": 200, "q": 0.6},
    "SM1ref_p100_w25": {"type": "SM1", "ncar": 50, "w": 25},
    "CC1a_m160": {"type": "CC1a", "ncar": 50, "m": 160},
    "CC1b_m160": {"type": "CC1b", "ncar": 50, "m": 160},
    "CC3_len": {"type": "CC3", "ncar": 50, "m": None},
}


def rep_rng(seed, sid, rep):
    return np.random.default_rng(np.random.SeedSequence([seed, zlib.crc32(sid.encode()), rep]))


def rep_labels(rng):
    return rng.permutation(np.r_[np.ones(50, dtype=np.int64), np.zeros(50, dtype=np.int64)])
