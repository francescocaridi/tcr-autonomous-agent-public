"""C4 LABEL-FREE raw pass (V4 DS8, delegation D9, cycle 4, Statistics).

Reads every repertoire TSV once (read-only). No labels or metadata other than filename/order are used.
Stores per-repertoire sufficient statistics for germline-matched (V x J x length x D) composition analysis of the
CENTRAL junction window [4, L-4) (0-based) of productive-like (PL) junctions with L >= 9, i.e. exactly the window and
row set of cycle-1 aromatic_frac_central (c1x_features_pass.py, aa_cen_u):

  sparse per repertoire and cell (cell = raw v_call x raw j_call x min(L,31) x raw d_call):
     n  = unique junctions, M = central-window residues, A_F, A_W, A_Y, A_ILV, A_G = residue-class counts in window
  pooled positional counts (all repertoires; label-free): aromatic (F/W/Y) and aliphatic (I/L/V) residue counts by
     cell VJL (L <= 30 only) x position k from the conserved C (0-based, all positions 0..L-1)
  per repertoire positional counts O[L, k] (aromatic, ILV) for L in 9..30
  per repertoire frac_D_unknown among PL rows with L >= 9

Verification: per-repertoire totals of window residues and F/W/Y counts must equal c1x_features_full.npz aa_cen_u.
Usage: python c4_pass.py [limit]  (limit = number of files for timing; default all 908)
"""
import csv
import os
import resource
import sys
import time

import numpy as np

DATA = "/workspace/data/ds8"
WORK = "/workspace/work/statistics"
CACHE = os.path.join(WORK, "c4_cache")
C1CACHE = os.path.join(WORK, "c1_cache")
C1XCACHE = os.path.join(WORK, "c1x_cache")
os.makedirs(CACHE, exist_ok=True)
LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else None
TAG = "full" if LIMIT is None else f"test{LIMIT}"
LOG = open(os.path.join(WORK, f"c4_pass_{TAG}.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


AA = "ACDEFGHIKLMNPQRSTVWY"
AAIDX = np.full(256, -1, np.int64)
for k, c in enumerate(AA):
    AAIDX[ord(c)] = k
CLASSES = ["F", "W", "Y", "ILV", "G"]
CLSLUT = np.full(256, -1, np.int8)
CLSLUT[ord("F")], CLSLUT[ord("W")], CLSLUT[ord("Y")] = 0, 1, 2
CLSLUT[ord("I")] = CLSLUT[ord("L")] = CLSLUT[ord("V")] = 3
CLSLUT[ord("G")] = 4
AROM = np.zeros(256, bool)
AROM[[ord("F"), ord("W"), ord("Y")]] = True
ILV = np.zeros(256, bool)
ILV[[ord("I"), ord("L"), ord("V")]] = True
NL = 32          # length bins 0..31 (31 = >=31)
LMIN = 9         # central window [4, L-4) non-empty
LPOS_MAX = 30    # positional arrays only for L <= 30 (exact length)
ND = 8           # max distinct d_call strings (dynamic vocabulary; asserted)

with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = list(csv.DictReader(fh))
ids = [m["repertoire_id"] for m in meta]
files = [m["filename"] for m in meta]
N = len(meta) if LIMIT is None else LIMIT
with open(os.path.join(C1CACHE, "c1_v_call_usage_counts.tsv")) as fh:
    VVOC = fh.readline().rstrip("\n").split("\t")[1:]
with open(os.path.join(C1CACHE, "c1_j_call_usage_counts.tsv")) as fh:
    JVOC = fh.readline().rstrip("\n").split("\t")[1:]
VIDX = {s: k for k, s in enumerate(VVOC)}
JIDX = {s: k for k, s in enumerate(JVOC)}
DVOC = []
DIDX = {}
nV, nJ = len(VVOC), len(JVOC)
NCELL = nV * nJ * NL * ND
NVJL = nV * nJ * NL
p(f"N files {N}; V raw {nV}; J raw {nJ}; cells (VxJxLxD capacity) {NCELL}")

pooled_pos_arom = np.zeros(NVJL * NL, np.int64)
pooled_pos_ilv = np.zeros(NVJL * NL, np.int64)
O_arom = np.zeros((N, NL, NL), np.int32)
O_ilv = np.zeros((N, NL, NL), np.int32)
frac_d_unknown = np.zeros(N)
n_rows = np.zeros(N, np.int64)
n_sel = np.zeros(N, np.int64)
CAP = 20000 * N  # preallocated sparse capacity (calloc: pages touched only when filled); grows if exceeded
REP = np.zeros(CAP, np.int16)
KEYS = np.zeros(CAP, np.int32)
RECS = np.zeros((CAP, 2 + 5), np.int32)
FILL = [0]


def gather_strings(data, s, e, W):
    n = len(s)
    w = e - s
    if w.max() > W:
        raise ValueError("field too wide")
    idx = s[:, None] + np.arange(W)[None, :]
    m = np.arange(W)[None, :] < w[:, None]
    g = np.where(m, data[np.minimum(idx, len(data) - 1)], 0).astype(np.uint8)
    return np.ascontiguousarray(g).view(f"S{W}").reshape(n)


def process(path, i):
    raw = np.fromfile(path, dtype=np.uint8)
    first_nl = int(np.argmax(raw == 10))
    header = raw[:first_nl].tobytes().decode().rstrip("\r")
    assert header.split("\t") == ["junction_aa", "v_call", "j_call", "d_call", "templates"], header
    data = raw[first_nl + 1:]
    if data[-1] != 10:
        data = np.concatenate([data, np.array([10], np.uint8)])
    nl = np.flatnonzero(data == 10)
    ends = nl.copy()
    cr = data[np.maximum(nl - 1, 0)] == 13
    ends[cr] -= 1
    starts = np.r_[0, nl[:-1] + 1]
    assert (ends > starts).all(), "empty line"
    tabs = np.flatnonzero(data == 9)
    assert len(tabs) == 4 * len(nl), "field count"
    tabs = tabs.reshape(-1, 4)
    n = len(starts)
    L = tabs[:, 0] - starts
    first = data[starts]
    last = data[tabs[:, 0] - 1]
    pl = (first == 67) & ((last == 70) | (last == 87))
    sel = pl & (L >= LMIN)
    vs = gather_strings(data, tabs[:, 0] + 1, tabs[:, 1], 24)
    js = gather_strings(data, tabs[:, 1] + 1, tabs[:, 2], 16)
    ds = gather_strings(data, tabs[:, 2] + 1, tabs[:, 3], 24)
    vu, vinv = np.unique(vs, return_inverse=True)
    ju, jinv = np.unique(js, return_inverse=True)
    du, dinv = np.unique(ds, return_inverse=True)
    vmap = np.array([VIDX[x.decode()] for x in vu])
    jmap = np.array([JIDX[x.decode()] for x in ju])
    dm = []
    for x in du:
        s = x.decode()
        if s not in DIDX:
            DIDX[s] = len(DVOC)
            DVOC.append(s)
            assert len(DVOC) <= ND, f"too many d_call strings: {DVOC}"
        dm.append(DIDX[s])
    dmap = np.array(dm)
    vi, ji, di = vmap[vinv], jmap[jinv], dmap[dinv]
    Lc = np.minimum(L, NL - 1)
    n_rows[i] = n
    n_sel[i] = int(sel.sum())
    unk = DIDX.get("unknown", -99)
    frac_d_unknown[i] = float((di[sel] == unk).mean())

    # ---- central-window class counts per selected row (cumsum differences) ----
    s0 = starts[sel] + 4
    e0 = starts[sel] + L[sel] - 4
    assert (e0 > s0).all()
    clsb = CLSLUT[data]
    cnt = np.empty((len(s0), len(CLASSES)), np.int64)
    for k in range(len(CLASSES)):
        cs = np.zeros(len(data) + 1, np.int32)
        np.cumsum(clsb == k, dtype=np.int32, out=cs[1:])
        cnt[:, k] = cs[e0] - cs[s0]
    win = (e0 - s0).astype(np.int64)
    key = ((vi[sel] * nJ + ji[sel]) * NL + Lc[sel]) * ND + di[sel]
    uk, inv = np.unique(key, return_inverse=True)
    rec = np.empty((len(uk), 2 + len(CLASSES)), np.int64)
    rec[:, 0] = np.bincount(inv, minlength=len(uk))
    rec[:, 1] = np.bincount(inv, weights=win, minlength=len(uk)).round().astype(np.int64)
    for k in range(len(CLASSES)):
        rec[:, 2 + k] = np.bincount(inv, weights=cnt[:, k], minlength=len(uk)).round().astype(np.int64)
    assert rec.max() < 2 ** 31
    global REP, KEYS, RECS
    a0, a1 = FILL[0], FILL[0] + len(uk)
    if a1 > len(KEYS):
        grow = max(a1, int(len(KEYS) * 1.25))
        REP = np.concatenate([REP, np.zeros(grow - len(REP), np.int16)])
        KEYS = np.concatenate([KEYS, np.zeros(grow - len(KEYS), np.int32)])
        RECS = np.concatenate([RECS, np.zeros((grow - len(RECS), RECS.shape[1]), np.int32)])
    REP[a0:a1] = i
    KEYS[a0:a1] = uk
    RECS[a0:a1] = rec
    FILL[0] = a1

    # ---- positional (all positions 0..L-1 from the conserved C), exact lengths 9..30 ----
    ps = sel & (L <= LPOS_MAX)
    st, Lp = starts[ps], L[ps]
    vjl = (vi[ps] * nJ + ji[ps]) * NL + Lp
    tot = int(Lp.sum())
    rowrep = np.repeat(np.arange(len(st)), Lp)
    off = np.r_[0, np.cumsum(Lp)[:-1]]
    kpos = np.arange(tot) - off[rowrep]
    b = data[st[rowrep] + kpos]
    a_ = AROM[b]
    l_ = ILV[b]
    cellk = vjl[rowrep] * NL + kpos
    pooled_pos_arom[:] += np.bincount(cellk[a_], minlength=NVJL * NL)
    pooled_pos_ilv[:] += np.bincount(cellk[l_], minlength=NVJL * NL)
    lk = Lp[rowrep] * NL + kpos
    O_arom[i] = np.bincount(lk[a_], minlength=NL * NL).reshape(NL, NL)
    O_ilv[i] = np.bincount(lk[l_], minlength=NL * NL).reshape(NL, NL)


tread = 0.0
for i in range(N):
    t = time.perf_counter()
    process(os.path.join(DATA, files[i]), i)
    tread += time.perf_counter() - t
    if (i + 1) % 100 == 0 or i + 1 == N or (LIMIT is not None):
        nnz = FILL[0]
        p(f"  {i+1}/{N} files, {tread:.1f}s processing, {time.perf_counter()-T0:.1f}s wall, "
          f"nnz cells so far {nnz} (mean {nnz/(i+1):.0f}/rep), maxRSS {rss_mb():.0f} MB")

rep = REP[:FILL[0]]
keys = KEYS[:FILL[0]]
recs = RECS[:FILL[0]]
final = os.path.join(CACHE, f"c4_cells_{TAG}.npz")
np.savez_compressed(final, ids=np.array(ids[:N]), vvoc=np.array(VVOC), jvoc=np.array(JVOC), dvoc=np.array(DVOC),
                    classes=np.array(CLASSES), NL=NL, ND=ND, LPOS_MAX=LPOS_MAX,
                    rep=rep, keys=keys, recs=recs, pooled_pos_arom=pooled_pos_arom, pooled_pos_ilv=pooled_pos_ilv,
                    O_arom=O_arom, O_ilv=O_ilv, frac_d_unknown=frac_d_unknown, n_rows=n_rows, n_sel=n_sel)
p(f"saved {final} ({os.path.getsize(final)/1e6:.1f} MB); D vocabulary {DVOC}")

# ---- verification against cycle-1 cache (label-free) ----
z = np.load(os.path.join(C1XCACHE, "c1x_features_full.npz"))
aa = list(z["aa"])
cen = z["aa_cen_u"][:N].astype(np.int64)
M_r = np.bincount(rep, weights=recs[:, 1], minlength=N).round().astype(np.int64)
ok_M = (M_r == cen.sum(1))
ok = ok_M.copy()
for k, c in enumerate(["F", "W", "Y"]):
    A = np.bincount(rep, weights=recs[:, 2 + k], minlength=N).round().astype(np.int64)
    ok &= (A == cen[:, aa.index(c)])
A_ilv = np.bincount(rep, weights=recs[:, 5], minlength=N).round().astype(np.int64)
ok &= (A_ilv == cen[:, aa.index("I")] + cen[:, aa.index("L")] + cen[:, aa.index("V")])
A_g = np.bincount(rep, weights=recs[:, 6], minlength=N).round().astype(np.int64)
ok &= (A_g == cen[:, aa.index("G")])
ok &= (n_rows == z["n_rows"][:N])
p(f"verification vs c1x aa_cen_u (window residues, F, W, Y, ILV, G) and n_rows: {int(ok.sum())}/{N} repertoires match")
f_old = (cen[:, aa.index("F")] + cen[:, aa.index("W")] + cen[:, aa.index("Y")]) / cen.sum(1)
c1fdu = np.load(os.path.join(C1CACHE, "c1_frac_d_unknown.npy"))[:N]
p(f"frac_D_unknown (PL, L>=9) vs c1 cache (all rows): corr {np.corrcoef(frac_d_unknown, c1fdu)[0,1]:.4f}, "
  f"mean {frac_d_unknown.mean():.4f} vs {c1fdu.mean():.4f}")
p(f"central aromatic fraction (cycle-1 definition) mean {f_old.mean():.5f}")
p(f"rows with L>=31 among selected: {int(sum(recs[(keys // ND) % NL == NL - 1, 0]))} of {int(n_sel.sum())}")
p(f"done in {time.perf_counter()-T0:.1f}s; processing {tread:.1f}s; maxRSS {rss_mb():.0f} MB")
