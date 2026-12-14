"""C5r screen (V4 DS8, D19, cycle 5). Frozen plan: /workspace/work/statistics/c5_plan_FROZEN.md (2026-12-06T02:02:00Z).

One chunked pass over all FAM_CONV families computing, via X_chunk @ R, the burden-adjusted (and for P/S3 also the
unadjusted) within-cell permutation z statistics for analyses:
  P   primary: T1D, M0, age-stratum x burden-half cells, B=2000 (adj + unadj)
  S1  pair-drop, S2 batch-excluded, S3 age-only cells (adj + unadj), S4 age x DQ-high-risk cells (B=500 each)
  PC1 DQB1*06:02 carriage (determinable), DQ8 DQB1*03:02 carriage (determinable), primary cells (B=500 each)
study_group_description is NOT read. Resumable via checkpoint (exit 3 when --budget seconds are used).
Usage: python c5r_screen.py [--test] [--budget SECONDS]
"""
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import csv  # noqa: E402
import json  # noqa: E402
import resource  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE3 = os.path.join(WORK, "c3r_cache")
OUT = os.path.join(WORK, "c5r_cache")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, WORK)
import c1x_common as cc  # noqa: E402  (helpers only)

SEED5 = 20261206
THR = np.array([3.090, 3.719, 4.265])
TPRIM = 1
CHUNK = 10000
TEST = "--test" in sys.argv
TBUDGET = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 1e9
CKPT = os.path.join(OUT, "c5r_screen_ckpt.npz")
LOG = open(os.path.join(WORK, "c5r_screen_test.log" if TEST else "c5r_screen.log"), "w" if TEST else "a")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


# ---------------- metadata (labels used from here; plan frozen 2026-12-06T02:02:00Z) ----------------
with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    meta = list(csv.DictReader(fh))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
ids = [m["repertoire_id"] for m in meta]
fam = np.load(os.path.join(CACHE3, "c3r_fam_full.npz"))
assert ids == [s["repertoire_id"] for s in summ] == list(fam["rep_ids"])
N = len(ids)
y = np.array([m["label_positive"] == "True" for m in meta]).astype(float)
assert int(y.sum()) == 298 and N == 908
age = np.array([float(m["age"]) for m in meta])
batch = np.array([float(s["frac_nonproductive_like"]) > 0.01 for s in summ])
pairs = list(csv.DictReader(open(os.path.join(RES, "c1_relatedness_top_pairs.tsv")), delimiter="\t"))[:3]
pos = {r: k for k, r in enumerate(ids)}
pairj = np.zeros(N, bool)
for r in pairs:
    pairj[pos[r["rep_j"]]] = True
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
hla = [{L: cc.parse_hla(m[L]) for L in LOCI} for m in meta]


def status(pred):
    st = [cc.carriage(h["DQB1"], pred) for h in hla]
    return np.array([s is not None for s in st]), np.array([1.0 if s is True else 0.0 for s in st])


det602, car602 = status(lambda a: a == 602)
det302, car302 = status(lambda a: a == 302)
dethr, carhr = status(lambda a: a in (201, 302))
hr_code = np.where(~dethr, 2, carhr.astype(int))  # 0 non-carrier, 1 carrier, 2 undetermined

# ---------------- label-free burden weights ----------------
Bk = np.load(os.path.join(WORK, "c5_cache_binburden.npy")).astype(np.float64)  # (5, N)
Btot = Bk.sum(0)
assert np.allclose(Btot, np.load(os.path.join(CACHE3, "c3r_burden_conv.npy")))
w = Bk / Bk.sum(1, keepdims=True)
wtot = Btot / Btot.sum()

# ---------------- analysis set and cells (frozen section 2) ----------------
M0 = (age >= age[y == 1].min()) & (age <= age[y == 1].max())
EDGES = np.array([0, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 35, 40, 50, 81], float)
astr = np.digitize(age, EDGES[1:-1])
cellAB = np.full(N, -1)
for s in range(len(EDGES) - 1):
    mem = np.flatnonzero(M0 & (astr == s))
    o = mem[np.lexsort((mem, Btot[mem]))]
    nlow = len(o) // 2
    cellAB[o[:nlow]] = 2 * s
    cellAB[o[nlow:]] = 2 * s + 1
cellA = np.where(M0, astr, -1)
cellHR = np.where(M0, astr * 3 + hr_code, -1)

SPECS = [  # name, mask, cell, outcome, B, seed offset, stats
    ("P", M0, cellAB, y, 2000, 5100, ("adj", "un")),
    ("S1", M0 & ~pairj, cellAB, y, 500, 5200, ("adj",)),
    ("S2", M0 & ~batch, cellAB, y, 500, 5300, ("adj",)),
    ("S3", M0, cellA, y, 500, 5400, ("adj", "un")),
    ("S4", M0, cellHR, y, 500, 5500, ("adj",)),
    ("PC1", M0 & det602, cellAB, car602, 500, 5600, ("adj",)),
    ("DQ8", M0 & det302, cellAB, car302, 500, 5700, ("adj",)),
]

R32, R64 = [], []
ncol32 = ncol64 = 0
AN = {}
design = {}
for name, mask, cell, lab, B, off, stats in SPECS:
    cm = np.where(mask, cell, -1)
    kvec, ktil = np.zeros(N), np.zeros(N)
    Wv = np.zeros((5, N))
    CQ, CW = np.zeros(5), np.zeros(5)
    ccols, info = [], []
    inf = np.zeros(N, bool)
    pc = np.zeros(N)
    for c in np.unique(cm[cm >= 0]):
        mem = cm == c
        Nc, m1 = int(mem.sum()), int(lab[mem].sum())
        info.append(dict(cell=int(c), N=Nc, m1=m1, m0=Nc - m1))
        pc[mem] = m1 / Nc
        if 0 < m1 < Nc:
            k = m1 * (Nc - m1) / (Nc * (Nc - 1.0))
            kvec[mem], ktil[mem] = k, k / Nc
            inf |= mem
            Wc, Qc = w[:, mem].sum(1), (w[:, mem] ** 2).sum(1)
            Wv[:, mem] = Wc[:, None]
            CQ += k * Qc
            CW += k * Wc ** 2 / Nc
            ccols.append(np.sqrt(k / Nc) * mem)
    rng = np.random.default_rng(SEED5 + off)
    order0 = np.lexsort((np.arange(N), cm))
    Yt = np.zeros((N, B + 1))
    Yt[:, 0] = (lab - pc) * inf
    for b in range(1, B + 1):
        ob = np.lexsort((rng.random(N), cm))
        yb = np.empty(N)
        yb[ob] = lab[order0]
        Yt[:, b] = (yb - pc) * inf
    assert np.allclose(Yt[inf].sum(0), 0) and np.allclose((Yt[:, 1:] != 0).sum(0)[:1], (Yt[:, 0] != 0).sum())
    D = w @ Yt  # (5, B+1)
    Dtot = wtot @ Yt
    c64 = np.column_stack([kvec] + [kvec * w[k] for k in range(5)] + [ktil * Wv[k] for k in range(5)] + ccols)
    AN[name] = dict(B=B, stats=stats, c32=(ncol32, ncol32 + B + 1), c64=(ncol64, ncol64 + c64.shape[1]),
                    nc=len(ccols), D=D.astype(np.float32), CQ=CQ, CW=CW, Yt=Yt, inf=inf, kvec=kvec, cm=cm, lab=lab)
    R32.append(Yt.astype(np.float32))
    R64.append(c64)
    ncol32 += B + 1
    ncol64 += c64.shape[1]
    n_inf1, n_inf0 = int((lab[inf] == 1).sum()), int((lab[inf] == 0).sum())
    design[name] = dict(n_mask=int(mask.sum()), n_cells=len(info), n_informative_cells=len(ccols),
                        informative_pos=n_inf1, informative_neg=n_inf0, B=B, seed=SEED5 + off, cells=info,
                        Dtot_obs=float(Dtot[0]), Dtot_p_two_sided=float((1 + (np.abs(Dtot[1:]) >= abs(Dtot[0])).sum())
                                                                         / (B + 1)),
                        Dtot_null_sd=float(Dtot[1:].std()))
    p(f"[{name}] mask {int(mask.sum())}, cells {len(info)}, informative cells {len(ccols)}, informative outcome+ "
      f"{n_inf1} / outcome- {n_inf0}, B {B}")
R32 = np.ascontiguousarray(np.column_stack(R32).astype(np.float32))
R64 = np.ascontiguousarray(np.column_stack(R64))
p(f"M0 n {int(M0.sum())} (excluded {int((~M0).sum())}: outcome+ {int(y[~M0].sum())}); R32 {R32.shape}, R64 {R64.shape}; "
  f"setup {time.perf_counter()-T0:.1f}s; RSS {rss():.0f} MB")

# ---------------- families ----------------
occ_all = fam["occ"].astype(np.int64)
conv = fam["conv"]
idx = fam["idx"]
starts = np.zeros(len(occ_all) + 1, np.int64)
np.cumsum(occ_all, out=starts[1:])
CI = np.flatnonzero(conv)
NF = len(CI)
fbin_all = np.digitize(occ_all, [20, 50, 100, 300])
NCH = (NF + CHUNK - 1) // CHUNK
KEYS = [(a, s) for a in AN for s in AN[a]["stats"]]


def new_acc():
    acc = {}
    for a, s in KEYS:
        Bn = AN[a]["B"]
        acc[f"{a}_{s}_cnt"] = np.zeros((Bn + 1, 3, 2), np.int64)
        acc[f"{a}_{s}_max"] = np.full(Bn + 1, -np.inf)
        acc[f"{a}_{s}_min"] = np.full(Bn + 1, np.inf)
        acc[f"{a}_{s}_ss"] = np.zeros(Bn + 1)
    return acc


if os.path.exists(CKPT) and not TEST:
    ck = np.load(CKPT)
    next_chunk = int(ck["next_chunk"])
    acc = {k: ck[k] for k in ck.files if k.endswith(("_cnt", "_max", "_min", "_ss"))}
    zobs = {f"{a}_{s}": ck[f"z_{a}_{s}"] for a, s in KEYS}
    nullhits = [list(ck["nullhits_f"]), list(ck["nullhits_b"])]
    p(f"resumed at chunk {next_chunk}/{NCH}")
else:
    next_chunk = 0
    acc = new_acc()
    zobs = {f"{a}_{s}": np.full(NF, np.nan, np.float32) for a, s in KEYS}
    nullhits = [[], []]


def save_ckpt(nc):
    d = dict(next_chunk=nc, **acc, **{"z_" + k: v for k, v in zobs.items()},
             nullhits_f=np.array(nullhits[0], np.int64), nullhits_b=np.array(nullhits[1], np.int64))
    np.savez(CKPT + ".tmp.npz", **d)
    os.replace(CKPT + ".tmp.npz", CKPT)


def accumulate(key, z):
    cnt = acc[key + "_cnt"]
    for t, th in enumerate(THR):
        cnt[:, t, 0] += (z >= th).sum(0)
        cnt[:, t, 1] += (z <= -th).sum(0)
    acc[key + "_max"] = np.maximum(acc[key + "_max"], z.max(0))
    acc[key + "_min"] = np.minimum(acc[key + "_min"], z.min(0))
    acc[key + "_ss"] += (z.astype(np.float64) ** 2).sum(0)


def chunk_stats(F, P32, P64):
    """Return dict key -> z (nf x (B+1)) float32 for families F (global indices)."""
    a_ = occ_all[F].astype(np.float64)
    kb = fbin_all[F]
    out = {}
    for an, A in AN.items():
        c0, c1 = A["c32"]
        g0 = A["c64"][0]
        nc = A["nc"]
        Q = P64[:, g0:g0 + 11 + nc]
        xk = Q[:, 0]
        xkw = Q[np.arange(len(F)), 1 + kb]
        xkW = Q[np.arange(len(F)), 6 + kb]
        csq = (Q[:, 11:11 + nc] ** 2).sum(1)
        U = P32[:, c0:c1]
        for s in A["stats"]:
            if s == "adj":
                V = xk - 2 * a_ * xkw + a_ ** 2 * A["CQ"][kb] - csq + 2 * a_ * xkW - a_ ** 2 * A["CW"][kb]
                T = U - a_[:, None].astype(np.float32) * A["D"][kb]
            else:
                V = xk - csq
                T = U
            sV = np.where(V > 1e-9, 1.0 / np.sqrt(np.maximum(V, 1e-12)), 0.0).astype(np.float32)
            out[f"{an}_{s}"] = (T * sV[:, None], V)
    return out


def build_X(F):
    ln = occ_all[F]
    tot = int(ln.sum())
    offs = np.zeros(len(F), np.int64)
    np.cumsum(ln[:-1], out=offs[1:])
    posn = np.repeat(starts[F] - offs, ln) + np.arange(tot)
    X = np.zeros((len(F), N), np.float32)
    X[np.repeat(np.arange(len(F)), ln), idx[posn].astype(np.int64)] = 1.0
    return X


if TEST:
    rng_t = np.random.default_rng(7)
    for c in (0, NCH // 2):
        tc = time.perf_counter()
        F = CI[c * CHUNK:min(NF, (c + 1) * CHUNK)]
        X = build_X(F)
        assert np.allclose(X.sum(1), occ_all[F])
        P32 = X @ R32
        t_mm = time.perf_counter() - tc
        P64 = X.astype(np.float64) @ R64
        st = chunk_stats(F, P32, P64)
        for k_, (z, V) in st.items():
            accumulate(k_, z)
        tt = time.perf_counter() - tc
        p(f"TEST chunk {c}: {len(F)} fams, matmul32 {t_mm:.2f}s, total {tt:.2f}s; projected full "
          f"{tt * NCH / 60:.1f} min; RSS {rss():.0f} MB")
        # brute-force verification for 6 random families
        for q in rng_t.choice(len(F), 6, replace=False):
            f = F[q]
            x = X[q].astype(np.float64)
            for an, A in AN.items():
                for s in A["stats"]:
                    r = x - (occ_all[f] * w[fbin_all[f]] if s == "adj" else 0.0)
                    Tb = r @ A["Yt"]
                    var = 0.0
                    cm = A["cm"]
                    for cval in np.unique(cm[A["inf"]]):
                        mem = cm == cval
                        Nc = mem.sum()
                        m1 = A["lab"][mem].sum()
                        var += m1 * (Nc - m1) / (Nc * (Nc - 1.0)) * ((r[mem] - r[mem].mean()) ** 2).sum()
                    zb = Tb / np.sqrt(var)
                    zc, Vc = st[f"{an}_{s}"]
                    err = np.abs(zc[q] - zb).max()
                    emp = Tb[1:].var() / var
                    if err > 1e-3 or not (0.8 < emp < 1.25):
                        p(f"  CHECK FAIL fam {f} occ {occ_all[f]} {an}_{s}: max|dz| {err:.2e} var {var:.4f} vs {Vc[q]:.4f}"
                          f" emp/exact {emp:.3f}")
                    elif an in ("P", "PC1"):
                        p(f"  check fam {f} occ {occ_all[f]} {an}_{s}: max|dz| {err:.1e}, var {var:.4f} vs "
                          f"{Vc[q]:.4f}, empirical perm var / exact {emp:.3f}")
    p(f"TEST done {time.perf_counter()-T0:.1f}s peak RSS {rss():.0f} MB")
    sys.exit(0)

with open(os.path.join(OUT, "c5r_design.json"), "w") as fh:
    json.dump(dict(design=design, M0_n=int(M0.sum()), edges=EDGES.tolist(), NF=int(NF), CHUNK=CHUNK,
                   thr=THR.tolist(), seed5=SEED5), fh, indent=1)

for c in range(next_chunk, NCH):
    tc = time.perf_counter()
    F = CI[c * CHUNK:min(NF, (c + 1) * CHUNK)]
    X = build_X(F)
    P32 = X @ R32
    P64 = X.astype(np.float64) @ R64
    del X
    st = chunk_stats(F, P32, P64)
    del P32, P64
    sl = slice(c * CHUNK, c * CHUNK + len(F))
    for k_, (z, V) in st.items():
        zobs[k_][sl] = z[:, 0]
        accumulate(k_, z)
        if k_ == "P_adj":
            for b in range(1, 21):
                hh = np.flatnonzero(z[:, b] >= THR[TPRIM])
                nullhits[0].extend((c * CHUNK + hh).tolist())
                nullhits[1].extend([b] * len(hh))
    del st
    if c % 10 == 0 or c == NCH - 1:
        p(f"[{time.strftime('%H:%M:%S')}] chunk {c+1}/{NCH} {time.perf_counter()-tc:.2f}s elapsed "
          f"{time.perf_counter()-T0:.0f}s RSS {rss():.0f} MB")
    if (c + 1) % 20 == 0 or c == NCH - 1:
        save_ckpt(c + 1)
    if time.perf_counter() - T0 > TBUDGET and c < NCH - 1:
        save_ckpt(c + 1)
        p(f"time budget reached; checkpoint at chunk {c+1}/{NCH}; rerun to resume")
        sys.exit(3)

np.savez(os.path.join(OUT, "c5r_screen_final.npz"), **acc, **{"z_" + k: v for k, v in zobs.items()},
         nullhits_f=np.array(nullhits[0], np.int64), nullhits_b=np.array(nullhits[1], np.int64), conv_index=CI,
         cellAB=cellAB, cellA=cellA, cellHR=cellHR, M0=M0, y=y,
         **{f"Yt_{a}": AN[a]["Yt"].astype(np.float32) for a in ("P",)},
         **{f"D_{a}": AN[a]["D"] for a in AN}, **{f"CQ_{a}": AN[a]["CQ"] for a in AN},
         **{f"CW_{a}": AN[a]["CW"] for a in AN})
p(f"DONE screen {time.perf_counter()-T0:.0f}s; nan z remaining (P_adj): {int(np.isnan(zobs['P_adj']).sum())}; "
  f"peak RSS {rss():.0f} MB")
