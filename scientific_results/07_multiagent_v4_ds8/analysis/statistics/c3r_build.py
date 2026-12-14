"""C3r label-free build (V4 DS8, D12, cycle 3). NO LABELS ARE READ (metadata: repertoire_id, filename only).

Frozen plan: /workspace/work/statistics/c3_plan_FROZEN.md (sections 2-3).
- Template-level binomial rarefaction to T* = min total templates: c' ~ Binomial(c, T*/T_i); keep rows with c' >= 1.
  rng = default_rng([SEED+3100, i]).
- One-position-wildcard Hamming-1 families: key (L, j, residues != j), j in [3, L-3). V/J not used.
- Kept families: KMIN <= occ <= NREP-KMARG and max_inc <= 0.8*occ (FAM_LOOSE); conv flag = max_inc <= 0.5*occ (FAM_CONV).
- Within-repertoire convergence accumulators (H2): O_i, E_raw_i, and the no-expanded-run versions.
- PC2 target families (CAWSRDSGSGNTIYF), stored regardless of filters.
Usage: python c3r_build.py [--limit N] [--kmin 10] [--kmarg 10]
"""
import csv
import json
import os
import resource
import sys
import time

import numpy as np

DATA = "/workspace/data/ds8"
WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE = os.path.join(WORK, "c3r_cache")
os.makedirs(CACHE, exist_ok=True)
SEED = 20261205
W = 27
AA = "ACDEFGHIKLMNPQRSTVWY"
TARGET = "CAWSRDSGSGNTIYF"


def arg(name, default, typ):
    return typ(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


LIMIT = arg("--limit", None, int)
KMIN = arg("--kmin", 10, int)
KMARG = arg("--kmarg", 10, int)
tag = "_full" if LIMIT is None else f"_limit{LIMIT}_k{KMIN}"
LOG = open(os.path.join(WORK, f"c3r_build{tag}.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = [dict(repertoire_id=m["repertoire_id"], filename=m["filename"]) for m in csv.DictReader(fh)]
with open(os.path.join(RES, "c1_repertoire_summary.tsv"), newline="") as fh:
    summ = list(csv.DictReader(fh, delimiter="\t"))
assert [m["repertoire_id"] for m in meta] == [s["repertoire_id"] for s in summ]
n_rows = np.array([int(s["n_rows"]) for s in summ])
T_tot = np.array([int(float(s["total_templates"])) for s in summ])
TSTAR = int(T_tot.min())
if LIMIT:
    meta = meta[:LIMIT]
NREP = len(meta)
KMAX = NREP - KMARG
CAP = NREP * (TSTAR + 2000)
p(f"c3r_build tag {tag} NREP {NREP} T* {TSTAR} KMIN {KMIN} KMAX {KMAX} capacity {CAP:,}")

LUT = np.full(256, 27, np.uint8)
for k, c in enumerate(AA):
    LUT[ord(c)] = k
for k, c in enumerate("BJOUXZ*"):
    LUT[ord(c)] = 20 + k
DEC = np.frombuffer((AA + "BJOUXZ*?????").encode(), np.uint8)

CODES = np.empty((W, CAP), np.uint8)
LEN = np.empty(CAP, np.uint8)
REP = np.empty(CAP, np.uint16)
TPL = np.empty(CAP, np.uint32)
n_rare = np.zeros(NREP, np.int64)
t_rare = np.zeros(NREP, np.int64)
jj = np.arange(W)
off = 0
nonstd = 0
t_read = 0.0
for i, m in enumerate(meta):
    ta = time.perf_counter()
    with open(os.path.join(DATA, m["filename"]), "rb") as fh:
        raw = fh.read()
    t_read += time.perf_counter() - ta
    data = np.frombuffer(raw, np.uint8)
    h_end = int(np.argmax(data == 10))
    assert raw[:h_end].decode() == "junction_aa\tv_call\tj_call\td_call\ttemplates", raw[:h_end]
    body = data[h_end + 1:]
    if body.shape[0] and body[-1] != 10:
        body = np.concatenate([body, np.array([10], np.uint8)])
    nl = np.flatnonzero(body == 10)
    tabs = np.flatnonzero(body == 9)
    n = nl.shape[0]
    assert tabs.shape[0] == 4 * n and n == n_rows[i], (i, n, tabs.shape[0], n_rows[i])
    tabs = tabs.reshape(n, 4)
    ls = np.empty(n, np.int64)
    ls[0] = 0
    ls[1:] = nl[:-1] + 1
    assert (tabs[:, 0] >= ls).all() and (tabs[:, 0] < nl).all()
    assert not (body[nl - 1] == 13).any()
    # templates (last field)
    st = tabs[:, 3] + 1
    nd = nl - st
    assert nd.min() >= 1 and nd.max() <= 9
    tv = np.zeros(n, np.int64)
    for d in range(int(nd.max())):
        mk = nd > d
        dig = body[st[mk] + d].astype(np.int64) - 48
        assert ((dig >= 0) & (dig <= 9)).all()
        tv[mk] = tv[mk] * 10 + dig
    assert tv.min() >= 1 and int(tv.sum()) == T_tot[i], (i, tv.sum(), T_tot[i])
    # rarefaction
    rng = np.random.default_rng([SEED + 3100, i])
    pi = TSTAR / T_tot[i]
    cr = tv if pi >= 1.0 else rng.binomial(tv, pi)
    keep = np.flatnonzero(cr >= 1)
    nk = keep.shape[0]
    ln = (tabs[keep, 0] - ls[keep]).astype(np.int64)
    assert ln.min() >= 1 and ln.max() <= W
    valid = jj[None, :] < ln[:, None]
    blk = np.full((nk, W), 31, np.uint8)
    blk[valid] = LUT[body[(ls[keep][:, None] + jj[None, :])[valid]]]
    nonstd += int((blk[valid] >= 20).sum())
    assert off + nk <= CAP
    CODES[:, off:off + nk] = blk.T
    LEN[off:off + nk] = ln
    REP[off:off + nk] = i
    TPL[off:off + nk] = cr[keep]
    n_rare[i] = nk
    t_rare[i] = int(cr.sum())
    off += nk
    del raw, data, body, nl, tabs, ls, st, nd, tv, cr, keep, ln, valid, blk
    if (i + 1) % 100 == 0 or i + 1 == NREP:
        el = time.perf_counter() - T0
        p(f"[{i+1}/{NREP}] rows kept so far {off:,} elapsed {el:.0f}s read {t_read:.0f}s maxrss {rss():.0f}MB")
NT = off
CODES = CODES[:, :NT]
LEN = LEN[:NT]
REP = REP[:NT]
TPL = TPL[:NT]
p(f"rarefaction done: NT {NT:,}; n_rare min/med/max {n_rare.min()}/{int(np.median(n_rare))}/{n_rare.max()}; "
  f"templates kept min/med/max {t_rare.min()}/{int(np.median(t_rare))}/{t_rare.max()}; nonstd residues {nonstd}; "
  f"{time.perf_counter()-T0:.0f}s")

rz = np.random.default_rng(SEED + 3800)
Zf = rz.integers(0, np.iinfo(np.uint64).max, size=(W + 1) * W * 32, dtype=np.uint64, endpoint=True)
ZW = rz.integers(0, np.iinfo(np.uint64).max, size=(W + 1, W), dtype=np.uint64, endpoint=True)
U10, U20, M1023 = np.uint64(10), np.uint64(20), np.uint64(1023)

O = np.zeros(NREP)
E_raw = np.zeros(NREP)
O_ne = np.zeros(NREP)
E_ne = np.zeros(NREP)
has_nb = np.zeros(NT, bool)
dup_exact = 0
collide_fam = 0
inc_hist = np.zeros(NREP + 2, np.int64)
occ_hist = np.zeros(NREP + 2, np.int64)
F = dict(idx=[], occ=[], maxinc=[], nmem=[], nent=[], L=[], j=[], motif=[], dom=[])
PC2 = []
tgt = np.array([LUT[ord(c)] for c in TARGET], np.int64)


def decode(rowsel, L):
    return DEC[CODES[:L, rowsel].T]


for L in range(7, W + 1):
    tl = time.perf_counter()
    rows = np.flatnonzero(LEN == L)
    nL = rows.shape[0]
    if nL == 0:
        continue
    rep = REP[rows].astype(np.uint64)
    sub = CODES[:L, rows]
    base = L * W * 32
    H = np.zeros(nL, np.uint64)
    for j in range(L):
        H ^= Zf[base + j * 32 + sub[j].astype(np.int64)]
    kex = ((H >> U10) << U10) | rep
    o = np.argsort(kex)
    ks = kex[o]
    del kex
    hs = ks >> U10
    new = np.empty(nL, bool)
    new[0] = True
    np.not_equal(hs[1:], hs[:-1], out=new[1:])
    dup_exact += int(np.sum(~new[1:] & ((ks[1:] & M1023) == (ks[:-1] & M1023))))
    st = np.flatnonzero(new)
    cnt = np.diff(st, append=nL)
    inc_hist += np.bincount(cnt, minlength=NREP + 2)[:NREP + 2]
    inc_row = np.empty(nL, np.uint64)
    inc_row[o] = np.repeat(cnt, cnt).astype(np.uint64)
    del o, ks, hs, new, st, cnt
    tgt_H = None
    if L == len(TARGET):
        tgt_H = np.uint64(0)
        for j in range(L):
            tgt_H ^= Zf[base + j * 32 + int(tgt[j])]
    nfamL = 0
    for j in range(3, L - 3):
        mk = H ^ Zf[base + j * 32 + sub[j].astype(np.int64)] ^ ZW[L, j]
        fk = ((mk >> U20) << U20) | (rep << U10) | np.minimum(inc_row, M1023)
        del mk
        o = np.argsort(fk)
        fs = fk[o]
        del fk
        fam = fs >> U20
        nf = np.empty(nL, bool)
        nf[0] = True
        np.not_equal(fam[1:], fam[:-1], out=nf[1:])
        fr = fs >> U10
        nfr = np.empty(nL, bool)
        nfr[0] = True
        np.not_equal(fr[1:], fr[:-1], out=nfr[1:])
        del fr
        fst = np.flatnonzero(nf)
        nent = np.diff(fst, append=nL)
        occ = np.add.reduceat(nfr.astype(np.int32), fst)
        incs = (fs & M1023).astype(np.int64)
        mx = np.maximum.reduceat(incs, fst)
        nmem = np.add.reduceat(1.0 / incs, fst)
        erep = ((fs >> U10) & M1023).astype(np.int64)
        # within-repertoire runs of identical (family, repertoire)
        frst = np.flatnonzero(nfr)
        frlen = np.diff(frst, append=nL)
        run_e = np.repeat(frlen, frlen)
        nent_e = np.repeat(nent, nent)
        win = (run_e - 1).astype(np.float64)
        bg = ((nent_e - run_e) - (incs - 1)).astype(np.float64)
        O += np.bincount(erep, weights=win, minlength=NREP)
        E_raw += np.bincount(erep, weights=bg, minlength=NREP)
        tpl_e = TPL[rows[o]]
        runmax = np.maximum.reduceat(tpl_e, frst)
        ok_e = np.repeat(runmax < 3, frlen)
        O_ne += np.bincount(erep[ok_e], weights=win[ok_e], minlength=NREP)
        E_ne += np.bincount(erep[ok_e], weights=bg[ok_e], minlength=NREP)
        multi = run_e >= 2
        if multi.any():
            has_nb[rows[o[multi]]] = True
        del run_e, nent_e, win, bg, tpl_e, runmax, ok_e, multi
        occ_hist += np.bincount(occ, minlength=NREP + 2)[:NREP + 2]
        nfamL += fst.shape[0]
        if tgt_H is not None:
            tkey = ((tgt_H ^ Zf[base + j * 32 + int(tgt[j])] ^ ZW[L, j]) >> U20)
            a = int(np.searchsorted(fam, tkey, side="left"))
            b = int(np.searchsorted(fam, tkey, side="right"))
            if b > a:
                ent = np.arange(a, b)
                reps_t = np.unique(erep[ent])
                mem_rows = rows[o[ent]]
                mems = sorted({bytes(x).decode() for x in decode(mem_rows, L)})
                PC2.append(dict(j=j, occ=int(reps_t.shape[0]), maxinc=int(incs[ent].max()), nent=int(b - a),
                                n_mem=len(mems), members=mems[:50], reps=reps_t.tolist()))
        keep = (occ >= KMIN) & (occ <= KMAX) & (mx <= 0.8 * occ)
        if keep.any():
            kr = np.repeat(keep, nent)
            krr = kr & nfr
            F["idx"].append(erep[krr].astype(np.uint16))
            F["occ"].append(occ[keep].astype(np.int32))
            F["maxinc"].append(mx[keep].astype(np.int32))
            F["nmem"].append(np.rint(nmem[keep]).astype(np.int32))
            F["nent"].append(nent[keep].astype(np.int32))
            nk = int(keep.sum())
            F["L"].append(np.full(nk, L, np.uint8))
            F["j"].append(np.full(nk, j, np.uint8))
            first_rows = rows[o[fst[keep]]]
            F["motif"].append(first_rows.astype(np.int64))
            famidx = np.repeat(np.arange(fst.shape[0]), nent)
            ismax = kr & (incs == np.repeat(mx, nent))
            pos_ = np.flatnonzero(ismax)
            _, firstpos = np.unique(famidx[pos_], return_index=True)
            dom_rows = rows[o[pos_[firstpos]]]
            F["dom"].append(dom_rows.astype(np.int64))
            # collision check: all entries of kept families share residues at positions != j with the first entry
            ent_rows = rows[o[kr]]
            first_e = np.repeat(first_rows, nent[keep])
            pos_chk = [q for q in range(L) if q != j]
            mism = np.zeros(ent_rows.shape[0], bool)
            for q in pos_chk:
                mism |= CODES[q, ent_rows] != CODES[q, first_e]
            if mism.any():
                fam_of_e = np.repeat(np.arange(nk), nent[keep])
                collide_fam += int(np.unique(fam_of_e[mism]).shape[0])
            del kr, krr, famidx, ismax, pos_, ent_rows, first_e, mism
        del o, fs, fam, nf, nfr, fst, nent, occ, incs, mx, nmem, erep, frst, frlen, keep
    p(f"  L={L}: rows {nL:,}; families {nfamL:,}; {time.perf_counter()-tl:.1f}s; maxrss {rss():.0f}MB")
    del rows, rep, sub, H, inc_row

rep_ids = np.array([m["repertoire_id"] for m in meta])
nb_frac = np.bincount(REP.astype(np.int64), weights=has_nb, minlength=NREP) / n_rare
cat = lambda k: np.concatenate(F[k]) if F[k] else np.array([])  # noqa: E731
occ_all = cat("occ")
mx_all = cat("maxinc")
conv = mx_all <= 0.5 * occ_all
# label-free cap ladder (frozen plan section 2)
ladder = [KMIN, 15, 20, 30, 50] if KMIN == 10 else [KMIN]
K_conv = next((k for k in ladder if int((conv & (occ_all >= k)).sum()) <= 4_000_000), ladder[-1])
K_loose = next((k for k in ladder if int((occ_all >= k).sum()) <= 8_000_000 and
                int(occ_all[occ_all >= k].sum()) <= 250_000_000), ladder[-1])
sel = (conv & (occ_all >= K_conv)) | (occ_all >= K_loose)
idx_all = cat("idx")
starts = np.zeros(occ_all.shape[0] + 1, np.int64)
np.cumsum(occ_all, out=starts[1:])
assert starts[-1] == idx_all.shape[0]
seg_keep = np.repeat(sel, occ_all)
Ls_sel, js_sel = cat("L")[sel], cat("j")[sel]
mrows, drows = cat("motif")[sel], cat("dom")[sel]
motif = np.zeros((mrows.shape[0], W), np.uint8)
dom = np.zeros((mrows.shape[0], W), np.uint8)
for L in np.unique(Ls_sel).tolist():
    q = np.flatnonzero(Ls_sel == L)
    motif[q, :L] = decode(mrows[q], L)
    dom[q, :L] = decode(drows[q], L)
motif[np.arange(motif.shape[0]), js_sel.astype(np.int64)] = ord(".")
out_fam = dict(idx=idx_all[seg_keep], occ=occ_all[sel], maxinc=mx_all[sel], nmem=cat("nmem")[sel],
               nent=cat("nent")[sel], L=Ls_sel, j=js_sel, conv=(conv & (occ_all >= K_conv))[sel],
               loose=(occ_all >= K_loose)[sel], motif=motif.view(f"S{W}").ravel(), dom=dom.view(f"S{W}").ravel())
np.savez(os.path.join(CACHE, f"c3r_fam{tag}.npz"), **out_fam, rep_ids=rep_ids, K_conv=K_conv, K_loose=K_loose,
         tstar=TSTAR)
np.savez(os.path.join(CACHE, f"c3r_rep{tag}.npz"), rep_ids=rep_ids, n_rare=n_rare, t_rare=t_rare, O=O, E_raw=E_raw,
         O_ne=O_ne, E_ne=E_ne, nb_frac=nb_frac, NT=NT)
summary = dict(tag=tag, nrep=NREP, tstar=TSTAR, NT=int(NT), nonstd=nonstd, dup_exact_same_rep=dup_exact,
               collided_kept_families=collide_fam,
               n_rare=dict(min=int(n_rare.min()), median=float(np.median(n_rare)), max=int(n_rare.max())),
               exact_inc_ge={k: int(inc_hist[k:].sum()) for k in (1, 2, 5, 10, 50, 100)},
               fam_occ_ge={k: int(occ_hist[k:].sum()) for k in (1, 2, 5, 10, 20, 50, 100, 300)},
               kept_loose_k10=int(occ_all.shape[0]), kept_conv_k10=int(conv.sum()),
               ladder_counts={str(k): dict(conv=int((conv & (occ_all >= k)).sum()), loose=int((occ_all >= k).sum()),
                                           loose_nnz=int(occ_all[occ_all >= k].sum())) for k in ladder},
               K_conv=K_conv, K_loose=K_loose, saved_families=int(sel.sum()), saved_conv=int(out_fam["conv"].sum()),
               saved_nnz=int(out_fam["idx"].shape[0]), saved_conv_nnz=int(out_fam["occ"][out_fam["conv"]].sum()),
               nb_frac=dict(min=float(nb_frac.min()), median=float(np.median(nb_frac)), max=float(nb_frac.max())),
               pc2=[{k: v for k, v in d.items() if k != "reps"} for d in PC2])
with open(os.path.join(CACHE, f"c3r_pc2{tag}.json"), "w") as fh:
    json.dump(PC2, fh)
summary["runtime_s"] = time.perf_counter() - T0
summary["peak_rss_mb"] = rss()
with open(os.path.join(CACHE, f"c3r_build{tag}.json"), "w") as fh:
    json.dump(summary, fh, indent=1)
for k, v in summary.items():
    if k != "pc2":
        p(k, v)
for d in summary["pc2"]:
    p("PC2", d["j"], "occ", d["occ"], "maxinc", d["maxinc"], "n_mem", d["n_mem"], d["members"][:6])
p(f"TOTAL {time.perf_counter()-T0:.1f}s peak RSS {rss():.0f}MB")
