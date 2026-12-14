"""C3 label-free build (V4 DS8, delegation D8, cycle 3). NO LABELS ARE READ OR USED.

Size-equalised repertoires: exact uniform subsample, without replacement, of NMIN = min(n_rows) = 49,106 unique
junction_aa rows per repertoire; rng = np.random.default_rng([THIN_SEED, i]), THIN_SEED = 20261205 + 300 + rep.
Representations computed from the same subsample:
  R0  exact junction_aa incidence (columns with thinned incidence >= 5)
  RF  one-position-wildcard Hamming-1 families: key = (length L, position j, residues at all positions != j),
      j in [3, L-3) (0-based; the first 3 and last 3 residues are never wildcarded). All members of a family are
      pairwise Hamming-1 (same length, differ only at j). Occupancy = number of repertoires with >= 1 member.
      Per family: occ, max_inc = largest exact (thinned) incidence of any member ("dominant member"),
      gain g = occ - max_inc (repertoires occupying the family only through non-dominant members),
      n_mem = number of distinct members, motif string ('.' at j) and dominant member string.
  Within-repertoire convergence: per repertoire, number of subsampled sequences having >= 1 within-repertoire
      Hamming-1 neighbour differing at a central position, and number of such pairs.
Hashing: Zobrist (XOR of per-(length, position, residue) random 64-bit words, seed 20261205 + 301).
Family identity = top 44 bits of the masked 64-bit hash within each (L, j) stratum.

Usage: python c3_build.py probe|build [--limit N] [--rep K] [--kocc 10] [--gmin 3] [--jmax 0.8]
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
CACHE = os.path.join(WORK, "c3_cache")
os.makedirs(CACHE, exist_ok=True)
W = 27
AA = "ACDEFGHIKLMNPQRSTVWY"
MODE = sys.argv[1]
assert MODE in ("probe", "build")


def arg(name, default, typ):
    return typ(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


LIMIT = arg("--limit", None, int)
REP = arg("--rep", 0, int)
KOCC = arg("--kocc", 10, int)
GMIN = arg("--gmin", 3, int)
JMAX = arg("--jmax", 0.8, float)
THIN_SEED = 20261205 + 300 + REP
Z_SEED = 20261205 + 301
tag = f"{MODE}_rep{REP}" + (f"_limit{LIMIT}" if LIMIT else "")
LOG = open(os.path.join(WORK, f"c3_build_{tag}.log"), "w")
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
NMIN = int(n_rows.min())
if LIMIT:
    meta = meta[:LIMIT]
NREP = len(meta)
NT = NREP * NMIN
p(f"mode {MODE} rep {REP} THIN_SEED {THIN_SEED} limit {LIMIT} NMIN {NMIN} NREP {NREP} NT {NT:,} "
  f"filter kocc>={KOCC} g>={GMIN} max_inc/occ<={JMAX}")

LUT = np.full(256, 27, np.uint8)
for k, c in enumerate(AA):
    LUT[ord(c)] = k
for k, c in enumerate("BJOUXZ*"):
    LUT[ord(c)] = 20 + k
DEC = np.frombuffer((AA + "BJOUXZ*?????").encode(), np.uint8)

CODES = np.full((W, NT), 31, np.uint8)
LEN = np.zeros(NT, np.uint8)
jj = np.arange(W)
nonstd = 0
t_read = 0.0
for i, m in enumerate(meta):
    ta = time.perf_counter()
    with open(os.path.join(DATA, m["filename"]), "rb") as fh:
        raw = fh.read()
    t_read += time.perf_counter() - ta
    lines = raw.decode("utf-8").split("\n")
    del raw
    assert lines[0].split("\t")[0] == "junction_aa"
    body = lines[1:]
    while body and body[-1] == "":
        body.pop()
    junc = [x.partition("\t")[0] for x in body]
    del lines, body
    n = len(junc)
    assert n == n_rows[i], (i, n, n_rows[i])
    rng = np.random.default_rng([THIN_SEED, i])
    sel = np.sort(rng.choice(n, NMIN, replace=False))
    js = [junc[k] for k in sel]
    del junc
    b = np.frombuffer("".join(js).encode("ascii"), np.uint8)
    ln = np.fromiter(map(len, js), np.int64, NMIN)
    assert ln.max() <= W
    off = np.zeros(NMIN, np.int64)
    np.cumsum(ln[:-1], out=off[1:])
    valid = jj[None, :] < ln[:, None]
    blk = np.full((NMIN, W), 31, np.uint8)
    blk[valid] = LUT[b[(off[:, None] + jj[None, :])[valid]]]
    nonstd += int((blk[valid] >= 20).sum())
    CODES[:, i * NMIN:(i + 1) * NMIN] = blk.T
    LEN[i * NMIN:(i + 1) * NMIN] = ln
    if (i + 1) % 100 == 0 or i + 1 == NREP:
        el = time.perf_counter() - T0
        p(f"[{i+1}/{NREP}] elapsed {el:.0f}s read {t_read:.0f}s eta {el/(i+1)*(NREP-i-1):.0f}s maxrss {rss():.0f}MB")
p(f"pass done {time.perf_counter()-T0:.1f}s; non-standard residues {nonstd}; length hist "
  f"{dict(zip(*[x.tolist() for x in np.unique(LEN, return_counts=True)]))}")

rz = np.random.default_rng(Z_SEED)
Zf = rz.integers(0, np.iinfo(np.uint64).max, size=(W + 1) * W * 32, dtype=np.uint64, endpoint=True)
ZW = rz.integers(0, np.iinfo(np.uint64).max, size=(W + 1, W), dtype=np.uint64, endpoint=True)
U10, U20, M1023 = np.uint64(10), np.uint64(20), np.uint64(1023)

has_nb = np.zeros(NT, bool)
pairs_rep = np.zeros(NREP, np.float64)
inc_hist = np.zeros(NREP + 1, np.int64)
dup_exact = 0
R0 = dict(idx=[], cnt=[], key=[], length=[])
RF = dict(idx=[], occ=[], maxinc=[], nmem=[], nent=[], L=[], j=[], fhash=[], motif=[], dom=[])
# probe grid
GK, GG, GJ = [5, 10, 20], [1, 3, 5, 10], [1.0, 0.9, 0.8, 0.5]
grid_n = np.zeros((len(GK), len(GG), len(GJ)), np.int64)
grid_nnz = np.zeros_like(grid_n)
grid_novel = np.zeros_like(grid_n)      # subset with max_inc < 5 (not testable as exact sequences)
occ_hist = np.zeros(NREP + 1, np.int64)
n_fam_total = 0
n_keys_total = 0
famhash_collision_check = 0


def decode(rowsel, L):
    """rowsel: global row indices -> (len, L) uint8 ASCII array."""
    return DEC[CODES[:L, rowsel].T]


for L in np.unique(LEN).tolist():
    tl = time.perf_counter()
    rows = np.flatnonzero(LEN == L)
    nL = rows.shape[0]
    rep = (rows // NMIN).astype(np.uint64)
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
    inc_hist += np.bincount(cnt, minlength=NREP + 1)[:NREP + 1]
    inc_row = np.empty(nL, np.uint64)
    inc_row[o] = np.repeat(cnt, cnt).astype(np.uint64)
    kc = cnt >= 5
    if MODE == "build" and kc.any():
        R0["idx"].append((ks[np.repeat(kc, cnt)] & M1023).astype(np.uint16))
        R0["cnt"].append(cnt[kc].astype(np.int32))
        R0["key"].append(hs[st[kc]])
        R0["length"].append(np.full(int(kc.sum()), L, np.uint8))
    del o, ks, hs, new, st, cnt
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
        incs = (fs & M1023).astype(np.int32)
        mx = np.maximum.reduceat(incs, fst)
        nmem = np.add.reduceat(1.0 / incs, fst)
        # within-repertoire Hamming-1 neighbours (runs of identical (family, repertoire))
        frst = np.flatnonzero(nfr)
        frlen = np.diff(frst, append=nL)
        multi = frlen >= 2
        if multi.any():
            has_nb[rows[o[np.repeat(multi, frlen)]]] = True
            rr = (fs[frst[multi]] >> U10) & M1023
            pairs_rep += np.bincount(rr.astype(np.int64), weights=frlen[multi] * (frlen[multi] - 1) / 2.0,
                                     minlength=NREP)
        g = occ - mx
        nfamL += fst.shape[0]
        occ_hist += np.bincount(occ, minlength=NREP + 1)[:NREP + 1]
        if MODE == "probe":
            for a, k_ in enumerate(GK):
                mk_ = occ >= k_
                for b_, g_ in enumerate(GG):
                    mg = mk_ & (g >= g_)
                    for c, jm in enumerate(GJ):
                        sel_ = mg & (mx <= jm * occ)
                        grid_n[a, b_, c] += int(sel_.sum())
                        grid_nnz[a, b_, c] += int(occ[sel_].sum())
                        grid_novel[a, b_, c] += int((sel_ & (mx < 5)).sum())
        else:
            keep = (occ >= KOCC) & (g >= GMIN) & (mx <= JMAX * occ)
            if keep.any():
                kr = np.repeat(keep, nent)
                RF["idx"].append(((fs[kr & nfr] >> U10) & M1023).astype(np.uint16))
                RF["occ"].append(occ[keep].astype(np.int32))
                RF["maxinc"].append(mx[keep].astype(np.int32))
                RF["nmem"].append(np.rint(nmem[keep]).astype(np.int32))
                RF["nent"].append(nent[keep].astype(np.int32))
                nk = int(keep.sum())
                RF["L"].append(np.full(nk, L, np.uint8))
                RF["j"].append(np.full(nk, j, np.uint8))
                RF["fhash"].append(fam[fst[keep]])
                # motif from the first entry of each kept family; dominant member = first entry with inc == max
                first_rows = rows[o[fst[keep]]]
                mot = np.zeros((nk, W), np.uint8)
                mot[:, :L] = decode(first_rows, L)
                mot[:, j] = ord(".")
                RF["motif"].append(mot.view(f"S{W}").ravel())
                famidx = np.repeat(np.arange(fst.shape[0]), nent)
                ismax = kr & (incs == np.repeat(mx, nent))
                pos_ = np.flatnonzero(ismax)
                _, firstpos = np.unique(famidx[pos_], return_index=True)
                dom_rows = rows[o[pos_[firstpos]]]
                dm = np.zeros((nk, W), np.uint8)
                dm[:, :L] = decode(dom_rows, L)
                RF["dom"].append(dm.view(f"S{W}").ravel())
                del kr, famidx, ismax, pos_
        del o, fs, fam, nf, nfr, fst, nent, occ, incs, mx, nmem, frst, frlen, multi, g
    n_fam_total += nfamL
    n_keys_total += nL * max(0, L - 6)
    p(f"  L={L}: rows {nL:,}; masked keys {nL*max(0, L-6):,}; families {nfamL:,}; {time.perf_counter()-tl:.1f}s; "
      f"maxrss {rss():.0f}MB")
    del rows, rep, sub, H, inc_row

rep_ids = np.array([m["repertoire_id"] for m in meta])
nb_frac = np.bincount((np.arange(NT) // NMIN), weights=has_nb, minlength=NREP) / NMIN
out = dict(mode=MODE, rep=REP, thin_seed=THIN_SEED, z_seed=Z_SEED, nmin=NMIN, nrep=NREP, nt=NT, nonstd=nonstd,
           dup_exact_same_rep=dup_exact, n_families_all=int(n_fam_total), n_masked_keys=int(n_keys_total),
           exact_inc_ge={k: int(inc_hist[k:].sum()) for k in (1, 2, 5, 10, 50)},
           fam_occ_ge={k: int(occ_hist[k:].sum()) for k in (1, 2, 5, 10, 20, 50, 100, 450)},
           within_rep_nb_frac=dict(min=float(nb_frac.min()), median=float(np.median(nb_frac)), max=float(nb_frac.max())),
           filter=dict(kocc=KOCC, gmin=GMIN, jmax=JMAX))
p("exact incidence >= k:", out["exact_inc_ge"], "| same-rep exact-key duplicates:", dup_exact)
p("family occupancy >= k:", out["fam_occ_ge"], "| total families", n_fam_total, "| masked keys", n_keys_total)
p("within-repertoire neighbour fraction:", out["within_rep_nb_frac"])
if MODE == "probe":
    grid = []
    for a, k_ in enumerate(GK):
        for b_, g_ in enumerate(GG):
            for c, jm in enumerate(GJ):
                grid.append(dict(kocc=k_, gmin=g_, jmax=jm, n_fam=int(grid_n[a, b_, c]), nnz=int(grid_nnz[a, b_, c]),
                                 n_novel_maxinc_lt5=int(grid_novel[a, b_, c])))
                p(f"  grid occ>={k_:2d} g>={g_:2d} max_inc/occ<={jm:.1f}: families {grid_n[a,b_,c]:>11,} "
                  f"nnz {grid_nnz[a,b_,c]:>13,} novel(max_inc<5) {grid_novel[a,b_,c]:>10,}")
    out["grid"] = grid
else:
    cat = lambda d, k: np.concatenate(d[k]) if d[k] else np.array([])
    np.savez(os.path.join(CACHE, f"c3_R0_rep{REP}.npz"), idx=cat(R0, "idx"), col_count=cat(R0, "cnt"),
             col_key=cat(R0, "key"), col_len=cat(R0, "length"), rep_ids=rep_ids, nmin=NMIN)
    np.savez(os.path.join(CACHE, f"c3_RF_rep{REP}.npz"), idx=cat(RF, "idx"), col_count=cat(RF, "occ"),
             maxinc=cat(RF, "maxinc"), nmem=cat(RF, "nmem"), nent=cat(RF, "nent"), L=cat(RF, "L"), j=cat(RF, "j"),
             fhash=cat(RF, "fhash"), motif=cat(RF, "motif"), dom=cat(RF, "dom"), rep_ids=rep_ids, nmin=NMIN,
             kocc=KOCC, gmin=GMIN, jmax=JMAX)
    np.savez(os.path.join(CACHE, f"c3_withinrep_rep{REP}.npz"), nb_frac=nb_frac, pairs=pairs_rep, rep_ids=rep_ids)
    out["R0_ncol"] = int(sum(len(x) for x in R0["cnt"]))
    out["R0_nnz"] = int(sum(len(x) for x in R0["idx"]))
    out["RF_ncol"] = int(sum(len(x) for x in RF["occ"]))
    out["RF_nnz"] = int(sum(len(x) for x in RF["idx"]))
    p(f"R0: {out['R0_ncol']:,} columns, {out['R0_nnz']:,} nnz | RF: {out['RF_ncol']:,} families, {out['RF_nnz']:,} nnz")
out["runtime_s"] = time.perf_counter() - T0
out["peak_rss_mb"] = rss()
with open(os.path.join(CACHE, f"c3_build_{tag}.json"), "w") as fh:
    json.dump(out, fh, indent=1)
p(f"TOTAL {time.perf_counter()-T0:.1f}s peak RSS {rss():.0f}MB")
