"""C1x label-free feature extraction pass (V4 DS8, delegation D3, Statistics).

Reads every repertoire TSV once (read-only), fully vectorised with numpy, and stores per-repertoire
LABEL-FREE count representations for H1 (CDR3 length / amino-acid composition) and H2 (V/J usage):

  len_pl_u[r, L]      unique-sequence (incidence) counts of productive-like junctions by length L (0..31, 31 = >=31)
  len_pl_t[r, L]      template-weighted counts of the same (templates NOT interpreted as abundance)
  len_npl_u[r, L]     unique counts of non-productive-like junctions (not starting C or not ending F/W)
  aa_cen_u/t[r, a]    amino-acid counts in the CENTRAL junction region, positions [4, L-4) (0-based) of
                      productive-like junctions (drops C+3 N-terminal and 4 C-terminal residues); L>=9 only
  aa_cdr_u/t[r, a]    amino-acid counts in the IMGT CDR3 region (junction positions [1, L-1)) of productive-like
  vraw_pl[r, v]       raw v_call string counts among productive-like rows; vraw_all among all rows (verification)
  jraw_pl[r, j]       raw j_call string counts among productive-like rows
  vfj_len[r, f, j, L] unique counts of productive-like rows by V family x raw J x length (for V/J-adjusted length)
  n_rows, n_pl, tot_templates, sum_len_all (verification against the D2 audit)

productive-like (PL) := junction starts with 'C' and ends with 'F' or 'W' (the D2 audit showed only the 20
standard amino acids occur, no '*' / 'X').

Usage: python c1x_features_pass.py [limit]   (limit = number of files, for timing; default all 908)
"""
import csv
import os
import sys
import time

import numpy as np

DATA = "/workspace/data/ds8"
WORK = "/workspace/work/statistics"
CACHE = os.path.join(WORK, "c1x_cache")
C1CACHE = os.path.join(WORK, "c1_cache")
os.makedirs(CACHE, exist_ok=True)
LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else None
TAG = "full" if LIMIT is None else f"test{LIMIT}"
LOG = open(os.path.join(WORK, f"c1x_features_pass_{TAG}.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


AA = "ACDEFGHIKLMNPQRSTVWY"
AAIDX = np.full(256, -1, np.int64)
for k, c in enumerate(AA):
    AAIDX[ord(c)] = k
NL = 32  # length bins 0..31 (31 = >=31)

with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = list(csv.DictReader(fh))
ids = [m["repertoire_id"] for m in meta]
files = [m["filename"] for m in meta]
N = len(meta) if LIMIT is None else LIMIT

# vocabularies from the D2 cache headers (dataset-wide verified vocabularies); unexpected strings -> error
with open(os.path.join(C1CACHE, "c1_v_call_usage_counts.tsv")) as fh:
    VVOC = fh.readline().rstrip("\n").split("\t")[1:]
with open(os.path.join(C1CACHE, "c1_j_call_usage_counts.tsv")) as fh:
    JVOC = fh.readline().rstrip("\n").split("\t")[1:]
VIDX = {s: k for k, s in enumerate(VVOC)}
JIDX = {s: k for k, s in enumerate(JVOC)}


def v_family(s):
    """Documented V-call collapsing rule (frozen in c1x_plan_FROZEN.md)."""
    if s == "unknown":
        return "unknown"
    if "-or" in s:
        return "orphon"            # TCRBVxx-or09_02 orphon genes pooled
    if s.startswith("TCRBVA"):
        return "VA"                # TCRBVA / TCRBVA-01 pooled
    core = s[len("TCRBV"):]
    alts = core.split("/")
    fams = {a.split("-")[0] for a in alts}
    if len(fams) != 1:
        raise ValueError(f"cross-family slash call {s}")
    return "TCRBV" + fams.pop()


VFAMS = sorted({v_family(s) for s in VVOC})
VFAM_OF = np.array([VFAMS.index(v_family(s)) for s in VVOC])
nV, nJ, nF = len(VVOC), len(JVOC), len(VFAMS)
p(f"N files {N}; V raw {nV}; V families {nF}: {VFAMS}; J raw {nJ}")

out = dict(
    len_pl_u=np.zeros((N, NL), np.int64), len_pl_t=np.zeros((N, NL), np.int64),
    len_npl_u=np.zeros((N, NL), np.int64),
    aa_cen_u=np.zeros((N, 20), np.int64), aa_cen_t=np.zeros((N, 20), np.int64),
    aa_cdr_u=np.zeros((N, 20), np.int64), aa_cdr_t=np.zeros((N, 20), np.int64),
    vraw_pl=np.zeros((N, nV), np.int64), vraw_all=np.zeros((N, nV), np.int64),
    jraw_pl=np.zeros((N, nJ), np.int64),
    vfj_len=np.zeros((N, nF, nJ, NL), np.int32),
    n_rows=np.zeros(N, np.int64), n_pl=np.zeros(N, np.int64), tot_templates=np.zeros(N, np.int64),
    sum_len_all=np.zeros(N, np.int64),
)


def gather_strings(data, s, e, W):
    """Fixed-width byte gather of fields data[s:e] -> (n,) array of bytes strings (S{W})."""
    n = len(s)
    w = e - s
    if w.max() > W:
        raise ValueError("field too wide")
    idx = s[:, None] + np.arange(W)[None, :]
    m = np.arange(W)[None, :] < w[:, None]
    g = np.where(m, data[np.minimum(idx, len(data) - 1)], 0).astype(np.uint8)
    return np.ascontiguousarray(g).view(f"S{W}").reshape(n)


def region_counts(data, s, e, weights=None):
    """Sum of amino-acid counts over byte regions [s, e) (disjoint), optionally weighted per region."""
    keep = e > s
    s, e = s[keep], e[keep]
    if weights is not None:
        weights = weights[keep]
    delta = np.zeros(len(data) + 1, np.int64)
    if weights is None:
        delta[s] += 1
        delta[e] -= 1
    else:
        delta[s] += weights
        delta[e] -= weights
    wb = np.cumsum(delta)[:-1]
    sel = wb > 0
    aa = AAIDX[data[sel]]
    if (aa < 0).any():
        raise ValueError("non-standard character in junction region")
    return np.bincount(aa, weights=wb[sel], minlength=20).astype(np.int64)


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
    assert (tabs[:, 0] > starts).all() and (tabs[:, 3] < ends).all()
    n = len(starts)
    L = tabs[:, 0] - starts
    first = data[starts]
    last = data[tabs[:, 0] - 1]
    pl = (first == 67) & ((last == 70) | (last == 87))
    # templates (vectorised integer parse)
    ts, te = tabs[:, 3] + 1, ends
    tw = te - ts
    W = int(tw.max())
    idx = ts[:, None] + np.arange(W)[None, :]
    m = np.arange(W)[None, :] < tw[:, None]
    dig = np.where(m, data[np.minimum(idx, len(data) - 1)].astype(np.int64) - 48, 0)
    assert ((dig >= 0) & (dig <= 9)).all()
    pw = np.where(m, 10 ** np.clip(tw[:, None] - 1 - np.arange(W)[None, :], 0, None), 0)
    tmpl = (dig * pw).sum(1)
    assert (tmpl > 0).all()
    # V / J strings
    vs = gather_strings(data, tabs[:, 0] + 1, tabs[:, 1], 24)
    js = gather_strings(data, tabs[:, 1] + 1, tabs[:, 2], 16)
    vu, vinv = np.unique(vs, return_inverse=True)
    ju, jinv = np.unique(js, return_inverse=True)
    vmap = np.array([VIDX[x.decode()] for x in vu])
    jmap = np.array([JIDX[x.decode()] for x in ju])
    vi = vmap[vinv]
    ji = jmap[jinv]
    Lc = np.minimum(L, NL - 1)
    o = out
    o["n_rows"][i] = n
    o["n_pl"][i] = int(pl.sum())
    o["tot_templates"][i] = int(tmpl.sum())
    o["sum_len_all"][i] = int(L.sum())
    o["len_pl_u"][i] = np.bincount(Lc[pl], minlength=NL)
    o["len_pl_t"][i] = np.bincount(Lc[pl], weights=tmpl[pl], minlength=NL).astype(np.int64)
    o["len_npl_u"][i] = np.bincount(Lc[~pl], minlength=NL)
    o["vraw_all"][i] = np.bincount(vi, minlength=nV)
    o["vraw_pl"][i] = np.bincount(vi[pl], minlength=nV)
    o["jraw_pl"][i] = np.bincount(ji[pl], minlength=nJ)
    key = (VFAM_OF[vi[pl]] * nJ + ji[pl]) * NL + Lc[pl]
    o["vfj_len"][i] = np.bincount(key, minlength=nF * nJ * NL).reshape(nF, nJ, NL)
    sp, Lp, tp = starts[pl], L[pl], tmpl[pl]
    o["aa_cen_u"][i] = region_counts(data, sp + 4, sp + Lp - 4)
    o["aa_cen_t"][i] = region_counts(data, sp + 4, sp + Lp - 4, tp)
    o["aa_cdr_u"][i] = region_counts(data, sp + 1, sp + Lp - 1)
    o["aa_cdr_t"][i] = region_counts(data, sp + 1, sp + Lp - 1, tp)


ckpt = os.path.join(CACHE, f"c1x_features_{TAG}_partial.npz")
start_i = 0
if os.path.exists(ckpt):
    z = np.load(ckpt)
    start_i = int(z["n_done"])
    for k in out:
        out[k][:start_i] = z[k][:start_i]
    p(f"resuming from checkpoint at {start_i}")
tread = 0.0
for i in range(start_i, N):
    t = time.perf_counter()
    process(os.path.join(DATA, files[i]), i)
    tread += time.perf_counter() - t
    if (i + 1) % 100 == 0 or i + 1 == N:
        np.savez(ckpt, n_done=i + 1, **out)
        p(f"  {i+1}/{N} files, {tread:.1f}s processing, {time.perf_counter()-T0:.1f}s wall")

final = os.path.join(CACHE, f"c1x_features_{TAG}.npz")
np.savez(final, ids=np.array(ids[:N]), vvoc=np.array(VVOC), jvoc=np.array(JVOC), vfams=np.array(VFAMS),
         aa=np.array(list(AA)), **out)
os.remove(ckpt)

# ---- verification against D2 audit artifacts ----
summ = list(csv.DictReader(open("/workspace/results/statistics/c1_repertoire_summary.tsv"), delimiter="\t"))
vcache = list(csv.DictReader(open(os.path.join(C1CACHE, "c1_v_call_usage_counts.tsv")), delimiter="\t"))
bad = 0
for i in range(N):
    s = summ[i]
    assert s["repertoire_id"] == ids[i]
    ok = (int(s["n_rows"]) == out["n_rows"][i] and int(s["total_templates"]) == out["tot_templates"][i]
          and abs(float(s["junction_len_mean"]) - out["sum_len_all"][i] / out["n_rows"][i]) < 1e-3
          and all(int(vcache[i][v]) == out["vraw_all"][i, k] for k, v in enumerate(VVOC))
          and out["len_pl_u"][i].sum() + out["len_npl_u"][i].sum() == out["n_rows"][i])
    bad += (not ok)
p(f"verification vs D2 (n_rows, total_templates, mean length, raw V counts, PL+nonPL=rows): "
  f"{N - bad}/{N} repertoires match")
fnpl = 1 - out["n_pl"] / out["n_rows"]
p(f"frac non-productive-like: median {np.median(fnpl):.5f}, max {fnpl.max():.4f}")
p(f"done in {time.perf_counter()-T0:.1f}s; processing {tread:.1f}s; saved {final}")
