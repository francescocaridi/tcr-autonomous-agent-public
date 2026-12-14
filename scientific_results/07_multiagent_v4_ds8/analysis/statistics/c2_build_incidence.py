"""C2 pass 1 (V4 DS8, D4): label-free junction_aa incidence matrix, global incidence >= 5.

Key layout during sort (uint64): [49-bit SipHash prefix][5-bit junction length][10-bit repertoire index].
PYTHONHASHSEED=0 (re-exec) so hashes are reproducible (same interpreter as pass 2).
No labels are read or used here.

Usage: python c2_build_incidence.py [--limit N]
Output (full run): /workspace/work/statistics/c2_cache/c2_incidence_ge5.npz
  idx      uint16 [nnz]  repertoire row index (metadata order), grouped by column, ascending key
  col_count int32 [ncol] incidence of each column (number of repertoires)
  col_key  uint64 [ncol] (hash49 << 5) | length
  col_len  uint8  [ncol] junction length
  n_rows   int64  [908]  rows per repertoire
Log: /workspace/work/statistics/c2_build_incidence.log (or _test.log)
"""
import os
import sys

if os.environ.get("PYTHONHASHSEED") != "0":
    os.environ["PYTHONHASHSEED"] = "0"
    os.execv(sys.executable, [sys.executable] + sys.argv)

import csv
import json
import resource
import time

import numpy as np

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
CACHE = os.path.join(WORK, "c2_cache")
EXPECTED_TOTAL = 93_636_523
MIN_INC = 5

LIMIT = None
if "--limit" in sys.argv:
    LIMIT = int(sys.argv[sys.argv.index("--limit") + 1])
FULL = LIMIT is None
LOG = open(os.path.join(WORK, "c2_build_incidence.log" if FULL else "c2_build_incidence_test.log"), "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


T0 = time.perf_counter()
p("PYTHONHASHSEED", os.environ.get("PYTHONHASHSEED"), "limit", LIMIT, "python", sys.version.split()[0])
with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = list(csv.DictReader(fh))
if LIMIT:
    meta = meta[:LIMIT]
NREP = len(meta)
assert NREP <= 1024

keys = np.empty(EXPECTED_TOTAL if FULL else 200_000 * NREP, dtype=np.uint64)
fill = 0
n_rows = np.zeros(NREP, np.int64)
MASK49 = np.uint64(0xFFFFFFFFFFFFFFFF ^ ((1 << 15) - 1))
t_read = 0.0
maxlen = 0
for i, r in enumerate(meta):
    ta = time.perf_counter()
    with open(os.path.join(DATA, r["filename"]), "rb") as fh:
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
    n_rows[i] = n
    h = np.fromiter(map(hash, junc), dtype=np.int64, count=n).view(np.uint64)
    ln = np.fromiter(map(len, junc), dtype=np.uint64, count=n)
    m = int(ln.max())
    maxlen = max(maxlen, m)
    assert m <= 31
    packed = (h & MASK49) | (ln << np.uint64(10)) | np.uint64(i)
    keys[fill:fill + n] = packed
    fill += n
    del h, ln, packed, junc
    if (i + 1) % 50 == 0 or i + 1 == NREP:
        el = time.perf_counter() - T0
        p(f"[{i+1}/{NREP}] rows={fill:,} elapsed={el:.0f}s read={t_read:.0f}s "
          f"eta={el/(i+1)*(NREP-i-1):.0f}s maxrss={rss_mb():.0f}MB")
T_PASS = time.perf_counter() - T0
keys = keys[:fill]
N = fill
p(f"pass done: {NREP} files, {N:,} rows, {T_PASS:.1f}s, max junction length {maxlen}, maxrss={rss_mb():.0f}MB")
if FULL:
    assert N == EXPECTED_TOTAL, N

t1 = time.perf_counter()
keys.sort()
p(f"sort {time.perf_counter()-t1:.1f}s maxrss={rss_mb():.0f}MB")
idx = (keys & np.uint64(1023)).astype(np.uint16)
keys >>= np.uint64(10)
newgrp = np.empty(N, dtype=bool)
newgrp[0] = True
np.not_equal(keys[1:], keys[:-1], out=newgrp[1:])
dup_within = int(np.sum(~newgrp[1:] & (idx[1:] == idx[:-1])))
starts = np.flatnonzero(newgrp)
del newgrp
counts = np.diff(starts, append=N).astype(np.int32)
ncol_all = int(starts.shape[0])
inc_hist = np.bincount(counts)
p(f"grouping {time.perf_counter()-t1:.1f}s; distinct (hash49+len) {ncol_all:,}; same-repertoire duplicates "
  f"within a key (collisions) {dup_within}; maxrss={rss_mb():.0f}MB")
summary = {}
for k in (1, 2, 5, 10, 50, 100, 400, 800):
    sel = counts >= k
    summary[f">={k}"] = [int(sel.sum()), int(counts[sel].sum())]
    p(f"  incidence >= {k}: {int(sel.sum()):,} sequences, {int(counts[sel].sum()):,} occurrences")

# compare with c1 incidence histogram (54-bit hash without length)
cmp = None
if FULL:
    c1h = np.load(os.path.join(WORK, "c1_cache", "c1_incidence_hist.npy"))
    L = max(len(c1h), len(inc_hist))
    a = np.zeros(L, np.int64); a[:len(c1h)] = c1h
    b = np.zeros(L, np.int64); b[:len(inc_hist)] = inc_hist
    cmp = dict(c1_ncol=int(a[1:].sum()), c2_ncol=int(b[1:].sum()), abs_hist_diff=int(np.abs(a - b).sum()),
               c1_ge5=int(a[5:].sum()), c2_ge5=int(b[5:].sum()))
    p("cross-check vs c1 incidence histogram:", cmp)

keep = counts >= MIN_INC
rowmask = np.repeat(keep, counts)
idx_k = idx[rowmask]
del rowmask, idx
col_key = keys[starts[keep]].copy()
col_count = counts[keep].copy()
del keys, starts, counts
col_len = (col_key & np.uint64(31)).astype(np.uint8)
p(f"kept columns (incidence >= {MIN_INC}): {col_key.shape[0]:,}; nnz {idx_k.shape[0]:,}; maxrss={rss_mb():.0f}MB")
# per-repertoire nnz in kept columns
rep_nnz = np.bincount(idx_k, minlength=NREP)
p(f"per-repertoire kept occurrences: min {rep_nnz.min()} median {np.median(rep_nnz):.0f} max {rep_nnz.max()}")

# verify n_rows vs c1 summary
if FULL:
    with open(os.path.join(RES, "c1_repertoire_summary.tsv"), newline="") as fh:
        summ = list(csv.DictReader(fh, delimiter="\t"))
    assert [s["repertoire_id"] for s in summ] == [m["repertoire_id"] for m in meta]
    c1n = np.array([int(s["n_rows"]) for s in summ])
    p("n_rows identical to c1_repertoire_summary:", bool(np.array_equal(c1n, n_rows)))
    os.makedirs(CACHE, exist_ok=True)
    np.savez(os.path.join(CACHE, "c2_incidence_ge5.npz"), idx=idx_k, col_count=col_count, col_key=col_key,
             col_len=col_len, n_rows=n_rows, rep_ids=np.array([m["repertoire_id"] for m in meta]))
    with open(os.path.join(CACHE, "c2_build_incidence.json"), "w") as fh:
        json.dump(dict(n_rep=NREP, total_rows=int(N), ncol_all=ncol_all, dup_within=dup_within,
                       incidence_summary=summary, c1_crosscheck=cmp, kept_cols=int(col_key.shape[0]),
                       kept_nnz=int(idx_k.shape[0]), max_len=maxlen, pass_s=T_PASS,
                       total_s=time.perf_counter() - T0, peak_rss_mb=rss_mb()), fh, indent=1)
p(f"TOTAL {time.perf_counter()-T0:.1f}s peak RSS {rss_mb():.0f}MB")
