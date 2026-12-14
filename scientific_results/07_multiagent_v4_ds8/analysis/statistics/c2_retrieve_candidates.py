"""C2 pass 2 (V4 DS8, D4): targeted retrieval of junction strings and V/J calls for candidate and background
columns (keys from c2_cache/c2_candidates.npz). Same hashing as pass 1 (PYTHONHASHSEED=0, same interpreter).
Output: work/statistics/c2_cache/c2_retrieved_rows.tsv (col, row, junction_aa, v_call, j_call, templates)
        work/statistics/c2_retrieve_candidates.log
Templates are copied for completeness only; they are not interpreted as abundance.
"""
import os
import sys

if os.environ.get("PYTHONHASHSEED") != "0":
    os.environ["PYTHONHASHSEED"] = "0"
    os.execv(sys.executable, [sys.executable] + sys.argv)

import csv
import resource
import time

import numpy as np

DATA = "/workspace/data/ds8"
WORK = "/workspace/work/statistics"
CACHE = os.path.join(WORK, "c2_cache")
LOG = open(os.path.join(WORK, "c2_retrieve_candidates.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


z = np.load(os.path.join(CACHE, "c2_candidates.npz"))
allc = z["allc"]
keys = z["keys"].astype(np.uint64)
order = np.argsort(keys)
tk = keys[order]
tc = allc[order]
p(f"targets: {len(tk)} columns; unique keys {len(np.unique(tk))}")
with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = list(csv.DictReader(fh))
MASK49 = np.uint64(0xFFFFFFFFFFFFFFFF ^ ((1 << 15) - 1))
out = open(os.path.join(CACHE, "c2_retrieved_rows.tsv"), "w")
out.write("col\trow\tjunction_aa\tv_call\tj_call\ttemplates\n")
nmatch = 0
for i, m in enumerate(meta):
    with open(os.path.join(DATA, m["filename"]), "rb") as fh:
        lines = fh.read().decode("utf-8").split("\n")
    body = lines[1:]
    while body and body[-1] == "":
        body.pop()
    junc = [x.partition("\t")[0] for x in body]
    n = len(junc)
    h = np.fromiter(map(hash, junc), dtype=np.int64, count=n).view(np.uint64)
    ln = np.fromiter(map(len, junc), dtype=np.uint64, count=n)
    k = ((h & MASK49) >> np.uint64(10)) | ln
    pos = np.searchsorted(tk, k)
    pos[pos == len(tk)] = 0
    hit = np.flatnonzero(tk[pos] == k)
    for r in hit:
        f = body[r].rstrip("\r").split("\t")
        out.write(f"{tc[pos[r]]}\t{i}\t{f[0]}\t{f[1]}\t{f[2]}\t{f[4]}\n")
    nmatch += len(hit)
    if (i + 1) % 100 == 0 or i + 1 == len(meta):
        p(f"[{i+1}/{len(meta)}] matched rows {nmatch:,} elapsed {time.perf_counter()-T0:.0f}s")
out.close()
p(f"DONE {time.perf_counter()-T0:.1f}s; matched rows {nmatch:,}; expected (sum incidence) unknown here; "
  f"peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f} MB")
