"""C4 addendum LABEL-FREE feasibility check (V4 DS8, D10, cycle 4, Statistics).

Purpose: before writing c4_addendum_PRE_FULL.md, quantify (without labels or metadata) how much of each repertoire's
central-window residue mass would be covered by a fixed-weight (direct-standardisation, DS) within-cell aromatic
deviation over VJL cells (primary cell definition).
Reads only work/statistics/c4_cache/c4_cells_full.npz and c1x_features_full.npz (for s_f). No labels, no metadata.
"""
import os
import resource
import sys
import time

import numpy as np

WORK = "/workspace/work/statistics"
LOG = open(os.path.join(WORK, "c4_addendum_lfcheck.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


z4 = np.load(os.path.join(WORK, "c4_cache", "c4_cells_full.npz"))
nV, nJ, NL, ND = len(z4["vvoc"]), len(z4["jvoc"]), int(z4["NL"]), int(z4["ND"])
N = len(z4["ids"])
NVJL = nV * nJ * NL
rep = z4["rep"].astype(np.int64)
cid = z4["keys"].astype(np.int64) // ND
recs = z4["recs"]
pair = rep * NVJL + cid
assert np.all(pair[1:] >= pair[:-1])
b = np.r_[0, np.flatnonzero(pair[1:] != pair[:-1]) + 1]
agg = np.add.reduceat(recs[:, [0, 1, 2, 3, 4]].astype(np.int64), b, axis=0)
up = pair[b]
del pair, recs, cid
r = (up // NVJL).astype(np.int64)
c = (up % NVJL).astype(np.int64)
n, M = agg[:, 0].astype(float), agg[:, 1].astype(float)
A = (agg[:, 2] + agg[:, 3] + agg[:, 4]).astype(float)
p(f"VJL pairs {len(c)}; maxRSS {rss():.0f} MB")

nrep_c = np.bincount(c, minlength=NVJL)          # repertoires with >=1 junction in cell
Mc = np.bincount(c, weights=M, minlength=NVJL)
Nc = np.bincount(c, weights=n, minlength=NVJL)
Ac = np.bincount(c, weights=A, minlength=NVJL)
Mr = np.bincount(r, weights=M, minlength=N)
tot = Mc.sum()
p(f"non-empty VJL cells (pooled): {int((nrep_c > 0).sum())}")
for frac in [1.0, 0.99, 0.95, 0.90]:
    thr = int(np.ceil(frac * N))
    core = nrep_c >= thr
    cov_pool = Mc[core].sum() / tot
    cov_r = np.bincount(r, weights=M * core[c], minlength=N) / Mr
    p(f"cells present in >= {thr} repertoires ({frac:.2f}): {int(core.sum())} cells; pooled residue coverage "
      f"{cov_pool:.3f}; per-repertoire coverage min {cov_r.min():.3f}, median {np.median(cov_r):.3f}, "
      f"max {cov_r.max():.3f}; min cell pooled n {int(Nc[core].min()) if core.any() else 0}")

# label-free spread of the DS deviation (LOO reference) for the strict core and for the support variant
z1 = np.load(os.path.join(WORK, "c1x_cache", "c1x_features_full.npz"))
aa = list(z1["aa"])
cen = z1["aa_cen_u"].astype(float)
f1 = (cen[:, aa.index("F")] + cen[:, aa.index("W")] + cen[:, aa.index("Y")]) / cen.sum(1)
s_f = float(np.std(f1, ddof=1))
wstar = Mc / tot                                   # fixed label-free standard weights (pooled residue share)
pi_loo = (Ac[c] - A) / np.maximum(Mc[c] - M, 1)
elig = (Nc[c] - n) >= 20
dev = A / M - pi_loo
for nm, sel in [("DS-core(all 908)", (nrep_c[c] >= N) & elig), ("DS-support(elig, own non-empty cells)", elig)]:
    num = np.bincount(r[sel], weights=(wstar[c] * dev)[sel], minlength=N)
    den = np.bincount(r[sel], weights=wstar[c][sel], minlength=N)
    d = num / den
    fds = np.bincount(r[sel], weights=(wstar[c] * A / M)[sel], minlength=N) / den
    p(f"{nm}: standard-weight mass per repertoire min {den.min():.3f} median {np.median(den):.3f}; "
      f"SD(d_DS)/s_f {np.std(d, ddof=1)/s_f:.3f}; mean d_DS {d.mean()*100:+.4f} pp; corr(d_DS, cycle-1 f) "
      f"{np.corrcoef(d, f1)[0, 1]:+.3f}; SD(f_DS)/s_f {np.std(fds, ddof=1)/s_f:.3f}")
p(f"done in {time.perf_counter()-T0:.1f}s; maxRSS {rss():.0f} MB")
