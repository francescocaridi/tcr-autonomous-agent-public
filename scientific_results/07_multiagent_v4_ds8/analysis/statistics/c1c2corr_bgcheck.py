"""D11 E1 follow-up (verification only): reconcile the c2 statistic cited by D7 E1
("per-10^5 burden of the incidence-matched background falls with log size, Spearman -0.68 in negatives";
c2_characterise.log, BG_up) with the bin-level elasticities in c1c2corr_thin_sizecheck.

Recomputes, directly from the incidence checkpoint, per-repertoire hits for the background column sets BG_up (870)
and BG_dn (80) saved by c2_screen.py (c2_cache/c2_candidates.npz), plus a same-size random column sample from the
same incidence window drawn with a fixed seed (label-free), and reports within-NEG Spearman of the per-1e5 burden
with log10 n_rows and the elasticity d ln(hits+0.5)/d ln n. No label-association statistic is computed.
Output: printed + appended log work/statistics/c1c2corr_bgcheck.log; results/statistics/c1c2corr_bgcheck.json
"""
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

sys.path.insert(0, "/workspace/work/statistics")
from c2_common import CACHE, basic, load_meta  # noqa: E402

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
LOG = open(os.path.join(WORK, "c1c2corr_bgcheck.log"), "a")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


p(f"\n===== c1c2corr_bgcheck.py | start {time.strftime('%Y-%m-%dT%H:%M:%S')} =====")
meta, summ = load_meta()
y, grp, age, n_rows = basic(meta, summ)
N = len(y)
neg = ~y
lg = np.log10(n_rows.astype(float))
z = np.load(os.path.join(CACHE, "c2_incidence_ge5.npz"))
idx = z["idx"]
cnt = z["col_count"].astype(np.int64)
starts = np.zeros(len(cnt), np.int64)
np.cumsum(cnt[:-1], out=starts[1:])
cz = np.load(os.path.join(CACHE, "c2_candidates.npz"))


def hits(cols):
    segs = [idx[starts[c]:starts[c] + cnt[c]].astype(np.int64) for c in cols]
    return np.bincount(np.concatenate(segs), minlength=N)


def summary(cols, tag):
    h = hits(cols)
    b = h / n_rows * 1e5
    rho = stats.spearmanr(lg[neg], b[neg])
    sl = np.polyfit(np.log(n_rows[neg].astype(float)), np.log(h[neg] + 0.5), 1)[0]
    r = dict(n_cols=int(len(cols)), median_incidence=float(np.median(cnt[cols])),
             mean_hits_NEG=float(h[neg].mean()), spearman_burden_vs_log10size_NEG=float(rho[0]),
             spearman_p=float(rho[1]), elasticity_hits_vs_size_NEG=float(sl))
    p(f"  {tag:28s} " + json.dumps(r))
    return r


out = {}
for k in ("BG_up", "BG_dn", "A_up", "A_dn"):
    out[k] = summary(cz[k], k)
rng = np.random.default_rng(20261205 + 11001)
for k, lo, hi in (("random_inc_41_52", 41, 52), ("random_inc_20_99", 20, 99)):
    pool = np.flatnonzero((cnt >= lo) & (cnt <= hi))
    out[k] = summary(rng.choice(pool, 870, replace=False), k + "_870cols")
out["note"] = ("A_up/A_dn are label-selected; their size relation is shown only for comparison with c2_characterise.log. "
               "BG_* and random_* column sets are label-free.")
with open(os.path.join(RES, "c1c2corr_bgcheck.json"), "w") as fh:
    json.dump(out, fh, indent=1)
p("done")
LOG.close()
