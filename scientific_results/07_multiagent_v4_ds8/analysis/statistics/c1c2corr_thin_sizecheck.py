"""D11 correction E1 (optional empirical check): is the cycle-2 R1-thin equaliser size-neutral?

Question: after R1-thin (keep each presence entry with prob n_min/n_i; drop columns with thinned incidence < 5;
exactly c2_common.Incidence.thin with rng default_rng(SEED=20261205), as used in c2_screen.py / c2_posthoc.py),
do per-repertoire hit counts still depend on repertoire size? A size-neutral equaliser should give flat
E[thinned hits | log size]. The reviewer (D7 E1) predicts DEcreasing thinned hits with size for public columns.

Design (fixed before running; no real-label association statistic is computed here):
- Columns: the c2 incidence >= 5 checkpoint (2,119,536 columns). Bins by ORIGINAL global incidence
  [5-9, 10-19, 20-49, 50-99, 100-199, >=200] (label-free); thinned hits additionally binned by THINNED incidence.
- Per repertoire and bin: original hits and thinned hits (thinned column must survive the >= 5 filter).
- PRIMARY population: negatives only (n=610). Rationale: label and size are associated (T1D about 1.11x larger), so
  in the pooled sample any genuine T1D-associated public-sequence excess would be absorbed into the size slope.
  Within negatives the slope reflects size/sampling (plus age/HLA variation among negatives). The label is used
  only to restrict the sample. SECONDARY: all 908 repertoires (fully label-free). SENSITIVITY: negatives with an
  age RCS adjustment (knots from negative ages), because age varies with public-sequence burden.
- Statistics per bin: Spearman(log10 n_rows, hits); OLS slope of ln(hits + 0.5) on log10 n_rows (HC3 95% CI);
  elasticity = slope / ln(10) (d ln hits / d ln n; size-neutral = 0 for thinned hits).
  Implied size-only T1D/NEG ratio of expected hits = exp(slope * dlog10), dlog10 = mean log10 n_rows T1D - NEG
  (descriptive use of the label for the size difference only).
- Reproduction check: number of thinned columns must equal 954,350 (c2_screen.log line 41).
Outputs: results/statistics/c1c2corr_thin_sizecheck.json and .tsv; log work/statistics/c1c2corr_thin_sizecheck.log
(append mode). Inherited files are only read.
"""
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json  # noqa: E402
import resource  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402
from c2_common import CACHE, SEED, basic, load_meta  # noqa: E402

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
LOG = open(os.path.join(WORK, "c1c2corr_thin_sizecheck.log"), "a")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


p(f"\n===== c1c2corr_thin_sizecheck.py | start {time.strftime('%Y-%m-%dT%H:%M:%S')} =====")
meta, summ = load_meta()
y, grp, age, n_rows = basic(meta, summ)
N = len(y)
z = np.load(os.path.join(CACHE, "c2_incidence_ge5.npz"))
p("npz arrays:", {k: (str(z[k].dtype), z[k].shape) for k in z.files if k in ("idx", "col_count", "n_rows")})
idx = z["idx"]
cnt = z["col_count"].astype(np.int64)
assert np.array_equal(np.asarray(z["n_rows"]).astype(np.int64), n_rows.astype(np.int64))
nnz = int(idx.shape[0])
assert nnz == int(cnt.sum())
starts = np.zeros(len(cnt), np.int64)
np.cumsum(cnt[:-1], out=starts[1:])
p(f"columns {len(cnt):,}; nonzeros {nnz:,}; maxrss {rss():.0f} MB")

# ---- exact replica of Incidence.thin(n_rows.min()/n_rows, default_rng(SEED)), drawn in chunks ----
keep_prob = n_rows.min() / n_rows
rng = np.random.default_rng(SEED)
keep = np.empty(nnz, bool)
CH = 4_000_000
for s in range(0, nnz, CH):
    e = min(nnz, s + CH)
    keep[s:e] = rng.random(e - s) < keep_prob[idx[s:e]]
newcnt = np.add.reduceat(keep, starts, dtype=np.int64)
colkeep = newcnt >= 5
p(f"thinned columns surviving >=5: {int(colkeep.sum()):,} (c2_screen.log: 954,350); kept entries "
  f"{int(keep.sum()):,} ({keep.mean():.3f}); keep_prob range [{keep_prob.min():.3f}, {keep_prob.max():.3f}], "
  f"median {np.median(keep_prob):.3f}")
assert int(colkeep.sum()) == 954_350, "thinning not reproduced"

EDGES = [10, 20, 50, 100, 200]
BLAB = ["5-9", "10-19", "20-49", "50-99", "100-199", ">=200"]
NB = len(BLAB)
cb_o = np.digitize(cnt, EDGES).astype(np.int8)
cb_t = np.digitize(newcnt, EDGES).astype(np.int8)
ekeep = keep & np.repeat(colkeep, cnt)
del keep
eb_o = np.repeat(cb_o, cnt)
eb_t = np.repeat(cb_t, cnt)
H_o = np.zeros(N * NB, np.int64)
H_to = np.zeros(N * NB, np.int64)
H_tt = np.zeros(N * NB, np.int64)
for s in range(0, nnz, CH):
    e = min(nnz, s + CH)
    ii = idx[s:e].astype(np.int64) * NB
    H_o += np.bincount(ii + eb_o[s:e], minlength=N * NB)
    m = ekeep[s:e]
    H_to += np.bincount(ii[m] + eb_o[s:e][m], minlength=N * NB)
    H_tt += np.bincount(ii[m] + eb_t[s:e][m], minlength=N * NB)
H_o, H_to, H_tt = H_o.reshape(N, NB), H_to.reshape(N, NB), H_tt.reshape(N, NB)
assert H_o.sum() == nnz and H_to.sum() == H_tt.sum() == int(newcnt[colkeep].sum())
p(f"hit matrices built; maxrss {rss():.0f} MB; {time.perf_counter()-T0:.1f}s")
p("columns per original-incidence bin:", dict(zip(BLAB, np.bincount(cb_o, minlength=NB).tolist())))
p("thinned columns per thinned-incidence bin:", dict(zip(BLAB, np.bincount(cb_t[colkeep], minlength=NB).tolist())))

lg = np.log10(n_rows.astype(float))
dlog10 = float(lg[y].mean() - lg[~y].mean())
p(f"mean log10 n_rows T1D - NEG = {dlog10:+.4f} (ratio {10**dlog10:.3f}); used only to express implied size bias")


def slope_fit(h, rows, adjust_age=False):
    yy = np.log(h[rows] + 0.5)
    cols = [np.ones(len(rows)), lg[rows]]
    if adjust_age:
        cols.append(cm.rcs_basis(age[rows], cm.age_knots(age[rows])))
    X = np.column_stack(cols)
    b, se, df, keepc = cm.ols_hc3(yy, X)
    i = keepc.index(1)
    tq = stats.t.ppf(0.975, df)
    return float(b[i]), float(b[i] - tq * se[i]), float(b[i] + tq * se[i])


POPS = {"NEG_primary": np.flatnonzero(~y), "ALL_labelfree": np.arange(N)}
out = dict(script="work/statistics/c1c2corr_thin_sizecheck.py", thin_seed=SEED, bins=BLAB, dlog10_T1D_minus_NEG=dlog10,
           n_thinned_columns=int(colkeep.sum()), results=[])
rows_tsv = []
series = {"orig_hits|orig_bin": H_o, "thin_hits|orig_bin": H_to, "thin_hits|thin_bin": H_tt}
for pop, rows in POPS.items():
    p(f"\n[{pop}] n={len(rows)}  (slope = d ln(hits+0.5) / d log10 n_rows, HC3 95% CI; elasticity = slope/ln10)")
    for sname, H in series.items():
        for k in range(NB + 1):
            h = H.sum(1) if k == NB else H[:, k]
            bl = "ALL_bins" if k == NB else BLAB[k]
            rho, prho = stats.spearmanr(lg[rows], h[rows])
            b, lo, hi = slope_fit(h, rows)
            r = dict(population=pop, series=sname, bin=bl, median_hits=float(np.median(h[rows])),
                     spearman_log10size=float(rho), spearman_p=float(prho), slope=b, slope_lo=lo, slope_hi=hi,
                     elasticity=b / np.log(10), implied_T1D_over_NEG_ratio=float(np.exp(b * dlog10)))
            if pop == "NEG_primary":
                ba, loa, hia = slope_fit(h, rows, adjust_age=True)
                r.update(slope_ageadj=ba, slope_ageadj_lo=loa, slope_ageadj_hi=hia)
            out["results"].append(r)
            rows_tsv.append(r)
            p(f"  {sname:18s} {bl:8s} med {r['median_hits']:9.1f} rho {rho:+.3f} (p={prho:.2g}) slope {b:+.3f} "
              f"[{lo:+.3f}, {hi:+.3f}] elast {b/np.log(10):+.3f} implied T1D/NEG {r['implied_T1D_over_NEG_ratio']:.4f}"
              + (f" | age-adj slope {r['slope_ageadj']:+.3f} [{r['slope_ageadj_lo']:+.3f}, {r['slope_ageadj_hi']:+.3f}]"
                 if pop == "NEG_primary" else ""))
out["runtime_s"] = time.perf_counter() - T0
out["peak_rss_mb"] = rss()
with open(os.path.join(RES, "c1c2corr_thin_sizecheck.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
ks = sorted({k for r in rows_tsv for k in r}, key=lambda c: list(rows_tsv[0].keys()).index(c)
            if c in rows_tsv[0] else 99)
ks = list(rows_tsv[0].keys()) + [k for k in ("slope_ageadj", "slope_ageadj_lo", "slope_ageadj_hi")
                                 if k not in rows_tsv[0]]
with open(os.path.join(RES, "c1c2corr_thin_sizecheck.tsv"), "w") as fh:
    fh.write("\t".join(ks) + "\n")
    for r in rows_tsv:
        fh.write("\t".join((f"{r[c]:.6g}" if isinstance(r.get(c), float) else str(r.get(c, "NA"))) for c in ks) + "\n")
p(f"\ndone {time.perf_counter()-T0:.1f}s; peak RSS {rss():.0f} MB")
LOG.close()
