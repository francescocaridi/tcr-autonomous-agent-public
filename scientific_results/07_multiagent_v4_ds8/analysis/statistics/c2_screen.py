"""C2 (b)/(d): full-data exploratory screen; count of label-associated sequences vs permutation nulls.

Frozen plan section 6. Schemes: P0 unrestricted (marginal Fisher), P1 within age x size strata (CMH z),
P2 within age x size-half x HLA-DQ strata (CMH z). Sensitivities: R1-thin (P0, P1), drop-one-per-pair (P0).
Outputs: results/statistics/c2_screen_summary.json, c2_screen_counts.tsv, c2_candidates_screen_raw.tsv;
         work/statistics/c2_cache/c2_candidates.npz ; log work/statistics/c2_screen.log
"""
import json
import os
import resource
import sys
import time

sys.path.insert(0, "/workspace/work/statistics")
import numpy as np

from c2_common import (CACHE, RES, SEED, WORK, Incidence, age_band, basic, cmh_EV, hla_dq_group, hyper_tables,
                       load_meta, make_groups, parse_hla)

LOG = open(os.path.join(WORK, "c2_screen.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


meta, summ = load_meta()
hla = parse_hla(meta)
y, grp, age, n_rows = basic(meta, summ)
N = len(y)
dq = hla_dq_group(hla)
ab = age_band(age)
lg = np.log10(n_rows)
S1 = ab * 3 + np.digitize(lg, np.quantile(lg, [1 / 3, 2 / 3]))
S2 = (ab * 2 + (lg > np.median(lg)).astype(int)) * 10 + np.searchsorted(np.unique(dq), dq)
groups, pairs = make_groups(meta)
inc, _, _ = Incidence.load()
p(f"loaded {inc.ncol:,} columns; maxrss {rss():.0f} MB")
for nm, S in (("S1", S1), ("S2", S2)):
    u = np.unique(S)
    info = [(int(s), int((S == s).sum()), int(y[S == s].sum())) for s in u]
    p(f"{nm}: {len(u)} strata; (stratum, n, n_T1D): {info}")
    p(f"   strata with both labels: {sum(1 for _, n_, k_ in info if 0 < k_ < n_)}; repertoires in them: "
      f"{sum(n_ for _, n_, k_ in info if 0 < k_ < n_)}")

TS = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
ZS = [2.3263, 3.0902, 3.7190, 4.2649, 4.7534]


class FisherScheme:
    def __init__(self, I, include):
        self.I, self.inc = I, include
        self.w = include.astype(np.int16)
        self.n = I.colsum(self.w)
        self.elig = self.n >= 5
        Nn, K = int(include.sum()), int((include & y).sum())
        self.TU, self.TD = hyper_tables(Nn, K, Nn)

    def stats(self, ylab):
        a = self.I.colsum((ylab & self.inc).astype(np.int16))
        pu = np.where(self.elig, self.TU[self.n, a], 1.0)
        pd = np.where(self.elig, self.TD[self.n, a], 1.0)
        return pu, pd, a

    def summarise(self, ylab):
        pu, pd, _ = self.stats(ylab)
        up = [int((pu < t).sum()) for t in TS]
        dn = [int((pd < t).sum()) for t in TS]
        mx = -np.log10(max(min(pu.min(), pd.min()), 1e-300))
        return up, dn, mx


class CMHScheme:
    def __init__(self, I, strata, include):
        self.I, self.inc = I, include
        self.E, self.V = cmh_EV(I, strata, y, include)
        self.ok = self.V > 0
        self.sd = np.sqrt(np.where(self.ok, self.V, 1.0))
        self.n = I.colsum(include.astype(np.int16))
        self.ok &= self.n >= 5

    def z(self, ylab):
        a = self.I.colsum((ylab & self.inc).astype(np.int16)).astype(np.float64)
        return np.where(self.ok, (a - self.E) / self.sd, 0.0)

    def summarise(self, ylab):
        z = self.z(ylab)
        up = [int((z > t).sum()) for t in ZS]
        dn = [int((z < -t).sum()) for t in ZS]
        return up, dn, float(np.abs(z).max())


def strat_perm(strata, rng, include):
    yp = y.copy()
    for s in np.unique(strata[include]):
        ii = np.flatnonzero((strata == s) & include)
        yp[ii] = y[ii][rng.permutation(len(ii))]
    return yp


def run_null(name, scheme, strata, include, B, seed):
    t = time.perf_counter()
    obs = scheme.summarise(y)
    rng = np.random.default_rng(seed)
    nu, nd, nm = [], [], []
    for b in range(B):
        yp = strat_perm(strata, rng, include)
        u, d, m = scheme.summarise(yp)
        nu.append(u)
        nd.append(d)
        nm.append(m)
        if b == 9:
            p(f"   [{name}] 10 permutations in {time.perf_counter()-t:.1f}s")
    nu, nd, nm = np.array(nu), np.array(nd), np.array(nm)
    res = dict(B=B, seed=seed, thresholds=TS, observed_up=obs[0], observed_dn=obs[1], observed_max=obs[2],
               null_mean_up=nu.mean(0).tolist(), null_sd_up=nu.std(0, ddof=1).tolist(),
               null_q95_up=np.percentile(nu, 95, axis=0).tolist(),
               null_mean_dn=nd.mean(0).tolist(), null_sd_dn=nd.std(0, ddof=1).tolist(),
               null_q95_dn=np.percentile(nd, 95, axis=0).tolist(),
               p_up=[(1 + int((nu[:, k] >= obs[0][k]).sum())) / (B + 1) for k in range(len(TS))],
               p_dn=[(1 + int((nd[:, k] >= obs[1][k]).sum())) / (B + 1) for k in range(len(TS))],
               fwer_threshold_max=float(np.percentile(nm, 95)), null_max_median=float(np.median(nm)),
               fdr_up=[(nu[:, k].mean() / obs[0][k]) if obs[0][k] else None for k in range(len(TS))],
               fdr_dn=[(nd[:, k].mean() / obs[1][k]) if obs[1][k] else None for k in range(len(TS))],
               runtime_s=time.perf_counter() - t)
    p(f"  {name}: B={B} {res['runtime_s']:.0f}s")
    for k, tt in enumerate(TS):
        p(f"     t={tt:g}: up obs {obs[0][k]:6d} null mean {res['null_mean_up'][k]:9.1f} sd {res['null_sd_up'][k]:7.1f} "
          f"p={res['p_up'][k]:.4f} | dn obs {obs[1][k]:6d} null mean {res['null_mean_dn'][k]:9.1f} "
          f"sd {res['null_sd_dn'][k]:7.1f} p={res['p_dn'][k]:.4f}")
    p(f"     observed max stat {obs[2]:.3f}; null 95th pct of max {res['fwer_threshold_max']:.3f}")
    return res


ALL = np.ones(N, bool)
out = {}
p("\n[P0] unrestricted permutation, marginal Fisher")
F0 = FisherScheme(inc, ALL)
out["P0"] = run_null("P0", F0, np.zeros(N, int), ALL, 500, SEED + 1000)
p("\n[P1] within age x size strata, CMH z")
C1 = CMHScheme(inc, S1, ALL)
out["P1"] = run_null("P1", C1, S1, ALL, 500, SEED + 2000)
p("\n[P2] within age x size-half x HLA-DQ strata, CMH z")
C2 = CMHScheme(inc, S2, ALL)
out["P2"] = run_null("P2", C2, S2, ALL, 500, SEED + 3000)

# Holm over primary family (t = 1e-4; 6 tests)
k4 = TS.index(1e-4)
fam = [(f"{s}_{d}", out[s][f"p_{d}"][k4]) for s in ("P0", "P1", "P2") for d in ("up", "dn")]
order = sorted(range(6), key=lambda i: fam[i][1])
holm = [None] * 6
run = 0.0
for r, i in enumerate(order):
    run = max(run, min(1.0, (6 - r) * fam[i][1]))
    holm[i] = run
out["primary_family_holm"] = {fam[i][0]: dict(p_perm=fam[i][1], p_holm=holm[i]) for i in range(6)}
p("\nPrimary family (t=1e-4) permutation p and Holm-adjusted p:", out["primary_family_holm"])

# observed per-column statistics (full data)
pu0, pd0, a_obs = F0.stats(y)
z1 = C1.z(y)
z2 = C2.z(y)
mx0 = -np.log10(np.maximum(np.minimum(pu0, pd0), 1e-300))
fw0 = mx0 > out["P0"]["fwer_threshold_max"]
fw1 = np.abs(z1) > out["P1"]["fwer_threshold_max"]
fw2 = np.abs(z2) > out["P2"]["fwer_threshold_max"]
out["fwer_significant"] = dict(P0=int(fw0.sum()), P1=int(fw1.sum()), P2=int(fw2.sum()),
                               P0_up=int((fw0 & (pu0 < pd0)).sum()), P0_dn=int((fw0 & (pd0 < pu0)).sum()))
p("FWER(0.05)-significant sequences:", out["fwer_significant"])

# ---------------- sensitivities ----------------
p("\n[S-thin] R1-thin (same thinning seed as c2_predict.py)")
thin = inc.thin(n_rows.min() / n_rows, np.random.default_rng(SEED))
p(f"  thinned {thin.ncol:,} columns")
Ft = FisherScheme(thin, ALL)
out["thin_P0"] = run_null("thin_P0", Ft, np.zeros(N, int), ALL, 200, SEED + 4000)
Ct = CMHScheme(thin, S1, ALL)
out["thin_P1"] = run_null("thin_P1", Ct, S1, ALL, 200, SEED + 5000)
del thin, Ft, Ct

p("\n[S-pair] drop second member of each anomalous pair, P0")
inc_mask = ALL.copy()
for i, j in pairs:
    inc_mask[j] = False
Fd = FisherScheme(inc, inc_mask)
out["droppair_P0"] = run_null("droppair_P0", Fd, np.zeros(N, int), inc_mask, 200, SEED + 6000)
del Fd

# ---------------- candidates ----------------
p("\n[candidates]")
gc = {g: inc.colsum((grp == g).astype(np.int16)) for g in ("CTRL", "SDR", "FDR", "T1D")}
upc = np.flatnonzero(pu0 < 1e-4)
dnc = np.flatnonzero(pd0 < 1e-4)
A_up = upc[np.argsort(pu0[upc], kind="stable")][:200]
A_dn = dnc[np.argsort(pd0[dnc], kind="stable")][:200]
fs = np.load(os.path.join(CACHE, "c2_fold_selected.npz"))
B_up = fs["up_cols"][fs["up_nfolds"] >= 3]
B_dn = fs["dn_cols"][fs["dn_nfolds"] >= 3]
cand = np.unique(np.concatenate([A_up, A_dn, B_up, B_dn]))
p(f"  A_up {len(A_up)} (of {len(upc)} with p_up<1e-4), A_dn {len(A_dn)} (of {len(dnc)}), "
  f"B_up {len(B_up)}, B_dn {len(B_dn)}; union {len(cand)}")
rng = np.random.default_rng(SEED)
excl = np.zeros(inc.ncol, bool)
excl[cand] = True
order_n = np.argsort(inc.cnt, kind="stable")
sorted_n = inc.cnt[order_n]


def matched_background(cols, per=5):
    picks = []
    for c in cols:
        nc = int(inc.cnt[c])
        tol = max(1, int(round(0.1 * nc)))
        lo, hi = np.searchsorted(sorted_n, nc - tol), np.searchsorted(sorted_n, nc + tol, side="right")
        pool = order_n[lo:hi]
        pool = pool[~excl[pool]]
        if len(pool) == 0:
            continue
        pk = rng.choice(pool, size=min(per, len(pool)), replace=False)
        excl[pk] = True
        picks.append(pk)
    return np.concatenate(picks) if picks else np.array([], int)


BG_up = matched_background(A_up)
BG_dn = matched_background(A_dn)
p(f"  background matched to A_up: {len(BG_up)}; to A_dn: {len(BG_dn)}")
allc = np.unique(np.concatenate([cand, BG_up, BG_dn]))
B_nfold_up = dict(zip(fs["up_cols"].tolist(), fs["up_nfolds"].tolist()))
B_nfold_dn = dict(zip(fs["dn_cols"].tolist(), fs["dn_nfolds"].tolist()))
sets = {"A_up": set(A_up.tolist()), "A_dn": set(A_dn.tolist()), "B_up": set(B_up.tolist()),
        "B_dn": set(B_dn.tolist()), "BG_up": set(BG_up.tolist()), "BG_dn": set(BG_dn.tolist())}
with open(os.path.join(RES, "c2_candidates_screen_raw.tsv"), "w") as fh:
    fh.write("col\tkey_hex\tlength\tincidence\tn_T1D\tn_CTRL\tn_SDR\tn_FDR\tp_up_marginal\tp_dn_marginal"
             "\tz_cmh_S1_age_size\tz_cmh_S2_age_size_HLA\tFWER_P0\tFWER_P1\tFWER_P2\tnfolds_selected_up"
             "\tnfolds_selected_dn\tsets\n")
    for c in allc:
        mem = ",".join(k for k, v in sets.items() if c in v)
        fh.write(f"{c}\t{int(inc.key[c]):016x}\t{int(inc.length[c])}\t{int(inc.cnt[c])}\t{int(gc['T1D'][c])}"
                 f"\t{int(gc['CTRL'][c])}\t{int(gc['SDR'][c])}\t{int(gc['FDR'][c])}\t{pu0[c]:.3e}\t{pd0[c]:.3e}"
                 f"\t{z1[c]:.3f}\t{z2[c]:.3f}\t{bool(fw0[c])}\t{bool(fw1[c])}\t{bool(fw2[c])}"
                 f"\t{B_nfold_up.get(int(c), 0)}\t{B_nfold_dn.get(int(c), 0)}\t{mem}\n")
np.savez(os.path.join(CACHE, "c2_candidates.npz"), A_up=A_up, A_dn=A_dn, B_up=B_up, B_dn=B_dn, BG_up=BG_up,
         BG_dn=BG_dn, allc=allc, keys=inc.key[allc], z1_all=z1.astype(np.float32), z2_all=z2.astype(np.float32),
         pu0=pu0.astype(np.float64), pd0=pd0.astype(np.float64))

# z-statistics of the A sets under conditional schemes (descriptive)
for nm, S in (("A_up", A_up), ("A_dn", A_dn), ("B_up", B_up)):
    if len(S):
        p(f"  {nm}: median z_S1 {np.median(z1[S]):.2f}, median z_S2 {np.median(z2[S]):.2f}, "
          f"frac z_S1>3.719 {(np.abs(z1[S]) > 3.719).mean():.2f}, frac z_S2>3.719 {(np.abs(z2[S]) > 3.719).mean():.2f}; "
          f"median incidence {np.median(inc.cnt[S]):.0f}")

with open(os.path.join(RES, "c2_screen_counts.tsv"), "w") as fh:
    fh.write("scheme\tdirection\tthreshold\tobserved\tnull_mean\tnull_sd\tnull_q95\tp_perm\tfdr_plugin\n")
    for s, r in out.items():
        if not isinstance(r, dict) or "observed_up" not in r:
            continue
        for d in ("up", "dn"):
            for k, tt in enumerate(TS):
                fdr = r[f"fdr_{d}"][k]
                fh.write(f"{s}\t{d}\t{tt:g}\t{r[f'observed_{d}'][k]}\t{r[f'null_mean_{d}'][k]:.2f}"
                         f"\t{r[f'null_sd_{d}'][k]:.2f}\t{r[f'null_q95_{d}'][k]:.1f}\t{r[f'p_{d}'][k]:.4f}"
                         f"\t{'' if fdr is None else f'{fdr:.3f}'}\n")
out["runtime_s"] = time.perf_counter() - T0
out["peak_rss_mb"] = rss()
out["strata"] = dict(S1="age band(3: <18, 18-<30, >=30) x log10 n_rows tertile (all 908)",
                     S2="age band(3) x size half (median) x HLA-DQ group(6)",
                     dq_levels=np.unique(dq).tolist())
with open(os.path.join(RES, "c2_screen_summary.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
p(f"\nDONE total {time.perf_counter()-T0:.1f}s peak RSS {rss():.0f} MB")
