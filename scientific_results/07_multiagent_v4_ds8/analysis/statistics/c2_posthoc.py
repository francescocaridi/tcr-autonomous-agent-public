"""C2 POSTHOC checks (V4 DS8, D4). Added after observing frozen-plan results; reported as deviations,
not part of the frozen primary family. Purpose: interpret the residual excess of the marginal Fisher count
statistic under stratified nulls (residual within-stratum size confounding?) and remove size confounding
from the candidate-burden HLA display.
 1. Residual within-stratum imbalance of log10 n_rows (T1D - NEG) in S1, S2, S3.
 2. Fisher count statistic under within-stratum permutation, S3 = age band (3) x log10 n_rows decile (10).
 3. Fisher count statistic on R1-thin (size-equalised) under S1 permutation.
 4. Ratio burden within negatives: hits(A_up)/[hits(BG_up)/5] and hits(A_dn)/[hits(BG_dn)/5]
    (incidence-matched background as size/age-calibrated denominator) vs HLA markers, age, size.
 5. Direction of the min-allele-p difference (A_up vs BG_up): tail fractions with Fisher tests.
Output: results/statistics/c2_posthoc.json ; log work/statistics/c2_posthoc.log
"""
import json
import os
import sys
import time

sys.path.insert(0, "/workspace/work/statistics")
import numpy as np
from scipy import stats

from c2_common import (CACHE, RES, SEED, WORK, Incidence, age_band, basic, hla_dq_group, hyper_tables, load_meta,
                       marker_calls, parse_hla)

LOG = open(os.path.join(WORK, "c2_posthoc.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


meta, summ = load_meta()
hla = parse_hla(meta)
y, grp, age, n_rows = basic(meta, summ)
N = len(y)
neg = ~y
dq = hla_dq_group(hla)
ab = age_band(age)
lg = np.log10(n_rows)
S1 = ab * 3 + np.digitize(lg, np.quantile(lg, [1 / 3, 2 / 3]))
S2 = (ab * 2 + (lg > np.median(lg)).astype(int)) * 10 + np.searchsorted(np.unique(dq), dq)
S3 = ab * 10 + np.digitize(lg, np.quantile(lg, np.arange(1, 10) / 10))
out = {}

# 1. residual imbalance
for nm, S in (("S1", S1), ("S2", S2), ("S3", S3), ("none", np.zeros(N, int))):
    num, den = 0.0, 0.0
    for s in np.unique(S):
        m = S == s
        a, b = m & y, m & neg
        if a.sum() and b.sum():
            w = a.sum() * b.sum() / m.sum()
            num += w * (lg[a].mean() - lg[b].mean())
            den += w
    out[f"residual_log10size_diff_{nm}"] = num / den
    p(f"1. weighted within-stratum mean log10 n_rows difference T1D-NEG [{nm}]: {num/den:+.4f} "
      f"(ratio {10**(num/den):.3f})")

inc, _, _ = Incidence.load()
TS = [1e-3, 1e-4, 1e-5]


def fisher_null(I, S, B, seed, tag):
    n_all = I.colsum(np.ones(N, np.int16))
    TU, TD = hyper_tables(N, int(y.sum()), N)

    def counts(ylab):
        a = I.colsum(ylab.astype(np.int16))
        pu, pd = TU[n_all, a], TD[n_all, a]
        elig = n_all >= 5
        return [int((elig & (pu < t)).sum()) for t in TS], [int((elig & (pd < t)).sum()) for t in TS]

    obs = counts(y)
    rng = np.random.default_rng(seed)
    nu, nd = [], []
    for _ in range(B):
        yp = y.copy()
        for s in np.unique(S):
            ii = np.flatnonzero(S == s)
            yp[ii] = y[ii][rng.permutation(len(ii))]
        u, d = counts(yp)
        nu.append(u)
        nd.append(d)
    nu, nd = np.array(nu), np.array(nd)
    r = dict(B=B, seed=seed, thresholds=TS, observed_up=obs[0], observed_dn=obs[1],
             null_mean_up=nu.mean(0).tolist(), null_sd_up=nu.std(0, ddof=1).tolist(),
             null_mean_dn=nd.mean(0).tolist(), null_sd_dn=nd.std(0, ddof=1).tolist(),
             p_up=[(1 + int((nu[:, k] >= obs[0][k]).sum())) / (B + 1) for k in range(3)],
             p_dn=[(1 + int((nd[:, k] >= obs[1][k]).sum())) / (B + 1) for k in range(3)])
    p(f"  {tag}: " + json.dumps(r))
    return r


p("2. Fisher count statistic, within-stratum permutation S3 (age band x size decile), B=200")
out["fisher_S3"] = fisher_null(inc, S3, 200, SEED + 9000, "S3")
p("3. Fisher count statistic on R1-thin, within-stratum permutation S1, B=200")
thin = inc.thin(n_rows.min() / n_rows, np.random.default_rng(SEED))
out["fisher_thin_S1"] = fisher_null(thin, S1, 200, SEED + 9100, "thin_S1")
del thin

# 4. ratio burden
cz = np.load(os.path.join(CACHE, "c2_candidates.npz"))
mk = marker_calls(hla)
h = {k: inc.hits(cz[k]) for k in ("A_up", "BG_up", "A_dn", "BG_dn")}
ratios = {"A_up/BG_up": (h["A_up"] + 0.5) / (h["BG_up"] / 5.0 + 0.5),
          "A_dn/BG_dn": (h["A_dn"] + 0.5) / (h["BG_dn"] / 5.0 + 0.5)}
out["ratio_burden"] = {}
for nm, rb in ratios.items():
    d = {}
    for m, call in mk.items():
        s = neg & ~np.isnan(call)
        c1, c0 = s & (call == 1), s & (call == 0)
        U, pv = stats.mannwhitneyu(rb[c1], rb[c0])
        d[m] = dict(auc_carrier_vs_non=U / (c1.sum() * c0.sum()), p=pv)
    d["age_spearman_NEG"] = list(stats.spearmanr(age[neg], rb[neg]))
    d["log10size_spearman_NEG"] = list(stats.spearmanr(lg[neg], rb[neg]))
    d["median_by_group_IN_SAMPLE"] = {g: float(np.median(rb[grp == g])) for g in ("CTRL", "SDR", "FDR", "T1D")}
    out["ratio_burden"][nm] = d
    p(f"4. ratio burden {nm} within negatives: " + json.dumps(d, default=float))

# 5. min-allele-p tail fractions (A_up vs BG_up; A_dn vs BG_dn)
import csv
cand = {}
with open(os.path.join(RES, "c2_candidates.tsv")) as fh:
    rows = [r for r in fh if not r.startswith("#")]
hdr = rows[0].rstrip("\n").split("\t")
for r in rows[1:]:
    f = dict(zip(hdr, r.rstrip("\n").split("\t")))
    cand.setdefault("A_up" if "A_up" in f["sets"] else ("A_dn" if "A_dn" in f["sets"] else "B_only"), []).append(
        float(f["NEG_min_allele_p"]))
bg = {}
with open(os.path.join(RES, "c2_background_characterisation.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        bg.setdefault(r["set"], []).append(float(r["NEG_min_allele_p"]))
out["min_allele_tail"] = {}
for c_, b_ in (("A_up", "BG_up"), ("A_dn", "BG_dn")):
    x, z = np.array(cand[c_]), np.array(bg[b_])
    d = {"median": [float(np.median(x)), float(np.median(z))],
         "mean_rank_cand_minus_bg_direction": "cand larger p (weaker)" if np.median(x) > np.median(z) else "cand smaller p (stronger)",
         "MWU_U_frac_cand_gt_bg": float(stats.mannwhitneyu(x, z).statistic / (len(x) * len(z)))}
    for t in (1e-2, 1e-3, 1e-4):
        a, b = int((x < t).sum()), int((z < t).sum())
        d[f"frac<{t:g}"] = [a / len(x), b / len(z)]
        d[f"fisher_p<{t:g}"] = float(stats.fisher_exact([[a, len(x) - a], [b, len(z) - b]])[1])
    out["min_allele_tail"][c_] = d
    p(f"5. min allele p {c_} vs {b_}: " + json.dumps(d))

out["c1x_folds_exists"] = os.path.exists(os.path.join(RES, "c1x_folds.tsv"))
out["runtime_s"] = time.perf_counter() - T0
with open(os.path.join(RES, "c2_posthoc.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
p(f"DONE {time.perf_counter()-T0:.1f}s; c1x_folds.tsv exists: {out['c1x_folds_exists']}")
