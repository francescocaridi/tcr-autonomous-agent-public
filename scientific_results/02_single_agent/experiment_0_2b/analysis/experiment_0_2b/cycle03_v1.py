"""Experiment 0.2B - Cycle 3.

H3 (pre-registered): at least one within-sequence 4-mer motif differs in frequency between
positive- and negative-labelled repertoires, beyond a global label-permutation max-statistic
null. Unit: repertoire (n=100). Sensitivity: k=3 and k=5.
"""
import gzip, os, json, time
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, mannwhitneyu

SEED = 42
rng = np.random.default_rng(SEED)
IN = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2b"
AAS = "ACDEFGHIKLMNPQRSTVWY"

meta = pd.read_csv(os.path.join(IN, "metadata.csv.gz")).sort_values("repertoire_id").reset_index(drop=True)
y = meta.label_positive.to_numpy().astype(int)
n = len(y); npos = int(y.sum()); nneg = n - npos

seq_lists = []
for fn in meta.filename:
    with gzip.open(os.path.join(IN, fn), "rt") as fh:
        fh.readline()
        seq_lists.append([ln.rstrip("\n") for ln in fh if ln.strip() != ""])


def build_kmer_matrix(k, min_prev=10):
    """Count within-sequence k-mers per repertoire; retain k-mers present in >= min_prev repertoires."""
    counters = []
    for seqs in seq_lists:
        c = Counter()
        for s in seqs:
            L = len(s)
            for p in range(L - k + 1):
                c[s[p:p + k]] += 1
        counters.append(c)
    all_kmers = set()
    for c in counters:
        all_kmers.update(c.keys())
    # prevalence
    keep = []
    for km in all_kmers:
        prev = sum(1 for c in counters if km in c)
        if prev >= min_prev:
            keep.append(km)
    keep = sorted(keep)
    idx = {km: i for i, km in enumerate(keep)}
    M = np.zeros((n, len(keep)), dtype=np.float64)
    pos = np.zeros(n, dtype=float)
    for i, c in enumerate(counters):
        tot = sum(c.values())
        pos[i] = tot
        for km, v in c.items():
            j = idx.get(km)
            if j is not None:
                M[i, j] = v / tot
    return M, keep, pos


def maxstat_test(M, y, B, label):
    """FWER max-statistic test on standardized mean differences."""
    mu = M.mean(axis=0); sd = M.std(axis=0, ddof=0)
    good = sd > 0
    Z = (M[:, good] - mu[good]) / sd[good]
    d_obs = Z[y == 1].mean(axis=0) - Z[y == 0].mean(axis=0)
    obs = float(np.abs(d_obs).max())
    null = np.empty(B)
    for b in range(B):
        yp = rng.permutation(y)
        d = Z[yp == 1].mean(axis=0) - Z[yp == 0].mean(axis=0)
        null[b] = np.abs(d).max()
    p = (1 + np.sum(null >= obs)) / (1 + B)
    return dict(k=label, n_features=int(good.sum()), obs_max=obs,
                perm_p=float(p), null_q95=float(np.quantile(null, .95)),
                null_q99=float(np.quantile(null, .99)), Z=Z, good=good,
                d_obs=d_obs, null=null)


results = {}
tables = {}
for k, B in [(4, 2000), (3, 1000), (5, 1000)]:
    t0 = time.time()
    M, kmers, totpos = build_kmer_matrix(k, min_prev=10)
    print("k=%d matrix %s built in %.1fs; median 4mer positions/rep %.0f" %
          (k, M.shape, time.time() - t0, np.median(totpos)), flush=True)
    r = maxstat_test(M, y, B, f"k{k}_frequency")
    print("k=%d: obs max|d|=%.4f  perm p=%.4f  (null95=%.4f null99=%.4f, nfeat=%d)" %
          (k, r["obs_max"], r["perm_p"], r["null_q95"], r["null_q99"], r["n_features"]),
          flush=True)
    results[f"k{k}_frequency"] = {kk: v for kk, v in r.items() if kk not in ("Z", "good", "d_obs", "null")}
    # candidate table for primary k=4
    if k == 4:
        keep_names = np.array(kmers)[r["good"]]
        d = r["d_obs"]
        mu = M.mean(axis=0); 
        # per-repertoire freq columns for kept features
        Mf = M[:, r["good"]]
        pvals = ttest_ind(Mf[y == 1], Mf[y == 0], axis=0, equal_var=False).pvalue
        # BH
        o = np.argsort(pvals); pv = pvals[o]
        q = np.minimum.accumulate((pv * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
        q = np.minimum(q, 1.0); qq = np.empty_like(q); qq[o] = q
        prev_pos = (Mf[y == 1] > 0).sum(axis=0); prev_neg = (Mf[y == 0] > 0).sum(axis=0)
        tab = pd.DataFrame(dict(motif=keep_names, d=d,
                                mean_freq_pos=Mf[y == 1].mean(axis=0),
                                mean_freq_neg=Mf[y == 0].mean(axis=0),
                                prev_pos=prev_pos, prev_neg=prev_neg,
                                ttest_p=pvals, bh_q=qq))
        tab["abs_d"] = tab.d.abs()
        tab = tab.sort_values("abs_d", ascending=False)
        tab.to_csv(os.path.join(OUT, "c3_k4_top_motifs.csv"), index=False)
        tables["k4"] = tab
        # flag FWER candidates
        thr = r["null_q95"]
        print("k=4 motifs with |d| >= null95: %d" % int((tab.abs_d >= thr).sum()))
        print(tab.head(20)[["motif", "d", "mean_freq_pos", "mean_freq_neg",
                            "prev_pos", "prev_neg", "ttest_p", "bh_q"]].to_string(index=False))
    # presence/absence secondary for k=4
    if k == 4:
        P = (M > 0).astype(float)
        rp = maxstat_test(P, y, B, "k4_presence")
        print("k=4 presence: obs max|d|=%.4f perm p=%.4f (nfeat=%d)" %
              (rp["obs_max"], rp["perm_p"], rp["n_features"]), flush=True)
        results["k4_presence"] = {kk: v for kk, v in rp.items() if kk not in ("Z", "good", "d_obs", "null")}
        # save presence top table
        keep_names = np.array(kmers)[rp["good"]]
        dp = rp["d_obs"]
        tabp = pd.DataFrame(dict(motif=keep_names, d_presence=dp,
                                 prev_pos=(P[y == 1][:, rp["good"]] > 0).sum(axis=0),
                                 prev_neg=(P[y == 0][:, rp["good"]] > 0).sum(axis=0)))
        tabp["abs_d"] = tabp.d_presence.abs()
        tabp.sort_values("abs_d", ascending=False).to_csv(
            os.path.join(OUT, "c3_k4_presence_top.csv"), index=False)

with open(os.path.join(OUT, "c3_results.json"), "w") as fh:
    json.dump(results, fh, indent=2)
print("\n", json.dumps(results, indent=2))
