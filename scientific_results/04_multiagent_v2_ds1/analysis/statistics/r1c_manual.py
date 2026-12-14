"""r1c: independent one-fold manual recomputation of H-A (cycle-1 pipeline) from the RAW gz files.
Does not import r1_lib or the cached matrices. Folds: seed 0 fold 0 (nothing selected) and seed 2 fold 2 (2 selected in pipeline).
Uses scipy.stats.fisher_exact (alternative greater/less, doubled min tail), brute-force Tarone and BH written from scratch, python Counters."""
import gzip, csv, io, json
import numpy as np
from collections import Counter
from scipy.stats import fisher_exact
from sklearn.model_selection import StratifiedKFold

D = "/workspace/data/discovery_320/"
meta = list(csv.DictReader(io.StringIO(gzip.open(D + "metadata.csv.gz", "rt").read())))
y = np.array([m["label_positive"] in ("True", "true", "1", "1.0") for m in meta]).astype(int)
sets = []
for m in meta:
    with gzip.open(D + m["filename"], "rt") as fh:
        rd = csv.reader(fh, delimiter="\t"); next(rd)
        sets.append(set(r[0] for r in rd))
print("read", len(sets), flush=True)
oofA = np.load("/workspace/work/statistics/r1_ckpt/oof_A_obs.npy")  # pipeline pooled OOF scores, 10 seeds


def p2(k, k1, n, n1):
    n0 = n - n1
    tab = [[k1, n1 - k1], [k - k1, n0 - (k - k1)]]
    a = fisher_exact(tab, alternative="greater")[1]; b = fisher_exact(tab, alternative="less")[1]
    return min(1.0, 2 * min(a, b))


res = {}
for seed, fold in [(0, 0), (2, 2)]:
    tr, te = list(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(320), y))[fold]
    n = len(tr); n1 = int(y[tr].sum())
    cnt = Counter(); cnt1 = Counter()
    for i in tr:
        cnt.update(sets[i])
        if y[i] == 1: cnt1.update(sets[i])
    cand = [s for s, c in cnt.items() if c >= 3]
    ks = sorted(set(cnt[s] for s in cand))
    # min p over feasible k1 for each observed k, brute force
    minp = {}
    for k in ks:
        n0 = n - n1
        minp[k] = min(p2(k, k1, n, n1) for k1 in range(max(0, k - n0), min(k, n1) + 1))
    mp = sorted(minp[cnt[s]] for s in cand)
    M = len(mp); mstar = None
    for m in range(1, M + 1):  # smallest m with #{minp <= 0.1/m} <= m
        thr = 0.1 / m
        # count via bisect on sorted list
        import bisect
        if bisect.bisect_right(mp, thr) <= m: mstar = m; break
    fam = [s for s in cand if minp[cnt[s]] <= 0.1 / mstar]
    pv = {s: p2(cnt[s], cnt1[s], n, n1) for s in fam}
    order = sorted(fam, key=lambda s: pv[s]); mm = len(order)
    last = -1
    for r, s in enumerate(order, 1):
        if pv[s] <= 0.1 * r / mm: last = r
    sel = order[:last] if last > 0 else []
    sg = {s: (1 if cnt1[s] / cnt[s] > n1 / n else -1) for s in sel}
    score = np.array([sum(sg[s] for s in sel if s in sets[i]) for i in te])
    pipe = oofA[seed][te]
    res["seed%d_fold%d" % (seed, fold)] = dict(n_cand=len(cand), m_star=mstar, family=len(fam), n_selected=len(sel), selected=[(s, cnt[s], cnt1[s], pv[s], sg[s]) for s in sel],
                                              max_abs_diff_scores_vs_pipeline=float(np.abs(score - pipe).max()), n_nonzero_manual=int((score != 0).sum()))
    print(seed, fold, res["seed%d_fold%d" % (seed, fold)], flush=True)
json.dump(res, open("/workspace/results/statistics/r1c_manual_fold_check.json", "w"), indent=1, allow_nan=False)
