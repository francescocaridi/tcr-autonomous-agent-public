"""Experiment 0.2D, Cycle 3: sequence-level label-biased prevalence.

Universe: distinct canonical sequences present in >=5 of 100 repertoires.
Presence/absence per repertoire (deduplicated). Repertoire is the statistical
unit; all permutations are at repertoire level.

Primary: global test whether the number of sequences with BH q<0.05 exceeds
the label-permutation expectation.
Secondary: internal split-half discovery/validation of top sequences.
"""
import os, json, time
import numpy as np, pandas as pd
from collections import defaultdict
from scipy import stats

SEED = 42
D = '/workspace/data/experiment_0_2_input'
OUT = '/workspace/results/experiment_0_2d'
AA = 'ACDEFGHIKLMNPQRSTVWY'
rng = np.random.default_rng(SEED)

meta = pd.read_csv(os.path.join(D, 'metadata.csv.gz'))
y = meta['label_positive'].astype(int).values
n = len(y); n1 = int(y.sum()); n0 = n - n1

def keep(s):
    return len(s) >= 5 and s[0] == 'C' and all(c in AA for c in s)

sets = []
for fn in meta['filename']:
    s = pd.read_csv(os.path.join(D, fn), sep='\t')['junction_aa'].dropna().astype(str)
    sets.append({q for q in s if keep(q)})

inv = defaultdict(list)
for i, ss in enumerate(sets):
    for q in ss:
        inv[q].append(i)

MIN_PREV = 5
universe = [q for q, reps in inv.items() if len(reps) >= MIN_PREV]
print('universe size (prevalence >= %d):' % MIN_PREV, len(universe))
P = np.zeros((n, len(universe)), dtype=np.float32)
for j, q in enumerate(universe):
    P[inv[q], j] = 1.0

# ---------- association statistic (two-proportion z) ----------
def zstats(P, y):
    a = P[y == 1].sum(0).astype(np.float64)
    b = P[y == 0].sum(0).astype(np.float64)
    p1 = a / n1; p0 = b / n0
    p = (a + b) / n
    se = np.sqrt(p * (1 - p) * (1/n1 + 1/n0))
    z = np.where(se > 0, (p1 - p0) / np.where(se > 0, se, 1), 0.0)
    return z, p1, p0

def bh(pvals):
    m = len(pvals); o = np.argsort(pvals); q = np.empty(m); prev = 1.0
    for rank, idx in enumerate(o[::-1]):
        r = m - rank
        prev = min(prev, pvals[idx] * m / r)
        q[idx] = prev
    return q

def n_sig(P, y, alpha=0.05):
    z, p1, p0 = zstats(P, y)
    pv = 2 * stats.norm.sf(np.abs(z))
    q = bh(pv)
    return int((q < alpha).sum()), z, p1, p0, pv, q

t0 = time.time()
obs_nsig, z, p1, p0, pv, q = n_sig(P, y)
print('observed BH q<0.05 count:', obs_nsig, 'min q:', q.min(), 'min p:', pv.min())

NPERM = 500
perm_ns = np.empty(NPERM, dtype=int)
for b in range(NPERM):
    yp = rng.permutation(y)
    perm_ns[b], *_ = n_sig(P, yp)
print('permutation null q<0.05 count: mean %.2f max %d q95 %.1f' % (perm_ns.mean(), perm_ns.max(), np.quantile(perm_ns, .95)))
p_global = (1 + int((perm_ns >= obs_nsig).sum())) / (1 + NPERM)
print('global permutation p =', p_global)

# ---------- full-data candidate table (Fisher exact for ranking) ----------
cand = []
for j, sq in enumerate(universe):
    a = int(P[y == 1, j].sum()); b = int(P[y == 0, j].sum())
    tab = [[a, n1 - a], [b, n0 - b]]
    orr, pf = stats.fisher_exact(tab)
    cand.append((sq, a, b, a/n1, b/n0, a/n1 - b/n0, orr, pf, q[j], z[j]))
cf = pd.DataFrame(cand, columns=['junction_aa','n_pos','n_neg','prev_pos','prev_neg',
                                 'diff','odds_ratio','fisher_p','bh_q','z'])
cf = cf.sort_values('fisher_p')
cf.to_csv(os.path.join(OUT, 'cycle03_candidate_sequences.csv.gz'), index=False, compression='gzip')
print('candidate table size', len(cf), 'q<0.05', int((cf.bh_q < .05).sum()), 'q<0.10', int((cf.bh_q < .10).sum()))
print(cf.head(12).round(5).to_string(index=False))

# ---------- split-half discovery/validation ----------
def stratified_split(y, frac, rng_local):
    tr = []
    for cls in (0, 1):
        idx = np.where(y == cls)[0].copy(); rng_local.shuffle(idx)
        k = int(round(len(idx) * frac)); tr.extend(idx[:k].tolist())
    tr = np.array(sorted(tr)); va = np.array([i for i in range(len(y)) if i not in set(tr.tolist())])
    return tr, va

def auc(yy, score):
    r = stats.rankdata(score); npos = int(yy.sum()); nneg = len(yy) - npos
    return (r[yy == 1].sum() - npos*(npos+1)/2) / (npos*nneg)

K = 20
NSPLIT = 50
NP_VAL = 200
rows = []
for s in range(NSPLIT):
    rl = np.random.default_rng(SEED + 1000 + s)
    tr, va = stratified_split(y, 0.5, rl)
    ztr, _, _ = zstats(P[tr], y[tr])
    pos_sel = np.argsort(-ztr)[:K]
    neg_sel = np.argsort(ztr)[:K]
    score = P[va][:, pos_sel].sum(1) - P[va][:, neg_sel].sum(1)
    score_pos = P[va][:, pos_sel].sum(1)
    score_neg = P[va][:, neg_sel].sum(1)
    yv = y[va]
    a_all = auc(yv, score); a_pos = auc(yv, score_pos); a_neg = auc(yv, score_neg)
    # validation-label permutation for the combined score
    null = np.empty(NP_VAL)
    for b in range(NP_VAL):
        yp = rl.permutation(yv)
        null[b] = auc(yp, score)
    pv_split = (1 + int((null >= a_all).sum())) / (1 + NP_VAL)
    rows.append(dict(split=s, auc_combined=a_all, auc_pos=a_pos, auc_neg=a_neg,
                     perm_p=pv_split, null_mean=float(null.mean()), null_sd=float(null.std()),
                     n_pos_sel_unique=len(set(pos_sel.tolist())), n_neg_sel_unique=len(set(neg_sel.tolist()))))
sf = pd.DataFrame(rows)
sf.to_csv(os.path.join(OUT, 'cycle03_splithalf.csv'), index=False)
obs_auc = float(sf.auc_combined.mean())
# null for the mean across splits: use per-split null means (independent splits share data, so approximate)
null_mean_across = float(sf.null_mean.mean())
# crude global p from average of per-split permutation p-values is not valid; instead report
# the mean observed AUC vs 0.5 and a permutation across splits: use mean of per-split null draws
perm_mean_draws = np.array([np.random.default_rng(SEED+9000+s).normal(sf.null_mean[s], sf.null_sd[s]) for s in range(NSPLIT)])
p_splithalf = (1 + int((perm_mean_draws >= obs_auc).sum())) / (1 + NSPLIT)
print('split-half: mean AUC combined %.3f (sd %.3f), pos %.3f, neg %.3f; nominal perm p mean %.3f; frac p<.05 %.2f' % (
    obs_auc, sf.auc_combined.std(ddof=1), sf.auc_pos.mean(), sf.auc_neg.mean(), sf.perm_p.mean(), (sf.perm_p < .05).mean()))
print('split-half approximate p:', p_splithalf)

res = dict(cycle='C3', code='cycle03_v1.py', seed=SEED,
           universe_min_prevalence=MIN_PREV, universe_size=int(len(universe)),
           observed_n_bh_q05=int(obs_nsig), min_bh_q=float(q.min()),
           permutation=dict(n_perm=NPERM, null_nsig_mean=float(perm_ns.mean()),
                            null_nsig_max=int(perm_ns.max()), null_nsig_q95=float(np.quantile(perm_ns,.95)),
                            p_global=float(p_global)),
           n_q05=int((cf.bh_q < .05).sum()), n_q10=int((cf.bh_q < .10).sum()),
           top_candidates=cf.head(10).to_dict('records'),
           splithalf=dict(K=K, n_splits=NSPLIT, n_val_perm=NP_VAL,
                          mean_auc_combined=obs_auc, sd_auc_combined=float(sf.auc_combined.std(ddof=1)),
                          mean_auc_pos=float(sf.auc_pos.mean()), mean_auc_neg=float(sf.auc_neg.mean()),
                          mean_perm_p=float(sf.perm_p.mean()), frac_perm_p05=float((sf.perm_p < .05).mean()),
                          approx_p=p_splithalf))
with open(os.path.join(OUT, 'cycle03_results.json'), 'w') as f: json.dump(res, f, indent=2)
print('done', round(time.time()-t0, 1), 's')
