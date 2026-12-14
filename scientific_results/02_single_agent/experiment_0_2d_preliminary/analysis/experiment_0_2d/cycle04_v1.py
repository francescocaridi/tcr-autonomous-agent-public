"""Experiment 0.2D, Cycle 4: short local motif (3-mer) presence association.

Presence/absence of each 3-mer in each repertoire's distinct canonical
sequences. Universe restricted to 3-mers present in 5-95 of 100 repertoires
(pre-specified) to remove near-constant features. Repertoire-level inference.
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

def kmers(s, k=3):
    return {s[i:i+k] for i in range(len(s)-k+1)}

inv = defaultdict(list)
for i, fn in enumerate(meta['filename']):
    s = pd.read_csv(os.path.join(D, fn), sep='\t')['junction_aa'].dropna().astype(str)
    ms = set()
    for q in s:
        if keep(q):
            ms |= kmers(q, 3)
    for m in ms:
        inv[m].append(i)

universe = sorted([m for m, reps in inv.items() if 5 <= len(reps) <= 95])
print('3-mer universe size (prevalence 5..95):', len(universe))
P = np.zeros((n, len(universe)), dtype=np.float32)
for j, m in enumerate(universe):
    P[inv[m], j] = 1.0

def zstats(P, y):
    a = P[y == 1].sum(0).astype(np.float64); b = P[y == 0].sum(0).astype(np.float64)
    p1 = a/n1; p0 = b/n0; p = (a+b)/n
    se = np.sqrt(p*(1-p)*(1/n1+1/n0))
    z = np.where(se > 0, (p1-p0)/np.where(se > 0, se, 1), 0.0)
    return z, p1, p0

def bh(pv):
    m = len(pv); o = np.argsort(pv); q = np.empty(m); prev = 1.0
    for rank, idx in enumerate(o[::-1]):
        r = m-rank; prev = min(prev, pv[idx]*m/r); q[idx] = prev
    return q

def n_sig(P, y, alpha=0.05):
    z, p1, p0 = zstats(P, y)
    pv = 2*stats.norm.sf(np.abs(z)); q = bh(pv)
    return int((q < alpha).sum()), z, p1, p0, pv, q

t0 = time.time()
obs_nsig, z, p1, p0, pv, q = n_sig(P, y)
print('observed BH q<0.05:', obs_nsig, 'min q', q.min(), 'min p', pv.min())
NPERM = 500
perm_ns = np.empty(NPERM, dtype=int)
for b in range(NPERM):
    perm_ns[b], *_ = n_sig(P, rng.permutation(y))
p_global = (1 + int((perm_ns >= obs_nsig).sum()))/(1+NPERM)
print('null mean %.2f max %d q95 %.1f; p=%.4f' % (perm_ns.mean(), perm_ns.max(), np.quantile(perm_ns,.95), p_global))

rows = []
for j, m in enumerate(universe):
    a = int(P[y == 1, j].sum()); b = int(P[y == 0, j].sum())
    tab = [[a, n1-a], [b, n0-b]]
    orr, pf = stats.fisher_exact(tab)
    rows.append((m, a, b, a/n1, b/n0, a/n1-b/n0, orr, pf, q[j], z[j]))
mf = pd.DataFrame(rows, columns=['motif','n_pos','n_neg','prev_pos','prev_neg','diff','odds_ratio','fisher_p','bh_q','z'])
mf = mf.sort_values('fisher_p')
mf.to_csv(os.path.join(OUT,'cycle04_motif_candidates.csv.gz'), index=False, compression='gzip')
print('q<0.05', int((mf.bh_q < .05).sum()), 'q<0.10', int((mf.bh_q < .10).sum()))
print(mf.head(10).round(5).to_string(index=False))

def stratified_split(y, frac, rl):
    tr = []
    for cls in (0, 1):
        idx = np.where(y == cls)[0].copy(); rl.shuffle(idx)
        tr.extend(idx[:int(round(len(idx)*frac))].tolist())
    tr = np.array(sorted(tr)); va = np.array([i for i in range(len(y)) if i not in set(tr.tolist())])
    return tr, va

def auc(yy, score):
    r = stats.rankdata(score); npos = int(yy.sum()); nneg = len(yy)-npos
    return (r[yy == 1].sum() - npos*(npos+1)/2)/(npos*nneg)

K = 20; NSPLIT = 50; NP_VAL = 200
srows = []
for s in range(NSPLIT):
    rl = np.random.default_rng(SEED + 2000 + s)
    tr, va = stratified_split(y, 0.5, rl)
    ztr, _, _ = zstats(P[tr], y[tr])
    pos_sel = np.argsort(-ztr)[:K]; neg_sel = np.argsort(ztr)[:K]
    score = P[va][:, pos_sel].sum(1) - P[va][:, neg_sel].sum(1)
    yv = y[va]
    a_all = auc(yv, score); a_pos = auc(yv, P[va][:, pos_sel].sum(1)); a_neg = auc(yv, P[va][:, neg_sel].sum(1))
    null = np.array([auc(rl.permutation(yv), score) for _ in range(NP_VAL)])
    srows.append(dict(split=s, auc_combined=a_all, auc_pos=a_pos, auc_neg=a_neg,
                      perm_p=(1+int((null >= a_all).sum()))/(1+NP_VAL),
                      null_mean=float(null.mean()), null_sd=float(null.std())))
sf = pd.DataFrame(srows); sf.to_csv(os.path.join(OUT,'cycle04_splithalf.csv'), index=False)
obs_auc = float(sf.auc_combined.mean())
print('split-half mean AUC %.3f (sd %.3f), pos %.3f, neg %.3f, mean perm p %.3f, frac p<.05 %.2f' % (
    obs_auc, sf.auc_combined.std(ddof=1), sf.auc_pos.mean(), sf.auc_neg.mean(), sf.perm_p.mean(), (sf.perm_p < .05).mean()))

res = dict(cycle='C4', code='cycle04_v1.py', seed=SEED,
           universe_rule='3-mer present in 5..95 of 100 repertoires', universe_size=int(len(universe)),
           observed_n_bh_q05=int(obs_nsig), min_bh_q=float(q.min()),
           permutation=dict(n_perm=NPERM, null_mean=float(perm_ns.mean()), null_max=int(perm_ns.max()),
                            null_q95=float(np.quantile(perm_ns,.95)), p_global=float(p_global)),
           n_q05=int((mf.bh_q < .05).sum()), n_q10=int((mf.bh_q < .10).sum()),
           top_motifs=mf.head(10).to_dict('records'),
           splithalf=dict(K=K, n_splits=NSPLIT, n_val_perm=NP_VAL,
                          mean_auc_combined=obs_auc, sd_auc_combined=float(sf.auc_combined.std(ddof=1)),
                          mean_auc_pos=float(sf.auc_pos.mean()), mean_auc_neg=float(sf.auc_neg.mean()),
                          mean_perm_p=float(sf.perm_p.mean()), frac_perm_p05=float((sf.perm_p < .05).mean())))
with open(os.path.join(OUT,'cycle04_results.json'),'w') as f: json.dump(res, f, indent=2)
print('done', round(time.time()-t0,1), 's')
