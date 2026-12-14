"""Experiment 0.2D, Cycle 2: exact sequence sharing / publicness association.

Repertoire is the statistical unit. Pairwise overlaps are dependent (each
repertoire enters 99 pairs), so inference uses label permutation at the
repertoire level, which preserves that dependence structure.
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
n = len(y)

def keep(s):
    return len(s) >= 5 and s[0] == 'C' and all(c in AA for c in s)

sets = []
for fn in meta['filename']:
    s = pd.read_csv(os.path.join(D, fn), sep='\t')['junction_aa'].dropna().astype(str)
    sets.append({q for q in s if keep(q)})

# inverted index
inv = defaultdict(list)
for i, ss in enumerate(sets):
    for q in ss:
        inv[q].append(i)

# pairwise overlap matrix (shared distinct sequences)
M = np.zeros((n, n), dtype=np.int32)
shared_rows = []
for q, reps in inv.items():
    k = len(reps)
    if k < 2:
        continue
    for a in range(k):
        for b in range(a+1, k):
            M[reps[a], reps[b]] += 1
            M[reps[b], reps[a]] += 1
    shared_rows.append((q, k, int(sum(y[r] for r in reps)), int(k - sum(y[r] for r in reps))))
np.fill_diagonal(M, 0)
print('pair matrix total shared events', int(M.sum()/2), 'unique shared sequences', len(shared_rows))

iu = np.triu_indices(n, 1)
pair_overlap = M[iu]
same = (y[iu[0]] == y[iu[1]]).astype(int)
pos_pos = (y[iu[0]] == 1) & (y[iu[1]] == 1)
neg_neg = (y[iu[0]] == 0) & (y[iu[1]] == 0)
between = pos_pos | neg_neg

obs = dict(
    mean_within=float(pair_overlap[same == 1].mean()),
    mean_between=float(pair_overlap[same == 0].mean()),
    mean_pos_pos=float(pair_overlap[pos_pos].mean()),
    mean_neg_neg=float(pair_overlap[neg_neg].mean()),
    mean_pos_neg=float(pair_overlap[~between].mean()),
    frac_pairs_shared=float((pair_overlap > 0).mean()),
)
obs['within_minus_between'] = obs['mean_within'] - obs['mean_between']
print('observed pair overlap', obs)

# ---------- permutation test on pairwise contrast ----------
NPERM = 20000
perm_within = np.empty(NPERM); perm_pp = np.empty(NPERM); perm_nn = np.empty(NPERM)
for p in range(NPERM):
    yp = rng.permutation(y)
    pp = (yp[iu[0]] == 1) & (yp[iu[1]] == 1)
    nn = (yp[iu[0]] == 0) & (yp[iu[1]] == 0)
    perm_pp[p] = pair_overlap[pp].mean()
    perm_nn[p] = pair_overlap[nn].mean()
    perm_within[p] = 0.5*(perm_pp[p] + perm_nn[p])
perm_between = (perm_pp + perm_nn)  # not directly comparable; compute separately below if needed

p_within = (1 + int((np.abs(perm_within - perm_within.mean()) >= abs(obs['within_minus_between'])).sum() )) / (1+NPERM)
# two-sided relative to permutation mean
null_center = float(perm_within.mean())
p_within_two = (1 + int((np.abs(perm_within - null_center) >= abs(obs['mean_within'] - null_center)).sum())) / (1+NPERM)
p_pp = (1 + int((perm_pp >= obs['mean_pos_pos']).sum())) / (1+NPERM)
p_nn = (1 + int((perm_nn >= obs['mean_neg_neg']).sum())) / (1+NPERM)
# difference pos-pos minus neg-neg permutation
perm_diff = perm_pp - perm_nn
p_diff = (1 + int((np.abs(perm_diff - perm_diff.mean()) >= abs(obs['mean_pos_pos'] - obs['mean_neg_neg'])).sum())) / (1+NPERM)
print(f'perm: within mean null {null_center:.3f} p_two={p_within_two:.4f}; pp p={p_pp:.4f}; nn p={p_nn:.4f}; pp-nn p={p_diff:.4f}')

# ---------- repertoire-level publicness features ----------
total_overlap = M.sum(1)            # sharing events with others
n_partners = (M > 0).sum(1)
own_shared_frac = np.array([sum(1 for q in ss if len(inv[q]) >= 2)/len(ss) for ss in sets])
n_ge5 = np.array([sum(1 for q in ss if len(inv[q]) >= 5) for ss in sets])
n_ge10 = np.array([sum(1 for q in ss if len(inv[q]) >= 10) for ss in sets])
feats = dict(total_overlap=total_overlap, n_partners=n_partners,
             own_shared_frac=own_shared_frac, n_ge5=n_ge5, n_ge10=n_ge10)
feat_rows = []
NPERM_U = 10000
for name, v in feats.items():
    t, p = stats.ttest_ind(v[y==1], v[y==0], equal_var=False)
    obsdiff = v[y==1].mean() - v[y==0].mean()
    cnt = 0
    for _ in range(NPERM_U):
        yp = rng.permutation(y)
        if abs(v[yp==1].mean() - v[yp==0].mean()) >= abs(obsdiff):
            cnt += 1
    pp = (1+cnt)/(1+NPERM_U)
    auc = stats.mannwhitneyu(v[y==1], v[y==0], alternative='two-sided')
    feat_rows.append(dict(feature=name, pos_mean=float(v[y==1].mean()), neg_mean=float(v[y==0].mean()),
                          diff=float(obsdiff), welch_p=float(p), perm_p=float(pp)))
fdf = pd.DataFrame(feat_rows)
# BH over 5 features
o = np.argsort(fdf.welch_p.values); m = len(fdf); q = np.empty(m); prev = 1
for rank, idx in enumerate(o[::-1]):
    r = m-rank; prev = min(prev, fdf.welch_p.values[idx]*m/r); q[idx] = prev
fdf['bh_q'] = q
fdf.to_csv(os.path.join(OUT,'cycle02_publicness_features.csv'), index=False)
print(fdf.round(5).to_string(index=False))

# ---------- leave-one-out label-conditional overlap ----------
loo_pos = np.empty(n); loo_neg = np.empty(n)
for i in range(n):
    others = np.arange(n) != i
    loo_pos[i] = M[i, others & (y == 1)].mean() if (others & (y==1)).sum() else np.nan
    loo_neg[i] = M[i, others & (y == 0)].mean()
loo_diff = loo_pos - loo_neg
# descriptive: positive repertoires should have higher pos-vs-neg overlap if signal
lo = dict(loo_diff_mean=float(loo_diff.mean()), loo_diff_sd=float(loo_diff.std(ddof=1)),
          loo_one_sample_t_p=float(stats.ttest_1samp(loo_diff, 0).pvalue))
print('LOO label-conditional overlap:', lo)

# ---------- save derived tables ----------
pairdf = pd.DataFrame(M)
pairdf.insert(0, 'repertoire_index', np.arange(n))
pairdf.to_csv(os.path.join(OUT,'cycle02_pair_overlap_matrix.csv'), index=False)
sh = pd.DataFrame(shared_rows, columns=['junction_aa','n_repertoires','n_pos','n_neg'])
sh = sh.sort_values(['n_repertoires','n_pos'], ascending=False)
sh.to_csv(os.path.join(OUT,'cycle02_shared_sequences.csv.gz'), index=False, compression='gzip')
print('shared sequences table:', sh.shape, 'prevalence distribution:', sh.n_repertoires.value_counts().head(8).to_dict())

res = dict(cycle='C2', code='cycle02_v1.py', seed=SEED, n_repertoires=n,
           n_unique_shared_sequences=int(len(sh)), n_shared_pair_events=int(M.sum()/2),
           pair_overlap_observed=obs,
           pair_permutation=dict(n_perm=NPERM, null_within_mean=null_center,
                                 p_within_two_sided=float(p_within_two),
                                 p_pos_pos_upper=float(p_pp), p_neg_neg_upper=float(p_nn),
                                 p_pos_vs_neg_diff_two_sided=float(p_diff)),
           publicness_features=fdf.to_dict('records'),
           loo_label_conditional=lo)
with open(os.path.join(OUT,'cycle02_results.json'),'w') as f: json.dump(res,f,indent=2)
print('done')
