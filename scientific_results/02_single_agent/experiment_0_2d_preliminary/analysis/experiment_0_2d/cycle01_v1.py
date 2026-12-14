"""Experiment 0.2D, Cycle 1: global 1-mer/2-mer composition association.

Statistical unit: repertoire (n=100). Labels are permuted only at repertoire
level. Features are computed from distinct (deduplicated) filtered sequences.

Pre-registered amendment (made before execution and before seeing any result):
the originally planned inner-CV penalty selection was replaced by a fixed,
a-priori L2 strength C=0.1 so that the full 500-permutation calibration of the
nested evaluation is computationally feasible. The model is thus fully
pre-specified; no label-dependent tuning occurs.
"""
import os, json, time
import numpy as np, pandas as pd
from collections import Counter
from scipy import stats
from scipy.optimize import minimize

SEED = 42
D = '/workspace/data/experiment_0_2_input'
OUT = '/workspace/results/experiment_0_2d'
AA = 'ACDEFGHIKLMNPQRSTVWY'
rng = np.random.default_rng(SEED)

meta = pd.read_csv(os.path.join(D, 'metadata.csv.gz'))
y = meta['label_positive'].astype(int).values

# ---------- load distinct sequences ----------
def load_sets():
    sets = []
    for fn in meta['filename']:
        s = pd.read_csv(os.path.join(D, fn), sep='\t')['junction_aa'].dropna().astype(str)
        sets.append(set(s))
    return sets



def roc_auc(y, score):
    y = np.asarray(y); score = np.asarray(score)
    r = stats.rankdata(score)
    n1 = int(y.sum()); n0 = len(y) - n1
    return (r[y == 1].sum() - n1*(n1+1)/2) / (n1*n0)

def stratified_folds(y, n_splits, rng):
    idx = np.arange(len(y)); folds = [[] for _ in range(n_splits)]
    for cls in np.unique(y):
        ci = idx[y == cls].copy(); rng.shuffle(ci)
        for k, part in enumerate(np.array_split(ci, n_splits)):
            folds[k].extend(part.tolist())
    return [(np.array(sorted(set(idx) - set(f))), np.array(sorted(f))) for f in folds]

def fit_logreg(X, y, C=0.1):
    # objective 0.5*||w||^2 + C*sum log(1+exp(-y*(Xw+b))), intercept unpenalized
    ysign = 2*y - 1
    n, p = X.shape
    def obj(theta):
        w = theta[:p]; b = theta[p]
        z = X @ w + b
        m = -ysign * z
        # stable log(1+exp(m))
        loss_terms = np.where(m > 0, m + np.log1p(np.exp(-np.abs(m))), np.log1p(np.exp(-np.abs(m))))
        val = 0.5*np.dot(w, w) + C*loss_terms.sum()
        g = -ysign * (1/(1+np.exp(-m)))  # d loss / dz
        gw = w + C*(X.T @ g)
        gb = C*g.sum()
        return val, np.concatenate([gw, [gb]])
    theta0 = np.zeros(p+1)
    r = minimize(obj, theta0, jac=True, method='L-BFGS-B',
                 options={'maxiter': 200, 'ftol': 1e-10, 'gtol': 1e-7})
    return r.x[:p], r.x[p]

def predict_scores(X, w, b):
    return X @ w + b

raw_sets = load_sets()

def keep_canonical(s):
    return len(s) >= 5 and s[0] == 'C' and all(c in AA for c in s)

def kmer_features(seqsets, filter_canonical=True, dedup=True):
    X = np.zeros((len(seqsets), 420), dtype=np.float64)
    for i, ss in enumerate(seqsets):
        c1 = Counter(); c2 = Counter(); n1 = 0; n2 = 0
        for s in ss:
            if filter_canonical and not keep_canonical(s):
                continue
            n1 += len(s)
            for a in s:
                c1[a] += 1
            for j in range(len(s) - 1):
                c2[s[j:j+2]] += 1
                n2 += 1
        for a in AA:
            X[i, AA.index(a)] = c1[a] / max(n1, 1)
        for j, a in enumerate(AA):
            for k, b in enumerate(AA):
                X[i, 20 + j*20 + k] = c2[a+b] / max(n2, 1)
    return X

def kmer_features_allrows(filter_canonical=True):
    X = np.zeros((len(meta), 420), dtype=np.float64)
    for i, fn in enumerate(meta['filename']):
        s = pd.read_csv(os.path.join(D, fn), sep='\t')['junction_aa'].dropna().astype(str)
        c1 = Counter(); c2 = Counter(); n1 = 0; n2 = 0
        for q in s:
            if filter_canonical and not keep_canonical(q):
                continue
            n1 += len(q)
            for a in q: c1[a] += 1
            for j in range(len(q)-1):
                c2[q[j:j+2]] += 1; n2 += 1
        for a in AA: X[i, AA.index(a)] = c1[a]/max(n1,1)
        for j,a in enumerate(AA):
            for k,b in enumerate(AA): X[i,20+j*20+k] = c2[a+b]/max(n2,1)
    return X

X = kmer_features(raw_sets, True, True)
print('X shape', X.shape, 'feature row sums (1mer block)', X[:, :20].sum(1)[:3])

# ---------- fixed-C repeated CV ----------
C_FIXED = 0.1

def cv_oof_auc(X, y, n_repeats=5, n_splits=5, seed=SEED, permute=False, perm_rng=None):
    aucs = []
    for r in range(n_repeats):
        rng_local = np.random.default_rng(seed + 1000*r)
        y_use = perm_rng.permutation(y) if permute else y
        folds = stratified_folds(y_use, n_splits, rng_local)
        oof = np.zeros(len(y))
        for tr, te in folds:
            mu = X[tr].mean(0); sd = X[tr].std(0); sd[sd == 0] = 1.0
            Xtr = (X[tr] - mu) / sd; Xte = (X[te] - mu) / sd
            w, b = fit_logreg(Xtr, y_use[tr], C_FIXED)
            oof[te] = predict_scores(Xte, w, b)
        aucs.append(roc_auc(y_use, oof))
    return np.array(aucs)

t0 = time.time()
obs_aucs = cv_oof_auc(X, y)
obs_mean = float(obs_aucs.mean()); obs_sd = float(obs_aucs.std(ddof=1))
print(f'observed CV AUC mean={obs_mean:.4f} sd={obs_sd:.4f} repeats={np.round(obs_aucs,3)} ({time.time()-t0:.1f}s)')

NPERM = 500
perm_means = []
for p in range(NPERM):
    pr = np.random.default_rng(SEED + 7919*p + 1)
    a = cv_oof_auc(X, y, n_repeats=5, n_splits=5, seed=SEED + 31*p,
                   permute=True, perm_rng=pr)
    perm_means.append(float(a.mean()))
    if (p+1) % 100 == 0:
        print('perm', p+1, 'elapsed', round(time.time()-t0,1))
perm_means = np.array(perm_means)
pval = (1 + int((perm_means >= obs_mean).sum())) / (1 + NPERM)
print(f'permutation p={pval:.4f}; null mean={perm_means.mean():.4f} sd={perm_means.std():.4f} q95={np.quantile(perm_means,.95):.4f}')

# ---------- secondary univariate k-mer tests (BH) ----------
names = [f'aa_{a}' for a in AA] + [f'km_{a}{b}' for a in AA for b in AA]
rows = []
for j, nm in enumerate(names):
    x1 = X[y == 1, j]; x0 = X[y == 0, j]
    t, p = stats.ttest_ind(x1, x0, equal_var=False)
    md = x1.mean() - x0.mean()
    rows.append((nm, x0.mean(), x1.mean(), md, t, p))
df = pd.DataFrame(rows, columns=['feature','mean_neg','mean_pos','diff','t','p'])
# BH
order = np.argsort(df['p'].values); m = len(df)
q = np.empty(m); prev = 1.0
for rank, idx in enumerate(order[::-1]):
    r = m - rank
    prev = min(prev, df['p'].values[idx] * m / r)
    q[idx] = prev
df['q'] = q
df = df.sort_values('p')
df.to_csv(os.path.join(OUT, 'cycle01_univariate_kmers.csv'), index=False)
print('BH q<0.05 count:', int((df['q'] < 0.05).sum()))
print(df.head(12).round(5).to_string(index=False))

# ---------- confound / robustness checks ----------
# lengths per repertoire (canonical distinct)
lens = []
for ss in raw_sets:
    L = [len(s) for s in ss if keep_canonical(s)]
    lens.append(np.mean(L))
lens = np.array(lens)
tlen, plen = stats.ttest_ind(lens[y==1], lens[y==0], equal_var=False)
auc_len = roc_auc(y, lens)
print(f'mean length pos={lens[y==1].mean():.3f} neg={lens[y==0].mean():.3f} t-test p={plen:.4g} length-alone AUC={auc_len:.3f}')

# QC by group
qc = pd.read_csv(os.path.join(OUT, 'qc_per_repertoire.csv'))
qc['y'] = y
qrows = []
for col in ['n_unique','uniq_frac','len_med','len_max']:
    t, p = stats.ttest_ind(qc.loc[qc.y==1, col], qc.loc[qc.y==0, col], equal_var=False)
    qrows.append((col, qc.loc[qc.y==1,col].mean(), qc.loc[qc.y==0,col].mean(), p))

# sensitivity A: canonical filter, all rows with duplicates (frequency weighted)
XA = kmer_features_allrows(True)
aucA = cv_oof_auc(XA, y, n_repeats=5)
# sensitivity B: no C-start filter, distinct, length>=5
X_noC = kmer_features(raw_sets, False, True)
aucB = cv_oof_auc(X_noC, y, n_repeats=5)
print('sensitivity dup/freq AUC', np.round(aucA,3).mean(), np.round(aucA,3))
print('sensitivity no-C-filter AUC', np.round(aucB,3).mean(), np.round(aucB,3))

# no-C filter actually still filters length>=5 via keep_canonical=False? fix: explicit
def kmer_features_noc(seqsets):
    X = np.zeros((len(seqsets), 420), dtype=np.float64)
    for i, ss in enumerate(seqsets):
        c1=Counter(); c2=Counter(); n1=0; n2=0
        for s in ss:
            if len(s) < 5 or not all(c in AA for c in s): continue
            n1 += len(s)
            for a in s: c1[a]+=1
            for j in range(len(s)-1): c2[s[j:j+2]]+=1; n2+=1
        for a in AA: X[i,AA.index(a)] = c1[a]/max(n1,1)
        for j,a in enumerate(AA):
            for k,b in enumerate(AA): X[i,20+j*20+k]=c2[a+b]/max(n2,1)
    return X
X_noc2 = kmer_features_noc(raw_sets)
aucB2 = cv_oof_auc(X_noc2, y, n_repeats=5)
print('sensitivity no-C-filter (proper) AUC', np.round(aucB2,3).mean(), np.round(aucB2,3))

res = dict(
    cycle='C1', code='cycle01_v1.py', seed=SEED,
    n_repertoires=int(len(y)), n_pos=int(y.sum()), n_neg=int((1-y).sum()),
    n_features=420, model='L2 logistic regression, C=0.1 fixed',
    cv='repeated stratified 5-fold x5 repeats', n_permutations=NPERM,
    observed_auc_mean=obs_mean, observed_auc_sd=obs_sd,
    observed_auc_repeats=[float(a) for a in obs_aucs],
    permutation_p=pval, null_mean=float(perm_means.mean()), null_sd=float(perm_means.std()),
    null_q95=float(np.quantile(perm_means,.95)),
    n_kmers_bh_q05=int((df['q']<0.05).sum()),
    top_kmers=df.head(10)[['feature','mean_neg','mean_pos','diff','q']].to_dict('records'),
    length_pos_mean=float(lens[y==1].mean()), length_neg_mean=float(lens[y==0].mean()),
    length_test_p=float(plen), length_alone_auc=float(auc_len),
    qc_checks=[dict(feature=a, pos_mean=float(b), neg_mean=float(c), welch_p=float(d)) for a,b,c,d in qrows],
    sensitivity_duplicate_weighted_auc_mean=float(aucA.mean()),
    sensitivity_no_C_filter_auc_mean=float(aucB2.mean()),
    sensitivity_no_C_filter_auc_repeats=[float(a) for a in aucB2],
)
with open(os.path.join(OUT,'cycle01_results.json'),'w') as f: json.dump(res,f,indent=2)
np.savez_compressed(os.path.join(OUT,'cycle01_features.npz'), X=X, X_dupweighted=XA,
                    X_noC=X_noc2, y=y, features=np.array(names))
print('done', round(time.time()-t0,1),'s')
