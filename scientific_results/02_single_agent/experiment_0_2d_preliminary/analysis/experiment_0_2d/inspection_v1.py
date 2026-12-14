"""Experiment 0.2D - initial data-contract and basic QC inspection.
No label-conditioned scientific comparison is performed here.
"""
import gzip, os, json
import pandas as pd, numpy as np

D = '/workspace/data/experiment_0_2_input'
OUT = '/workspace/results/experiment_0_2d'
meta = pd.read_csv(os.path.join(D,'metadata.csv.gz'))
assert meta.shape == (100,3), meta.shape
assert set(meta.columns) == {'repertoire_id','filename','label_positive'}
assert meta['label_positive'].value_counts().to_dict() == {False:50, True:50}
assert meta['repertoire_id'].nunique()==100 and meta['filename'].nunique()==100
assert all(os.path.exists(os.path.join(D,f)) for f in meta.filename)

AA = set('ACDEFGHIKLMNPQRSTVWY')
recs=[]
all_seqs=set()
for _,r in meta.iterrows():
    x = pd.read_csv(os.path.join(D,r.filename), sep='\t')
    assert x.columns.tolist()==['junction_aa'], (r.filename, x.columns)
    s = x['junction_aa']
    n=len(s); nna=int(s.isna().sum()); ndup=int(s.dropna().duplicated().sum())
    u=pd.Series(s.dropna().unique())
    lens=u.astype(str).str.len()
    bad=sum(1 for q in u if any(c not in AA for c in q))
    nonC=sum(1 for q in u if not str(q).startswith('C'))
    recs.append(dict(filename=r.filename, n_rows=n, n_missing=nna, n_dup_rows=ndup,
                     n_unique=len(u), uniq_frac=len(u)/n,
                     len_min=int(lens.min()), len_med=float(lens.median()), len_max=int(lens.max()),
                     n_invalid_chars=bad, n_not_start_C=nonC))
    all_seqs.update(u)
qc=pd.DataFrame(recs)
qc.to_csv(os.path.join(OUT,'qc_per_repertoire.csv'),index=False)
print('rows per file:', qc.n_rows.unique())
print('missing total:', qc.n_missing.sum())
print('invalid-char unique sequences total:', qc.n_invalid_chars.sum())
print('not-start-C unique sequences total:', qc.n_not_start_C.sum())
print(qc[['n_unique','uniq_frac','len_min','len_med','len_max']].describe().round(3).to_string())
print('global unique sequences:', len(all_seqs))
# sequence length distribution pooled over unique-per-repertoire union
pooled=pd.Series([len(q) for q in all_seqs])
print('pooled union length quantiles:', pooled.quantile([0,.01,.05,.5,.95,.99,1]).to_dict())
print('start residue counts (top):', pd.Series([q[0] for q in all_seqs]).value_counts().head(8).to_dict())
