"""D02: inspect flagged rare-sharing pairs (metadata comparison) and rare-sharing O/E of HLA-identical pairs.
Descriptive only; no label-TCR association is computed."""
import csv, json, os, itertools
import numpy as np

OUT = '/workspace/work/statistics/d02_out'
rows = list(csv.DictReader(open('/workspace/data/ds8/metadata.csv', newline='')))
LOCI = ['A', 'B', 'C', 'DPA1', 'DPB1', 'DQA1', 'DQB1', 'DRB1', 'DRB3', 'DRB4', 'DRB5']
M = np.load(os.path.join(OUT, 'rare_sharing_counts_inc2to5.npy'))
R = M.shape[0]
deg = M.sum(1).astype(float)
E = np.outer(deg, deg) / deg.sum()
OE = M / E


def g(i):
    r = rows[i]
    return {'group': r['study_group_description'], 'sex': r['sex'], 'age': round(float(r['age']), 2),
            'hla': ' '.join(r[L] for L in LOCI)}


flag_pairs = [(219, 348), (100, 233), (5, 420), (264, 330)]
res = {'flagged': []}
for i, j in flag_pairs:
    hi, hj = [rows[i][L] for L in LOCI], [rows[j][L] for L in LOCI]
    same = sum(1 for a, b in zip(hi, hj) if sorted(a.split(';')) == sorted(b.split(';')) and a != '')
    res['flagged'].append({'i': i, 'j': j, 'OE': round(float(OE[i, j]), 2), 'shared': int(M[i, j]), 'rep_i': g(i), 'rep_j': g(j),
                           'n_loci_identical_genotype': same, 'n_loci_typed_both': sum(1 for a, b in zip(hi, hj) if a and b)})
# HLA-identical pairs: rare-sharing O/E
sig = {}
for i, r in enumerate(rows):
    vals = [r[L] for L in LOCI]
    if any(v == '' or 'NA' in v for v in vals):
        continue
    sig.setdefault(tuple(tuple(sorted(v.split(';'))) for v in vals), []).append(i)
pairs = [p for v in sig.values() if len(v) > 1 for p in itertools.combinations(v, 2)]
oe_ident = [float(OE[i, j]) for i, j in pairs]
res['hla_identical_pairs'] = {'n_pairs': len(pairs), 'OE_values': sorted(round(x, 2) for x in oe_ident),
                              'pairs': [{'i': i, 'j': j, 'OE': round(float(OE[i, j]), 2), 'gi': rows[i]['study_group_description'], 'gj': rows[j]['study_group_description'],
                                         'age_i': round(float(rows[i]['age']), 1), 'age_j': round(float(rows[j]['age']), 1)} for i, j in pairs]}
iu = np.triu_indices(R, 1)
res['all_pairs_OE_quantiles'] = {q: round(float(np.percentile(OE[iu], q)), 3) for q in (50, 90, 99, 99.9)}
json.dump(res, open(os.path.join(OUT, 'pair_check.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
