"""D02: compact dataset-wide profile summaries for the report (label-blind except group column for QC outliers)."""
import csv, json, os
import numpy as np

OUT = '/workspace/work/statistics/d02_out'
ps = json.load(open(os.path.join(OUT, 'profile_summary.json')))
h = np.array(ps['length_hist_all_rows'])
cdf = np.cumsum(h) / h.sum()
qs = {q: int(np.searchsorted(cdf, q / 100)) for q in (1, 5, 25, 50, 75, 95, 99)}
v = list(csv.DictReader(open(os.path.join(OUT, 'vcall_counts.tsv')), delimiter='\t'))
tot = sum(int(r['n_rows']) for r in v)
amb = sum(int(r['n_rows']) for r in v if '/' in r['v_call'])
fam = sum(int(r['n_rows']) for r in v if r['v_call'].startswith('TCRBV') and '/' not in r['v_call'] and '-' not in r['v_call'])
unk = sum(int(r['n_rows']) for r in v if not r['v_call'].startswith('TCRBV'))
orph = sum(int(r['n_rows']) for r in v if 'or09' in r['v_call'])
prof = list(csv.DictReader(open(os.path.join(OUT, 'repertoire_profile.tsv')), delimiter='\t'))
cov = {r['repertoire_id']: r for r in csv.DictReader(open(os.path.join(OUT, 'covariates.tsv')), delimiter='\t')}
nc = np.array([float(p['frac_noncanonical']) for p in prof])
hi = [(p['repertoire_id'], cov[p['repertoire_id']]['study_group'], round(float(p['frac_noncanonical']), 4), round(float(p['frac_not_endFW']), 4)) for p in prof if float(p['frac_noncanonical']) > 0.01]
nrows = np.array([int(p['n_rows']) for p in prof])
ts = np.array([int(p['templates_sum']) for p in prof])
tmax = np.array([int(p['templates_max']) for p in prof])
f1 = np.array([float(p['frac_templates_eq1']) for p in prof])
out = {
    'junction_length_quantiles_all_rows': qs, 'length_min_max': [int(np.flatnonzero(h)[0]), int(np.flatnonzero(h)[-1])],
    'vcall_rows_total': tot, 'v_ambiguous_slash_frac': amb / tot, 'v_family_level_frac': fam / tot, 'v_unknown_frac': unk / tot, 'v_orphon_frac': orph / tot,
    'noncanonical_rows_total': int(round(sum(float(p['frac_noncanonical']) * int(p['n_rows']) for p in prof))),
    'noncanonical_frac_overall': float(sum(float(p['frac_noncanonical']) * int(p['n_rows']) for p in prof) / nrows.sum()),
    'n_reps_noncanonical_gt_1pct': len(hi), 'reps_noncanonical_gt_1pct': hi,
    'n_rows_per_rep': {'min': int(nrows.min()), 'median': float(np.median(nrows)), 'max': int(nrows.max())},
    'templates_sum_per_rep': {'min': int(ts.min()), 'median': float(np.median(ts)), 'max': int(ts.max())},
    'templates_max_per_rep_median': float(np.median(tmax)), 'frac_rows_templates_eq1_median': float(np.median(f1)),
    'spearman_nrows_templates_sum': float(np.corrcoef(np.argsort(np.argsort(nrows)), np.argsort(np.argsort(ts)))[0, 1]),
    'any_templates_le0': int(sum(int(p['n_templates_le0_or_bad']) for p in prof)),
}
json.dump(out, open(os.path.join(OUT, 'profile_compact.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
