"""D02: distribution of the candidate batch proxy (repertoires with >1% non-canonical junctions,
mostly junctions not ending in F/W) by study group, and association with depth/age. Descriptive."""
import csv, json, os
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu

OUT = '/workspace/work/statistics/d02_out'
cov = list(csv.DictReader(open(os.path.join(OUT, 'covariates.tsv')), delimiter='\t'))
endfw = np.array([float(r['frac_not_endFW']) for r in cov])
nc = np.array([float(r['frac_noncanonical']) for r in cov])
flag = nc > 0.01
grp = np.array([r['study_group'] for r in cov])
lab = np.array([int(r['label_positive']) for r in cov])
age = np.array([float(r['age']) for r in cov])
nrows = np.array([float(r['n_rows']) for r in cov])
ts = np.array([float(r['templates_sum']) for r in cov])
# bimodality check: histogram of log10 frac_not_endFW
hist, edges = np.histogram(np.log10(endfw), bins=20)
out = {
    'n_flag': int(flag.sum()),
    'gap_check_frac_not_endFW': {'max_unflagged': float(endfw[~flag].max()), 'min_flagged': float(endfw[flag].min())},
    'log10_not_endFW_hist': {'counts': hist.tolist(), 'edges': [round(e, 2) for e in edges]},
    'by_group': {g: '%d/%d (%.1f%%)' % ((flag & (grp == g)).sum(), (grp == g).sum(), 100 * (flag & (grp == g)).mean() / (grp == g).mean()) for g in ['T1D', 'CTRL', 'FDR', 'SDR']},
    'fisher_T1D_vs_NEG': [float(x) for x in fisher_exact([[int((flag & (lab == 1)).sum()), int((~flag & (lab == 1)).sum())], [int((flag & (lab == 0)).sum()), int((~flag & (lab == 0)).sum())]])],
    'median_n_rows_flag_vs_not': [float(np.median(nrows[flag])), float(np.median(nrows[~flag]))],
    'median_templates_flag_vs_not': [float(np.median(ts[flag])), float(np.median(ts[~flag]))],
    'median_age_flag_vs_not': [float(np.median(age[flag])), float(np.median(age[~flag]))],
    'mwu_p_nrows': float(mannwhitneyu(nrows[flag], nrows[~flag]).pvalue),
    'mwu_p_age': float(mannwhitneyu(age[flag], age[~flag]).pvalue),
}
json.dump(out, open(os.path.join(OUT, 'batchproxy.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
