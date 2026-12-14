"""Read-only inspection of inherited D3 artifacts (no computation of new statistics)."""
import json
import numpy as np

j = json.load(open('/workspace/results/statistics/c1x_cv.json'))
print(list(j.keys()))
for m in ['COV', 'COVX', 'COV+T_H12', 'COVX+T_H12']:
    print(m, np.round(j['results'][m]['repeat_aucs'], 4).tolist(), np.round(j['results'][m]['boot_ci'], 4).tolist(),
          j['results'][m]['chosen_C'])
print(j['deltas']['COV+T_H12 - COV'])
print(j['repeat_delta']['COV+T_H12 - COV'])
print(j['subsets']['CTRL'].keys())
print(j['permutation']['p_emp'], j['fold_check'])
z = np.load('/workspace/work/statistics/c1x_cache/c1x_features_full.npz')
print({k: z[k].shape for k in z.files})
print(list(z['jvoc']))
z2 = np.load('/workspace/work/statistics/c1x_cache/c1x_oof_primary.npz')
print(z2.files)
print(open('/workspace/results/statistics/c1x_block_lrt.tsv').read())
lines = open('/workspace/results/statistics/c1x_group_display.tsv').read().split('\n')
h = lines[0].split('\t')
for ln in lines[1:]:
    if ln.startswith('aromatic') or ln.startswith('aa_F') or ln.startswith('aa_W') or ln.startswith('aa_Y'):
        print({a: b for a, b in zip(h, ln.split('\t'))})
s = json.load(open('/workspace/results/statistics/c1x_assoc_summary.json'))
print(s['decisions'])
print(s['pooled_categories'])
