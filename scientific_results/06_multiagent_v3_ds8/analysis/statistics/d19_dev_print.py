"""Display-only: compact per-level view of d19_out/dev_summary.json (no computation)."""
import json
S = json.load(open('/workspace/work/statistics/d19_out/dev_summary.json'))
for k, d in S['levels'].items():
    print(k, d['params'], 'n', d['n'], 'wit', round(d['mean_wit'], 1), 'pres', round(d['mean_fam_presence'], 1),
          'cols', round(d['mean_n_fam_cols'], 1))
    print('  power x/n: C3', d['power_C3_prod_sauc']['x'], 'K5', d['power_K5_wburden_sauc']['x'],
          'K1a', d['power_K1_adj']['x'], 'K2a', d['power_K2_adj']['x'], 'K3a', d['power_K3_adj']['x'], 'K4a', d['power_K4_adj']['x'],
          'K1u', d['power_K1_unadj']['x'], 'K2u', d['power_K2_unadj']['x'], 'K3u', d['power_K3_unadj']['x'], 'K4u', d['power_K4_unadj']['x'])
    print('  arms', {a[4:]: round(d[a]['mean'], 3) for a in d if a.startswith('arm_')})
    print('  sel/fold planted', round(d['planted_selected_per_fold'], 2), 'total', round(d['total_selected_per_fold'], 1),
          'cvZcc', d.get('planted_cv_fold_Z', {}).get('Zcc108'), 'carriers', d.get('planted_cv_fold_Z', {}).get('train_carriers_mean'),
          'globZadj', d.get('planted_global_Z', {}).get('Zadj108'))
