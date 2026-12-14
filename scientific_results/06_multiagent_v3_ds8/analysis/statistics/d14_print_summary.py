"""Print detailed fields of d14_out/calibration_summary.json (read-only display)."""
import json
S = json.load(open('/workspace/work/statistics/d14_out/calibration_summary.json'))
print({k: v for k, v in S.items() if k not in ('levels', 'null', 'gate')})
for k, v in S['null'].items():
    print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items()})
for l, d in S['levels'].items():
    print('LEVEL', l, d['params'], 'n', d['n_rep'])
    for key in ('fam|0.0001|sauc_all', 'fam|0.0001|sauc_S4', 'fam|0.001|sauc_all', 'fam|0.001|sauc_S4',
                'exact|0.0001|sauc_all', 'exact|0.0001|sauc_S4', 'exact|0.001|sauc_all', 'exact|0.001|sauc_S4'):
        e = d[key]
        print('   %-24s mean %.4f sd %.4f eff %+.4f power %2d/%d CP %.3f-%.3f' % (key, e['mean'], e['sd'], e['effect'], e['x'], d['n_rep'], e['cp95'][0], e['cp95'][1]))
    print('   mcnemar fam_only', d['paired_fam_only'], 'exact_only', d['paired_exact_only'], 'p', round(d['mcnemar_exact_p'], 4))
    print('   ', {k: (round(v, 3) if isinstance(v, float) else v) for k, v in d.items()
                   if k.startswith('mean_') or k.startswith('planted_') or k.startswith('nsel')})
