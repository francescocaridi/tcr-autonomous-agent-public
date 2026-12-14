"""D19 Part 0: read-only lookup of cycle-3 numbers needed for the wording corrections (no recomputation of any
analysis). Reads d14_out/calibration_summary.json; computes Clopper-Pearson lower bounds for x/48 (arithmetics only)."""
import json
from scipy.stats import beta as Beta

S = json.load(open('/workspace/work/statistics/d14_out/calibration_summary.json'))
L = S['levels']
out = {'L4_mcnemar_p': L['4']['mcnemar_exact_p'], 'L4_discordant': [L['4']['paired_fam_only'], L['4']['paired_exact_only']],
       'L2_mcnemar_p': L['2']['mcnemar_exact_p'], 'L2_discordant': [L['2']['paired_fam_only'], L['2']['paired_exact_only']],
       'L2_fam_1e-3': L['2']['fam|0.001|sauc_all'], 'L4_fam_1e-3': L['4']['fam|0.001|sauc_all'],
       'L2_fam_S4': L['2']['fam|0.0001|sauc_S4'],
       'max_cp_lower_any_level_fam': max(L[k]['fam|0.0001|sauc_all']['cp95'][0] for k in L),
       'cp_lower_x_of_48': {x: float(Beta.ppf(0.025, x, 48 - x + 1)) for x in range(28, 36)},
       'cp_lower_ge_0.8_needs_x_of_48': min(x for x in range(1, 49) if Beta.ppf(0.025, x, 48 - x + 1) >= 0.8)}
print(json.dumps(out, indent=1))
