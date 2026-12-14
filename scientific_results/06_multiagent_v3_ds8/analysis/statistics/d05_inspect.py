"""D05 checkpoint inspection: record counts, duplicates, timing, integrity of null JSONL files.
usage: d05_inspect.py within|unres [n_print]"""
import sys, json
import numpy as np

mode = sys.argv[1]
npr = int(sys.argv[2]) if len(sys.argv) > 2 else 0
path = '/workspace/work/statistics/d05_out/null_%s.jsonl' % mode
recs, bad = [], 0
for line in open(path):
    line = line.strip()
    if not line:
        continue
    try:
        recs.append(json.loads(line))
    except Exception:
        bad += 1
bs = [r['b'] for r in recs]
secs = np.array([r['sec'] for r in recs])
print('mode', mode, 'records', len(recs), 'unique_b', len(set(bs)), 'bad_lines', bad,
      'min_b', min(bs) if bs else None, 'max_b', max(bs) if bs else None,
      'sec_mean', round(float(secs.mean()), 2) if secs.size else None,
      'n_pos_all_298', all(r['n_pos'] == 298 for r in recs))
missing = sorted(set(range(max(bs) + 1)) - set(bs)) if bs else []
print('missing_b_below_max', missing[:50])
for r in recs[:npr]:
    k = 'C|0.0001|oe' if mode == 'within' else 'M|0.0001|oe'
    m = r['metrics'][k]
    print(r['b'], r['seed'], r['sec'], r['n_flipped'], 'auc', round(m['auc'], 4), 'sauc_all', round(m['sauc_all'], 4),
          'nsel', r['nsel'][k], 'LRT', round(m['c2']['LRT'], 3) if 'c2' in m else None)
