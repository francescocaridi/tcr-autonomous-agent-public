"""D14 label-free feasibility timing: parse/encode/key generation on a few repertoires. Reads only
repertoire_id/filename from metadata (no labels)."""
import os, sys, csv, time, json, resource
import numpy as np
sys.path.insert(0, '/workspace/work/statistics')
import d14_enc as E

rows = list(csv.DictReader(open('/workspace/data/ds8/metadata.csv', newline='')))
items = [(r['repertoire_id'], r['filename']) for r in rows]
rng = np.random.default_rng(14140002)
pick = rng.choice(len(items), 12, replace=False)
out = []
for i in pick:
    rid, fn = items[i]
    t0 = time.time()
    codes, L, n = E.parse_codes(os.path.join(E.DATA, fn))
    t1 = time.time()
    h = E.exact_hash(codes, L)
    t2 = time.time()
    k, p = E.family_keys(codes, L, h)
    uk = np.unique(k)
    t3 = time.time()
    out.append({'i': int(i), 'n_rows': n, 'n_canon': int(L.size), 'n_unique_h': int(np.unique(h).size),
                'n_keys': int(k.size), 'n_unique_keys': int(uk.size), 't_parse': round(t1 - t0, 3),
                't_hash': round(t2 - t1, 3), 't_keys': round(t3 - t2, 3)})
    print(out[-1], flush=True)
tot = {kk: float(np.sum([o[kk] for o in out])) for kk in ('n_rows', 'n_canon', 'n_keys', 'n_unique_keys', 't_parse', 't_hash', 't_keys')}
tot['maxrss_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
tot['sec_per_row'] = (tot['t_parse'] + tot['t_hash'] + tot['t_keys']) / tot['n_rows']
tot['proj_total_cpu_s_all_rows'] = tot['sec_per_row'] * 93636523
tot['proj_keys_total'] = tot['n_unique_keys'] / tot['n_rows'] * 93636523
print(json.dumps(tot, indent=1))
os.makedirs('/workspace/work/statistics/d14_out', exist_ok=True)
json.dump({'sample': out, 'total': tot}, open('/workspace/work/statistics/d14_out/feas_time.json', 'w'), indent=1)
