"""Write the FREEZE entry (first entry) of d21_out/runlog.jsonl: sha256 of the D21 design and every D21 script,
plus inherited modules imported. Asserts no readout output exists."""
import os, json, time, hashlib, glob
OUT = '/workspace/work/statistics/d21_out'
WS = '/workspace/work/statistics'
DESIGN = '/workspace/results/statistics/D21_cycle5_frozen_design.md'
os.makedirs(OUT, exist_ok=True)
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
path = os.path.join(OUT, 'runlog.jsonl')
assert not os.path.exists(path), 'runlog exists: FREEZE must be the first entry'
assert not glob.glob(os.path.join(OUT, 'readout*')) and not glob.glob(os.path.join(OUT, 'scores_*')), 'readout outputs exist'
scripts = ['d21_common.py', 'd21_check.py', 'd21_readout.py', 'd21_freeze.py']
inherited = ['d11_common.py', 'd02_core.py']
rec = {'event': 'FREEZE', 'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'design': DESIGN,
       'design_sha256': sha(DESIGN), 'code_sha256': {f: sha(os.path.join(WS, f)) for f in scripts},
       'inherited_imported_sha256': {f: sha(os.path.join(WS, f)) for f in inherited},
       'real_T1D_readout_of_D21_quantities_before_freeze': False}
with open(path, 'w') as f:
    f.write(json.dumps(rec) + '\n')
print(json.dumps(rec, indent=1))
