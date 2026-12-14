"""Write the FREEZE entry (first entry) of d14_out/runlog.jsonl: sha256 of the frozen design and all D14 scripts."""
import os, json, time, hashlib
OUT = '/workspace/work/statistics/d14_out'
WS = '/workspace/work/statistics'
DESIGN = '/workspace/results/statistics/D14_cycle3_frozen_design.md'
FILES = ['d14_common.py', 'd14_fast.py', 'd14_run.py', 'd14_enc.py', 'd14_build.py', 'd11_common.py', 'd02_core.py',
         'd14_summarize.py', 'd14_t1d_readout.py', 'd14_check.py', 'd14_verify_fast.py', 'd14_feas_time.py', 'd14_freeze.py']
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
path = os.path.join(OUT, 'runlog.jsonl')
assert not os.path.exists(path), 'runlog already exists: freeze entry must be the first entry'
rec = {'event': 'FREEZE', 'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'design': DESIGN,
       'design_sha256': sha(DESIGN), 'code_sha256': {f: sha(os.path.join(WS, f)) for f in FILES},
       'prior_outputs_label_free': ['feas_time.json', 'build_b1.json', 'build_b3.json', 'build_summary.json',
                                    'fam_inc_hist.npy', 'check.json', 'verify_fast.json'],
       'calibration_runs_before_freeze': 0, 'real_T1D_readout_of_new_representation': False}
with open(path, 'w') as f:
    f.write(json.dumps(rec) + '\n')
print(json.dumps(rec, indent=1))
