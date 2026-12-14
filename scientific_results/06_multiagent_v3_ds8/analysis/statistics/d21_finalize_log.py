"""Final runlog entry: sha256 of every executed D21 script and every D21 output/result file."""
import sys, os
sys.path.insert(0, '/workspace/work/statistics')
import d21_common as C

WS = '/workspace/work/statistics'
scripts = ['d21_freeze.py', 'd21_common.py', 'd21_check.py', 'd21_readout.py', 'd21_deviation.py',
           'd21_readout_v2.py', 'd21_finalize_log.py']
outs = ['check.json', 'readout.json'] + sorted(f for f in os.listdir(C.OUT) if f.endswith('.npz'))
C.log({'event': 'FINAL', 'executed_scripts_sha256': {f: C.sha256(os.path.join(WS, f)) for f in scripts},
       'executed_status': {'d21_freeze.py': 'ok', 'd21_check.py': 'ok', 'd21_readout.py': 'failed (Pool PermissionError)',
                           'd21_deviation.py': 'ok', 'd21_readout_v2.py': 'ok', 'd21_finalize_log.py': 'ok'},
       'outputs_sha256': {f: C.sha256(os.path.join(C.OUT, f)) for f in outs},
       'design_sha256': C.sha256(C.DESIGN),
       'results_md_sha256': C.sha256('/workspace/results/statistics/D21_cycle5_results.md'),
       'overall_verdict': 'WEAKENS (null-bounded)'})
print('final logged')
