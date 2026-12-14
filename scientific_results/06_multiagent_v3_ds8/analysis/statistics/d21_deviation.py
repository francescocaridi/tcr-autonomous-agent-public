"""Log the failure of the frozen d21_readout.py at the exact-null calibration step and register the execution-only
deviation d21_readout_v2.py (sequential map instead of multiprocessing.Pool; no statistical change)."""
import sys, json
sys.path.insert(0, '/workspace/work/statistics')
import d21_common as C

C.assert_freeze(['/workspace/work/statistics/d21_common.py', '/workspace/work/statistics/d21_readout.py'])
C.log({'event': 'RUN_FAILED', 'script': 'd21_readout.py',
       'error': 'PermissionError [Errno 1] Operation not permitted: multiprocessing.Pool(2) (Python 3.14 default '
                'forkserver start method) could not create an AF_UNIX socket under the sandbox',
       'completed_before_failure': 'rep0/S4/rep1/rep2 readouts of all three alleles (rep0 printed to stdout and '
                                   'PROGRESS-logged; S4/rep1/rep2 computed in memory only, not saved); '
                                   'scores_*_rep0.npz saved; readout.json NOT written',
       'not_run': 'exact-null calibration (full re-runs), verdict assignment',
       'observed_before_deviation': {'DQB1*03:02': {'S': 0.44730679156908665, 'p_upper': 0.8147185281471853},
                                     'DQB1*02:01': {'S': 0.4268292682926829, 'p_upper': 0.8728127187281272},
                                     'A*02:01': {'S': 0.5654205607476636, 'p_upper': 0.4362818590704648}}})
C.log({'event': 'DEVIATION', 'id': 'DEV1', 'new_script': 'd21_readout_v2.py',
       'new_script_sha256': C.sha256('/workspace/work/statistics/d21_readout_v2.py'),
       'description': 'execution-only change: full re-run calibration tasks executed sequentially (built-in map) '
                      'instead of multiprocessing.Pool(2); all statistics, seeds, B, K, thresholds and the verdict '
                      'mapping unchanged; v2 asserts bit-identical reproduction of the rep0 S values observed in the '
                      'failed run before continuing; rep0 score files are written as scores_*_rep0_v2.npz (failed-run files kept). Calibration and verdict are now executed after the primary '
                      'numbers were seen; both are mechanical pre-registered rules (no analyst choice).'})
print('logged')
