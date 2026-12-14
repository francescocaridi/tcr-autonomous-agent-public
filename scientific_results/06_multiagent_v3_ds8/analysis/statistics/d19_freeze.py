"""Write the FREEZE entry (first entry) of d19_out/runlog.jsonl for the cycle-4 DECISION (no instrument frozen).
Hashes: frozen decision/design file, Part 0/1 reports, every executed D19 script, every inherited module imported,
and every development output. Asserts that no confirmation-seed output exists."""
import os, json, time, hashlib, glob
OUT = '/workspace/work/statistics/d19_out'
WS = '/workspace/work/statistics'
RS = '/workspace/results/statistics'
DESIGN = os.path.join(RS, 'D19_cycle4_frozen_design.md')
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
path = os.path.join(OUT, 'runlog.jsonl')
assert not os.path.exists(path), 'runlog already exists: freeze entry must be the first entry'
conf = [p for p in glob.glob(os.path.join(OUT, '*')) if os.path.basename(p).startswith(('conf', 'null_conf', 'planted_conf', 'readout'))]
assert not conf, 'confirmation/readout outputs exist: %s' % conf
scripts = ['d19_p0_lookup.py', 'd19_common.py', 'd19_dev.py', 'd19_dev_summarize.py', 'd19_dev_print.py', 'd19_freeze.py']
inherited = ['d14_common.py', 'd14_fast.py', 'd11_common.py', 'd02_core.py']
dev_out = ['devlog.jsonl', 'dev_null.jsonl', 'dev_planted.jsonl', 'dev_summary.json', 'dev_summary_stdout.txt']
rec = {'event': 'FREEZE', 'decision': 'NO_INSTRUMENT', 'time_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
       'design': DESIGN, 'design_sha256': sha(DESIGN),
       'reports_sha256': {os.path.basename(p): sha(p) for p in (os.path.join(RS, 'D19_cycle3_correction_addendum.md'),
                                                               os.path.join(RS, 'D19_cycle4_diagnosis.md'))},
       'code_sha256': {f: sha(os.path.join(WS, f)) for f in scripts},
       'inherited_imported_sha256': {f: sha(os.path.join(WS, f)) for f in inherited},
       'dev_outputs_sha256': {f: sha(os.path.join(OUT, f)) for f in dev_out},
       'n_candidate_instruments_evaluated_in_development': 9,
       'executed_scripts_not_in_devlog': ['d19_p0_lookup.py (Part 0 lookup, read-only)', 'd19_dev_summarize.py (2 runs)',
                                          'd19_dev_print.py (display)'],
       'note_dev_py_changed_between_runs': 'DEV_LEVELS extended (levels 10-14) after the L2/L4 summary; both hashes in devlog.jsonl',
       'confirmation_seed_outputs_exist': False, 'confirmation_seed_range_reserved_unused': 'SEED19+500000 and above',
       'real_T1D_readout_any_similarity_representation': False, 'd14_t1d_readout_executed': False,
       'readout_policy': 'WITHHOLD (no instrument frozen; H-B stopping rule in force)'}
with open(path, 'w') as f:
    f.write(json.dumps(rec) + '\n')
print(json.dumps(rec, indent=1))
