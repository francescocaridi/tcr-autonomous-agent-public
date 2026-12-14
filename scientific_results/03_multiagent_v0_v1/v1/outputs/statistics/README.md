# TCR statistics pilot (exploratory) - how to reproduce
Environment: Python 3 standard library only (numpy/sklearn not installed).
Run from /workspace/work/statistics:
1. python3 s1_load.py     - unique junction_aa set per repertoire -> data.pkl
2. python3 s2_diag.py     - H3 diagnostics (seed 1, 1000 label perms) -> h3_diagnostics.json
3. python3 s3_h1.py 1000  - H1 nested CV (5-fold, 3 repeats, seeds 11-13) plus 1000 label-permutation nulls (seed 7) -> h1_nested_cv.json
Unit of analysis: repertoire (n=100). H2 (k-mer/similarity) was not run (budget).
Feature selection (Fisher, one-sided per direction, top K by p) is done inside each training fold only.
