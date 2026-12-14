"""D18 Task 1 (errata, D14 minor item 8): BH q-values within the cycle-4 exploratory family X1.

Arithmetic on stored p-values in results/statistics/c4_effects.tsv (rows family == X1_usage, endpoint AROM_e).
No data, labels or models are touched; no new statistic is computed. Reports BH over all 16 X1 e-tests (M0 + M2,
8 cell definitions), and separately within M0 and within M2 (8 each), because the plan wording ("BH reported within
each family") does not say whether M0 and M2 form one family.
Output: printed only (transcribed into results/statistics/c1c4_errata_D14_D16.md).
"""
import csv

import numpy as np

PATH = "/workspace/results/statistics/c4_effects.tsv"


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    o = np.argsort(p)
    q = np.empty(n)
    run = 1.0
    for rank in range(n, 0, -1):
        i = o[rank - 1]
        run = min(run, p[i] * n / rank)
        q[i] = run
    return q


rows = []
with open(PATH) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["family"] == "X1_usage" and r["endpoint"] == "AROM_e":
            rows.append(r)
assert len(rows) == 16, len(rows)
p_all = [float(r["p"]) for r in rows]
q_all = bh(p_all)
q_within = {}
for adj in ("M0", "M2"):
    idx = [i for i, r in enumerate(rows) if r["adjust"] == adj]
    qq = bh([p_all[i] for i in idx])
    for i, q in zip(idx, qq):
        q_within[i] = q
print("cells adjust beta[lo,hi] p q_BH16 q_BH8(within adjust)")
for i, r in enumerate(rows):
    print(f"{r['cells']:5s} {r['adjust']} {float(r['beta']):+.3f} [{float(r['lo']):+.3f}, {float(r['hi']):+.3f}] "
          f"p={p_all[i]:.3g} q16={q_all[i]:.3g} q8={q_within[i]:.3g}")
print("DONE")
