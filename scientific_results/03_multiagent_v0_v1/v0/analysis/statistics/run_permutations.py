"""Repertoire-level label permutation null.

Each permutation re-runs the ENTIRE pipeline (fold-internal standardization,
screening, inner-CV selection of M and lambda, fit, scoring) on a shuffled label
vector. One repeat per permutation with seed 0, i.e. exactly the protocol used for
the observed statistic `auc_seed0`.

Endpoints per permutation: P_JNC34 (primary), B3 (mandatory comparator),
F_JNC34 (incremental model). Same fold partition is used across endpoints for a
given permutation because fold seeds and labels are identical.

Writes null_distribution.csv incrementally (crash-safe) and null_summary.json.
"""
import sys, time, json
import numpy as np
import pandas as pd

import tcr_ml as M
from endpoints import load_features, build_endpoints

NP_PERM = int(sys.argv[1]) if len(sys.argv) > 1 else 200
BENCH = "--bench" in sys.argv
OUT = "/workspace/work/statistics"
SEED = 0
BASE_SEED = 20261116

f = load_features()
y = f["labels"].astype(int)
ep = build_endpoints(f, "unique")
EPS = ["P_JNC34", "B3", "F_JNC34"]

t0 = time.time()
rows = []
path = f"{OUT}/null_distribution.csv"
n_done = 0
for p in range(1, NP_PERM + 1):
    rng = np.random.default_rng(BASE_SEED + p)
    yp = y.copy()
    yp = yp[rng.permutation(len(yp))]
    rec = dict(perm=p)
    for name in EPS:
        r = M.cv_run(ep[name]["X"], yp, SEED, screen_ok=ep[name]["screen_ok"])
        rec[f"auc_{name}"] = M.auc_score(yp, r["oof"])
    rec["delta_F_minus_B3"] = rec["auc_F_JNC34"] - rec["auc_B3"]
    rows.append(rec)
    n_done += 1
    if p <= 10 or p % 25 == 0:
        print(f"perm {p:4d}  auc_P={rec['auc_P_JNC34']:.4f} auc_B3={rec['auc_B3']:.4f} "
              f"delta={rec['delta_F_minus_B3']:+.4f}  t={time.time()-t0:.1f}s", flush=True)
    if p % 10 == 0:
        pd.DataFrame(rows).to_csv(path, index=False)
pd.DataFrame(rows).to_csv(path, index=False)

el = time.time() - t0
meta = dict(n_permutations=n_done, seed=BASE_SEED, cv_seed=SEED,
            seconds_total=el, seconds_per_perm=el / n_done,
            mc_resolution=1.0 / (n_done + 1))
with open(f"{OUT}/null_summary.json", "w") as fh:
    json.dump(meta, fh, indent=2)
print(json.dumps(meta, indent=2))
