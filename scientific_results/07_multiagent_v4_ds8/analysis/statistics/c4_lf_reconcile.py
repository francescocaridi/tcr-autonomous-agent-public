"""LABEL-FREE reconciliation check (V4 DS8, D10, cycle 4; POST HOC, written after the c4 full run).

Question: cycle 1 [D5] found the M3-adjusted label effect on central aromatic f drops to +0.018 after linear
adjustment for raw V-gene + J + length-bin fractions (GLF), with R^2 = 0.90 within NEG; cycle 4 found the usage-implied
expectation e carries little of the label effect, while the within-cell deviation d carries most of it. This script asks,
WITHOUT labels, how much of f, e and d (and the DS variants) is LINEARLY predictable from the same GLF columns across
all 908 repertoires. This shows whether d is usage-correlated beyond the mechanical expectation.
Uses: c4_repertoire_decomp.tsv (label-free per-repertoire values), cycle-1 GLF columns and covariates (label-free
metadata: age, sex, depth, batch proxy, HLA). D["y"] and D["grp"] are NOT used anywhere in this script.
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
LOG = open(os.path.join(WORK, "c4_lf_reconcile.log"), "w")


def p(s):
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


D = cm.load_all()
N = D["N"]
with open(os.path.join(RES, "c4_repertoire_decomp.tsv"), newline="") as fh:
    R = list(csv.DictReader(fh, delimiter="\t"))
assert [r["repertoire_id"] for r in R] == D["ids"]
col = {k: np.array([float(r[k]) for r in R]) for k in R[0] if k != "repertoire_id"}
f, e, d = col["fstar_primary"], col["e_primary"], col["d_primary"]
# GLF exactly as in c1x_posthoc2_aromatic.py line 94
GLF = np.column_stack([D["VG"]["frac"][:, :-1], D["J"]["frac"][:, :-1], D["LEN"]["frac"][:, :-1]])
kn = cm.age_knots(D["age"])
M3 = np.column_stack([cm.rcs_basis(D["age"], kn), D["sexF"], D["sexNA"], D["log_nrows"], D["log_templates"], D["batch"],
                      D["HLA"], D["HLA_alleles"]] + [v for v in D["covx_extra_raw"].values()])


def r2(yv, Z):
    X = np.column_stack([np.ones(N), Z])
    b = np.linalg.lstsq(X, yv, rcond=None)[0]
    res = yv - X @ b
    k = np.linalg.matrix_rank(X)
    r2_ = 1 - res @ res / np.sum((yv - yv.mean()) ** 2)
    return r2_, 1 - (1 - r2_) * (N - 1) / (N - k), k


p(f"GLF columns {GLF.shape[1]} (V-gene {D['VG']['frac'].shape[1]-1}, J {D['J']['frac'].shape[1]-1}, "
  f"LEN {D['LEN']['frac'].shape[1]-1}); M3 columns {M3.shape[1]}; n={N} (all repertoires; no labels)")
for nm, Z in [("GLF", GLF), ("M3", M3), ("M3+GLF", np.column_stack([M3, GLF]))]:
    for vn, v in [("f (cycle-1 central aromatic)", col["f_cycle1"]), ("e (primary usage-expected)", e),
                  ("d (primary within-cell)", d), ("d_DS_core", col["d_DS_core"]), ("d_DS_support", col["d_DS_support"])]:
        a, aa, k = r2(v, Z)
        p(f"   R^2({vn:30s} ~ {nm:7s}) = {a:.3f} (adjusted {aa:.3f}; rank {k})")
# how much of d is predictable from GLF beyond M3 (partial R^2), label-free
a3 = r2(d, M3)[0]
a3g = r2(d, np.column_stack([M3, GLF]))[0]
p(f"partial R^2 of d on GLF given M3: {(a3g - a3) / (1 - a3):.3f}")
p("No label statistic computed.")
