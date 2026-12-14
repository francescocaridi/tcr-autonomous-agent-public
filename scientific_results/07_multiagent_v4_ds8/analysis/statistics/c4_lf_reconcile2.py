"""LABEL-FREE follow-up to c4_lf_reconcile.py (V4 DS8, D10, cycle 4; POST HOC, after the c4 full run).
Which usage block linearly predicts the within-cell deviation d (primary) and its fixed-weight DS-core version:
V-gene-resolved columns vs V call-resolution columns (family-only / slash / unknown / VA) vs J vs length bins?
Also simple label-free correlations of d with age, depth and frac_D_unknown. D["y"] and D["grp"] are NOT used.
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
LOG = open(os.path.join(WORK, "c4_lf_reconcile2.log"), "w")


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
d, e, dds = col["d_primary"], col["e_primary"], col["d_DS_core"]
VG = D["VG"]["frac"][:, :-1]
names = D["VG"]["names"][:-1]
res_cols = [k for k, s in enumerate(names) if s.endswith("_famonly") or "/" in s or s.startswith("TCRBVA")
            or "pooled" in s]
gene_cols = [k for k in range(len(names)) if k not in res_cols]
p(f"V columns: {len(names)} total; call-resolution columns ({len(res_cols)}): "
  + ", ".join(names[k] for k in res_cols))
kn = cm.age_knots(D["age"])
M1 = np.column_stack([cm.rcs_basis(D["age"], kn), D["sexF"], D["sexNA"], D["log_nrows"], D["log_templates"], D["batch"]])


def r2(yv, Z):
    X = np.column_stack([np.ones(N), Z])
    b = np.linalg.lstsq(X, yv, rcond=None)[0]
    res = yv - X @ b
    k = np.linalg.matrix_rank(X)
    a = 1 - res @ res / np.sum((yv - yv.mean()) ** 2)
    return f"{a:.3f} (adj {1 - (1 - a) * (N - 1) / (N - k):.3f}, rank {k})"


blocks = [("V gene-resolved cols", VG[:, gene_cols]), ("V call-resolution cols", VG[:, res_cols]),
          ("all V cols", VG), ("J", D["J"]["frac"][:, :-1]), ("LEN bins", D["LEN"]["frac"][:, :-1]),
          ("M1 (age RCS, sex, depth, batch)", M1), ("HLA (M2 block)", D["HLA"])]
for nm, Z in blocks:
    p(f"   R^2 ~ {nm:32s}: d {r2(d, Z)}; d_DS_core {r2(dds, Z)}; e {r2(e, Z)}")
for nm, v in [("age", D["age"]), ("log10 rows", D["log_nrows"]), ("log10 templates", D["log_templates"]),
              ("frac_D_unknown (PL, L>=9)", col["frac_D_unknown_PL_L9"]), ("e (usage-expected)", e)]:
    p(f"   corr(d, {nm}) = {np.corrcoef(d, v)[0, 1]:+.3f}; corr(d_DS_core, {nm}) = {np.corrcoef(dds, v)[0, 1]:+.3f}")
p("No label statistic computed.")
