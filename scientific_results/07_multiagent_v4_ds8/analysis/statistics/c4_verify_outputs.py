"""Integrity check of the c4_analysis_r1.py full-mode outputs (V4 DS8, D10). Reads outputs only; computes no new
label statistic. Checks presence, row counts, NaNs, JSON/TSV/log consistency of the primary readout and BH q-values."""
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
out = []


def p(s):
    print(s, flush=True)
    out.append(s)


def tsv(name):
    with open(os.path.join(RES, name), newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


for f in ["c4_effects.tsv", "c4_positional.tsv", "c4_usage_contrib.tsv", "c4_repertoire_decomp.tsv", "c4_summary.json"]:
    path = os.path.join(RES, f)
    p(f"{f}: exists {os.path.exists(path)}, size {os.path.getsize(path)} B")
S = json.load(open(os.path.join(RES, "c4_summary.json")))
p(f"summary keys: {list(S.keys())}")
p(f"script {S.get('script')}; mode {S['mode']}; runtime {S['runtime_s']:.1f}s; maxRSS {S['maxRSS_MB']:.0f} MB")
E = tsv("c4_effects.tsv")
P = tsv("c4_positional.tsv")
C = tsv("c4_usage_contrib.tsv")
R = tsv("c4_repertoire_decomp.tsv")
p(f"rows: effects {len(E)}, positional {len(P)} (expect 60), contrib {len(C)}, decomp {len(R)} (expect 908)")
fam = {}
for r in E:
    fam[r["family"]] = fam.get(r["family"], 0) + 1
p(f"effects rows by family: {fam}")
nan_beta = [r for r in E if r["beta"] in ("nan", "") or not np.isfinite(float(r["beta"]))]
p(f"effects rows with non-finite beta: {len(nan_beta)}")
p(f"positional rows with non-finite dev_p: {sum(not np.isfinite(float(r['dev_p'])) for r in P)}")
dec = np.array([[float(r[k]) for k in list(R[0].keys())[1:]] for r in R])
p(f"decomp non-finite values: {int((~np.isfinite(dec)).sum())}")
# primary consistency
prim = [r for r in E if r["family"] == "PRIMARY"]
assert len(prim) == 1
pr = prim[0]
pj = S["primary"]["beta_d_M2"]
p(f"PRIMARY tsv beta {float(pr['beta']):+.6f} [{float(pr['lo']):+.6f}, {float(pr['hi']):+.6f}] n={pr['n']} adjust={pr['adjust']}; "
  f"json {pj['beta']:+.6f} [{pj['lo']:+.6f}, {pj['hi']:+.6f}]; category {S['primary']['category']}; B {S['primary']['B']:+.6f}")
# re-apply the frozen category rule from the stored numbers
bd, be, B = pj, S["primary"]["beta_e_M2"], S["primary"]["B"]
if bd["lo"] > 0:
    cat = "INTRINSIC" if bd["beta"] >= 0.5 * B else "PARTLY INTRINSIC"
elif bd["hi"] < 0:
    cat = "OPPOSITE"
elif bd["hi"] < 0.5 * B and be["lo"] > 0:
    cat = "USAGE-MEDIATED"
else:
    cat = "INCONCLUSIVE"
p(f"category re-derived from stored numbers: {cat} (matches: {cat == S['primary']['category']})")
# recompute BH for the secondary family from stored p-values
sec = [r for r in E if r["family"] == "secondary"]
qs = cm.bh([float(r["p"]) for r in sec])
p(f"secondary rows {len(sec)}; max |q_stored - q_recomputed| {max(abs(float(r['q']) - q) for r, q in zip(sec, qs)):.2e}")
# recompute the primary estimate independently from the decomp file (classical OLS point estimate)
D = cm.load_all()
ids = [r["repertoire_id"] for r in R]
assert ids == D["ids"]
d = np.array([float(r["d_primary"]) for r in R]) / S["s_f"]
kn = cm.age_knots(D["age"])
X = np.column_stack([np.ones(D["N"]), D["y"], cm.rcs_basis(D["age"], kn), D["sexF"], D["sexNA"], D["log_nrows"],
                     D["log_templates"], D["batch"], D["HLA"]])
b = np.linalg.lstsq(X, d, rcond=None)[0]
p(f"independent lstsq re-estimate of beta_d (M2) from c4_repertoire_decomp.tsv: {b[1]:+.6f} "
  f"(diff vs stored {b[1]-pj['beta']:+.1e}; file values have 8 significant digits)")
f1 = np.array([float(r["f_cycle1"]) for r in R])
p(f"f_cycle1 equals cycle-1 aromatic_frac_central: max|diff| {np.max(np.abs(f1 - D['H1_scalar']['aromatic_frac_central'])):.1e}")
log = open(os.path.join(WORK, "c4_analysis_r1_full.log")).read()
p(f"log last line: {log.strip().splitlines()[-1]}")
with open(os.path.join(WORK, "c4_verify_outputs.log"), "w") as fh:
    fh.write("\n".join(out) + "\n")
