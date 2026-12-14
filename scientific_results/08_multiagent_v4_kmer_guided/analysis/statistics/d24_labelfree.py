#!/usr/bin/env python
"""D24 label-free step (no T1D labels used for any statistic):
 A3: missing / non-numeric age check in metadata.csv and d02_covariates.tsv; np.digitize band of any NaN age.
 H7b design facts: HLA5 / HLA9 group sizes (label-free), number of cells and cell-size distribution for each design.
 Timing of the H7b unit of work with SYNTHETIC labels (seed 2026122400), incl. one pseudo-HLA replicate.
Output: results/statistics/D24_labelfree_checks.json"""
import os, sys, json, time, datetime, csv
sys.path.insert(0, "/workspace/work/statistics")
import numpy as np
import d24_common as c24
import d09_common as d9

T0 = time.time()
res = {"start_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), "labels_used": False}
# ---------------- A3 ----------------
with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    md = list(csv.DictReader(fh))
raw = [m["age"] for m in md]
nonnum = []
for i, a in enumerate(raw):
    try:
        v = float(a)
        if not np.isfinite(v):
            nonnum.append((i, a))
    except ValueError:
        nonnum.append((i, a))
M = d9.load_meta()
age = M["age"]
a3 = {"metadata_rows": len(raw), "metadata_age_empty_or_nonnumeric_or_nonfinite": len(nonnum),
      "metadata_examples": nonnum[:10], "d02_covariates_age_nan": int(np.isnan(age).sum()),
      "d02_covariates_age_min_max": [float(np.nanmin(age)), float(np.nanmax(age))],
      "age_band_edges": d9.AGE_EDGES,
      "ageband_counts": {int(k): int(v) for k, v in zip(*np.unique(M["ageband"], return_counts=True))},
      "digitize_of_nan_would_be": int(np.digitize(np.array([np.nan]), d9.AGE_EDGES)[0]),
      "metadata_vs_covariates_age_max_abs_diff": float(np.nanmax(np.abs(np.array([float(a) for a in raw]) - age))) if not nonnum else None,
      "n_rows_nonpositive": int((M["n_rows"] <= 0).sum()),
      "sexcat_counts": {int(k): int(v) for k, v in zip(*np.unique(M["sexcat"], return_counts=True))}}
res["A3_missing_age_check"] = a3
print(json.dumps(a3), flush=True)
# ---------------- design facts (label-free) ----------------
h5 = c24.hla5(M); dq602 = M["mk"]["DQB1*06:02(protective)"]; h9 = c24.hla9(M, dq602)
res["HLA5_counts"] = {int(k): int(v) for k, v in zip(*np.unique(h5, return_counts=True))}
res["HLA9_counts"] = {int(k): int(v) for k, v in zip(*np.unique(h9, return_counts=True))}
res["HLA5_unknown_includes_all_empty"] = int(((M["hla_all_empty"] == 1) & (h5 == 4)).sum())
res["n_all_HLA_empty"] = int(M["hla_all_empty"].sum())
bA = c24.base_strata(M, "A"); bD = c24.base_strata(M, "D")
designs = {"base_A": bA, "base_D": bD, "D1_D_x_HLA5": bD * 10 + h5, "D2_A_x_HLA5": bA * 10 + h5, "D3_A_x_HLA9": bA * 10 + h9}
dz = {}
for k, s in designs.items():
    _, cnt = np.unique(s, return_counts=True)
    dz[k] = {"n_cells": int(len(cnt)), "n_singleton_cells": int((cnt == 1).sum()), "rows_in_singleton_cells": int(cnt[cnt == 1].sum()),
             "median_cell_size": float(np.median(cnt))}
res["design_cells_labelfree"] = dz
print(json.dumps(dz), flush=True)
# ---------------- timing with synthetic labels ----------------
t1 = time.time()
X, scan, wc, rare, PR = c24.load_X()
res["timing_load_X_s"] = round(time.time() - t1, 1)
rng = np.random.default_rng(2026122400)
ys = (rng.random(M["n"]) < 298 / 908).astype(float)  # synthetic labels, independent of everything
t1 = time.time()
E, sd, info = c24.strat_EV(designs["D1_D_x_HLA5"], ys, X)
res["timing_strat_EV_s"] = round(time.time() - t1, 2)
t1 = time.time()
Yp = c24.fast_strat_perms(ys, designs["D1_D_x_HLA5"], 250, 2026122401)
res["timing_250_perms_generation_s"] = round(time.time() - t1, 2)
t1 = time.time()
nc = c24.null_tail(X, rare, Yp, E, sd)
res["timing_250_null_columns_tailcounts_s"] = round(time.time() - t1, 2)
t1 = time.time()
g = c24.pseudo_group(h5, bD, ys, 2026122402)
E2, sd2, _ = c24.strat_EV(bD * 10 + g, ys, X)
Yp2 = c24.fast_strat_perms(ys, bD * 10 + g, 250, 2026122403)
nc2 = c24.null_tail(X, rare, Yp2, E2, sd2)
res["timing_one_pseudo_replicate_P250_s"] = round(time.time() - t1, 2)
res["synthetic_null_tail_means_D1_(sanity)"] = [float(v) for v in nc.mean(1)]
import resource
res["peak_rss_MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
res["seconds_total"] = round(time.time() - T0, 1)
res["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
with open(os.path.join(c24.RES, "D24_labelfree_checks.json"), "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps({k: v for k, v in res.items() if k.startswith("timing") or k in ("peak_rss_MB", "seconds_total", "HLA5_counts", "HLA9_counts", "synthetic_null_tail_means_D1_(sanity)")}, indent=1))
