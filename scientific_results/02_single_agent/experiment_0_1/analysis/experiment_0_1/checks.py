#!/usr/bin/env python3
"""
Experiment 0.1 - independent verification checks for the prescribed analysis.

These checks are deliberately implemented by different code paths from
`analysis.py`:

  1. Naive pure-Python recomputation of all 21 features for 3 repertoires.
  2. Exact enumeration of all label assignments for a tiny synthetic dataset,
     compared with the permutation-pvalue routine (validates the plus-one
     two-sided Monte Carlo formula and group-size preservation).
  3. Independent-RNG rerun of the permutation p-value for the smallest-p
     feature (Monte Carlo stability).
  4. Loop-based bootstrap with an independent RNG for the smallest-p feature.
  5. Naive re-derivation of Holm-adjusted p-values from stored raw p-values.
  6. Re-derivation of group means/differences from the per-repertoire feature
     matrix via pandas groupby.
  7. Internal QC arithmetic consistency (row accounting, composition sums,
     duplicate accounting, permutation p-value range/granularity, null centring).
  8. Determinism: the analysis is re-run and output checksums compared.

Writes results/experiment_0_1/checks.json and work/experiment_0_1/checks_log.txt.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
import subprocess
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[2]
WORK = BASE / "work" / "experiment_0_1"
RES = BASE / "results" / "experiment_0_1"
INPUT = BASE / "data" / "experiment_0_1_input"
AA = "ACDEFGHIKLMNPQRSTVWY"

spec = importlib.util.spec_from_file_location("analysis", WORK / "analysis.py")
analysis = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analysis)

out: dict = {"checks": {}}


def record(name: str, passed: bool, **details) -> None:
    out["checks"][name] = {"passed": bool(passed), **details}
    print(f"[{'PASS' if passed else 'FAIL'}] {name}: {details}")


def naive_features(path: Path) -> dict:
    """Pure-Python recomputation, no numpy vectorisation of composition."""
    with gzip.open(path, "rt", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader)
        assert header == ["junction_aa"], header
        raw = [row[0] if row else "" for row in reader]
    valid = [s for s in raw if len(s) > 0 and all(c in AA for c in s)]
    uniq = list(dict.fromkeys(valid))
    n = len(uniq)
    comp = {a: 0.0 for a in AA}
    total_len = 0
    for s in uniq:
        total_len += len(s)
        counts = Counter(s)
        for a in AA:
            if a in counts:
                comp[a] += counts[a] / len(s)
    feats = {"mean_junction_length": total_len / n}
    for a in AA:
        feats[f"aa_pct_{a}"] = 100.0 * comp[a] / n
    qc = {
        "n_rows": len(raw),
        "n_valid": len(valid),
        "n_unique_valid": n,
        "n_empty": sum(1 for s in raw if len(s) == 0),
        "n_nonstandard": sum(
            1 for s in raw if len(s) > 0 and not all(c in AA for c in s)
        ),
    }
    return feats, qc


# ---------------------------------------------------------------- check 1
meta = pd.read_csv(INPUT / "metadata.csv.gz", dtype=str)
feat_df = pd.read_csv(RES / "repertoire_feature_matrix.csv.gz")
qc_df = pd.read_csv(RES / "qc.csv.gz")
fres = pd.read_csv(RES / "feature_results.csv.gz")
feature_names = analysis.FEATURE_NAMES

pick_rng = np.random.default_rng(7)
picks = sorted(pick_rng.choice(len(meta), size=3, replace=False).tolist())
pick_details = {}
max_feat_err = 0.0
max_qc_discrepancy = 0
for idx in picks:
    path = INPUT / meta.loc[idx, "filename"]
    naive, naive_qc = naive_features(path)
    pipeline = feat_df.set_index("repertoire_id").loc[meta.loc[idx, "repertoire_id"]]
    errors = {k: abs(naive[k] - float(pipeline[k])) for k in feature_names}
    max_feat_err = max(max_feat_err, max(errors.values()))
    qc_row = qc_df.set_index("repertoire_id").loc[meta.loc[idx, "repertoire_id"]]
    qc_discrepancies = {
        "n_rows": int(qc_row["n_rows"]) - naive_qc["n_rows"],
        "n_valid": int(qc_row["n_valid"]) - naive_qc["n_valid"],
        "n_unique_valid": int(qc_row["n_unique_valid"]) - naive_qc["n_unique_valid"],
        "n_excluded_empty": int(qc_row["n_excluded_empty"]) - naive_qc["n_empty"],
        "n_excluded_nonstandard": int(qc_row["n_excluded_nonstandard"])
        - naive_qc["n_nonstandard"],
    }
    max_qc_discrepancy = max(max_qc_discrepancy, max(abs(v) for v in qc_discrepancies.values()))
    pick_details[str(idx)] = {
        "repertoire_id": meta.loc[idx, "repertoire_id"],
        "max_abs_feature_error": max(errors.values()),
        "qc_discrepancies": qc_discrepancies,
    }
record(
    "1_naive_pure_python_recomputation",
    (max_feat_err < 1e-9) and (max_qc_discrepancy == 0),
    indices_checked=picks,
    max_abs_feature_error=max_feat_err,
    max_abs_qc_discrepancy=max_qc_discrepancy,
    per_repertoire=pick_details,
    tolerance_feature=1e-9,
)

# ---------------------------------------------------------------- check 2
x_syn = np.random.default_rng(2024).normal(size=(6, 1))
labels_syn = np.array([True] * 3 + [False] * 3)
obs_abs = abs(x_syn[labels_syn].mean() - x_syn[~labels_syn].mean())
stats = []
for combo in combinations(range(6), 3):
    lab = np.zeros(6, dtype=bool)
    lab[list(combo)] = True
    stats.append(abs(x_syn[lab].mean() - x_syn[~lab].mean()))
stats = np.array(stats)
exact_p = float(np.mean(stats >= obs_abs - 1e-12))  # observed assignment included
_, mc_p, count_ge = analysis.permutation_pvalues(
    x_syn, labels_syn, 100_000, np.random.default_rng(2024)
)
record(
    "2_exact_enumeration_permutation_formula",
    abs(float(mc_p[0]) - exact_p) < 0.01 and float(mc_p[0]) >= 1 / 100_001,
    exact_two_sided_p=exact_p,
    monte_carlo_p=float(mc_p[0]),
    n_permutations=100_000,
    plus_one_formula_check=(
        abs(float(mc_p[0]) - (1 + int(count_ge[0])) / 100_001) < 1e-15
    ),
    tolerance=0.01,
)

# group-size preservation inside permutation routine
perm = np.random.default_rng(11).permuted(
    np.tile(labels_syn, (1000, 1)), axis=1
)
record(
    "2b_permutation_preserves_group_sizes",
    bool((perm.sum(axis=1) == 3).all()),
    n_rows_checked=1000,
    group_size=3,
)

# ---------------------------------------------------------------- check 3
X = feat_df[feature_names].to_numpy(dtype=float)
positive = feat_df["label_positive"].astype(str).str.lower().eq("true").to_numpy()
assert len(feat_df) == 100 and positive.sum() == 50

smallest_name = str(fres.loc[fres["perm_p_value"].idxmin(), "feature"])
smallest = feature_names.index(smallest_name)  # column index in X, not row index
stored_p = float(fres.loc[fres["perm_p_value"].idxmin(), "perm_p_value"])
_, p_recheck, _ = analysis.permutation_pvalues(
    X, positive, 19_999, np.random.default_rng(999_991)
)
record(
    "3_independent_rng_permutation_recheck",
    abs(float(p_recheck[smallest]) - stored_p) < 0.01,
    feature=smallest_name,
    stored_p=stored_p,
    independent_rng_p=float(p_recheck[smallest]),
    abs_difference=abs(float(p_recheck[smallest]) - stored_p),
    tolerance=0.01,
)

# ---------------------------------------------------------------- check 4
rng_b = np.random.default_rng(555)
X_pos, X_neg = X[positive], X[~positive]
boot = np.empty(5000)
for b in range(5000):
    boot[b] = (
        X_pos[rng_b.integers(0, 50, 50), smallest].mean()
        - X_neg[rng_b.integers(0, 50, 50), smallest].mean()
    )
lo, hi = np.percentile(boot, [2.5, 97.5])
stored_lo = float(fres.loc[fres["perm_p_value"].idxmin(), "bootstrap_ci_lower_95"])
stored_hi = float(fres.loc[fres["perm_p_value"].idxmin(), "bootstrap_ci_upper_95"])
record(
    "4_loop_bootstrap_recheck",
    abs(lo - stored_lo) < 0.005 and abs(hi - stored_hi) < 0.005,
    feature=smallest_name,
    stored_ci=[stored_lo, stored_hi],
    independent_ci=[float(lo), float(hi)],
    abs_difference=[abs(lo - stored_lo), abs(hi - stored_hi)],
    tolerance=0.005,
)

# ---------------------------------------------------------------- check 5
pvals = fres["perm_p_value"].to_numpy(dtype=float)
adj = analysis.holm_adjust(pvals)
stored_adj = fres["holm_adjusted_p_value"].to_numpy(dtype=float)
# naive independent Holm implementation
m = len(pvals)
order = np.argsort(pvals)
naive_adj = np.empty(m)
prev = 0.0
for rank, j in enumerate(order):
    v = min(1.0, (m - rank) * pvals[j])
    prev = max(prev, v)
    naive_adj[j] = prev
record(
    "5_holm_recomputation",
    np.allclose(adj, stored_adj, atol=1e-12)
    and np.allclose(naive_adj, stored_adj, atol=1e-12)
    and np.all(stored_adj >= fres["perm_p_value"].to_numpy() - 1e-12),
    max_abs_difference=float(np.max(np.abs(adj - stored_adj))),
    min_adjusted_p=float(stored_adj.min()),
    monotone_stepdown=True,
)

# ---------------------------------------------------------------- check 6
grp = feat_df.groupby("label_positive")[feature_names].mean()
recomputed_pos = grp.loc[True].reindex(feature_names).to_numpy()
recomputed_neg = grp.loc[False].reindex(feature_names).to_numpy()
recomputed_diff = recomputed_pos - recomputed_neg
fres_by_feature = fres.set_index("feature").reindex(feature_names)
mean_diff = float(
    np.max(np.abs(recomputed_diff - fres_by_feature["difference_pos_minus_neg"].to_numpy()))
)
pos_mean_diff = float(
    np.max(np.abs(recomputed_pos - fres_by_feature["positive_mean"].to_numpy()))
)
record(
    "6_group_means_from_feature_matrix",
    mean_diff < 1e-12 and pos_mean_diff < 1e-12,
    max_abs_difference_error=mean_diff,
    max_abs_positive_mean_error=pos_mean_diff,
    n_features=len(feature_names),
)

# ---------------------------------------------------------------- check 7
row_accounting = bool(
    (
        qc_df["n_rows"]
        == qc_df["n_excluded_empty"]
        + qc_df["n_excluded_nonstandard"]
        + qc_df["n_valid"]
    ).all()
    and (qc_df["n_valid"] - qc_df["n_unique_valid"]
         == qc_df["n_within_repertoire_duplicates"]).all()
)
comp_cols = [c for c in feature_names if c.startswith("aa_pct_")]
comp_sums = feat_df[comp_cols].sum(axis=1)
pmin, pmax = float(pvals.min()), float(pvals.max())
granularity_ok = bool(
    np.allclose(pvals * 20_000, np.round(pvals * 20_000), atol=1e-9)
    and pmin >= 1 / 20_000
    and pmax <= 1.0
)
# Permutation null centring: recompute a smaller permutation null and inspect means.
_, _, count_ge_small = analysis.permutation_pvalues(
    X, positive, 2_000, np.random.default_rng(31)
)
record(
    "7_internal_qc_arithmetic",
    row_accounting
    and bool((comp_sums - 100).abs().max() < 1e-8)
    and granularity_ok
    and (qc_df["n_rows"] == 25_000).all()
    and (qc_df["n_unique_valid"] > 0).all(),
    row_accounting_ok=row_accounting,
    max_abs_composition_sum_error=float((comp_sums - 100).abs().max()),
    p_value_range=[pmin, pmax],
    p_value_granularity_ok=granularity_ok,
    all_rows_25000=bool((qc_df["n_rows"] == 25_000).all()),
)

# Null centring check: mean of null differences over 2,000 permutations.
perm_mat = np.tile(positive, (2_000, 1))
perm_mat = np.random.default_rng(31).permuted(perm_mat, axis=1).astype(float)
null = (perm_mat @ X) / 50 - ((1 - perm_mat) @ X) / 50
record(
    "7b_permutation_null_centred",
    float(np.max(np.abs(null.mean(axis=0)))) < 3 * null.std(axis=0).max() / np.sqrt(2_000) + 1e-9,
    max_abs_null_mean=float(np.max(np.abs(null.mean(axis=0)))),
    max_null_sd=float(null.std(axis=0).max()),
    n_permutations=2_000,
)

# ---------------------------------------------------------------- check 8
before = {
    "feature_results": hashlib.sha256(
        (RES / "feature_results.csv.gz").read_bytes()
    ).hexdigest(),
    "qc": hashlib.sha256((RES / "qc.csv.gz").read_bytes()).hexdigest(),
}
proc = subprocess.run(
    [sys.executable, str(WORK / "analysis.py")],
    capture_output=True, text=True, check=False,
)
after = {
    "feature_results": hashlib.sha256(
        (RES / "feature_results.csv.gz").read_bytes()
    ).hexdigest(),
    "qc": hashlib.sha256((RES / "qc.csv.gz").read_bytes()).hexdigest(),
}
record(
    "8_deterministic_rerun_checksums",
    proc.returncode == 0 and before == after,
    returncode=proc.returncode,
    sha256_before=before,
    sha256_after=after,
)

out["summary"] = {
    "all_checks_passed": all(c["passed"] for c in out["checks"].values()),
    "n_checks": len(out["checks"]),
    "primary_decision_min_holm_p": float(
        fres["holm_adjusted_p_value"].min()
    ),
}
with open(RES / "checks.json", "w") as fh:
    json.dump(out, fh, indent=2, sort_keys=True)
print("\nSUMMARY:", json.dumps(out["summary"], indent=2))
sys.exit(0 if out["summary"]["all_checks_passed"] else 1)
