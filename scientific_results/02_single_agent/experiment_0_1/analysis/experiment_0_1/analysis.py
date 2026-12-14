#!/usr/bin/env python3
"""
Experiment 0.1 - Controlled Cycle 1 reproduction.

Prescribed analysis implemented independently from the protocol in
`protocols/experiment_0_1.md`:

  * 21 repertoire-level features: mean junction length + 20 amino-acid
    composition percentages (each unique sequence weighted equally).
  * Preprocessing: keep non-empty strings over the 20 standard uppercase
    amino acids; exact within-repertoire deduplication only.
  * Two-sided whole-repertoire label permutation test, 19,999 permutations,
    plus-one Monte Carlo p-values.
  * Holm correction across the 21 features, alpha = 0.05.
  * 95% percentile bootstrap intervals, 5,000 within-group repertoire
    resamples.
  * Root random seed 42.

Statistical unit: the repertoire. Sequence rows are never treated as
independent labelled observations.

Run: python3 work/experiment_0_1/analysis.py
"""

from __future__ import annotations

import gzip
import hashlib
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------
# Fixed configuration (prescribed)
# --------------------------------------------------------------------------
SEED = 42
N_PERMUTATIONS = 19_999
N_BOOTSTRAP = 5_000
ALPHA = 0.05
# Deterministic gzip: fixed header mtime so files are byte-reproducible.
COMPRESSION = {"method": "gzip", "mtime": 0}
N_FEATURES = 21
N_EXPECTED_REPERTOIRES = 100
N_EXPECTED_ROWS = 25_000
EXPECTED_GROUP_SIZES = {True: 50, False: 50}

AA = "ACDEFGHIKLMNPQRSTVWY"  # 20 standard amino acids
assert len(AA) == 20 and len(set(AA)) == 20
AA_INDEX = {a: i for i, a in enumerate(AA)}
FEATURE_NAMES = ["mean_junction_length"] + [f"aa_pct_{a}" for a in AA]

BASE = Path(__file__).resolve().parents[2]
INPUT_DIR = BASE / "data" / "experiment_0_1_input"
WORK_DIR = BASE / "work" / "experiment_0_1"
RESULTS_DIR = BASE / "results" / "experiment_0_1"

# Byte -> amino-acid index lookup table (255 = invalid)
_AA_LUT = np.full(256, 255, dtype=np.uint8)
for _a in AA:
    _AA_LUT[ord(_a)] = AA_INDEX[_a]


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_valid_sequence(value: str) -> bool:
    """Non-empty string composed exclusively of the 20 standard AAs."""
    return (
        isinstance(value, str)
        and len(value) > 0
        and all(c in AA_INDEX for c in value)
    )


def compute_repertoire_features(path: Path) -> tuple[dict, dict]:
    """
    Read one repertoire file, apply the prescribed preprocessing and compute
    the 21 features. Returns (feature vector parts, QC record parts).

    A sequence contributes equally to every repertoire-level mean, regardless
    of its length (composition uses per-sequence fractions, not residue pools).
    """
    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,  # empty strings stay empty strings
        na_values=[],
        quoting=3,              # QUOTE_NONE: keep raw text, do not repair
    )
    if list(df.columns) != ["junction_aa"]:
        raise ValueError(f"{path.name}: unexpected columns {list(df.columns)}")
    raw = df["junction_aa"].tolist()

    n_rows = len(raw)
    valid: list[str] = []
    n_empty = 0
    n_nonstandard = 0
    invalid_examples: dict[str, list[str]] = {"empty": [], "nonstandard": []}
    for value in raw:
        if not isinstance(value, str) or len(value) == 0:
            n_empty += 1
            if len(invalid_examples["empty"]) < 5:
                invalid_examples["empty"].append(repr(value))
        elif is_valid_sequence(value):
            valid.append(value)
        else:
            n_nonstandard += 1
            if len(invalid_examples["nonstandard"]) < 5:
                invalid_examples["nonstandard"].append(repr(value))

    # Exact within-repertoire deduplication, order-preserving.
    unique = list(dict.fromkeys(valid))
    n_unique = len(unique)
    if n_unique == 0:
        raise ValueError(
            f"{path.name}: no retained valid junctions; feature is undefined"
        )

    lengths = np.fromiter((len(s) for s in unique), dtype=np.int64, count=n_unique)
    joined = "".join(unique).encode("ascii")  # validated standard AA => ASCII
    byte_codes = np.frombuffer(joined, dtype=np.uint8)
    aa_codes = _AA_LUT[byte_codes]
    if np.any(aa_codes == 255):  # defensive; should be impossible
        raise RuntimeError(f"{path.name}: unexpected invalid character after filtering")
    seq_ids = np.repeat(np.arange(n_unique, dtype=np.int64), lengths)
    per_seq_counts = np.bincount(
        seq_ids * 20 + aa_codes.astype(np.int64), minlength=n_unique * 20
    ).reshape(n_unique, 20)
    per_seq_fractions = per_seq_counts / lengths[:, None]
    aa_pct = 100.0 * per_seq_fractions.mean(axis=0)
    mean_length = float(lengths.mean())

    if abs(aa_pct.sum() - 100.0) > 1e-8:
        raise RuntimeError(f"{path.name}: composition does not sum to 100")

    features = {"mean_junction_length": mean_length}
    for a, value in zip(AA, aa_pct):
        features[f"aa_pct_{a}"] = float(value)

    qc = {
        "n_rows": n_rows,
        "n_excluded_empty": n_empty,
        "n_excluded_nonstandard": n_nonstandard,
        "n_valid": len(valid),
        "n_unique_valid": n_unique,
        "n_within_repertoire_duplicates": len(valid) - n_unique,
        "composition_sum": float(aa_pct.sum()),
        "invalid_examples_empty": ";".join(invalid_examples["empty"]),
        "invalid_examples_nonstandard": ";".join(invalid_examples["nonstandard"]),
    }
    return features, qc


def holm_adjust(pvals: np.ndarray) -> np.ndarray:
    """Holm-Bonferroni step-down adjustment (monotone, capped at 1)."""
    p = np.asarray(pvals, dtype=float)
    m = p.size
    order = np.argsort(p, kind="stable")
    adjusted = np.empty(m, dtype=float)
    running = 0.0
    for rank, idx in enumerate(order):
        value = min(1.0, (m - rank) * p[idx])
        running = max(running, value)
        adjusted[idx] = running
    return adjusted


def permutation_pvalues(
    X: np.ndarray,
    positive: np.ndarray,
    n_perm: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Two-sided whole-repertoire label permutation test for every column of X.

    A single shared permutation matrix is applied to all features (same null,
    preserves across-feature dependence). Group sizes are preserved exactly by
    permuting the observed label vector.

    Returns (observed abs differences, permutation p-values, count_ge).
    """
    labels = np.asarray(positive, dtype=bool)
    n_pos = int(labels.sum())
    n_neg = int((~labels).sum())
    obs_diff = X[labels].mean(axis=0) - X[~labels].mean(axis=0)
    obs_abs = np.abs(obs_diff)

    perm = np.tile(labels, (n_perm, 1))
    perm = rng.permuted(perm, axis=1).astype(np.float64)
    pos_means = (perm @ X) / n_pos
    neg_means = ((1.0 - perm) @ X) / n_neg
    perm_diff = pos_means - neg_means

    count_ge = (np.abs(perm_diff) >= obs_abs[None, :]).sum(axis=0)
    pvals = (1.0 + count_ge) / (1.0 + n_perm)
    return obs_diff, pvals, count_ge


def bootstrap_ci(
    X: np.ndarray,
    positive: np.ndarray,
    n_boot: int,
    rng: np.random.Generator,
    chunk: int = 1000,
) -> tuple[np.ndarray, np.ndarray]:
    """95% percentile bootstrap CI for positive-minus-negative mean difference.

    Whole repertoires are resampled with replacement within each label group.
    """
    labels = np.asarray(positive, dtype=bool)
    X_pos, X_neg = X[labels], X[~labels]
    n_pos, n_neg = X_pos.shape[0], X_neg.shape[0]
    boot_diff = np.empty((n_boot, X.shape[1]), dtype=float)
    done = 0
    while done < n_boot:
        size = min(chunk, n_boot - done)
        idx_pos = rng.integers(0, n_pos, size=(size, n_pos))
        idx_neg = rng.integers(0, n_neg, size=(size, n_neg))
        boot_diff[done : done + size] = (
            X_pos[idx_pos].mean(axis=1) - X_neg[idx_neg].mean(axis=1)
        )
        done += size
    lo, hi = np.percentile(boot_diff, [2.5, 97.5], axis=0)
    return lo, hi


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main() -> int:
    t_start = time.time()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    # ---------------- Data-contract verification ----------------
    metadata_path = INPUT_DIR / "metadata.csv.gz"
    meta = pd.read_csv(metadata_path, dtype=str)
    if list(meta.columns) != ["repertoire_id", "filename", "label_positive"]:
        raise ValueError(f"Unexpected metadata columns: {list(meta.columns)}")
    if len(meta) != N_EXPECTED_REPERTOIRES:
        raise ValueError(f"Expected {N_EXPECTED_REPERTOIRES} repertoires, got {len(meta)}")
    if meta["repertoire_id"].duplicated().any():
        raise ValueError("Duplicated repertoire_id")
    if meta["filename"].duplicated().any():
        raise ValueError("Duplicated filename")

    label_text = meta["label_positive"].astype(str)
    if not set(label_text.unique()) <= {"True", "False"}:
        raise ValueError(f"Unexpected label values: {sorted(label_text.unique())}")
    positive = (label_text == "True").to_numpy()
    group_sizes = {bool(k): int(v) for k, v in
                   zip(*np.unique(positive, return_counts=True))}
    if group_sizes != EXPECTED_GROUP_SIZES:
        raise ValueError(f"Expected 50/50 groups, got {group_sizes}")

    required = set(meta["filename"])
    present = {p.name for p in INPUT_DIR.glob("*.tsv.gz")}
    if required != present:
        raise ValueError(
            f"File/metadata mismatch. Missing: {sorted(required - present)}; "
            f"Extra: {sorted(present - required)}"
        )
    for rid, fname in zip(meta["repertoire_id"], meta["filename"]):
        if fname != f"{rid}.tsv.gz":
            raise ValueError(f"filename does not match repertoire_id: {rid} / {fname}")
        if not (INPUT_DIR / fname).is_file():
            raise FileNotFoundError(fname)

    # ---------------- Per-repertoire preprocessing + features ----------------
    feature_rows: list[dict] = []
    qc_rows: list[dict] = []
    exclusion_rows: list[dict] = []
    for idx, rec in enumerate(meta.itertuples(index=False)):
        path = INPUT_DIR / rec.filename
        feats, qc = compute_repertoire_features(path)
        label = bool(positive[idx])
        feature_rows.append(
            {"repertoire_id": rec.repertoire_id, "label_positive": label, **feats}
        )
        qc_rows.append(
            {"repertoire_id": rec.repertoire_id, "label_positive": label, **qc}
        )
        for reason, key in (("empty", "invalid_examples_empty"),
                            ("nonstandard", "invalid_examples_nonstandard")):
            if qc[key]:
                exclusion_rows.append(
                    {
                        "repertoire_id": rec.repertoire_id,
                        "exclusion_reason": reason,
                        "example_raw_values": qc[key],
                        "n_excluded": qc["n_excluded_empty"] if reason == "empty"
                        else qc["n_excluded_nonstandard"],
                    }
                )

    feats_df = pd.DataFrame(feature_rows)
    qc_df = pd.DataFrame(qc_rows)
    # Safety: features must align with metadata order.
    feats_df = feats_df.set_index("repertoire_id").loc[meta["repertoire_id"]].reset_index()
    qc_df = qc_df.set_index("repertoire_id").loc[meta["repertoire_id"]].reset_index()
    positive = feats_df["label_positive"].to_numpy(dtype=bool)

    X = feats_df[FEATURE_NAMES].to_numpy(dtype=float)
    if X.shape != (N_EXPECTED_REPERTOIRES, N_FEATURES):
        raise RuntimeError(f"Unexpected feature matrix shape {X.shape}")
    if not np.isfinite(X).all():
        raise RuntimeError("Non-finite feature values")
    if (qc_df["n_unique_valid"] <= 0).any():
        raise RuntimeError("Repertoire with no retained junctions")

    # ---------------- Prescribed inference ----------------
    ss = np.random.SeedSequence(SEED)
    perm_ss, boot_ss = ss.spawn(2)
    rng_perm = np.random.default_rng(perm_ss)
    rng_boot = np.random.default_rng(boot_ss)

    obs_diff, pvals, count_ge = permutation_pvalues(
        X, positive, N_PERMUTATIONS, rng_perm
    )
    holm = holm_adjust(pvals)
    ci_lo, ci_hi = bootstrap_ci(X, positive, N_BOOTSTRAP, rng_boot)

    pos_mean = X[positive].mean(axis=0)
    neg_mean = X[~positive].mean(axis=0)

    # Consistency: permutation machinery must reproduce the direct difference.
    direct_diff = pos_mean - neg_mean
    if not np.allclose(direct_diff, obs_diff, rtol=0, atol=1e-12):
        raise RuntimeError("Permutation-observed difference != direct difference")

    unit = ["amino_acid_residues"] + ["percentage_points"] * 20
    results = pd.DataFrame(
        {
            "feature": FEATURE_NAMES,
            "feature_type": ["junction_length"] + ["amino_acid_composition"] * 20,
            "unit": unit,
            "n_positive": int(positive.sum()),
            "n_negative": int((~positive).sum()),
            "positive_mean": pos_mean,
            "negative_mean": neg_mean,
            "difference_pos_minus_neg": direct_diff,
            "abs_difference": np.abs(direct_diff),
            "n_permutations": N_PERMUTATIONS,
            "permutation_count_ge": count_ge.astype(int),
            "perm_p_value": pvals,
            "holm_adjusted_p_value": holm,
            "bootstrap_ci_lower_95": ci_lo,
            "bootstrap_ci_upper_95": ci_hi,
            "bootstrap_ci_excludes_zero": (ci_lo > 0) | (ci_hi < 0),
            "holm_significant_alpha_0_05": holm <= ALPHA,
        }
    )
    results = results.sort_values("perm_p_value", kind="stable").reset_index(drop=True)

    # ---------------- Save outputs ----------------
    results.to_csv(RESULTS_DIR / "feature_results.csv.gz", index=False,
                   compression=COMPRESSION)
    qc_df.to_csv(RESULTS_DIR / "qc.csv.gz", index=False, compression=COMPRESSION)
    if exclusion_rows:
        pd.DataFrame(exclusion_rows).to_csv(
            RESULTS_DIR / "excluded_row_examples.csv.gz", index=False,
            compression=COMPRESSION
        )
    else:
        pd.DataFrame(
            columns=["repertoire_id", "exclusion_reason", "example_raw_values",
                     "n_excluded"]
        ).to_csv(RESULTS_DIR / "excluded_row_examples.csv.gz", index=False,
                 compression=COMPRESSION)

    feats_df.to_csv(RESULTS_DIR / "repertoire_feature_matrix.csv.gz", index=False,
                     compression=COMPRESSION)

    overall_qc = {
        "n_repertoires": int(len(meta)),
        "n_positive": int(positive.sum()),
        "n_negative": int((~positive).sum()),
        "n_rows_per_repertoire_all_equal_25000": bool(
            (qc_df["n_rows"] == N_EXPECTED_ROWS).all()
        ),
        "n_rows_min": int(qc_df["n_rows"].min()),
        "n_rows_max": int(qc_df["n_rows"].max()),
        "total_rows": int(qc_df["n_rows"].sum()),
        "total_excluded_empty": int(qc_df["n_excluded_empty"].sum()),
        "total_excluded_nonstandard": int(qc_df["n_excluded_nonstandard"].sum()),
        "total_valid_rows": int(qc_df["n_valid"].sum()),
        "total_unique_valid_junctions": int(qc_df["n_unique_valid"].sum()),
        "total_within_repertoire_duplicate_rows": int(
            qc_df["n_within_repertoire_duplicates"].sum()
        ),
        "min_unique_valid_per_repertoire": int(qc_df["n_unique_valid"].min()),
        "median_unique_valid_per_repertoire": float(
            qc_df["n_unique_valid"].median()
        ),
        "max_unique_valid_per_repertoire": int(qc_df["n_unique_valid"].max()),
        "max_abs_composition_sum_error": float(
            (qc_df["composition_sum"] - 100.0).abs().max()
        ),
        "repertoires_with_exclusions": int(
            ((qc_df["n_excluded_empty"] + qc_df["n_excluded_nonstandard"]) > 0).sum()
        ),
        "metadata_sha256": sha256_file(metadata_path),
        "protocol_sha256": sha256_file(BASE / "protocols" / "experiment_0_1.md"),
        "random_seed_root": SEED,
        "rng_implementation": (
            "numpy.random.SeedSequence(42).spawn(2) -> "
            "default_rng(child0) for permutation matrix; "
            "default_rng(child1) for bootstrap; PCG64 bit generator"
        ),
        "n_permutations": N_PERMUTATIONS,
        "n_bootstrap": N_BOOTSTRAP,
        "alpha": ALPHA,
        "holm_family_size": N_FEATURES,
        "primary_decision_min_holm_p": float(holm.min()),
        "primary_decision_any_holm_p_le_0_05": bool((holm <= ALPHA).any()),
        "n_features_holm_significant": int((holm <= ALPHA).sum()),
        "n_features_unadjusted_p_le_0_05": int((pvals <= ALPHA).sum()),
        "n_bootstrap_ci_excluding_zero": int(
            ((ci_lo > 0) | (ci_hi < 0)).sum()
        ),
        "python_version": sys.version.split()[0],
        "numpy_version": np.__version__,
        "pandas_version": pd.__version__,
        "platform": platform.platform(),
        "runtime_seconds": round(time.time() - t_start, 2),
        "feature_results_sha256": None,  # filled after writing
        "notes": (
            "One shared permutation matrix across the 21 features; "
            "frequencies represent unique sequences, not clonal abundance."
        ),
    }
    overall_qc["feature_results_sha256"] = sha256_file(
        RESULTS_DIR / "feature_results.csv.gz"
    )
    overall_qc["qc_sha256"] = sha256_file(RESULTS_DIR / "qc.csv.gz")
    with open(RESULTS_DIR / "qc_summary.json", "w") as fh:
        json.dump(overall_qc, fh, indent=2, sort_keys=True)

    # ---------------- Console summary ----------------
    print("=" * 78)
    print("Experiment 0.1 - prescribed analysis complete")
    print("=" * 78)
    print(json.dumps(overall_qc, indent=2, sort_keys=True))
    print("\nFeature results (sorted by permutation p):")
    with pd.option_context("display.width", 200, "display.max_columns", 30,
                           "display.float_format", lambda v: f"{v:.6g}"):
        print(results.to_string(index=False))
    print(f"\nRuntime: {overall_qc['runtime_seconds']} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
