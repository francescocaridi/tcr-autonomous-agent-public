#!/usr/bin/env python
"""
00_data_audit.py -- V3 Benchmark-100 data-contract audit (Delegation 1).

Scope: descriptive verification of metadata and repertoire files, duplication,
sharing spectrum, pairwise repertoire overlap (independence screen), and a
label-vs-nuisance-covariate confound check. NO sequence-level label
association, motif search or classifier is performed here.

Labels are used ONLY in section 6 (repertoire-level nuisance covariates).

Inputs (read-only): /workspace/data/benchmark_100/
Outputs:            /workspace/results/statistics/00_data_audit/
"""
import csv
import gzip
import hashlib
import io
import json
import os
import platform
import resource
import sys
import time
from collections import Counter

import numpy as np
import scipy
from scipy import sparse, stats

DATA_DIR = "/workspace/data/benchmark_100"
META_PATH = os.path.join(DATA_DIR, "metadata.csv.gz")
OUT_DIR = "/workspace/results/statistics/00_data_audit"
SEED = 20261127
N_BOOT = 2000
STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
# explicit missing-value tokens (besides the empty string)
MISSING_TOKENS = {"NA", "N/A", "NaN", "nan", "None", "none", "null", "NULL", "."}
INCIDENCE_BINS = [(1, 1, "1"), (2, 2, "2"), (3, 5, "3-5"), (6, 10, "6-10"),
                  (11, 50, "11-50"), (51, 10**9, ">50")]

T_SCRIPT0 = time.perf_counter()
os.makedirs(OUT_DIR, exist_ok=True)


def to_py(o):
    """JSON-safe conversion of numpy objects."""
    if isinstance(o, dict):
        return {str(k): to_py(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_py(v) for v in o]
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, float):
        return None if not np.isfinite(o) else o
    if isinstance(o, np.ndarray):
        return to_py(o.tolist())
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def maxrss_mb():
    # Linux: ru_maxrss in kilobytes
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


summary = {
    "script": os.path.abspath(__file__),
    "python": sys.version.split()[0],
    "numpy": np.__version__,
    "scipy": scipy.__version__,
    "platform": platform.platform(),
    "seed": SEED,
    "n_bootstrap": N_BOOT,
    "standard_alphabet": "".join(sorted(STD_AA)),
    "missing_tokens_checked": sorted(MISSING_TOKENS) + ["<empty string>"],
}

# ---------------------------------------------------------------------------
# 1. Metadata
# ---------------------------------------------------------------------------
with gzip.open(META_PATH, "rb") as fh:
    meta_bytes = fh.read()
meta_text = meta_bytes.decode("utf-8")
meta_first_line = meta_text.split("\n", 1)[0].rstrip("\r")
reader = csv.reader(io.StringIO(meta_text, newline=""))
meta_rows_raw = [r for r in reader]
meta_header = meta_rows_raw[0]
meta_body = [r for r in meta_rows_raw[1:] if len(r) > 0]
meta_blank_lines = sum(1 for r in meta_rows_raw[1:] if len(r) == 0)
meta_bad_width = sum(1 for r in meta_body if len(r) != len(meta_header))
col = {c: i for i, c in enumerate(meta_header)}

expected_meta = {"repertoire_id", "filename", "label_positive"}
meta_missing_expected = sorted(expected_meta - set(meta_header))
meta_extra_cols = sorted(set(meta_header) - expected_meta)
assert not meta_missing_expected, f"metadata lacks columns {meta_missing_expected}"

rep_ids = [r[col["repertoire_id"]] for r in meta_body]
fnames = [r[col["filename"]] for r in meta_body]
labels_raw = [r[col["label_positive"]] for r in meta_body]
label_raw_counts = Counter(labels_raw)

LABEL_MAP = {"true": 1, "1": 1, "1.0": 1, "yes": 1, "t": 1,
             "false": 0, "0": 0, "0.0": 0, "no": 0, "f": 0}
unmapped = sorted(set(v for v in labels_raw if v.strip().lower() not in LABEL_MAP))
assert not unmapped, f"unrecognised label values: {unmapped}"
labels = np.array([LABEL_MAP[v.strip().lower()] for v in labels_raw], dtype=int)

files_in_dir = sorted(f for f in os.listdir(DATA_DIR) if f.endswith(".tsv.gz"))
other_entries = sorted(f for f in os.listdir(DATA_DIR)
                       if not f.endswith(".tsv.gz") and f != "metadata.csv.gz")
missing_files = [f for f in fnames if not os.path.isfile(os.path.join(DATA_DIR, f))]
unreferenced_files = sorted(set(files_in_dir) - set(fnames))
id_matches_stem = sum(1 for rid, fn in zip(rep_ids, fnames) if fn == f"{rid}.tsv.gz")

summary["metadata"] = {
    "path": META_PATH,
    "raw_header_line": meta_first_line,
    "columns": meta_header,
    "extra_columns_beyond_expected": meta_extra_cols,
    "n_rows": len(meta_body),
    "n_blank_lines": meta_blank_lines,
    "n_rows_with_wrong_field_count": meta_bad_width,
    "label_raw_value_counts": dict(label_raw_counts),
    "label_coding": "label_positive raw values mapped case-insensitively: True/1 -> 1 (positive), False/0 -> 0 (negative)",
    "n_positive": int(labels.sum()),
    "n_negative": int((labels == 0).sum()),
    "repertoire_id_unique": len(set(rep_ids)) == len(rep_ids),
    "n_unique_repertoire_id": len(set(rep_ids)),
    "filename_unique": len(set(fnames)) == len(fnames),
    "n_filename_equals_repertoire_id_plus_tsv_gz": id_matches_stem,
    "n_referenced_files_missing": len(missing_files),
    "referenced_files_missing": missing_files,
    "n_tsv_gz_files_in_dir": len(files_in_dir),
    "unreferenced_tsv_gz_files_in_dir": unreferenced_files,
    "other_directory_entries": other_entries,
}
print(f"[1] metadata: cols={meta_header} rows={len(meta_body)} "
      f"labels={dict(label_raw_counts)} missing_files={len(missing_files)}", flush=True)

# ---------------------------------------------------------------------------
# 2-3. Per-repertoire parsing and description
# ---------------------------------------------------------------------------
seq_index = {}          # global unique string -> column index
rep_cols = []           # per repertoire: np.array of column indices (unique strings)
per_rep = []
global_len_counter = Counter()
global_nonstd_chars = Counter()
nonstd_examples = []
noncanon_examples = []
header_variants = Counter()
md5_list = []
t_load_total = 0.0
t_parse_total = 0.0

T_LOAD0 = time.perf_counter()
for i, (rid, fn) in enumerate(zip(rep_ids, fnames)):
    path = os.path.join(DATA_DIR, fn)
    t0 = time.perf_counter()
    with gzip.open(path, "rb") as fh:
        data = fh.read()
    md5 = hashlib.md5(data).hexdigest()
    utf8_ok = True
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        utf8_ok = False
        text = data.decode("latin-1")
    has_cr = "\r" in text
    lines = text.split("\n")
    ends_with_newline = len(lines) > 0 and lines[-1] == ""
    if ends_with_newline:
        lines = lines[:-1]
    t1 = time.perf_counter()

    header = lines[0].rstrip("\r").split("\t")
    header_variants[tuple(header)] += 1
    jidx = header.index("junction_aa") if "junction_aa" in header else None
    ncol = len(header)
    body = lines[1:]
    n_rows = len(body)
    n_bad_width = 0
    n_empty = 0
    n_missing_token = 0
    n_quoted = 0
    n_whitespace = 0
    values = []
    if jidx is None:
        raise RuntimeError(f"{fn}: no junction_aa column; header={header}")
    for line in body:
        line = line.rstrip("\r")
        fields = line.split("\t") if ncol > 1 or "\t" in line else [line]
        if len(fields) != ncol:
            n_bad_width += 1
        v = fields[jidx] if jidx < len(fields) else ""
        if v == "":
            n_empty += 1
            continue
        if v in MISSING_TOKENS:
            n_missing_token += 1
            continue
        if v[0] == '"' or v[-1] == '"':
            n_quoted += 1
        if v != v.strip() or " " in v:
            n_whitespace += 1
        values.append(v)

    counts = Counter(values)
    n_valid = len(values)
    n_unique = len(counts)

    # character / boundary checks on unique strings, weighted by multiplicity
    n_nonstd_rows = 0
    n_nonstd_unique = 0
    n_canon_rows = 0
    n_startC_rows = 0
    n_endFW_rows = 0
    n_lower_rows = 0
    len_unique = np.empty(n_unique, dtype=np.int32)
    mult = np.empty(n_unique, dtype=np.int64)
    cols = np.empty(n_unique, dtype=np.int64)
    for k, (s, c) in enumerate(counts.items()):
        L = len(s)
        len_unique[k] = L
        mult[k] = c
        global_len_counter[L] += c
        chars = set(s)
        if not chars <= STD_AA:
            n_nonstd_rows += c
            n_nonstd_unique += 1
            bad = chars - STD_AA
            for ch in bad:
                global_nonstd_chars[ch] += c
            if any(ch.islower() for ch in s):
                n_lower_rows += c
            if len(nonstd_examples) < 10:
                nonstd_examples.append({"repertoire_id": rid, "junction_aa": s})
        sc = s[0] == "C"
        ef = s[-1] in ("F", "W")
        if sc:
            n_startC_rows += c
        if ef:
            n_endFW_rows += c
        if sc and ef:
            n_canon_rows += c
        elif len(noncanon_examples) < 10:
            noncanon_examples.append({"repertoire_id": rid, "junction_aa": s})
        j = seq_index.get(s)
        if j is None:
            j = len(seq_index)
            seq_index[s] = j
        cols[k] = j
    rep_cols.append(cols)

    row_lengths = np.repeat(len_unique, mult)
    n_repeated_strings = int((mult > 1).sum())
    rows_in_repeated = int(mult[mult > 1].sum())
    t2 = time.perf_counter()
    t_load_total += t1 - t0
    t_parse_total += t2 - t1
    md5_list.append(md5)

    per_rep.append({
        "repertoire_id": rid,
        "filename": fn,
        "label_positive": int(labels[i]),
        "header": "\t".join(header),
        "n_columns": ncol,
        "utf8_ok": utf8_ok,
        "has_carriage_return": has_cr,
        "ends_with_newline": ends_with_newline,
        "n_rows": n_rows,
        "n_rows_wrong_field_count": n_bad_width,
        "n_empty": n_empty,
        "n_missing_token": n_missing_token,
        "n_valid": n_valid,
        "n_quoted": n_quoted,
        "n_whitespace": n_whitespace,
        "n_unique": n_unique,
        "n_nonstd_rows": n_nonstd_rows,
        "n_nonstd_unique": n_nonstd_unique,
        "n_lowercase_rows": n_lower_rows,
        "frac_nonstd_rows": n_nonstd_rows / n_valid if n_valid else float("nan"),
        "frac_startC": n_startC_rows / n_valid if n_valid else float("nan"),
        "frac_endFW": n_endFW_rows / n_valid if n_valid else float("nan"),
        "frac_canonical": n_canon_rows / n_valid if n_valid else float("nan"),
        "frac_noncanonical": 1 - n_canon_rows / n_valid if n_valid else float("nan"),
        "len_min": int(row_lengths.min()),
        "len_median": float(np.median(row_lengths)),
        "len_max": int(row_lengths.max()),
        "len_mean": float(row_lengths.mean()),
        "len_mean_unique": float(len_unique.mean()),
        # duplication (string repeats only; NOT clonal abundance)
        "dup_extra_frac": 1 - n_unique / n_valid if n_valid else float("nan"),
        "frac_rows_in_repeated_strings": rows_in_repeated / n_valid if n_valid else float("nan"),
        "n_repeated_strings": n_repeated_strings,
        "max_multiplicity": int(mult.max()),
        "decompressed_md5": md5,
        "t_read_s": t1 - t0,
        "t_parse_s": t2 - t1,
    })
    if (i + 1) % 25 == 0:
        print(f"[2] parsed {i+1}/100 files; global unique={len(seq_index)}; "
              f"maxrss={maxrss_mb():.0f} MB", flush=True)

T_LOAD1 = time.perf_counter()
rss_after_load = maxrss_mb()

n_rep = len(per_rep)
n_seq = len(seq_index)
tot_rows = sum(r["n_rows"] for r in per_rep)
tot_valid = sum(r["n_valid"] for r in per_rep)

# analytic memory estimate for holding all rows / unique strings as Python str
mean_len_all = sum(L * c for L, c in global_len_counter.items()) / tot_valid
mem_est_all_rows_mb = tot_valid * (49 + mean_len_all + 8) / 2**20
uniq_str_bytes = sum(sys.getsizeof(s) for s in seq_index)
mem_est_unique_dict_mb = (uniq_str_bytes + sys.getsizeof(seq_index)) / 2**20


def dist(x):
    x = np.asarray(x, dtype=float)
    return {"min": x.min(), "q25": np.percentile(x, 25), "median": np.median(x),
            "q75": np.percentile(x, 75), "max": x.max(), "mean": x.mean(),
            "sd": x.std(ddof=1)}


summary["repertoire_files"] = {
    "n_files_parsed": n_rep,
    "header_variants": [{"columns": list(h), "n_files": c} for h, c in header_variants.items()],
    "all_files_header_exactly_junction_aa": (len(header_variants) == 1
                                             and list(header_variants)[0] == ("junction_aa",)),
    "n_files_not_utf8": sum(1 for r in per_rep if not r["utf8_ok"]),
    "n_files_with_CR": sum(1 for r in per_rep if r["has_carriage_return"]),
    "total_rows_wrong_field_count": sum(r["n_rows_wrong_field_count"] for r in per_rep),
    "total_empty": sum(r["n_empty"] for r in per_rep),
    "total_missing_token": sum(r["n_missing_token"] for r in per_rep),
    "total_quoted": sum(r["n_quoted"] for r in per_rep),
    "total_whitespace": sum(r["n_whitespace"] for r in per_rep),
    "total_nonstd_rows": sum(r["n_nonstd_rows"] for r in per_rep),
    "total_lowercase_rows": sum(r["n_lowercase_rows"] for r in per_rep),
    "nonstd_char_row_counts": dict(global_nonstd_chars),
    "nonstd_examples": nonstd_examples,
    "noncanonical_examples": noncanon_examples,
    "per_repertoire_distributions": {
        k: dist([r[k] for r in per_rep]) for k in
        ["n_rows", "n_valid", "n_unique", "frac_nonstd_rows", "frac_startC", "frac_endFW",
         "frac_canonical", "len_min", "len_median", "len_max", "len_mean",
         "dup_extra_frac", "frac_rows_in_repeated_strings", "max_multiplicity"]
    },
    "max_multiplicity_value_counts": dict(sorted(Counter(r["max_multiplicity"] for r in per_rep).items())),
    "pooled_row_length_histogram": dict(sorted(global_len_counter.items())),
    "n_files_identical_decompressed_md5_groups": sum(1 for c in Counter(md5_list).values() if c > 1),
}
print(f"[2] total rows={tot_rows} valid={tot_valid} global unique={n_seq} "
      f"load={T_LOAD1-T_LOAD0:.2f}s", flush=True)

# ---------------------------------------------------------------------------
# 4. Incidence / sharing spectrum
# ---------------------------------------------------------------------------
indptr = np.zeros(n_rep + 1, dtype=np.int64)
indptr[1:] = np.cumsum([len(c) for c in rep_cols])
indices = np.concatenate(rep_cols)
A = sparse.csr_matrix((np.ones(len(indices), dtype=np.float64), indices, indptr),
                      shape=(n_rep, n_seq))
incidence = np.asarray(A.sum(axis=0)).ravel().astype(np.int64)
assert incidence.sum() == sum(r["n_unique"] for r in per_rep)
inc_counts = Counter(incidence.tolist())
bins = {}
for lo, hi, name in INCIDENCE_BINS:
    m = (incidence >= lo) & (incidence <= hi)
    bins[name] = {"n_unique_sequences": int(m.sum()),
                  "frac_unique_sequences": float(m.mean())}
# per-repertoire fraction of its unique strings shared with >=1 other repertoire (label-free)
shared_mask = (incidence >= 2).astype(np.float64)
frac_shared = np.asarray(A @ shared_mask).ravel() / np.array([r["n_unique"] for r in per_rep])
for r, f in zip(per_rep, frac_shared):
    r["frac_unique_shared_ge2_reps"] = float(f)
summary["sharing"] = {
    "total_rows": tot_rows,
    "total_valid_rows": tot_valid,
    "total_unique_sequences_across_repertoires": n_seq,
    "sum_of_per_repertoire_unique": int(incidence.sum()),
    "incidence_bins": bins,
    "incidence_full_spectrum": dict(sorted(inc_counts.items())),
    "max_incidence": int(incidence.max()),
    "per_repertoire_frac_unique_shared_ge2_reps": dist(frac_shared),
}
print(f"[4] incidence bins: { {k: v['n_unique_sequences'] for k, v in bins.items()} }", flush=True)

# ---------------------------------------------------------------------------
# 5. Pairwise overlap (independence screen)
#    Cost: A is 100 x n_seq with nnz = sum unique; A A^T is a 100x100 result,
#    cost ~ sum_j incidence_j^2 multiply-adds -> trivial.
# ---------------------------------------------------------------------------
t5 = time.perf_counter()
cost_est = int((incidence.astype(np.int64) ** 2).sum())
I = (A @ A.T).toarray()
nU = np.diag(I).copy()
assert np.allclose(nU, [r["n_unique"] for r in per_rep])
union = nU[:, None] + nU[None, :] - I
J = I / union
O = I / np.minimum(nU[:, None], nU[None, :])
iu = np.triu_indices(n_rep, 1)
jv = J[iu]
ov = O[iu]
iv = I[iu]
# brute-force verification of a few pairs with Python sets
rng_v = np.random.default_rng(SEED)
check_pairs = [(int(a), int(b)) for a, b in zip(*iu)]
check_idx = rng_v.choice(len(check_pairs), size=5, replace=False)
verify = []
for ci in check_idx:
    a, b = check_pairs[ci]
    sa, sb = set(rep_cols[a].tolist()), set(rep_cols[b].tolist())
    jj = len(sa & sb) / len(sa | sb)
    verify.append({"pair": [per_rep[a]["repertoire_id"], per_rep[b]["repertoire_id"]],
                   "jaccard_sparse": float(J[a, b]), "jaccard_sets": jj,
                   "match": bool(abs(jj - J[a, b]) < 1e-12)})
assert all(v["match"] for v in verify)

med = np.median(jv)
mad = np.median(np.abs(jv - med)) * 1.4826
q1, q3 = np.percentile(jv, [25, 75])
iqr = q3 - q1
rz = (jv - med) / mad if mad > 0 else np.zeros_like(jv)
flag = (rz > 6) | (jv > q3 + 3 * iqr)
order = np.argsort(-jv)
top_pairs = []
for k in order[:15]:
    a, b = int(iu[0][k]), int(iu[1][k])
    top_pairs.append({"rep_a": per_rep[a]["repertoire_id"], "rep_b": per_rep[b]["repertoire_id"],
                      "jaccard": float(jv[k]), "overlap_coef": float(ov[k]),
                      "n_intersect": int(iv[k]), "n_unique_a": int(nU[a]), "n_unique_b": int(nU[b]),
                      "robust_z": float(rz[k]), "flagged": bool(flag[k])})
flagged_pairs = [p for p in top_pairs if p["flagged"]]
if flag.sum() > len(flagged_pairs):
    flagged_pairs = []
    for k in np.where(flag)[0][np.argsort(-jv[flag])]:
        a, b = int(iu[0][k]), int(iu[1][k])
        flagged_pairs.append({"rep_a": per_rep[a]["repertoire_id"], "rep_b": per_rep[b]["repertoire_id"],
                              "jaccard": float(jv[k]), "overlap_coef": float(ov[k]),
                              "n_intersect": int(iv[k]), "robust_z": float(rz[k])})
# per-repertoire mean Jaccard to all others (contamination / generic-overlap screen)
Jo = J.copy()
np.fill_diagonal(Jo, np.nan)
mean_j = np.nanmean(Jo, axis=1)
max_j = np.nanmax(Jo, axis=1)
mj_med = np.median(mean_j)
mj_mad = np.median(np.abs(mean_j - mj_med)) * 1.4826
mj_rz = (mean_j - mj_med) / mj_mad if mj_mad > 0 else np.zeros_like(mean_j)
for r, a, b, z in zip(per_rep, mean_j, max_j, mj_rz):
    r["mean_jaccard_to_others"] = float(a)
    r["max_jaccard_to_others"] = float(b)
    r["mean_jaccard_robust_z"] = float(z)
rep_flags = [{"repertoire_id": per_rep[k]["repertoire_id"], "mean_jaccard": float(mean_j[k]),
              "robust_z": float(mj_rz[k])} for k in np.where(np.abs(mj_rz) > 4)[0]]
# spearman correlation of pair Jaccard with pair depth (product of unique counts) - label-free
depth_pair = np.sqrt(nU[iu[0]] * nU[iu[1]])
rho_depth = stats.spearmanr(jv, depth_pair)
t5e = time.perf_counter()

summary["pairwise_overlap"] = {
    "n_pairs": int(len(jv)),
    "cost_estimate_multiply_adds": cost_est,
    "runtime_s": t5e - t5,
    "verification_against_python_sets": verify,
    "jaccard_distribution": {
        "min": jv.min(), "p01": np.percentile(jv, 1), "p05": np.percentile(jv, 5),
        "q25": q1, "median": med, "q75": q3, "p95": np.percentile(jv, 95),
        "p99": np.percentile(jv, 99), "max": jv.max(), "mean": jv.mean(), "sd": jv.std(ddof=1),
        "mad_scaled": mad, "iqr": iqr, "max_over_median": jv.max() / med if med > 0 else None},
    "overlap_coefficient_distribution": dist(ov),
    "n_intersect_distribution": dist(iv),
    "outlier_rule": "pair flagged if robust z (median/1.4826*MAD) > 6 OR Jaccard > Q3 + 3*IQR",
    "n_flagged_pairs": int(flag.sum()),
    "flagged_pairs": flagged_pairs,
    "top15_pairs": top_pairs,
    "n_pairs_jaccard_eq_1": int((jv >= 1 - 1e-12).sum()),
    "repertoire_mean_jaccard_distribution": dist(mean_j),
    "repertoires_with_abs_robust_z_mean_jaccard_gt4": rep_flags,
    "spearman_pair_jaccard_vs_geomean_unique_count": {"rho": rho_depth.statistic,
                                                       "p": rho_depth.pvalue},
}
np.savez_compressed(os.path.join(OUT_DIR, "pairwise_jaccard.npz"),
                    repertoire_id=np.array(rep_ids), jaccard=J, intersect=I,
                    overlap_coef=O)
print(f"[5] Jaccard median={med:.5f} max={jv.max():.5f} flagged={int(flag.sum())} "
      f"({t5e-t5:.2f}s)", flush=True)

# ---------------------------------------------------------------------------
# 6. Depth / composition confound check (ONLY place labels are used)
#    AUC = P(X_pos > X_neg) + 0.5 P(tie); AUC>0.5 => higher in positives.
# ---------------------------------------------------------------------------
def auc_pairwise(xp, xn):
    d = xp[:, None] - xn[None, :]
    return ((d > 0).sum() + 0.5 * (d == 0).sum()) / d.size


rng = np.random.default_rng(SEED)
covariates = [
    ("n_rows", "rows per repertoire (incl. repeats)", True),
    ("n_unique", "unique junction_aa per repertoire", True),
    ("dup_extra_frac", "duplication fraction = 1 - unique/valid rows", True),
    ("len_mean", "mean junction_aa length (row-level)", True),
    ("frac_noncanonical", "fraction rows not C...[FW]", True),
    ("frac_nonstd_rows", "fraction rows with non-standard characters (supplementary)", False),
]
pos = labels == 1
neg = labels == 0
conf_rows = []
for key, desc, primary in covariates:
    x = np.array([r[key] for r in per_rep], dtype=float)
    xp, xn = x[pos], x[neg]
    row = {"covariate": key, "description": desc, "primary": primary,
           "median_pos": np.median(xp), "iqr_pos": [np.percentile(xp, 25), np.percentile(xp, 75)],
           "median_neg": np.median(xn), "iqr_neg": [np.percentile(xn, 25), np.percentile(xn, 75)],
           "mean_pos": xp.mean(), "mean_neg": xn.mean()}
    if np.all(x == x[0]):
        row.update({"U_pos": None, "p_mwu": 1.0, "auc_pos_gt_neg": 0.5,
                    "auc_ci95": [0.5, 0.5], "note": "constant across repertoires; test not applicable"})
    else:
        mw = stats.mannwhitneyu(xp, xn, alternative="two-sided", method="auto")
        auc_u = mw.statistic / (len(xp) * len(xn))
        auc_pw = auc_pairwise(xp, xn)
        assert abs(auc_u - auc_pw) < 1e-12, (key, auc_u, auc_pw)
        ip = np.where(pos)[0]
        ineg = np.where(neg)[0]
        boots = np.empty(N_BOOT)
        for b in range(N_BOOT):
            bp = x[rng.choice(ip, size=len(ip), replace=True)]
            bn = x[rng.choice(ineg, size=len(ineg), replace=True)]
            boots[b] = auc_pairwise(bp, bn)
        row.update({"U_pos": mw.statistic, "p_mwu": mw.pvalue, "auc_pos_gt_neg": auc_pw,
                    "auc_ci95": [np.percentile(boots, 2.5), np.percentile(boots, 97.5)]})
    conf_rows.append(row)
# Holm adjustment across all tested covariates
pvals = np.array([r["p_mwu"] for r in conf_rows])
m = len(pvals)
ordp = np.argsort(pvals)
adj = np.empty(m)
running = 0.0
for rank, k in enumerate(ordp):
    running = max(running, min(1.0, (m - rank) * pvals[k]))
    adj[k] = running
for r, a in zip(conf_rows, adj):
    r["p_holm"] = a
summary["confound_check"] = {
    "test": "two-sided Mann-Whitney U (scipy method='auto'), positives vs negatives, n=50 vs 50",
    "effect_size": "AUC = P(X_pos > X_neg) + 0.5 P(tie), verified equal to U_pos/(n_pos*n_neg); "
                   "95% CI by stratified bootstrap (resampling within label groups)",
    "multiple_testing": f"Holm across {m} covariates",
    "rows": conf_rows,
}
print("[6] confound check:", flush=True)
for r in conf_rows:
    print(f"    {r['covariate']:<20} med+={r['median_pos']:.5g} med-={r['median_neg']:.5g} "
          f"AUC={r['auc_pos_gt_neg']:.3f} CI={np.round(r['auc_ci95'], 3).tolist()} "
          f"p={r['p_mwu']:.3g} p_holm={r['p_holm']:.3g}", flush=True)

# ---------------------------------------------------------------------------
# 7. Runtime / memory
# ---------------------------------------------------------------------------
summary["runtime_memory"] = {
    "wall_clock_load_and_parse_all_100_s": T_LOAD1 - T_LOAD0,
    "sum_gzip_read_decode_split_s": t_load_total,
    "sum_per_file_counting_and_checks_s": t_parse_total,
    "maxrss_after_load_MB": rss_after_load,
    "maxrss_end_MB": maxrss_mb(),
    "est_MB_all_rows_as_python_str_list": mem_est_all_rows_mb,
    "est_MB_global_unique_string_dict": mem_est_unique_dict_mb,
    "sparse_incidence_matrix_nnz": int(A.nnz),
    "sparse_incidence_matrix_MB": (A.data.nbytes + A.indices.nbytes + A.indptr.nbytes) / 2**20,
    "machine_cpus": os.cpu_count(),
    "total_script_wall_clock_s": None,  # filled below
}

# ---------------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------------
table_cols = ["repertoire_id", "filename", "label_positive", "header", "n_rows", "n_empty",
              "n_missing_token", "n_valid", "n_unique", "dup_extra_frac",
              "frac_rows_in_repeated_strings", "n_repeated_strings", "max_multiplicity",
              "n_nonstd_rows", "frac_nonstd_rows", "frac_startC", "frac_endFW", "frac_canonical",
              "frac_noncanonical", "len_min", "len_median", "len_max", "len_mean",
              "len_mean_unique", "frac_unique_shared_ge2_reps", "mean_jaccard_to_others",
              "max_jaccard_to_others", "mean_jaccard_robust_z", "n_rows_wrong_field_count",
              "n_quoted", "n_whitespace", "has_carriage_return", "utf8_ok", "decompressed_md5"]
with open(os.path.join(OUT_DIR, "per_repertoire_audit.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(table_cols)
    for r in per_rep:
        w.writerow([r[c] if not isinstance(r[c], float) else f"{r[c]:.6g}" for c in table_cols])

summary["runtime_memory"]["total_script_wall_clock_s"] = time.perf_counter() - T_SCRIPT0
summary["artifacts"] = {
    "summary_json": os.path.join(OUT_DIR, "data_audit_summary.json"),
    "report_md": os.path.join(OUT_DIR, "data_audit_report.md"),
    "per_repertoire_tsv": os.path.join(OUT_DIR, "per_repertoire_audit.tsv"),
    "pairwise_jaccard_npz": os.path.join(OUT_DIR, "pairwise_jaccard.npz"),
}
with open(summary["artifacts"]["summary_json"], "w") as fh:
    json.dump(to_py(summary), fh, indent=2)

# ---------------------------------------------------------------------------
# Auto-generated markdown report (values taken directly from `summary`)
# ---------------------------------------------------------------------------
md = summary["metadata"]
rf = summary["repertoire_files"]
sh = summary["sharing"]
po = summary["pairwise_overlap"]
rm = summary["runtime_memory"]
d = rf["per_repertoire_distributions"]


def f(x, nd=4):
    return f"{x:.{nd}g}" if isinstance(x, (float, np.floating)) else str(x)


L = []
L.append("# 00 Data-contract audit: Benchmark-100 (auto-generated by 00_data_audit.py)\n")
L.append("Descriptive audit only. No sequence-level label association, motif search, or classifier.\n")
L.append("## 1. Metadata")
L.append(f"- Columns: {md['columns']} (extra beyond expected: {md['extra_columns_beyond_expected']})")
L.append(f"- Rows: {md['n_rows']}; label raw values: {md['label_raw_value_counts']}; "
         f"positive={md['n_positive']}, negative={md['n_negative']}")
L.append(f"- repertoire_id unique: {md['repertoire_id_unique']}; filename unique: {md['filename_unique']}; "
         f"filename == repertoire_id + '.tsv.gz': {md['n_filename_equals_repertoire_id_plus_tsv_gz']}/{md['n_rows']}")
L.append(f"- Referenced files missing: {md['n_referenced_files_missing']}; "
         f"unreferenced .tsv.gz in dir: {len(md['unreferenced_tsv_gz_files_in_dir'])}; "
         f"other entries: {md['other_directory_entries']}\n")
L.append("## 2. Repertoire files")
L.append(f"- Header variants: {rf['header_variants']}")
L.append(f"- All files header exactly ['junction_aa']: {rf['all_files_header_exactly_junction_aa']}")
L.append(f"- Non-UTF8 files: {rf['n_files_not_utf8']}; files with CR: {rf['n_files_with_CR']}; "
         f"wrong field count rows: {rf['total_rows_wrong_field_count']}")
L.append(f"- Empty values: {rf['total_empty']}; missing tokens: {rf['total_missing_token']}; "
         f"quoted: {rf['total_quoted']}; whitespace: {rf['total_whitespace']}")
L.append(f"- Rows with non-standard characters: {rf['total_nonstd_rows']} "
         f"(chars: {rf['nonstd_char_row_counts']}; lowercase rows: {rf['total_lowercase_rows']})")
L.append("")
L.append("| per-repertoire metric | min | median | max | mean |")
L.append("|---|---|---|---|---|")
for k in ["n_rows", "n_unique", "frac_canonical", "frac_startC", "frac_endFW", "frac_nonstd_rows",
          "len_min", "len_median", "len_max", "len_mean", "dup_extra_frac",
          "frac_rows_in_repeated_strings", "max_multiplicity"]:
    L.append(f"| {k} | {f(d[k]['min'])} | {f(d[k]['median'])} | {f(d[k]['max'])} | {f(d[k]['mean'])} |")
L.append("")
L.append("## 3. Within-repertoire duplication (string repeats; NOT clonal abundance)")
L.append(f"- max_multiplicity value counts (value: n_repertoires): {rf['max_multiplicity_value_counts']}\n")
L.append("## 4. Totals and sharing spectrum")
L.append(f"- Total rows: {sh['total_rows']}; valid rows: {sh['total_valid_rows']}; "
         f"global unique sequences: {sh['total_unique_sequences_across_repertoires']}; "
         f"max incidence: {sh['max_incidence']}")
L.append("")
L.append("| n repertoires containing sequence | n unique sequences | fraction |")
L.append("|---|---|---|")
for k, v in sh["incidence_bins"].items():
    L.append(f"| {k} | {v['n_unique_sequences']} | {v['frac_unique_sequences']:.5f} |")
L.append("")
L.append("## 5. Pairwise overlap (independence screen)")
jd = po["jaccard_distribution"]
L.append(f"- {po['n_pairs']} pairs; Jaccard min={f(jd['min'])}, median={f(jd['median'])}, "
         f"p99={f(jd['p99'])}, max={f(jd['max'])}; max/median={f(jd['max_over_median'])}")
L.append(f"- Outlier rule: {po['outlier_rule']}; flagged pairs: {po['n_flagged_pairs']}; "
         f"pairs with Jaccard=1: {po['n_pairs_jaccard_eq_1']}")
L.append(f"- Repertoires with |robust z| of mean Jaccard > 4: {po['repertoires_with_abs_robust_z_mean_jaccard_gt4']}")
L.append(f"- Identical decompressed-file md5 groups: {rf['n_files_identical_decompressed_md5_groups']}")
L.append("- Top 5 pairs by Jaccard:")
for p in po["top15_pairs"][:5]:
    L.append(f"  - {p['rep_a'][:10]}.. vs {p['rep_b'][:10]}..: J={p['jaccard']:.5f}, "
             f"overlap={p['overlap_coef']:.5f}, |A&B|={p['n_intersect']}, robust z={p['robust_z']:.2f}")
L.append("")
L.append("## 6. Label vs nuisance covariates (Mann-Whitney U, AUC = P(pos > neg))")
L.append("| covariate | median pos | median neg | AUC | 95% CI (bootstrap) | p | p Holm |")
L.append("|---|---|---|---|---|---|---|")
for r in conf_rows:
    L.append(f"| {r['covariate']} | {f(r['median_pos'], 5)} | {f(r['median_neg'], 5)} | "
             f"{r['auc_pos_gt_neg']:.3f} | [{r['auc_ci95'][0]:.3f}, {r['auc_ci95'][1]:.3f}] | "
             f"{r['p_mwu']:.3g} | {r['p_holm']:.3g} |")
L.append("")
L.append("## 7. Runtime and memory")
L.append(f"- Load+parse all 100 files: {rm['wall_clock_load_and_parse_all_100_s']:.2f} s "
         f"(gzip+decode+split {rm['sum_gzip_read_decode_split_s']:.2f} s)")
L.append(f"- Max RSS after load: {rm['maxrss_after_load_MB']:.0f} MB; at end: {rm['maxrss_end_MB']:.0f} MB")
L.append(f"- Estimated MB for all rows as Python str list: {rm['est_MB_all_rows_as_python_str_list']:.0f}; "
         f"global unique-string dict: {rm['est_MB_global_unique_string_dict']:.0f}; "
         f"sparse incidence matrix: {rm['sparse_incidence_matrix_MB']:.1f} MB (nnz={rm['sparse_incidence_matrix_nnz']})")
L.append(f"- Total script wall clock: {rm['total_script_wall_clock_s']:.2f} s; seed={SEED}")
with open(summary["artifacts"]["report_md"], "w") as fh:
    fh.write("\n".join(L) + "\n")

print(f"[done] total wall clock {time.perf_counter()-T_SCRIPT0:.2f}s; outputs in {OUT_DIR}", flush=True)
