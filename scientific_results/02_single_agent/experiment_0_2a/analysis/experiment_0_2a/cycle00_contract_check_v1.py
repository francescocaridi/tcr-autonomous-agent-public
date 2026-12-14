"""
Experiment 0.2A - preliminary data-contract verification (NOT a scientific cycle).

Permitted initial inspection: schema, repertoire counts, label counts, sequence
counts, missingness and sequence validity only.  No label-conditioned
comparison is performed here.

Outputs:
  results/experiment_0_2a/cycle00_contract_summary.md
  results/experiment_0_2a/cycle00_per_repertoire_tech.csv.gz
"""
import gzip
import hashlib
import os
import sys
from collections import Counter

import numpy as np
import pandas as pd

INPUT = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2a"
os.makedirs(OUT, exist_ok=True)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


def md5(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


meta = pd.read_csv(os.path.join(INPUT, "metadata.csv.gz"))
print("metadata shape:", meta.shape)
print("metadata columns:", list(meta.columns))
print("dtypes:\n", meta.dtypes)
print("label counts:\n", meta["label_positive"].value_counts(dropna=False))
print("missing values per column:\n", meta.isna().sum())
print("duplicate repertoire_id:", meta["repertoire_id"].duplicated().sum())
print("duplicate filename:", meta["filename"].duplicated().sum())

files = sorted(f for f in os.listdir(INPUT) if f.endswith(".tsv.gz"))
print("n repertoire files found:", len(files))
print("files listed in metadata:", len(meta))
print("files match metadata:", set(files) == set(meta["filename"]))
extra = set(files) - set(meta["filename"])
missing = set(meta["filename"]) - set(files)
print("files on disk not in metadata:", extra)
print("metadata files absent from disk:", missing)

rows = []
length_hist_all = Counter()
aa_all = Counter()
n_invalid = 0
n_empty = 0
n_star = 0

for _, r in meta.iterrows():
    path = os.path.join(INPUT, r["filename"])
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        assert header == ["junction_aa"], (path, header)
        seqs = [line.rstrip("\n") for line in f if line.strip() != ""]
    n_rows = len(seqs)
    uniq, cnt = np.unique(np.array(seqs, dtype=object), return_counts=True)
    lengths = np.array([len(s) for s in seqs])
    length_hist_all.update(lengths.tolist())
    for s in seqs:
        aa_all.update(s)
    bad = [s for s in seqs if not set(s) <= VALID_AA]
    n_invalid += len(bad)
    n_empty += sum(1 for s in seqs if len(s) == 0)
    n_star += sum(1 for s in seqs if "*" in s)
    rows.append(dict(
        repertoire_id=r["repertoire_id"],
        filename=r["filename"],
        label_positive=bool(r["label_positive"]),
        n_rows=n_rows,
        n_unique=len(uniq),
        frac_unique=len(uniq) / n_rows,
        max_dup=int(cnt.max()),
        len_min=int(lengths.min()),
        len_max=int(lengths.max()),
        len_mean=float(lengths.mean()),
        len_median=float(np.median(lengths)),
        len_sd=float(lengths.std(ddof=1)),
        frac_len_lt8=float((lengths < 8).mean()),
        n_invalid=len(bad),
        md5=md5(path),
    ))

tech = pd.DataFrame(rows)
tech.to_csv(os.path.join(OUT, "cycle00_per_repertoire_tech.csv.gz"), index=False)

print("\n--- sequence validity ---")
print("total invalid-char sequences:", n_invalid)
print("empty sequences:", n_empty)
print("sequences containing '*':", n_star)
print("observed AA alphabet:", "".join(sorted(aa_all)))
print("chars outside 20 AA alphabet:", "".join(sorted(set(aa_all) - VALID_AA)))

print("\n--- per-repertoire technical summary ---")
print(tech[["n_rows", "n_unique", "frac_unique", "max_dup",
            "len_min", "len_max", "len_mean"]].describe().to_string())

print("\nn_rows distinct values:", sorted(tech["n_rows"].unique()))
print("n_unique range:", tech["n_unique"].min(), tech["n_unique"].max())

summary = ["# Preliminary data-contract verification (not a scientific cycle)", ""]
summary.append(f"- metadata rows: {len(meta)}; files on disk: {len(files)}; exact filename match: {set(files)==set(meta['filename'])}")
summary.append(f"- label counts: {meta['label_positive'].value_counts().to_dict()}")
summary.append(f"- metadata missing values: {meta.isna().sum().sum()}")
summary.append(f"- every repertoire file has exactly one column `junction_aa`: verified header on all files")
summary.append(f"- rows per file: distinct values {sorted(tech['n_rows'].unique())}")
summary.append(f"- unique sequences per repertoire: min {tech['n_unique'].min()}, median {int(tech['n_unique'].median())}, max {tech['n_unique'].max()}")
summary.append(f"- fraction of rows that are unique: min {tech['frac_unique'].min():.3f}, median {tech['frac_unique'].median():.3f}, max {tech['frac_unique'].max():.3f}")
summary.append(f"- junction length (AA): global min {int(tech['len_min'].min())}, global max {int(tech['len_max'].max())}")
summary.append(f"- total sequence rows: {int(tech['n_rows'].sum())}")
summary.append(f"- invalid-character sequences: {n_invalid}; empty: {n_empty}; containing '*': {n_star}")
summary.append(f"- observed amino-acid alphabet: {''.join(sorted(aa_all))}")
summary.append(f"- characters outside the 20 standard AA: {''.join(sorted(set(aa_all)-VALID_AA)) or 'none'}")
summary.append("")
summary.append("No label-conditioned comparison was performed during this inspection.")
with open(os.path.join(OUT, "cycle00_contract_summary.md"), "w") as f:
    f.write("\n".join(summary) + "\n")
print("\nwrote contract summary")
