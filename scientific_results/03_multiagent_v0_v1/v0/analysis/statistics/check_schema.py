"""Step 0: verify the observed data schema against the contract. Read-only."""
import gzip, os, sys, hashlib
import pandas as pd, numpy as np

IN = "/workspace/data/experiment_0_2_input"
meta = pd.read_csv(os.path.join(IN, "metadata.csv.gz"))
print("metadata shape:", meta.shape)
print("columns:", list(meta.columns))
print(meta.head(3).to_string())
print("label counts:", meta["label_positive"].value_counts().to_dict())
print("dtypes:", meta.dtypes.to_dict())
print("n unique repertoire_id:", meta["repertoire_id"].nunique(),
      "| n unique filename:", meta["filename"].nunique())

files = sorted(f for f in os.listdir(IN) if f.endswith(".tsv.gz"))
print("n tsv.gz files:", len(files))
missing = set(meta["filename"]) - set(files)
extra = set(files) - set(meta["filename"])
print("metadata filenames missing on disk:", len(missing), "| extra files:", len(extra))

# header + first rows of one file, raw (no pandas assumptions)
f0 = os.path.join(IN, meta["filename"].iloc[0])
with gzip.open(f0, "rt") as fh:
    head = [next(fh).rstrip("\n") for _ in range(4)]
print("raw header/first rows of", meta["filename"].iloc[0])
for h in head:
    print("   ", h)

rows = []
for fn in files[:3]:
    d = pd.read_csv(os.path.join(IN, fn), sep="\t")
    rows.append((fn, d.shape[0], list(d.columns)))
for r in rows:
    print("file:", r)

# full row-count check is done in the main extraction pass; here count lines cheaply for all
import subprocess
bad = []
for fn in files:
    with gzip.open(os.path.join(IN, fn), "rt") as fh:
        n = sum(1 for _ in fh) - 1
    if n != 25000:
        bad.append((fn, n))
print("files with != 25000 rows:", bad)
