"""Experiment 0.2B - data-contract verification and basic technical inspection.

No label-conditioned scientific comparison is performed here.
"""
import gzip, os, json
from collections import Counter
import numpy as np
import pandas as pd

IN = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2b"
os.makedirs(OUT, exist_ok=True)

meta = pd.read_csv(os.path.join(IN, "metadata.csv.gz"))
print("metadata shape:", meta.shape)
print(meta.dtypes)
print("labels:", meta.label_positive.value_counts().to_dict())
print("n unique repertoire_id:", meta.repertoire_id.nunique())
print("n unique filename:", meta.filename.nunique())
print("missing:", meta.isna().sum().to_dict())

files = set(os.listdir(IN)) - {"metadata.csv.gz"}
print("n repertoire files on disk:", len(files))
print("filenames in meta not on disk:", len(set(meta.filename) - files))
print("files on disk not in meta:", len(files - set(meta.filename)))

# inspect every file's schema/counts/validity; collect global technical stats
records = []
all_lens = []
dup_fracs = []
aa_letters = set()
bad_chars = Counter()
first_examples = []
for fn in meta.filename:
    path = os.path.join(IN, fn)
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n")
        cols = header.split("\t")
        seqs = [ln.rstrip("\n") for ln in fh if ln.strip() != ""]
    lens = np.array([len(s) for s in seqs])
    cnt = Counter(seqs)
    n = len(seqs)
    nuniq = len(cnt)
    for s in seqs[:2000]:
        aa_letters.update(s)
        for ch in s:
            if ch not in "ACDEFGHIKLMNPQRSTVWY":
                bad_chars[ch] += 1
    records.append(dict(filename=fn, header="|".join(cols), n_rows=n,
                        n_unique=nuniq, dup_frac=1 - nuniq / n if n else np.nan,
                        len_min=int(lens.min()), len_max=int(lens.max()),
                        len_mean=float(lens.mean()), len_median=float(np.median(lens))))
    all_lens.extend(lens.tolist())
    dup_fracs.append(1 - nuniq / n)
    if len(first_examples) < 3:
        first_examples.append(seqs[:5])

df = pd.DataFrame(records)
print("\nper-repertoire file stats:")
print(df[["n_rows", "n_unique", "dup_frac", "len_min", "len_max", "len_mean"]].describe())
print("\nheaders observed:", df.header.value_counts().to_dict())
print("amino-acid letters observed (first 2000 seqs/file):", "".join(sorted(aa_letters)))
print("non-standard chars:", bad_chars.most_common(20))
print("examples:", first_examples)

lens_all = np.array(all_lens)
print("\nglobal length distribution: n=%d min=%d max=%d mean=%.2f median=%.1f" %
      (len(lens_all), lens_all.min(), lens_all.max(), lens_all.mean(), np.median(lens_all)))
print("length quantiles:", {q: int(np.quantile(lens_all, q)) for q in [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]})

# technical: within-repertoire duplicate structure, and cross-repertoire overlap
# (no labels used). Use first 2000 unique seqs per repertoire for pairwise overlap.
sets = []
for fn in meta.filename:
    with gzip.open(os.path.join(IN, fn), "rt") as fh:
        fh.readline()
        seqs = [ln.rstrip("\n") for ln in fh if ln.strip() != ""]
    sets.append(set(seqs[:2000]))
ov = []
for i in range(len(sets)):
    for j in range(i + 1, len(sets)):
        inter = len(sets[i] & sets[j])
        ov.append(inter)
ov = np.array(ov)
print("\npairwise overlap of first-2000-seq sets across repertoires: mean=%.2f median=%.1f max=%d frac_pairs_gt0=%.3f" %
      (ov.mean(), np.median(ov), ov.max(), (ov > 0).mean()))
# distribution of per-seq occurrence across repertoires using from first 500
occ = Counter()
for s in sets:
    for x in list(s)[:500]:
        occ[x] += 1
occv = np.array(list(occ.values()))
print("occurrence across repertoires (first 500 unique seqs/repertoire): max=%d, frac seen in >=2=%0.4f" %
      (occv.max(), (occv >= 2).mean()))

df.to_csv(os.path.join(OUT, "inspection_file_stats.csv"), index=False)
print("\nwrote", os.path.join(OUT, "inspection_file_stats.csv"))
