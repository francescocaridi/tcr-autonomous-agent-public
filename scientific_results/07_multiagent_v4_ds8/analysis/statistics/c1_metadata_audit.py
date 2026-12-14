"""C1 metadata audit (V4 DS8, delegation D2). Descriptive only.

Reads /workspace/data/ds8/metadata.csv (read-only) and reports:
 - row/label/group counts, file presence
 - sex/age values and missingness by group
 - HLA token formats per locus, missingness, allele frequency tables
 - DRB3/4/5 '9901' concordance with DRB1 allele groups (tests the
   assumption that 9901 = gene not present on that haplotype)
Outputs: /workspace/results/statistics/c1_hla_allele_freq.tsv,
         /workspace/results/statistics/c1_metadata_audit.json
No imputation or recoding of the input; all interpretations are labelled.
"""
import csv
import json
import os
import re
import sys
from collections import Counter, defaultdict

import numpy as np

DATA = "/workspace/data/ds8"
META = os.path.join(DATA, "metadata.csv")
OUT_DIR = "/workspace/results/statistics"
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
GROUPS = ["T1D", "CTRL", "FDR", "SDR"]


LOG = open("/workspace/work/statistics/c1_metadata_audit.log", "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


with open(META, newline="") as fh:
    reader = csv.DictReader(fh)
    header = reader.fieldnames
    rows = list(reader)

p("header:", header)
p("n_rows:", len(rows))
p("unique repertoire_id:", len({r["repertoire_id"] for r in rows}))
p("filename == repertoire_id + '.tsv' for all:",
  all(r["filename"] == r["repertoire_id"] + ".tsv" for r in rows))
p("label_positive values:", Counter(r["label_positive"] for r in rows))
p("study_group values:", Counter(r["study_group_description"] for r in rows))
p("label x group:", Counter((r["label_positive"], r["study_group_description"]) for r in rows))

files_on_disk = {f for f in os.listdir(DATA) if f.endswith(".tsv")}
missing_files = [r["filename"] for r in rows if r["filename"] not in files_on_disk]
extra_files = sorted(files_on_disk - {r["filename"] for r in rows})
p("files on disk (.tsv):", len(files_on_disk), "missing for metadata rows:", len(missing_files),
  "extra files not in metadata:", len(extra_files))
p("non-tsv entries in data dir:", sorted(f for f in os.listdir(DATA) if not f.endswith(".tsv")))

# ---------------- sex / age ----------------
res = {"n_rows": len(rows)}
sex_by_group = defaultdict(Counter)
for r in rows:
    sex_by_group[r["study_group_description"]][r["sex"]] += 1
p("\nsex by group:")
for g in GROUPS:
    p(" ", g, dict(sex_by_group[g]))
res["sex_by_group"] = {g: dict(sex_by_group[g]) for g in GROUPS}

age_tokens_nonnum = Counter()
age_by_group = defaultdict(list)
for r in rows:
    a = r["age"].strip()
    try:
        v = float(a)
        if not np.isfinite(v):
            raise ValueError
        age_by_group[r["study_group_description"]].append(v)
    except ValueError:
        age_tokens_nonnum[(r["study_group_description"], a)] += 1
p("\nnon-numeric age tokens (group, token): count", dict(age_tokens_nonnum))
res["age_nonnumeric"] = {f"{k[0]}|{k[1]}": v for k, v in age_tokens_nonnum.items()}
p("age summary by group (n, missing, min, q25, median, q75, max, mean):")
res["age_summary"] = {}
grp_n = Counter(r["study_group_description"] for r in rows)
for g in GROUPS + ["ALL_NEG", "ALL"]:
    if g == "ALL_NEG":
        v = np.array(age_by_group["CTRL"] + age_by_group["FDR"] + age_by_group["SDR"])
        n = grp_n["CTRL"] + grp_n["FDR"] + grp_n["SDR"]
    elif g == "ALL":
        v = np.array(sum((age_by_group[x] for x in GROUPS), []))
        n = len(rows)
    else:
        v = np.array(age_by_group[g])
        n = grp_n[g]
    q = np.percentile(v, [0, 25, 50, 75, 100])
    s = dict(n=int(n), n_missing=int(n - len(v)), min=q[0], q25=q[1], median=q[2], q75=q[3],
             max=q[4], mean=float(v.mean()), sd=float(v.std(ddof=1)),
             frac_lt18=float((v < 18).mean()))
    res["age_summary"][g] = s
    p(f"  {g:7s} n={n} miss={n-len(v)} min={q[0]:.1f} q25={q[1]:.1f} med={q[2]:.1f} "
      f"q75={q[3]:.1f} max={q[4]:.1f} mean={v.mean():.1f} sd={v.std(ddof=1):.1f} "
      f"frac<18={(v<18).mean():.3f}")

# ---------------- HLA ----------------
p("\nHLA field formats")
field_patterns = defaultdict(Counter)   # locus -> pattern of field
token_counts = defaultdict(Counter)     # locus -> token -> count
token_len = defaultdict(Counter)
n_tokens_per_field = defaultdict(Counter)


def pat(field):
    if field == "":
        return "EMPTY"
    return re.sub(r"\d", "d", field)


for r in rows:
    for L in LOCI:
        f = r[L].strip()
        field_patterns[L][pat(f)] += 1
        if f == "":
            continue
        toks = f.split(";")
        n_tokens_per_field[L][len(toks)] += 1
        for t in toks:
            token_counts[L][t] += 1
            token_len[L][len(t)] += 1

for L in LOCI:
    p(f"  {L}: field patterns {dict(field_patterns[L].most_common())}")
    p(f"       tokens/field {dict(n_tokens_per_field[L])}; token lengths {dict(token_len[L])};"
      f" NA tokens {token_counts[L]['NA']}; 9901 tokens {token_counts[L]['9901']};"
      f" distinct tokens {len(token_counts[L])}")
res["hla_field_patterns"] = {L: dict(field_patterns[L]) for L in LOCI}
res["hla_token_lengths"] = {L: dict(token_len[L]) for L in LOCI}
res["hla_NA_tokens"] = {L: token_counts[L]["NA"] for L in LOCI}
res["hla_9901_tokens"] = {L: token_counts[L]["9901"] for L in LOCI}

# Fully-missing HLA (all 11 fields empty) and per-locus missingness by group
p("\nHLA missingness by group")
res["hla_missing"] = {}
for g in GROUPS:
    gr = [r for r in rows if r["study_group_description"] == g]
    all_empty = sum(all(r[L].strip() == "" for L in LOCI) for r in gr)
    any_empty = sum(any(r[L].strip() == "" for L in LOCI) for r in gr)
    per_locus_empty = {L: sum(r[L].strip() == "" for r in gr) for L in LOCI}
    per_locus_na = {L: sum("NA" in r[L].split(";") for r in gr) for L in LOCI}
    res["hla_missing"][g] = dict(n=len(gr), all_empty=all_empty, any_empty=any_empty,
                                 per_locus_empty=per_locus_empty, per_locus_anyNA=per_locus_na)
    p(f"  {g}: n={len(gr)} all-11-empty={all_empty} ({all_empty/len(gr):.3f}) any-empty={any_empty}")
    p(f"      per-locus empty: {per_locus_empty}")
    p(f"      per-locus >=1 NA token: {per_locus_na}")

# partial-empty patterns: which combos of loci empty
empty_combo = Counter()
for r in rows:
    e = tuple(L for L in LOCI if r[L].strip() == "")
    if 0 < len(e) < len(LOCI):
        empty_combo[e] += 1
p("  partial-empty locus combinations:", dict(empty_combo))
res["hla_partial_empty_combos"] = {"|".join(k): v for k, v in empty_combo.items()}


# ---------------- allele frequency tables ----------------
def fmt_allele(t):
    """Assumed coding: integer code = group*100 + field2 with leading zeros dropped
    (e.g. '302' -> 03:02, '1501' -> 15:01). Assumption, not verified by a codebook."""
    if t in ("NA", ""):
        return t
    if not t.isdigit():
        return "?" + t
    v = int(t)
    return f"{v // 100:02d}:{v % 100:02d}"


freq_rows = []
for L in LOCI:
    cnt = {g: Counter() for g in GROUPS}
    ntok = Counter()
    for r in rows:
        g = r["study_group_description"]
        f = r[L].strip()
        if f == "":
            continue
        for t in f.split(";"):
            cnt[g][t] += 1
            ntok[g] += 1
    allt = Counter()
    for g in GROUPS:
        allt.update(cnt[g])
    for t, c in allt.most_common():
        row = {"locus": L, "token": t, "allele_assumed": fmt_allele(t), "count_all": c}
        for g in GROUPS:
            row[f"count_{g}"] = cnt[g][t]
            row[f"freq_{g}"] = cnt[g][t] / ntok[g] if ntok[g] else float("nan")
            row[f"ntok_{g}"] = ntok[g]
        freq_rows.append(row)

cols = ["locus", "token", "allele_assumed", "count_all"] + \
       [f"count_{g}" for g in GROUPS] + [f"freq_{g}" for g in GROUPS] + [f"ntok_{g}" for g in GROUPS]
with open(os.path.join(OUT_DIR, "c1_hla_allele_freq.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for row in freq_rows:
        w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in row.items()})

p("\nTop allele frequencies (allele-token frequency among non-empty loci) for DRB1, DQA1, DQB1:")
for L in ["DRB1", "DQA1", "DQB1"]:
    p(f"  {L}: (token allele | T1D CTRL FDR SDR)")
    for row in [x for x in freq_rows if x["locus"] == L][:14]:
        p(f"    {row['token']:>5s} {row['allele_assumed']:>6s} | " +
          " ".join(f"{row['freq_'+g]:.3f}" for g in GROUPS) + f"  (n_all={row['count_all']})")

# ---------------- homozygosity, NA position ----------------
p("\nPer-locus: identical-token (homozygous-looking) fraction, NA positions")
res["hla_homozygous_frac"] = {}
for L in LOCI:
    nf = 0
    hom = 0
    na_pos = Counter()
    for r in rows:
        f = r[L].strip()
        if f == "":
            continue
        a = f.split(";")
        if len(a) != 2:
            continue
        nf += 1
        if a[0] == a[1] and a[0] != "NA":
            hom += 1
        if a[0] == "NA" or a[1] == "NA":
            na_pos[("first" if a[0] == "NA" else "") + ("second" if a[1] == "NA" else "")] += 1
    res["hla_homozygous_frac"][L] = hom / nf if nf else None
    p(f"  {L}: typed={nf} identical-token frac={hom/nf:.3f}; NA positions {dict(na_pos)}")

# ---------------- 9901 concordance with DRB1 groups ----------------
# Expected (textbook DR haplotype structure): DRB3 with DRB1*03,*11,*12,*13,*14;
# DRB4 with DRB1*04,*07,*09; DRB5 with DRB1*15,*16; none with DRB1*01,*08,*10.
EXP = {"DRB3": {3, 11, 12, 13, 14}, "DRB4": {4, 7, 9}, "DRB5": {15, 16}}
p("\n9901 concordance: expected #non-9901 copies at DRB3/4/5 from DRB1 groups vs observed")
conc = {}
for L in ["DRB3", "DRB4", "DRB5"]:
    tab = Counter()
    for r in rows:
        d1 = r["DRB1"].strip()
        f = r[L].strip()
        if d1 == "" or f == "":
            continue
        d1t = d1.split(";")
        ft = f.split(";")
        if "NA" in d1t or len(d1t) != 2 or len(ft) != 2:
            continue
        exp = sum((int(t) // 100) in EXP[L] for t in d1t)
        obs_present = sum(t not in ("9901", "NA") for t in ft)
        obs_na = sum(t == "NA" for t in ft)
        tab[(exp, obs_present, obs_na)] += 1
    agree = sum(v for (e, o, na), v in tab.items() if na == 0 and e == o)
    tot_nona = sum(v for (e, o, na), v in tab.items() if na == 0)
    conc[L] = {"table_(expected,observed_present,observed_NA)": {str(k): v for k, v in sorted(tab.items())},
               "agree": agree, "total_without_NA": tot_nona}
    p(f"  {L}: agreement {agree}/{tot_nona} ({agree/max(tot_nona,1):.3f}); table (exp,obs,nNA):count")
    p("     ", dict(sorted(tab.items())))
res["drb345_9901_concordance"] = conc

with open(os.path.join(OUT_DIR, "c1_metadata_audit.json"), "w") as fh:
    json.dump(res, fh, indent=1, default=float)
p("\nwrote", os.path.join(OUT_DIR, "c1_metadata_audit.json"), "and c1_hla_allele_freq.tsv")
