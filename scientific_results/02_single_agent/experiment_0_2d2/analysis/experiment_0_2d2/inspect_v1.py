#!/usr/bin/env python3
"""Experiment 0.2D2 — pre-hypothesis data contract verification.

This script performs ONLY the inspection allowed before the first scientific
hypothesis: schema, file matching, repertoire/label counts, row counts,
missingness, amino-acid validity, sequence lengths, within-repertoire
duplicates, and label-independent sharing/prevalence summaries.

It deliberately does NOT compare any sequence-derived quantity between positive
and negative repertoires. Per-repertoire features are saved (with labels) for
use in later documented cycles, but group summaries are not printed here.

Author: tcr-scientist (autonomous run)
"""
from __future__ import annotations

import gzip
import json
import os
import sys
from collections import Counter

import numpy as np
import pandas as pd

INPUT = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/results/experiment_0_2d2"
DERIVED = os.path.join(OUT, "derived")
os.makedirs(DERIVED, exist_ok=True)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
SEED = 42
rng = np.random.default_rng(SEED)

log_lines = []


def log(msg=""):
    print(msg)
    log_lines.append(str(msg))


def main():
    meta = pd.read_csv(os.path.join(INPUT, "metadata.csv.gz"))
    log("=== DATA CONTRACT VERIFICATION ===")
    log(f"metadata rows: {len(meta)}")
    log(f"metadata columns: {list(meta.columns)}")
    assert list(meta.columns) == ["repertoire_id", "filename", "label_positive"]
    assert len(meta) == 100
    assert meta["repertoire_id"].is_unique
    assert meta["filename"].is_unique
    assert meta["repertoire_id"].notna().all()
    assert meta["filename"].notna().all()
    assert meta["label_positive"].notna().all()
    log(f"label counts: {meta['label_positive'].value_counts().to_dict()}")
    assert meta["label_positive"].value_counts().to_dict() == {True: 50, False: 50}

    files_present = set(os.listdir(INPUT))
    missing = [f for f in meta["filename"] if f not in files_present]
    extra = sorted(f for f in files_present if f.endswith(".tsv.gz") and f not in set(meta["filename"]))
    log(f"expected repertoire files: {len(meta)}; missing: {len(missing)}; extra .tsv.gz: {len(extra)}")
    assert not missing, missing
    assert not extra, extra

    per_rep = []
    seq_rep_counter = Counter()          # sequence -> number of repertoires
    all_lengths = []                     # one length per unique sequence occurrence
    all_lengths_rows = []                # one length per row
    n_rows_total = 0
    n_unique_total = 0
    n_dup_total = 0
    n_bad_aa = 0
    n_na = 0
    n_empty = 0
    schema_ok = True
    length_hist_rows = Counter()
    length_hist_unique = Counter()

    for i, row in meta.iterrows():
        path = os.path.join(INPUT, row["filename"])
        df = pd.read_csv(path, sep="\t", compression="gzip", dtype=str)
        if list(df.columns) != ["junction_aa"]:
            schema_ok = False
            log(f"SCHEMA MISMATCH: {row['filename']} columns={list(df.columns)}")
        n = len(df)
        n_rows_total += n
        s = df["junction_aa"]
        na = int(s.isna().sum())
        empty = int((s.fillna("") == "").sum())
        seqs = s.dropna().astype(str)
        seqs = seqs[seqs != ""]
        bad = int(sum(1 for x in seqs if not set(x) <= VALID_AA))
        n_na += na
        n_empty += empty
        n_bad_aa += bad

        uniq = seqs.value_counts()
        nuniq = int(len(uniq))
        ndup = int(n - nuniq)
        n_unique_total += nuniq
        n_dup_total += ndup

        lens = seqs.str.len().to_numpy()
        ulens = np.array([len(x) for x in uniq.index], dtype=int)
        for L in lens:
            length_hist_rows[int(L)] += 1
        for L in ulens:
            length_hist_unique[int(L)] += 1
        all_lengths.append(ulens)
        all_lengths_rows.append(lens)

        for seq in uniq.index:
            seq_rep_counter[seq] += 1

        aa_counts = Counter("".join(uniq.index))
        total_aa = sum(aa_counts.values())
        rec = {
            "repertoire_id": row["repertoire_id"],
            "filename": row["filename"],
            "label_positive": bool(row["label_positive"]),
            "n_rows": n,
            "n_unique": nuniq,
            "n_duplicate_rows": ndup,
            "frac_unique": nuniq / n if n else np.nan,
            "n_na": na,
            "n_empty": empty,
            "n_invalid_aa": bad,
            "len_mean_rows": float(np.mean(lens)) if len(lens) else np.nan,
            "len_sd_rows": float(np.std(lens)) if len(lens) else np.nan,
            "len_min_rows": int(lens.min()) if len(lens) else np.nan,
            "len_max_rows": int(lens.max()) if len(lens) else np.nan,
            "len_mean_unique": float(np.mean(ulens)) if len(ulens) else np.nan,
            "len_sd_unique": float(np.std(ulens)) if len(ulens) else np.nan,
            "len_min_unique": int(ulens.min()) if len(ulens) else np.nan,
            "len_max_unique": int(ulens.max()) if len(ulens) else np.nan,
        }
        for aa in "ACDEFGHIKLMNPQRSTVWY":
            rec[f"aa_{aa}"] = aa_counts.get(aa, 0) / total_aa if total_aa else np.nan
        per_rep.append(rec)

        if (i + 1) % 20 == 0:
            log(f"  processed {i + 1}/100 repertoires")

    log(f"schema_ok (only junction_aa): {schema_ok}")
    log(f"total rows: {n_rows_total}")
    log(f"sum of within-repertoire unique sequences: {n_unique_total}")
    log(f"sum of duplicate rows within repertoires: {n_dup_total}")
    log(f"NA cells: {n_na}; empty strings: {n_empty}; invalid-AA sequences: {n_bad_aa}")

    all_lens_rows = np.concatenate(all_lengths_rows)
    all_lens_unique = np.concatenate(all_lengths)
    log("row-level length: mean={:.3f} sd={:.3f} min={} max={} median={}".format(
        all_lens_rows.mean(), all_lens_rows.std(), all_lens_rows.min(),
        all_lens_rows.max(), np.median(all_lens_rows)))
    log("unique-sequence length: mean={:.3f} sd={:.3f} min={} max={} median={}".format(
        all_lens_unique.mean(), all_lens_unique.std(), all_lens_unique.min(),
        all_lens_unique.max(), np.median(all_lens_unique)))

    prev = np.array(list(seq_rep_counter.values()), dtype=int)
    log(f"global distinct sequences (by exact string): {len(prev)}")
    log("prevalence distribution (n_repertoires: n_sequences):")
    pc = Counter(prev.tolist())
    for k in sorted(pc):
        if k <= 10 or k % 10 == 0:
            log(f"  {k}: {pc[k]}")
    shared = {k: v for k, v in pc.items() if k >= 2}
    log(f"sequences present in >=2 repertoires: {sum(shared.values())} ({100*sum(shared.values())/len(prev):.3f}% of distinct)")
    log(f"max prevalence: {prev.max()}")

    # Per-repertoire pairwise exact-sequence overlap (label-independent summary)
    # Build binary presence for shared sequences only for compactness.
    shared_seqs = {s for s, k in seq_rep_counter.items() if k >= 2}
    log(f"shared-sequence set size: {len(shared_seqs)}")
    rep_ids = list(meta["repertoire_id"])
    rep_index = {r: j for j, r in enumerate(rep_ids)}
    rows = []
    for i, row in meta.iterrows():
        df = pd.read_csv(os.path.join(INPUT, row["filename"]), sep="\t", compression="gzip", dtype=str)
        seqs = set(df["junction_aa"].dropna().astype(str))
        for s in seqs & shared_seqs:
            rows.append((s, rep_index[row["repertoire_id"]]))
    pres = pd.DataFrame(rows, columns=["junction_aa", "rep_index"])
    log(f"presence entries for shared sequences: {len(pres)}")

    # pairwise overlap distribution, label-independent
    n_rep = len(rep_ids)
    mat = np.zeros((n_rep, n_rep), dtype=np.int32)
    # use incidence via groupby for efficiency
    for s, g in pres.groupby("junction_aa", sort=False):
        idx = g["rep_index"].to_numpy()
        if len(idx) > 1:
            mat[np.ix_(idx, idx)] += 1
    iu = np.triu_indices(n_rep, k=1)
    ov = mat[iu]
    log("pairwise repertoire exact-sequence overlap (shared seqs): "
        f"mean={ov.mean():.2f} median={np.median(ov):.0f} min={ov.min()} max={ov.max()} "
        f"frac_zero={np.mean(ov == 0):.3f}")

    feats = pd.DataFrame(per_rep)
    feats.to_csv(os.path.join(DERIVED, "repertoire_features_v1.tsv.gz"), sep="\t", index=False, compression="gzip")
    pres.to_csv(os.path.join(DERIVED, "shared_sequence_presence_v1.tsv.gz"), sep="\t", index=False, compression="gzip")
    prev_df = pd.DataFrame({"junction_aa": list(seq_rep_counter.keys()),
                            "n_repertoires": list(seq_rep_counter.values())})
    prev_df.to_csv(os.path.join(DERIVED, "sequence_prevalence_v1.tsv.gz"), sep="\t", index=False, compression="gzip")

    summary = {
        "n_repertoires": int(len(meta)),
        "n_positive": int((meta["label_positive"] == True).sum()),
        "n_negative": int((meta["label_positive"] == False).sum()),
        "n_rows_total": int(n_rows_total),
        "sum_unique_within_repertoire": int(n_unique_total),
        "n_duplicate_rows_total": int(n_dup_total),
        "n_global_distinct": int(len(prev)),
        "n_shared_ge2": int(sum(shared.values())),
        "max_prevalence": int(prev.max()),
        "row_len_mean": float(all_lens_rows.mean()),
        "row_len_sd": float(all_lens_rows.std()),
        "unique_len_mean": float(all_lens_unique.mean()),
        "unique_len_sd": float(all_lens_unique.std()),
        "invalid_aa_sequences": int(n_bad_aa),
        "na_cells": int(n_na),
        "empty_cells": int(n_empty),
        "pairwise_overlap_mean": float(ov.mean()),
        "pairwise_overlap_median": float(np.median(ov)),
        "pairwise_overlap_max": int(ov.max()),
    }
    with open(os.path.join(DERIVED, "inspection_summary_v1.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    with open(os.path.join(OUT, "data_contract_verification_v1.txt"), "w") as fh:
        fh.write("\n".join(log_lines) + "\n")

    log("Saved derived files under results/experiment_0_2d2/derived/.")
    log("No label-conditioned comparison was performed or printed.")


if __name__ == "__main__":
    main()
