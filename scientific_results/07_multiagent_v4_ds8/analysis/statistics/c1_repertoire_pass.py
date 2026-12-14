"""C1 streaming repertoire audit (V4 DS8, delegation D2). Descriptive only; label-agnostic
except for a descriptive length histogram split by label.

One pass over all 908 TSVs (read-only). Per repertoire: row counts, junction uniqueness,
templates summary, non-productive-looking junctions, junction length, V/J/D vocabularies.
Dataset-wide: distinct junction_aa via 54-bit hashes (Python SipHash with PYTHONHASHSEED=0)
packed with a 10-bit repertoire index into uint64 keys, sorted once, giving the incidence
(number of repertoires containing each junction_aa) and pairwise sharing counts of rare
(incidence 2..5) junctions for a relatedness / duplicate-donor feasibility look.

Usage: python c1_repertoire_pass.py [--limit N]
Outputs (full run only, i.e. no --limit):
  /workspace/results/statistics/c1_repertoire_summary.tsv
  /workspace/results/statistics/c1_repertoire_sharing_TRANSDUCTIVE.tsv
  /workspace/results/statistics/c1_repertoire_pass.json
  /workspace/work/statistics/c1_cache/*.npy, *_usage_counts.tsv
"""
import os
import sys

if os.environ.get("PYTHONHASHSEED") != "0":           # deterministic str hashing
    os.environ["PYTHONHASHSEED"] = "0"
    os.execv(sys.executable, [sys.executable] + sys.argv)

import csv
import json
import re
import resource
import time
from collections import Counter

import numpy as np

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
CACHE = os.path.join(WORK, "c1_cache")
EXPECTED_HEADER = ["junction_aa", "v_call", "j_call", "d_call", "templates"]
EXPECTED_TOTAL = 93_636_523
AA20 = set("ACDEFGHIKLMNPQRSTVWY")

LIMIT = None
if "--limit" in sys.argv:
    LIMIT = int(sys.argv[sys.argv.index("--limit") + 1])
FULL = LIMIT is None
LOGPATH = os.path.join(WORK, "c1_repertoire_pass.log" if FULL else "c1_repertoire_pass_test.log")
LOG = open(LOGPATH, "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


T0 = time.perf_counter()
p("PYTHONHASHSEED", os.environ.get("PYTHONHASHSEED"), "limit", LIMIT)

with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = list(csv.DictReader(fh))
if LIMIT:
    meta = meta[:LIMIT]
NREP = len(meta)
assert NREP <= 1024

keys = np.empty(EXPECTED_TOTAL if FULL else 200_000 * NREP, dtype=np.uint64)
fill = 0
overflow = []

glob_v, glob_j, glob_d, glob_vj = Counter(), Counter(), Counter(), Counter()
glob_chars = Counter()
lenhist = {"True": np.zeros(200, np.int64), "False": np.zeros(200, np.int64)}
tmpl_hist = Counter()      # templates value -> number of rows (capped bins)
per_rep = []
per_rep_v, per_rep_j = [], []
t_read = 0.0
t_proc = 0.0
MASK_HI = np.uint64(~np.uint64(1023))

for i, r in enumerate(meta):
    rid = r["repertoire_id"]
    path = os.path.join(DATA, r["filename"])
    ta = time.perf_counter()
    with open(path, "rb") as fh:
        raw = fh.read()
    tb = time.perf_counter()
    t_read += tb - ta
    text = raw.decode("utf-8")
    nbytes = len(raw)
    del raw
    lines = text.split("\n")
    del text
    header = lines[0].rstrip("\r").split("\t")
    body = lines[1:]
    n_trailing_empty = 0
    while body and body[-1] == "":
        body.pop()
        n_trailing_empty += 1
    n_empty_inner = sum(1 for x in body if x == "")
    has_cr = bool(body) and body[0].endswith("\r")
    fields = [x.split("\t") for x in body]
    del lines, body
    nf = Counter(map(len, fields))
    n_bad = sum(c for k, c in nf.items() if k != 5)
    if n_bad:
        fields = [f for f in fields if len(f) == 5]
    junc, vc, jc, dc, tp = (list(x) for x in zip(*fields)) if fields else ([], [], [], [], [])
    del fields
    n = len(junc)
    if has_cr:
        tp = [t.rstrip("\r") for t in tp]

    # uniqueness
    n_uniq = len(set(junc))
    # templates
    n_tmpl_nonint = 0
    try:
        t_arr = np.array(list(map(int, tp)), dtype=np.int64)
    except ValueError:
        vals = []
        for t in tp:
            try:
                vals.append(int(t))
            except ValueError:
                n_tmpl_nonint += 1
                try:
                    vals.append(int(float(t)))
                except ValueError:
                    vals.append(-1)
        t_arr = np.array(vals, dtype=np.int64)
    del tp
    tot_t = int(t_arr.sum())
    tb_ = np.bincount(np.clip(t_arr, 0, 1001))
    for v_, c_ in enumerate(tb_):
        if c_:
            tmpl_hist[v_] += int(c_)
    # junction characters / productivity-looking
    joined = "\n".join(junc)
    chars = Counter(joined)
    chars.pop("\n", None)
    glob_chars.update(chars)
    nonstd_chars = set(chars) - AA20
    n_star = sum(1 for x in junc if "*" in x)
    if nonstd_chars:
        n_nonstd = sum(1 for x in junc if not set(x) <= AA20)
    else:
        n_nonstd = 0
    n_notC = sum(1 for x in junc if x[:1] != "C")
    n_notFW = sum(1 for x in junc if x[-1:] not in ("F", "W"))
    n_nonprod_like = sum(1 for x in junc
                         if x[:1] != "C" or x[-1:] not in ("F", "W") or not set(x) <= AA20)
    lens = np.fromiter(map(len, junc), dtype=np.int64, count=n)
    lenhist[r["label_positive"]] += np.bincount(np.clip(lens, 0, 199), minlength=200)
    # V/J/D
    cv, cj, cd = Counter(vc), Counter(jc), Counter(dc)
    cvj = Counter(zip(vc, jc))
    glob_v.update(cv)
    glob_j.update(cj)
    glob_d.update(cd)
    glob_vj.update(cvj)
    per_rep_v.append(cv)
    per_rep_j.append(cj)
    # hashes -> packed keys
    h = np.fromiter(map(hash, junc), dtype=np.int64, count=n).view(np.uint64)
    packed = (h & MASK_HI) | np.uint64(i)
    if fill + n <= keys.shape[0]:
        keys[fill:fill + n] = packed
        fill += n
    else:
        overflow.append(packed)
    del h, packed, junc, vc, jc, dc

    per_rep.append(dict(
        repertoire_id=rid, file_bytes=nbytes, header_ok=(header == EXPECTED_HEADER),
        n_rows=n, n_bad_field_rows=n_bad, n_empty_inner_lines=n_empty_inner,
        n_unique_junction_aa=n_uniq, junction_aa_unique=(n_uniq == n),
        total_templates=tot_t, mean_templates=float(t_arr.mean()) if n else float("nan"),
        median_templates=float(np.median(t_arr)) if n else float("nan"),
        frac_templates_eq1=float((t_arr == 1).mean()) if n else float("nan"),
        max_templates=int(t_arr.max()) if n else 0,
        frac_templates_in_max_row=(float(t_arr.max()) / tot_t) if tot_t else float("nan"),
        n_templates_nonpositive=int((t_arr <= 0).sum()), n_templates_nonint=n_tmpl_nonint,
        frac_junction_has_stop=n_star / n, frac_junction_nonstd_char=n_nonstd / n,
        frac_junction_not_start_C=n_notC / n, frac_junction_not_end_FW=n_notFW / n,
        frac_nonproductive_like=n_nonprod_like / n,
        junction_len_mean=float(lens.mean()), junction_len_median=float(np.median(lens)),
        junction_len_sd=float(lens.std(ddof=1)), junction_len_min=int(lens.min()),
        junction_len_max=int(lens.max()),
        n_distinct_v_call=len(cv), n_distinct_j_call=len(cj), n_distinct_vj_pair=len(cvj),
        n_distinct_d_call=len(cd),
        _cv=None))
    del t_arr, lens
    tc = time.perf_counter()
    t_proc += tc - tb
    if (i + 1) % 50 == 0 or i + 1 == NREP:
        el = tc - T0
        p(f"[{i+1}/{NREP}] rows_so_far={fill + sum(len(o) for o in overflow):,} elapsed={el:.0f}s "
          f"read={t_read:.0f}s proc={t_proc:.0f}s eta={el/(i+1)*(NREP-i-1):.0f}s maxrss={rss_mb():.0f}MB")

T_PASS = time.perf_counter() - T0
total_rows = fill + sum(len(o) for o in overflow)
p(f"streaming pass done: {NREP} files, {total_rows:,} rows, {T_PASS:.1f}s, maxrss={rss_mb():.0f}MB")
if overflow:
    keys = np.concatenate([keys[:fill]] + overflow)
else:
    keys = keys[:fill]
del overflow

# ---------------- vocabularies and call categories ----------------
UNRES = re.compile(r"(unknown|unresolved|^$|^na$|^none$)", re.I)


def cat_counts(counter, prefix):
    n_tot = sum(counter.values())
    amb = sum(c for k, c in counter.items() if "/" in k)
    unres = sum(c for k, c in counter.items() if UNRES.search(k))
    fam = sum(c for k, c in counter.items() if re.fullmatch(prefix + r"\d+", k))
    return n_tot, amb, unres, fam


for k, (cv, cj) in enumerate(zip(per_rep_v, per_rep_j)):
    n_tot, amb, unres, fam = cat_counts(cv, "TCRBV")
    per_rep[k]["frac_v_ambiguous_slash"] = amb / n_tot
    per_rep[k]["frac_v_unresolved"] = unres / n_tot
    per_rep[k]["frac_v_family_only"] = fam / n_tot
    n_tot, amb, unres, fam = cat_counts(cj, "TCRBJ")
    per_rep[k]["frac_j_ambiguous_slash"] = amb / n_tot
    per_rep[k]["frac_j_unresolved"] = unres / n_tot
    per_rep[k]["frac_j_family_only"] = fam / n_tot

p("\nglobal v_call vocabulary (value: rows):", len(glob_v))
p("  ", dict(sorted(glob_v.items())))
p("global j_call vocabulary:", len(glob_j))
p("  ", dict(sorted(glob_j.items())))
p("global d_call vocabulary:", len(glob_d))
p("  ", dict(sorted(glob_d.items())))
p("distinct V-J pairs (raw strings):", len(glob_vj))
p("global junction characters:", dict(sorted(glob_chars.items())))
p("templates value histogram (first 12 values, >1000 capped at 1001):",
  {k: tmpl_hist[k] for k in sorted(tmpl_hist)[:12]}, " n>1000:", tmpl_hist.get(1001, 0))

# ---------------- dataset-wide incidence via sorted packed keys ----------------
t1 = time.perf_counter()
N = keys.shape[0]
keys.sort()
idx = (keys & np.uint64(1023)).astype(np.uint16)
keys >>= np.uint64(10)                     # in place: now 54-bit hash
newgrp = np.empty(N, dtype=bool)
newgrp[0] = True
np.not_equal(keys[1:], keys[:-1], out=newgrp[1:])
del keys
dup_within = int(np.sum(~newgrp[1:] & (idx[1:] == idx[:-1])))
starts = np.flatnonzero(newgrp)
counts = np.diff(np.append(starts, N)).astype(np.int32)
n_distinct = int(starts.shape[0])
inc_hist = np.bincount(counts)
p(f"\nsort+group: {time.perf_counter()-t1:.1f}s, maxrss={rss_mb():.0f}MB")
p(f"total rows {N:,}; distinct junction_aa (54-bit hash) {n_distinct:,}; "
  f"same-repertoire hash duplicates (collisions or true dups) {dup_within}")
thr = [1, 2, 3, 5, 10, 20, 50, 100, 200, 400, 800]
inc_summary = {}
for k in thr:
    sel = counts >= k
    inc_summary[f">={k}"] = dict(n_seq=int(sel.sum()), n_occurrences=int(counts[sel].sum()))
    p(f"  incidence >= {k:4d}: {int(sel.sum()):>12,} distinct sequences, "
      f"{int(counts[sel].sum()):>12,} repertoire occurrences")
p("  max incidence:", int(counts.max()))

# per-repertoire: fraction of its junctions found in >=1 other repertoire (transductive)
row_inc = np.repeat(counts, counts)
n_single = np.bincount(idx[row_inc == 1], minlength=NREP)
n_ge5 = np.bincount(idx[row_inc >= 5], minlength=NREP)
del row_inc
# pairwise sharing for rare junctions (incidence exactly 2, and 3..5)
M2 = np.zeros(NREP * NREP, dtype=np.int64)
M35 = np.zeros(NREP * NREP, dtype=np.int64)
for k in range(2, 6):
    s = starts[counts == k]
    mat = idx[s[:, None] + np.arange(k)[None, :]].astype(np.int64)
    tgt = M2 if k == 2 else M35
    for a in range(k):
        for b in range(a + 1, k):
            tgt += np.bincount(mat[:, a] * NREP + mat[:, b], minlength=NREP * NREP)
    del mat, s
M2 = M2.reshape(NREP, NREP)
M35 = M35.reshape(NREP, NREP)
M2 = M2 + M2.T
M35 = M35 + M35.T
p(f"pair matrices done: {time.perf_counter()-t1:.1f}s since sort start, maxrss={rss_mb():.0f}MB")
del idx, newgrp, starts, counts

T_TOTAL = time.perf_counter() - T0
p(f"TOTAL wall-clock {T_TOTAL:.1f}s; peak RSS {rss_mb():.0f}MB")

if not FULL:
    p("test run: no outputs written")
    sys.exit(0)

# ---------------- outputs ----------------
os.makedirs(CACHE, exist_ok=True)
np.save(os.path.join(CACHE, "c1_pair_share_inc2.npy"), M2)
np.save(os.path.join(CACHE, "c1_pair_share_inc3to5.npy"), M35)
np.save(os.path.join(CACHE, "c1_incidence_hist.npy"), inc_hist)
with open(os.path.join(CACHE, "c1_rep_order.txt"), "w") as fh:
    fh.write("\n".join(r["repertoire_id"] for r in meta) + "\n")
for name, lst, glob in (("v", per_rep_v, glob_v), ("j", per_rep_j, glob_j)):
    vocab = sorted(glob)
    with open(os.path.join(CACHE, f"c1_{name}_call_usage_counts.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["repertoire_id"] + vocab)
        for r, c in zip(meta, lst):
            w.writerow([r["repertoire_id"]] + [c.get(x, 0) for x in vocab])

cols = ["repertoire_id", "label_positive", "study_group_DESCRIPTIVE_ONLY_NOT_A_FEATURE", "sex", "age",
        "hla_all_loci_empty"] + [k for k in per_rep[0] if k not in ("repertoire_id", "_cv")]
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
with open(os.path.join(RES, "c1_repertoire_summary.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(cols)
    for r, s in zip(meta, per_rep):
        assert r["repertoire_id"] == s["repertoire_id"]
        row = [r["repertoire_id"], r["label_positive"], r["study_group_description"], r["sex"], r["age"],
               all(r[L].strip() == "" for L in LOCI)]
        for c in cols[6:]:
            v = s[c]
            row.append(f"{v:.6g}" if isinstance(v, float) else v)
        w.writerow(row)

with open(os.path.join(RES, "c1_repertoire_sharing_TRANSDUCTIVE.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["repertoire_id", "n_rows", "n_junction_private_inc1", "frac_junction_in_other_reps",
                "n_junction_inc_ge5", "rare_inc2_shared_total", "rare_inc2_max_with_single_partner"])
    for k, (r, s) in enumerate(zip(meta, per_rep)):
        w.writerow([r["repertoire_id"], s["n_rows"], int(n_single[k]),
                    f"{1 - n_single[k] / s['n_rows']:.6g}", int(n_ge5[k]), int(M2[k].sum()), int(M2[k].max())])

out = dict(n_files=NREP, total_rows=int(N), expected_total=EXPECTED_TOTAL,
           n_distinct_junction_aa=n_distinct, same_rep_hash_dups=dup_within,
           incidence_summary=inc_summary, incidence_hist_first30=[int(x) for x in inc_hist[:30]],
           max_incidence=int(len(inc_hist) - 1),
           wallclock_stream_s=T_PASS, wallclock_total_s=T_TOTAL, read_time_s=t_read,
           proc_time_s=t_proc, peak_rss_mb=rss_mb(),
           n_v_call=len(glob_v), n_j_call=len(glob_j), n_d_call=len(glob_d), n_vj_pairs=len(glob_vj),
           v_vocab=dict(glob_v), j_vocab=dict(glob_j), d_vocab=dict(glob_d),
           junction_chars=dict(glob_chars),
           templates_hist={str(k): v for k, v in sorted(tmpl_hist.items())},
           junction_len_hist={k: [int(x) for x in v] for k, v in lenhist.items()},
           headers_ok=all(s["header_ok"] for s in per_rep),
           all_junction_unique=all(s["junction_aa_unique"] for s in per_rep),
           n_bad_field_rows=sum(s["n_bad_field_rows"] for s in per_rep))
with open(os.path.join(RES, "c1_repertoire_pass.json"), "w") as fh:
    json.dump(out, fh, indent=1)
p("outputs written; final peak RSS", f"{rss_mb():.0f}MB", "total", f"{time.perf_counter()-T0:.1f}s")
