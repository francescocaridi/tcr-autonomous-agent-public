"""C3: brute-force verification of c3_build.py on the 40-repertoire test build (rep tag 9). Label-free.
Recomputes the identical subsample, builds wildcard families with Python dicts on strings, and compares
family counts, occupancy, max member incidence, member count, dominant string and within-repertoire neighbour
fractions with the hashed implementation."""
import csv
import os
from collections import Counter, defaultdict

import numpy as np

DATA = "/workspace/data/ds8"
CACHE = "/workspace/work/statistics/c3_cache"
REP, LIMIT = 9, 40
THIN_SEED = 20261205 + 300 + REP
with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = [m["filename"] for m in csv.DictReader(fh)][:LIMIT]
summ = list(csv.DictReader(open("/workspace/results/statistics/c1_repertoire_summary.tsv"), delimiter="\t"))
NMIN = min(int(s["n_rows"]) for s in summ)
reps = []
for i, f in enumerate(meta):
    with open(os.path.join(DATA, f)) as fh:
        lines = fh.read().split("\n")[1:]
    while lines and lines[-1] == "":
        lines.pop()
    junc = [x.partition("\t")[0] for x in lines]
    sel = np.sort(np.random.default_rng([THIN_SEED, i]).choice(len(junc), NMIN, replace=False))
    reps.append([junc[k] for k in sel])
inc = Counter(s for r in reps for s in r)
fam_reps = defaultdict(set)
fam_mem = defaultdict(set)
nb = []
for i, r in enumerate(reps):
    local = defaultdict(list)
    for s in r:
        L = len(s)
        for j in range(3, L - 3):
            k = s[:j] + "." + s[j + 1:]
            fam_reps[k].add(i)
            fam_mem[k].add(s)
            local[k].append(s)
    hasnb = set()
    for k, v in local.items():
        if len(v) >= 2:
            hasnb.update(v)
    nb.append(len(hasnb) / NMIN)
# apply same filter as test build: occ>=3, g>=1, maxinc/occ<=1.0
kept = {}
for k, rs in fam_reps.items():
    occ = len(rs)
    if occ < 3:
        continue
    mx = max(inc[s] for s in fam_mem[k])
    if occ - mx >= 1:
        kept[k] = (occ, mx, len(fam_mem[k]))
z = np.load(os.path.join(CACHE, "c3_RF_rep9.npz"))
w = np.load(os.path.join(CACHE, "c3_withinrep_rep9.npz"))
print("brute-force kept families", len(kept), "| hashed", len(z["col_count"]))
motifs = [m.decode() for m in z["motif"]]
starts = np.concatenate([[0], np.cumsum(z["col_count"])[:-1]])
rng = np.random.default_rng(1)
bad = 0
missing = 0
for c in rng.choice(len(motifs), 2000, replace=False):
    mo = motifs[c]
    if mo not in kept:
        missing += 1
        continue
    occ, mx, nm = kept[mo]
    idx = set(z["idx"][starts[c]:starts[c] + z["col_count"][c]].tolist())
    dom = z["dom"][c].decode()
    ok = (occ == z["col_count"][c] and mx == z["maxinc"][c] and nm == z["nmem"][c] and idx == fam_reps[mo]
          and dom in fam_mem[mo] and inc[dom] == mx and z["j"][c] == mo.index(".") and z["L"][c] == len(mo))
    bad += not ok
print("checked 2000 random hashed families: missing from brute force", missing, "mismatches", bad)
hm = set(motifs)
print("brute-force kept not in hashed:", sum(1 for k in kept if k not in hm))
print("within-rep nb_frac max abs diff:", float(np.max(np.abs(np.array(nb) - w["nb_frac"]))))
# exact incidence >= 5 count
print("exact inc>=5 brute", sum(1 for v in inc.values() if v >= 5))
