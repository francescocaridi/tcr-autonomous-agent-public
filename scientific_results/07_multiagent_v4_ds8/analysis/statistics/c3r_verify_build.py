"""C3r: brute-force (Python dict/string) verification of c3r_build.py on the 30-repertoire test build (kmin 3, kmarg 0).
Label-free. Recomputes the identical rarefaction, Hamming-1 masked families, occupancy, max member incidence, member
count, dominant member, within-repertoire O/E accumulators and PC2 target families, and compares."""
import csv
import json
import os
from collections import Counter, defaultdict

import numpy as np

DATA = "/workspace/data/ds8"
CACHE = "/workspace/work/statistics/c3r_cache"
SEED, LIMIT, KMIN = 20261205, 30, 3
summ = list(csv.DictReader(open("/workspace/results/statistics/c1_repertoire_summary.tsv"), delimiter="\t"))
T_tot = np.array([int(float(s["total_templates"])) for s in summ])
TSTAR = int(T_tot.min())
with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    files = [m["filename"] for m in csv.DictReader(fh)][:LIMIT]
reps, tpls = [], []
for i, f in enumerate(files):
    with open(os.path.join(DATA, f)) as fh:
        lines = fh.read().split("\n")[1:]
    while lines and lines[-1] == "":
        lines.pop()
    parts = [x.split("\t") for x in lines]
    tv = np.array([int(x[4]) for x in parts], np.int64)
    rng = np.random.default_rng([SEED + 3100, i])
    pi = TSTAR / T_tot[i]
    cr = tv if pi >= 1.0 else rng.binomial(tv, pi)
    reps.append([parts[k][0] for k in np.flatnonzero(cr >= 1)])
    tpls.append({parts[k][0]: int(cr[k]) for k in np.flatnonzero(cr >= 1)})
N = len(reps)
inc = Counter(s for r in reps for s in r)
fam_cnt = defaultdict(Counter)   # key -> Counter(rep -> members in rep)
fam_mem = defaultdict(set)
fam_tmax = defaultdict(int)      # (key, rep) -> max templates
for i, r in enumerate(reps):
    for s in r:
        L = len(s)
        for j in range(3, L - 3):
            k = s[:j] + "." + s[j + 1:]
            fam_cnt[k][i] += 1
            fam_mem[k].add(s)
            fam_tmax[(k, i)] = max(fam_tmax[(k, i)], tpls[i][s])
O = np.zeros(N)
E = np.zeros(N)
One = np.zeros(N)
Ene = np.zeros(N)
nb = np.zeros(N)
for i, r in enumerate(reps):
    hasnb = 0
    for s in r:
        L = len(s)
        any_nb = False
        for j in range(3, L - 3):
            k = s[:j] + "." + s[j + 1:]
            c = fam_cnt[k][i]
            C = sum(fam_cnt[k].values())
            w = c - 1
            b = (C - c) - (inc[s] - 1)
            O[i] += w
            E[i] += b
            if fam_tmax[(k, i)] < 3:
                One[i] += w
                Ene[i] += b
            any_nb |= c >= 2
        hasnb += any_nb
    nb[i] = hasnb / len(r)
z = np.load(os.path.join(CACHE, f"c3r_fam_limit{LIMIT}_k{KMIN}.npz"))
w = np.load(os.path.join(CACHE, f"c3r_rep_limit{LIMIT}_k{KMIN}.npz"))
print("n_rare equal:", [len(r) for r in reps] == w["n_rare"].tolist())
for nm, a, b in [("O", O, w["O"]), ("E_raw", E, w["E_raw"]), ("O_ne", One, w["O_ne"]), ("E_ne", Ene, w["E_ne"]),
                 ("nb_frac", nb, w["nb_frac"])]:
    print(f"{nm}: max abs diff {np.max(np.abs(a - b)):.3g} (max value {np.max(np.abs(a)):.3g})")
kept = {}
for k, cn in fam_cnt.items():
    occ = len(cn)
    if occ < KMIN or occ > N:
        continue
    mx = max(inc[s] for s in fam_mem[k])
    if mx <= 0.8 * occ:
        kept[k] = (occ, mx, len(fam_mem[k]))
motifs = [m.decode() for m in z["motif"]]
print("brute-force kept", len(kept), "| hashed", len(motifs), "| conv brute",
      sum(1 for v in kept.values() if v[1] <= 0.5 * v[0]), "| conv hashed", int(z["conv"].sum()))
starts = np.concatenate([[0], np.cumsum(z["occ"])[:-1]])
bad = missing = 0
for c in np.random.default_rng(1).choice(len(motifs), 3000, replace=False):
    mo = motifs[c]
    if mo not in kept:
        missing += 1
        continue
    occ, mx, nm = kept[mo]
    idx = set(z["idx"][starts[c]:starts[c] + z["occ"][c]].tolist())
    dom = z["dom"][c].decode()
    ok = (occ == z["occ"][c] and mx == z["maxinc"][c] and nm == z["nmem"][c] and idx == set(fam_cnt[mo])
          and dom in fam_mem[mo] and inc[dom] == mx and z["j"][c] == mo.index(".") and z["L"][c] == len(mo)
          and bool(z["conv"][c]) == (mx <= 0.5 * occ))
    bad += not ok
print("checked 3000 random hashed families: missing from brute force", missing, "mismatches", bad)
hm = set(motifs)
print("brute-force kept not in hashed:", sum(1 for k in kept if k not in hm))
pc2 = json.load(open(os.path.join(CACHE, f"c3r_pc2_limit{LIMIT}_k{KMIN}.json")))
T = "CAWSRDSGSGNTIYF"
ok2 = all(sorted(fam_cnt[T[:d['j']] + '.' + T[d['j'] + 1:]]) == d["reps"] for d in pc2)
print("PC2 target families match:", ok2, len(pc2))
