"""C3s S4: characterisation of top families (frozen plan section 6, S4) (V4 DS8, D13).
Family set (fixed before inspection of members): top 10 up and top 10 dn FAM_CONV families by z_M and by z_C (no
H1-M / H1-C family is FWER-significant, so all are EXPLORATORY), plus the 13 PC1 (DQB1*06:02) FWER-significant FAM_CONV
families (positive-control characterisation).
Members are re-derived by an exact re-rarefaction scan of the original TSVs (identical rng: default_rng([SEED+3100, i]),
Binomial(c, T*/T_i) as in c3r_build.py), matching the family motif (L, wildcard position j) on junction_aa. This also
independently verifies the cached occupancy lists (idx) of these families on the full data.
Per-study-group occupancy is a DISPLAY only (study_group_description is never a feature or outcome).
V calls of member rows are a descriptive display (the families are V-agnostic).
Usage: python c3s_s4.py [--limit N]
"""
import csv
import json
import os
import re
import sys
from collections import Counter, defaultdict

import numpy as np

from c3s_common import RES, SEED, Logger, load_fam, load_screen, read_meta

LIMIT = int(sys.argv[sys.argv.index("--limit") + 1]) if "--limit" in sys.argv else None
L = Logger("c3s_s4.log" if LIMIT is None else f"c3s_s4_limit{LIMIT}.log")
DATA = "/workspace/data/ds8"
S = load_screen()
y = S["y"]
fam = load_fam(("occ", "conv", "idx", "maxinc", "nmem", "L", "j", "motif", "dom"))
conv = fam["conv"]
z = {a: S["z_" + a] for a in ("M", "C", "PC")}
h1 = json.load(open(os.path.join(RES, "c3_h1_readouts.json")))
meta = read_meta()
N = len(meta)
grp = np.array([m["study_group_description"] for m in meta])  # DISPLAY only

ci = np.flatnonzero(conv)
lists = defaultdict(list)
for a in ("M", "C"):
    o = np.argsort(z[a][ci])
    for d, s in (("up", o[::-1][:10]), ("dn", o[:10])):
        for rk, q in enumerate(s):
            lists[int(ci[q])].append(f"{a}_{d}#{rk+1}")
fw_pc = []
with open(os.path.join(RES, "c3_fwer_families.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["analysis"] == "PC_conv_B200":
            fw_pc.append(int(r["fam_index"]))
for f in fw_pc:
    lists[f].append("PC1_FWER")
FAMS = sorted(lists)
L(f"families to characterise: {len(FAMS)} (top lists {sum(1 for f in FAMS if any(not t.startswith('PC1') for t in lists[f]))}, "
  f"PC1 FWER {len(fw_pc)})")
motif = {f: fam["motif"][f].decode() for f in FAMS}
pat_of = {}
alts = []
for f in FAMS:
    p_ = motif[f].replace(".", "[A-Z]")
    alts.append(p_)
    pat_of[f] = re.compile(p_.encode() + b"$")
rx = re.compile(b"^(" + b"|".join(sorted({a.encode() for a in alts})) + b")\t([^\t]*)\t", re.M)

summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
T_tot = np.array([int(float(s["total_templates"])) for s in summ])
TSTAR = int(T_tot.min())
reps_of = {f: set() for f in FAMS}
mem_inc = {f: Counter() for f in FAMS}
mem_v = {f: Counter() for f in FAMS}
nrep = N if LIMIT is None else LIMIT
for i in range(nrep):
    raw = open(os.path.join(DATA, meta[i]["filename"]), "rb").read()
    data = np.frombuffer(raw, np.uint8)
    h_end = int(np.argmax(data == 10))
    body = data[h_end + 1:]
    if body.shape[0] and body[-1] != 10:
        body = np.concatenate([body, np.array([10], np.uint8)])
    nl = np.flatnonzero(body == 10)
    tabs = np.flatnonzero(body == 9).reshape(-1, 4)
    n = nl.shape[0]
    assert tabs.shape[0] == n == int(summ[i]["n_rows"])
    st = tabs[:, 3] + 1
    nd = nl - st
    tv = np.zeros(n, np.int64)
    for d in range(int(nd.max())):
        mk = nd > d
        tv[mk] = tv[mk] * 10 + (body[st[mk] + d].astype(np.int64) - 48)
    assert int(tv.sum()) == T_tot[i]
    rng = np.random.default_rng([SEED + 3100, i])
    pi = TSTAR / T_tot[i]
    cr = tv if pi >= 1.0 else rng.binomial(tv, pi)
    text = raw[h_end + 1:]
    for mt in rx.finditer(text):
        row = int(np.searchsorted(nl, mt.start(), side="left"))
        if cr[row] < 1:
            continue
        seq, vcall = mt.group(1), mt.group(2).decode()
        for f in FAMS:
            if len(seq) == fam["L"][f] and pat_of[f].match(seq):
                if i not in reps_of[f]:
                    reps_of[f].add(i)
                mem_inc[f][seq.decode()] += 1
                mem_v[f][vcall] += 1
    if (i + 1) % 100 == 0:
        L(f"[{i+1}/{nrep}] {L.el():.0f}s")
L(f"scan done {L.el():.0f}s")

rows = []
nmis = 0
for f in FAMS:
    st0, st1 = fam["starts"][f], fam["starts"][f + 1]
    cached = set(int(v) for v in fam["idx"][st0:st1] if (LIMIT is None or v < LIMIT))
    ok = cached == reps_of[f]
    nmis += not ok
    pres = np.zeros(N, bool)
    pres[list(reps_of[f])] = True
    mems = mem_inc[f].most_common()
    rec = dict(fam_index=f, lists=lists[f], L=int(fam["L"][f]), j=int(fam["j"][f]), motif=motif[f],
               dominant_member_cache=fam["dom"][f].decode(), occ_cache=int(fam["occ"][f]), occ_scan=len(reps_of[f]),
               occ_match=ok, max_member_incidence=int(fam["maxinc"][f]), n_mem_cache=int(fam["nmem"][f]),
               n_mem_scan=len(mems), members_scan_incidence=mems[:25], top_v_calls_DISPLAY=mem_v[f].most_common(4),
               z_M=float(z["M"][f]), z_C=float(z["C"][f]), z_PC=float(z["PC"][f]),
               padj_M=float(np.nan), padj_C=float(np.nan),
               occ_by_group_DISPLAY={g: f"{int((pres & (grp == g)).sum())}/{int((grp == g).sum())}"
                                     for g in sorted(set(grp))},
               frac_pos=float(pres[y == 1].mean()), frac_neg=float(pres[y == 0].mean()))
    rows.append(rec)
L(f"occupancy/repertoire-set verification vs cache: {len(FAMS) - nmis}/{len(FAMS)} families match")

# overlap among characterised families (shared repertoires, shared members)
over = []
for a_ in range(len(FAMS)):
    for b_ in range(a_ + 1, len(FAMS)):
        fa, fb = FAMS[a_], FAMS[b_]
        ra, rb = reps_of[fa], reps_of[fb]
        if not ra or not rb:
            continue
        jac = len(ra & rb) / len(ra | rb)
        shm = set(mem_inc[fa]) & set(mem_inc[fb])
        if jac >= 0.3 or shm:
            over.append(dict(a=fa, b=fb, a_motif=motif[fa], b_motif=motif[fb], jaccard=round(jac, 3),
                             shared_members=sorted(shm)[:5]))
# FAM_CONV length / occupancy reference distribution
occ_c = fam["occ"][conv]
L_c = fam["L"][conv]
ref = dict(occ_quantiles={q: float(np.percentile(occ_c, q)) for q in (10, 25, 50, 75, 90, 99)},
           L_distribution={int(l_): float((L_c == l_).mean()) for l_ in np.unique(L_c)},
           median_nmem=float(np.median(fam["nmem"][conv])))
for grpname, sel_ in (("top_M_up", "M_up"), ("top_M_dn", "M_dn"), ("top_C_up", "C_up"), ("top_C_dn", "C_dn"),
                      ("PC1_FWER", "PC1_FWER")):
    fs = [r for r in rows if any(t.startswith(sel_) for t in r["lists"])]
    ref[grpname] = dict(n=len(fs), median_occ=float(np.median([r["occ_cache"] for r in fs])),
                        median_L=float(np.median([r["L"] for r in fs])),
                        median_nmem=float(np.median([r["n_mem_cache"] for r in fs])),
                        occ_percentile_in_FAM_CONV=float(np.median([(occ_c < r["occ_cache"]).mean() * 100 for r in fs])))
    L(f"{grpname}: {ref[grpname]}")
L(f"FAM_CONV reference: occ quantiles {ref['occ_quantiles']} median n_mem {ref['median_nmem']}")
for r in rows:
    L(f"{r['lists']} {r['motif']} L{r['L']} occ {r['occ_cache']}/{r['occ_scan']} match {r['occ_match']} n_mem "
      f"{r['n_mem_cache']}/{r['n_mem_scan']} zM {r['z_M']:.2f} zC {r['z_C']:.2f} zPC {r['z_PC']:.2f} groups "
      f"{r['occ_by_group_DISPLAY']} V {r['top_v_calls_DISPLAY'][:2]} members {r['members_scan_incidence'][:4]}")
L(f"overlapping pairs (Jaccard >= 0.3 or shared members): {len(over)}")
for o_ in over:
    L("  overlap", o_)
if LIMIT is None:
    with open(os.path.join(RES, "c3_s4_families_EXPLORATORY.json"), "w") as fh:
        json.dump(dict(families=rows, overlaps=over, reference=ref,
                       note="EXPLORATORY: no H1-M/H1-C family is FWER-significant; PC1 families are HLA positive "
                            "controls. occ_by_group is DISPLAY only."), fh, indent=1)
L(f"DONE c3s_s4 {L.el():.0f}s")
