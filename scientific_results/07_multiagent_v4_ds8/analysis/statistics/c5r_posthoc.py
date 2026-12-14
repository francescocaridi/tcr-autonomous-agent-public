"""C5r POST HOC / descriptive follow-up (V4 DS8, D19). Not part of the frozen decision rules.
Part 1 (POST HOC, prompted by S2): share of the primary up-hit statistic contributed by the 128 batch-flagged
  repertoires vs the same share for null hit-sets (permutation replicates 1-20, permuted labels).
Part 2 (frozen plan section 5, 'if time permits'): V-call display by exact re-rarefaction scan (identical rng to
  c3r_build: default_rng([20261205+3100, i]), Binomial(c, T*/T_i)) for the top-10 primary up families, the 10 C5-2 S
  families, and 100 occupancy-matched random FAM_CONV families (baseline; rng SEED5+6100). Includes the D16 S2
  cross-tab for CSAS.LNEKLFF (V resolution x batch x label). Study group is not used.
Usage: python c5r_posthoc.py [--limit N]
"""
import csv
import json
import os
import re
import sys
import time
from collections import Counter

import numpy as np

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE3 = os.path.join(WORK, "c3r_cache")
OUT = os.path.join(WORK, "c5r_cache")
DATA = "/workspace/data/ds8"
SEED3, SEED5 = 20261205, 20261206
LIMIT = int(sys.argv[sys.argv.index("--limit") + 1]) if "--limit" in sys.argv else None
LOG = open(os.path.join(WORK, "c5r_posthoc.log" if LIMIT is None else f"c5r_posthoc_limit{LIMIT}.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


S = np.load(os.path.join(OUT, "c5r_screen_final.npz"))
fam = np.load(os.path.join(CACHE3, "c3r_fam_full.npz"))
occ_all = fam["occ"].astype(np.int64)
idx = fam["idx"]
motif, Lf, jf = fam["motif"], fam["L"], fam["j"]
starts = np.zeros(len(occ_all) + 1, np.int64)
np.cumsum(occ_all, out=starts[1:])
fbin_all = np.digitize(occ_all, [20, 50, 100, 300])
CI = S["conv_index"]
with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = list(csv.DictReader(fh))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
N = len(meta)
y = S["y"]
batch = np.array([float(s["frac_nonproductive_like"]) > 0.01 for s in summ])
Bk = np.load(os.path.join(WORK, "c5_cache_binburden.npy")).astype(np.float64)
w = Bk / Bk.sum(1, keepdims=True)
Yt = S["Yt_P"].astype(np.float64)  # (N, 2001): col 0 observed centred label, 1.. permuted
zP = S["z_P_adj"]
res = {}


def rmat(F):
    X = np.zeros((len(F), N))
    for r, f in enumerate(F):
        X[r, idx[starts[f]:starts[f + 1]].astype(np.int64)] = 1.0
    return X - occ_all[F][:, None] * w[fbin_all[F]]


# ---------------- Part 1: batch share ----------------
if LIMIT is None:
    H = CI[np.flatnonzero(zP >= 3.719)]
    Rh = rmat(H)
    tb = (Rh[:, batch] * Yt[batch, 0]).sum()
    tt = (Rh * Yt[:, 0]).sum()
    inf = Yt[:, 0] != 0
    nb_share = float((batch & inf).sum() / inf.sum())
    shares = []
    for b in range(1, 21):
        Fb = CI[S["nullhits_f"][S["nullhits_b"] == b]]
        Rb = rmat(Fb)
        shares.append(float((Rb[:, batch] * Yt[batch, b]).sum() / (Rb * Yt[:, b]).sum()))
    zS2 = S["z_S2_adj"][np.flatnonzero(zP >= 3.719)]
    res["batch_share"] = dict(n_hits=int(len(H)), share_obs=float(tb / tt), informative_share_batch=nb_share,
                              null_hitset_shares=dict(median=float(np.median(shares)), min=float(np.min(shares)),
                                                      max=float(np.max(shares))),
                              hits_zS2_ge_3719=int((zS2 >= 3.719).sum()), hits_median_zS2=float(np.median(zS2)),
                              hits_median_zP=float(np.median(zP[zP >= 3.719])))
    p(f"POST HOC batch share of primary up-hit statistic: {tb / tt:.3f} (batch-flagged share of informative "
      f"repertoires {nb_share:.3f}; null hit-sets b1-20 median {np.median(shares):.3f}, range "
      f"[{np.min(shares):.3f}, {np.max(shares):.3f}]); hits with z_S2 >= 3.719: {(zS2 >= 3.719).sum()}/{len(H)}; "
      f"median z_S2 {np.median(zS2):.2f} vs z_P {np.median(zP[zP >= 3.719]):.2f}")

# ---------------- Part 2: V display scan ----------------
top_up = [int(CI[q]) for q in np.argsort(-zP)[:10]]
zD = S["z_DQ8_adj"]
s_fams = [int(CI[q]) for q in np.argsort(-zD)[:10]]
rng = np.random.default_rng(SEED5 + 6100)
conv_occ = occ_all[CI]
base = []
for f in top_up:
    lo, hi = int(np.floor(occ_all[f] * 0.9)), int(np.ceil(occ_all[f] * 1.1))
    pool = CI[(conv_occ >= lo) & (conv_occ <= hi)]
    pool = pool[~np.isin(pool, top_up + s_fams)]
    base.extend(int(v) for v in rng.choice(pool, 10, replace=False))
FAMS = sorted(set(top_up + s_fams + base))
role = {f: [] for f in FAMS}
for f in top_up:
    role[f].append("top_up")
for f in s_fams:
    role[f].append("C52_S")
for f in base:
    role[f].append("baseline")
mot = {f: motif[f].decode() for f in FAMS}


def trie_regex(words):
    trie = {}
    for wd in words:
        node = trie
        for tok in re.findall(r"\[A-Z\]|[A-Z]", wd):
            node = node.setdefault(tok, {})
        node[""] = {}

    def build(node):
        alts = []
        end = "" in node
        for tok, ch in sorted((k, v) for k, v in node.items() if k != ""):
            alts.append(tok + build(ch))
        if not alts:
            return ""
        body = alts[0] if len(alts) == 1 and not end else "(?:" + "|".join(alts) + ")"
        return body + ("?" if end and alts else "")

    return build(trie)


pats = sorted({m.replace(".", "[A-Z]") for m in mot.values()})
rx = re.compile(b"^(" + trie_regex(pats).encode() + b")\t([^\t]*)\t", re.M)
pat_of = {f: re.compile(mot[f].replace(".", "[A-Z]").encode() + b"$") for f in FAMS}
by_len = {}
for f in FAMS:
    by_len.setdefault(int(Lf[f]), []).append(f)
T_tot = np.array([int(float(s["total_templates"])) for s in summ])
TSTAR = int(T_tot.min())
reps_of = {f: set() for f in FAMS}
mem_v = {f: Counter() for f in FAMS}
mem_seq = {f: Counter() for f in FAMS}
famlevel_rep = {f: Counter() for f in FAMS}  # per repertoire: rows with family-level-only V call
nrep = N if LIMIT is None else LIMIT


def fam_only(v):
    core = v[len("TCRBV"):] if v.startswith("TCRBV") else v
    return v.startswith("TCRBV") and not v.startswith("TCRBVA") and "-" not in core and "/" not in core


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
    rg = np.random.default_rng([SEED3 + 3100, i])
    pi = TSTAR / T_tot[i]
    cr = tv if pi >= 1.0 else rg.binomial(tv, pi)
    text = raw[h_end + 1:]
    for mt in rx.finditer(text):
        row = int(np.searchsorted(nl, mt.start(), side="left"))
        if cr[row] < 1:
            continue
        seq, vcall = mt.group(1), mt.group(2).decode()
        for f in by_len.get(len(seq), []):
            if pat_of[f].match(seq):
                reps_of[f].add(i)
                mem_v[f][vcall] += 1
                mem_seq[f][seq.decode()] += 1
                if fam_only(vcall):
                    famlevel_rep[f][i] += 1
    if (i + 1) % 100 == 0 or i + 1 == nrep:
        p(f"[{i+1}/{nrep}] {time.perf_counter()-T0:.0f}s")

rows, nmis = [], 0
for f in FAMS:
    cached = set(int(v) for v in idx[starts[f]:starts[f + 1]] if (LIMIT is None or v < LIMIT))
    ok = cached == reps_of[f]
    nmis += not ok
    tot = sum(mem_v[f].values())
    topv = mem_v[f].most_common(1)[0] if tot else ("", 0)
    ffo = sum(c for v, c in mem_v[f].items() if fam_only(v))
    rows.append(dict(fam_index=f, role=",".join(role[f]), motif=mot[f], occ=int(occ_all[f]), occ_match=ok,
                     member_rows=tot, top_v=topv[0], top_v_frac=(topv[1] / tot if tot else np.nan),
                     frac_rows_family_level_V=(ffo / tot if tot else np.nan), n_v_calls=len(mem_v[f]),
                     n_members=len(mem_seq[f]), top_v_calls=mem_v[f].most_common(4),
                     top_members=mem_seq[f].most_common(4), z_P_adj=float(zP[np.searchsorted(CI, f)]),
                     z_DQ8=float(zD[np.searchsorted(CI, f)])))
p(f"occupancy verification vs cache: {len(FAMS) - nmis}/{len(FAMS)} families match")
for grpn in ("top_up", "C52_S", "baseline"):
    rr = [r for r in rows if grpn in r["role"]]
    tvf = np.array([r["top_v_frac"] for r in rr])
    p(f"{grpn}: n {len(rr)}, median top-V fraction {np.nanmedian(tvf):.2f} (IQR {np.nanpercentile(tvf, 25):.2f}-"
      f"{np.nanpercentile(tvf, 75):.2f}); n with top-V fraction >= 0.9: {(tvf >= 0.9).sum()}; median frac rows "
      f"family-level V {np.nanmedian([r['frac_rows_family_level_V'] for r in rr]):.2f}")
    res[f"vdisplay_{grpn}"] = dict(n=len(rr), median_top_v_frac=float(np.nanmedian(tvf)),
                                  n_top_v_ge_0_9=int((tvf >= 0.9).sum()))
for r in rows:
    if "baseline" not in r["role"]:
        p(f"  {r['role']:7s} {r['motif']:18s} occ {r['occ']} zP {r['z_P_adj']:.2f} zDQ8 {r['z_DQ8']:.2f} top-V "
          f"{r['top_v']} {r['top_v_frac']:.2f} famlevelV {r['frac_rows_family_level_V']:.2f} V {r['top_v_calls'][:3]}")
# D16 S2: CSAS.LNEKLFF carriers by V-resolution x batch x label
tgt = [f for f in FAMS if mot[f] == "CSAS.LNEKLFF"]
if tgt:
    f = tgt[0]
    xt = Counter()
    for i in reps_of[f]:
        vres = "famlevelV_row" if famlevel_rep[f][i] > 0 else "geneV_rows_only"
        xt[(vres, "batch" if batch[i] else "nobatch", "T1D" if y[i] == 1 else "NEG")] += 1
    res["CSAS.LNEKLFF_crosstab"] = {"|".join(k): v for k, v in sorted(xt.items())}
    p(f"D16 S2 cross-tab CSAS.LNEKLFF carriers (V resolution of member rows: any family-level-only row vs gene-level; "
      f"batch flag; label): {res['CSAS.LNEKLFF_crosstab']}")
    p(f"  overall batch-flagged fraction: T1D {batch[y == 1].mean():.3f}, NEG {batch[y == 0].mean():.3f}")
if LIMIT is None:
    with open(os.path.join(RES, "c5_posthoc_vdisplay_batch.json"), "w") as fh:
        json.dump(dict(note="POST HOC / descriptive; not part of frozen decisions. V calls are display only "
                            "(families are V-agnostic).", summary=res, families=rows), fh, indent=1, default=str)
p(f"DONE c5r_posthoc {time.perf_counter()-T0:.0f}s")
