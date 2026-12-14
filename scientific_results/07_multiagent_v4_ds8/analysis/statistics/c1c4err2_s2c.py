"""S2 follow-up (D20, post hoc, descriptive): template counts of CSAS.LNEKLFF member rows by V-resolution status and
label (display), and their retention under the cycle-3 rarefaction. Same exact scan/rarefaction rules as
c1c4err2_s2.py / c3s_s4.py. Templates are NOT interpreted as biological abundance; they matter here because the
cycle-3 rarefaction converts them into detection probability. Output c1c4err2_s2c.json; log c1c4err2_s2c.log."""
import csv
import json
import os
import re
import time

import numpy as np
from scipy import stats

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
SEED = 20261205
LOGF = open(os.path.join(WORK, "c1c4err2_s2c.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGF.write(s + "\n")
    LOGF.flush()


meta = list(csv.DictReader(open(os.path.join(DATA, "metadata.csv"), newline="")))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
N = len(meta)
y = np.array([m["label_positive"] == "True" for m in meta]).astype(int)
batch = np.array([float(s["frac_nonproductive_like"]) > 0.01 for s in summ])
T_tot = np.array([int(float(s["total_templates"])) for s in summ])
TSTAR = int(T_tot.min())
rx = re.compile(rb"^(CSAS[A-Z]LNEKLFF)\t([^\t]*)\t", re.M)
hits = []
for i in range(N):
    raw = open(os.path.join(DATA, meta[i]["filename"]), "rb").read()
    if rx.search(raw, raw.index(b"\n") + 1) is None:
        # no motif row in this file: the rarefaction draw for this repertoire is irrelevant to the family
        continue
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
        hits.append(dict(i=i, seq=mt.group(1).decode(), v=mt.group(2).decode(), t=int(tv[row]), r=int(cr[row]),
                         pi=float(min(pi, 1.0)), y=int(y[i]), batch=bool(batch[i])))
p(f"scan done {time.perf_counter()-T0:.0f}s; member rows {len(hits)}; rarefied-retained {sum(h['r'] >= 1 for h in hits)}")
out = dict(hits=hits)


def summ_t(hs):
    t = np.array([h["t"] for h in hs]) if hs else np.zeros(0)
    if len(t) == 0:
        return dict(n=0)
    return dict(n=int(len(t)), median=float(np.median(t)), mean=float(t.mean()), frac_t1=float((t == 1).mean()),
                retained=int(sum(h["r"] >= 1 for h in hs)),
                expected_retained=float(sum(1 - (1 - h["pi"]) ** h["t"] for h in hs)),
                expected_retained_if_t1=float(sum(h["pi"] for h in hs)))


tabs_ = {}
for vs, vf in (("TCRBV20", lambda v: v == "TCRBV20"), ("TCRBV20-01", lambda v: v == "TCRBV20-01"),
               ("all", lambda v: True)):
    for lab, nm in ((1, "T1D"), (0, "NEG"), (None, "all")):
        hs = [h for h in hits if vf(h["v"]) and (lab is None or h["y"] == lab)]
        tabs_[f"{vs}|{nm}"] = summ_t(hs)
        s = tabs_[f"{vs}|{nm}"]
        if s["n"]:
            p(f"  V={vs:10s} {nm:3s}: rows {s['n']:2d} templates median {s['median']:.0f} mean {s['mean']:.1f} "
              f"frac t=1 {s['frac_t1']:.2f} | retained {s['retained']} (expected {s['expected_retained']:.1f}; "
              f"expected if all t=1 {s['expected_retained_if_t1']:.1f})")
out["tables"] = tabs_
tg = np.array([h["t"] for h in hits if h["v"] == "TCRBV20-01"])
tf = np.array([h["t"] for h in hits if h["v"] == "TCRBV20"])
out["MWU_templates_gene_vs_family"] = float(stats.mannwhitneyu(tg, tf).pvalue)
t1 = np.array([h["t"] for h in hits if h["y"] == 1])
t0 = np.array([h["t"] for h in hits if h["y"] == 0])
out["MWU_templates_T1D_vs_NEG"] = float(stats.mannwhitneyu(t1, t0).pvalue)
p(f"  MWU templates gene-level vs family-level rows p {out['MWU_templates_gene_vs_family']:.3g}; T1D vs NEG rows p "
  f"{out['MWU_templates_T1D_vs_NEG']:.3g} (display, post hoc)")
# draw-averaged expected rarefied carriage (label display): P(repertoire retained) = 1 - prod_rows (1-pi)^t
exp_car = {}
for lab, nm in ((1, "T1D"), (0, "NEG")):
    reps = sorted({h["i"] for h in hits if h["y"] == lab})
    e = sum(1 - np.prod([(1 - h["pi"]) ** h["t"] for h in hits if h["i"] == i]) for i in reps)
    exp_car[nm] = dict(unrarefied_carriers=len(reps), expected_rarefied_carriers=float(e),
                       observed_rarefied_carriers=len({h["i"] for h in hits if h["y"] == lab and h["r"] >= 1}))
out["expected_rarefied_carriage"] = exp_car
p(f"  draw-averaged expected rarefied carriers: {exp_car}")
json.dump(out, open(os.path.join(RES, "c1c4err2_s2c.json"), "w"), indent=1)
p(f"DONE {time.perf_counter()-T0:.0f}s")
