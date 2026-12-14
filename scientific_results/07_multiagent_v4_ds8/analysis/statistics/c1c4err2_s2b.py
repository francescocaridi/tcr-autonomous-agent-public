"""S2 follow-up display (D20, post hoc, descriptive): V-resolution status x label among CSAS.LNEKLFF carriers, and
retention of unrarefied carriers under the cycle-3 rarefaction by label (depth context). Reads c1c4err2_s2.json and
c1_repertoire_summary.tsv. No test of record; label used for display only. Log: c1c4err2_s2b.log."""
import csv
import json
import os

import numpy as np
from scipy import stats

RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
LOGF = open(os.path.join(WORK, "c1c4err2_s2b.log"), "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOGF.write(s + "\n")


J = json.load(open(os.path.join(RES, "c1c4err2_s2.json")))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
meta = list(csv.DictReader(open("/workspace/data/ds8/metadata.csv", newline="")))
y = np.array([m["label_positive"] == "True" for m in meta]).astype(int)
T = np.array([float(s["total_templates"]) for s in summ])
pi = np.minimum(J["TSTAR"] / T, 1.0)
out = {}
for mode in ("rarefied_S4", "unrarefied"):
    car = J[mode]["carriers"]
    tab = {}
    for c in car:
        st = c["status"] if c["status"] in ("family_only", "gene_only") else "mixed/other"
        tab[(st, c["y"])] = tab.get((st, c["y"]), 0) + 1
    g1, f1 = tab.get(("gene_only", 1), 0), tab.get(("family_only", 1), 0)
    g0, f0 = tab.get(("gene_only", 0), 0), tab.get(("family_only", 0), 0)
    fe = stats.fisher_exact([[g1, f1], [g0, f0]])
    out[mode] = dict(T1D_gene_only=g1, T1D_family_only=f1, NEG_gene_only=g0, NEG_family_only=f0,
                     mixed_other={f"{k[0]}|{k[1]}": v for k, v in tab.items() if k[0] == "mixed/other"},
                     fisher_OR=float(fe[0]), fisher_p=float(fe[1]),
                     carriage_gene_only=f"T1D {g1}/298 vs NEG {g0}/610",
                     carriage_family_only=f"T1D {f1}/298 vs NEG {f0}/610")
    p(f"[{mode}] carriers gene-only T1D {g1} NEG {g0}; family-only T1D {f1} NEG {f0}; mixed/other "
      f"{out[mode]['mixed_other']}; Fisher (gene vs family x label) OR {fe[0]:.2f} p {fe[1]:.3g}")
u = {c["i"] for c in J["unrarefied"]["carriers"]}
r = {c["i"] for c in J["rarefied_S4"]["carriers"]}
for lab, nm in ((1, "T1D"), (0, "NEG")):
    uu = [i for i in u if y[i] == lab]
    kept = [i for i in uu if i in r]
    out[f"retention_{nm}"] = dict(unrarefied=len(uu), retained=len(kept),
                                  median_pi_unrarefied_carriers=float(np.median(pi[uu])),
                                  median_pi_label=float(np.median(pi[y == lab])),
                                  median_total_templates_label=float(np.median(T[y == lab])))
    p(f"{nm}: unrarefied carriers {len(uu)}, retained after rarefaction {len(kept)}; median retention probability pi "
      f"among these carriers {np.median(pi[uu]):.3f}; label median pi {np.median(pi[y == lab]):.3f}; label median total "
      f"templates {np.median(T[y == lab]):.0f}")
json.dump(out, open(os.path.join(RES, "c1c4err2_s2b.json"), "w"), indent=1)
p("DONE")
