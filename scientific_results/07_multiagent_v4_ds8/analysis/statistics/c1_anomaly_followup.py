"""C1 anomaly follow-up (V4 DS8, delegation D2). Descriptive only.

(a) Extreme rare-sequence-sharing pairs: full junction_aa overlap, Jaccard, template profile of shared
    sequences, full 11-locus HLA identity, sex/age; comparison with 30 random pairs (seed 20261205).
(b) Bimodal frac_nonproductive_like: which criterion drives it, distribution by group, relation to
    other pipeline proxies.
Outputs: /workspace/work/statistics/c1_anomaly_followup.log, /workspace/results/statistics/c1_anomaly_followup.json
"""
import csv
import json
import os

import numpy as np
from scipy import stats

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
GROUPS = ["T1D", "CTRL", "FDR", "SDR"]
LOG = open(os.path.join(WORK, "c1_anomaly_followup.log"), "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = {r["repertoire_id"]: r for r in csv.DictReader(fh)}
ids = list(meta)
with open(os.path.join(RES, "c1_relatedness_top_pairs.tsv"), newline="") as fh:
    top = list(csv.DictReader(fh, delimiter="\t"))
with open(os.path.join(RES, "c1_repertoire_summary.tsv"), newline="") as fh:
    summ = list(csv.DictReader(fh, delimiter="\t"))


def load(rid):
    d = {}
    with open(os.path.join(DATA, rid + ".tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d[f[0]] = int(f[4])
    return d


def overlap(a, b):
    A, B = load(a), load(b)
    sh = A.keys() & B.keys()
    ta = np.array([A[s] for s in sh]) if sh else np.array([0])
    tb = np.array([B[s] for s in sh]) if sh else np.array([0])
    allA = np.array(list(A.values()))
    allB = np.array(list(B.values()))
    rho = stats.spearmanr(ta, tb)[0] if len(sh) > 2 else float("nan")
    return dict(nA=len(A), nB=len(B), shared=len(sh), jaccard=len(sh) / len(A.keys() | B.keys()),
                frac_A_shared=len(sh) / len(A), frac_B_shared=len(sh) / len(B),
                shared_tmplA_frac_eq1=float((ta == 1).mean()), shared_tmplB_frac_eq1=float((tb == 1).mean()),
                all_tmplA_frac_eq1=float((allA == 1).mean()), all_tmplB_frac_eq1=float((allB == 1).mean()),
                shared_templates_share_A=float(ta.sum() / allA.sum()),
                shared_templates_share_B=float(tb.sum() / allB.sum()),
                spearman_templates_shared=rho)


out = {"extreme_pairs": [], "random_pairs": []}
p("(a) Extreme rare-sharing pairs (top 6 by O/E)")
for r in top[:6]:
    a, b = r["rep_i"], r["rep_j"]
    ma, mb = meta[a], meta[b]
    hla_same = {L: (sorted(ma[L].split(";")) == sorted(mb[L].split(";"))) for L in LOCI}
    o = overlap(a, b)
    o.update(pair=r["pair_groups_DESCRIPTIVE"], O_over_E=float(r["O_over_E"]), sexes=f"{ma['sex']}/{mb['sex']}",
             ages=f"{float(ma['age']):.1f}/{float(mb['age']):.1f}",
             n_loci_identical_of_11=sum(hla_same.values()), hla_identical_loci=[L for L in LOCI if hla_same[L]])
    out["extreme_pairs"].append(o)
    p(f"  {o['pair']:8s} O/E={o['O_over_E']:.1f} sexes={o['sexes']} ages={o['ages']} "
      f"HLA identical loci {o['n_loci_identical_of_11']}/11 | nA={o['nA']} nB={o['nB']} shared={o['shared']} "
      f"jaccard={o['jaccard']:.4f} fracA={o['frac_A_shared']:.4f} fracB={o['frac_B_shared']:.4f} "
      f"templ-share A/B={o['shared_templates_share_A']:.3f}/{o['shared_templates_share_B']:.3f} "
      f"shared frac tmpl==1 A/B={o['shared_tmplA_frac_eq1']:.2f}/{o['shared_tmplB_frac_eq1']:.2f} "
      f"(all {o['all_tmplA_frac_eq1']:.2f}/{o['all_tmplB_frac_eq1']:.2f}) rho_tmpl={o['spearman_templates_shared']:.2f}")

rng = np.random.default_rng(20261205)
p("random pairs (30):")
ov = []
for _ in range(30):
    i, j = rng.choice(len(ids), 2, replace=False)
    o = overlap(ids[i], ids[j])
    ov.append(o)
for k in ["shared", "jaccard", "frac_A_shared", "shared_templates_share_A", "shared_tmplA_frac_eq1",
          "spearman_templates_shared"]:
    v = np.array([o[k] for o in ov])
    p(f"  {k}: median {np.median(v):.4g} [min {v.min():.4g}, max {v.max():.4g}]")
    out["random_pairs"].append({"metric": k, "median": float(np.median(v)), "min": float(v.min()),
                                "max": float(v.max())})

# (b) nonproductive-like bimodality
p("\n(b) frac_nonproductive_like components")
grp = np.array([s["study_group_DESCRIPTIVE_ONLY_NOT_A_FEATURE"] for s in summ])
npl = np.array([float(s["frac_nonproductive_like"]) for s in summ])
nC = np.array([float(s["frac_junction_not_start_C"]) for s in summ])
nFW = np.array([float(s["frac_junction_not_end_FW"]) for s in summ])
nstd = np.array([float(s["frac_junction_nonstd_char"]) for s in summ])
age = np.array([float(s["age"]) for s in summ])
nrows = np.array([float(s["n_rows"]) for s in summ])
mt = np.array([float(s["mean_templates"]) for s in summ])
hi = npl > 0.01
p(f"  repertoires with frac_nonproductive_like > 0.01: {int(hi.sum())}; by group "
  + str({g: f"{int((hi & (grp == g)).sum())}/{int((grp == g).sum())}" for g in GROUPS}))
p(f"  in high cluster: median not_start_C {np.median(nC[hi]):.4f}, not_end_FW {np.median(nFW[hi]):.4f}; "
  f"low cluster: {np.median(nC[~hi]):.4f}, {np.median(nFW[~hi]):.4f}; any non-standard chars max {nstd.max()}")
p(f"  high vs low cluster: median age {np.median(age[hi]):.1f} vs {np.median(age[~hi]):.1f}; "
  f"median n_rows {np.median(nrows[hi]):.0f} vs {np.median(nrows[~hi]):.0f}; "
  f"median mean_templates {np.median(mt[hi]):.3f} vs {np.median(mt[~hi]):.3f}")
lab = grp == "T1D"
p(f"  T1D fraction: high cluster {lab[hi].mean():.3f} vs low {lab[~hi].mean():.3f} (overall {lab.mean():.3f})")
out["nonprod_cluster"] = dict(n_high=int(hi.sum()),
                              by_group={g: int((hi & (grp == g)).sum()) for g in GROUPS},
                              t1d_frac_high=float(lab[hi].mean()), t1d_frac_low=float(lab[~hi].mean()),
                              median_notC_high=float(np.median(nC[hi])), median_notFW_high=float(np.median(nFW[hi])),
                              median_notC_low=float(np.median(nC[~hi])), median_notFW_low=float(np.median(nFW[~hi])))
with open(os.path.join(RES, "c1_anomaly_followup.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
p("done")
