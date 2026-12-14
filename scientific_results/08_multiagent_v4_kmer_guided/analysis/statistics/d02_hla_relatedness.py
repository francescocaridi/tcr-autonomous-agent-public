#!/usr/bin/env python
"""
D02 HLA-based relatedness proxy (no TCR features, no prediction).
Score for each pair of repertoires with >=6 of 8 classical loci fully typed in both:
  - incompatible if any compared locus shares no allele (IBS0) -> score = -inf (not parent-offspring compatible)
  - else score = sum over compared loci of -log(freq) of the rarest shared allele (allele freq estimated from
    all typed alleles in the cohort at that locus).
Empirical null: CTRL-CTRL pairs (presumed unrelated by design; assumption, not verified).
Reports, per group-pair type, the fraction of pairs exceeding the CTRL-CTRL 99.9th / 99th percentile.
Writes candidate relatedness clusters (connected components) for use as GROUPING in sensitivity CV:
  /workspace/work/statistics/d02_relatedness_groups.tsv  (row, repertoire_id, grp_identical, grp_score999)
No randomness.
"""
import os, csv, json, datetime, time
from collections import Counter
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    M = list(csv.DictReader(fh))
N = len(M)
grp = np.array([m["study_group_description"] for m in M])
age = np.array([float(m["age"]) for m in M])
CLASSICAL = ["A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1"]
iu = np.triu_indices(N, 1)
P = len(iu[0])
ncmp = np.zeros(P, dtype=np.int16); incompatible = np.zeros(P, bool); score = np.zeros(P); ibs2 = np.zeros(P, dtype=np.int16)
for L in CLASSICAL:
    a = np.full((N, 2), -1, dtype=np.int64)
    vocab = {}
    for r, m in enumerate(M):
        t = m[L].split(";") if m[L] else []
        if len(t) == 2 and "NA" not in t and "" not in t:
            a[r] = [vocab.setdefault(t[0], len(vocab)), vocab.setdefault(t[1], len(vocab))]
    ok = a[:, 0] >= 0
    cnt = np.bincount(a[ok].ravel(), minlength=len(vocab)).astype(float)
    w = -np.log(cnt / cnt.sum())
    a1i, a2i = a[iu[0], 0], a[iu[0], 1]
    b1, b2 = a[iu[1], 0], a[iu[1], 1]
    valid = ok[iu[0]] & ok[iu[1]]
    # shared alleles: candidate allele values from i that occur in j
    s1 = (a1i == b1) | (a1i == b2)
    s2 = (a2i == b1) | (a2i == b2)
    wa1 = np.where(s1 & valid, w[np.maximum(a1i, 0)], -np.inf)
    wa2 = np.where(s2 & valid, w[np.maximum(a2i, 0)], -np.inf)
    best = np.maximum(wa1, wa2)
    shared_any = valid & (s1 | s2)
    i2 = valid & (((a1i == b1) & (a2i == b2)) | ((a1i == b2) & (a2i == b1)))
    ncmp += valid
    incompatible |= valid & ~shared_any
    score += np.where(shared_any, best, 0.0)
    ibs2 += i2
enough = ncmp >= 6
sc = np.where(enough & ~incompatible, score, -np.inf)
pt = np.array(["-".join(sorted(x)) for x in zip(grp[iu[0]], grp[iu[1]])])
null = sc[(pt == "CTRL-CTRL") & enough]
null_fin = null[np.isfinite(null)]
thr999 = float(np.quantile(np.where(np.isfinite(null), null, -1e9), 0.999))
thr99 = float(np.quantile(np.where(np.isfinite(null), null, -1e9), 0.99))
out = {"start": start, "thr_ctrlctrl_q999": thr999, "thr_ctrlctrl_q99": thr99,
       "n_ctrlctrl_evaluable": int(len(null)), "n_ctrlctrl_compatible": int(len(null_fin))}
tab = {}
for t in sorted(set(pt)):
    s = (pt == t) & enough
    n_ev = int(s.sum())
    e999 = int((sc[s] > thr999).sum()); e99 = int((sc[s] > thr99).sum())
    tab[t] = dict(n_evaluable=n_ev, n_gt_q999=e999, frac_gt_q999=e999 / max(n_ev, 1), expected_null_999=0.001 * n_ev,
                  n_gt_q99=e99, frac_gt_q99=e99 / max(n_ev, 1), expected_null_99=0.01 * n_ev)
out["by_grouppair"] = tab
# score scale reference
out["score_quantiles_all_compatible_[50,90,99,99.9,max]"] = np.quantile(sc[np.isfinite(sc)], [0.5, 0.9, 0.99, 0.999, 1.0]).tolist()
# clusters
def comps(edge_mask):
    e = np.nonzero(edge_mask)[0]
    A = coo_matrix((np.ones(len(e)), (iu[0][e], iu[1][e])), shape=(N, N))
    nc, lab = connected_components(A, directed=False)
    sizes = Counter(Counter(lab).values())
    return lab, dict(sorted(sizes.items()))
ident = enough & (ibs2 == ncmp)
lab_id, sz_id = comps(ident)
lab_sc, sz_sc = comps(sc > thr999)
out["component_size_distribution_hla_identical"] = sz_id
out["component_size_distribution_score_gt_q999"] = sz_sc
out["n_edges_score_gt_q999"] = int((sc > thr999).sum())
# composition of multi-member components (score graph)
comp_comp = Counter()
for c in set(lab_sc):
    mem = np.nonzero(lab_sc == c)[0]
    if len(mem) > 1:
        comp_comp["+".join(sorted(grp[mem]))] += 1
out["score_graph_multimember_component_compositions"] = dict(comp_comp.most_common(30))
# age difference among high-score cross pairs T1D-FDR (sibling ~ small diff; parent ~ 20-35y)
s = (pt == "FDR-T1D") & (sc > thr999)
out["T1D_FDR_highscore_pairs_absagediff_quantiles_[10,25,50,75,90]"] = np.percentile(np.abs(age[iu[0][s]] - age[iu[1][s]]), [10, 25, 50, 75, 90]).tolist() if s.any() else None
s0 = (pt == "FDR-T1D") & enough
out["T1D_FDR_allpairs_absagediff_quantiles_[10,25,50,75,90]"] = np.percentile(np.abs(age[iu[0][s0]] - age[iu[1][s0]]), [10, 25, 50, 75, 90]).tolist()
with open("/workspace/work/statistics/d02_relatedness_groups.tsv", "w") as fh:
    fh.write("row\trepertoire_id\tgroup_hla_identical_component\tgroup_hla_score_q999_component\n")
    for r in range(N):
        fh.write(f"{r}\t{M[r]['repertoire_id']}\t{lab_id[r]}\t{lab_sc[r]}\n")
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds"] = time.time() - T0
with open(os.path.join(RES, "D02_hla_relatedness_proxy.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
