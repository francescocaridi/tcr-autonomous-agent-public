#!/usr/bin/env python
"""
D02 repertoire-audit summary.
 - Label-free QC summaries across all repertoires.
 - TECHNICAL covariates (depth, QC rates, call resolution) by study group (descriptive; NO sequence-feature-label tests:
   CDR3 length, V/J usage and k-mers are deliberately NOT compared across labels here).
 - V/J call vocabulary.
 - Label-free pairwise junction overlap from the 1/32 hash sketch (duplicate-donor / sample-identity audit).
 - HLA-genotype relatedness proxy (pairwise allele sharing).
 - Representation sanity checks and sizes.
Seed 20261210 for bootstraps.
"""
import os, csv, json, datetime, time
from collections import Counter
import numpy as np
from scipy import stats, sparse
from sklearn.metrics import roc_auc_score

SEED = 20261210
REPR = "/workspace/work/statistics/d02_repr"
RES = "/workspace/results/statistics"
DATA = "/workspace/data/ds8"
T0 = time.time()
start = datetime.datetime.now().isoformat(timespec="seconds")
rng = np.random.default_rng(SEED)
out = {"start": start, "seed": SEED}

with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    M = list(csv.DictReader(fh))
N = len(M)
idx = [l.rstrip("\n").split("\t") for l in open(os.path.join(REPR, "index_repertoires.tsv"))][1:]
assert [r[1] for r in idx] == [m["repertoire_id"] for m in M]
y = np.array([m["label_positive"] == "True" for m in M]).astype(int)
grp = np.array([m["study_group_description"] for m in M])
age = np.array([float(m["age"]) for m in M])
GROUPS = ["T1D", "CTRL", "FDR", "SDR"]

# ---------------- QC table ----------------
with open(os.path.join(REPR, "qc_per_repertoire.tsv")) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    qrows = [l.rstrip("\n").split("\t") for l in fh]
Q = {h: np.array([r[c] for r in qrows]) for c, h in enumerate(hdr)}
assert list(Q["repertoire_id"]) == [m["repertoire_id"] for m in M]
num = {h: Q[h].astype(float) for h in hdr if h not in ("repertoire_id", "filename")}
# copy label-free QC table into results
with open(os.path.join(RES, "D02_repertoire_qc_per_repertoire.tsv"), "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in qrows:
        fh.write("\t".join(r) + "\n")

out["totals"] = {
    "total_rows": int(num["n_rows"].sum()), "total_templates": int(num["total_templates"].sum()),
    "total_duplicate_junction_rows": int(num["n_duplicate_junction_rows"].sum()),
    "files_with_CR": int(num["has_CR"].sum()), "total_empty_junction": int(num["n_empty_junction"].sum()),
    "total_templates_unparsable": int(num["n_templates_unparsable"].sum()),
    "total_templates_nonpositive": int(num["n_templates_nonpositive"].sum()),
    "total_canonical_rows": int(num["n_canonical"].sum()),
    "hash_unique_equals_rows_all_files": bool(np.all(num["n_hash_unique"] == num["n_rows"])),
}
# pooled row-weighted non-canonical rates
w = num["n_rows"]
for k in ["frac_not_start_C", "frac_not_end_F_or_W", "frac_end_W", "frac_nonstd_char", "frac_star", "frac_X",
          "frac_underscore", "frac_other_nonstd", "frac_canonical", "frac_templates_eq1", "v_frac_gene",
          "v_frac_family_only", "v_frac_ambiguous", "v_frac_unresolved", "v_frac_other", "j_frac_gene",
          "j_frac_family_only", "j_frac_ambiguous", "j_frac_unresolved", "j_frac_other", "d_frac_unknown"]:
    out["totals"]["pooled_" + k] = float((num[k] * w).sum() / w.sum())

QC_LABELFREE = ["n_rows", "total_templates", "frac_templates_eq1", "templates_max", "len_mean", "len_min", "len_max",
                "frac_not_start_C", "frac_not_end_F_or_W", "frac_nonstd_char", "frac_canonical", "v_frac_gene",
                "v_frac_family_only", "v_frac_ambiguous", "v_frac_unresolved", "v_frac_other", "j_frac_gene",
                "j_frac_unresolved", "d_frac_unknown", "seconds"]
with open(os.path.join(RES, "D02_repertoire_qc_distribution_labelfree.tsv"), "w") as fh:
    fh.write("metric\tmin\tp01\tp05\tp25\tmedian\tp75\tp95\tp99\tmax\tmean\n")
    for k in QC_LABELFREE:
        v = num[k]; q = np.percentile(v, [0, 1, 5, 25, 50, 75, 95, 99, 100])
        fh.write(k + "\t" + "\t".join(f"{x:.6g}" for x in q) + f"\t{v.mean():.6g}\n")

# ---------------- technical covariates by group ----------------
TECH = ["n_rows", "total_templates", "frac_templates_eq1", "n_canonical", "frac_canonical", "frac_not_start_C",
        "frac_not_end_F_or_W", "v_frac_family_only", "v_frac_ambiguous", "v_frac_unresolved", "d_frac_unknown"]


def boot_auc(a, b, B=1000):
    yy = np.r_[np.ones(len(a)), np.zeros(len(b))]
    auc = roc_auc_score(yy, np.r_[a, b])
    bs = [roc_auc_score(yy, np.r_[rng.choice(a, len(a)), rng.choice(b, len(b))]) for _ in range(B)]
    return auc, np.percentile(bs, 2.5), np.percentile(bs, 97.5)


with open(os.path.join(RES, "D02_repertoire_technical_by_group.tsv"), "w") as fh:
    fh.write("metric\t" + "\t".join(f"{g}_median[IQR]" for g in GROUPS) +
             "\tAUC_T1D_vs_ALLNEG[95%boot]\tAUC_T1D_vs_CTRL\tAUC_T1D_vs_FDR\tAUC_T1D_vs_SDR\tKW_p_4groups\tspearman_with_age_all\n")
    tech_res = {}
    for k in TECH:
        v = num[k]
        cells = []
        for g in GROUPS:
            q = np.percentile(v[grp == g], [25, 50, 75]); cells.append(f"{q[1]:.4g} [{q[0]:.4g}-{q[2]:.4g}]")
        a_all = boot_auc(v[y == 1], v[y == 0])
        aucs = [roc_auc_score(np.r_[np.ones((y == 1).sum()), np.zeros((grp == g).sum())], np.r_[v[y == 1], v[grp == g]])
                for g in ["CTRL", "FDR", "SDR"]]
        kw = stats.kruskal(*[v[grp == g] for g in GROUPS]).pvalue
        rho = stats.spearmanr(v, age).statistic
        tech_res[k] = dict(auc_allneg=a_all, auc_ctrl=aucs[0], auc_fdr=aucs[1], auc_sdr=aucs[2], kw_p=kw, rho_age=rho)
        fh.write(k + "\t" + "\t".join(cells) + f"\t{a_all[0]:.3f} [{a_all[1]:.3f}-{a_all[2]:.3f}]\t" +
                 "\t".join(f"{x:.3f}" for x in aucs) + f"\t{kw:.3g}\t{rho:.3f}\n")
out["technical_by_group"] = tech_res
# depth vs age within groups
out["spearman_nrows_age_within_group"] = {g: float(stats.spearmanr(num["n_rows"][grp == g], age[grp == g]).statistic) for g in GROUPS}

# label-free look for technical batches: histogram of v_frac_family_only / frac_templates_eq1
for k, edges in [("v_frac_family_only", np.linspace(0, 0.4, 21)), ("frac_templates_eq1", np.linspace(0.3, 1.0, 15)),
                 ("v_frac_ambiguous", np.linspace(0, 0.2, 21))]:
    h, e = np.histogram(np.clip(num[k], edges[0], edges[-1]), edges)
    out["hist_labelfree_" + k] = {f"{e[i]:.3f}-{e[i+1]:.3f}": int(h[i]) for i in range(len(h))}

# ---------------- V / J vocabulary ----------------
for nm in ["v", "j", "d"]:
    z = np.load(os.path.join(REPR, f"{nm}_usage.npz"))
    voc = list(z["vocab"]); tot = z["unique"].sum(0); nrep = (z["unique"] > 0).sum(0)
    with open(os.path.join(RES, f"D02_{nm}call_vocabulary.tsv"), "w") as fh:
        fh.write("call\ttotal_rows\tn_repertoires_present\n")
        for o in np.argsort(-tot):
            fh.write(f"{voc[o]}\t{int(tot[o])}\t{int(nrep[o])}\n")
    out[f"{nm}_vocab_size"] = len(voc)
zvj = np.load(os.path.join(REPR, "vj_usage.npz"))
out["vj_vocab_size"] = int(len(zvj["vocab"]))

# ---------------- representation sanity ----------------
k3u = np.load(os.path.join(REPR, "k3_pos11_unique.npy"), mmap_mode="r")
lenc = np.load(os.path.join(REPR, "junction_length_hist_canonical.npy"))
L = np.arange(lenc.shape[1])
expected_k3 = (lenc[:, :60] * np.maximum(L[:60] - 2, 0)).sum(1)
tot_k3 = np.asarray(k3u).sum(axis=(1, 2))
out["k3_total_matches_length_hist"] = bool(np.all(tot_k3 == expected_k3)) and int(lenc[:, 60].sum()) == 0
cls_tot = np.asarray(k3u).sum(axis=(0, 2)).astype(float)
out["k3_fraction_by_posclass"] = dict(zip(["N0", "N1", "N2", "N3", "N4", "C0", "C1", "C2", "C3", "C4", "CENT"],
                                          np.round(cls_tot / cls_tot.sum(), 4).tolist()))
full = np.asarray(k3u).sum(1)
cent4 = np.asarray(k3u)[:, [4, 9, 10], :].sum(1)
out["k3_features_nonzero_any_repertoire_full"] = int((full.sum(0) > 0).sum())
out["k3_features_present_in_ge_90pct_repertoires_full"] = int(((full > 0).mean(0) >= 0.9).sum())
out["k3_features_nonzero_any_repertoire_central_trim4"] = int((cent4.sum(0) > 0).sum())
out["k3_features_present_in_ge_90pct_repertoires_central_trim4"] = int(((cent4 > 0).mean(0) >= 0.9).sum())
out["k3_central_trim4_total_per_repertoire_median"] = float(np.median(cent4.sum(1)))
k4 = np.load(os.path.join(REPR, "k4_pos2_unique.npy"), mmap_mode="r")
nnz4 = np.array([(np.asarray(k4[i]) > 0).sum(1) for i in range(N)])
out["k4_nnz_per_repertoire_median_[flank,central]"] = np.median(nnz4, 0).tolist()
k4c_any = np.zeros(160000, dtype=np.int64)
for i in range(N):
    k4c_any += (np.asarray(k4[i, 1]) > 0)
out["k4_central_features_present_in_ge_5pct_repertoires"] = int((k4c_any >= 0.05 * N).sum())
out["k4_central_features_present_in_ge_50pct_repertoires"] = int((k4c_any >= 0.5 * N).sum())
out["repr_file_sizes_MB"] = {f: round(os.path.getsize(os.path.join(REPR, f)) / 1e6, 1) for f in sorted(os.listdir(REPR))}

# ---------------- pairwise junction overlap (sketch; label-free computation) ----------------
z = np.load(os.path.join(REPR, "junction_hash_sketch_1in32.npz"))
hs, off = z["hashes"], z["offsets"]
uniq, inv = np.unique(hs, return_inverse=True)
rows = np.repeat(np.arange(N), np.diff(off))
X = sparse.csr_matrix((np.ones(len(hs), dtype=np.float32), (rows, inv)), shape=(N, len(uniq)))
S = (X @ X.T).toarray().astype(np.int64)
n = np.diag(S).copy()
out["sketch_sampled_per_repertoire_median"] = float(np.median(n))
out["sketch_expected_fraction"] = 1 / 32
out["sketch_observed_fraction_pooled"] = float(n.sum() / num["n_rows"].sum())
iu = np.triu_indices(N, 1)
sh = S[iu]
ovc = sh / np.minimum(n[iu[0]], n[iu[1]])
jac = sh / (n[iu[0]] + n[iu[1]] - sh)
# depth-adjusted: log(shared+0.5) ~ log n_i + log n_j (OLS), robust z of residual
lx = np.c_[np.ones(len(sh)), np.log(n[iu[0]]), np.log(n[iu[1]])]
ly = np.log(sh + 0.5)
beta = np.linalg.lstsq(lx, ly, rcond=None)[0]
res = ly - lx @ beta
mad = np.median(np.abs(res - np.median(res))) * 1.4826
rz = (res - np.median(res)) / mad
out["overlap_coef_quantiles_[0,50,90,99,99.9,100]"] = np.percentile(ovc, [0, 50, 90, 99, 99.9, 100]).tolist()
out["jaccard_quantiles_[0,50,90,99,99.9,100]"] = np.percentile(jac, [0, 50, 90, 99, 99.9, 100]).tolist()
out["depth_adjusted_log_shared_fit_beta"] = beta.tolist()
out["n_pairs_robust_z_gt_6"] = int((rz > 6).sum())
out["n_pairs_overlap_coef_gt_0.10"] = int((ovc > 0.10).sum())
out["n_pairs_overlap_coef_gt_10x_median"] = int((ovc > 10 * np.median(ovc)).sum())

# ---------------- HLA relatedness proxy ----------------
CLASSICAL = ["A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1"]
IBS0 = np.zeros((N, N), dtype=np.int16); IBS2 = np.zeros((N, N), dtype=np.int16); NCMP = np.zeros((N, N), dtype=np.int16)
for Lc in CLASSICAL:
    vocab = {}
    a = np.full((N, 2), -1, dtype=np.int64)
    for r, m in enumerate(M):
        v = m[Lc]
        if v == "":
            continue
        t = v.split(";")
        if len(t) != 2 or "NA" in t or "" in t:
            continue
        a[r] = [vocab.setdefault(t[0], len(vocab)), vocab.setdefault(t[1], len(vocab))]
    ok = a[:, 0] >= 0
    valid = ok[:, None] & ok[None, :]
    a1, a2 = a[:, 0], a[:, 1]
    m11 = a1[:, None] == a1[None, :]; m22 = a2[:, None] == a2[None, :]
    m12 = a1[:, None] == a2[None, :]; m21 = a2[:, None] == a1[None, :]
    i2 = (m11 & m22) | (m12 & m21)
    i1p = m11 | m22 | m12 | m21
    NCMP += valid; IBS2 += valid & i2; IBS0 += valid & ~i1p
pair_ncmp = NCMP[iu]; pair_ibs0 = IBS0[iu]; pair_ibs2 = IBS2[iu]
enough = pair_ncmp >= 6
identical = enough & (pair_ibs2 == pair_ncmp)
compatible = enough & (pair_ibs0 == 0)
gi, gj = grp[iu[0]], grp[iu[1]]
pairtype = np.array(["-".join(sorted([a, b])) for a, b in zip(gi, gj)])
ptab = {}
for pt in sorted(set(pairtype)):
    s = pairtype == pt
    ptab[pt] = dict(n_pairs=int(s.sum()), n_evaluable=int((s & enough).sum()),
                    n_hla_identical=int((s & identical).sum()), n_po_compatible=int((s & compatible).sum()),
                    frac_po_compatible=float((s & compatible).sum() / max((s & enough).sum(), 1)),
                    n_overlap_rz_gt6=int((s & (rz > 6)).sum()))
out["hla_pairs_by_grouppair"] = ptab
out["hla_identical_pairs_total"] = int(identical.sum())
out["hla_po_compatible_pairs_total"] = int(compatible.sum())
# per-repertoire: number of compatible partners; any identical partner
compat_deg = np.zeros(N, dtype=int); ident_deg = np.zeros(N, dtype=int)
np.add.at(compat_deg, iu[0][compatible], 1); np.add.at(compat_deg, iu[1][compatible], 1)
np.add.at(ident_deg, iu[0][identical], 1); np.add.at(ident_deg, iu[1][identical], 1)
out["repertoires_with_any_hla_identical_partner_by_group"] = {g: int(((ident_deg > 0) & (grp == g)).sum()) for g in GROUPS}
out["median_po_compatible_partners_by_group"] = {g: float(np.median(compat_deg[grp == g])) for g in GROUPS}

# flagged pairs table: top 40 by depth-adjusted overlap + all HLA-identical pairs
order = np.argsort(-rz)
flag = set(order[:40].tolist()) | set(np.nonzero(identical)[0].tolist())
with open(os.path.join(RES, "D02_flagged_pairs_overlap_hla.tsv"), "w") as fh:
    fh.write("row_i\trow_j\trep_i\trep_j\tgroup_i\tgroup_j\tsampled_i\tsampled_j\tshared\toverlap_coef\tjaccard\trobust_z\t"
             "hla_loci_compared\thla_ibs0_loci\thla_ibs2_loci\thla_identical\tpo_compatible\tage_i\tage_j\tsex_i\tsex_j\n")
    for p in sorted(flag, key=lambda p: -rz[p]):
        i, j = iu[0][p], iu[1][p]
        fh.write(f"{i}\t{j}\t{M[i]['repertoire_id']}\t{M[j]['repertoire_id']}\t{grp[i]}\t{grp[j]}\t{n[i]}\t{n[j]}\t{sh[p]}\t"
                 f"{ovc[p]:.4f}\t{jac[p]:.4f}\t{rz[p]:.2f}\t{pair_ncmp[p]}\t{pair_ibs0[p]}\t{pair_ibs2[p]}\t{int(identical[p])}\t"
                 f"{int(compatible[p])}\t{age[i]:.1f}\t{age[j]:.1f}\t{M[i]['sex']}\t{M[j]['sex']}\n")
out["top10_pairs_by_overlap_robust_z"] = [dict(i=int(iu[0][p]), j=int(iu[1][p]), gi=str(gi[p]), gj=str(gj[p]),
                                              shared=int(sh[p]), ovc=float(ovc[p]), rz=float(rz[p]),
                                              hla_identical=int(identical[p]), ibs0=int(pair_ibs0[p]),
                                              ncmp=int(pair_ncmp[p])) for p in order[:10]]
# overlap vs HLA identity (label-free relation)
out["median_rz_hla_identical_vs_not"] = [float(np.median(rz[identical])) if identical.any() else None,
                                          float(np.median(rz[enough & ~identical]))]
np.save("/workspace/work/statistics/d02_pairwise_sketch_shared.npy", S)
np.savez_compressed("/workspace/work/statistics/d02_pairwise_hla.npz", ncmp=NCMP, ibs0=IBS0, ibs2=IBS2, loci=np.array(CLASSICAL))
out["end"] = datetime.datetime.now().isoformat(timespec="seconds")
out["seconds"] = time.time() - T0
with open(os.path.join(RES, "D02_repertoire_audit_summary.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
