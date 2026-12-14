#!/usr/bin/env python
"""D13 characterisation (D13_frozen_plan.md section 5; descriptive). Uses d13_prep.npz, d13_scan_arrays.npz,
d13_junctions.npz (label-free raw pass), d02_repr k4 central presence, metadata via d09_common.load_meta (read-only).
Outputs: results/statistics/D13_characterisation.json, D13_CS_motif_profiles.tsv, D13_pairwise_sharing_outliers.tsv."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, "/workspace/work/statistics")
import json, time, datetime
import numpy as np
from scipy import sparse
from scipy.stats import spearmanr
import d09_common as dc

T0 = time.time(); RES = "/workspace/results/statistics"; WORK = "/workspace/work/statistics"
START = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
M = dc.load_meta(); n = M["n"]; y = M["y"]; yb = y == 1; neg = ~yb
PR = np.load(os.path.join(WORK, "d13_prep.npz")); SA = np.load(os.path.join(WORK, "d13_scan_arrays.npz"))
JN = np.load(os.path.join(WORK, "d13_junctions.npz"))
wc = PR["wc"]; rich_resid = PR["rich_resid"]; QC = PR["QC"]; qcols = [str(c) for c in PR["qcols"]]
scan = SA["scan"]; zA = SA["zA"]; padjA = SA["padjA"]; zB = SA["zB"]
zA_g = np.full(160000, np.nan); zA_g[scan] = zA; pA_g = np.full(160000, np.nan); pA_g[scan] = padjA
k4 = np.load(os.path.join(dc.REPR, "k4_pos2_unique.npy"), mmap_mode="r")
Cc = np.ascontiguousarray(k4[:, 1, :])
PRES = lambda codes: (Cc[:, np.asarray(codes)] > 0)
CSe = PR["CS_enr"]; CSd = PR["CS_dep"]; cs_all = np.r_[CSe, CSd]
rare = lambda g: (wc[g] >= 19) & (wc[g] <= 90)
CSe_r = CSe[rare(CSe)]; CSd_r = CSd[rare(CSd)]
R1 = PR["R1"]; R1o = PR["R1_owner"]; R0 = PR["R0"]
owner_of = {int(g): i for i, g in enumerate(cs_all)}
selfreq = PR["selfreq"]  # rows aligned with cs_all; cols B0, B0HX


def r1_reps(set_codes):
    own = [owner_of[int(g)] for g in set_codes]
    return [np.array([R1[R1o == o][r] for o in own]) for r in range(20)]


# ---------------- hits / junction table ----------------
hc = JN["hit_code"]; hj = JN["hit_jid"]; hr = JN["hit_rep"].astype(np.int64)
j_aa = JN["j_aa"]; j_v = JN["j_v"]; j_j = JN["j_j"]; j_d = JN["j_d"]; j_t = JN["j_tmpl"]; j_rep = JN["j_rep"].astype(np.int64)
j_len = np.char.str_len(j_aa)
vfam = j_v.astype("S7")  # V family token, e.g. b"TCRBV05" (truncation of the call string)
v_amb = np.char.find(j_v, b"/") >= 0
v_fam_only = (np.char.find(j_v, b"-") < 0)
d_unk = j_d == b"unknown"
o = np.argsort(hc, kind="stable"); hc_s = hc[o]; hj_s = hj[o]
print(f"loaded {time.time() - T0:.1f}s", flush=True)


def motif_profile(g):
    a, b = np.searchsorted(hc_s, [g, g + 1])
    jid = np.unique(hj_s[a:b])
    reps = j_rep[jid]; s = j_aa[jid]
    us, inv, cnt = np.unique(s, return_inverse=True, return_counts=True)
    nrep_str = cnt  # junction_aa unique within repertoire -> count = #repertoires sharing the string
    shared = nrep_str[inv] >= 2
    carriers = np.unique(reps)
    car_shared = np.unique(reps[shared])
    contam = 0; nshared_str = int((cnt >= 2).sum())
    for k in np.nonzero(cnt >= 2)[0]:
        t = j_t[jid[inv == k]]
        if t.max() >= 5 and np.sort(t)[-2] == 1:
            contam += 1
    return {"n_carriers": int(len(carriers)), "n_carriers_T1D": int(yb[carriers].sum()), "n_carriers_neg": int(neg[carriers].sum()),
            "n_junctions": int(len(jid)), "n_distinct_junctions": int(len(us)),
            "div_ratio": float(len(us) / max(1, len(carriers))),
            "frac_carriers_via_shared_junction": float(len(car_shared) / max(1, len(carriers))),
            "max_reps_one_junction": int(cnt.max()) if len(cnt) else 0,
            "max_share_frac": float(cnt.max() / max(1, len(carriers))) if len(cnt) else 0.0,
            "n_shared_strings": nshared_str, "n_contam_signature": int(contam),
            "n_Vfam": int(len(np.unique(vfam[jid]))), "n_J": int(len(np.unique(j_j[jid]))),
            "len_mean": float(j_len[jid].mean()), "len_sd": float(j_len[jid].std()),
            "frac_t1": float((j_t[jid] == 1).mean()), "frac_d_unknown": float(d_unk[jid].mean()),
            "frac_v_ambig": float(v_amb[jid].mean()), "frac_v_famonly": float(v_fam_only[jid].mean()),
            "carriers": carriers, "jid": jid}


PROF = {}
need = np.unique(np.r_[cs_all, R1, R0])
for g in need:
    PROF[int(g)] = motif_profile(int(g))
print(f"profiles {len(PROF)} {time.time() - T0:.1f}s", flush=True)
# consistency: carriers from junction table == k4 presence
for g in cs_all[:10]:
    assert PROF[int(g)]["n_carriers"] == int(wc[g]), g
KEYS = ["div_ratio", "frac_carriers_via_shared_junction", "max_share_frac", "max_reps_one_junction", "n_Vfam", "n_J", "len_mean",
        "len_sd", "frac_t1", "frac_d_unknown", "frac_v_ambig", "frac_v_famonly", "n_contam_signature"]


def set_profile_summary(codes):
    return {k: float(np.median([PROF[int(g)][k] for g in codes])) for k in KEYS}


def compare_profiles(codes):
    real = set_profile_summary(codes)
    reps = [set_profile_summary(r) for r in r1_reps(codes)]
    out = {}
    for k in KEYS:
        rv = np.array([r[k] for r in reps])
        out[k] = {"set_median": real[k], "R1_rep_median_mean": float(rv.mean()), "R1_rep_q05_q95": [float(np.percentile(rv, 5)), float(np.percentile(rv, 95))],
                  "frac_R1_ge_set": float((rv >= real[k]).mean())}
    return out


# ---------------- O1 overlap / concentration ----------------
def overlap_stats(Xk, yv):
    Xk = Xk.astype(np.float64); N = Xk.sum(1); K = Xk.shape[1]
    inter = Xk.T @ Xk; sz = np.diag(inter); uni = sz[:, None] + sz[None, :] - inter
    iu = np.triu_indices(K, 1); jac = inter[iu] / np.maximum(uni[iu], 1)
    top = np.sort(N)[::-1]; NT = np.sort(N[yv == 1])[::-1]
    return {"mean_jaccard": float(jac.mean()), "max_jaccard": float(jac.max()), "n_pairs_jac_ge_0.5": int((jac >= 0.5).sum()),
            "n_pairs_jac_ge_0.2": int((jac >= 0.2).sum()), "disp_var_over_mean": float(N.var() / max(N.mean(), 1e-12)),
            "share_top10pct_reps": float(top[:int(round(0.1 * n))].sum() / max(N.sum(), 1)),
            "n_reps_carrying_ge1": int((N >= 1).sum()), "n_reps_carrying_ge3": int((N >= 3).sum()), "max_N": int(N.max()),
            "T1D_share_top10_T1D_reps": float(NT[:10].sum() / max(NT.sum(), 1)),
            "T1D_disp": float(N[yv == 1].var() / max(N[yv == 1].mean(), 1e-12))}


res = {"start_utc": START}
OV = {}
sets = {"CS_enr_rare": CSe_r, "CS_enr_all": CSe, "CS_dep_all": CSd, "CS_dep_rare": CSd_r}
rr =np.nonzero((wc[scan] <= 90))[0]
top30A = scan[rr[np.argsort(-zA[rr], kind="stable")[:30]]]
sets["TOP30_rare_by_real_zSA"] = top30A
for nm, codes in sets.items():
    real = overlap_stats(PRES(codes), y)
    r1 = [overlap_stats(PRES(r), y) for r in r1_reps(codes)] if nm != "TOP30_rare_by_real_zSA" else None
    d = {"n_motifs": int(len(codes)), "real": real}
    if r1:
        d["R1"] = {k: {"mean": float(np.mean([x[k] for x in r1])), "q95": float(np.percentile([x[k] for x in r1], 95)),
                       "frac_R1_ge_real": float(np.mean([x[k] >= real[k] for x in r1]))} for k in real}
    OV[nm] = d
# R3: selection-matched null (top-30 rare by null Z, evaluated with the null labels)
Yp = SA["Yp200"]; r3 = SA["r3_top30"]; r3d = SA["r3_top12dep"]
R3s = [overlap_stats(PRES(scan[r3[b]]), Yp[:, b]) for b in range(r3.shape[0])]
for nm in ["CS_enr_rare", "TOP30_rare_by_real_zSA"]:
    real = OV[nm]["real"]
    OV[nm]["R3_null_selected_top30"] = {k: {"mean": float(np.mean([x[k] for x in R3s])), "q05": float(np.percentile([x[k] for x in R3s], 5)),
                                            "q95": float(np.percentile([x[k] for x in R3s], 95)),
                                            "frac_R3_ge_real": float(np.mean([x[k] >= real[k] for x in R3s]))} for k in real}
R3d = [overlap_stats(PRES(scan[r3d[b]]), Yp[:, b]) for b in range(r3d.shape[0])]
OV["CS_dep_rare"]["R3_null_selected_top12_dep"] = {k: {"mean": float(np.mean([x[k] for x in R3d])),
                                                       "q95": float(np.percentile([x[k] for x in R3d], 95)),
                                                       "frac_R3_ge_real": float(np.mean([x[k] >= OV["CS_dep_rare"]["real"][k] for x in R3d]))}
                                                   for k in OV["CS_dep_rare"]["real"]}
# carrier-label composition of R3 sets vs real (how enriched the selected rare motifs are)
def carr_ratio(codes, yv):
    X_ = PRES(codes); return float((X_[yv == 1].sum() / (yv == 1).sum()) / max(X_[yv == 0].sum() / (yv == 0).sum(), 1e-12))
res["carrier_rate_ratio_T1D_vs_neg"] = {"CS_enr_rare_real": carr_ratio(CSe_r, y), "TOP30_real": carr_ratio(top30A, y),
                                        "R3_null_mean": float(np.mean([carr_ratio(scan[r3[b]], Yp[:, b]) for b in range(r3.shape[0])])),
                                        "R3_null_q95": float(np.percentile([carr_ratio(scan[r3[b]], Yp[:, b]) for b in range(r3.shape[0])], 95)),
                                        "R1_for_CS_enr_rare_mean": float(np.mean([carr_ratio(r, y) for r in r1_reps(CSe_r)]))}
res["O1_overlap"] = OV
print(f"O1 done {time.time() - T0:.1f}s", flush=True)


# ---------------- O2 same-junction co-occurrence ----------------
def cooc(codes):
    m = np.isin(hc, codes); jj = hj[m]; cc = hc[m]
    pairs = np.unique(np.c_[jj, cc], axis=0)
    uj, cnt = np.unique(pairs[:, 0], return_counts=True)
    multi = set(uj[cnt >= 2].tolist())
    frac = float(np.mean([j in multi for j in pairs[:, 0]]))
    # motif pairs sharing a junction string (any repertoire)
    s = j_aa[pairs[:, 0]]
    us, inv = np.unique(s, return_inverse=True)
    B = sparse.csr_matrix((np.ones(len(inv)), (inv, np.searchsorted(np.sort(codes), pairs[:, 1]))), shape=(len(us), len(codes)))
    B.data[:] = 1; Mm = (B.T @ B).toarray(); np.fill_diagonal(Mm, 0)
    return {"frac_occurrences_in_junction_with_other_set_motif": frac, "n_motif_pairs_sharing_a_junction": int((np.triu(Mm) > 0).sum())}


O2 = {}
for nm in ["CS_enr_rare", "CS_enr_all", "CS_dep_all"]:
    codes = np.sort(sets[nm]); real = cooc(codes)
    reps = [cooc(np.sort(r)) for r in r1_reps(codes)]
    O2[nm] = {"real": real, "R1_mean": {k: float(np.mean([x[k] for x in reps])) for k in real},
              "R1_q95": {k: float(np.percentile([x[k] for x in reps], 95)) for k in real}}
res["O2_same_junction"] = O2
# ---------------- O3/O4 junction identity, structure, templates, annotation ----------------
res["O3_O4_profiles_vs_R1"] = {nm: compare_profiles(sets[nm]) for nm in ["CS_enr_rare", "CS_enr_all", "CS_dep_all", "CS_dep_rare"]}
res["O3_O4_R0_random_rare_medians"] = set_profile_summary(R0)
print(f"O2-O4 done {time.time() - T0:.1f}s", flush=True)
# ---------------- O5 pairwise rare-junction sharing ----------------
rare_code = (wc[hc] >= 14) & (wc[hc] <= 90)
jr = np.unique(hj[rare_code])
s = j_aa[jr]; us, inv = np.unique(s, return_inverse=True)
B = sparse.csr_matrix((np.ones(len(jr)), (inv, j_rep[jr])), shape=(len(us), n))
deg = np.asarray(B.sum(1)).ravel(); Bs = B[deg >= 2]
S = (Bs.T @ Bs).toarray(); np.fill_diagonal(S, 0)
rs = S.sum(1); sv = rs / np.sqrt(rs.sum())
for _ in range(50):
    sv = rs / np.maximum(sv.sum() - sv, 1e-12)
E = np.outer(sv, sv); iu = np.triu_indices(n, 1)
pr = (S[iu] - E[iu]) / np.sqrt(np.maximum(E[iu], 1e-12))
med = np.median(pr); mad = 1.4826 * np.median(np.abs(pr - med)); rz = (pr - med) / mad
RZ = np.zeros((n, n)); RZ[iu] = rz; RZ = RZ + RZ.T
comp = M["hla_ident_group"]; _, ccount = np.unique(comp, return_counts=True)
same_comp = comp[:, None] == comp[None, :]
oz = np.argsort(-rz)[:15]
with open(os.path.join(RES, "D13_pairwise_sharing_outliers.tsv"), "w") as fh:
    fh.write("rank\trow_a\trow_b\tshared_rare_carrying_junctions\texpected\trobust_z\tsame_HLA_identical_component\tlabel_pair\n")
    for k, idx in enumerate(oz):
        a, b = iu[0][idx], iu[1][idx]
        fh.write(f"{k + 1}\t{a}\t{b}\t{int(S[a, b])}\t{E[a, b]:.2f}\t{rz[idx]:.2f}\t{int(same_comp[a, b])}\t{int(y[a])}{int(y[b])}\n")


def carrier_pairs(codes):
    m = np.isin(hc, codes); jj = np.unique(hj[m]); ss = j_aa[jj]
    u2, inv2, cnt2 = np.unique(ss, return_inverse=True, return_counts=True)
    prs = set()
    for k in np.nonzero(cnt2 >= 2)[0]:
        rr_ = np.sort(j_rep[jj[inv2 == k]])
        for x in range(len(rr_)):
            for z in range(x + 1, len(rr_)):
                prs.add((int(rr_[x]), int(rr_[z])))
    return prs


def pair_summary(prs):
    if not prs:
        return {"n_pairs": 0}
    v = np.array([RZ[a, b] for a, b in prs])
    return {"n_pairs": len(prs), "mean_robust_z": float(v.mean()), "frac_z_gt_6": float((v > 6).mean()),
            "frac_z_gt_3": float((v > 3).mean()), "frac_same_HLA_identical_component": float(np.mean([same_comp[a, b] for a, b in prs]))}


pc = pair_summary(carrier_pairs(CSe_r)); p1 = pair_summary(set().union(*[carrier_pairs(r) for r in r1_reps(CSe_r)[:5]]))
res["O5_pairwise_sharing"] = {"n_rare_carrying_junction_strings": int(len(us)), "n_shared_ge2": int(Bs.shape[0]),
                              "n_pairs": int(len(rz)), "robust_z_max": float(rz.max()), "n_pairs_z_gt_6": int((rz > 6).sum()),
                              "n_pairs_z_gt_10": int((rz > 10).sum()),
                              "outlier_pairs_same_component": int(same_comp[iu][rz > 6].sum()),
                              "mean_shared_per_pair": float(S[iu].mean()),
                              "CS_enr_rare_carrier_pairs": pc, "R1_matched_carrier_pairs(5 reps)": p1}
print(f"O5 done {time.time() - T0:.1f}s", flush=True)
# ---------------- O6 sample-level properties of carriers within label classes ----------------
props = {"rich_resid": rich_resid, "log10_n_rows": np.log10(QC[:, qcols.index("n_rows")]), "age": M["age"],
         "frac_templates_eq1": QC[:, qcols.index("frac_templates_eq1")], "top10_template_share": QC[:, qcols.index("top10_template_share")],
         "len_mean": QC[:, qcols.index("len_mean")], "d_frac_unknown": QC[:, qcols.index("d_frac_unknown")],
         "v_frac_ambiguous": QC[:, qcols.index("v_frac_ambiguous")]}


def smd_carriers(codes, cls):
    N = PRES(codes).sum(1); out = {}
    for nm_, v in props.items():
        a = v[cls & (N >= 1)]; b = v[cls & (N == 0)]
        out[nm_] = float((a.mean() - b.mean()) / v[cls].std()) if len(a) > 1 and len(b) > 1 else None
    out["n_carriers"] = int((cls & (N >= 1)).sum()); out["n_noncarriers"] = int((cls & (N == 0)).sum())
    return out


def spearman_neg(codes):
    N = PRES(codes).sum(1)
    return {k: float(spearmanr(N[neg], props[k][neg])[0]) for k in ["rich_resid", "age", "log10_n_rows", "frac_templates_eq1"]}


O6 = {}
for nm in ["CS_enr_rare", "CS_enr_all", "CS_dep_rare"]:
    codes = sets[nm]; d = {}
    for cn, cls in (("within_neg", neg), ("within_T1D", yb)):
        real = smd_carriers(codes, cls); reps = [smd_carriers(r, cls) for r in r1_reps(codes)]
        d[cn] = {k: {"set": real[k], "R1_mean": float(np.mean([x[k] for x in reps])) if real[k] is not None else None,
                     "R1_q05_q95": [float(np.percentile([x[k] for x in reps], 5)), float(np.percentile([x[k] for x in reps], 95))] if real[k] is not None else None}
                 for k in real}
    sr = spearman_neg(codes); sreps = [spearman_neg(r) for r in r1_reps(codes)]
    d["spearman_N_within_neg"] = {k: {"set": sr[k], "R1_mean": float(np.mean([x[k] for x in sreps])),
                                      "R1_q05_q95": [float(np.percentile([x[k] for x in sreps], 5)), float(np.percentile([x[k] for x in sreps], 95))]} for k in sr}
    O6[nm] = d
res["O6_carrier_sample_properties"] = O6
# super-carriers of CS_enr_rare
N = PRES(CSe_r).sum(1)
sc = np.nonzero(N >= 3)[0]
pct = lambda v, i: float((v < v[i]).mean())
res["CS_enr_rare_supercarriers_N_ge3"] = [{"row": int(i), "N": int(N[i]), "label": int(y[i]), "age": float(M["age"][i]),
                                           "pct_rich_resid": pct(rich_resid, i), "pct_n_rows": pct(props["log10_n_rows"], i)} for i in sc]
res["CS_enr_rare_N_distribution"] = {"T1D": np.bincount(N[yb].astype(int), minlength=6).tolist(), "neg": np.bincount(N[neg].astype(int), minlength=6).tolist()}
# ---------------- O7 relatedness proxy ----------------
q = float(sum(c * (c - 1) / 2 for c in ccount) / (n * (n - 1) / 2))


def rel_stat(codes):
    obs = 0; exp = 0.0
    for g in codes:
        car = PROF[int(g)]["carriers"] if int(g) in PROF else np.nonzero(Cc[:, g] > 0)[0]
        cc_ = comp[car]; _, k_ = np.unique(cc_, return_counts=True); obs += int((k_ * (k_ - 1) / 2).sum())
        exp += len(car) * (len(car) - 1) / 2 * q
    return obs, exp


ob, ex = rel_stat(CSe_r); r1rel = [rel_stat(r) for r in r1_reps(CSe_r)]
res["O7_relatedness_proxy"] = {"CS_enr_rare_obs_pairs_same_component": ob, "expected": ex,
                               "R1_obs_mean": float(np.mean([a for a, _ in r1rel])), "R1_expected_mean": float(np.mean([b for _, b in r1rel]))}
# ---------------- per-motif table for CS ----------------
with open(os.path.join(RES, "D13_CS_motif_profiles.tsv"), "w") as fh:
    cols = ["n_carriers", "n_carriers_T1D", "n_carriers_neg", "n_distinct_junctions", "div_ratio", "frac_carriers_via_shared_junction",
            "max_reps_one_junction", "n_contam_signature", "n_Vfam", "n_J", "len_mean", "len_sd", "frac_t1", "frac_d_unknown", "frac_v_ambig"]
    fh.write("set\tkmer\trare_19_90\tsel_freq_B0\tsel_freq_B0HX\tz_SA\tpFWER_SA\t" + "\t".join(cols) + "\tR1_median_div_ratio\tR1_median_frac_shared\tR1_median_nVfam\n")
    for i, g in enumerate(cs_all):
        P_ = PROF[int(g)]; own = R1[R1o == i]
        r1d = np.median([PROF[int(x)]["div_ratio"] for x in own]); r1s = np.median([PROF[int(x)]["frac_carriers_via_shared_junction"] for x in own])
        r1v = np.median([PROF[int(x)]["n_Vfam"] for x in own])
        fh.write(f"{'CS_enr' if i < len(CSe) else 'CS_dep'}\t{dc.kmer_str(int(g))}\t{int(rare(g))}\t{selfreq[i, 0]:.2f}\t{selfreq[i, 1]:.2f}\t"
                 f"{zA_g[g]:.3f}\t{pA_g[g]:.4f}\t" + "\t".join(f"{P_[c]:.3f}" if isinstance(P_[c], float) else str(P_[c]) for c in cols)
                 + f"\t{r1d:.3f}\t{r1s:.3f}\t{r1v:.1f}\n")
import resource
res["peak_rss_MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
res["seconds_total"] = round(time.time() - T0, 1)
res["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
with open(os.path.join(RES, "D13_characterisation.json"), "w") as fh:
    json.dump(res, fh, indent=1)
print("done", res["seconds_total"], "s; RSS", res["peak_rss_MB"])
