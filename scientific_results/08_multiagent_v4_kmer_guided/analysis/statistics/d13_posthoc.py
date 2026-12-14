#!/usr/bin/env python
"""D13 POST-HOC diagnostics PH1-PH5 (results/statistics/D13_plan_addendum_posthoc.md). Exploratory.
Output: results/statistics/D13_posthoc_results.json, D13_pairwise_sharing_poisson_top.tsv"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, "/workspace/work/statistics")
import json, time, datetime
import numpy as np
from scipy import sparse
from scipy.stats import spearmanr, poisson
import d09_common as dc

T0 = time.time(); RES = "/workspace/results/statistics"; WORK = "/workspace/work/statistics"
res = {"start_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), "status": "POST-HOC exploratory"}
M = dc.load_meta(); n = M["n"]; y = M["y"]; yf = y.astype(np.float32)
PR = np.load(os.path.join(WORK, "d13_prep.npz")); SA = np.load(os.path.join(WORK, "d13_scan_arrays.npz"))
JN = np.load(os.path.join(WORK, "d13_junctions.npz"))
wc = PR["wc"]; rich_resid = PR["rich_resid"]; QC = PR["QC"]; qcols = [str(c) for c in PR["qcols"]]
scan = SA["scan"]; zA = SA["zA"]; rare_mask = wc[scan] <= 90
k4 = np.load(os.path.join(dc.REPR, "k4_pos2_unique.npy"), mmap_mode="r")
Cc = np.ascontiguousarray(k4[:, 1, :])
X = (Cc[:, scan] > 0).astype(np.float32)


def strat_EV(strata):
    us, inv = np.unique(strata, return_inverse=True)
    S = np.zeros((len(us), n), np.float32); S[inv, np.arange(n)] = 1
    ns = S.sum(1).astype(float); n1 = S @ y; n0 = ns - n1; m = (S @ X).astype(np.float64)
    E = (n1 / ns) @ m
    Vv = ((np.where(ns > 1, n1 * n0 / (ns ** 2 * np.maximum(ns - 1, 1)), 0.0))[:, None] * m * (ns[:, None] - m)).sum(0)
    sd = np.sqrt(Vv); sd[sd <= 0] = np.inf
    return E, sd, len(us)


def zcols(Ycols, E, sd):
    Z = ((X.T @ Ycols).astype(np.float64) - E[:, None]) / sd[:, None]; Z[~np.isfinite(Z)] = 0; return Z


thr = [3.0, 3.5, 4.0]
# ---------- PH1 tail excess (S-A, first 2000 perms with the frozen seed) ----------
strA = SA["strA"]
E, sd, _ = strat_EV(strA)
z_chk = zcols(yf[:, None], E, sd)[:, 0]
assert np.allclose(z_chk, zA, atol=1e-6)
Yp = dc.strat_perms(y, strA, 2000, 2026121310).astype(np.float32)
assert np.array_equal(Yp[:, :200], SA["Yp200"])
cnt_null = {f"{s}{t}_{sub}": [] for s in ("ge", "le") for t in thr for sub in ("all", "rare")}
for c0 in range(0, 2000, 250):
    Zp = zcols(Yp[:, c0:c0 + 250], E, sd)
    for t in thr:
        for sub, mk in (("all", slice(None)), ("rare", rare_mask)):
            cnt_null[f"ge{t}_{sub}"] += list((Zp[mk] >= t).sum(0)); cnt_null[f"le{t}_{sub}"] += list((Zp[mk] <= -t).sum(0))
    del Zp
ph1 = {}
for t in thr:
    for sub, mk in (("all", slice(None)), ("rare", rare_mask)):
        for s, obs in (("ge", int((zA[mk] >= t).sum())), ("le", int((zA[mk] <= -t).sum()))):
            nv = np.array(cnt_null[f"{s}{t}_{sub}"])
            ph1[f"{s}{t}_{sub}"] = {"real": obs, "null_mean": float(nv.mean()), "null_q95": float(np.percentile(nv, 95)),
                                     "p_one_sided": float((1 + (nv >= obs).sum()) / (1 + len(nv)))}
res["PH1_tail_counts_SA"] = ph1
print(f"PH1 {time.time() - T0:.1f}s", flush=True)
# ---------- PH2 finer depth adjustment (depth deciles) ----------
ld = np.log10(M["n_rows"]); dec = np.digitize(ld, np.quantile(ld, np.arange(1, 10) / 10))
strD = M["ageband"] * 1000 + M["sexcat"] * 100 + dec
E2, sd2, ns2 = strat_EV(strD)
z2 = zcols(yf[:, None], E2, sd2)[:, 0]
Yd = dc.strat_perms(y, strD, 2000, 2026121320).astype(np.float32)
mr = []; ma = []; mx = []
for c0 in range(0, 2000, 250):
    Zp = zcols(Yd[:, c0:c0 + 250], E2, sd2)
    mr += list(Zp[rare_mask].mean(0)); ma += list(Zp.mean(0)); mx += list(np.abs(Zp).max(0))
    del Zp
mr = np.array(mr); ma = np.array(ma); mx = np.array(mx)
two = lambda o, nv: float(min(1, 2 * min((1 + (nv >= o).sum()) / (1 + len(nv)), (1 + (nv <= o).sum()) / (1 + len(nv)))))
top = np.argsort(-np.abs(zA))[:10]
res["PH2_depth_decile_strata"] = {"n_strata": int(ns2), "Mbar_rare_real": float(z2[rare_mask].mean()), "Mbar_rare_null_sd": float(mr.std()),
                                  "p_Mbar_rare": two(float(z2[rare_mask].mean()), mr), "Mbar_all_real": float(z2.mean()),
                                  "p_Mbar_all": two(float(z2.mean()), ma), "max_abs_z_real": float(np.abs(z2).max()),
                                  "maxT_null_q95": float(np.percentile(mx, 95)),
                                  "pFWER_top_real": float((1 + (mx >= np.abs(z2).max() - 1e-12).sum()) / (1 + len(mx))),
                                  "top10_SA_motifs_z_SA_vs_z_decile": {dc.kmer_str(int(scan[j])): [float(zA[j]), float(z2[j])] for j in top},
                                  "corr_zSA_zdecile_rare": float(np.corrcoef(zA[rare_mask], z2[rare_mask])[0, 1])}
print(f"PH2 {time.time() - T0:.1f}s", flush=True)
# ---------- PH3 pairwise sharing with Poisson tail ----------
hc = JN["hit_code"]; hj = JN["hit_jid"]; j_aa = JN["j_aa"]; j_rep = JN["j_rep"].astype(np.int64)
rc = (wc[hc] >= 14) & (wc[hc] <= 90); jr = np.unique(hj[rc])
us, inv = np.unique(j_aa[jr], return_inverse=True)
B = sparse.csr_matrix((np.ones(len(jr)), (inv, j_rep[jr])), shape=(len(us), n))
deg = np.asarray(B.sum(1)).ravel(); Bs = B[deg >= 2]
S = (Bs.T @ Bs).toarray(); np.fill_diagonal(S, 0)
rs = S.sum(1); sv = rs / np.sqrt(rs.sum())
for _ in range(100):
    sv = rs / np.maximum(sv.sum() - sv, 1e-12)
Em = np.outer(sv, sv); iu = np.triu_indices(n, 1)
lp = poisson.logsf(S[iu] - 1, Em[iu])  # log P(X >= s)
thr_p = np.log(0.05 / len(lp))
comp = M["hla_ident_group"]; same = comp[:, None] == comp[None, :]
o = np.argsort(lp)[:20]
with open(os.path.join(RES, "D13_pairwise_sharing_poisson_top.tsv"), "w") as fh:
    fh.write("rank\trow_a\trow_b\tshared\texpected\tlog10_p_upper\tsame_HLA_identical_component\tlabels\n")
    for k, idx in enumerate(o):
        a, b = iu[0][idx], iu[1][idx]
        fh.write(f"{k + 1}\t{a}\t{b}\t{int(S[a, b])}\t{Em[a, b]:.3f}\t{lp[idx] / np.log(10):.2f}\t{int(same[a, b])}\t{int(y[a])}{int(y[b])}\n")
sigp = lp < thr_p
LP = np.zeros((n, n)); LP[iu] = lp; LP = LP + LP.T
CSe = PR["CS_enr"]; CSe_r = CSe[(wc[CSe] >= 19) & (wc[CSe] <= 90)]
m = np.isin(hc, CSe_r); jj = np.unique(hj[m]); ss = j_aa[jj]
u2, inv2, cnt2 = np.unique(ss, return_inverse=True, return_counts=True)
prs = set()
for k in np.nonzero(cnt2 >= 2)[0]:
    r_ = np.sort(j_rep[jj[inv2 == k]])
    prs |= {(int(r_[a]), int(r_[b])) for a in range(len(r_)) for b in range(a + 1, len(r_))}
res["PH3_pairwise_poisson"] = {"n_pairs": int(len(lp)), "bonferroni_log10_threshold": float(thr_p / np.log(10)),
                               "n_pairs_sig": int(sigp.sum()), "n_sig_same_HLA_identical_component": int(same[iu][sigp].sum()),
                               "min_log10_p": float(lp.min() / np.log(10)), "max_shared": int(S[iu].max()),
                               "mean_expected": float(Em[iu].mean()),
                               "n_pairs_shared_ge5": int((S[iu] >= 5).sum()),
                               "CS_enr_rare_carrier_pairs": int(len(prs)),
                               "CS_enr_rare_carrier_pairs_sig": int(sum(LP[a, b] < thr_p for a, b in prs)),
                               "CS_enr_rare_carrier_pairs_labels": {"T1D-T1D": int(sum(y[a] == 1 and y[b] == 1 for a, b in prs)),
                                                                    "mixed": int(sum(y[a] != y[b] for a, b in prs)),
                                                                    "neg-neg": int(sum(y[a] == 0 and y[b] == 0 for a, b in prs))}}
print(f"PH3 {time.time() - T0:.1f}s", flush=True)
# ---------- PH4 O6 calibration with R3 ----------
props = {"rich_resid": rich_resid, "age": M["age"], "log10_n_rows": np.log10(QC[:, qcols.index("n_rows")]),
         "frac_templates_eq1": QC[:, qcols.index("frac_templates_eq1")]}


def sp_neg(codes, yv):
    N = (Cc[:, codes] > 0).sum(1); ng = yv == 0
    return {k: float(spearmanr(N[ng], v[ng])[0]) for k, v in props.items()}


r3 = SA["r3_top30"]; Y200 = SA["Yp200"]
R3v = [sp_neg(scan[r3[b]], Y200[:, b]) for b in range(r3.shape[0])]
rr = np.nonzero(rare_mask)[0]; top30 = scan[rr[np.argsort(-zA[rr], kind="stable")[:30]]]
real_cs = sp_neg(CSe_r, y); real_top = sp_neg(top30, y)
res["PH4_O6_spearman_within_neg_vs_R3"] = {k: {"CS_enr_rare": real_cs[k], "TOP30_real": real_top[k],
                                               "R3_mean": float(np.mean([x[k] for x in R3v])),
                                               "R3_q05_q95": [float(np.percentile([x[k] for x in R3v], 5)), float(np.percentile([x[k] for x in R3v], 95))]}
                                           for k in props}
# ---------- PH5 identical witness triples ----------
def kcode(s):
    c = 0
    for ch in s:
        c = c * 20 + dc.AA.index(ch)
    return c


ph5 = {}
for a_, b_ in (("PMKW", "HDFE"), ("AVWY", "DTWV"), ("HVVW", "PMPH"), ("HVVW", "QECL"), ("PMPH", "QECL")):
    ca, cb = kcode(a_), kcode(b_)
    xa = Cc[:, ca] > 0; xb = Cc[:, cb] > 0
    ja = set(np.unique(j_aa[hj[hc == ca]]).tolist()); jb = set(np.unique(j_aa[hj[hc == cb]]).tolist())
    ph5[f"{a_}/{b_}"] = {"carriers": [int(xa.sum()), int(xb.sum())], "carriers_T1D": [int(xa[y == 1].sum()), int(xb[y == 1].sum())],
                         "shared_carriers": int((xa & xb).sum()), "jaccard": float((xa & xb).sum() / max((xa | xb).sum(), 1)),
                         "shared_carrying_junction_strings": int(len(ja & jb))}
res["PH5_identical_triples"] = ph5
res["seconds_total"] = round(time.time() - T0, 1)
res["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
with open(os.path.join(RES, "D13_posthoc_results.json"), "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))
