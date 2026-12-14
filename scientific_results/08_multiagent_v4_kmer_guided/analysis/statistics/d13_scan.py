#!/usr/bin/env python
"""D13 per-motif stratified carriage scan (D13_frozen_plan.md section 4). FIRST real-label computation of D13.
S-A (primary): strata = D09 S1 strata (age band x sex F/M/MISSING x global log-depth tertile); within-stratum permutations,
  P=10,000 (seed 2026121310); Westfall-Young single-step maxT on |Z| over 78,927 scan motifs.
S-B (secondary): S-A strata x (rich_resid > median); P=10,000 (seed 2026121311).
Bulk shift: mean Z over rare sub-space, both variants. rich_resid label test: stratified perms P=10,000 (seed 2026121312).
HLA sensitivity (descriptive): strata S-A x DR3/DR4 group, per-motif perms P=10,000 (seed 2026121313).
R3: first 200 S-A null columns -> top-30 rare enriched, top-12 rare depleted, top-70 scan enriched motifs (by null Z).
Outputs: results/statistics/D13_scan_results.json, D13_scan_top_motifs.tsv; work/statistics/d13_scan_arrays.npz,
         d13_extra_targets.npy."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, "/workspace/work/statistics")
import json, time, datetime
import numpy as np
import d09_common as dc  # read-only reuse of metadata loader (strata, HLA markers)
from scipy.stats import fisher_exact

T0 = time.time()
START = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
RES = "/workspace/results/statistics"; WORK = "/workspace/work/statistics"
P_PERM = 10000; CH = 250; NR3 = 200
M = dc.load_meta(); n = M["n"]; y = M["y"].astype(np.float32)
PR = np.load(os.path.join(WORK, "d13_prep.npz"))
scan = PR["scan"]; wc = PR["wc"]; rich_resid = PR["rich_resid"]
k4 = np.load(os.path.join(dc.REPR, "k4_pos2_unique.npy"), mmap_mode="r")
C = np.ascontiguousarray(k4[:, 1, :])
X = (C[:, scan] > 0).astype(np.float32)  # (n, p)
del C
p = X.shape[1]
assert np.array_equal(X.sum(0).astype(int), wc[scan])
pos_in_scan = {int(g): j for j, g in enumerate(scan)}
rare_mask = wc[scan] <= 90
CSe = np.array([pos_in_scan[int(g)] for g in PR["CS_enr"]]); CSd = np.array([pos_in_scan[int(g)] for g in PR["CS_dep"]])
CSe_r = CSe[rare_mask[CSe]]; CSd_r = CSd[rare_mask[CSd]]
print(f"loaded {time.time() - T0:.1f}s p={p} rare={rare_mask.sum()} CSe_r={len(CSe_r)} CSd_r={len(CSd_r)}", flush=True)


def strat_moments(strata):
    us, inv = np.unique(strata, return_inverse=True)
    S = np.zeros((len(us), n), np.float32); S[inv, np.arange(n)] = 1
    ns = S.sum(1).astype(float); n1 = S @ y.astype(np.float64); n0 = ns - n1
    m = (S @ X).astype(np.float64)  # (strata, p) carriers per stratum
    a = n1 / ns
    b = np.where(ns > 1, n1 * n0 / (ns ** 2 * np.maximum(ns - 1, 1)), 0.0)
    E = a @ m
    V = (b[:, None] * m * (ns[:, None] - m)).sum(0)
    return E, V, len(us), int(((n1 > 0) & (n0 > 0)).sum())


def zstat(G, E, sdV):
    Z = (G - E[:, None]) / sdV[:, None]
    Z[~np.isfinite(Z)] = 0
    return Z


def run_variant(strata, seed, keep_r3):
    E, V, ns_, ninf = strat_moments(strata)
    sdV = np.sqrt(V); sdV[sdV <= 0] = np.inf
    z = zstat((X.T @ y[:, None]).astype(np.float64), E, sdV)[:, 0]
    Yp = dc.strat_perms(M["y"], strata, P_PERM, seed).astype(np.float32)
    maxabs = np.zeros(P_PERM); mbar_rare = np.zeros(P_PERM); mbar_all = np.zeros(P_PERM)
    r3 = {"top30_rare_enr": [], "top12_rare_dep": [], "top70_enr": []}
    ridx = np.nonzero(rare_mask)[0]
    for c0 in range(0, P_PERM, CH):
        c1 = min(P_PERM, c0 + CH)
        Zp = zstat((X.T @ Yp[:, c0:c1]).astype(np.float64), E, sdV)
        maxabs[c0:c1] = np.abs(Zp).max(0)
        mbar_rare[c0:c1] = Zp[rare_mask].mean(0); mbar_all[c0:c1] = Zp.mean(0)
        if keep_r3 and c0 < NR3:
            for jj in range(c0, min(c1, NR3)):
                col = Zp[:, jj - c0]; zr = col[ridx]
                r3["top30_rare_enr"].append(ridx[np.argsort(-zr, kind="stable")[:30]])
                r3["top12_rare_dep"].append(ridx[np.argsort(zr, kind="stable")[:12]])
                r3["top70_enr"].append(np.argsort(-col, kind="stable")[:70])
        del Zp
    srt = np.sort(maxabs)
    cnt_ge = P_PERM - np.searchsorted(srt, np.abs(z) - 1e-12, side="left")
    padj = (1 + cnt_ge) / (1 + P_PERM)
    out = {"z": z, "padj": padj, "maxabs": maxabs, "mbar_rare_null": mbar_rare, "mbar_all_null": mbar_all,
           "E": E, "V": V, "n_strata": ns_, "n_informative_strata": ninf, "Yp200": Yp[:, :NR3] if keep_r3 else None}
    out.update({k: np.array(v) for k, v in r3.items()})
    return out


def two_sided(obs, null):
    return float(min(1.0, 2 * min((1 + (null >= obs).sum()) / (1 + len(null)), (1 + (null <= obs).sum()) / (1 + len(null)))))


strA = M["strata"].astype(np.int64)
strB = strA * 2 + (rich_resid > np.median(rich_resid)).astype(np.int64)
res = {"start_utc": START, "frozen_plan": "results/statistics/D13_frozen_plan.md", "P": P_PERM, "n_scan": int(p),
       "n_rare": int(rare_mask.sum())}
V = {}
for nm, st, sd in (("S-A", strA, 2026121310), ("S-B", strB, 2026121311)):
    t1 = time.time()
    V[nm] = run_variant(st, sd, keep_r3=(nm == "S-A"))
    O = V[nm]; z = O["z"]
    mr = float(z[rare_mask].mean()); ma = float(z.mean())
    sig = np.nonzero(O["padj"] <= 0.05)[0]
    res[nm] = {"n_strata": O["n_strata"], "n_informative_strata": O["n_informative_strata"],
               "maxT_null_q95": float(np.percentile(O["maxabs"], 95)), "maxT_null_q99": float(np.percentile(O["maxabs"], 99)),
               "max_abs_z_real": float(np.abs(z).max()), "n_FWER_sig_0.05": int(len(sig)),
               "n_FWER_sig_0.10": int((O["padj"] <= 0.10).sum()),
               "Mbar_rare_real": mr, "Mbar_rare_null_mean": float(O["mbar_rare_null"].mean()),
               "Mbar_rare_null_sd": float(O["mbar_rare_null"].std()), "p_Mbar_rare_two_sided": two_sided(mr, O["mbar_rare_null"]),
               "Mbar_all_real": ma, "Mbar_all_null_mean": float(O["mbar_all_null"].mean()),
               "Mbar_all_null_sd": float(O["mbar_all_null"].std()), "p_Mbar_all_two_sided": two_sided(ma, O["mbar_all_null"]),
               "mean_z_rare_by_sign": {"frac_z_gt_0_rare": float((z[rare_mask] > 0).mean()),
                                       "frac_z_lt_0_rare": float((z[rare_mask] < 0).mean())},
               "CS_enr_rare_z": {"mean": float(z[CSe_r].mean()), "min": float(z[CSe_r].min()), "max": float(z[CSe_r].max()),
                                 "n_FWER_sig": int((O["padj"][CSe_r] <= 0.05).sum())},
               "CS_enr_all_n_FWER_sig": int((O["padj"][CSe] <= 0.05).sum()),
               "CS_dep_all_n_FWER_sig": int((O["padj"][CSd] <= 0.05).sum()),
               "seconds": round(time.time() - t1, 1)}
    print(nm, json.dumps(res[nm]), flush=True)
zA, zB = V["S-A"]["z"], V["S-B"]["z"]
res["corr_zA_zB_rare"] = float(np.corrcoef(zA[rare_mask], zB[rare_mask])[0, 1])
res["Mbar_rare_attenuation_B_vs_A"] = float(1 - res["S-B"]["Mbar_rare_real"] / res["S-A"]["Mbar_rare_real"]) if res["S-A"]["Mbar_rare_real"] != 0 else None
# ---- direct label test of the sample property rich_resid (stratified perms within S-A strata) ----
Yr = dc.strat_perms(M["y"], strA, P_PERM, 2026121312)
obs = float(rich_resid @ M["y"]); nul = rich_resid @ Yr
yb = M["y"] == 1
res["rich_resid_label_test"] = {"mean_T1D": float(rich_resid[yb].mean()), "mean_neg": float(rich_resid[~yb].mean()),
                                "sd_all": float(rich_resid.std()),
                                "std_mean_diff": float((rich_resid[yb].mean() - rich_resid[~yb].mean()) / rich_resid.std()),
                                "stratified_z": float((obs - nul.mean()) / nul.std()), "p_two_sided": two_sided(obs, nul)}
del Yr
# ---- per-motif table (top 150 by |zA|, plus all CS and all FWER-sig in either variant) ----
cT = (X.T @ M["y"].astype(np.float32)).astype(int); cN = wc[scan] - cT
top = set(np.argsort(-np.abs(zA))[:150].tolist()) | set(np.argsort(-np.abs(zB))[:50].tolist()) | set(CSe.tolist()) | set(CSd.tolist())
sigA = np.nonzero(V["S-A"]["padj"] <= 0.05)[0]; sigB = np.nonzero(V["S-B"]["padj"] <= 0.05)[0]
top |= set(sigA.tolist()) | set(sigB.tolist())
# ---- HLA sensitivity for FWER-significant motifs (either variant) + pooled CS_enr_rare carriage ----
mk3 = M["mk"]["DR3_any(DRB1*03)"]; mk4 = M["mk"]["DR4_any(DRB1*04)"]
drg = np.where((mk3 == -1) | (mk4 == -1), 4, (mk3 == 1).astype(int) + 2 * (mk4 == 1).astype(int))
strH = strA * 10 + drg
hla_targets = sorted(set(sigA.tolist()) | set(sigB.tolist()))
Xh = X[:, hla_targets] if hla_targets else np.zeros((n, 0), np.float32)
pooled = (X[:, CSe_r].sum(1) > 0).astype(np.float32)
Xh = np.column_stack([Xh, pooled]) if Xh.size else pooled[:, None]


def strat_z_cols(Xc, strata, Ycols):
    us, inv = np.unique(strata, return_inverse=True)
    S = np.zeros((len(us), n)); S[inv, np.arange(n)] = 1
    ns = S.sum(1); n1 = S @ M["y"]; n0 = ns - n1; m = S @ Xc
    E = (n1 / ns) @ m; Vv = ((np.where(ns > 1, n1 * n0 / (ns ** 2 * np.maximum(ns - 1, 1)), 0))[:, None] * m * (ns[:, None] - m)).sum(0)
    sd = np.sqrt(Vv); sd[sd <= 0] = np.inf
    return (Xc.T @ Ycols - E[:, None]) / sd[:, None]


YH = dc.strat_perms(M["y"], strH, P_PERM, 2026121313)
zH_obs = strat_z_cols(Xh.astype(float), strH, M["y"][:, None])[:, 0]
zH_null = strat_z_cols(Xh.astype(float), strH, YH)
pH = [(1 + (np.abs(zH_null[k]) >= abs(zH_obs[k]) - 1e-12).sum()) / (1 + P_PERM) for k in range(len(zH_obs))]
neg = M["y"] == 0
hla_rows = []
names = [dc.kmer_str(int(scan[j])) for j in hla_targets] + ["POOLED_any_CS_enr_rare"]
for k, nm in enumerate(names):
    xv = Xh[:, k] > 0
    row = {"motif": nm, "z_SA_x_DR3DR4": float(zH_obs[k]), "p_unadj_two_sided": float(pH[k]),
           "carriers_T1D": int(xv[~neg].sum()), "carriers_neg": int(xv[neg].sum())}
    for mkn in dc.CHECK_MARKERS:
        v = M["mk"][mkn]; s = neg & (v != -1)
        a = int((xv & s & (v == 1)).sum()); b = int((xv & s & (v == 0)).sum())
        c = int((~xv & s & (v == 1)).sum()); d = int((~xv & s & (v == 0)).sum())
        orr, pf = fisher_exact([[a, b], [c, d]])
        row[f"neg_{mkn.split('(')[0]}_carrier[mk+,mk-]"] = [a, b]; row[f"neg_{mkn.split('(')[0]}_OR"] = float(orr)
        row[f"neg_{mkn.split('(')[0]}_p"] = float(pf)
    if neg.any():
        row["neg_subgroups_carriers"] = {g: int((xv & (M["group"] == g)).sum()) for g in ["CTRL", "FDR", "SDR"]}
        row["neg_subgroup_sizes"] = {g: int((M["group"] == g).sum()) for g in ["CTRL", "FDR", "SDR"]}
    hla_rows.append(row)
res["HLA_and_subgroup_sensitivity"] = hla_rows
# ---- write outputs ----
cs_set_e = set(CSe.tolist()); cs_set_d = set(CSd.tolist())
with open(os.path.join(RES, "D13_scan_top_motifs.tsv"), "w") as fh:
    fh.write("kmer\tglobal_carriers\tcarriers_T1D\tcarriers_neg\tz_SA\tpFWER_SA\tz_SB\tpFWER_SB\trare_19_90\tD09_CS\n")
    for j in sorted(top, key=lambda j: -abs(zA[j])):
        tag = "CS_enr" if j in cs_set_e else ("CS_dep" if j in cs_set_d else "")
        fh.write(f"{dc.kmer_str(int(scan[j]))}\t{int(wc[scan[j]])}\t{cT[j]}\t{cN[j]}\t{zA[j]:.3f}\t{V['S-A']['padj'][j]:.4f}\t"
                 f"{zB[j]:.3f}\t{V['S-B']['padj'][j]:.4f}\t{int(rare_mask[j])}\t{tag}\n")
res["FWER_sig_SA"] = [{"kmer": dc.kmer_str(int(scan[j])), "carriers_T1D": int(cT[j]), "carriers_neg": int(cN[j]),
                       "z_SA": float(zA[j]), "pFWER_SA": float(V["S-A"]["padj"][j]), "z_SB": float(zB[j]),
                       "pFWER_SB": float(V["S-B"]["padj"][j])} for j in sigA]
res["FWER_sig_SB"] = [{"kmer": dc.kmer_str(int(scan[j])), "z_SB": float(zB[j]), "pFWER_SB": float(V["S-B"]["padj"][j])} for j in sigB]
extra = np.unique(np.r_[scan[sigA], scan[sigB], scan[np.argsort(-np.abs(zA))[:20]], scan[np.argsort(-np.abs(zB))[:20]]]).astype(np.int64)
np.save(os.path.join(WORK, "d13_extra_targets.npy"), extra)
np.savez_compressed(os.path.join(WORK, "d13_scan_arrays.npz"), zA=zA, zB=zB, padjA=V["S-A"]["padj"], padjB=V["S-B"]["padj"],
                    maxA=V["S-A"]["maxabs"], maxB=V["S-B"]["maxabs"], mbarA=V["S-A"]["mbar_rare_null"], mbarB=V["S-B"]["mbar_rare_null"],
                    r3_top30=V["S-A"]["top30_rare_enr"], r3_top12dep=V["S-A"]["top12_rare_dep"], r3_top70=V["S-A"]["top70_enr"],
                    Yp200=V["S-A"]["Yp200"], strA=strA, strB=strB, scan=scan, cT=cT, CSe=CSe, CSd=CSd)
import resource
res["peak_rss_MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
res["seconds_total"] = round(time.time() - T0, 1)
res["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
with open(os.path.join(RES, "D13_scan_results.json"), "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps({k: res[k] for k in ["corr_zA_zB_rare", "Mbar_rare_attenuation_B_vs_A", "rich_resid_label_test", "FWER_sig_SA",
                                      "FWER_sig_SB", "seconds_total", "peak_rss_MB"]}, indent=1))
