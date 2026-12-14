"""C3s H1 primary readouts from the cached real-label screen (V4 DS8, D13). Frozen plan sections 4-6
(/workspace/work/statistics/c3_plan_FROZEN.md). Reads c3r_screen_final.npz (never re-runs the screen).
Pre-committed interpretation details (written before any real-label summary was computed):
 - Primary tests: N_up / N_dn at t = 3.719 on FAM_CONV for H1-M and H1-C; p = (1+#{b: null_b >= obs})/(B+1);
   Holm over the 4 p-values.
 - PC1 pass: up-count p at t = 3.719 on FAM_CONV < 0.05, or >= 1 FAM_CONV family with two-sided maxT adjusted p <= 0.05.
 - maxT: T_b = max_f |z_f| over the analysed family set for null replicate b (rows 1..B); adjusted p_f =
   (1+#{b: T_b >= |z_f|})/(B+1).
 - S2 FAM_LOOSE = FAM_CONV + loose-only (counts and sum z^2 add; max/min combine). Planned B = 200 -> first 200
   replicates (rows 1..200) are the frozen readout; all 500 reported as supplementary.
 - Informativeness statement (if WEAKENED): observed count minus null 2.5th percentile count, per test.
study_group_description is NOT read here.
"""
import csv
import json
import os

import numpy as np

from c3s_common import (CACHE, RES, SEED, THR, TPRIM, Logger, cc, fit_null, load_fam, load_screen, presence_matrix,
                        read_meta, zC_exact, zM_exact)

L = Logger("c3s_h1.log")
S = load_screen()
y = S["y"]
Z = S["Z"]
N = len(y)
assert N == 908 and int(y.sum()) == 298
fam = load_fam(("occ", "conv", "idx", "maxinc", "nmem", "L", "j", "motif", "dom"))
conv = fam["conv"]
MF = len(conv)
NCONV, NLONLY = int(conv.sum()), int((~conv).sum())
L(f"families: total {MF} FAM_CONV {NCONV} loose-only {NLONLY}")
assert MF == 2332205 and NCONV == 1729964
zs = {a: S["z_" + a] for a in ("M", "C", "PC", "S1")}
for a in zs:
    assert not np.isnan(zs[a]).any()
ANA = dict(M=500, C=500, PC=200, S1=200)
checks = {}

# ---------- 1. accumulator consistency: observed row 0 vs stored per-family z ----------
ok_all = True
for a in ANA:
    for sub, msk in (("conv", conv), ("lonly", ~conv)):
        zz = zs[a][msk]
        cnt0 = S[f"acc_{a}_{sub}_cnt"][0]
        mine = np.array([[(zz >= t).sum(), (zz <= -t).sum()] for t in THR])
        ok = (np.array_equal(mine, cnt0) and np.isclose(zz.max(), S[f"acc_{a}_{sub}_max"][0])
              and np.isclose(zz.min(), S[f"acc_{a}_{sub}_min"][0])
              and np.isclose((zz.astype(np.float64) ** 2).sum(), S[f"acc_{a}_{sub}_ss"][0], rtol=1e-6))
        ok_all &= bool(ok)
        L(f"check acc row0 vs z ({a},{sub}): {ok}")
checks["acc_row0_matches_z"] = ok_all

# ---------- 2. null model reproduction ----------
FIT = fit_null(Z, y, np.ones(N, bool))
d_p = float(np.max(np.abs(FIT["p"] - S["p_null"])))
checks["null_fit_max_abs_diff_p"] = d_p
L(f"null fit reproduced: converged {FIT['conv']} max|p - p_null| {d_p:.2e}")
assert d_p < 1e-8

# ---------- 3. float64 recomputation of z for a random family sample ----------
meta = read_meta()
ids = [m["repertoire_id"] for m in meta]
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
hla = [{Lc: cc.parse_hla(m[Lc]) for Lc in LOCI} for m in meta]
st602 = [cc.carriage(h["DQB1"], lambda a_: a_ == 602) for h in hla]
Dm = np.array([s is not None for s in st602])
hv = np.array([1.0 if s is True else 0.0 for s in st602])
pairs = list(csv.DictReader(open(os.path.join(RES, "c1_relatedness_top_pairs.tsv")), delimiter="\t"))[:3]
pos = {r: k for k, r in enumerate(ids)}
Km = np.ones(N, bool)
for r in pairs:
    Km[pos[r["rep_j"]]] = False
rng = np.random.default_rng(SEED + 9001)
samp = np.sort(rng.choice(MF, 3000, replace=False))
X = presence_matrix(fam, samp)
assert np.array_equal(X.sum(1), fam["occ"][samp])
dz = dict(M=np.max(np.abs(zM_exact(X, y) - zs["M"][samp])),
          C=np.max(np.abs(zC_exact(X, Z, y, FIT) - zs["C"][samp])),
          PC=np.max(np.abs(zM_exact(X, hv, Dm) - zs["PC"][samp])),
          S1=np.max(np.abs(zM_exact(X, y, Km) - zs["S1"][samp])))
checks["recompute_3000_families_max_abs_dz"] = {k: float(v) for k, v in dz.items()}
L("float64 recomputation (3000 random families) max |dz|:", {k: f"{v:.2e}" for k, v in dz.items()})
del X


# ---------- 4. readouts ----------
def get_acc(a, sub):
    if sub in ("conv", "lonly"):
        return dict(cnt=S[f"acc_{a}_{sub}_cnt"], mx=S[f"acc_{a}_{sub}_max"], mn=S[f"acc_{a}_{sub}_min"],
                    ss=S[f"acc_{a}_{sub}_ss"])
    c, l_ = get_acc(a, "conv"), get_acc(a, "lonly")
    return dict(cnt=c["cnt"] + l_["cnt"], mx=np.maximum(c["mx"], l_["mx"]), mn=np.minimum(c["mn"], l_["mn"]),
                ss=c["ss"] + l_["ss"])


def setmask(sub):
    return dict(conv=conv, lonly=~conv, loose=np.ones(MF, bool))[sub]


def pval(nul, obs):
    return float((1 + np.sum(nul >= obs)) / (len(nul) + 1))


def readout(a, sub, B=None):
    A = get_acc(a, sub)
    Bt = A["cnt"].shape[0] - 1
    B = Bt if B is None else B
    cnt, ss, mx, mn = A["cnt"][:B + 1], A["ss"][:B + 1], A["mx"][:B + 1], A["mn"][:B + 1]
    msk = setmask(sub)
    nfam = int(msk.sum())
    out = dict(analysis=a, set=sub, B=B, n_families=nfam, counts={})
    for t, th in enumerate(THR):
        for d, dn in enumerate(("up", "dn")):
            obs = int(cnt[0, t, d])
            nul = cnt[1:, t, d].astype(float)
            out["counts"][f"{dn}_{th}"] = dict(
                obs=obs, null_mean=float(nul.mean()), null_sd=float(nul.std(ddof=1)),
                null_q025=float(np.percentile(nul, 2.5)), null_q975=float(np.percentile(nul, 97.5)),
                p=pval(nul, obs), fdr_plugin=(float(nul.mean() / obs) if obs > 0 else None),
                obs_minus_null_q025=float(obs - np.percentile(nul, 2.5)))
    msq = ss / nfam
    out["mean_z2"] = dict(obs=float(msq[0]), null_mean=float(msq[1:].mean()), null_q975=float(np.percentile(msq[1:], 97.5)),
                          p=pval(msq[1:], msq[0]))
    T = np.maximum(mx[1:], -mn[1:])
    Tobs = max(mx[0], -mn[0])
    Ts = np.sort(T)
    zz = np.abs(zs[a][msk].astype(np.float64))
    padj = (1 + B - np.searchsorted(Ts, zz, side="left")) / (B + 1)
    fw = np.flatnonzero(msk)[padj <= 0.05]
    out["maxT"] = dict(obs_max_abs_z=float(Tobs), obs_max_z=float(mx[0]), obs_min_z=float(mn[0]),
                       null_T_q95=float(np.percentile(T, 95)), p_global=pval(T, Tobs), n_fwer=int(len(fw)),
                       min_padj=float(padj.min()))
    padj_full = np.full(MF, np.nan)
    padj_full[msk] = padj
    return out, fw, padj_full


R = {}
FW = {}
PADJ = {}
for a, sub, B in [("M", "conv", None), ("C", "conv", None), ("PC", "conv", None), ("S1", "conv", None),
                  ("M", "lonly", None), ("C", "lonly", None),
                  ("M", "loose", 200), ("C", "loose", 200), ("M", "loose", None), ("C", "loose", None),
                  ("PC", "loose", None), ("S1", "loose", None)]:
    key = f"{a}_{sub}_B{B if B else ANA[a]}"
    R[key], FW[key], PADJ[key] = readout(a, sub, B)
    c = R[key]["counts"]
    L(f"{key}: nfam {R[key]['n_families']} | " + " | ".join(
        f"{k}: obs {v['obs']} null {v['null_mean']:.1f} [{v['null_q025']:.0f},{v['null_q975']:.0f}] p {v['p']:.3f}"
        for k, v in c.items()))
    L(f"   mean z^2 obs {R[key]['mean_z2']['obs']:.4f} null {R[key]['mean_z2']['null_mean']:.4f} "
      f"p {R[key]['mean_z2']['p']:.3f} | maxT obs {R[key]['maxT']['obs_max_abs_z']:.3f} null q95 "
      f"{R[key]['maxT']['null_T_q95']:.3f} p {R[key]['maxT']['p_global']:.3f} n_FWER {R[key]['maxT']['n_fwer']}")

# ---------- 5. primary Holm ----------
tkey = f"{THR[TPRIM]}"
prim = [("H1-M", "up", R["M_conv_B500"]["counts"]["up_" + tkey]["p"]),
        ("H1-M", "dn", R["M_conv_B500"]["counts"]["dn_" + tkey]["p"]),
        ("H1-C", "up", R["C_conv_B500"]["counts"]["up_" + tkey]["p"]),
        ("H1-C", "dn", R["C_conv_B500"]["counts"]["dn_" + tkey]["p"])]
hp = cc.holm([x[2] for x in prim])
holm = [dict(estimand=e, direction=d, p_raw=p_, p_holm=float(h)) for (e, d, p_), h in zip(prim, hp)]
for h in holm:
    L(f"PRIMARY {h['estimand']} {h['direction']} t=3.719 FAM_CONV: p_raw {h['p_raw']:.4f} Holm {h['p_holm']:.4f}")

# ---------- 6. PC1 ----------
pc = R["PC_conv_B200"]
pc1_p = pc["counts"]["up_" + tkey]["p"]
pc1_fw = pc["maxT"]["n_fwer"]
PC1_pass = bool(pc1_p < 0.05 or pc1_fw >= 1)
L(f"PC1 (DQB1*06:02 carriage, FAM_CONV): up-count p {pc1_p:.4f}, FWER families {pc1_fw} -> pass {PC1_pass}")

# ---------- 7. PC2 ----------
TARGET = "CAWSRDSGSGNTIYF"
pc2 = json.load(open(os.path.join(CACHE, "c3r_pc2_full.json")))
L15 = fam["L"] == 15
pc2_out = []
for d in pc2:
    x = np.zeros((1, N))
    x[0, d["reps"]] = 1.0
    mot = (TARGET[:d["j"]] + "." + TARGET[d["j"] + 1:]).encode()
    hit = np.flatnonzero(L15 & (fam["motif"] == mot))
    rec = dict(j=d["j"], motif=mot.decode(), occ=d["occ"], maxinc=d["maxinc"], n_mem=d["n_mem"],
               z_M=float(zM_exact(x, y)[0]), z_C=float(zC_exact(x, Z, y, FIT)[0]),
               in_saved_set=bool(len(hit)), in_FAM_CONV=bool(len(hit) and conv[hit[0]]))
    if len(hit):
        f = int(hit[0])
        rec.update(fam_index=f, stored_z_M=float(zs["M"][f]), stored_z_C=float(zs["C"][f]),
                   padj_M_conv=float(PADJ["M_conv_B500"][f]) if conv[f] else None,
                   padj_M_loose500=float(PADJ["M_loose_B500"][f]))
    pc2_out.append(rec)
    L("PC2", rec)
pc2_expect = bool(min(r["z_M"] for r in pc2_out) <= -3.719)
pc2_atten = bool(np.mean([abs(r["z_C"]) for r in pc2_out]) < np.mean([abs(r["z_M"]) for r in pc2_out]))
L(f"PC2 expectation (marginal z <= -3.719 in >= 1): {pc2_expect}; attenuated under H1-C (mean |z|): {pc2_atten}")

# ---------- 8. categories (frozen section 5) ----------
D1 = json.load(open(os.path.join(RES, "c3_diag_labelfree.json")))["conv"]["D1_pass"]
cat = {}
for e in ("H1-M", "H1-C"):
    ph = [h["p_holm"] for h in holm if h["estimand"] == e]
    if e == "H1-M" and not D1:
        c_ = "INCONCLUSIVE (size-sensitive)" if min(ph) >= 0.05 else "SUPPORTED but size-sensitive"
    elif min(ph) < 0.05:
        dirs = [h["direction"] for h in holm if h["estimand"] == e and h["p_holm"] < 0.05]
        c_ = "SUPPORTED (" + ",".join(dirs) + ")"
    elif PC1_pass:
        c_ = "WEAKENED (informative null)"
    else:
        c_ = "INCONCLUSIVE (PC1 failed)"
    cat[e] = c_
cov_expl = []
for d in ("up", "dn"):
    pm = [h["p_holm"] for h in holm if h["estimand"] == "H1-M" and h["direction"] == d][0]
    pcn = [h["p_holm"] for h in holm if h["estimand"] == "H1-C" and h["direction"] == d][0]
    if pm < 0.05 and pcn >= 0.05:
        cov_expl.append(d)
inform = {f"{e}_{d}": R[k]["counts"][f"{d}_{tkey}"]["obs_minus_null_q025"]
          for e, k in (("H1-M", "M_conv_B500"), ("H1-C", "C_conv_B500")) for d in ("up", "dn")}
L(f"D1 pass {D1}; categories {cat}; covariate-explained marginal directions {cov_expl}; "
  f"informativeness (obs - null q2.5) {inform}")

# ---------- 9. family tables ----------
cols = ["fam_index", "L", "j", "motif", "dominant_member", "occ", "max_member_incidence", "n_mem", "FAM_CONV",
        "z_M", "z_C", "z_PC_DQB1_0602", "z_S1", "padjmaxT_M_conv", "padjmaxT_C_conv", "padjmaxT_M_loose500",
        "padjmaxT_C_loose500"]


def row(f):
    return [int(f), int(fam["L"][f]), int(fam["j"][f]), fam["motif"][f].decode(), fam["dom"][f].decode(),
            int(fam["occ"][f]), int(fam["maxinc"][f]), int(fam["nmem"][f]), int(conv[f]),
            f"{zs['M'][f]:.3f}", f"{zs['C'][f]:.3f}", f"{zs['PC'][f]:.3f}", f"{zs['S1'][f]:.3f}",
            f"{PADJ['M_conv_B500'][f]:.4f}", f"{PADJ['C_conv_B500'][f]:.4f}", f"{PADJ['M_loose_B500'][f]:.4f}",
            f"{PADJ['C_loose_B500'][f]:.4f}"]


fw_rows = []
for key, fl in FW.items():
    for f in fl:
        fw_rows.append([key] + row(f))
with open(os.path.join(RES, "c3_fwer_families.tsv"), "w") as fh:
    fh.write("\t".join(["analysis"] + cols) + "\n")
    for r_ in fw_rows:
        fh.write("\t".join(str(v) for v in r_) + "\n")
ci = np.flatnonzero(conv)
top = []
for a in ("M", "C"):
    zc = zs[a][ci]
    o = np.argsort(zc)
    for d, sel in (("up", o[::-1][:25]), ("dn", o[:25])):
        for rk, q in enumerate(sel):
            top.append([f"{a}_{d}", rk + 1] + row(ci[q]))
with open(os.path.join(RES, "c3_top_families_EXPLORATORY.tsv"), "w") as fh:
    fh.write("\t".join(["list", "rank"] + cols) + "\n")
    for r_ in top:
        fh.write("\t".join(str(v) for v in r_) + "\n")
L(f"FWER-significant families per analysis: {{{', '.join(f'{k}: {len(v)}' for k, v in FW.items())}}}")
for r_ in fw_rows[:60]:
    L("FWER", r_)

out = dict(checks=checks, readouts=R, primary_holm=holm, PC1=dict(up_count_p=pc1_p, n_fwer=pc1_fw, pass_=PC1_pass),
           PC2=dict(families=pc2_out, expectation_met=pc2_expect, attenuated_under_C=pc2_atten), D1_pass=D1,
           categories=cat, covariate_explained_directions=cov_expl, informativeness_obs_minus_null_q025=inform,
           fwer_counts={k: int(len(v)) for k, v in FW.items()})
with open(os.path.join(RES, "c3_h1_readouts.json"), "w") as fh:
    json.dump(out, fh, indent=1)
L(f"DONE c3s_h1 {L.el():.0f}s")
