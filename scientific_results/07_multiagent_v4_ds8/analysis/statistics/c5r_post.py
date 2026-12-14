"""C5r post-processing (V4 DS8, D19). Frozen plan: /workspace/work/statistics/c5_plan_FROZEN.md (2026-12-06T02:02:00Z).
Readouts, frozen categories, maxT families, PC1, sensitivity analyses, cell balance (study group DISPLAY only),
HLA characterisation of primary up-hits, and the secondary C5-2 (DQ8-anchored) steps B-D.
Reads c5r_cache/c5r_screen_final.npz (written by c5r_screen.py); does not modify inherited files.
"""
import csv
import json
import os
import sys

import numpy as np
from scipy import stats

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE3 = os.path.join(WORK, "c3r_cache")
OUT = os.path.join(WORK, "c5r_cache")
sys.path.insert(0, WORK)
import c1x_common as cc  # noqa: E402

SEED5 = 20261206
THR = [3.090, 3.719, 4.265]
TP = 1
LOG = open(os.path.join(WORK, "c5r_post.log"), "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


S = np.load(os.path.join(OUT, "c5r_screen_final.npz"))
DES = json.load(open(os.path.join(OUT, "c5r_design.json")))
fam = np.load(os.path.join(CACHE3, "c3r_fam_full.npz"))
occ_all = fam["occ"].astype(np.int64)
idx = fam["idx"]
motif, dom = fam["motif"], fam["dom"]
starts = np.zeros(len(occ_all) + 1, np.int64)
np.cumsum(occ_all, out=starts[1:])
fbin_all = np.digitize(occ_all, [20, 50, 100, 300])
CI = S["conv_index"]
NF = len(CI)
with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    meta = list(csv.DictReader(fh))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
N = len(meta)
y = np.array([m["label_positive"] == "True" for m in meta]).astype(float)
assert np.array_equal(y, S["y"])
age = np.array([float(m["age"]) for m in meta])
sex = np.array([m["sex"] for m in meta])
grp = np.array([m["study_group_description"] for m in meta])  # DISPLAY ONLY
batch = np.array([float(s["frac_nonproductive_like"]) > 0.01 for s in summ])
rep = np.load(os.path.join(CACHE3, "c3r_rep_full.npz"))
lognr = np.log10(rep["n_rare"].astype(float))
Bk = np.load(os.path.join(WORK, "c5_cache_binburden.npy")).astype(np.float64)
Btot = Bk.sum(0)
w = Bk / Bk.sum(1, keepdims=True)
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
hla = [{L: cc.parse_hla(m[L]) for L in LOCI} for m in meta]


def status(pred):
    st = [cc.carriage(h["DQB1"], pred) for h in hla]
    return np.array([s is not None for s in st]), np.array([1.0 if s is True else 0.0 for s in st])


det602, car602 = status(lambda a: a == 602)
det302, car302 = status(lambda a: a == 302)
det201, car201 = status(lambda a: a == 201)
M0, cellAB, cellA = S["M0"], S["cellAB"], S["cellA"]
out = dict(plan="c5_plan_FROZEN.md frozen 2026-12-06T02:02:00Z", design_summary={})
for k, v in DES["design"].items():
    out["design_summary"][k] = {kk: vv for kk, vv in v.items() if kk != "cells"}

# ---------------- global readouts ----------------
KEYS = ["P_adj", "P_un", "S1_adj", "S2_adj", "S3_adj", "S3_un", "S4_adj", "PC1_adj", "DQ8_adj"]
R = {}


def readout(key):
    cnt = S[key + "_cnt"]
    B = cnt.shape[0] - 1
    r = dict(B=B)
    for t, th in enumerate(THR):
        for d, nm in ((0, "up"), (1, "dn")):
            o = int(cnt[0, t, d])
            nl = cnt[1:, t, d]
            r[f"N_{nm}_{th}"] = dict(obs=o, null_mean=float(nl.mean()), null_sd=float(nl.std()),
                                     q025=float(np.percentile(nl, 2.5)), q975=float(np.percentile(nl, 97.5)),
                                     p=float((1 + (nl >= o).sum()) / (B + 1)),
                                     fdr_plugin=float(nl.mean() / o) if o else None)
    ss = S[key + "_ss"] / NF
    r["mean_z2"] = dict(obs=float(ss[0]), null_mean=float(ss[1:].mean()), q975=float(np.percentile(ss[1:], 97.5)),
                        p=float((1 + (ss[1:] >= ss[0]).sum()) / (B + 1)))
    Tb = np.maximum(S[key + "_max"][1:], -S[key + "_min"][1:])
    z = S["z_" + key].astype(np.float64)
    Ts = np.sort(Tb)
    az = np.abs(z)
    cand = np.flatnonzero(az >= Ts[0])
    padj = np.ones(NF)
    padj[cand] = (1 + (B - np.searchsorted(Ts, az[cand], side="left"))) / (B + 1)
    obsT = float(az.max())
    r["maxT"] = dict(obs=obsT, null_q95=float(np.percentile(Tb, 95)),
                     p_global=float((1 + (Tb >= obsT).sum()) / (B + 1)),
                     n_fwer=int((padj <= 0.05).sum()), n_fwer_up=int(((padj <= 0.05) & (z > 0)).sum()),
                     n_fwer_dn=int(((padj <= 0.05) & (z < 0)).sum()))
    return r, padj


PADJ = {}
for k in KEYS:
    R[k], PADJ[k] = readout(k)
    a = R[k][f"N_up_{THR[TP]}"]
    b = R[k][f"N_dn_{THR[TP]}"]
    p(f"{k:8s} B {R[k]['B']}: N_up(3.719) {a['obs']} vs {a['null_mean']:.1f} [{a['q025']:.0f}, {a['q975']:.0f}] p "
      f"{a['p']:.4f} | N_dn {b['obs']} vs {b['null_mean']:.1f} [{b['q025']:.0f}, {b['q975']:.0f}] p {b['p']:.4f} | "
      f"mean z2 {R[k]['mean_z2']['obs']:.4f} vs {R[k]['mean_z2']['null_mean']:.4f} p {R[k]['mean_z2']['p']:.4f} | "
      f"maxT {R[k]['maxT']['obs']:.2f} (null q95 {R[k]['maxT']['null_q95']:.2f}, p {R[k]['maxT']['p_global']:.3f}) "
      f"FWER fams {R[k]['maxT']['n_fwer']} (up {R[k]['maxT']['n_fwer_up']})")
    for th in (THR[0], THR[2]):
        a = R[k][f"N_up_{th}"]
        b = R[k][f"N_dn_{th}"]
        p(f"           t {th}: up {a['obs']} vs {a['null_mean']:.1f} p {a['p']:.4f}; dn {b['obs']} vs "
          f"{b['null_mean']:.1f} p {b['p']:.4f}")
out["readouts"] = R

# ---------------- frozen categories ----------------
prim = R["P_adj"][f"N_up_{THR[TP]}"]
pc1 = R["PC1_adj"]
pc1_pass = bool(pc1[f"N_up_{THR[TP]}"]["p"] < 0.05 or pc1["maxT"]["n_fwer"] >= 1)
if prim["p"] < 0.05:
    cat = "SUPPORTED"
elif pc1_pass:
    cat = "NOT DETECTED (WEAKENED)"
else:
    cat = "INCONCLUSIVE"
bound = prim["obs"] - prim["q025"]
quals = dict(HLA_S4=("not explained by DQ high-risk carriage" if R["S4_adj"][f"N_up_{THR[TP]}"]["p"] < 0.05
                     else "possibly HLA-mediated / not robust to HLA-risk stratification"),
             pairs_S1_p=R["S1_adj"][f"N_up_{THR[TP]}"]["p"], batch_S2_p=R["S2_adj"][f"N_up_{THR[TP]}"]["p"])
out["categories"] = dict(C5_1=cat, primary_p=prim["p"], PC1_pass=pc1_pass, informativeness_bound=bound,
                         qualifiers_if_supported=quals)
p(f"\nPRIMARY C5-1: N_up {prim['obs']} vs null {prim['null_mean']:.1f} [{prim['q025']:.0f}, {prim['q975']:.0f}], "
  f"p {prim['p']:.4f} -> {cat}; PC1 pass {pc1_pass}; bound obs - q2.5 = {bound:.1f}; qualifiers {quals}")
for k in ("P", "S1", "S2", "S3", "S4", "PC1", "DQ8"):
    d = DES["design"][k]
    p(f"R6/{k}: within-cell burden-outcome covariance Dtot {d['Dtot_obs']:.3e} (null sd {d['Dtot_null_sd']:.3e}, "
      f"two-sided p {d['Dtot_p_two_sided']:.4f}); informative +{d['informative_pos']} / -{d['informative_neg']}")

# ---------------- FWER families and top tables ----------------
fw_rows = []
for k in KEYS:
    for q in np.flatnonzero(PADJ[k] <= 0.05):
        f = int(CI[q])
        fw_rows.append(dict(analysis=k, fam_index=f, motif=motif[f].decode(), dominant=dom[f].decode(),
                            occ=int(occ_all[f]), z=float(S["z_" + k][q]), padj=float(PADJ[k][q]),
                            z_P_adj=float(S["z_P_adj"][q]), z_P_un=float(S["z_P_un"][q]),
                            z_S4=float(S["z_S4_adj"][q]), z_PC1=float(S["z_PC1_adj"][q]),
                            z_DQ8=float(S["z_DQ8_adj"][q])))
with open(os.path.join(RES, "c5_fwer_families.tsv"), "w", newline="") as fh:
    cols = ["analysis", "fam_index", "motif", "dominant", "occ", "z", "padj", "z_P_adj", "z_P_un", "z_S4", "z_PC1",
            "z_DQ8"]
    wr = csv.DictWriter(fh, cols, delimiter="\t")
    wr.writeheader()
    for r in fw_rows:
        wr.writerow(r)
p(f"\nFWER families per analysis: { {k: R[k]['maxT']['n_fwer'] for k in KEYS} }")
for r in fw_rows:
    if r["analysis"] in ("P_adj", "P_un", "S3_adj", "S3_un"):
        p(f"  FWER {r['analysis']} {r['motif']} occ {r['occ']} z {r['z']:.2f} padj {r['padj']:.4f} zPC1 {r['z_PC1']:.2f}"
          f" zDQ8 {r['z_DQ8']:.2f}")
zP = S["z_P_adj"].astype(np.float64)
top = []
for d, o in (("up", np.argsort(-zP)[:25]), ("dn", np.argsort(zP)[:25])):
    for rk, q in enumerate(o):
        f = int(CI[q])
        pres = np.zeros(N, bool)
        pres[idx[starts[f]:starts[f + 1]].astype(np.int64)] = True
        top.append(dict(list=f"P_adj_{d}", rank=rk + 1, fam_index=f, motif=motif[f].decode(), dominant=dom[f].decode(),
                        occ=int(occ_all[f]), z_P_adj=float(zP[q]), padj_P=float(PADJ["P_adj"][q]),
                        z_P_un=float(S["z_P_un"][q]), z_S3_adj=float(S["z_S3_adj"][q]),
                        z_S4_adj=float(S["z_S4_adj"][q]), z_PC1=float(S["z_PC1_adj"][q]),
                        z_DQ8=float(S["z_DQ8_adj"][q]),
                        occ_T1D=int(pres[y == 1].sum()), occ_NEG=int(pres[y == 0].sum()),
                        groups_DISPLAY=";".join(f"{g}:{int((pres & (grp == g)).sum())}/{int((grp == g).sum())}"
                                                for g in ("T1D", "CTRL", "FDR", "SDR"))))
with open(os.path.join(RES, "c5_top_families_EXPLORATORY.tsv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, list(top[0].keys()), delimiter="\t")
    wr.writeheader()
    for r in top:
        wr.writerow(r)
for r in top[:10]:
    p(f"  top up #{r['rank']} {r['motif']} occ {r['occ']} zP {r['z_P_adj']:.2f} padj {r['padj_P']:.3f} zUn "
      f"{r['z_P_un']:.2f} zS4 {r['z_S4_adj']:.2f} zPC1 {r['z_PC1']:.2f} zDQ8 {r['z_DQ8']:.2f} {r['groups_DISPLAY']}")
for r in top[25:30]:
    p(f"  top dn #{r['rank']} {r['motif']} occ {r['occ']} zP {r['z_P_adj']:.2f} padj {r['padj_P']:.3f} zUn "
      f"{r['z_P_un']:.2f} zS4 {r['z_S4_adj']:.2f} zPC1 {r['z_PC1']:.2f} zDQ8 {r['z_DQ8']:.2f} {r['groups_DISPLAY']}")

# ---------------- cell balance (primary cells) ----------------
bal = []
wsum = 0.0
acc = dict(age=0.0, sexF=0.0, batch=0.0, logB=0.0, lognr=0.0)
for c in np.unique(cellAB[cellAB >= 0]):
    m = cellAB == c
    m1, m0 = m & (y == 1), m & (y == 0)
    n1, n0 = int(m1.sum()), int(m0.sum())
    row = dict(cell=int(c), age_lo=DES["edges"][c // 2], age_hi=DES["edges"][c // 2 + 1], burden_half=int(c % 2),
               n_T1D=n1, n_NEG=n0)
    if n1 and n0:
        wc = n1 * n0 / (n1 + n0)
        wsum += wc
        dd = dict(age=age[m1].mean() - age[m0].mean(), sexF=(sex[m1] == "F").mean() - (sex[m0] == "F").mean(),
                  batch=batch[m1].mean() - batch[m0].mean(),
                  logB=np.log(Btot[m1]).mean() - np.log(Btot[m0]).mean(), lognr=lognr[m1].mean() - lognr[m0].mean())
        for kk in acc:
            acc[kk] += wc * dd[kk]
        row.update({f"diff_{kk}": round(float(v), 4) for kk, v in dd.items()})
    row["groups_DISPLAY"] = ";".join(f"{g}:{int((m & (grp == g)).sum())}" for g in ("T1D", "CTRL", "FDR", "SDR"))
    bal.append(row)
cmh = {k: float(v / wsum) for k, v in acc.items()}
out["cell_balance_CMH_weighted_T1D_minus_NEG"] = cmh
with open(os.path.join(RES, "c5_cell_balance.tsv"), "w", newline="") as fh:
    keys = ["cell", "age_lo", "age_hi", "burden_half", "n_T1D", "n_NEG", "diff_age", "diff_sexF", "diff_batch",
            "diff_logB", "diff_lognr", "groups_DISPLAY"]
    wr = csv.DictWriter(fh, keys, delimiter="\t")
    wr.writeheader()
    for r in bal:
        wr.writerow({k: r.get(k, "") for k in keys})
p(f"\nprimary cells: CMH-weighted within-cell differences T1D-NEG: {cmh}")
p(f"cell sizes: min {min(r['n_T1D'] + r['n_NEG'] for r in bal)}, min T1D {min(r['n_T1D'] for r in bal)}, "
  f"min NEG {min(r['n_NEG'] for r in bal)}")
gd = {g: int(((grp == g) & M0).sum()) for g in ("CTRL", "FDR", "SDR")}
p(f"M0 negatives by study group (DISPLAY): {gd}")


# ---------------- helpers for aggregate loads ----------------
def load_vec(F):
    """Burden-adjusted load L_i = sum_{f in F} r_fi (F = global family indices)."""
    F = np.asarray(F, np.int64)
    if len(F) == 0:
        return np.zeros(N), np.zeros(N)
    cnt = np.bincount(np.concatenate([idx[starts[f]:starts[f + 1]] for f in F]).astype(np.int64),
                      minlength=N).astype(float)
    e = np.zeros(N)
    for k in range(5):
        sk = occ_all[F][fbin_all[F] == k].sum()
        e += sk * w[k]
    return cnt - e, cnt


def exact_z(L, lab, mask, cell):
    cm = np.where(mask, cell, -1)
    T, V = 0.0, 0.0
    for c in np.unique(cm[cm >= 0]):
        m = cm == c
        Nc, m1 = m.sum(), lab[m].sum()
        if 0 < m1 < Nc:
            T += (L[m] * (lab[m] - m1 / Nc)).sum()
            V += m1 * (Nc - m1) / (Nc * (Nc - 1.0)) * ((L[m] - L[m].mean()) ** 2).sum()
    return T / np.sqrt(V) if V > 0 else np.nan, T, V


def perm_T(L, lab, mask, cell, B, seed):
    cm = np.where(mask, cell, -1)
    inf = np.zeros(N, bool)
    pc = np.zeros(N)
    for c in np.unique(cm[cm >= 0]):
        m = cm == c
        m1 = lab[m].sum()
        pc[m] = m1 / m.sum()
        if 0 < m1 < m.sum():
            inf |= m
    rng = np.random.default_rng(seed)
    order0 = np.lexsort((np.arange(N), cm))
    Tb = np.empty(B)
    for b in range(B):
        ob = np.lexsort((rng.random(N), cm))
        yb = np.empty(N)
        yb[ob] = lab[order0]
        Tb[b] = (L * (yb - pc) * inf).sum()
    return Tb, inf


# ---------------- HLA characterisation of primary up-hits (descriptive) ----------------
H = CI[np.flatnonzero(zP >= THR[TP])]
negM = M0 & (y == 0)
hl = {}
LH, _ = load_vec(H)
for nm, det, car in (("DQ8_0302", det302, car302), ("DQB1_0201", det201, car201), ("DQB1_0602", det602, car602)):
    zH = exact_z(LH, car, negM & det, cellAB)[0]
    nullz = []
    for b in range(1, 21):
        Fb = CI[S["nullhits_f"][S["nullhits_b"] == b]]
        Lb, _ = load_vec(Fb)
        nullz.append(exact_z(Lb, car, negM & det, cellAB)[0])
    hl[nm] = dict(z_obs=float(zH), null_hitsets_median=float(np.median(nullz)), null_min=float(np.min(nullz)),
                  null_max=float(np.max(nullz)))
    p(f"HLA char. of primary up-hits (|H| {len(H)}) among M0 negatives: {nm} load z {zH:.2f} (null hit-sets b1-20: "
      f"median {np.median(nullz):.2f}, range [{np.min(nullz):.2f}, {np.max(nullz):.2f}])")
out["hla_characterisation_primary_up_hits"] = dict(n_hits=int(len(H)), **hl,
                                                   null_hitset_sizes=[int((S["nullhits_b"] == b).sum())
                                                                      for b in range(1, 21)])
# label-free reference: H-load vs T1D in-sample is the primary itself; not re-tested.

# ---------------- C5-2 (secondary, DQ8 anchored) ----------------
zD = S["z_DQ8_adj"].astype(np.float64)
sel = np.flatnonzero((PADJ["DQ8_adj"] <= 0.05) & (zD > 0))
fallback = len(sel) < 10
if fallback:
    sel = np.argsort(-zD)[:10]
SF = CI[sel]
p(f"\nC5-2 step A/B: PC-DQ8 N_up p {R['DQ8_adj'][f'N_up_{THR[TP]}']['p']:.4f}, FWER fams "
  f"{R['DQ8_adj']['maxT']['n_fwer']} (up {R['DQ8_adj']['maxT']['n_fwer_up']}); |S| {len(SF)}; fallback {fallback}")
LS, cntS = load_vec(SF)
carM = M0 & det302 & (car302 == 1)
nonM = M0 & det302 & (car302 == 0)
c52 = dict(S_size=int(len(SF)), fallback_weak_anchor=bool(fallback))
TBS = {}
for nm, msk, off in (("carriers", carM, 5800), ("noncarriers", nonM, 5900)):
    zx, T, V = exact_z(LS, y, msk, cellA)
    Tb, inf = perm_T(LS, y, msk, cellA, 20000, SEED5 + off)
    TBS[nm] = (T, Tb, np.sqrt(V))
    pv = float((1 + (np.abs(Tb) >= abs(T)).sum()) / (len(Tb) + 1))
    # CMH-weighted within-stratum difference in L and in raw count
    cm = np.where(msk, cellA, -1)
    num = numc = den = 0.0
    for c in np.unique(cm[cm >= 0]):
        m = cm == c
        m1, m0 = m & (y == 1), m & (y == 0)
        if m1.any() and m0.any():
            wc = m1.sum() * m0.sum() / m.sum()
            num += wc * (LS[m1].mean() - LS[m0].mean())
            numc += wc * (cntS[m1].mean() - cntS[m0].mean())
            den += wc
    c52[nm] = dict(n=int(msk.sum()), informative_T1D=int((y[inf] == 1).sum()), informative_NEG=int((y[inf] == 0).sum()),
                   z_exact=float(zx), z_perm=float(T / Tb.std()), p_two_sided=pv, B=len(Tb), seed=SEED5 + off,
                   cmh_diff_L=float(num / den), cmh_diff_count=float(numc / den),
                   mean_count=float(cntS[msk].mean()))
    p(f"C5-2 {nm}: n {int(msk.sum())} (informative T1D {c52[nm]['informative_T1D']}, NEG "
      f"{c52[nm]['informative_NEG']}); z {zx:.3f} (perm-sd z {T / Tb.std():.3f}); two-sided p {pv:.4f}; CMH diff in "
      f"adjusted load {num / den:+.3f} families (raw count {numc / den:+.3f}; mean count {cntS[msk].mean():.2f})")
zc = TBS["carriers"][0] / TBS["carriers"][2]
zn = TBS["noncarriers"][0] / TBS["noncarriers"][2]
inter_null = TBS["carriers"][1] / TBS["carriers"][2] - TBS["noncarriers"][1] / TBS["noncarriers"][2]
pint = float((1 + (np.abs(inter_null) >= abs(zc - zn)).sum()) / (len(inter_null) + 1))
c52["interaction"] = dict(z_diff=float(zc - zn), p_two_sided=pint)
pC = c52["carriers"]["p_two_sided"]
c52["category"] = "SUPPORTED (secondary, nominal)" if pC < 0.05 else "NOT DETECTED"
c52["carrier_specific"] = bool(pC < 0.05 and pint < 0.05)
p(f"C5-2 interaction z_car - z_non {zc - zn:.3f}, p {pint:.4f}; category {c52['category']}; carrier-specific "
  f"{c52['carrier_specific']}")
# per-family exploratory
famrows = []
for q, f in zip(sel, SF):
    Lf, cf = load_vec([f])
    zcar = exact_z(Lf, y, carM, cellA)[0]
    znon = exact_z(Lf, y, nonM, cellA)[0]
    zneg = exact_z(Lf, car302, negM & det302, cellAB)[0]
    pres = cf > 0
    famrows.append(dict(fam_index=int(f), motif=motif[f].decode(), dominant=dom[f].decode(), occ=int(occ_all[f]),
                        z_DQ8_all=float(zD[q]), padj_DQ8=float(PADJ["DQ8_adj"][q]), z_DQ8_negatives_only=float(zneg),
                        z_T1D_within_carriers=float(zcar), z_T1D_within_noncarriers=float(znon),
                        z_P_adj=float(zP[q]), occ_carriers=int(pres[carM].sum()), n_carriers=int(carM.sum()),
                        occ_noncarriers=int(pres[nonM].sum()), n_noncarriers=int(nonM.sum())))
pz = np.array([2 * stats.norm.sf(abs(r["z_T1D_within_carriers"])) for r in famrows])
qv = cc.bh(pz)
for r, a_, b_ in zip(famrows, pz, qv):
    r["p_within_carriers_normal"] = float(a_)
    r["bh_q_within_S"] = float(b_)
with open(os.path.join(RES, "c5_c52_families_EXPLORATORY.tsv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, list(famrows[0].keys()), delimiter="\t")
    wr.writeheader()
    for r in famrows:
        wr.writerow(r)
c52["per_family_min_bh_q"] = float(np.min(qv))
c52["per_family_n_bh_q_lt_0.1"] = int((qv < 0.1).sum())
c52["S_families_median_z_DQ8_negatives_only"] = float(np.median([r["z_DQ8_negatives_only"] for r in famrows]))
c52["S_families_median_occ"] = float(np.median([r["occ"] for r in famrows]))
p(f"C5-2 S families: median occ {c52['S_families_median_occ']}, median DQ8 z among negatives only "
  f"{c52['S_families_median_z_DQ8_negatives_only']:.2f}; per-family within-carrier min BH q {np.min(qv):.3f}, "
  f"n q<0.1 {(qv < 0.1).sum()}")
for r in sorted(famrows, key=lambda r: -r["z_DQ8_all"])[:12]:
    p(f"  S {r['motif']} occ {r['occ']} zDQ8 {r['z_DQ8_all']:.2f} (neg-only {r['z_DQ8_negatives_only']:.2f}) "
      f"zT1D|car {r['z_T1D_within_carriers']:.2f} |non {r['z_T1D_within_noncarriers']:.2f} occ car "
      f"{r['occ_carriers']}/{r['n_carriers']} non {r['occ_noncarriers']}/{r['n_noncarriers']}")
out["C5_2"] = c52
with open(os.path.join(RES, "c5_readouts.json"), "w") as fh:
    json.dump(out, fh, indent=1)
p("DONE c5r_post")
