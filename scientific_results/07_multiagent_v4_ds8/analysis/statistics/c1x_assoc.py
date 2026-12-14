"""C1x H1/H2 association, H3 block LRTs, H3c interactions, H5 group display and sensitivity analyses (V4 DS8, D3).

Frozen plan: /workspace/work/statistics/c1x_plan_FROZEN.md (sections 4, 6, 7).
Statistical unit: repertoire. OLS with HC3 SEs (feature standardised by full-sample SD ~ label + covariates).
Independence of repertoires is ASSUMED (family structure unrecoverable) - limitation.
"""
import json
import os
import sys
import time

import numpy as np
from scipy import stats

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402

LOG = open(os.path.join(cm.WORK, "c1x_assoc.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


D = cm.load_all()
N, y, grp, age = D["N"], D["y"].astype(float), D["grp"], D["age"]

# ---------------- feature definitions ----------------
FEAT = {}   # name -> (values, family, scale)
FEAT["mean_len_pl"] = (D["H1_scalar"]["mean_len_pl"], "H1_primary", "raw")
for k, nm in enumerate(D["LEN"]["names"]):
    FEAT[nm] = (D["LEN"]["logit"][:, k], "F1_H1sec", "logit")
for nm in ["sd_len_pl", "mean_len_pl_VJadj", "mean_len_pl_templw"]:
    FEAT[nm] = (D["H1_scalar"][nm], "F1_H1sec", "raw")
for k, nm in enumerate(D["AA"]["names"]):
    FEAT[nm] = (D["AA"]["logit"][:, k], "F1_H1sec", "logit")
for nm in ["kd_hydrophobicity_central", "net_charge_central", "aromatic_frac_central"]:
    FEAT[nm] = (D["H1_scalar"][nm], "F1_H1sec", "raw")
for k, nm in enumerate(D["VF"]["names"]):
    FEAT["Vfam_" + nm if not nm.startswith("Vfam_") else nm] = (D["VF"]["logit"][:, k], "F2_H2", "logit")
for k, nm in enumerate(D["J"]["names"]):
    FEAT[("J_" + nm) if not nm.startswith("J_") else nm] = (D["J"]["logit"][:, k], "F2_H2", "logit")
for k, nm in enumerate(D["VG"]["names"]):
    FEAT[("Vgene_" + nm) if not nm.startswith("Vgene_") else nm] = (D["VG"]["logit"][:, k], "F3_H2gene", "logit")
FEAT["mean_len_allrows_S7"] = (D["junction_len_mean_allrows"], "S7_sens", "raw")
FAMILIES = ["H1_primary", "F1_H1sec", "F2_H2", "F3_H2gene"]
p("features per family:", {f: sum(1 for v in FEAT.values() if v[1] == f) for f in FAMILIES + ["S7_sens"]})
SD = {k: float(np.std(v[0], ddof=1)) for k, v in FEAT.items()}
# raw-scale fractions for display
RAWFRAC = {}
for blk, pre in [("LEN", ""), ("AA", ""), ("VF", "Vfam_"), ("J", "J_"), ("VG", "Vgene_")]:
    for k, nm in enumerate(D[blk]["names"]):
        key = nm if (nm.startswith(pre) or pre == "") else pre + nm
        RAWFRAC[key] = D[blk]["frac"][:, k]


def covmat(rows, model):
    cols = []
    if model in ("M1", "M2"):
        kn = cm.age_knots(age[rows])
        cols.append(cm.rcs_basis(age[rows], kn))
        cols.append(np.column_stack([D["sexF"][rows], D["sexNA"][rows], D["log_nrows"][rows],
                                     D["log_templates"][rows], D["batch"][rows]]))
    if model == "M2":
        cols.append(D["HLA"][rows])
    return np.column_stack(cols) if cols else np.zeros((len(rows), 0))


def fit_label(rows, model, fname, extra=None, coef="label"):
    x = FEAT[fname][0][rows]
    z = (x - np.mean(FEAT[fname][0])) / SD[fname]
    X = np.column_stack([np.ones(len(rows)), y[rows], covmat(rows, model)] + ([extra] if extra is not None else []))
    b, se, df, keep = cm.ols_hc3(z, X)
    if coef == "label":
        idx = keep.index(1)
    else:  # last column (interaction)
        assert keep[-1] == X.shape[1] - 1
        idx = len(keep) - 1
    tq = stats.t.ppf(0.975, df)
    pv = 2 * stats.t.sf(abs(b[idx] / se[idx]), df)
    return dict(beta_sd=b[idx], se=se[idx], lo=b[idx] - tq * se[idx], hi=b[idx] + tq * se[idx], p=pv,
                beta_raw=b[idx] * SD[fname], n=len(rows), n_pos=int(y[rows].sum()), df=df)


ALL = np.arange(N)
SUBSETS = {
    "pooled_T1D_vs_NEG": ALL,
    "T1D_vs_CTRL": np.flatnonzero((grp == "T1D") | (grp == "CTRL")),
    "T1D_vs_FDR": np.flatnonzero((grp == "T1D") | (grp == "FDR")),
    "S1_nonbatch": np.flatnonzero(D["batch"] == 0),
    "S3_HLA_complete": np.flatnonzero(D["hla_allempty"] == 0),
    "S4_age_lt18": np.flatnonzero(age < 18),
    "S4_age_ge18": np.flatnonzero(age >= 18),
}
drop2 = np.ones(N, bool)
for i, j in D["pairs"]:
    drop2[j] = False
SUBSETS["S8_drop_pair_member"] = np.flatnonzero(drop2)
PLAN = {
    "pooled_T1D_vs_NEG": ["M0", "M1", "M2"], "T1D_vs_CTRL": ["M0", "M1", "M2"], "T1D_vs_FDR": ["M0", "M1", "M2"],
    "S1_nonbatch": ["M1", "M2"], "S3_HLA_complete": ["M2"], "S4_age_lt18": ["M1"], "S4_age_ge18": ["M1"],
    "S8_drop_pair_member": ["M2"],
}
rows_out = []
for sname, rows in SUBSETS.items():
    for model in PLAN[sname]:
        block = []
        for fname, (vals, fam, scale) in FEAT.items():
            r = fit_label(rows, model, fname)
            r.update(analysis="label_effect", subset=sname, model=model, feature=fname, family=fam, scale=scale)
            block.append(r)
        for fam in FAMILIES + ["S7_sens"]:
            idx = [k for k, r in enumerate(block) if r["family"] == fam]
            q = cm.bh([block[k]["p"] for k in idx])
            h = cm.holm([block[k]["p"] for k in idx])
            for k, qq, hh in zip(idx, q, h):
                block[k]["q_bh_family"] = qq
                block[k]["p_holm_family"] = hh
        rows_out += block
p(f"label-effect fits done ({len(rows_out)} rows) {time.perf_counter()-T0:.1f}s")


def get(sub, model, feat, analysis="label_effect"):
    for r in rows_out:
        if r["subset"] == sub and r["model"] == model and r["feature"] == feat and r["analysis"] == analysis:
            return r
    return None


# ---------------- interactions (H3c, exploratory) ----------------
hr = D["highrisk"]
rows_hr = np.flatnonzero(~np.isnan(hr))
young = (age < 18).astype(float)
inter_rows = []
for fname, (vals, fam, scale) in FEAT.items():
    if fam not in ("H1_primary", "F1_H1sec", "F2_H2"):
        continue
    ex = np.column_stack([hr[rows_hr], y[rows_hr] * hr[rows_hr]])
    r = fit_label(rows_hr, "M2", fname, extra=ex, coef="last")
    r.update(analysis="interaction_label_x_HLAhighrisk", subset="HLA_highrisk_determinable", model="M2+HR+labelxHR",
             feature=fname, family=fam, scale=scale)
    inter_rows.append(r)
    ex = np.column_stack([young, y * young])
    r = fit_label(ALL, "M2", fname, extra=ex, coef="last")
    r.update(analysis="interaction_label_x_age_lt18", subset="pooled_T1D_vs_NEG", model="M2+lt18+labelxlt18",
             feature=fname, family=fam, scale=scale)
    inter_rows.append(r)
for an in ["interaction_label_x_HLAhighrisk", "interaction_label_x_age_lt18"]:
    idx = [k for k, r in enumerate(inter_rows) if r["analysis"] == an and r["family"] != "H1_primary"]
    q = cm.bh([inter_rows[k]["p"] for k in idx])
    for k, qq in zip(idx, q):
        inter_rows[k]["q_bh_family"] = qq
    for k, r in enumerate(inter_rows):
        if r["analysis"] == an and r["family"] == "H1_primary":
            r["q_bh_family"] = r["p"]
rows_out += inter_rows

# HLA-high-risk stratified label effects for the primary endpoint (descriptive companion to the interaction)
strat_hr = {}
for v in (0.0, 1.0):
    rr = np.flatnonzero(hr == v)
    strat_hr[f"highrisk={int(v)}"] = fit_label(rr, "M1", "mean_len_pl")

# ---------------- H5 group display ----------------
disp = []
for fname, (vals, fam, scale) in FEAT.items():
    if fam not in ("H1_primary", "F1_H1sec", "F2_H2"):
        continue
    z = (vals - vals.mean()) / SD[fname]
    dums = np.column_stack([(grp == g).astype(float) for g in ["CTRL", "SDR", "FDR"]])
    X = np.column_stack([np.ones(N), dums, covmat(ALL, "M1")])
    b, se, df, keep = cm.ols_hc3(z, X)
    tq = stats.t.ppf(0.975, df)
    r = dict(feature=fname, family=fam, scale=scale)
    src = RAWFRAC.get(fname, vals)
    for g in cm.GROUPS4:
        r[f"mean_{g}"] = float(np.mean(src[grp == g]))
    for k, g in enumerate(["CTRL", "SDR", "FDR"]):
        i = keep.index(k + 1)
        r[f"adjM1_T1D_minus_{g}_sd"] = -b[i]
        r[f"adjM1_T1D_minus_{g}_lo"] = -b[i] - tq * se[i]
        r[f"adjM1_T1D_minus_{g}_hi"] = -b[i] + tq * se[i]
        r[f"adjM1_T1D_minus_{g}_p"] = 2 * stats.t.sf(abs(b[i] / se[i]), df)
    sigM0 = get("pooled_T1D_vs_NEG", "M0", fname)
    sigM1 = get("pooled_T1D_vs_NEG", "M1", fname)
    qa = min(sigM0["q_bh_family"], sigM1["q_bh_family"]) if fam != "H1_primary" else min(sigM0["p"], sigM1["p"])
    dC, dF = r["adjM1_T1D_minus_CTRL_sd"], r["adjM1_T1D_minus_FDR_sd"]
    if qa < 0.05:
        if np.sign(dC) != np.sign(dF):
            pat = "inconsistent"
        elif abs(dF) < 0.5 * abs(dC):
            pat = "familial/genetic-gradient-like"
        else:
            pat = "disease-like(T1D vs all)"
    else:
        pat = "not significant pooled (M0/M1)"
    r["pattern"] = pat
    disp.append(r)

# ---------------- block LRTs (association beyond covariates) ----------------
def drop1(M):
    return M[:, :-1]


BLOCKS = {"LEN": drop1(D["LEN"]["clr"]), "AA": drop1(D["AA"]["clr"]), "V": drop1(D["VF"]["clr"]),
          "J": drop1(D["J"]["clr"])}
BLOCKS["H12"] = np.column_stack([BLOCKS[b] for b in ["LEN", "AA", "V", "J"]])
COVM = np.column_stack([covmat(ALL, "M2")])
COVXM = np.column_stack([COVM, D["HLA_alleles"]] + [v for v in D["covx_extra_raw"].values()])
lrt = []
for base_name, base in [("none(M0)", np.zeros((N, 0))), ("COV", COVM), ("COVX", COVXM)]:
    X0 = np.column_stack([np.ones(N), base])
    ll0, _, c0, r0 = cm.logit_mle(X0, y)
    for bn, blk in BLOCKS.items():
        X1 = np.column_stack([X0, blk])
        ll1, beta1, c1, r1 = cm.logit_mle(X1, y)
        dfree = r1 - r0
        stat = 2 * (ll1 - ll0)
        pv = stats.chi2.sf(stat, dfree)
        lrt.append(dict(base=base_name, block=bn, df=int(dfree), LR=stat, p=pv, p_bonf5=min(1, 5 * pv),
                        converged=bool(c0 and c1), max_abs_std_beta=float(np.max(np.abs(beta1)))))
p("\nBlock LRTs (label ~ base vs base + block; Bonferroni x5 within base):")
for r in lrt:
    p(f"  base={r['base']:9s} block={r['block']:4s} df={r['df']:3d} LR={r['LR']:8.2f} p={r['p']:.3g} "
      f"p_bonf={r['p_bonf5']:.3g} converged={r['converged']} max|beta_std|={r['max_abs_std_beta']:.2f}")

# ---------------- unplanned exploratory: near-absent V gene usage (gene-deletion-like) ----------------
near = []
for k, nm in enumerate(D["VG"]["names"]):
    f = D["VG"]["frac"][:, k]
    med = np.median(f)
    if med <= 0:
        continue
    ab = f < 0.1 * med
    if ab.mean() < 0.02:
        continue
    r = dict(feature=nm, median_frac=float(med), prevalence_all=float(ab.mean()))
    for g in cm.GROUPS4:
        r[f"prev_{g}"] = float(ab[grp == g].mean())
    tab = [[int((ab & (y == 1)).sum()), int((~ab & (y == 1)).sum())],
           [int((ab & (y == 0)).sum()), int((~ab & (y == 0)).sum())]]
    r["fisher_OR_T1D_vs_NEG"], r["fisher_p"] = stats.fisher_exact(tab)
    near.append(r)
qn = cm.bh([r["fisher_p"] for r in near])
for r, q in zip(near, qn):
    r["q_bh"] = q
p("\n[UNPLANNED exploratory] near-absent V gene usage (<10% of median), prevalence by group:")
for r in near:
    p(f"  {r['feature']:28s} med={r['median_frac']:.4f} all={r['prevalence_all']:.3f} " +
      " ".join(f"{g}={r['prev_'+g]:.3f}" for g in cm.GROUPS4) +
      f" OR={r['fisher_OR_T1D_vs_NEG']:.2f} p={r['fisher_p']:.3g} q={r['q_bh']:.3g}")

# ---------------- summaries ----------------
p("\n=== H1 PRIMARY: mean productive-like junction length (unique-weighted), T1D - comparator ===")
for sname in SUBSETS:
    for model in PLAN[sname]:
        r = get(sname, model, "mean_len_pl")
        p(f"  {sname:22s} {model}: {r['beta_sd']:+.3f} SD [{r['lo']:+.3f}, {r['hi']:+.3f}] raw {r['beta_raw']:+.4f} aa "
          f"p={r['p']:.3g} (n={r['n']}, pos={r['n_pos']})")
for k, v in strat_hr.items():
    p(f"  HLA {k} (M1): {v['beta_sd']:+.3f} SD [{v['lo']:+.3f}, {v['hi']:+.3f}] p={v['p']:.3g} n={v['n']}")
for an in ["interaction_label_x_HLAhighrisk", "interaction_label_x_age_lt18"]:
    r = [x for x in inter_rows if x["analysis"] == an and x["feature"] == "mean_len_pl"][0]
    p(f"  {an}: {r['beta_sd']:+.3f} SD [{r['lo']:+.3f}, {r['hi']:+.3f}] p={r['p']:.3g}")
for fn in ["mean_len_pl_VJadj", "mean_len_pl_templw", "mean_len_allrows_S7", "sd_len_pl"]:
    for model in ["M0", "M1", "M2"]:
        r = get("pooled_T1D_vs_NEG", model, fn)
        p(f"  {fn:22s} pooled {model}: {r['beta_sd']:+.3f} SD [{r['lo']:+.3f}, {r['hi']:+.3f}] raw {r['beta_raw']:+.4f} "
          f"p={r['p']:.3g} q={r['q_bh_family']:.3g}")

p("\n=== Family-level significance counts (BH q<0.05 / Holm<0.05), by subset x model ===")
counts = {}
for sname in SUBSETS:
    for model in PLAN[sname]:
        for fam in ["F1_H1sec", "F2_H2", "F3_H2gene"]:
            rr = [r for r in rows_out if r["analysis"] == "label_effect" and r["subset"] == sname
                  and r["model"] == model and r["family"] == fam]
            nq = sum(r["q_bh_family"] < 0.05 for r in rr)
            nh = sum(r["p_holm_family"] < 0.05 for r in rr)
            counts[f"{sname}|{model}|{fam}"] = dict(n_tests=len(rr), n_bh=nq, n_holm=nh)
        p(f"  {sname:22s} {model}: " + " ".join(
            f"{fam}={counts[f'{sname}|{model}|{fam}']['n_bh']}/{counts[f'{sname}|{model}|{fam}']['n_holm']}"
            f"(of {counts[f'{sname}|{model}|{fam}']['n_tests']})" for fam in ["F1_H1sec", "F2_H2", "F3_H2gene"]))

p("\n=== Pooled features with BH q<0.05 in any of M0/M1/M2 (F1, F2): beta_sd (q) per model; group pattern ===")
sig_feats = []
for fname, (vals, fam, scale) in FEAT.items():
    if fam not in ("F1_H1sec", "F2_H2"):
        continue
    rs = [get("pooled_T1D_vs_NEG", m, fname) for m in ["M0", "M1", "M2"]]
    if min(r["q_bh_family"] for r in rs) < 0.05:
        sig_feats.append(fname)
        dr = [d for d in disp if d["feature"] == fname][0]
        sc = get("T1D_vs_CTRL", "M1", fname)
        sf = get("T1D_vs_FDR", "M1", fname)
        p(f"  {fname:34s} " + " ".join(f"{m}={r['beta_sd']:+.3f}({r['q_bh_family']:.2g})" for m, r in
                                       zip(["M0", "M1", "M2"], rs)) +
          f" | subsetM1 CTRL {sc['beta_sd']:+.3f} FDR {sf['beta_sd']:+.3f} | {dr['pattern']}")

# HLA-explained share (F2)
f2_m1 = [r for r in rows_out if r["analysis"] == "label_effect" and r["subset"] == "pooled_T1D_vs_NEG"
         and r["model"] == "M1" and r["family"] == "F2_H2" and r["q_bh_family"] < 0.05]
lost, ratios = 0, []
for r in f2_m1:
    r2 = get("pooled_T1D_vs_NEG", "M2", r["feature"])
    lost += r2["q_bh_family"] >= 0.05
    ratios.append(abs(r2["beta_sd"]) / abs(r["beta_sd"]))
hla_expl = dict(n_sig_M1=len(f2_m1), n_lost_at_M2=int(lost),
                median_abs_ratio_M2_M1=float(np.median(ratios)) if ratios else None)
p(f"\nH2 HLA-explained share: {hla_expl}")
for fam in ["F1_H1sec", "F2_H2"]:
    rr = [r for r in rows_out if r["analysis"] == "label_effect" and r["subset"] == "pooled_T1D_vs_NEG"
          and r["family"] == fam]
    b0 = {r["feature"]: r["beta_sd"] for r in rr if r["model"] == "M0"}
    b1 = {r["feature"]: r["beta_sd"] for r in rr if r["model"] == "M1"}
    b2 = {r["feature"]: r["beta_sd"] for r in rr if r["model"] == "M2"}
    k = list(b0)
    p(f"  {fam}: median |beta| M0 {np.median([abs(b0[x]) for x in k]):.3f}, M1 {np.median([abs(b1[x]) for x in k]):.3f}, "
      f"M2 {np.median([abs(b2[x]) for x in k]):.3f}; Spearman(beta_M1, beta_M2) "
      f"{stats.spearmanr([b1[x] for x in k], [b2[x] for x in k])[0]:+.3f}; Spearman(beta_M0, beta_M1) "
      f"{stats.spearmanr([b0[x] for x in k], [b1[x] for x in k])[0]:+.3f}")

p("\n=== Interactions (exploratory): BH q<0.05 counts ===")
for an in ["interaction_label_x_HLAhighrisk", "interaction_label_x_age_lt18"]:
    rr = [r for r in inter_rows if r["analysis"] == an and r["family"] != "H1_primary"]
    sig = [r for r in rr if r["q_bh_family"] < 0.05]
    p(f"  {an}: {len(sig)}/{len(rr)} q<0.05; min p {min(r['p'] for r in rr):.3g}; " +
      ", ".join(f"{r['feature']} {r['beta_sd']:+.3f} (q={r['q_bh_family']:.2g})" for r in sig))

# ---------------- frozen decision rules ----------------
dec = {}
r1 = get("pooled_T1D_vs_NEG", "M1", "mean_len_pl")
r2 = get("pooled_T1D_vs_NEG", "M2", "mean_len_pl")
if r1["beta_sd"] < 0 and r1["p"] < 0.05 and r2["beta_sd"] < 0:
    dec["H1_length"] = "SUPPORTED (literature direction)"
elif r1["beta_sd"] > 0 and r1["p"] < 0.05:
    dec["H1_length"] = "OPPOSITE-DIRECTION finding"
elif r1["lo"] > -0.15:
    dec["H1_length"] = "WEAKENED"
else:
    dec["H1_length"] = "INCONCLUSIVE"
comp_feats = [f for f in FEAT if FEAT[f][1] == "F1_H1sec" and (f.startswith("aa_") or f in
              ("kd_hydrophobicity_central", "net_charge_central", "aromatic_frac_central"))]
supp = []
for f in comp_feats:
    rm2 = get("pooled_T1D_vs_NEG", "M2", f)
    if rm2["q_bh_family"] < 0.05:
        sc, sf = get("T1D_vs_CTRL", "M1", f), get("T1D_vs_FDR", "M1", f)
        if np.sign(sc["beta_sd"]) == np.sign(sf["beta_sd"]) == np.sign(rm2["beta_sd"]):
            supp.append(f)
dec["H1_composition"] = ("exploratory SUPPORT: " + ",".join(supp)) if supp else "not supported / inconclusive"
nM0 = counts["pooled_T1D_vs_NEG|M0|F2_H2"]["n_bh"]
nM2 = counts["pooled_T1D_vs_NEG|M2|F2_H2"]["n_bh"]
lrt_v = [r for r in lrt if r["base"] == "COV" and r["block"] in ("V", "J")]
dec["H2"] = dict(marginal=f"{nM0} F2 features q<0.05 at M0", conditional=f"{nM2} F2 features q<0.05 at M2",
                 block_LRT_COV=", ".join(f"{r['block']} p_bonf={r['p_bonf5']:.3g}" for r in lrt_v),
                 conditional_association=bool(nM2 >= 1 and any(r["p_bonf5"] < 0.05 for r in lrt_v)),
                 hla_explained=hla_expl)
h12 = [r for r in lrt if r["base"] == "COV" and r["block"] == "H12"][0]
dec["H3_association_beyond_COV"] = f"H12 block LRT p_bonf={h12['p_bonf5']:.3g} -> " + (
    "SUPPORTED (association)" if h12["p_bonf5"] < 0.05 else "not supported")
p("\nFrozen decision rules:", json.dumps(dec, indent=1, default=str))

# ---------------- outputs ----------------
cols = ["analysis", "subset", "model", "family", "feature", "scale", "n", "n_pos", "beta_sd", "se", "lo", "hi", "p",
        "q_bh_family", "p_holm_family", "beta_raw"]
with open(os.path.join(cm.RES, "c1x_assoc.tsv"), "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows_out:
        fh.write("\t".join((f"{r.get(c):.5g}" if isinstance(r.get(c), (float, np.floating)) else str(r.get(c, "NA")))
                           for c in cols) + "\n")
dcols = list(disp[0].keys())
with open(os.path.join(cm.RES, "c1x_group_display.tsv"), "w") as fh:
    fh.write("\t".join(dcols) + "\n")
    for r in disp:
        fh.write("\t".join((f"{r[c]:.5g}" if isinstance(r[c], (float, np.floating)) else str(r[c])) for c in dcols) + "\n")
with open(os.path.join(cm.RES, "c1x_block_lrt.tsv"), "w") as fh:
    ks = list(lrt[0].keys())
    fh.write("\t".join(ks) + "\n")
    for r in lrt:
        fh.write("\t".join((f"{r[c]:.5g}" if isinstance(r[c], float) else str(r[c])) for c in ks) + "\n")
with open(os.path.join(cm.RES, "c1x_near_absent_vgene_UNPLANNED.tsv"), "w") as fh:
    ks = list(near[0].keys()) if near else ["feature"]
    fh.write("\t".join(ks) + "\n")
    for r in near:
        fh.write("\t".join((f"{r[c]:.5g}" if isinstance(r[c], float) else str(r[c])) for c in ks) + "\n")
# label-free per-repertoire features (no labels / groups included)
with open(os.path.join(cm.RES, "c1x_repertoire_features.tsv"), "w") as fh:
    sc = list(D["H1_scalar"].keys())
    fr = [(f"frac_{n}", RAWFRAC[n]) for n in RAWFRAC if not n.startswith("Vgene_")]
    fh.write("\t".join(["repertoire_id", "n_productive_like", "frac_non_productive_like"] + sc + [a for a, _ in fr]) + "\n")
    for i in range(N):
        fh.write("\t".join([D["ids"][i], str(int(D["n_pl"][i])), f"{D['frac_nonpl'][i]:.6g}"] +
                           [f"{D['H1_scalar'][k][i]:.6g}" for k in sc] + [f"{v[i]:.6g}" for _, v in fr]) + "\n")
json.dump(dict(decisions=dec, counts=counts, hla_explained=hla_expl, strat_highrisk_primary=strat_hr,
               lrt=lrt, sig_features_pooled=sig_feats, pooled_categories=dict(
                   VF=D["VF"]["pooled"], VG=D["VG"]["pooled"], J=D["J"]["pooled"]),
               n_features={f: sum(1 for v in FEAT.values() if v[1] == f) for f in FAMILIES},
               runtime_s=time.perf_counter() - T0),
          open(os.path.join(cm.RES, "c1x_assoc_summary.json"), "w"), indent=1, default=float)
p(f"\nassociation done in {time.perf_counter()-T0:.1f}s")
