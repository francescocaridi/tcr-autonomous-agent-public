#!/usr/bin/env python
"""D08 Part A3 (HLA carriage / missingness vs age, sex, depth, EQYV batch proxy among negatives; group-wise descriptive) and
Part A4 (TRBJ2-7 'EQYV' cluster label-free diagnostics; group distribution descriptive only). Frozen plan D08_frozen_plan.md.
Outputs: results/statistics/D08_A3_hla_covariate_assoc.json, D08_A4_eqyv_diagnostics.json"""
import sys, os, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np
from scipy import stats
from sklearn.linear_model import LogisticRegression

T0 = time.time()
D = dc.load_data(need_k3=False, need_exp=False, need_S=False)
n = D["n"]; y = D["y"]; q = D["qc"]
age = D["age"]; ld = np.log10(D["n_rows"]); sexF = D["sex"] == "F"; sexM = D["sex"] == "M"
fnotfw = np.array([float(r["frac_not_end_F_or_W"]) for r in q])
eqyv = fnotfw > 0.005
groups = ["T1D", "CTRL", "FDR", "SDR"]


def mw(a, b):
    """AUC = P(a > b) + 0.5 ties, two-sided MW p"""
    if len(a) == 0 or len(b) == 0:
        return None, None
    u = stats.mannwhitneyu(a, b, alternative="two-sided")
    return float(u.statistic / (len(a) * len(b))), float(u.pvalue)


def fisher(x, g):
    t = np.array([[np.sum(x & g), np.sum(x & ~g)], [np.sum(~x & g), np.sum(~x & ~g)]])
    r = stats.fisher_exact(t)
    return float(r.statistic), float(r.pvalue), t.tolist()


def lrt(target, Xc):
    Xs = (Xc - Xc.mean(0)) / Xc.std(0)
    lr = LogisticRegression(C=1e6, max_iter=20000).fit(Xs, target)
    p = np.clip(lr.predict_proba(Xs)[:, 1], 1e-12, 1 - 1e-12)
    ll1 = np.sum(target * np.log(p) + (1 - target) * np.log(1 - p))
    p0 = target.mean(); ll0 = np.sum(target * np.log(p0) + (1 - target) * np.log(1 - p0))
    stat = 2 * (ll1 - ll0)
    return float(stat), float(stats.chi2.sf(stat, Xc.shape[1]))


tests = []  # (name, p) for BH
A3 = {"population": "negatives (label_positive == 0), n=%d" % int((y == 0).sum()), "markers": {}}
neg = y == 0
for m in dc.HLA_MARKERS:
    v = D["mk"][m]
    r = {}
    kn = neg & (v != -1); car = kn & (v == 1); non = kn & (v == 0)
    r["n_known"] = int(kn.sum()); r["n_carrier"] = int(car.sum()); r["carrier_rate"] = float(car.sum() / kn.sum())
    r["age_AUC_carrier_gt_non"], r["age_p"] = mw(age[car], age[non])
    r["median_age_carrier"] = float(np.median(age[car])); r["median_age_non"] = float(np.median(age[non]))
    r["depth_AUC_carrier_gt_non"], r["depth_p"] = mw(ld[car], ld[non])
    ks = kn & (sexF | sexM)
    r["sexF_OR"], r["sexF_p"], r["sexF_table[[carF,carM],[nonF,nonM]]"] = fisher(car[ks], sexF[ks])
    r["eqyv_OR"], r["eqyv_p"], _ = fisher(car[kn], eqyv[kn])
    Xc = np.column_stack([age[ks], sexF[ks].astype(float), ld[ks]])
    r["joint_LRT_age_sex_depth_chi2_df3"], r["joint_LRT_p"] = lrt(car[ks].astype(float), Xc)
    for k in ["age_p", "depth_p", "sexF_p", "eqyv_p", "joint_LRT_p"]:
        tests.append((f"carriage::{m}::{k}", r[k]))
    unk = neg & (v == -1)
    r["n_unknown_neg"] = int(unk.sum())
    if unk.sum() >= 3:
        r["missing_age_AUC"], r["missing_age_p"] = mw(age[unk], age[neg & ~unk])
        r["missing_depth_AUC"], r["missing_depth_p"] = mw(ld[unk], ld[neg & ~unk])
        nn = neg & (sexF | sexM)
        r["missing_sexF_OR"], r["missing_sexF_p"], _ = fisher(unk[nn], sexF[nn])
        for k in ["missing_age_p", "missing_depth_p", "missing_sexF_p"]:
            tests.append((f"missing::{m}::{k}", r[k]))
    A3["markers"][m] = r
ae = D["hla_all_empty"] == 1
r = {"n_all_empty_neg": int((neg & ae).sum())}
r["age_AUC"], r["age_p"] = mw(age[neg & ae], age[neg & ~ae])
r["depth_AUC"], r["depth_p"] = mw(ld[neg & ae], ld[neg & ~ae])
nn = neg & (sexF | sexM)
r["sexF_OR"], r["sexF_p"], _ = fisher(ae[nn], sexF[nn])
r["eqyv_OR"], r["eqyv_p"], _ = fisher(ae[neg], eqyv[neg])
for k in ["age_p", "depth_p", "sexF_p", "eqyv_p"]:
    tests.append((f"all_empty::{k}", r[k]))
A3["all_HLA_empty"] = r
ps = np.array([t[1] for t in tests]); o = np.argsort(ps); qv = ps[o] * len(ps) / np.arange(1, len(ps) + 1)
qv = np.minimum.accumulate(qv[::-1])[::-1]; Q = np.empty(len(ps)); Q[o] = np.minimum(qv, 1)
A3["BH"] = {"n_tests": len(tests), "n_q_lt_0.05": int((Q < 0.05).sum()), "n_p_lt_0.05": int((ps < 0.05).sum()),
            "tests_q_lt_0.10": [(tests[i][0], round(tests[i][1], 5), round(float(Q[i]), 4)) for i in np.argsort(ps) if Q[i] < 0.10],
            "smallest_5": [(tests[i][0], round(tests[i][1], 5), round(float(Q[i]), 4)) for i in np.argsort(ps)[:5]]}
# group-wise descriptive
gw = {}
for g in groups:
    sg = D["group"] == g; d = {"n": int(sg.sum()), "median_age": float(np.median(age[sg])), "all_HLA_empty": int((sg & ae).sum())}
    for m in dc.HLA_MARKERS:
        v = D["mk"][m]; kn = sg & (v != -1); car = kn & (v == 1)
        a, p = mw(age[car], age[kn & (v == 0)])
        d[m] = {"carrier_rate": round(float(car.sum() / max(kn.sum(), 1)), 4), "n_unknown": int((sg & (v == -1)).sum()),
                "median_age_carrier": round(float(np.median(age[car])), 2) if car.any() else None,
                "median_age_non": round(float(np.median(age[kn & (v == 0)])), 2) if (kn & (v == 0)).any() else None,
                "age_AUC_carrier_gt_non": None if a is None else round(a, 4), "age_p": None if p is None else round(p, 5)}
    gw[g] = d
A3["by_group_descriptive"] = gw
A3["seconds"] = round(time.time() - T0, 1)
json.dump(A3, open(os.path.join(dc.RES, "D08_A3_hla_covariate_assoc.json"), "w"), indent=1)
print("A3 BH:", json.dumps(A3["BH"], indent=1))
for m, r in A3["markers"].items():
    print(m, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if not k.startswith("sexF_table")})
print("all_empty", A3["all_HLA_empty"])

# ---------------- A4 EQYV (label-free diagnostics) ----------------
A4 = {"flag_definition": "frac junctions not ending F/W > 0.005 (D02)", "n_flagged": int(eqyv.sum())}
edges = [0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.04, 0.06, 1]
A4["hist_frac_not_end_FW"] = {f"{edges[i]}-{edges[i + 1]}": int(((fnotfw >= edges[i]) & (fnotfw < edges[i + 1])).sum()) for i in range(len(edges) - 1)}
j = np.load(os.path.join(dc.REPR, "j_usage.npz"), allow_pickle=True)
voc = [str(x) for x in j["vocab"]]; ji = voc.index("TCRBJ02-07")
Ju = j["unique"].astype(float); Jc = j["canonical_unique"].astype(float)
f27 = (Ju[:, ji] - Jc[:, ji]) / Ju[:, ji]
usage27 = Ju[:, ji] / Ju.sum(1)
# background: non-canonical fraction among all other J calls
other = [i for i, v in enumerate(voc) if v != "TCRBJ02-07"]
fother = (Ju[:, other].sum(1) - Jc[:, other].sum(1)) / Ju[:, other].sum(1)


def qs(x):
    return {f"q{p}": round(float(np.percentile(x, p)), 4) for p in [0, 5, 25, 50, 75, 95, 100]}


A4["frac_noncanonical_among_TRBJ02-07_junctions"] = {"flagged": qs(f27[eqyv]), "unflagged": qs(f27[~eqyv])}
A4["frac_noncanonical_among_other_J"] = {"flagged": qs(fother[eqyv]), "unflagged": qs(fother[~eqyv])}
hb = [0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.01]
A4["hist_frac_noncanon_TRBJ02-07_flagged"] = {f"{hb[i]}-{hb[i + 1]}": int(((f27[eqyv] >= hb[i]) & (f27[eqyv] < hb[i + 1])).sum()) for i in range(len(hb) - 1)}
A4["TRBJ02-07_usage_all_rows"] = {"flagged": qs(usage27[eqyv]), "unflagged": qs(usage27[~eqyv]), "MW_AUC_p": mw(usage27[eqyv], usage27[~eqyv])}
A4["HWE_expectation"] = {"carrier_freq": float(eqyv.mean()), "allele_freq_if_dominant_marker": float(1 - np.sqrt(1 - eqyv.mean())),
                         "expected_homozygotes": float(n * (1 - np.sqrt(1 - eqyv.mean())) ** 2)}
qcm = {}
for k in ["n_rows", "total_templates", "frac_templates_eq1", "templates_median", "top10_template_share", "len_mean", "frac_not_start_C",
          "v_frac_ambiguous", "v_frac_family_only", "d_frac_unknown", "frac_canonical"]:
    x = np.array([float(r[k]) for r in q]); a, p = mw(x[eqyv], x[~eqyv])
    qcm[k] = {"AUC_flagged_gt_unflagged": round(a, 4), "p": p, "median_flagged": float(np.median(x[eqyv])), "median_unflagged": float(np.median(x[~eqyv]))}
qcm["age"] = dict(zip(["AUC_flagged_gt_unflagged", "p"], mw(age[eqyv], age[~eqyv])))
ks = sexF | sexM
qcm["sexF"] = dict(zip(["OR", "p", "table"], fisher(eqyv[ks], sexF[ks])))
A4["association_with_QC_age_sex"] = qcm
# concordance within HLA-identical components
g = D["hla_ident_group"]; comps = [np.nonzero(g == c)[0] for c in np.unique(g) if (g == c).sum() >= 2]
pairs = [(a, b) for cm in comps for i, a in enumerate(cm) for b in cm[i + 1:]]
pa = np.array(pairs)
both = lambda f: int((f[pa[:, 0]] & f[pa[:, 1]]).sum())
conc = lambda f: int((f[pa[:, 0]] == f[pa[:, 1]]).sum())
ob, oc = both(eqyv), conc(eqyv)
rng = np.random.default_rng(20261252); P = 10000
nb = np.empty(P); nc = np.empty(P)
for i in range(P):
    f = rng.permutation(eqyv); nb[i] = both(f); nc[i] = conc(f)
A4["HLA_identical_components"] = {"n_components_ge2": len(comps), "n_repertoires": int(sum(len(c) for c in comps)), "n_pairs": len(pairs),
                                  "n_flagged_in_components": int(eqyv[np.concatenate(comps)].sum()),
                                  "obs_both_flagged_pairs": ob, "null_mean_both": float(nb.mean()), "p_both_ge_obs": float((1 + (nb >= ob).sum()) / (1 + P)),
                                  "obs_concordant_pairs": oc, "null_mean_concordant": float(nc.mean()), "p_conc_ge_obs": float((1 + (nc >= oc).sum()) / (1 + P)),
                                  "caveat": "relatives may share genotype AND processing batch; components are HLA-identical, not verified families"}
A4["group_distribution_descriptive"] = {gg: f"{int((eqyv & (D['group'] == gg)).sum())}/{int((D['group'] == gg).sum())}" for gg in groups}
A4["fisher_flag_vs_label_descriptive"] = dict(zip(["OR", "p", "table"], fisher(eqyv, y == 1)))
A4["seconds"] = round(time.time() - T0, 1)
json.dump(A4, open(os.path.join(dc.RES, "D08_A4_eqyv_diagnostics.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in A4.items() if k != "association_with_QC_age_sex"}, indent=1))
print(json.dumps({k: {kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in v.items()} for k, v in qcm.items()}, indent=0))
