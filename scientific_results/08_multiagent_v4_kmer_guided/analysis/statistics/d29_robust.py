#!/usr/bin/env python
"""D29 H12 robustness (frozen plan s5) + one labelled post-hoc addition (R3b).
R1 adults (age>=20) CTRL vs FDR: M0-M3, PA/PB nulls P each (seeds 202612296/202612297), folds seeds 202612310+r.
R2 richer base on primary rows: B0+ = B0 + age-band indicators + frac_templates_eq1 + top10_template_share; M0+ vs M1+ (+H versions desc).
R3 grouped CV (StratifiedGroupKFold; groups = HLA-identical components), primary rows, M0-M3, folds seeds 202612320+r.
R3b (POST-HOC addition, labelled deviation): grouped CV with groups = D02 q999 HLA-similarity components, run only if the largest
    component <= 10% of rows (label-free check), seeds 202612330+r.
SP  pooled relatives CTRL vs FDR+SDR (610 rows): M0-M3, folds seeds 202612340+r; CTRL-vs-SDR and CTRL-vs-FDR subgroup dAUCs.
S5  technical QC block on primary rows: B0+QC vs B0 (desc), folds = primary folds.
Bootstrap B=1000 seed 202612291 (per row set). Usage: d29_robust.py R P sections(comma list of R1,R2,R3,R3b,SP,S5)"""
import sys, os, json, time, datetime, csv
sys.path.insert(0, "/workspace/work/statistics")
import d29_common as c29
import numpy as np
from sklearn.metrics import roc_auc_score
dc = c29.dc; d14 = c29.d14

R = int(sys.argv[1]); P = int(sys.argv[2]); SECT = sys.argv[3].split(",")
T0 = time.time()
OUT = os.path.join(dc.RES, "D29_robustness_results.json")
res = json.load(open(OUT)) if os.path.exists(OUT) else {"delegation": "D29", "sections": {}}
D = c29.load()
kb = dc.KmerBlock(D["Cc"])
base4 = [("M0_B0", "B0", []), ("M1_B0+Kc", "B0", ["Kc"]), ("M2_B0+H", "B0+H", []), ("M3_B0+H+Kc", "B0+H", ["Kc"])]


def mk(spec, cols):
    return [{"name": a, "Z": b, "blocks": c, "cols": cols} for a, b, c in spec]


def verify(MET, OOF, y):
    return max(abs(roc_auc_score(y, OOF[nm][r]) - MET[nm]["pooled"][r, 0]) for nm in MET for r in range(OOF[nm].shape[0]))


def save(name, obj):
    obj["end_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    res["sections"][name] = obj
    json.dump(res, open(OUT, "w"), indent=1)
    print(name, json.dumps(c29.r4(obj))[:3000], flush=True)


def std_pairs(MET, OOF, Mb, y, W, nullA=None, nullB=None):
    return {"marg_Kc_over_B0": c29.pair(MET, OOF, Mb, "M1_B0+Kc", "M0_B0", y, W, nullA),
            "cond_Kc_beyond_B0+H": c29.pair(MET, OOF, Mb, "M3_B0+H+Kc", "M2_B0+H", y, W, nullB),
            "H_over_B0": c29.pair(MET, OOF, Mb, "M2_B0+H", "M0_B0", y, W, nullA)}


rows0, y0 = c29.select_rows(D, ("FDR",))
D["Hrich"], D["Hrich_names"] = c29.hrich_for_rows(D, rows0)
folds0 = dc.make_folds((y0 * 10 + D["ageband"][rows0]).astype(int), R, 202612290)
W0 = dc.boot_counts(y0, 1000, 202612291)

if "R1" in SECT:
    t = time.time()
    rows, y = c29.select_rows(D, ("FDR",), min_age=20)
    D["Hrich"], _ = c29.hrich_for_rows(D, rows)
    YA = dc.strat_perms(y, c29.perm_cells_A(D, rows), P, 202612296); YB = dc.strat_perms(y, c29.perm_cells_B(D, rows), P, 202612297)
    Yall = np.column_stack([y, YA, YB]); iA = np.arange(1, 1 + P); iB = np.arange(1 + P, 1 + 2 * P)
    folds = dc.make_folds((y * 10 + D["ageband"][rows]).astype(int), R, 202612310)
    mods = mk(base4, np.arange(Yall.shape[1])); Mb = {M["name"]: M for M in mods}
    MET, OOF, HYP, _ = d14.run_engine2(D, rows, Yall, mods, {"Kc": kb}, folds, d14.pooled_metric_fn, log=lambda s: None)
    W = dc.boot_counts(y, 1000, 202612291)
    o = {"rows": int(len(rows)), "n_FDR": int(y.sum()), "n_CTRL": int((1 - y).sum()), "P": P,
         "age_median_CTRL_FDR": [float(np.median(D["age"][rows][y == 0])), float(np.median(D["age"][rows][y == 1]))],
         "pairs": std_pairs(MET, OOF, Mb, y, W, iA, iB), "verify": verify(MET, OOF, y), "seconds": round(time.time() - t, 1)}
    save("R1_adults_age_ge20", o)
    D["Hrich"], _ = c29.hrich_for_rows(D, rows0)

if "R2" in SECT:
    t = time.time()
    ab = D["ageband"][rows0]
    extra = np.column_stack([(ab == k).astype(float) for k in range(1, 6)] +
                            [D["qcf"]["frac_templates_eq1"][rows0], D["qcf"]["top10_template_share"][rows0]])
    spec = [("M0p_B0+", "B0+I", []), ("M1p_B0+_Kc", "B0+I", ["Kc"]), ("M2p_B0+H+", "B0+H+I", []), ("M3p_B0+H+_Kc", "B0+H+I", ["Kc"])]
    mods = mk(spec, np.array([0])); Mb = {M["name"]: M for M in mods}
    MET, OOF, HYP, _ = d14.run_engine2(D, rows0, y0[:, None], mods, {"Kc": kb}, folds0, d14.pooled_metric_fn, log=lambda s: None,
                                       zextra=lambda r, f: extra)
    o = {"extra_cols": ["ageband_1..5 indicators", "frac_templates_eq1", "top10_template_share"],
         "pairs": {"marg_Kc_over_B0+": c29.pair(MET, OOF, Mb, "M1p_B0+_Kc", "M0p_B0+", y0, W0),
                   "cond_Kc_beyond_B0+H+": c29.pair(MET, OOF, Mb, "M3p_B0+H+_Kc", "M2p_B0+H+", y0, W0)},
         "verify": verify(MET, OOF, y0), "seconds": round(time.time() - t, 1)}
    save("R2_richer_base", o)


def grouped(name, groups, seed0, note):
    t = time.time()
    folds = dc.make_folds((y0 * 10 + D["ageband"][rows0]).astype(int), R, seed0, groups=groups)
    mods = mk(base4, np.array([0])); Mb = {M["name"]: M for M in mods}
    MET, OOF, HYP, _ = d14.run_engine2(D, rows0, y0[:, None], mods, {"Kc": kb}, folds, d14.pooled_metric_fn, log=lambda s: None)
    gs = np.unique(groups, return_counts=True)[1]
    o = {"note": note, "n_groups": int(len(gs)), "n_multi_member_groups": int((gs > 1).sum()), "rows_in_multi": int(gs[gs > 1].sum()),
         "largest_group": int(gs.max()), "pairs": std_pairs(MET, OOF, Mb, y0, W0), "verify": verify(MET, OOF, y0),
         "seconds": round(time.time() - t, 1)}
    save(name, o)


if "R3" in SECT:
    grouped("R3_grouped_HLA_identical", D["hla_ident_group"][rows0], 202612320, "pre-specified; groups = HLA-identical components")

if "R3b" in SECT:
    with open(os.path.join(dc.WORK, "d02_relatedness_groups.tsv")) as fh:
        g = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["repertoire_id"] for r in g] == list(D["rid"])
    q = np.array([int(r["group_hla_score_q999_component"]) for r in g])[rows0]
    big = int(np.unique(q, return_counts=True)[1].max())
    if big <= 0.10 * len(rows0):
        grouped("R3b_grouped_HLA_q999_POSTHOC", q, 202612330, "POST-HOC addition (deviation): groups = D02 q999 HLA-similarity components")
    else:
        save("R3b_grouped_HLA_q999_POSTHOC", {"status": "NOT RUN (largest component > 10% of rows)", "largest_group": big})

if "SP" in SECT:
    t = time.time()
    rows, y = c29.select_rows(D, ("FDR", "SDR"))
    D["Hrich"], _ = c29.hrich_for_rows(D, rows)
    folds = dc.make_folds((y * 10 + D["ageband"][rows]).astype(int), R, 202612340)
    mods = mk(base4, np.array([0])); Mb = {M["name"]: M for M in mods}
    MET, OOF, HYP, _ = d14.run_engine2(D, rows, y[:, None], mods, {"Kc": kb}, folds, d14.pooled_metric_fn, log=lambda s: None)
    W = dc.boot_counts(y, 1000, 202612291)
    o = {"rows": int(len(rows)), "n_rel": int(y.sum()), "pairs": std_pairs(MET, OOF, Mb, y, W), "verify": verify(MET, OOF, y)}
    grp = D["group"][rows]
    for sub in ["SDR", "FDR"]:
        ii = np.nonzero(np.isin(grp, ["CTRL", sub]))[0]; ys = y[ii]
        Ws = dc.boot_counts(ys, 1000, 202612291)
        sub_o = {}
        for f, b, lab in [("M1_B0+Kc", "M0_B0", "marg"), ("M3_B0+H+Kc", "M2_B0+H", "cond_H"), ("M2_B0+H", "M0_B0", "H_over_B0")]:
            af = np.mean([dc.auc_cols(OOF[f][r][ii][:, None], ys[:, None])[0] for r in range(R)])
            a0 = np.mean([dc.auc_cols(OOF[b][r][ii][:, None], ys[:, None])[0] for r in range(R)])
            bf = np.mean([dc.boot_auc(OOF[f][r][ii], ys, Ws) for r in range(R)], 0); bb = np.mean([dc.boot_auc(OOF[b][r][ii], ys, Ws) for r in range(R)], 0)
            sub_o[lab] = {"auc_base": float(a0), "auc_full": float(af), "dAUC": float(af - a0),
                          "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))]}
        o[f"subgroup_CTRL_vs_{sub}_from_pooled_OOF"] = {"n": int(len(ii)), **sub_o}
    o["seconds"] = round(time.time() - t, 1)
    save("SP_pooled_relatives", o)
    D["Hrich"], _ = c29.hrich_for_rows(D, rows0)

if "S5" in SECT:
    t = time.time()
    qn = ["frac_canonical", "frac_not_start_C", "frac_not_end_F_or_W", "frac_nonstd_char", "len_mean", "len_sd"]
    extra = np.column_stack([D["qcf"][k][rows0] for k in qn])
    mods = mk([("M0_B0", "B0", []), ("Q_B0+QC", "B0+I", [])], np.array([0])); Mb = {M["name"]: M for M in mods}
    MET, OOF, HYP, _ = d14.run_engine2(D, rows0, y0[:, None], mods, {"Kc": kb}, folds0, d14.pooled_metric_fn, log=lambda s: None,
                                       zextra=lambda r, f: extra)
    o = {"qc_cols": qn, "pairs": {"QC_over_B0": c29.pair(MET, OOF, Mb, "Q_B0+QC", "M0_B0", y0, W0)}, "verify": verify(MET, OOF, y0),
         "seconds": round(time.time() - t, 1)}
    save("S5_technical_QC_block", o)
print("total seconds", round(time.time() - T0, 1))
