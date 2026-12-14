#!/usr/bin/env python
"""D03 POST-HOC EXPLORATORY additions (not in frozen plan; logged as deviations A1-A3). No change to frozen readouts.
A1: positive control (DR3/DR4/DQB1*06:02 among negatives) restricted to CTRL only (presumed unrelated), and with
    grouped CV on HLA-identical components (all negatives).
A2: HLA-conditional increment (B0+H vs B0+H+Kc) within T1D-vs-CTRL, T1D-vs-FDR, age<20 subsets.
A3: richer class II design Hrich = allele-code dosages at DRB1/DQA1/DQB1 (codes with >=10 carriers in the cohort;
    tokens NA/9901/empty not decoded; per-locus count of undecodable alleles; all-empty flag) -> B0+Hrich vs B0+Hrich+Kc.
R=5 (seeds 20261211+r), bootstrap B=1000 seed 20261213; no permutation nulls (descriptive)."""
import sys, os, json, time, datetime, csv
from collections import Counter
import numpy as np
sys.path.insert(0, "/workspace/work/statistics")
import d03_common as dc

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
D = dc.load_data(need_k3=True)
n = D["n"]; y = D["y"]; allr = np.arange(n)
with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    M = list(csv.DictReader(fh))
assert [m["repertoire_id"] for m in M] == list(D["rid"])
cols = []; names = []
for L in ["DRB1", "DQA1", "DQB1"]:
    toks = [m[L].split(";") if m[L] else [] for m in M]
    good = [[t for t in tk if t.isdigit() and t != "9901"] for tk in toks]
    cnt = Counter(a for g in good for a in set(g))
    for a, c in sorted(cnt.items()):
        if c >= 10:
            cols.append(np.array([g.count(a) for g in good], float)); names.append(f"{L}*{a}")
    cols.append(np.array([2 - len(g) if tk else 2 for tk, g in zip(toks, good)], float)); names.append(f"{L}_n_undecodable")
cols.append(D["hla_all_empty"].astype(float)); names.append("hla_all_empty")
Hrich = np.column_stack(cols)
_orig_make_Z = dc.make_Z


def make_Z2(D_, kind, rows, tr):
    if kind == "B0Hrich":
        return np.column_stack([_orig_make_Z(D_, "B0", rows, tr), Hrich[rows]])
    return _orig_make_Z(D_, kind, rows, tr)


dc.make_Z = make_Z2
blocks = {"Kc": dc.KmerBlock(D["Cc"])}
out = {"start": start, "status": "POST-HOC EXPLORATORY (not frozen)", "Hrich_n_columns": int(Hrich.shape[1]), "Hrich_columns": names}


def run(rows, yy, models, groups=None, key=None, R=5):
    key = (yy * 10 + D["ageband"][rows]).astype(int) if key is None else key
    folds = dc.make_folds(key, R, 20261211, groups=groups)
    AUC, OOF, HYP, _ = dc.run_engine(D, rows, yy[:, None], {"real": np.array([0])}, models, blocks, folds, log=lambda s: None)
    W = dc.boot_counts(yy, 1000, 20261213)
    return AUC, OOF, W


def pair(AUC, OOF, f, b, yy, W):
    r = dc.summarize_pair(AUC, OOF, f, b, yy, W)
    return {"auc_full": round(r["auc_full_mean"], 4), "auc_base": round(r["auc_base_mean"], 4),
            "dAUC": round(r["dAUC_mean_over_repeats"], 4), "dAUC_boot95": [round(x, 4) for x in r["dAUC_boot95"]]}


mods = [{"name": "M0_B0", "Z": "B0", "blocks": [], "cols": "real"}, {"name": "M1_Kc_only", "Z": "int", "blocks": ["Kc"], "cols": "real"},
        {"name": "M2_B0+Kc", "Z": "B0", "blocks": ["Kc"], "cols": "real"}]
# A1
a1 = {}
for m in ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQB1*06:02(protective)"]:
    v = D["mk"][m]
    sel = np.nonzero((D["group"] == "CTRL") & (v != -1))[0]; ym = (v[sel] == 1).astype(float)
    AUC, OOF, W = run(sel, ym, mods)
    s = dc.summarize_single(AUC, OOF, "M1_Kc_only", ym, W)
    a1[f"CTRL_only::{m}"] = {"n": int(len(sel)), "n_pos": int(ym.sum()), "AUC_Kc_only": round(s["auc_mean"], 4),
                             "AUC_Kc_only_boot95": [round(x, 4) for x in s["auc_boot95"]], "B0_vs_B0+Kc": pair(AUC, OOF, "M2_B0+Kc", "M0_B0", ym, W)}
    sel = np.nonzero((y == 0) & (v != -1))[0]; ym = (v[sel] == 1).astype(float)
    AUC, OOF, W = run(sel, ym, mods, groups=D["hla_ident_group"][sel], key=ym.astype(int))
    s = dc.summarize_single(AUC, OOF, "M1_Kc_only", ym, W)
    a1[f"neg_groupedCV::{m}"] = {"n": int(len(sel)), "n_pos": int(ym.sum()), "AUC_Kc_only": round(s["auc_mean"], 4),
                                 "AUC_Kc_only_boot95": [round(x, 4) for x in s["auc_boot95"]], "B0_vs_B0+Kc": pair(AUC, OOF, "M2_B0+Kc", "M0_B0", ym, W)}
out["A1_posctrl_unrelated_and_grouped"] = a1
# A2
modsH = [{"name": "M0_B0", "Z": "B0", "blocks": [], "cols": "real"}, {"name": "M2_B0+Kc", "Z": "B0", "blocks": ["Kc"], "cols": "real"},
         {"name": "M3_B0+H", "Z": "B0H", "blocks": [], "cols": "real"}, {"name": "M4_B0+H+Kc", "Z": "B0H", "blocks": ["Kc"], "cols": "real"}]
a2 = {}
for lab, sel in [("T1D_vs_CTRL", (y == 1) | (D["group"] == "CTRL")), ("T1D_vs_FDR", (y == 1) | (D["group"] == "FDR")), ("age_lt20", D["age"] < 20)]:
    rows = np.nonzero(sel)[0]; yy = y[rows]
    AUC, OOF, W = run(rows, yy, modsH)
    a2[lab] = {"n": int(len(rows)), "B0_vs_B0+Kc": pair(AUC, OOF, "M2_B0+Kc", "M0_B0", yy, W),
               "B0+H_vs_B0+H+Kc": pair(AUC, OOF, "M4_B0+H+Kc", "M3_B0+H", yy, W),
               "B0_vs_B0+H": pair(AUC, OOF, "M3_B0+H", "M0_B0", yy, W)}
out["A2_HLA_conditional_in_subsets"] = a2
# A3
modsR = [{"name": "M0_B0", "Z": "B0", "blocks": [], "cols": "real"}, {"name": "M3_B0+H", "Z": "B0H", "blocks": [], "cols": "real"},
         {"name": "M4_B0+H+Kc", "Z": "B0H", "blocks": ["Kc"], "cols": "real"},
         {"name": "MR_B0+Hrich", "Z": "B0Hrich", "blocks": [], "cols": "real"}, {"name": "MRK_B0+Hrich+Kc", "Z": "B0Hrich", "blocks": ["Kc"], "cols": "real"}]
AUC, OOF, W = run(allr, y, modsR, R=5)
out["A3_rich_classII"] = {"B0_vs_B0+Hrich": pair(AUC, OOF, "MR_B0+Hrich", "M0_B0", y, W),
                          "B0+H_vs_B0+Hrich": pair(AUC, OOF, "MR_B0+Hrich", "M3_B0+H", y, W),
                          "B0+H_vs_B0+H+Kc(R5)": pair(AUC, OOF, "M4_B0+H+Kc", "M3_B0+H", y, W),
                          "B0+Hrich_vs_B0+Hrich+Kc": pair(AUC, OOF, "MRK_B0+Hrich+Kc", "MR_B0+Hrich", y, W)}
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds"] = round(time.time() - T0, 1)
with open(os.path.join(dc.RES, "D03_posthoc_followup_results.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "Hrich_columns"}, indent=1))
