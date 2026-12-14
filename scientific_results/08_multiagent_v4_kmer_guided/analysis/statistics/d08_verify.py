#!/usr/bin/env python
"""D08 verification + label-free A4 consistency check.
(1) sklearn recomputation of real-column AUCs from saved OOF (H6 main, A2); (2) primary-null distribution shape;
(3) A4: allele-model consistency of TRBJ02-07 usage: if a variant allele is used at relative rate r, heterozygote variant
fraction f = r/(1+r) and total usage u_het = u0(1+r)/2; homozygote usage u_hom = r*u0 (u0 = median usage in unflagged).
Output: results/statistics/D08_verify.json"""
import sys, os, json
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np
from sklearn.metrics import roc_auc_score

D = dc.load_data(need_k3=False, need_exp=False, need_S=False)
y = D["y"]; out = {}
z = np.load(os.path.join(dc.RES, "D08_H6_main_oof.npz"))
for m in ["E2_B0e+Hx", "E3_B0e+Hx+Kexp", "E0_B0e", "E1_B0e+Kexp", "E16_Kexp_only"]:
    o = z[f"oof__{m}"]; a = np.array([roc_auc_score(y, o[r]) for r in range(o.shape[0])])
    out[f"H6::{m}"] = {"sklearn_mean": float(a.mean()), "engine_mean": float(z[f"aucreal__{m}"].mean()), "max_absdiff": float(np.abs(a - z[f"aucreal__{m}"]).max())}
za = np.load(os.path.join(dc.WORK, "d08_a2_oof_null.npz"))
for m in ["B0", "B0+S", "B0+Hrich", "B0+Hrich+S"]:
    o = za[f"oof__{m}"]; a = np.array([roc_auc_score(y, o[r]) for r in range(o.shape[0])])
    out[f"A2::{m}"] = {"sklearn_mean": float(a.mean()), "engine_mean": float(za[f"auc__{m}"][:, 0].mean()), "max_absdiff": float(np.abs(a - za[f"auc__{m}"][:, 0]).max())}
nm = np.load(os.path.join(dc.WORK, "d08_h6_null_auc_matrices.npz"))
pb = nm["pbhx"]
d = nm["auc__E3_B0e+Hx+Kexp"][:, pb].mean(0) - nm["auc__E2_B0e+Hx"][:, pb].mean(0)
out["primary_null_pbootHx"] = {"P": int(len(d)), "min": float(d.min()), "q05": float(np.percentile(d, 5)), "q50": float(np.median(d)),
                               "q95": float(np.percentile(d, 95)), "max": float(d.max()), "frac_exactly_0": float((np.abs(d) < 1e-12).mean())}
real = float(nm["auc__E3_B0e+Hx+Kexp"][:, 0].mean() - nm["auc__E2_B0e+Hx"][:, 0].mean())
out["primary_real_dAUC_recomputed"] = real
out["primary_p_recomputed"] = float((1 + (d >= real).sum()) / (1 + len(d)))
# A4 allele-model consistency (label-free)
q = D["qc"]; f = np.array([float(r["frac_not_end_F_or_W"]) for r in q]); flag = f > 0.005
j = np.load(os.path.join(dc.REPR, "j_usage.npz"), allow_pickle=True)
voc = [str(x) for x in j["vocab"]]; ji = voc.index("TCRBJ02-07")
Ju = j["unique"].astype(float); Jc = j["canonical_unique"].astype(float)
f27 = (Ju[:, ji] - Jc[:, ji]) / Ju[:, ji]; u = Ju[:, ji] / Ju.sum(1)
u0 = float(np.median(u[~flag]))
het = flag & (f27 < 0.5); hom = flag & (f27 > 0.9)
fh = float(np.median(f27[het])); r = fh / (1 - fh)
out["A4_allele_model"] = {"u0_median_usage_unflagged": u0, "median_variant_fraction_het": fh, "implied_relative_use_r": r,
                          "pred_usage_het": u0 * (1 + r) / 2, "obs_median_usage_het": float(np.median(u[het])),
                          "pred_usage_hom": u0 * r, "obs_usage_hom": [round(float(x), 4) for x in u[hom]],
                          "obs_variant_fraction_hom": [round(float(x), 4) for x in f27[hom]], "n_het_like": int(het.sum()), "n_hom_like": int(hom.sum()),
                          "spearman_f27_vs_usage_among_het": float(__import__("scipy.stats", fromlist=["spearmanr"]).spearmanr(f27[het], u[het]).statistic)}
json.dump(out, open(os.path.join(dc.RES, "D08_verify.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
