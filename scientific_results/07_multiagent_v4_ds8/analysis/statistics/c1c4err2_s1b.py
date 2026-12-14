"""S1 follow-up (D20): how much of the H1-C up-count width is a replicate-level SCALE shock (dispersion of z across
families) vs a LOCATION shock? Reads /workspace/results/statistics/c1c4err2_s1.json and stored accumulators (read-only).
Writes /workspace/results/statistics/c1c4err2_s1b.json and log c1c4err2_s1b.log."""
import json
import os

import numpy as np
from scipy import stats

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
LOGF = open(os.path.join(WORK, "c1c4err2_s1b.log"), "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOGF.write(s + "\n")


J = json.load(open(os.path.join(RES, "c1c4err2_s1.json")))
S = np.load(os.path.join(WORK, "c3r_cache", "c3r_screen_final.npz"))
meta = json.load(open(os.path.join(WORK, "c3r_cache", "c3r_screen_meta.json")))
nconv = meta["n_conv"]
up = np.array(J["per_replicate"]["up"])
dn = np.array(J["per_replicate"]["dn"])
n05 = np.array(J["per_replicate"]["n05"])
pear = np.array(J["per_replicate"]["pearson"])
mz = np.array(J["mean_z_conv"])[1:]
mz2 = S["acc_C_conv_ss"][1:] / nconv
var_z = mz2 - mz ** 2  # dispersion of z across FAM_CONV families in the replicate
upM_sd = J["summary"]["upM_sd"]
mz2M = S["acc_M_conv_ss"][1:] / nconv
out = {}


def resid(X, yv):
    X = np.column_stack([np.ones(len(yv))] + X)
    b = np.linalg.lstsq(X, yv, rcond=None)[0]
    r = yv - X @ b
    return float(r.std(ddof=X.shape[1])), float(1 - r.var() / yv.var())


p(f"replicate mean z^2 (FAM_CONV): H1-C SD {mz2.std(ddof=1):.4f} [2.5,97.5 pct {np.percentile(mz2, 2.5):.4f}, "
  f"{np.percentile(mz2, 97.5):.4f}]; H1-M permutation SD {mz2M.std(ddof=1):.4f} "
  f"[{np.percentile(mz2M, 2.5):.4f}, {np.percentile(mz2M, 97.5):.4f}]")
out["mz2_sd_C"], out["mz2_sd_M"] = float(mz2.std(ddof=1)), float(mz2M.std(ddof=1))
models = {
    "scale: log var_z": [np.log(var_z)],
    "scale: log var_z + quad": [np.log(var_z), np.log(var_z) ** 2],
    "location: mean z + quad": [mz, mz ** 2],
    "scale + location (log var_z, mean z, both quad)": [np.log(var_z), np.log(var_z) ** 2, mz, mz ** 2],
    "log Pearson norm + quad": [np.log(pear), np.log(pear) ** 2],
    "n05 + quad": [n05, n05 ** 2],
    "n05 + log Pearson norm (quad)": [n05, n05 ** 2, np.log(pear), np.log(pear) ** 2],
}
for k, X in models.items():
    sd, ve = resid(X, up)
    out[k] = dict(resid_sd=sd, ratio_to_perm=sd / upM_sd, var_explained=ve)
    p(f"  up-count ~ {k:48s}: residual SD {sd:6.1f} (x{sd/upM_sd:.2f} of permutation SD {upM_sd:.1f}); "
      f"variance explained {ve:.3f}")
for k, v in [("var_z", var_z), ("log Pearson norm", np.log(pear)), ("n05", n05)]:
    out[f"spearman_up_{k}"] = float(stats.spearmanr(v, up)[0])
    out[f"spearman_dn_{k}"] = float(stats.spearmanr(v, dn)[0])
    p(f"  Spearman with {k}: up {out[f'spearman_up_{k}']:+.3f}, dn {out[f'spearman_dn_{k}']:+.3f}")
out["spearman_n05_logPearson"] = float(stats.spearmanr(n05, pear)[0])
out["spearman_n05_varz"] = float(stats.spearmanr(n05, var_z)[0])
out["spearman_logPearson_varz"] = float(stats.spearmanr(pear, var_z)[0])
p(f"  Spearman n05 vs Pearson norm {out['spearman_n05_logPearson']:+.3f}; n05 vs var_z {out['spearman_n05_varz']:+.3f}; "
  f"Pearson norm vs var_z {out['spearman_logPearson_varz']:+.3f}")
json.dump(out, open(os.path.join(RES, "c1c4err2_s1b.json"), "w"), indent=1)
p("DONE")
