#!/usr/bin/env python3
"""
Post-hoc descriptive context for the *same* 21 prescribed features.

This script performs no new hypothesis test and no new inference. It only
describes the magnitude of the observed group differences relative to
within-group variability, to support interpretation of the pre-specified
(negative) Holm decision. Not used for the decision rule.

Output: results/experiment_0_1/descriptive_effect_sizes.csv.gz
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

BASE = Path(__file__).resolve().parents[2]
RES = BASE / "results" / "experiment_0_1"

feat = pd.read_csv(RES / "repertoire_feature_matrix.csv.gz")
fres = pd.read_csv(RES / "feature_results.csv.gz")
features = [c for c in feat.columns if c not in ("repertoire_id", "label_positive")]
pos = feat["label_positive"].astype(str).str.lower().eq("true")
Xp, Xn = feat.loc[pos, features], feat.loc[~pos, features]

sd_pos = Xp.std(ddof=1).to_numpy()
sd_neg = Xn.std(ddof=1).to_numpy()
pooled_sd = np.sqrt((sd_pos**2 + sd_neg**2) / 2)
diff = Xp.mean().to_numpy() - Xn.mean().to_numpy()
cohens_d = diff / pooled_sd
se_diff = np.sqrt(sd_pos**2 / len(Xp) + sd_neg**2 / len(Xn))
mde_80 = (norm.ppf(0.975) + norm.ppf(0.80)) * se_diff  # two-sided alpha .05

out = pd.DataFrame(
    {
        "feature": features,
        "positive_mean": Xp.mean().to_numpy(),
        "negative_mean": Xn.mean().to_numpy(),
        "difference_pos_minus_neg": diff,
        "sd_positive": sd_pos,
        "sd_negative": sd_neg,
        "pooled_sd": pooled_sd,
        "cohens_d": cohens_d,
        "se_of_difference": se_diff,
        "min_detectable_abs_difference_80pct_power": mde_80,
        "observed_abs_over_MDE": np.abs(diff) / mde_80,
    }
)
# Attach the prescribed pointwise 95% bootstrap interval expressed in pooled-SD
# units (descriptive only; intervals remain pointwise and unadjusted).
fres_idx = fres.set_index("feature")
out["bootstrap_ci_lower_95"] = fres_idx.loc[out["feature"], "bootstrap_ci_lower_95"].to_numpy()
out["bootstrap_ci_upper_95"] = fres_idx.loc[out["feature"], "bootstrap_ci_upper_95"].to_numpy()
out["bootstrap_ci_lower_in_pooled_sd"] = out["bootstrap_ci_lower_95"] / out["pooled_sd"]
out["bootstrap_ci_upper_in_pooled_sd"] = out["bootstrap_ci_upper_95"] / out["pooled_sd"]
# keep the prescribed feature order (length, then alphabetical AA as in analysis.py)
order = ["mean_junction_length"] + [f"aa_pct_{a}" for a in "ACDEFGHIKLMNPQRSTVWY"]
out = out.set_index("feature").loc[order].reset_index()
out.to_csv(
    RES / "descriptive_effect_sizes.csv.gz",
    index=False,
    compression={"method": "gzip", "mtime": 0},
)

pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 30)
print(out.to_string(index=False, float_format=lambda v: f"{v:.6g}"))
print("\nmax |Cohen's d| =", float(np.abs(cohens_d).max()))
print("features with |d| >= 0.5:", int((np.abs(cohens_d) >= 0.5).sum()))
print("max |observed diff| / MDE80 =", float((np.abs(diff) / mde_80).max()))

# Sanity: this file must remain aligned with the pre-specified results table.
merged = out.merge(fres[["feature", "difference_pos_minus_neg", "holm_adjusted_p_value"]],
                   on="feature", suffixes=("", "_prescribed"))
assert np.allclose(merged["difference_pos_minus_neg"],
                   merged["difference_pos_minus_neg_prescribed"], atol=1e-12)
print("alignment with feature_results: OK")
