#!/usr/bin/env python
"""
02b_posthoc_checks.py -- POST HOC (written after the real-label results were seen) descriptive checks.
Not preregistered, not part of Amendment A1. Reads saved outputs only; no new label use, no refitting.

1. Post-run hash verification of every file recorded in 02_prerun_provenance.json.
2. H4 lower-tail position (anti-learning-type diagnostic) for each H4 variant from the saved null_h4;
   the frozen design specifies upper-tail tests for H4, so these lower-tail values are descriptive only.
3. P1/P2/P3 standardised effects (observed - null mean)/null SD from saved nulls.
Writes /workspace/results/statistics/02_cycle1_primary/posthoc_descriptive_checks.json
"""
import hashlib
import json
import os

import numpy as np

RUN = "/workspace/results/statistics/02_cycle1_primary"
PROV = "/workspace/work/statistics/02_prerun_provenance.json"
OUT = os.path.join(RUN, "posthoc_descriptive_checks.json")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    with open(PROV) as fh:
        prov = json.load(fh)
    hashes = {}
    for key, rec in prov["files"].items():
        now = sha256(rec["path"])
        hashes[key] = {"path": rec["path"], "prerun_sha256": rec["sha256"], "postrun_sha256": now,
                       "unchanged": now == rec["sha256"]}
    with open(os.path.join(RUN, "results.json")) as fh:
        res = json.load(fh)
    nd = np.load(os.path.join(RUN, "null_distributions.npz"))
    null_h4 = nd["null_h4"]
    names = ["all29_primary", "length8", "centralAA20", "publicness5"]
    h4 = {}
    for i, nm in enumerate(names):
        obs = res["H4"]["variants"][nm]["observed"]
        nul = null_h4[:, i]
        h4[nm] = {"observed": obs, "null_mean": float(nul.mean()), "null_sd": float(nul.std(ddof=1)),
                  "null_q2.5": float(np.quantile(nul, 0.025)),
                  "standardised": float((obs - nul.mean()) / nul.std(ddof=1)),
                  "p_lower_descriptive": float((1 + np.sum(nul <= obs + 1e-12)) / (len(nul) + 1)),
                  "p_upper_frozen": res["H4"]["variants"][nm]["p_raw"]}
    i3 = [str(s) for s in nd["h3_names"]].index("T_2-5")
    ik = [str(s) for s in nd["h1b_names"]].index("TPM_tau0.05")
    eff = {"P1": (res["H1_pred"]["observed_mean_auc"], nd["null_h1"][:, 0]),
           "P2": (res["H1_assoc"]["observed"], nd["Kall"][ik, 1:].astype(float)),
           "P3": (res["H3"]["observed"], nd["H3all"][i3, 1:])}
    std = {k: {"observed": float(o), "null_mean": float(n.mean()), "null_sd": float(n.std(ddof=1)),
               "standardised_effect": float((o - n.mean()) / n.std(ddof=1))} for k, (o, n) in eff.items()}
    out = {"label": "POST HOC descriptive checks (written after results were seen); not preregistered; "
                    "not Amendment A1",
           "postrun_hash_verification": hashes,
           "all_prerun_files_unchanged": all(v["unchanged"] for v in hashes.values()),
           "H4_lower_tail_descriptive": h4, "primary_standardised_effects": std}
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
