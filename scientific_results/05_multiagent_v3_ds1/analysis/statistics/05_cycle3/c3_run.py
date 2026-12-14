"""Cycle 3 primary test P5 (H6, within-repertoire convergence): execution script.

  --labels random : rehearsal with a seeded random balanced label vector (allowed now).
  --labels real   : the ONLY path that reads label_positive (via c3_core.load_labels_real).
                    Requires the freeze manifest and matching SHA-256 of c3_run.py, c3_core.py and
                    label_free_scores.npz. NOT run in the design delegation (D21).

The score vector is frozen and label-free, so permuting the repertoire labels of the fixed score
matrix IS whole-pipeline permutation. P5 = single-step minP over the 3 frozen components
(g_ind1, g_tail, l5_tail), two-sided |mean_pos - mean_neg|, B permutations + observed.
Refuses to write into an existing output directory.
"""
import os
import sys
import json
import time
import argparse
import numpy as np
from scipy.stats import skew

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import c3_core as C

DES = "/workspace/results/statistics/05_cycle3_design"
NPZ = os.path.join(DES, "label_free_scores.npz")
MANIFEST = os.path.join(DES, "freeze_manifest_cycle3.json")
OUT_REAL = "/workspace/results/statistics/06_cycle3_primary"
OUT_RANDOM = "/workspace/work/statistics/05_cycle3/rehearsal_random"
PRIOR = {"P1": 0.333, "P2": 0.1375, "P3": 0.045, "P4": 0.2207}
COMPONENTS = ["g_ind1", "g_tail", "l5_tail"]


def holm(pdict):
    keys = sorted(pdict, key=lambda k: pdict[k])
    m = len(keys)
    adj, run = {}, 0.0
    for i, k in enumerate(keys):
        run = max(run, min(1.0, (m - i) * pdict[k]))
        adj[k] = run
    return adj


def mc_ci(p, B):
    k = int(round(p * (B + 1))) - 1
    return C.clopper_pearson(k, B)


def verify(labels):
    h_npz = C.sha256_file(NPZ)
    with open(NPZ + ".sha256") as fh:
        side = fh.read().split()[0]
    if h_npz != side:
        sys.exit("ABORT: label_free_scores.npz hash does not match its sidecar")
    info = {"sha256_npz": h_npz, "sha256_c3_run": C.sha256_file(os.path.abspath(__file__)),
            "sha256_c3_core": C.sha256_file(os.path.join(HERE, "c3_core.py")), "manifest_checked": False}
    if os.path.exists(MANIFEST):
        man = json.load(open(MANIFEST))
        files = man["files"]
        for key, path in (("sha256_npz", NPZ), ("sha256_c3_run", os.path.abspath(__file__)),
                          ("sha256_c3_core", os.path.join(HERE, "c3_core.py"))):
            if files.get(path) != info[key]:
                sys.exit(f"ABORT: {path} does not match the freeze manifest")
        info["manifest_checked"] = True
    elif labels == "real":
        sys.exit("ABORT: --labels real requires the freeze manifest")
    return info


def perm_p_single(x, y, Yp):
    Yall = np.vstack([y[None, :], Yp]).astype(float)
    d = (Yall @ x) / Yall.sum(1) - ((1 - Yall) @ x) / (1 - Yall).sum(1)
    t = np.abs(d)
    return float(d[0]), float(np.mean(t >= t[0] - 1e-9 * max(t.max(), 1e-300)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", choices=["random", "real"], required=True)
    ap.add_argument("--seed", type=int, default=20261390, help="random-label seed (rehearsal only)")
    ap.add_argument("--B", type=int, default=9999)
    ap.add_argument("--permseed", type=int, default=20261399)
    ap.add_argument("--out", default=None)
    ap.add_argument("--force_candidates", action="store_true", help="rehearsal only: exercise candidate path")
    a = ap.parse_args()
    if a.labels == "real" and (a.out not in (None, OUT_REAL) or a.force_candidates):
        sys.exit("ABORT: --labels real uses the frozen output directory and no rehearsal options")
    out = a.out or (OUT_REAL if a.labels == "real" else OUT_RANDOM)
    if os.path.exists(out):
        sys.exit(f"ABORT: output directory exists, refusing to overwrite: {out}")
    t0 = time.perf_counter()
    info = verify(a.labels)
    z = np.load(NPZ, allow_pickle=False)
    rep_ids = [str(r) for r in z["rep_ids"]]
    assert [str(c) for c in z["components"]] == COMPONENTS
    S = z["S"]
    cov = z["cov"]
    cov_names = [str(c) for c in z["cov_names"]]
    diag = z["diag"]
    diag_names = [str(c) for c in z["diag_names"]]
    meta_ids, _ = C.read_metadata_ids()
    assert meta_ids == rep_ids, "repertoire order mismatch"
    if a.labels == "real":
        y = C.load_labels_real(rep_ids)
    else:
        y = C.random_labels(a.seed)
    assert y.sum() == 50 and len(y) == 100
    os.makedirs(out, exist_ok=False)
    Yp = C.perm_labels(y, a.B, a.permseed)
    res = {"labels": a.labels, "random_label_seed": a.seed if a.labels == "random" else None,
           "B": a.B, "permseed": a.permseed, "verification": info, "components": COMPONENTS}
    r = C.minp_test(S, y, Yp)
    sd = S.std(0, ddof=1)
    res["P5"] = r["P"]
    res["P5_mc_ci95"] = mc_ci(r["P"], a.B)
    res["P5_mc_borderline"] = bool(res["P5_mc_ci95"][0] <= 0.05 <= res["P5_mc_ci95"][1])
    res["component"] = {c: {"d_pos_minus_neg": float(r["d_obs"][j]), "d_over_sd": float(r["d_obs"][j] / sd[j]),
                            "raw_p": float(r["comp_raw_p"][j]), "minP_adjusted_p": float(r["comp_adj_p"][j]),
                            "higher_in": ("label_1" if r["d_obs"][j] > 0 else "label_0")}
                        for j, c in enumerate(COMPONENTS)}
    minraw = min(res["component"][c]["raw_p"] for c in COMPONENTS)
    res["leading_components"] = [c for c in COMPONENTS if res["component"][c]["raw_p"] == minraw]
    # covariate-conditioned secondary reading (label-free OLS residualisation, same permutations)
    Xc = np.column_stack([np.ones(100), cov])
    beta, *_ = np.linalg.lstsq(Xc, S, rcond=None)
    ra = C.minp_test(S - Xc @ beta, y, Yp)
    res["P5adj"] = ra["P"]
    res["P5adj_mc_ci95"] = mc_ci(ra["P"], a.B)
    res["P5adj_component_adjusted_p"] = dict(zip(COMPONENTS, map(float, ra["comp_adj_p"])))
    res["P5adj_covariates"] = cov_names
    # cross-cycle Holm (P1-P5)
    allp = dict(PRIOR)
    allp["P5"] = res["P5"]
    res["cross_cycle_holm"] = holm(allp)
    # descriptive: covariates and diagnostics by class (no inferential weight)
    desc = {}
    for nm, x in list(zip(cov_names, cov.T)) + list(zip(diag_names, diag.T)):
        d, p = perm_p_single(x, y, Yp)
        desc[nm] = {"mean_label_1": float(x[y == 1].mean()), "mean_label_0": float(x[y == 0].mean()),
                    "d_pos_minus_neg": d, "perm_p_two_sided_descriptive": p}
    res["descriptive_by_class"] = desc
    # distribution shape per component
    shape = {}
    for j, c in enumerate(COMPONENTS):
        x = S[:, j]
        hi_cls = 1 if x[y == 1].mean() > x[y == 0].mean() else 0
        xh, xl = np.sort(x[y == hi_cls])[::-1], x[y != hi_cls]
        gap = xh.mean() - xl.mean()
        top10_share = float((xh[:10] - xl.mean()).sum() / 50 / gap) if gap != 0 else None
        o = np.argsort(-x, kind="stable")
        shape[c] = {"higher_class": f"label_{hi_cls}",
                    "median_label_1": float(np.median(x[y == 1])), "median_label_0": float(np.median(x[y == 0])),
                    "sd_label_1": float(x[y == 1].std(ddof=1)), "sd_label_0": float(x[y == 0].std(ddof=1)),
                    "skew_label_1": float(skew(x[y == 1])), "skew_label_0": float(skew(x[y == 0])),
                    "n_label_1_in_top10": int(y[o[:10]].sum()), "n_label_1_in_bottom10": int(y[o[-10:]].sum()),
                    "share_of_mean_difference_from_top10_of_higher_class": top10_share}
    res["distribution_shape"] = shape
    # reading-rule helper flags (exact definitions in design_preregistration_cycle3.md section 7)
    cp = {c: res["component"][c]["minP_adjusted_p"] for c in COMPONENTS}
    pos = res["P5"] <= 0.05
    res["flags"] = {
        "R3_1_P5_le_0.05": pos,
        "R3_4_increase_pattern_g_tail": pos and cp["g_tail"] <= 0.05,
        "R3_4_increase_pattern_l5_tail": pos and cp["l5_tail"] <= 0.05,
        "R3_4_g_ind1_only": pos and cp["g_ind1"] <= 0.05 and cp["g_tail"] > 0.05 and cp["l5_tail"] > 0.05,
        "R3_5_P5adj_le_0.05": res["P5adj"] <= 0.05,
    }
    # candidates (label-free clusters) only if P5 <= 0.05 (or rehearsal force)
    if pos or (a.force_candidates and a.labels == "random"):
        cand = json.loads(str(z["candidates_json"]))
        lead = res["leading_components"][0]
        j = COMPONENTS.index(lead)
        hc = 1 if res["component"][lead]["d_pos_minus_neg"] > 0 else 0
        idx = [i for i in np.argsort(-S[:, j], kind="stable") if y[i] == hc][:10]
        res["candidates_file"] = "candidates_hypotheses_only.json"
        with open(os.path.join(out, "candidates_hypotheses_only.json"), "w") as fh:
            json.dump({"caveat": ("Hypotheses only. Label-free within-repertoire Hamming-1 clusters (size>=3, ranked "
                                  "by excess over LOO expectation) from the 10 highest-scoring repertoires of the "
                                  "higher class on the leading component. Not individually tested; may be technical "
                                  "error stars; no external database queries."),
                       "forced_rehearsal": bool(not pos), "leading_component": lead, "class": f"label_{hc}",
                       "repertoires": {rep_ids[i]: cand[str(i)] for i in idx}}, fh, indent=1)
    res["runtime_s"] = time.perf_counter() - t0
    res["statement"] = "exploratory; same previously explored data; no independent validation"
    with open(os.path.join(out, "label_vector.json"), "w") as fh:
        json.dump({"rep_ids": rep_ids, "y": y.tolist(), "labels": a.labels}, fh)
    with open(os.path.join(out, "cycle3_results.json"), "w") as fh:
        json.dump(C.to_py(res), fh, indent=1)
    C.log(f"P5 = {res['P5']:.4f} MC95 {res['P5_mc_ci95']}; components " + ", ".join(
        f"{c}: d/sd {res['component'][c]['d_over_sd']:+.3f} raw {res['component'][c]['raw_p']:.4f} "
        f"adj {res['component'][c]['minP_adjusted_p']:.4f}" for c in COMPONENTS))
    C.log(f"P5adj = {res['P5adj']:.4f}; Holm {res['cross_cycle_holm']}; out {out}")


if __name__ == "__main__":
    main()
