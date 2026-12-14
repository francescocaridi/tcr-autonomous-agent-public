"""D15 / Amendment C2-A Sections 1-2: post-processing of the frozen Cycle 2 (H2') outputs.

Usage
  python 04b_postprocess.py <in_dir> <out_json>

<in_dir> must contain the four files written by the frozen c2_run.py:
  cycle2_results.json, candidates_top25_per_representation.tsv,
  permutation_statistics.npz, label_vector.json

Implements (amendment C2-A Sections 1-2; Reviewer D14 C-F1..C-F9 adopted verbatim):
  (i)    R2-9 manual sparse/dense classification (C-F1); dense precedence; fdr_hat null -> undetermined;
         no classification if P4 > 0.05.
  (ii)   leading representation(s) (C-F2): all representations owning a component whose
         component_raw_p equals (exactly) the minimum over the 8 P4 components.
  (iii)  R2-8 and R2-10 evaluated in every leading representation with C-F2 aggregation
         (supportive -> must hold in all; weakening caveat -> applies if in any; disagreement ->
         "representation-dependent").
  (iv)   corrected candidate maxT p* (C-F3), floor 1/(B+1).
  (v)    grid-level candidate p_grid (Section 2(c)) from npz "P4" columns 0,2,4,6, row 0 = observed,
         tolerance 1e-6, floor 1/(B+1); Bonferroni p* <= 0.0125 reported as cross-check only.
  (vi)   rho_Z (Section 2(b)); Yall regenerated exactly as c2_run.py and verified against
         npz "Yall_first_rows" (STOP on mismatch); Z rank; standardised-C2 variance of the 5 PCs.
  (vii)  Clopper-Pearson 95% MC intervals (C-F9) for permutation p values lacking one.
  (viii) exact Clopper-Pearson 95% intervals for the C-F7 power counts (S01-S07 P4, N0, N1).
  (ix)   sha256 of every input file.
  plus: mechanical outcome flag vs manual rule comparison, and a pre-declared selector of the
  prescribed interpretation wording (wording strings fixed in this file BEFORE the real run).

Pre-declared operational choices (fixed before any real-label output exists):
  * C-F4 "about 1-2 junctions per carrier repertoire": pooled junctions / pooled carrier repertoires
    <= RARE_JPC_MAX (2.5) -> described as "rare k-mer frequency/presence difference".
  * R2-8 "balanced": top25 imbalance_p_upper > 0.05; "imbalanced but not predominantly
    one-directional": imbalance p <= 0.05 with 0.2 < posfrac < 0.8.
  * Doubled two-sided permutation p (p = min(1, 2*min tail)): the CI is reported both by the
    literal C-F9 formula and as 2 x the Clopper-Pearson interval of the one-sided tail p; the wider
    one is used for MC-borderline labelling.
  * Cycle 1 inputs P1-P3 were permutation p values with B = 1999 (Cycle 1 results.json); their
    intervals use B = 1999 and are cross-checked against the stored Cycle 1 intervals.
  * Verification-only recomputation: B0 (stored in the npz for all B+1 rows) is recomputed from the
    regenerated Yall with the frozen c2_core functions to verify the whole permutation sequence used
    for the rho_Z reference. No new inferential quantity is produced by this check.

Labels: this script never reads label_positive. Labels enter only via <in_dir>/label_vector.json.
c2_core.load_base() (frozen, imported read-only) reads only repertoire ids/filenames from metadata,
exactly as in the frozen run, to rebuild the label-free covariate matrix P["Z"].
"""
import os
import sys
import csv
import json
import time
import hashlib
import platform

import numpy as np
from scipy import stats as ss

C2_DIR = "/workspace/work/statistics/03_cycle2"
sys.path.insert(0, C2_DIR)
import c2_core as C  # noqa: E402  (frozen module, read-only import)

POWER_JSON = "/workspace/results/statistics/03_cycle2_design/power_simulation_cycle2.json"
CYCLE1_RESULTS_JSON = "/workspace/results/statistics/02_cycle1_primary/results.json"
PERM_SEED = 20261212
ALPHA = 0.05
BONF_ALPHA = ALPHA / 4.0
GRID_TOL = 1e-6
CF3_TOL = 1e-6
REPS = list(C.REP_NAMES)
MAX_COLS = [0, 2, 4, 6]
B_CYCLE1 = 1999
RARE_JPC_MAX = 2.5
POWER_PREFIXES = ["S01_", "S02_", "S03_", "S04_", "S05_", "S06_", "S07_"]
INPUT_FILES = ["cycle2_results.json", "candidates_top25_per_representation.tsv",
               "permutation_statistics.npz", "label_vector.json"]

# ----------------------------------------------------------------------------------------------
# Prescribed wording (preregistration R2-x as clarified by amendment C2-A / D14 C-F1..C-F9)
# ----------------------------------------------------------------------------------------------
W = {
    "R2-1_positive": "H2' association detected (exploratory)",
    "R2-1_borderline": "MC-borderline",
    "R2-2_not_surviving": ("significant within Cycle 2, not after accounting for all four primary "
                           "tests across cycles"),
    "CF6_rejection": ("repertoire labels are not exchangeable with respect to private-junction central "
                      "k-mer profiles (exploratory)"),
    "CF6_alt_i": ("(i) label-aligned donor, population, batch or construction structure. Cycle 1 showed "
                  "nominal symmetric rare-sharing homophily (P3 raw 0.045). A motif-space H p > 0.05 does "
                  "not exclude this, because the motif-space similarity is dense-dominated and nearly "
                  "uncorrelated with incidence-2 structure (r = -0.019)."),
    "CF6_alt_ii": ("(ii) a privateness-composition shift. The simulated P4 rejection rate at the "
                   "results-informed magnitude was 0.10."),
    "CF6_direction": ("Directionality (R2-8) modulates interpretation but is not a requirement for "
                      "'association detected', because H2' is two-sided."),
    "CF5_a": ("not shown to be separable from private fraction, length and the top-5 flank/length "
              "composition PCs"),
    "CF5_a_add": ("P4adj has reduced power when labels align with these covariates, so a co-occurring "
                  "central signal is not excluded"),
    "CF5_b": ("consistent with a flank/length-composition or privateness-composition driven signal "
              "(flank-spill and privateness simulations); central-specific structure not demonstrated"),
    "CF5_b_note": "Do not report 'flank-driven' as established.",
    "CF5_c": ("not reducible to these 8 covariates under linear adjustment; non-linear effects, C2 "
              "structure outside the 5 PCs, and unmeasured V/J, HLA or batch factors are not excluded"),
    "R2-5_C2_positive": ("flank/length composition difference of unknown origin: technical, germline, HLA, "
                         "disease, or a privateness composition shift"),
    "R2-5_all_positive": "central signal co-occurring with flank differences; V/J-linked selection not excluded",
    "R2-5_C2_null": "A null C2 does not exclude V/J effects beyond the simulated flank-spill sensitivity.",
    "R2-6_B0_nominal": ("consistent with, not confirmation of, the Cycle 1 post hoc observation, because the "
                        "data are the same; never evidence for H2'"),
    "R2-6_B0_general": "B0 is never evidence for H2'.",
    "R2-7_symmetric": "possibly label-aligned population, batch or construction structure",
    "R2-8_one": "predominantly one-directional",
    "R2-8_one_reading": "One-directional enrichment is consistent with a presence-type response or construction.",
    "R2-8_balanced_reading": "A balanced pattern is consistent with population or composition structure.",
    "CF2_repdep": "representation-dependent",
    "R2-9_dense_reading": "A dense pattern weakens the H2' reading.",
    "R2-10_gen": "concentrated in generation-favoured features",
    "R2-10_len": "length-associated",
    "R2-11_null": "expected to be dominated by false positives",
    "CF8_not_interpreted": ("If P4 > 0.05, none of these are interpreted (they are reported descriptively at "
                            "most): symmetric_homophily, one_directional, dense_shift, "
                            "generation_favoured_concentration, length_associated, best_component, "
                            "localisation p values, and candidate lists."),
    "CF8_P4adj_only": ("the P4adj result is reported as a secondary, hypothesis-generating observation and "
                       "is not evidence for H2'"),
    "CF8_general": ("No secondary or descriptive p is a finding on its own; the random-label rehearsal "
                    "produced three nominal descriptors."),
    "CF1_dense_flag": "nominal dense shift in >=1 representation",
    "CF4_rare": "rare k-mer frequency/presence difference",
    "R2-12": ("All results are exploratory. There is no claim of antigen specificity, mechanism or "
              "validation, and biology cannot be distinguished from construction."),
}


def cf7_text(pw):
    """C-F7 null wording with exact Clopper-Pearson 95% intervals substituted for the approximate
    lower bounds (amendment C2-A Section 1: point estimates with exact CP; 'power >= 0.8' and
    'bounds' not used)."""
    def f(key):
        e = pw[key]
        return f"{e['rate']:.2f} ({e['k']}/{e['n']}; exact Clopper-Pearson 95% interval {e['cp95'][0]:.2f}-{e['cp95'][1]:.2f})"
    return ("No H2' association was detected. Under the simulation's assumptions (one motif carried by all "
            "50 members of one class, implanted junctions forced to remain private and novel, base-null "
            "shortcut), estimated P4 power was: "
            f"{f('S02')} for an exact 4-mer at 0.02% witness rate; "
            f"{f('S04')} for a BLOSUM-degenerate motif at 0.02%; "
            f"{f('S06')} for a background-degenerate motif at 0.05%. "
            "These signals are therefore less likely, not excluded. The result is uninformative about "
            "subset-prevalence (HLA-restricted-like) signals up to 1% witness rate, multi-motif heterogeneous "
            "signals, and signals carried partly by recurrent (shared) junctions.")


# ----------------------------------------------------------------------------------------------
# Generic helpers
# ----------------------------------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def cp_exact(k, n, level=0.95):
    k, n = int(k), int(n)
    lo = ss.beta.ppf((1 - level) / 2, k, n - k + 1) if k > 0 else 0.0
    hi = ss.beta.ppf(1 - (1 - level) / 2, k + 1, n - k) if k < n else 1.0
    return [float(lo), float(hi)]


def perm_count(p, B):
    x = p * (B + 1)
    c = int(round(x)) - 1
    return max(0, min(B, c)), float(abs(x - round(x)))


def borderline(ci, thr=ALPHA):
    return bool(ci[0] <= thr <= ci[1])


def ci_perm(p, B, doubled=False):
    """C-F9 interval. Literal formula: CP(c, B) with c = round(p(B+1)) - 1 (== c2_core.mc_ci).
    For doubled two-sided p also 2 x CP of the one-sided tail; 'ci_used' is the wider one."""
    c, frac = perm_count(p, B)
    lit = cp_exact(c, B)
    out = {"p": float(p), "B": int(B), "c": c, "ci95_literal_CF9": lit, "nonint_residual": frac}
    used = lit
    if doubled:
        if p < 1.0:
            c1, frac1 = perm_count(p / 2.0, B)
            one = cp_exact(c1, B)
            dbl = [2 * one[0], min(1.0, 2 * one[1])]
            out["ci95_doubled_one_sided"] = dbl
            out["c_one_sided"] = c1
            used = [min(lit[0], dbl[0]), max(lit[1], dbl[1])]
        else:
            out["note"] = "two-sided p capped at 1; doubled interval not defined"
    out["ci95_used"] = used
    out["mc_borderline_0.05"] = borderline(used)
    return out


def pstar_cf3(p_maxT, d_abs, comp_obs_max, comp_raw_max, B):
    """C-F3: p* = max(p_maxT, component_raw_p[rep:max]) if |d| >= component_obs[rep:max] - 1e-6,
    else p_maxT; floor 1/(B+1)."""
    p = max(p_maxT, comp_raw_max) if d_abs >= comp_obs_max - CF3_TOL else p_maxT
    return float(max(p, 1.0 / (B + 1)))


# ----------------------------------------------------------------------------------------------
# (ii) leading representation(s), (i) R2-9, (iii) R2-8 / R2-10
# ----------------------------------------------------------------------------------------------
def leading_reps(raw_p):
    m = min(raw_p.values())
    comps = [k for k, v in raw_p.items() if v == m]
    reps = []
    for k in comps:
        r = k.split(":")[0]
        if r not in reps:
            reps.append(r)
    return {"min_component_raw_p": m, "components_at_min": comps, "leading_representations": reps,
            "n_leading": len(reps)}


def agreement(vals):
    vals = list(vals)
    if all(vals):
        return "all"
    if not any(vals):
        return "none"
    return W["CF2_repdep"]


def dense_criteria(loc):
    dense_reps = [r for r in REPS if loc[r]["dense_p_upper"] <= ALPHA]
    n329_reps = [r for r in REPS if loc[r]["N_absz_gt_3.29"]["frac_of_F"] > 0.01]
    return {"reps_dense_p_le_0.05": dense_reps, "n_reps_dense_p_le_0.05": len(dense_reps),
            "reps_N_absz_gt_3.29_frac_gt_0.01": n329_reps,
            "dense_criteria_met": bool(len(dense_reps) >= 2 or len(n329_reps) > 0)}


def sparse_rep_conditions(e):
    n = e["N_absz_gt_3.89"]
    fdr = n["fdr_hat"]
    c1 = n["obs"] >= 1
    c2 = n["frac_of_F"] <= 0.01
    c3 = (fdr is not None) and (fdr <= 0.5)
    return {"N_absz_gt_3.89_obs": n["obs"], "obs_ge_1": bool(c1), "frac_of_F": n["frac_of_F"],
            "frac_le_0.01": bool(c2), "fdr_hat": fdr, "fdr_hat_le_0.5": bool(c3),
            "all_leading_conditions": bool(c1 and c2 and c3)}


def classify_r29(p4, loc, leading):
    dc = dense_criteria(loc)
    all_dense_gt = all(loc[r]["dense_p_upper"] > ALPHA for r in REPS)
    per = {r: sparse_rep_conditions(loc[r]) for r in leading}
    agr = agreement(v["all_leading_conditions"] for v in per.values())
    sparse_met = bool(p4 <= ALPHA and all_dense_gt and agr == "all" and not dc["dense_criteria_met"])
    if p4 > ALPHA:
        cls = "not classified (P4 > 0.05; C-F1)"
    elif dc["dense_criteria_met"]:
        cls = "dense"
    elif sparse_met:
        cls = "sparse"
    else:
        cls = "undetermined"
    return {"classification": cls, "dense": dc, "dense_p_gt_0.05_in_all_4": bool(all_dense_gt),
            "leading_rep_sparse_conditions": per, "leading_rep_sparse_agreement": agr,
            "sparse_criteria_met": sparse_met,
            "reading": (W["R2-9_dense_reading"] if cls == "dense" else None)}


def eval_dir_bg(p4, loc, leading):
    per = {}
    for r in leading:
        e = loc[r]
        pf = e["top25_posfrac"]["obs"]
        ip = e["top25_posfrac"]["imbalance_p_upper"]
        extreme = (pf >= 0.8) or (pf <= 0.2)
        one = bool(ip <= ALPHA and extreme)
        if one:
            cat = "predominantly one-directional (" + ("pos" if pf >= 0.8 else "neg") + ")"
        elif ip <= ALPHA:
            cat = "imbalanced but not predominantly one-directional"
        else:
            cat = "balanced"
        gp = e["top25_prev_pct"]
        gen = bool(gp["p_two_sided"] <= ALPHA and gp["obs"] > gp["null_mean"])
        ln = bool(e["top25_len_resid"]["p_two_sided"] <= ALPHA)
        per[r] = {"top25_posfrac": pf, "imbalance_p_upper": ip, "one_directional": one,
                  "direction": ("pos" if pf >= 0.8 else "neg") if one else None, "direction_category": cat,
                  "prev_pct_obs": gp["obs"], "prev_pct_null_mean": gp["null_mean"],
                  "prev_pct_p_two_sided": gp["p_two_sided"], "generation_favoured": gen,
                  "len_resid_obs": e["top25_len_resid"]["obs"],
                  "len_resid_p_two_sided": e["top25_len_resid"]["p_two_sided"], "length_associated": ln}
    a_one = agreement(v["one_directional"] for v in per.values())
    dirs = sorted({v["direction"] for v in per.values() if v["one_directional"]})
    if a_one == "all" and len(dirs) == 1:
        r28 = W["R2-8_one"] + f" ({dirs[0]}-enriched)"
        r28_reading = W["R2-8_one_reading"]
    elif a_one == "all":
        r28 = W["CF2_repdep"] + " (one-directional in every leading representation but in opposite directions)"
        r28_reading = None
    elif a_one == "none":
        cats = {v["direction_category"] for v in per.values()}
        if cats == {"balanced"}:
            r28 = "not predominantly one-directional (balanced in every leading representation)"
            r28_reading = W["R2-8_balanced_reading"]
        else:
            r28 = "not predominantly one-directional"
            r28_reading = None
    else:
        r28 = W["CF2_repdep"] + " (one-directional in some but not all leading representations; not asserted)"
        r28_reading = None
    a_gen = agreement(v["generation_favoured"] for v in per.values())
    a_len = agreement(v["length_associated"] for v in per.values())
    applies = p4 <= ALPHA
    return {"per_leading_representation": per,
            "R2-8": {"applies (P4<=0.05)": bool(applies), "agreement": a_one,
                     "classification_if_applicable": r28, "reading_if_applicable": r28_reading,
                     "classification": r28 if applies else "not applicable (P4 > 0.05; C-F8)"},
            "R2-10_generation_favoured": {"applies (P4<=0.05)": bool(applies), "agreement": a_gen,
                                          "caveat_triggered_any_leading": bool(a_gen != "none"),
                                          "caveat": (W["R2-10_gen"] if (applies and a_gen != "none") else None)},
            "R2-10_length_associated": {"applies (P4<=0.05)": bool(applies), "agreement": a_len,
                                        "caveat_triggered_any_leading": bool(a_len != "none"),
                                        "caveat": (W["R2-10_len"] if (applies and a_len != "none") else None)}}


# ----------------------------------------------------------------------------------------------
# (iv)/(v) candidates
# ----------------------------------------------------------------------------------------------
def read_tsv(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows


def process_candidates(rows, res, P4all, B, p4):
    comp_obs = res["P4"]["component_obs"]
    comp_raw = res["P4"]["component_raw_p"]
    Mmax = P4all[:, MAX_COLS].max(1)
    floor = 1.0 / (B + 1)
    out = []
    for r in rows:
        rep = r["representation"]
        g = REPS.index(rep)
        d = float(r["d"])
        ad = abs(d)
        p_tsv = float(r["p_maxT_within_representation"])
        ps = pstar_cf3(p_tsv, ad, comp_obs[rep + ":max"], comp_raw[rep + ":max"], B)
        p_re = max(float(np.mean(P4all[:, 2 * g] >= ad - GRID_TOL)), floor)
        pg = max(float(np.mean(Mmax >= ad - GRID_TOL)), floor)
        rp, rn = int(r["reps_present_pos"]), int(r["reps_present_neg"])
        jp, jn = int(r["junctions_pos"]), int(r["junctions_neg"])
        jpc_pool = (jp + jn) / (rp + rn) if (rp + rn) > 0 else None
        rare = bool(jpc_pool is not None and jpc_pool <= RARE_JPC_MAX)
        ind = bool(ps <= ALPHA)
        grid = bool(pg <= ALPHA)
        out.append({
            "representation": rep, "rank": int(r["rank"]), "feature": r["feature"], "d": d,
            "z": float(r["z"]), "direction": r["direction"],
            "p_perm_two_sided_descriptive_never_for_significance": float(r["p_perm_two_sided"]),
            "p_maxT_within_tsv": p_tsv, "p_star_CF3": ps, "p_star_ci95": cp_exact(perm_count(ps, B)[0], B),
            "p_maxT_within_recomputed_tol1e-6_verification": p_re,
            "p_star_matches_recomputed": bool(abs(ps - p_re) < 0.5 / (B + 1)),
            "p_star_mc_borderline_0.05": borderline(cp_exact(perm_count(ps, B)[0], B)),
            "p_grid": pg, "p_grid_ci95": cp_exact(perm_count(pg, B)[0], B),
            "p_grid_mc_borderline_0.05": borderline(cp_exact(perm_count(pg, B)[0], B)),
            "bonferroni4_p_star": float(min(1.0, 4 * ps)), "p_star_le_0.0125_crosscheck": bool(ps <= BONF_ALPHA),
            "reps_present_pos": rp, "reps_present_neg": rn, "junctions_pos": jp, "junctions_neg": jn,
            "junctions_per_carrier_pos": (jp / rp if rp else None),
            "junctions_per_carrier_neg": (jn / rn if rn else None),
            "junctions_per_carrier_pooled": jpc_pool,
            "CF4_rare_kmer_description": rare,
            "pooled_prev_pct": float(r["pooled_prev_pct"]),
            "carrier_len_resid_vs_prev_decile": float(r["carrier_len_resid_vs_prev_decile"]),
            "criterion_p_star_le_0.05": ind, "criterion_p_grid_le_0.05": grid,
            "call_individually_significant_within_representation": (ind if p4 <= ALPHA else None),
            "call_significant_across_four_representation_grid": (grid if p4 <= ALPHA else None),
            "call_description": ((W["CF4_rare"] if rare else "k-mer frequency difference (not low-count by the "
                                  "pre-declared 2.5 junctions/carrier rule)") if (p4 <= ALPHA and (ind or grid))
                                 else None)})
    summ = {}
    for rep in REPS:
        cs = [c for c in out if c["representation"] == rep]
        summ[rep] = {"n": len(cs), "n_p_star_le_0.05": sum(c["criterion_p_star_le_0.05"] for c in cs),
                     "n_p_grid_le_0.05": sum(c["criterion_p_grid_le_0.05"] for c in cs),
                     "n_p_star_le_0.0125": sum(c["p_star_le_0.0125_crosscheck"] for c in cs),
                     "min_p_star": min(c["p_star_CF3"] for c in cs), "min_p_grid": min(c["p_grid"] for c in cs),
                     "n_tsv_p_differs_from_p_star": sum(abs(c["p_star_CF3"] - c["p_maxT_within_tsv"]) > 1e-12
                                                         for c in cs),
                     "n_p_star_mismatch_recomputed": sum(not c["p_star_matches_recomputed"] for c in cs)}
    status = ("calls permitted (P4 <= 0.05; C-F3/C-F4/Section 2(c))" if p4 <= ALPHA else
              "list " + W["R2-11_null"] + "; not interpreted; no candidate claims (P4 > 0.05; R2-11/C-F8)")
    return out, summ, status


# ----------------------------------------------------------------------------------------------
# (vi) rho_Z
# ----------------------------------------------------------------------------------------------
def rho_z_block(lv, npz, res, B):
    info = {}
    t0 = time.perf_counter()
    base = C.load_base()
    feat = C.base_features(base)
    pf = base["n_private"] / base["n_unique"]
    P = C.prepare(feat, pf)
    info["label_free_rebuild_s"] = time.perf_counter() - t0
    checks = {}
    checks["rep_ids_match_label_vector"] = bool(list(base["rep_ids"]) == list(lv["rep_ids"]))
    checks["features_kept_match"] = bool({k: int(P["X"][k].shape[1]) for k in REPS} == res["features_kept"])
    checks["c2_columns_match"] = bool(int(P["X2"].shape[1]) == int(res["c2_columns"]))
    if not checks["rep_ids_match_label_vector"]:
        return None, {"checks": checks, "status": "STOPPED: rep_ids mismatch"}
    y = np.array(lv["y"], dtype=np.int64)
    assert y.sum() == 50 and len(y) == 100
    rng = np.random.default_rng(PERM_SEED)
    Yall = np.vstack([y[None, :]] + [rng.permutation(y)[None, :] for _ in range(B)])
    first = npz["Yall_first_rows"]
    checks["Yall_first_rows_equal"] = bool(first.shape == Yall[:5].shape and np.array_equal(first, Yall[:5]))
    checks["Yall_rows_balanced"] = bool(np.all(Yall.sum(1) == 50))
    if not checks["Yall_first_rows_equal"]:
        return None, {"checks": checks, "status": "STOPPED: regenerated Yall first rows differ from npz"}
    # verification-only: recompute stored B0 for all rows with the frozen functions
    b0 = C.b0_stat(C.weights_from_labels(Yall), P["pf_std"])
    diff = np.abs(b0.astype(np.float64) - npz["B0"].astype(np.float64))
    checks["B0_all_rows_max_abs_diff"] = float(diff.max())
    checks["B0_all_rows_match_tol1e-5"] = bool(diff.max() < 1e-5)
    Z = np.asarray(P["Z"], dtype=np.float64)
    sv = np.linalg.svd(Z, compute_uv=False)
    rank = int(np.linalg.matrix_rank(Z))
    Q, _ = np.linalg.qr(Z)                         # same projection basis as c2_core.prepare
    Yf = Yall.astype(np.float64)
    n1 = Yf.sum(1, keepdims=True)
    n0 = Yf.shape[1] - n1
    Wy = Yf / n1 - (1.0 - Yf) / n0                 # weights_from_labels, float64
    R = Wy - (Wy @ Q) @ Q.T
    rho = (R ** 2).sum(1) / (Wy ** 2).sum(1)
    # SVD-based check of the projection (rank-revealing)
    U = np.linalg.svd(Z, full_matrices=False)[0][:, :rank]
    R2 = Wy[:1] - (Wy[:1] @ U) @ U.T
    rho0_svd = float((R2 ** 2).sum() / (Wy[:1] ** 2).sum())
    tol = 1e-9 * max(1.0, float(np.abs(rho).max()))
    p_lower = float(np.mean(rho <= rho[0] + tol))
    null = rho[1:]
    # label-free C2 PC variance
    nel = feat["nel"].astype(float)
    X2, ok2 = C.standardise(feat["c2"] / nel[:, None])
    X2c = X2 - X2.mean(0)
    U2, s2, _ = np.linalg.svd(X2c, full_matrices=False)
    var = s2 ** 2
    pcs = U2[:, :C.N_C2_PCS] * s2[:C.N_C2_PCS]
    checks["Z_pcs_reproduced_max_abs_diff"] = float(np.abs(pcs - Z[:, 3:3 + C.N_C2_PCS]).max())
    out = {
        "definition": "rho_Z(y) = ||(I-H_Z) w_y||^2 / ||w_y||^2; Z = [1, private fraction, mean eligible length, 5 C2 PCs]",
        "use": ("descriptive only; conditions the P4adj reading under C-F5 (low rho_Z -> P4adj deflated); "
                "never evidence for or against H2'"),
        "observed": float(rho[0]), "observed_via_svd_projection_check": rho0_svd,
        "lower_tail_p": p_lower, "lower_tail_p_ci95": cp_exact(perm_count(p_lower, B)[0], B),
        "null_mean": float(null.mean()), "null_q2.5": float(np.quantile(null, 0.025)),
        "null_q97.5": float(np.quantile(null, 0.975)), "null_min": float(null.min()), "null_max": float(null.max()),
        "analytic_null_expectation_1_minus_(rank-1)/99": float(1 - (rank - 1) / 99.0),
        "n_rows": int(len(rho)), "perm_seed": PERM_SEED, "B": int(B),
        "Z_shape": list(Z.shape), "Z_rank": rank, "Z_singular_values": sv.tolist(),
        "Z_condition_number": float(sv[0] / sv[-1]),
        "C2_standardised_columns": int(X2.shape[1]),
        "C2_variance_fraction_top5_PCs": float(var[:C.N_C2_PCS].sum() / var.sum()),
        "C2_variance_fraction_per_PC_1to5": (var[:C.N_C2_PCS] / var.sum()).tolist(),
        "alignment_note": ("observed labels more aligned with Z than >=95% of permutations (lower-tail p <= 0.05): "
                           "P4adj reading conditioned per C-F5 (deflated, conservative)" if p_lower <= ALPHA else
                           "no unusual label-Z alignment relative to the permutation reference (lower-tail p > 0.05)")}
    info.update({"checks": checks, "status": "ok"})
    return out, info


# ----------------------------------------------------------------------------------------------
# (vii) C-F9 intervals, (viii) power CP
# ----------------------------------------------------------------------------------------------
def cf9_intervals(res, B, cyc1):
    out = {"stored_intervals_verification": {}, "components": {}, "localisation": {}, "decomposition": {},
           "cross_cycle_inputs": {}}
    for key in ("P4", "P4adj", "C2"):
        mine = ci_perm(res[key]["p"], B)["ci95_literal_CF9"]
        out["stored_intervals_verification"][key] = {"stored": res[key]["mc_ci95"], "recomputed": mine,
                                                     "match": bool(np.allclose(mine, res[key]["mc_ci95"], atol=1e-12))}
        out["components"][key] = {
            "raw": {k: ci_perm(v, B) for k, v in res[key]["component_raw_p"].items()},
            "adj_minP": {k: ci_perm(v, B) for k, v in res[key]["component_adj_p_minP"].items()}}
    b0 = res["B0_private_fraction"]
    mine = ci_perm(b0["p_two_sided"], B)["ci95_literal_CF9"]
    out["stored_intervals_verification"]["B0"] = {
        "stored": b0["mc_ci95"], "recomputed": mine, "match": bool(np.allclose(mine, b0["mc_ci95"], atol=1e-12)),
        "note": "B0 p is an upper-tail p of |d| (single tail of an absolute statistic), not a doubled p"}
    for rep in REPS:
        e = res["localisation"][rep]
        out["localisation"][rep] = {
            "dense_p_upper": ci_perm(e["dense_p_upper"], B),
            "N_absz_gt_3.29.p_upper": ci_perm(e["N_absz_gt_3.29"]["p_upper"], B),
            "N_absz_gt_3.89.p_upper": ci_perm(e["N_absz_gt_3.89"]["p_upper"], B),
            "top25_posfrac.imbalance_p_upper": ci_perm(e["top25_posfrac"]["imbalance_p_upper"], B),
            "top25_prev_pct.p_two_sided": ci_perm(e["top25_prev_pct"]["p_two_sided"], B, doubled=True),
            "top25_len_resid.p_two_sided": ci_perm(e["top25_len_resid"]["p_two_sided"], B, doubled=True)}
    dm = res["decomposition_motifspace_similarity"]
    out["decomposition"] = {"H_p_upper": ci_perm(dm["H_p_upper"], B),
                            "A_p_two_sided": ci_perm(dm["A_p_two_sided"], B, doubled=True)}
    raw = res["cross_cycle_holm"]["raw"]
    stored_c1 = cyc1["primary_family"]["p_monte_carlo_ci95_clopper_pearson"]
    for i, k in enumerate(["P1", "P2", "P3"]):
        e = ci_perm(raw[k], B_CYCLE1)
        e["source"] = "Cycle 1 permutation p, B = 1999 (results.json B / cfg.n_perm)"
        e["stored_cycle1_ci95"] = stored_c1[i]
        e["matches_stored_cycle1"] = bool(np.allclose(e["ci95_literal_CF9"], stored_c1[i], atol=1e-9))
        out["cross_cycle_inputs"][k] = e
    e4 = ci_perm(raw["P4"], B)
    e4["source"] = "Cycle 2 P4, B = 9999"
    out["cross_cycle_inputs"]["P4"] = e4
    lo, hi = res["P4"]["mc_ci95"]
    def holm4(p4v):
        return float(C.holm([raw["P1"], raw["P2"], raw["P3"], p4v])[3])
    out["cross_cycle_holm_P4_at_P4_ci_endpoints"] = {
        "at_point": holm4(raw["P4"]), "at_ci_lower": holm4(lo), "at_ci_upper": holm4(hi),
        "note": "sensitivity of the Holm-adjusted P4 to Monte Carlo error in P4 only"}
    return out


def power_cp(pw):
    sc = pw["scenarios"]
    out = {}
    for pre in POWER_PREFIXES:
        keys = [k for k in sc if k.startswith(pre)]
        assert len(keys) == 1, (pre, keys)
        s = sc[keys[0]]["summary"]["P4"]
        out[pre[:-1]] = {"scenario": keys[0], "test": "P4", "k": s["k"], "n": s["n"], "rate": s["k"] / s["n"],
                         "cp95": cp_exact(s["k"], s["n"])}
    n0 = pw["null_calibration_N0"]["summary"]
    out["N0"] = {t: {"k": n0[t]["k"], "n": n0[t]["n"], "rate": n0[t]["k"] / n0[t]["n"],
                     "cp95": cp_exact(n0[t]["k"], n0[t]["n"])}
                 for t in ("P4", "P4adj", "C2", "B0", "P4_at_0.0125")}
    n1k = [k for k in sc if k.startswith("N1_")]
    assert len(n1k) == 1
    n1 = sc[n1k[0]]["summary"]
    out["N1"] = {t: {"k": n1[t]["k"], "n": n1[t]["n"], "rate": n1[t]["k"] / n1[t]["n"],
                     "cp95": cp_exact(n1[t]["k"], n1[t]["n"])} for t in ("P4", "P4adj", "C2", "B0")}
    out["N1"]["scenario"] = n1k[0]
    # label-free arithmetic checks of D14 hand approximations
    out["checks"] = {
        "P(X>=6 | Bin(60,0.05))": float(ss.binom.sf(5, 60, 0.05)),
        "N0_P4_effective_SE_deviation_(0.05-0.038)/0.0065": float((0.05 - 0.038) / 0.0065)}
    return out


# ----------------------------------------------------------------------------------------------
# rule selector (prescribed wording only; no new statistics)
# ----------------------------------------------------------------------------------------------
def rule_application(res, r29, lead, dirbg, rhoz, cands_status, cf9, pw):
    p4 = res["P4"]["p"]
    ci = res["P4"]["mc_ci95"]
    holm = res["cross_cycle_holm"]["holm_adj"]["P4"]
    p4adj = res["P4adj"]["p"]
    c2 = res["C2"]["p"]
    b0 = res["B0_private_fraction"]["p_two_sided"]
    dm = res["decomposition_motifspace_similarity"]
    pos, adjpos, c2pos, b0pos = p4 <= ALPHA, p4adj <= ALPHA, c2 <= ALPHA, b0 <= ALPHA
    sym = bool(dm["H_p_upper"] <= ALPHA and dm["A_p_two_sided"] > ALPHA)
    R = {}
    R["R2-1"] = {"applies": True, "P4_p": p4, "mc_ci95": ci, "P4_le_0.05": bool(pos),
                 "mc_borderline": borderline(ci),
                 "wording": ([W["R2-1_positive"]] if pos else ["(no R2-1 positive wording; P4 > 0.05 -> R2-3/C-F7 "
                                                                "wording applies)"]) +
                            ([W["R2-1_borderline"]] if borderline(ci) else [])}
    R["R2-2"] = {"applies": bool(pos), "holm_adj_P4": holm, "survives": bool(holm <= ALPHA),
                 "wording": ([W["R2-2_not_surviving"]] if (pos and holm > ALPHA) else
                             (["significant within Cycle 2 and after cross-cycle Holm (m = 4)"] if pos else
                              ["not applicable (P4 > 0.05); Holm values reported for the cumulative record"]))}
    R["R2-3"] = {"applies": bool(not pos), "wording": [cf7_text(pw)] if not pos else []}
    R["CF6"] = {"applies": bool(pos),
                "wording": [W["CF6_rejection"], W["CF6_alt_i"], W["CF6_alt_ii"], W["CF6_direction"]] if pos else []}
    wl = []
    if pos and not adjpos:
        wl.append(W["CF5_a"])
        if c2pos or b0pos:
            wl.append(W["CF5_a_add"])
        if c2pos:
            wl += [W["CF5_b"], W["CF5_b_note"]]
    elif pos and adjpos:
        wl.append(W["CF5_c"])
    elif (not pos) and adjpos:
        wl.append(W["CF8_P4adj_only"])
    R["R2-4/CF5"] = {"applies": bool(pos or adjpos), "P4adj_p": p4adj, "rho_Z_lower_tail_p": rhoz.get("lower_tail_p"),
                     "wording": wl}
    w5 = []
    if c2pos:
        w5.append(W["R2-5_C2_positive"])
        if pos and adjpos:
            w5.append(W["R2-5_all_positive"])
    else:
        w5.append(W["R2-5_C2_null"])
    if c2pos and not pos:
        w5.append(W["CF8_general"])
    R["R2-5"] = {"applies": True, "C2_p": c2, "wording": w5}
    R["R2-6"] = {"applies": True, "B0_p": b0, "B0_nominal": bool(b0pos),
                 "wording": ([W["R2-6_B0_nominal"]] + ([W["CF8_general"]] if not pos else [])) if b0pos
                 else [W["R2-6_B0_general"]]}
    R["R2-7"] = {"applies": bool(pos), "symmetric_homophily_criteria_met": sym,
                 "H_p_upper": dm["H_p_upper"], "A_p_two_sided": dm["A_p_two_sided"],
                 "wording": ([W["R2-7_symmetric"]] if (pos and sym) else
                             (["no symmetric homophily in motif-space decomposition (does not exclude "
                               "label-aligned structure; C-F6 (i))"] if pos else []))}
    R["R2-8"] = dirbg["R2-8"]
    R["R2-9"] = {"applies": bool(pos), "classification": r29["classification"], "reading": r29["reading"],
                 "dense_shift_flag_wording": W["CF1_dense_flag"]}
    R["R2-10"] = {"generation_favoured": dirbg["R2-10_generation_favoured"],
                  "length_associated": dirbg["R2-10_length_associated"]}
    R["R2-11"] = {"status": cands_status}
    R["R2-12"] = {"applies": True, "wording": [W["R2-12"]]}
    R["CF8"] = {"applies": bool(not pos), "wording": [W["CF8_not_interpreted"], W["CF8_general"]] if not pos else []}
    R["leading_representations"] = lead["leading_representations"]
    # Preregistration Section 1 reading (as clarified by amendment C2-A Section 3)
    if not pos:
        s1 = ("H2' weakened by a P4 null: R2-3/C-F7 wording applies (homogeneous whole-class signals less likely, "
              "not excluded; uninformative about subset-prevalence, heterogeneous and shared-junction signals)")
        comp = {}
    else:
        r28c = dirbg["R2-8"]["classification_if_applicable"]
        comp = {"P4adj_retained": bool(adjpos), "R2-9_sparse": r29["classification"] == "sparse",
                "R2-8_one_directional_all_leading": r28c.startswith(W["R2-8_one"]),
                "not_generation_favoured_any_leading": not dirbg["R2-10_generation_favoured"]["caveat_triggered_any_leading"],
                "weaken_P4adj_lost": bool(not adjpos), "weaken_dense": r29["classification"] == "dense",
                "weaken_symmetric_homophily": sym}
        if comp["weaken_P4adj_lost"] or comp["weaken_dense"] or comp["weaken_symmetric_homophily"]:
            s1 = "H2' association detected (exploratory) but WEAKENED per Section 1 (see weaken_* components)"
        elif (comp["P4adj_retained"] and comp["R2-9_sparse"] and comp["not_generation_favoured_any_leading"]
              and comp["R2-8_one_directional_all_leading"]):
            s1 = "exploratory support (Section 1 criteria met; read per R2-12)"
        elif comp["P4adj_retained"] and comp["R2-9_sparse"] and comp["not_generation_favoured_any_leading"]:
            s1 = ("exploratory support criteria met except directional localisation, which is not a requirement "
                  "for 'association detected' (H2' two-sided; C-F6 / amendment Section 3)")
        else:
            s1 = "H2' association detected (exploratory); Section 1 support criteria not all met"
    R["prereg_section1_reading"] = {"reading": s1, "components": comp}
    return R


def flag_comparison(res, r29, lead, dirbg):
    f = res["outcome_flags"]
    p4 = res["P4"]
    dm = res["decomposition_motifspace_similarity"]
    man = {
        "P4_significant": bool(p4["p"] <= ALPHA),
        "P4_mc_borderline": borderline(p4["mc_ci95"]),
        "P4_survives_cross_cycle_holm": bool(res["cross_cycle_holm"]["holm_adj"]["P4"] <= ALPHA),
        "P4adj_significant": bool(res["P4adj"]["p"] <= ALPHA),
        "C2_significant": bool(res["C2"]["p"] <= ALPHA),
        "B0_nominal": bool(res["B0_private_fraction"]["p_two_sided"] <= ALPHA),
        "symmetric_homophily": bool(dm["H_p_upper"] <= ALPHA and dm["A_p_two_sided"] > ALPHA)}
    cmp = {k: {"flag": f[k], "manual": v, "agree": bool(f[k] == v)} for k, v in man.items()}
    best_rep = f["best_component"].split(":")[0]
    cmp["best_component"] = {
        "flag": f["best_component"], "manual_leading_components": lead["components_at_min"],
        "manual_leading_representations": lead["leading_representations"],
        "flag_rep_in_leading": bool(best_rep in lead["leading_representations"]),
        "agree": bool(lead["components_at_min"] == [f["best_component"]]),
        "note": ("flag picks the first component in insertion order; replaced by the C-F2 leading set"
                 if len(lead["components_at_min"]) > 1 else "unique minimum")}
    dc = r29["dense"]
    cmp["dense_shift"] = {
        "flag": f["dense_shift"], "flag_wording": W["CF1_dense_flag"],
        "manual_R2-9_dense_criteria_met": dc["dense_criteria_met"],
        "manual_R2-9_classification": r29["classification"],
        "agree_with_dense_criteria": bool(f["dense_shift"] == dc["dense_criteria_met"])}
    per = dirbg["per_leading_representation"]
    for fk, mk, kind in (("one_directional", "one_directional", "support"),
                         ("generation_favoured_concentration", "generation_favoured", "caveat"),
                         ("length_associated", "length_associated", "caveat")):
        vals = [per[r][mk] for r in lead["leading_representations"]]
        manual = all(vals) if kind == "support" else any(vals)
        cmp[fk] = {"flag (best_component rep only)": f[fk], "manual_per_leading_rep": {r: per[r][mk] for r in per},
                   "manual_aggregated_CF2": bool(manual), "agreement_across_leading": agreement(vals),
                   "agree": bool(f[fk] == manual)}
    cmp["disagreements"] = [k for k, v in cmp.items() if isinstance(v, dict) and v.get("agree") is False]
    return cmp


# ----------------------------------------------------------------------------------------------
# self-tests on synthetic inputs (exercise P4 <= 0.05 branches before observation)
# ----------------------------------------------------------------------------------------------
def _loc(dense_ps, frac329=None, n389=None, posfrac=None, imb=None, prev=None, lres=None):
    loc = {}
    for i, r in enumerate(REPS):
        o, fr, fd = (n389 or {}).get(r, (0, 0.0, None))
        pf = (posfrac or {}).get(r, 0.5)
        ip = (imb or {}).get(r, 0.9)
        po, pm, pp = (prev or {}).get(r, (0.5, 0.5, 0.9))
        lp = (lres or {}).get(r, 0.9)
        loc[r] = {"F": 1000, "dense_p_upper": dense_ps[i],
                  "N_absz_gt_3.29": {"obs": 1, "frac_of_F": (frac329 or {}).get(r, 0.001), "fdr_hat": 1.0},
                  "N_absz_gt_3.89": {"obs": o, "frac_of_F": fr, "fdr_hat": fd},
                  "top25_posfrac": {"obs": pf, "imbalance_p_upper": ip},
                  "top25_prev_pct": {"obs": po, "null_mean": pm, "p_two_sided": pp},
                  "top25_len_resid": {"obs": 0.0, "p_two_sided": lp}}
    return loc


def self_tests():
    T = []
    hi = [0.5] * 4
    sp = {"exact4": (3, 5e-5, 0.2)}
    T.append(("r29_P4_null_not_classified",
              classify_r29(0.3, _loc(hi, n389=sp), ["exact4"])["classification"].startswith("not classified")))
    T.append(("r29_dense_two_reps", classify_r29(0.01, _loc([0.01, 0.02, 0.5, 0.5], n389=sp), ["exact4"])
              ["classification"] == "dense"))
    T.append(("r29_dense_frac329", classify_r29(0.01, _loc(hi, frac329={"red8_4": 0.02}, n389=sp), ["exact4"])
              ["classification"] == "dense"))
    T.append(("r29_sparse", classify_r29(0.01, _loc(hi, n389=sp), ["exact4"])["classification"] == "sparse"))
    T.append(("r29_fdr_none_undetermined", classify_r29(0.01, _loc(hi, n389={"exact4": (3, 5e-5, None)}),
                                                        ["exact4"])["classification"] == "undetermined"))
    T.append(("r29_fdr_0.6_undetermined", classify_r29(0.01, _loc(hi, n389={"exact4": (3, 5e-5, 0.6)}),
                                                       ["exact4"])["classification"] == "undetermined"))
    T.append(("r29_one_dense_rep_undetermined", classify_r29(0.01, _loc([0.01, 0.5, 0.5, 0.5], n389=sp),
                                                             ["exact4"])["classification"] == "undetermined"))
    r = classify_r29(0.01, _loc(hi, n389={"exact4": (3, 5e-5, 0.2), "red8_4": (0, 0.0, None)}), ["exact4", "red8_4"])
    T.append(("r29_two_leading_disagree", r["classification"] == "undetermined"
              and r["leading_rep_sparse_agreement"] == W["CF2_repdep"]))
    r = classify_r29(0.01, _loc(hi, n389={"exact4": (3, 5e-5, 0.2), "red8_4": (2, 5e-4, 0.1)}), ["exact4", "red8_4"])
    T.append(("r29_two_leading_both_sparse", r["classification"] == "sparse"))
    lr = leading_reps({"exact3:max": 0.0001, "exact3:top25": 0.2, "exact4:max": 0.3, "exact4:top25": 0.0001,
                       "red8_4:max": 0.0001, "red8_4:top25": 0.5, "red8_5:max": 0.2, "red8_5:top25": 0.9})
    T.append(("leading_ties", lr["leading_representations"] == ["exact3", "exact4", "red8_4"]
              and lr["components_at_min"] == ["exact3:max", "exact4:top25", "red8_4:max"]))
    d = eval_dir_bg(0.01, _loc(hi, posfrac={"exact4": 0.88, "red8_4": 0.5}, imb={"exact4": 0.01, "red8_4": 0.9}),
                    ["exact4", "red8_4"])
    T.append(("r28_repdep", d["R2-8"]["agreement"] == W["CF2_repdep"]
              and d["R2-8"]["classification"].startswith(W["CF2_repdep"])))
    d = eval_dir_bg(0.01, _loc(hi, posfrac={"exact4": 0.88, "red8_4": 0.92}, imb={"exact4": 0.01, "red8_4": 0.001}),
                    ["exact4", "red8_4"])
    T.append(("r28_all_one_directional", d["R2-8"]["classification"].startswith(W["R2-8_one"])))
    d = eval_dir_bg(0.01, _loc(hi, posfrac={"exact4": 0.88, "red8_4": 0.12}, imb={"exact4": 0.01, "red8_4": 0.001}),
                    ["exact4", "red8_4"])
    T.append(("r28_opposite_directions", d["R2-8"]["classification"].startswith(W["CF2_repdep"])))
    d = eval_dir_bg(0.01, _loc(hi, prev={"exact4": (0.7, 0.5, 0.01)}, lres={"red8_4": 0.03}), ["exact4", "red8_4"])
    T.append(("r210_any_leading", d["R2-10_generation_favoured"]["caveat"] == W["R2-10_gen"]
              and d["R2-10_length_associated"]["caveat"] == W["R2-10_len"]
              and d["R2-10_generation_favoured"]["agreement"] == W["CF2_repdep"]))
    d = eval_dir_bg(0.01, _loc(hi, prev={"exact4": (0.3, 0.5, 0.01)}), ["exact4"])
    T.append(("r210_low_prev_not_generation_favoured", d["R2-10_generation_favoured"]["caveat"] is None))
    d = eval_dir_bg(0.3, _loc(hi, posfrac={"exact4": 0.9}, imb={"exact4": 0.01}), ["exact4"])
    T.append(("r28_not_applicable_P4_null", d["R2-8"]["classification"].startswith("not applicable")))
    T.append(("pstar_top_observed_excluded", pstar_cf3(0.0, 0.81 + 5e-8, 0.81, 0.0001, 9999) == 0.0001))
    T.append(("pstar_top_raw", pstar_cf3(0.0823, 0.81824207, 0.81824195, 0.0824, 9999) == 0.0824))
    T.append(("pstar_non_top", pstar_cf3(0.3, 0.70, 0.81, 0.0824, 9999) == 0.3))
    T.append(("pstar_floor", pstar_cf3(0.0, 0.70, 0.81, 0.08, 9999) == 0.0001))
    T.append(("cp_0_of_30", abs(cp_exact(0, 30)[1] - (1 - 0.025 ** (1 / 30))) < 1e-10))
    T.append(("cp_30_of_30", abs(cp_exact(30, 30)[0] - 0.025 ** (1 / 30)) < 1e-10))
    T.append(("ci_perm_eq_mc_ci", all(np.allclose(ci_perm(p, 9999)["ci95_literal_CF9"], C.mc_ci(p, 9999), atol=1e-14)
                                      for p in (0.0001, 0.0417, 0.05, 0.4511, 1.0))))
    T.append(("holm_example", abs(float(C.holm([0.333, 0.1375, 0.045, 0.01])[3]) - 0.04) < 1e-12))
    dd = ci_perm(0.0414, 9999, doubled=True)
    T.append(("doubled_ci_wider", dd["ci95_used"][1] - dd["ci95_used"][0] >=
              dd["ci95_literal_CF9"][1] - dd["ci95_literal_CF9"][0]))
    # rule selector branches on synthetic results
    pwd = {k: {"rate": 0.9, "k": 27, "n": 30, "cp95": [0.7, 0.98]} for k in ("S02", "S04", "S06")}

    def _res(p4, p4adj, c2, b0, H=0.5, A=0.5):
        ci = C.mc_ci(p4, 9999)
        holm = float(C.holm([0.333, 0.1375, 0.045, p4])[3])
        return {"P4": {"p": p4, "mc_ci95": ci}, "P4adj": {"p": p4adj}, "C2": {"p": c2},
                "B0_private_fraction": {"p_two_sided": b0},
                "decomposition_motifspace_similarity": {"H_p_upper": H, "A_p_two_sided": A},
                "cross_cycle_holm": {"holm_adj": {"P4": holm}}}

    def _ra(res, cls="undetermined"):
        lp = {"leading_representations": ["exact4"]}
        r29s = {"classification": cls, "reading": None}
        db = eval_dir_bg(res["P4"]["p"], _loc(hi), ["exact4"])
        return rule_application(res, r29s, lp, db, {"lower_tail_p": 0.5}, "s", {}, pwd)

    a = _ra(_res(0.01, 0.4, 0.01, 0.6))
    T.append(("rule_CF5_a_b", W["CF5_a"] in a["R2-4/CF5"]["wording"] and W["CF5_a_add"] in a["R2-4/CF5"]["wording"]
              and W["CF5_b"] in a["R2-4/CF5"]["wording"] and W["CF6_rejection"] in a["CF6"]["wording"]
              and a["prereg_section1_reading"]["reading"].startswith("H2' association detected (exploratory) but WEAKENED")))
    a = _ra(_res(0.01, 0.4, 0.6, 0.6))
    T.append(("rule_CF5_a_only", a["R2-4/CF5"]["wording"] == [W["CF5_a"]]))
    a = _ra(_res(0.0001, 0.001, 0.01, 0.6), cls="sparse")
    T.append(("rule_CF5_c_all_positive", a["R2-4/CF5"]["wording"] == [W["CF5_c"]]
              and W["R2-5_all_positive"] in a["R2-5"]["wording"] and a["R2-2"]["survives"]
              and a["prereg_section1_reading"]["reading"].startswith("exploratory support criteria met except")))
    a = _ra(_res(0.3, 0.01, 0.6, 0.6))
    T.append(("rule_CF8_P4adj_only", a["R2-4/CF5"]["wording"] == [W["CF8_P4adj_only"]] and a["R2-3"]["applies"]
              and a["CF8"]["applies"]))
    a = _ra(_res(0.02, 0.01, 0.6, 0.6))
    T.append(("rule_R2_2_not_surviving", a["R2-2"]["wording"] == [W["R2-2_not_surviving"]]))
    a = _ra(_res(0.0499, 0.01, 0.6, 0.6))
    T.append(("rule_R2_1_borderline", W["R2-1_borderline"] in a["R2-1"]["wording"]))
    a = _ra(_res(0.01, 0.01, 0.6, 0.6, H=0.01, A=0.4))
    T.append(("rule_R2_7_symmetric", a["R2-7"]["wording"] == [W["R2-7_symmetric"]]))
    a = _ra(_res(0.3, 0.6, 0.6, 0.01))
    T.append(("rule_R2_6_B0_nominal_P4_null", W["R2-6_B0_nominal"] in a["R2-6"]["wording"]
              and W["CF8_general"] in a["R2-6"]["wording"]))
    return [{"test": n, "pass": bool(ok)} for n, ok in T]


# ----------------------------------------------------------------------------------------------
def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: 04b_postprocess.py <in_dir> <out_json>")
    in_dir, out_json = sys.argv[1], sys.argv[2]
    if os.path.exists(out_json):
        raise SystemExit(f"refusing to overwrite existing output: {out_json}")
    t_all = time.perf_counter()
    out = {"script": os.path.abspath(__file__), "script_sha256": sha256(os.path.abspath(__file__)),
           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "in_dir": os.path.abspath(in_dir),
           "python": platform.python_version(), "numpy": np.__version__,
           "scipy": __import__("scipy").__version__}
    paths = {f: os.path.join(in_dir, f) for f in INPUT_FILES}
    for f, p in paths.items():
        if not os.path.exists(p):
            raise SystemExit(f"missing input: {p}")
    other = {"power_simulation_json": POWER_JSON, "cycle1_results_json": CYCLE1_RESULTS_JSON,
             "c2_core_py_imported_read_only": os.path.join(C2_DIR, "c2_core.py"),
             "c2_run_py_reference": os.path.join(C2_DIR, "c2_run.py")}
    out["input_sha256"] = {**{f: sha256(p) for f, p in paths.items()}, **{k: sha256(v) for k, v in other.items()}}
    out["input_paths"] = {**paths, **other}

    st = self_tests()
    out["self_tests"] = st
    out["self_tests_all_pass"] = all(t["pass"] for t in st)

    with open(paths["cycle2_results.json"]) as fh:
        res = json.load(fh)
    with open(paths["label_vector.json"]) as fh:
        lv = json.load(fh)
    with open(POWER_JSON) as fh:
        pw = json.load(fh)
    with open(CYCLE1_RESULTS_JSON) as fh:
        cyc1 = json.load(fh)
    npz = np.load(paths["permutation_statistics.npz"])
    B = int(res["B"])
    out["label_mode"] = res["label_mode"]
    out["label_vector_mode"] = lv["label_mode"]
    out["B"] = B
    integ = {"npz_rows_eq_B_plus_1": bool(npz["P4"].shape[0] == B + 1),
             "npz_P4_row0_matches_component_obs_max_abs_diff": float(np.abs(
                 npz["P4"][0] - np.array([res["P4"]["component_obs"][k] for k in C.COMPONENTS])).max()),
             "perm_seed_in_results": res["perm_seed"], "perm_seed_expected": PERM_SEED,
             "label_mode_consistent": bool(res["label_mode"] == lv["label_mode"])}
    integ["all_ok"] = bool(integ["npz_rows_eq_B_plus_1"] and integ["npz_P4_row0_matches_component_obs_max_abs_diff"] < 1e-9
                           and res["perm_seed"] == PERM_SEED and integ["label_mode_consistent"])
    out["input_integrity"] = integ
    if not out["self_tests_all_pass"] or not integ["all_ok"]:
        out["status"] = "STOPPED: self-test or input integrity failure"
        with open(out_json, "w") as fh:
            json.dump(C.to_py(out), fh, indent=1)
        raise SystemExit(2)

    p4 = float(res["P4"]["p"])
    loc = res["localisation"]
    lead = leading_reps(res["P4"]["component_raw_p"])
    out["ii_leading_representations"] = lead
    r29 = classify_r29(p4, loc, lead["leading_representations"])
    out["i_R2_9"] = r29
    dirbg = eval_dir_bg(p4, loc, lead["leading_representations"])
    out["iii_R2_8_R2_10"] = dirbg
    rows = read_tsv(paths["candidates_top25_per_representation.tsv"])
    cands, csum, cstat = process_candidates(rows, res, np.asarray(npz["P4"], dtype=np.float64), B, p4)
    out["iv_v_candidates"] = {"status": cstat, "summary_per_representation": csum,
                              "n_candidates": len(cands), "candidates": cands,
                              "p_grid_definition": ("#{r in 0..B: max_g M_g[r] >= |d_j| - 1e-6}/(B+1), M_g = npz P4 "
                                                    "columns 0,2,4,6, row 0 observed, floor 1/(B+1)"),
                              "bonferroni_note": "p* <= 0.0125 is a conservative cross-check only, not used for calls"}
    out["vii_CF9_intervals"] = cf9_intervals(res, B, cyc1)
    out["viii_power_CP"] = power_cp(pw)
    rz, rinfo = rho_z_block(lv, npz, res, B)
    out["vi_rho_Z_checks"] = rinfo
    if rz is None:
        out["status"] = rinfo["status"]
        with open(out_json, "w") as fh:
            json.dump(C.to_py(out), fh, indent=1)
        raise SystemExit(2)
    out["vi_rho_Z"] = rz
    out["mechanical_flag_vs_manual"] = flag_comparison(res, r29, lead, dirbg)
    out["rule_application"] = rule_application(res, r29, lead, dirbg, rz, cstat, out["vii_CF9_intervals"],
                                               out["viii_power_CP"])
    out["key_numbers"] = {
        "P4_p": p4, "P4_mc_ci95": res["P4"]["mc_ci95"], "P4adj_p": res["P4adj"]["p"],
        "P4adj_mc_ci95": res["P4adj"]["mc_ci95"], "C2_p": res["C2"]["p"], "C2_mc_ci95": res["C2"]["mc_ci95"],
        "B0_p": res["B0_private_fraction"]["p_two_sided"], "B0_mc_ci95": res["B0_private_fraction"]["mc_ci95"],
        "cross_cycle_holm_P4": res["cross_cycle_holm"]["holm_adj"]["P4"], "rho_Z": rz["observed"],
        "rho_Z_lower_tail_p": rz["lower_tail_p"], "R2_9": r29["classification"],
        "leading_representations": lead["leading_representations"]}
    out["status"] = "ok"
    out["runtime_s"] = time.perf_counter() - t_all
    out["maxrss_mb"] = C.maxrss_mb()
    os.makedirs(os.path.dirname(os.path.abspath(out_json)), exist_ok=True)
    with open(out_json, "w") as fh:
        json.dump(C.to_py(out), fh, indent=1)
    print(f"wrote {out_json}; status ok; P4 {p4}; leading {lead['leading_representations']}; "
          f"R2-9 {r29['classification']}; rho_Z {rz['observed']:.6f} (lower p {rz['lower_tail_p']:.4f}); "
          f"self-tests {sum(t['pass'] for t in st)}/{len(st)}; {out['runtime_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
