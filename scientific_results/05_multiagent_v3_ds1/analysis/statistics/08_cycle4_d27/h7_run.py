"""Cycle 4 primary test P6 (H7: cross-repertoire near-identity family occupancy): FROZEN runner.

  --labels random : rehearsal with a seeded random balanced label vector (allowed in D27).
  --labels real   : the ONLY path that reads label_positive (via h7_core.load_labels_real -> c3_core).
                    Frozen parameters only (no overrides). NOT executed in D27.

Hash gate (both modes, BEFORE h7_core is imported and before any label access): SHA-256 of this file,
h7_core.py, c3_core.py, label_free_structure_cycle4.npz, its .sha256 sidecar and
design_preregistration_cycle4.md must equal freeze_manifest_cycle4.json; the sidecar must equal the npz
hash; the imported modules must resolve to the hashed files.

Statistic (h7_core, unchanged): per family f, z_f = (a_f - n_f pi(y)) / sqrt(VF SS_f); per geometry
T = sum_f sign(z_f) max(|z_f| - 2, 0)^2 (signed tail asymmetry), two-sided via |T|.  P6 = single-step minP
over (ball1, red8) with B label permutations (observed included).  The occupancy matrices are label-free
and fixed, so permuting labels on them is whole-pipeline permutation.  The non-primary 'even' variant is
NOT computed here.  Refuses to write into an existing output directory.
"""
import os
import sys
import json
import time
import hashlib
import argparse
import numpy as np

W4 = "/workspace/work/statistics/08_cycle4"
W3 = "/workspace/work/statistics/05_cycle3"
RES = "/workspace/results/statistics/08_cycle4_design"
H7CORE = os.path.join(W4, "h7_core.py")
C3CORE = os.path.join(W3, "c3_core.py")
NPZ = os.path.join(RES, "label_free_structure_cycle4.npz")
PREREG = os.path.join(RES, "design_preregistration_cycle4.md")
MANIFEST = os.path.join(RES, "freeze_manifest_cycle4.json")
OUT_REAL = "/workspace/results/statistics/09_cycle4_primary"
OUT_RANDOM = "/workspace/work/statistics/08_cycle4_d27/rehearsal_random"
B_REAL = 19999
PERMSEED_REAL = 20261490
RANDOM_SEED_DEFAULT = 20261480
PRIOR = {"P1": 0.333, "P2": 0.1375, "P3": 0.045, "P4": 0.2207, "P5": 0.1499}
COMPS = ("ball1", "red8")
ALPHA = 0.05
HOLM_M = 6
CTAIL = 2.0
NCAND = 20
NDIAG_NULL = 999
NSHAPE_NULL = 199
H = None


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(manifest_path):
    """Hash gate. Aborts on any missing file, missing manifest entry or mismatch."""
    if not os.path.exists(manifest_path):
        sys.exit(f"ABORT: freeze manifest not found: {manifest_path}")
    man = json.load(open(manifest_path))
    files = man.get("files", {})
    checked = {"runner": os.path.abspath(__file__), "h7_core": H7CORE, "c3_core": C3CORE, "npz": NPZ,
               "npz_sidecar": NPZ + ".sha256", "prereg": PREREG}
    info = {"manifest": manifest_path, "sha256": {}}
    for key, path in checked.items():
        if not os.path.exists(path):
            sys.exit(f"ABORT: frozen file missing: {path}")
        h = sha(path)
        info["sha256"][key] = h
        if path not in files:
            sys.exit(f"ABORT: {path} is not listed in the freeze manifest")
        if files[path] != h:
            sys.exit(f"ABORT: SHA-256 mismatch for {path} (manifest {files[path][:12]}..., actual {h[:12]}...)")
    with open(NPZ + ".sha256") as fh:
        if fh.read().split()[0] != info["sha256"]["npz"]:
            sys.exit("ABORT: npz hash does not match its sidecar")
    par = man.get("parameters", {})
    if par.get("B_real") != B_REAL or par.get("permseed_real") != PERMSEED_REAL:
        sys.exit("ABORT: manifest parameters do not match the frozen runner constants")
    info["hash_gate_passed"] = True
    return info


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
    return H.clopper_pearson(k, B)


def minp_full(T):
    """Two-sided single-step minP (same rule as h7_core.pvals_minp) plus minP-adjusted component p."""
    P = []
    for c in COMPS:
        t = np.abs(T[c])
        tol = 1e-9 * max(np.max(t), 1e-300)
        srt = np.sort(t)
        P.append((len(t) - np.searchsorted(srt, t - tol, "left")) / len(t))
    P = np.column_stack(P)
    mp = P.min(1)
    p_omni = float(np.mean(mp <= mp[0] + 1e-12))
    adj = [float(np.mean(mp <= P[0, k] + 1e-12)) for k in range(len(COMPS))]
    return p_omni, P[0], adj


def zrows(O, rowsum, n, SS, Y):
    """z (K x F, float64) for label rows Y (K x 100)."""
    inv = np.zeros(len(n))
    ok = SS > 0
    inv[ok] = 1.0 / np.sqrt(H.VF * SS[ok])
    A = Y.astype(np.float64) @ O.astype(np.float64)
    piv = (Y.astype(np.float64) @ rowsum) / rowsum.sum()
    return (A - piv[:, None] * n[None, :]) * inv[None, :]


INC_BINS = {"ball1": [("rare_2_4", 2, 4), ("intermediate_5_29", 5, 29), ("high_ge_30", 30, 10 ** 9)],
            "red8": [("rare_1_4", 1, 4), ("intermediate_5_29", 5, 29), ("high_ge_30", 30, 10 ** 9)]}
LEN_BINS = [("le_12", 0, 12), ("13_14", 13, 14), ("15_16", 15, 16), ("ge_17", 17, 10 ** 9)]


def row_summaries(Z, Y, Of, priv, smI, smL):
    """Per label row: tail counts/parts, enriched-class occupancy (all / private-only), strata T contributions."""
    tail = np.maximum(np.abs(Z) - CTAIL, 0.0) ** 2
    contrib = np.sign(Z) * tail
    pos, neg = Z > CTAIL, Z < -CTAIL
    Y = Y.astype(np.float64)
    A1, P1 = Y @ Of, Y @ priv
    A0, P0 = (1.0 - Y) @ Of, (1.0 - Y) @ priv
    out = {"n_pos": pos.sum(1).astype(np.float64), "n_neg": neg.sum(1).astype(np.float64),
           "T_pos": (tail * pos).sum(1), "T_neg": (tail * neg).sum(1),
           "occ1_pos": (A1 * pos).sum(1), "priv1_pos": (P1 * pos).sum(1),
           "occ0_neg": (A0 * neg).sum(1), "priv0_neg": (P0 * neg).sum(1)}
    for name, m in smI:
        out[f"inc_{name}"] = contrib[:, m].sum(1)
    for name, m in smL:
        out[f"len_{name}"] = contrib[:, m].sum(1)
    return out


def ratio(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.where(b > 0, a / np.where(b > 0, b, 1.0), np.nan)


def diagnostics(c, z_npz, y, Yp, Tc):
    """Pre-declared descriptive diagnostics (Biology 05 section 4.3(7)); no inferential weight.
    Permutation references use the first NDIAG_NULL (items 1-4) or NSHAPE_NULL (item 5) rows of the primary
    permutation set (mean, SD; no p).  Tc: (B+1,) primary statistic, row 0 observed."""
    T_obs = float(Tc[0])
    O = z_npz[f"O_{c}"]
    Osh = z_npz[f"Osh_{c}"]
    rowsum = O.sum(1, dtype=np.int64).astype(np.float64)
    n, SS = H.family_moments(O, rowsum)
    Of = O.astype(np.float64)
    priv = (O - Osh).astype(np.float64)
    inc = z_npz["ball1_centroid_inc"] if c == "ball1" else z_npz["red8_maxinc"]
    L = z_npz[f"{c}_len"]
    smI = [(nm, (inc >= lo) & (inc <= hi)) for nm, lo, hi in INC_BINS[c]]
    smL = [(nm, (L >= lo) & (L <= hi)) for nm, lo, hi in LEN_BINS]
    zo = zrows(O, rowsum, n, SS, y[None, :])
    z = zo[0]
    contrib = np.sign(z) * np.maximum(np.abs(z) - CTAIL, 0.0) ** 2
    d = {"T_from_diagnostic_float64": float(contrib.sum()), "T_primary": float(T_obs),
         "T_rel_diff": float(abs(contrib.sum() - T_obs) / max(1.0, abs(T_obs)))}
    obs = {k: float(v[0]) for k, v in row_summaries(zo, y[None, :], Of, priv, smI, smL).items()}
    acc = {}
    for i0 in range(0, NDIAG_NULL, 100):
        Yk = Yp[i0:min(NDIAG_NULL, i0 + 100)]
        for k, v in row_summaries(zrows(O, rowsum, n, SS, Yk), Yk, Of, priv, smI, smL).items():
            acc.setdefault(k, []).append(v)
    acc = {k: np.concatenate(v) for k, v in acc.items()}

    def ref(v):
        return [float(np.nanmean(v)), float(np.nanstd(v))]
    nref = int(len(acc["n_pos"]))
    # (1) direction asymmetry
    d["direction_asymmetry"] = {"n_families": int(len(z)), "n_z_gt_2_label1_enriched": int(obs["n_pos"]),
                                "n_z_lt_minus2_label0_enriched": int(obs["n_neg"]),
                                "T_pos_part": obs["T_pos"], "T_neg_part": obs["T_neg"],
                                "perm_reference_mean_sd": {"n_z_gt_2": ref(acc["n_pos"]), "n_z_lt_minus2": ref(acc["n_neg"]),
                                                           "T_pos_part": ref(acc["T_pos"]), "T_neg_part": ref(acc["T_neg"]),
                                                           "n_perm": nref}}
    # (2) seed-incidence strata and (4) length strata
    for key, sm, pre in (("seed_incidence_strata", smI, "inc_"), ("length_strata", smL, "len_")):
        d[key] = {nm: {"n_families": int(m.sum()), "T_contribution": obs[pre + nm],
                       "perm_reference_mean_sd_T_contribution": ref(acc[pre + nm]),
                       "n_z_gt_2": int(np.sum(z[m] > CTAIL)), "n_z_lt_minus2": int(np.sum(z[m] < -CTAIL))}
                  for nm, m in sm}
    # (3) shared versus private members: private-only share of the enriched class's occupancy
    d["shared_vs_private_members"] = {
        "label_free_baseline_frac_private_only_all_families": float(priv.sum() / Of.sum()),
        "label1_enriched_z_gt_2": {"occupancy_in_label1": obs["occ1_pos"],
                                   "frac_private_only": float(ratio(obs["priv1_pos"], obs["occ1_pos"])),
                                   "perm_reference_mean_sd": ref(ratio(acc["priv1_pos"], acc["occ1_pos"]))},
        "label0_enriched_z_lt_minus2": {"occupancy_in_label0": obs["occ0_neg"],
                                        "frac_private_only": float(ratio(obs["priv0_neg"], obs["occ0_neg"])),
                                        "perm_reference_mean_sd": ref(ratio(acc["priv0_neg"], acc["occ0_neg"]))},
        "n_perm": nref}
    # (5) distribution shape, cross-fitted: families for repertoire r are selected with the other 99 labels only
    R = Of - np.outer(rowsum, n) / rowsum.sum()
    sgn = 1.0 if T_obs > 0 else -1.0
    X = 1 if T_obs > 0 else 0
    s, nsel, Tm = crossfit(R, SS, y, sgn)
    mean_d = float(s[y == X].mean() - s[y != X].mean())
    med_d = float(np.median(s[y == X]) - np.median(s[y != X]))
    top10 = int(np.sum(y[np.argsort(-s, kind="stable")[:10]] == X))
    mref = []
    for k in range(min(NSHAPE_NULL, len(Yp))):
        yk = Yp[k]
        sg = 1.0 if Tc[k + 1] > 0 else -1.0
        sk, _, _ = crossfit(R, SS, yk, sg)
        Xk = 1 if sg > 0 else 0
        mref.append(sk[yk == Xk].mean() - sk[yk != Xk].mean())
    mref = np.asarray(mref)
    thr = float(mref.mean() + 2.0 * mref.std())
    if mean_d <= thr:
        lab = "no cross-fitted separation beyond the permutation reference (undetermined)"
    elif med_d < 0.5 * mean_d and top10 >= 7:
        lab = "subset-tail-like"
    elif med_d >= 0.5 * mean_d:
        lab = "whole-class-shift-like"
    else:
        lab = "undetermined"
    d["distribution_shape_crossfitted"] = {
        "favoured_class": f"label_{X}", "mean_difference": mean_d, "median_difference": med_d,
        "pooled_sd": float(np.sqrt(0.5 * (s[y == X].var(ddof=1) + s[y != X].var(ddof=1)))),
        "n_favoured_in_top10": top10, "label": lab,
        "perm_reference_mean_sd_mean_difference": [float(mref.mean()), float(mref.std())], "n_perm": int(len(mref)),
        "label_threshold_mean_plus_2sd": thr,
        "n_selected_families_per_repertoire": [float(nsel.mean()), int(nsel.min()), int(nsel.max())],
        "frac_leave_one_out_T_same_sign": float(np.mean(np.sign(Tm) == sgn)),
        "definition": ("s_r = sum over families with sign(z^(-r)) = sign(T) and |z^(-r)| > 2 of (O - E)[r, f]; z^(-r) "
                       "uses the other 99 labels with exact 99-unit permutation centring and variance; permutation "
                       "reference recomputes the same with each permutation's own sign(T)")}
    Fs = (np.sign(z) == sgn) & (np.abs(z) > CTAIL)
    return d, z, Fs


def crossfit(R, SS, y, sgn):
    """Leave-one-repertoire-out family selection. Returns s_r, #selected families per r, T^(-r)."""
    yf = y.astype(np.float64)
    n1p = 50.0 - yf
    Sm = (yf @ R)[None, :] - yf[:, None] * R
    Sm -= n1p[:, None] * (-R / 99.0)
    SSm = SS[None, :] - R ** 2 * (1.0 + 1.0 / 99.0)
    den = np.sqrt(np.maximum((n1p * (99.0 - n1p) / (99.0 * 98.0))[:, None] * SSm, 0.0))
    Zm = np.where(den > 0, Sm / np.where(den > 0, den, 1.0), 0.0)
    Tm = (np.sign(Zm) * np.maximum(np.abs(Zm) - CTAIL, 0.0) ** 2).sum(1)
    Fsel = (np.sign(Zm) == sgn) & (np.abs(Zm) > CTAIL)
    return (R * Fsel).sum(1), Fsel.sum(1), Tm


def candidates(c, z_npz, z, Fs, y, out):
    O = z_npz[f"O_{c}"]
    rowsum = O.sum(1, dtype=np.int64).astype(np.float64)
    n = O.sum(0).astype(np.float64)
    pi = float(rowsum[y == 1].sum() / rowsum.sum())
    idx = np.flatnonzero(Fs)
    idx = idx[np.argsort(-np.abs(z[idx]), kind="stable")][:NCAND]
    rows = []
    for f in idx:
        e = {"family_index": int(f), "z": float(z[f]), "n_f": int(n[f]), "occupancy_label_1": int(O[y == 1, f].sum()),
             "expected_occupancy_label_1": float(n[f] * pi), "n_shared_member_occupancy": int(z_npz[f"Osh_{c}"][:, f].sum())}
        if c == "ball1":
            e.update({"definition": "Hamming-1 ball (equal length) around the centroid", "centroid": str(z_npz["ball1_centroid"][f]),
                      "centroid_incidence": int(z_npz["ball1_centroid_inc"][f]), "length": int(z_npz["ball1_len"][f]),
                      "n_members": int(z_npz["ball1_nmem"][f]), "n_private_members": int(z_npz["ball1_npriv"][f])})
        else:
            e.update({"definition": "8-letter reduced-alphabet identity class", "red8_key": str(z_npz["red8_key"][f]),
                      "example_member": str(z_npz["red8_example_member"][f]), "max_member_incidence": int(z_npz["red8_maxinc"][f]),
                      "length": int(z_npz["red8_len"][f]), "n_members": int(z_npz["red8_nmem"][f]),
                      "n_private_members": int(z_npz["red8_npriv"][f])})
        rows.append(e)
    return rows


def main():
    global H
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", choices=["random", "real"], required=True)
    ap.add_argument("--seed", type=int, default=None, help="random-label seed (rehearsal only)")
    ap.add_argument("--B", type=int, default=None, help="rehearsal only")
    ap.add_argument("--permseed", type=int, default=None, help="rehearsal only")
    ap.add_argument("--out", default=None, help="rehearsal only")
    ap.add_argument("--manifest", default=None, help="rehearsal/hash-gate test only")
    ap.add_argument("--force_candidates", action="store_true", help="rehearsal only: exercise candidate path")
    a = ap.parse_args()
    if a.labels == "real" and (a.seed is not None or a.B is not None or a.permseed is not None or a.out is not None
                               or a.manifest is not None or a.force_candidates):
        sys.exit("ABORT: --labels real uses frozen parameters only (no overrides)")
    B = a.B if a.B is not None else B_REAL
    permseed = a.permseed if a.permseed is not None else PERMSEED_REAL
    seed = a.seed if a.seed is not None else RANDOM_SEED_DEFAULT
    out = a.out or (OUT_REAL if a.labels == "real" else OUT_RANDOM)
    if os.path.exists(out):
        sys.exit(f"ABORT: output directory exists, refusing to overwrite: {out}")
    t0 = time.perf_counter()
    info = verify(a.manifest or MANIFEST)
    sys.path.insert(0, W4)
    import h7_core as _H  # imported only after the hash gate passed
    H = _H
    if os.path.realpath(H.__file__) != os.path.realpath(H7CORE) or os.path.realpath(H.C3.__file__) != os.path.realpath(C3CORE):
        sys.exit("ABORT: imported modules do not resolve to the hashed files")
    z_npz = np.load(NPZ, allow_pickle=False)
    rep_ids = [str(r) for r in z_npz["rep_ids"]]
    meta_ids, _ = H.read_metadata_ids()
    if meta_ids != rep_ids:
        sys.exit("ABORT: repertoire order mismatch between frozen structure and metadata")
    if a.labels == "real":
        y = H.load_labels_real(rep_ids)
    else:
        y = H.random_labels(seed)
    if not (len(y) == 100 and int(y.sum()) == 50 and set(np.unique(y).tolist()) == {0, 1}):
        sys.exit("ABORT: label vector is not 50/50 binary")
    os.makedirs(out, exist_ok=False)
    Yp = H.C3.perm_labels(y, B, permseed)
    Yall = np.vstack([y[None, :], Yp])
    T = {}
    for c in COMPS:
        T[c], _ = H.stats_fixed(z_npz[f"O_{c}"], Yall)
    p6, praw, padj = minp_full(T)
    p_chk, _ = H.pvals_minp(T)
    assert abs(p6 - p_chk) < 1e-15
    res = {"test": "P6 (H7)", "labels": a.labels, "random_label_seed": seed if a.labels == "random" else None,
           "B": B, "permseed": permseed, "verification": info,
           "frozen_parameters": {"B_real": B_REAL, "permseed_real": PERMSEED_REAL, "CTAIL": CTAIL, "components": list(COMPS),
                                 "aggregation": "odd (signed tail asymmetry), two-sided via |T|", "minP": "single-step"},
           "F": {c: int(z_npz[f"O_{c}"].shape[1]) for c in COMPS}}
    res["P6"] = p6
    res["P6_mc_ci95"] = mc_ci(p6, B)
    res["P6_mc_borderline_0.05"] = bool(res["P6_mc_ci95"][0] <= ALPHA <= res["P6_mc_ci95"][1])
    res["P6_mc_borderline_holm_threshold"] = bool(res["P6_mc_ci95"][0] <= ALPHA / HOLM_M <= res["P6_mc_ci95"][1])
    res["component"] = {}
    for j, c in enumerate(COMPS):
        t = T[c]
        res["component"][c] = {"T_obs": float(t[0]), "perm_mean_T": float(t[1:].mean()), "perm_sd_T": float(t[1:].std()),
                               "z_of_T": float((t[0] - t[1:].mean()) / t[1:].std()), "raw_p_two_sided": float(praw[j]),
                               "minP_adjusted_p": padj[j],
                               "dominant_direction": ("label_1-enriched families dominate" if t[0] > 0 else
                                                      "label_0-enriched families dominate")}
    minraw = min(res["component"][c]["raw_p_two_sided"] for c in COMPS)
    res["leading_components"] = [c for c in COMPS if res["component"][c]["raw_p_two_sided"] == minraw]
    # decisions: within-cycle and cumulative Holm kept separate
    res["within_cycle"] = {"alpha": ALPHA, "P6_le_alpha": bool(p6 <= ALPHA)}
    allp = dict(PRIOR)
    allp["P6"] = p6
    hadj = holm(allp)
    res["cumulative_holm_m6"] = {"raw": allp, "adjusted": hadj, "P6_adjusted": hadj["P6"],
                                 "P6_survives_cumulative_holm": bool(hadj["P6"] <= ALPHA),
                                 "note": "Given P1-P5, Holm-adjusted P6 <= 0.05 iff P6 <= 0.05/6 (= 0.0083 on the 1/(B+1) grid)"}
    if res["P6_mc_borderline_0.05"]:
        cat = "MC-borderline (no positive reading)"
    elif p6 <= ALPHA:
        cat = "positive (exploratory; see preregistration reading rules)"
    else:
        cat = "null (No H7 association was detected)"
    res["reading_category"] = cat
    # pre-declared descriptive diagnostics (interpreted only if P6 <= 0.05)
    res["diagnostics_interpretable"] = bool(p6 <= ALPHA)
    res["diagnostics"] = {}
    zs = {}
    for c in COMPS:
        d, zc, Fs = diagnostics(c, z_npz, y, Yp, T[c])
        assert d["T_rel_diff"] < 1e-3, d["T_rel_diff"]
        res["diagnostics"][c] = d
        zs[c] = (zc, Fs)
    # candidates (hypotheses only) only if P6 <= 0.05, or forced in a random-label rehearsal
    if p6 <= ALPHA or (a.force_candidates and a.labels == "random"):
        cand = {"caveat": ("Hypotheses only (Biology 05 section 4.8). Label-free families from the leading component(s), "
                           "dominant direction, |z| > 2, top 20 by |z|. Not individually tested; no external database "
                           "queries; no antigen annotation; no interpretation of individual sequences; not reused from "
                           "Cycles 1-3."),
                "forced_rehearsal": bool(p6 > ALPHA), "labels": a.labels, "P6": p6, "families": {}}
        for c in res["leading_components"]:
            cand["families"][c] = candidates(c, z_npz, zs[c][0], zs[c][1], y, out)
        cp = os.path.join(out, "candidates_hypotheses_only.json")
        with open(cp, "w") as fh:
            json.dump(H.to_py(cand), fh, indent=1)
        with open(cp + ".sha256", "w") as fh:
            fh.write(f"{sha(cp)}  candidates_hypotheses_only.json\n")
        res["candidates_file"] = cp
    res["runtime_s"] = time.perf_counter() - t0
    res["statement"] = "exploratory; adaptive; same previously explored data; no independent validation"
    with open(os.path.join(out, "label_vector.json"), "w") as fh:
        json.dump({"rep_ids": rep_ids, "y": y.tolist(), "labels": a.labels}, fh)
    with open(os.path.join(out, "cycle4_results.json"), "w") as fh:
        json.dump(H.to_py(res), fh, indent=1)
    H.log(f"P6 = {p6:.5f} MC95 [{res['P6_mc_ci95'][0]:.5f}, {res['P6_mc_ci95'][1]:.5f}] ({cat}); " + "; ".join(
        f"{c}: T {res['component'][c]['T_obs']:+.2f} zT {res['component'][c]['z_of_T']:+.2f} raw {res['component'][c]['raw_p_two_sided']:.5f}"
        for c in COMPS))
    H.log(f"Holm m=6 adjusted P6 {hadj['P6']:.4f} survives {res['cumulative_holm_m6']['P6_survives_cumulative_holm']}; "
          f"runtime {res['runtime_s']:.1f}s; out {out}")


if __name__ == "__main__":
    main()
