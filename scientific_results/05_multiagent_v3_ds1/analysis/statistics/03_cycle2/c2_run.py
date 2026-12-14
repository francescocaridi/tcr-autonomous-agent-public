"""Cycle 2 H2' analysis: whole-pipeline repertoire-label permutation test (P4) + sentinels.

Modes
  --labels random : dress rehearsal / timing with a random balanced label vector (allowed pre-freeze).
  --labels real   : THE real-label run. Must only be invoked after the freeze and Coordinator
                    authorisation. Writes to results/statistics/04_cycle2_primary/ and refuses to
                    overwrite an existing results file.

Everything label-free (universe, features, filter, standardisation, residualisation, similarity
matrix, feature attributes) is computed once; every label-using quantity is computed for the
observed vector AND each of the B permuted vectors inside the same loop.
"""
import os
import sys
import json
import time
import argparse

import numpy as np
from scipy import stats as ss

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c2_core as C  # noqa: E402

REAL_OUT = "/workspace/results/statistics/04_cycle2_primary"
RANDOM_OUT = "/workspace/work/statistics/03_cycle2/dress_rehearsal_random"
CYCLE1_RAW_P = {"P1": 0.333, "P2": 0.1375, "P3": 0.045}  # reviewed Cycle 1 primary raw p (D8)
PERM_SEED = 20261212
ALPHA = 0.05


def label_free_context(base, feat, P):
    oe, O2 = C.incidence2_oe(base)
    Ss = []
    for name in C.REP_NAMES:
        Ss.append(np.corrcoef(P["X"][name].astype(np.float64)))
    S = np.mean(Ss, axis=0)
    iu = np.triu_indices(C.NREP, 1)
    r_align = ss.spearmanr(S[iu], oe[iu])
    attrs = {}
    for name in C.REP_NAMES:
        keep = P["keep"][name]
        cnt = feat[name][:, keep].sum(0).astype(float)          # pooled junctions carrying feature
        prev_pct = ss.rankdata(cnt) / len(cnt)
        mlen = feat[name + "_lensum_feat"][keep] / np.maximum(cnt, 1)
        dec = np.minimum((prev_pct * 10).astype(int), 9)
        med = np.array([np.median(mlen[dec == q]) for q in range(10)])
        attrs[name] = {"pooled_count": cnt, "prev_pct": prev_pct, "mean_len": mlen,
                       "len_resid": mlen - med[dec]}
    return {"S": S, "oe": oe, "r_align_spearman": float(r_align.correlation),
            "attrs": attrs, "O2_total": float(O2.sum() / 2)}


def run_loop(Yall, P, ctx, chunk=500):
    nR = len(C.REP_NAMES)
    out = {"P4": [], "P4adj": [], "C2": [], "B0": [], "dense": [], "n_z1": [], "n_z2": [],
           "top_posfrac": [], "top_prev": [], "top_lenres": [], "PP": [], "NN": [], "PN": []}
    S0 = ctx["S"].copy()
    np.fill_diagonal(S0, 0.0)
    thr = [(z * C.SIGMA_D) ** 2 for z in C.Z_THRESH]
    for s in range(0, Yall.shape[0], chunk):
        Yb = Yall[s:s + chunk]
        W = C.weights_from_labels(Yb)
        comp = np.empty((len(Yb), 2 * nR))
        dense = np.empty((len(Yb), nR))
        nz1 = np.empty((len(Yb), nR))
        nz2 = np.empty((len(Yb), nR))
        pf_ = np.empty((len(Yb), nR))
        pv_ = np.empty((len(Yb), nR))
        lr_ = np.empty((len(Yb), nR))
        rows = np.arange(len(Yb))[:, None]
        for g, name in enumerate(C.REP_NAMES):
            D = W @ P["X"][name]
            D2 = np.square(D)
            comp[:, 2 * g] = np.sqrt(D2.max(1))
            idx = np.argpartition(D2, D2.shape[1] - C.TOPK, axis=1)[:, -C.TOPK:]
            comp[:, 2 * g + 1] = D2[rows, idx].sum(1)
            dense[:, g] = D2.mean(1)
            nz1[:, g] = (D2 > thr[0]).sum(1)
            nz2[:, g] = (D2 > thr[1]).sum(1)
            pf_[:, g] = (D[rows, idx] > 0).mean(1)
            a = ctx["attrs"][name]
            pv_[:, g] = a["prev_pct"][idx].mean(1)
            lr_[:, g] = a["len_resid"][idx].mean(1)
        out["P4"].append(comp)
        out["P4adj"].append(C.comp_stats(W, P["Xadj"]))
        out["C2"].append(C.c2_stats(W, P["X2"]))
        out["B0"].append(C.b0_stat(W, P["pf_std"]))
        out["dense"].append(dense)
        out["n_z1"].append(nz1)
        out["n_z2"].append(nz2)
        out["top_posfrac"].append(pf_)
        out["top_prev"].append(pv_)
        out["top_lenres"].append(lr_)
        Yf = Yb.astype(float)
        n1 = Yf.sum(1)
        n0 = C.NREP - n1
        YS = Yf @ S0
        pp = (YS * Yf).sum(1) / (n1 * (n1 - 1))
        pn = (YS * (1 - Yf)).sum(1) / (n1 * n0)
        NS = (1 - Yf) @ S0
        nn = (NS * (1 - Yf)).sum(1) / (n0 * (n0 - 1))
        out["PP"].append(pp)
        out["NN"].append(nn)
        out["PN"].append(pn)
    return {k: (np.vstack(v) if v[0].ndim == 2 else np.concatenate(v)) for k, v in out.items()}


def p_upper(col):
    return float(C.col_pvals_upper(np.asarray(col, float)[:, None])[0, 0])


def p_two(col):
    col = np.asarray(col, float)
    return float(min(1.0, 2 * min(p_upper(col), p_upper(-col))))


def candidates(y, feat, P, ctx, Yall, R, out_dir):
    rows = []
    W = C.weights_from_labels(Yall)
    for g, name in enumerate(C.REP_NAMES):
        X = P["X"][name]
        d = (C.weights_from_labels(y[None, :]) @ X).ravel()
        top = np.argsort(-np.abs(d), kind="mergesort")[:C.TOPK]
        Dn = W @ X[:, top]
        maxnull = R["P4"][:, 2 * g]
        keep = P["keep"][name]
        a = ctx["attrs"][name]
        for rnk, j in enumerate(top):
            code = int(keep[j])
            cnts = feat[name][:, code]
            rows.append({"representation": name, "rank": rnk + 1, "feature": C.decode_feature(name, code),
                         "d": float(d[j]), "z": float(d[j] / C.SIGMA_D),
                         "direction": "pos" if d[j] > 0 else "neg",
                         "p_perm_two_sided": p_two(Dn[:, rnk]),
                         "p_maxT_within_representation": float(np.mean(maxnull >= abs(d[j]) - 1e-9)),
                         "reps_present_pos": int((cnts[y == 1] > 0).sum()), "reps_present_neg": int((cnts[y == 0] > 0).sum()),
                         "junctions_pos": int(cnts[y == 1].sum()), "junctions_neg": int(cnts[y == 0].sum()),
                         "pooled_prev_pct": float(a["prev_pct"][j]), "carrier_mean_len": float(a["mean_len"][j]),
                         "carrier_len_resid_vs_prev_decile": float(a["len_resid"][j])})
    path = os.path.join(out_dir, "candidates_top25_per_representation.tsv")
    with open(path, "w") as fh:
        keys = list(rows[0].keys())
        fh.write("\t".join(keys) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in keys) + "\n")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", choices=["real", "random"], required=True)
    ap.add_argument("--random_seed", type=int, default=777)
    ap.add_argument("--B", type=int, default=9999)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    t_all = time.perf_counter()
    out_dir = args.out or (REAL_OUT if args.labels == "real" else RANDOM_OUT)
    os.makedirs(out_dir, exist_ok=True)
    res_path = os.path.join(out_dir, "cycle2_results.json")
    if args.labels == "real" and os.path.exists(res_path):
        raise SystemExit(f"refusing to overwrite existing real-label results: {res_path}")
    timing = {}
    t0 = time.perf_counter()
    base = C.load_base()
    feat = C.base_features(base)
    pf = base["n_private"] / base["n_unique"]
    P = C.prepare(feat, pf)
    ctx = label_free_context(base, feat, P)
    timing["label_free_setup_s"] = time.perf_counter() - t0
    C.log(f"label-free setup {timing['label_free_setup_s']:.1f}s; r_align {ctx['r_align_spearman']:.3f}")

    if args.labels == "real":
        y = C.load_labels_real(base["rep_ids"])
    else:
        y = C.random_labels(args.random_seed)
    assert y.sum() == 50 and len(y) == 100
    with open(os.path.join(out_dir, "label_vector.json"), "w") as fh:
        json.dump({"label_mode": args.labels, "rep_ids": base["rep_ids"], "y": y.tolist(),
                   "random_seed": args.random_seed if args.labels == "random" else None}, fh)
    rng = np.random.default_rng(PERM_SEED)
    Yall = np.vstack([y[None, :]] + [rng.permutation(y)[None, :] for _ in range(args.B)])

    t0 = time.perf_counter()
    R = run_loop(Yall, P, ctx)
    timing["permutation_loop_s"] = time.perf_counter() - t0
    C.log(f"loop over {args.B + 1} label vectors {timing['permutation_loop_s']:.1f}s")

    B = args.B
    res = {"label_mode": args.labels, "B": B, "perm_seed": PERM_SEED, "components": C.COMPONENTS,
           "features_kept": {k: int(P["X"][k].shape[1]) for k in C.REP_NAMES},
           "c2_columns": int(P["X2"].shape[1]),
           "label_free": {"r_align_spearman_motifspace_vs_inc2_logOE": ctx["r_align_spearman"],
                          "inc2_pairs": ctx["O2_total"],
                          "eligible_private_per_rep": {"median": float(np.median(feat["nel"])),
                                                       "min": int(feat["nel"].min()), "max": int(feat["nel"].max())}}}
    for key in ("P4", "P4adj", "C2"):
        p, raw, adj = C.minp_test(R[key])
        names = C.COMPONENTS if key != "C2" else ["C2:max", "C2:meansq"]
        res[key] = {"p": p, "mc_ci95": C.mc_ci(p, B),
                    "component_obs": dict(zip(names, R[key][0].tolist())),
                    "component_raw_p": dict(zip(names, raw.tolist())),
                    "component_adj_p_minP": dict(zip(names, adj.tolist()))}
    pB0 = p_upper(R["B0"])
    res["B0_private_fraction"] = {"p_two_sided": pB0, "mc_ci95": C.mc_ci(pB0, B),
                                  "class_diff_pos_minus_neg": float(pf[y == 1].mean() - pf[y == 0].mean()),
                                  "note": "post hoc nuisance baseline (Cycle 1); descriptive"}
    allp = [CYCLE1_RAW_P["P1"], CYCLE1_RAW_P["P2"], CYCLE1_RAW_P["P3"], res["P4"]["p"]]
    res["cross_cycle_holm"] = {"raw": dict(zip(["P1", "P2", "P3", "P4"], allp)),
                               "holm_adj": dict(zip(["P1", "P2", "P3", "P4"], C.holm(allp).tolist()))}
    desc = {}
    for g, name in enumerate(C.REP_NAMES):
        F = P["X"][name].shape[1]
        e = {"F": F, "dense_mean_d2_obs": float(R["dense"][0, g]), "dense_p_upper": p_upper(R["dense"][:, g])}
        for t, zk in enumerate(C.Z_THRESH):
            col = R["n_z1" if t == 0 else "n_z2"][:, g]
            nm = float(col[1:].mean())
            e[f"N_absz_gt_{zk}"] = {"obs": int(col[0]), "null_mean": nm, "null_q95": float(np.quantile(col[1:], 0.95)),
                                   "fdr_hat": float(min(1.0, nm / col[0])) if col[0] > 0 else None,
                                   "p_upper": p_upper(col), "frac_of_F": float(col[0] / F)}
        pfc = R["top_posfrac"][:, g]
        imb = np.abs(pfc - 0.5)
        e["top25_posfrac"] = {"obs": float(pfc[0]), "imbalance_p_upper": p_upper(imb),
                              "null_q2.5_q97.5": np.quantile(pfc[1:], [0.025, 0.975]).tolist()}
        e["top25_prev_pct"] = {"obs": float(R["top_prev"][0, g]), "p_two_sided": p_two(R["top_prev"][:, g]),
                               "null_mean": float(R["top_prev"][1:, g].mean())}
        e["top25_len_resid"] = {"obs": float(R["top_lenres"][0, g]), "p_two_sided": p_two(R["top_lenres"][:, g]),
                                "null_mean": float(R["top_lenres"][1:, g].mean())}
        desc[name] = e
    res["localisation"] = desc
    H = (R["PP"] + R["NN"]) / 2 - R["PN"]
    A = R["PP"] - R["NN"]
    res["decomposition_motifspace_similarity"] = {
        "PP": float(R["PP"][0]), "NN": float(R["NN"][0]), "PN": float(R["PN"][0]),
        "H_homophily_obs": float(H[0]), "H_p_upper": p_upper(H),
        "A_asymmetry_obs": float(A[0]), "A_p_two_sided": p_two(A)}
    cands = candidates(y, feat, P, ctx, Yall, R, out_dir)
    res["n_candidates_written"] = len(cands)
    # mechanical outcome flags (the preregistration text is authoritative)
    p4 = res["P4"]
    lo, hi = p4["mc_ci95"]
    best = min(p4["component_raw_p"], key=p4["component_raw_p"].get)
    best_rep = best.split(":")[0]
    loc = desc[best_rep]
    flags = {"P4_significant": p4["p"] <= ALPHA, "P4_mc_borderline": lo <= ALPHA <= hi,
             "P4_survives_cross_cycle_holm": res["cross_cycle_holm"]["holm_adj"]["P4"] <= ALPHA,
             "P4adj_significant": res["P4adj"]["p"] <= ALPHA, "C2_significant": res["C2"]["p"] <= ALPHA,
             "B0_nominal": pB0 <= ALPHA, "best_component": best,
             "symmetric_homophily": (res["decomposition_motifspace_similarity"]["H_p_upper"] <= ALPHA
                                     and res["decomposition_motifspace_similarity"]["A_p_two_sided"] > ALPHA),
             "one_directional": (loc["top25_posfrac"]["imbalance_p_upper"] <= ALPHA
                                 and (loc["top25_posfrac"]["obs"] >= 0.8 or loc["top25_posfrac"]["obs"] <= 0.2)),
             "dense_shift": any(desc[n]["dense_p_upper"] <= ALPHA for n in C.REP_NAMES),
             "generation_favoured_concentration": (loc["top25_prev_pct"]["p_two_sided"] <= ALPHA
                                                   and loc["top25_prev_pct"]["obs"] > loc["top25_prev_pct"]["null_mean"]),
             "length_associated": loc["top25_len_resid"]["p_two_sided"] <= ALPHA}
    res["outcome_flags"] = flags
    timing["total_s"] = time.perf_counter() - t_all
    timing["maxrss_mb"] = C.maxrss_mb()
    res["timing"] = timing
    with open(res_path, "w") as fh:
        json.dump(C.to_py(res), fh, indent=1)
    np.savez_compressed(os.path.join(out_dir, "permutation_statistics.npz"),
                        **{k: v for k, v in R.items()}, Yall_first_rows=Yall[:5])
    C.log(f"wrote {res_path}; P4 p {p4['p']:.4f} {p4['mc_ci95']}; total {timing['total_s']:.1f}s")


if __name__ == "__main__":
    main()
