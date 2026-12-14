#!/usr/bin/env python
"""
02_amendment_A1_reporting.py -- Amendment A1 reporting additions (statistics role, V3 Delegation 7).

STATUS: pre-observation; Amendment A1; NOT part of the original preregistration.
Definitions: /workspace/results/statistics/01_design/amendment_A1_statistics_operationalisation.md

Reads the outputs of the FROZEN pipeline (01_h1_h3_pipeline.py, imported read-only, unmodified)
from <in_dir> plus label-free data, and writes A1 outputs to <out_dir>.
label_positive is NOT read: the run's label vector is reconstructed from the saved permutation
matrix (perms[b] = default_rng(perm_seed).permutation(y)) and verified against saved outputs.

Recomputed quantities (deterministic, frozen functions, flagged "recomputed" in the output):
  - observed selection frequencies / stable set (checked against the candidate TSV);
  - label-free per-sequence holder strong-pair fraction, length, canonical flag (universe);
  - null stable sets and per-fold S+/S- sizes for the first min(199, B) saved permutations
    (checked against the saved null_stab counts);
  - partner-removed / random-removed AUCs (reproduction check) and the S1 class-matched control.

Usage:
  PYTHONHASHSEED=0 python 02_amendment_A1_reporting.py <frozen_run_output_dir> <a1_output_dir>
"""
import os
import sys

sys.dont_write_bytecode = True  # never create __pycache__ next to the frozen script
import importlib.util

FROZEN_PATH = "/workspace/work/statistics/01_h1_h3_pipeline.py"
_spec = importlib.util.spec_from_file_location("frozen_pipeline", FROZEN_PATH)
fp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fp)  # sets BLAS-thread env before numpy import; main() is NOT executed

import hashlib
import json
import platform
import time

import numpy as np
from scipy import stats

SEED_S1_CLASSMATCHED = 202611280
SEED_C1_RESAMPLE = 202611281
N_C1_RESAMPLE = 2000
N_NULL_SELECTION_MAX = 199
FULL_STRATA = [("3-5", 3, 5), ("6-10", 6, 10), ("11-50", 11, 50), (">50", 51, 100)]
EPS = fp.EPS
CFG = fp.CFG
VNAMES = [v["name"] for v in fp.H1_VARIANTS]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_candidates(path):
    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh]
    assert lines[0].startswith("#"), "unexpected candidate TSV header"
    hdr = lines[1].split("\t")
    rows = [dict(zip(hdr, ln.split("\t"))) for ln in lines[2:] if ln]
    return lines[0], hdr, rows


def asym(p, n):
    p = np.asarray(p, float)
    n = np.asarray(n, float)
    s = p + n
    return np.where(s > 0, (p - n) / np.where(s > 0, s, 1.0), 0.0)


def stratum_of(k):
    for nm, lo, hi in FULL_STRATA:
        if lo <= k <= hi:
            return nm
    return "other"


def null_ref(obs, null):
    null = np.asarray(null, float)
    return {"observed": float(obs), "null_mean": float(null.mean()),
            "null_sd": float(null.std(ddof=1)) if len(null) > 1 else None,
            "null_q2.5": float(np.quantile(null, 0.025)), "null_q97.5": float(np.quantile(null, 0.975)),
            "p_upper": float(fp.p_upper(obs, null)), "p_lower": float(fp.p_lower(obs, null)),
            "p_two_sided": float(fp.p_two(obs, null)), "n_null": int(len(null))}


def mc_ci_two_sided(obs, null, level=0.95):
    """C2: Clopper-Pearson on the smaller-tail exceedance count c of B, bounds doubled and capped."""
    null = np.asarray(null, float)
    B = len(null)
    ge = int(np.sum(null >= obs - 1e-12))
    le = int(np.sum(null <= obs + 1e-12))
    c = min(ge, le)
    a = (1 - level) / 2
    lo = float(stats.beta.ppf(a, c, B - c + 1)) if c > 0 else 0.0
    hi = float(stats.beta.ppf(1 - a, c + 1, B - c)) if c < B else 1.0
    return {"p_two_sided": min(1.0, 2.0 * (c + 1) / (B + 1)), "smaller_tail_count": c, "ge": ge, "le": le,
            "B": B, "tail_prob_cp95": [lo, hi], "p_two_sided_mc_ci95": [min(1.0, 2 * lo), min(1.0, 2 * hi)]}


# ----------------------------------------------------------------------------------------------
# label vector reconstruction (no read of label_positive)
# ----------------------------------------------------------------------------------------------
def reconstruct_labels(perms, perm_seed):
    n = perms.shape[1]
    rng = np.random.default_rng(perm_seed)
    idx0 = rng.permutation(n)
    y = np.empty(n, dtype=np.int64)
    y[idx0] = perms[0]
    rng = np.random.default_rng(perm_seed)
    n_ok = 0
    for b in range(perms.shape[0]):
        if np.array_equal(perms[b], y[rng.permutation(n)]):
            n_ok += 1
        else:
            break
    return y, n_ok


# ----------------------------------------------------------------------------------------------
# S1: partner analysis with the frozen random control (reproduction) and a class-matched control
# ----------------------------------------------------------------------------------------------
def partner_three_controls(y, ctx, strong, R):
    Xu_full = ctx.Xu
    n = Xu_full.shape[0]
    alpha = CFG["alpha_sel_primary"]
    yf = y.astype(np.float32)
    rng_r = np.random.default_rng(CFG["partner_seed"])     # frozen random control (reproduced)
    rng_c = np.random.default_rng(SEED_S1_CLASSMATCHED)    # S1 class-matched control (new)
    aucp, aucr, aucc = np.zeros(R), np.zeros(R), np.zeros(R)
    shortfall = 0
    n_removed, comp_k1 = [], []

    def score_i(i, Rm, a_f, t_f, n1f, n0f, Xs):   # verbatim copy of the frozen score_i
        if len(Rm):
            XR = Xs[Rm]
            a = a_f - yf[Rm] @ XR
            t = t_f - XR.sum(0)
            k1 = int(y[Rm].sum())
            n1 = n1f - k1
            n0 = n0f - (len(Rm) - k1)
        else:
            a, t, n1, n0 = a_f, t_f, n1f, n0f
        b = t - a
        ppt, pnt = ctx.ptab(n1, n0)
        ai = a.astype(np.int64)
        bi = b.astype(np.int64)
        sp = ppt[ai, bi] <= alpha * (1 + EPS)
        sn = pnt[ai, bi] <= alpha * (1 + EPS)
        x = Xs[i]
        lor = np.abs(np.log((a + 0.5) * (n0 - b + 0.5) / ((b + 0.5) * (n1 - a + 0.5))))
        s = 0.0
        if sp.any():
            s += (x[sp] * lor[sp]).sum() / lor[sp].sum()
        if sn.any():
            s -= (x[sn] * lor[sn]).sum() / lor[sn].sum()
        return s

    for r in range(R):
        folds = fp.make_folds(y, r)
        sp_s, sr_s, sc_s = np.zeros(n), np.zeros(n), np.zeros(n)
        for tr, te in folds:
            trm = np.zeros(n, dtype=np.float32)
            trm[tr] = 1.0
            n1f = int(y[tr].sum())
            n0f = len(tr) - n1f
            trpos = tr[y[tr] == 1]
            trneg = tr[y[tr] == 0]
            rem_p, rem_q, rem_c = {}, {}, {}
            for i in te:
                P = tr[strong[i, tr]]
                rem_p[i] = P
                n_removed.append(len(P))
                pool = np.setdiff1d(tr, P)
                rem_q[i] = rng_r.choice(pool, size=len(P), replace=False)
                k1 = int(y[P].sum())          # training labels only
                k0 = len(P) - k1
                comp_k1.append(k1)
                pool1 = np.setdiff1d(trpos, P)
                pool0 = np.setdiff1d(trneg, P)
                m1, m0 = min(k1, len(pool1)), min(k0, len(pool0))
                shortfall += (k1 - m1) + (k0 - m0)
                rem_c[i] = np.concatenate([rng_c.choice(pool1, size=m1, replace=False),
                                           rng_c.choice(pool0, size=m0, replace=False)]).astype(np.int64)
            sizes = set()
            for Rm in list(rem_p.values()) + list(rem_q.values()) + list(rem_c.values()):
                k1 = int(y[Rm].sum())
                sizes.add((n1f - k1, n0f - (len(Rm) - k1)))
            kmin = min(ctx.kmin(a_, b_, alpha) for a_, b_ in sizes)
            t_full = trm @ Xu_full
            Xs = Xu_full[:, t_full >= kmin]
            a_f = (yf * trm) @ Xs
            t_f = trm @ Xs
            for i in te:
                sp_s[i] = score_i(i, rem_p[i], a_f, t_f, n1f, n0f, Xs)
                sr_s[i] = score_i(i, rem_q[i], a_f, t_f, n1f, n0f, Xs)
                sc_s[i] = score_i(i, rem_c[i], a_f, t_f, n1f, n0f, Xs)
        aucp[r] = fp.auc_rows_Y(sp_s[None, :], y[None, :])[0]
        aucr[r] = fp.auc_rows_Y(sr_s[None, :], y[None, :])[0]
        aucc[r] = fp.auc_rows_Y(sc_s[None, :], y[None, :])[0]
    return {"auc_partner": aucp, "auc_random_frozen_control": aucr, "auc_classmatched": aucc,
            "classmatched_shortfall_total": int(shortfall), "n_removed_mean": float(np.mean(n_removed)),
            "partner_set_positive_fraction_mean": float(np.sum(comp_k1) / max(1, np.sum(n_removed)))}


def r8b_one(rho, d, p_partner):
    if rho is None:
        return "not applicable (non-positive control effect)"
    nneg = int(np.sum(np.asarray(d) < 0))
    if rho < 0.5 and nneg >= 8:
        return "material dependence"
    if rho >= 0.5 and p_partner is not None and p_partner <= 0.05:
        return "no material dependence"
    return "indeterminate"


# ----------------------------------------------------------------------------------------------
def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    in_dir = os.path.abspath(sys.argv[1])
    out_dir = os.path.abspath(sys.argv[2])
    assert os.path.realpath(out_dir) != os.path.realpath(in_dir), "output must be a separate directory"
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.perf_counter()
    out = {"amendment": "A1",
           "status_label": "Amendment A1 reporting additions; pre-observation definitions; NOT part of the "
                           "original preregistration; descriptive diagnostics, no change to frozen decisions",
           "definitions_file": "/workspace/results/statistics/01_design/amendment_A1_statistics_operationalisation.md",
           "script": os.path.abspath(__file__), "script_sha256": sha256(os.path.abspath(__file__)),
           "frozen_script_sha256": sha256(FROZEN_PATH), "input_dir": in_dir,
           "env": {"python": sys.version.split()[0], "numpy": np.__version__, "platform": platform.platform(),
                   "PYTHONHASHSEED": os.environ.get("PYTHONHASHSEED")},
           "seeds": {"S1_classmatched": SEED_S1_CLASSMATCHED, "C1_resample": SEED_C1_RESAMPLE,
                     "frozen_partner_random_control_reproduced": CFG["partner_seed"],
                     "perm_seed_for_label_reconstruction": CFG["perm_seed"]}}

    # ---------------- inputs ----------------
    res_path = os.path.join(in_dir, "results.json")
    nd_path = os.path.join(in_dir, "null_distributions.npz")
    oof_path = os.path.join(in_dir, "oof_scores.npz")
    with open(res_path) as fh:
        res = json.load(fh)
    label_mode = res["label_mode"]
    cand_path = os.path.join(in_dir, f"candidates_{label_mode}_labels.tsv")
    out["input_sha256"] = {p: sha256(p) for p in (res_path, nd_path, oof_path, cand_path)}
    nd = np.load(nd_path)
    oo = np.load(oof_path)
    perms = nd["perms"]
    null_h1 = nd["null_h1"]
    null_h1_fold = nd["null_h1_fold"]
    null_stab = nd["null_stab"]
    null_h4 = nd["null_h4"]
    null_partner = nd["null_partner"]
    k_names = [str(s) for s in nd["h1b_names"]]
    Kall = nd["Kall"]
    h3_names = [str(s) for s in nd["h3_names"]]
    H3all = nd["H3all"]
    fdrc = nd["fdr_counts"]
    h1_oof = oo["h1_oof"]
    B = int(res["B"])
    Bp = int(res["B_partner"])
    R = CFG["cv_repeats"]

    integ = {"label_mode": label_mode, "results_status": res["status"], "B": B, "B_partner": Bp,
             "perms_rows": int(perms.shape[0]),
             "null_h1_complete_rows": int(np.sum(np.all(np.isfinite(null_h1), axis=1))),
             "null_h1_fold_finite": int(np.sum(np.isfinite(null_h1_fold))),
             "null_stab_complete_rows": int(np.sum(np.all(np.isfinite(null_stab), axis=1))),
             "null_h4_complete_rows": int(np.sum(np.all(np.isfinite(null_h4), axis=1))),
             "null_partner_finite": int(np.sum(np.isfinite(null_partner))),
             "Kall_finite_labellings": int(np.sum(np.all(np.isfinite(Kall), axis=0))),
             "H3all_finite_labellings": int(np.sum(np.all(np.isfinite(H3all), axis=0))),
             "fdr_counts_rows": int(fdrc.shape[0])}
    integ["complete"] = bool(res["status"] == "complete" and integ["perms_rows"] == B
                             and integ["null_h1_complete_rows"] == B and integ["null_h4_complete_rows"] == B
                             and integ["null_stab_complete_rows"] == B and integ["null_partner_finite"] == Bp
                             and integ["Kall_finite_labellings"] == B + 1 and integ["H3all_finite_labellings"] == B + 1)
    out["integrity"] = integ
    log(f"integrity: {integ}")

    # ---------------- label reconstruction and verification ----------------
    y, n_ok = reconstruct_labels(perms, CFG["perm_seed"])
    assert n_ok == perms.shape[0], f"label reconstruction inconsistent at permutation {n_ok}"
    assert y.sum() == 50 and len(y) == 100
    rep_auc = fp.auc_rows_Y(h1_oof[:, 0, :], np.broadcast_to(y, h1_oof[:, 0, :].shape))
    d_rep = float(np.max(np.abs(rep_auc - np.array(res["H1_pred"]["per_repeat_auc"]))))
    var_auc = np.array([fp.auc_rows_Y(h1_oof[:, v, :], np.broadcast_to(y, h1_oof[:, v, :].shape)).mean()
                        for v in range(len(VNAMES))])
    d_var = float(np.max(np.abs(var_auc - np.array([res["H1_pred"]["variants"][nm]["observed"] for nm in VNAMES]))))
    assert d_rep < 1e-9 and d_var < 1e-9, (d_rep, d_var)
    out["label_reconstruction"] = {"method": "y[idx0] = perms[0], idx0 = default_rng(perm_seed).permutation(100)",
                                   "perms_consistent": n_ok,
                                   "max_abs_diff_per_repeat_primary_auc_from_saved_oof": d_rep,
                                   "max_abs_diff_variant_auc_from_saved_oof": d_var}
    log(f"labels reconstructed and verified (perms {n_ok}/{perms.shape[0]}, OOF AUC diff {d_rep:.2e})")

    # ---------------- label-free data (frozen loader) ----------------
    data = fp.load_data()
    assert list(data["rep_ids"]) == [str(s) for s in oo["rep_ids"]]
    h3, oe2, strong = fp.build_h3(data)
    Xu = data["Xu"]
    k_u = data["inc_u"].astype(np.int64)
    ctx = fp.Ctx(Xu, data["canon"], fp.H1_VARIANTS)
    log(f"data loaded ({data['load_s']:.1f}s); universe {Xu.shape[1]}")

    # ---------------- observed selection (recomputed) and candidate fidelity ----------------
    obs = fp.h1_full(y, ctx, R, keep=True)
    d_obs_stat = float(np.max(np.abs(obs["stat"] - var_auc)))
    sel_fold_obs = obs["sel_counts"][:, 0, :].mean(0)
    sel_fold_frozen = np.array(res["H1_pred"]["variants"][VNAMES[0]]["mean_n_selected_pos_neg_per_fold"])
    st = res["H1_pred"]["stability"]
    assert obs["n_stable_pos"] == st["n_stable_pos_obs"] and obs["n_stable_neg"] == st["n_stable_neg_obs"]
    assert np.allclose(sel_fold_obs, sel_fold_frozen)
    thr = CFG["stability_threshold"] - EPS
    fpos, fneg = obs["selfreq_pos"], obs["selfreq_neg"]
    cand = np.where((fpos >= thr) | (fneg >= thr))[0]
    col_of = {s: j for j, s in enumerate(data["univ_seqs"])}
    tsv_comment, tsv_hdr, tsv_rows = read_candidates(cand_path)
    tsv_cols = np.array([col_of[r["junction_aa"]] for r in tsv_rows], dtype=np.int64)
    assert set(tsv_cols.tolist()) == set(cand.tolist()) and len(tsv_cols) == len(cand)
    a_c = (y.astype(np.float32) @ Xu[:, tsv_cols]).astype(np.int64)
    b_c = k_u[tsv_cols] - a_c
    ppt, pnt = ctx.ptab(50, 50)
    p2_c = np.minimum(1.0, 2.0 * np.minimum(ppt[a_c, b_c], pnt[a_c, b_c]))
    dir_c = np.array(["pos_enriched" if fpos[c] >= fneg[c] else "neg_enriched" for c in tsv_cols])
    for j, r in enumerate(tsv_rows):
        assert int(r["n_pos"]) == a_c[j] and int(r["n_neg"]) == b_c[j] and int(r["incidence"]) == k_u[tsv_cols[j]]
        assert r["direction"] == dir_c[j]
        assert abs(float(r["fisher_p2_full_descriptive"]) - p2_c[j]) <= 6e-4 * p2_c[j]  # TSV uses %.4g
    log(f"candidate TSV verified: {len(tsv_cols)} stable sequences; observed AUC recompute diff {d_obs_stat:.2e}")
    # C4 diagnostic: recomputed observed variant AUCs vs saved (differs only via float32 summation order /
    # tie-breaking when PYTHONHASHSEED differs between the frozen run and this script)
    out["C4_hashseed_recompute_diagnostic"] = {
        "note": "recomputed observed H1 variant AUCs (this process) minus saved frozen values; nonzero only "
                "through column-order-dependent float32 rounding of tied scores",
        "per_variant_abs_diff": {nm: float(abs(obs["stat"][i] - var_auc[i])) for i, nm in enumerate(VNAMES)},
        "max_abs_diff": d_obs_stat, "stable_counts_and_per_fold_sizes_identical": True}

    # ---------------- C1: label-free per-sequence attributes and incidence-matched backgrounds -----
    Sf = strong.astype(np.float32)
    n_strong_holder_pairs = ((Sf @ Xu) * Xu).sum(0).astype(np.float64) / 2.0
    npairs = k_u * (k_u - 1) / 2.0
    sf_u = n_strong_holder_pairs / npairs
    len_u = data["lens_u"].astype(np.float64)
    can_u = data["canon"].astype(np.float64)
    lbin_u = np.zeros(len(k_u), dtype=np.int64)
    for bi, (lo, hi) in enumerate(fp.LEN_BINS):
        lbin_u[(data["lens_u"] >= lo) & (data["lens_u"] <= hi)] = bi
    tsv_sf = np.array([float(r["holder_strong_pair_frac"]) for r in tsv_rows])
    d_sf = float(np.max(np.abs(tsv_sf - sf_u[tsv_cols]) / np.maximum(np.abs(tsv_sf), 1e-12)))
    assert d_sf < 1e-3, d_sf
    kmax = int(k_u.max())
    cnt_k = np.bincount(k_u, minlength=kmax + 1)

    def kmean(v):
        return np.bincount(k_u, weights=v, minlength=kmax + 1) / np.maximum(cnt_k, 1)

    E_sf, E_len, E_can = kmean(sf_u), kmean(len_u), kmean(can_u)
    E_lbin = np.column_stack([kmean((lbin_u == bi).astype(float)) for bi in range(len(fp.LEN_BINS))])
    iu = np.triu_indices(100, 1)
    bg_all_pairs = float(strong[iu].mean())

    # matched resampling draws (label-free): each candidate -> random universe sequence of same k
    order = np.argsort(k_u, kind="stable")
    start = np.r_[0, np.cumsum(cnt_k)[:-1]]
    kc = k_u[tsv_cols]
    rng = np.random.default_rng(SEED_C1_RESAMPLE)
    U01 = rng.random((N_C1_RESAMPLE, len(tsv_cols)))
    picks = order[start[kc][None, :] + np.floor(U01 * cnt_k[kc][None, :]).astype(np.int64)]
    assert np.all(k_u[picks] == kc[None, :])

    def c1_block(mask):
        cc = tsv_cols[mask]
        if len(cc) == 0:
            return {"n": 0}
        blk = {"n": int(len(cc))}
        for nm, attr, E in (("holder_strong_pair_frac", sf_u, E_sf), ("length", len_u, E_len),
                            ("canonical_rate", can_u, E_can)):
            o = float(attr[cc].mean())
            e = float(E[kc[mask]].mean())
            draws = attr[picks[:, mask]].mean(1)
            blk[nm] = {"observed_mean": o, "matched_expected_mean": e, "difference": o - e,
                       "matched_resample95": np.quantile(draws, [0.025, 0.975]),
                       "p_two_sided_matched_resample": float(fp.p_two(o, draws))}
        blk["length_bin_fractions"] = {
            "bins": [f"{lo}-{hi}" for lo, hi in fp.LEN_BINS],
            "observed": [float(np.mean(lbin_u[cc] == bi)) for bi in range(len(fp.LEN_BINS))],
            "matched_expected": E_lbin[kc[mask]].mean(0)}
        return blk

    strat_c = np.array([stratum_of(k) for k in kc])
    C1 = {"definition": "incidence-matched (exact full-data incidence k) label-free backgrounds over all "
                        "universe sequences with the same k; matched resampling 2000 draws",
          "frozen_non_matched_all_pairs_strong_density": bg_all_pairs,
          "all": c1_block(np.ones(len(tsv_cols), bool)),
          "by_direction": {d: c1_block(dir_c == d) for d in ("pos_enriched", "neg_enriched")},
          "by_full_incidence_stratum": {nm: c1_block(strat_c == nm) for nm, _, _ in FULL_STRATA},
          "max_rel_diff_sf_vs_frozen_tsv": d_sf}

    # ---------------- recomputed null selection (first min(199, B) saved permutations) ----------
    nsel = min(N_NULL_SELECTION_MAX, B)
    t0 = time.perf_counter()
    ns = {"n_stable_pos": [], "n_stable_neg": [], "n_total": [], "sel_fold_pos": [], "sel_fold_neg": [],
          "excess_sf": [], "excess_len": [], "excess_can": [], "frac_dir_pos": []}
    ns_strat = {nm: [] for nm, _, _ in FULL_STRATA}
    stab_mismatch = 0
    for b in range(nsel):
        hb = fp.h1_full(perms[b], ctx, R, keep=True)
        if (hb["n_stable_pos"], hb["n_stable_neg"]) != (int(null_stab[b, 0]), int(null_stab[b, 1])):
            stab_mismatch += 1
        fpb, fnb = hb["selfreq_pos"], hb["selfreq_neg"]
        ib = np.where((fpb >= thr) | (fnb >= thr))[0]
        sc = hb["sel_counts"][:, 0, :].mean(0)
        ns["n_stable_pos"].append(hb["n_stable_pos"])
        ns["n_stable_neg"].append(hb["n_stable_neg"])
        ns["n_total"].append(len(ib))
        ns["sel_fold_pos"].append(sc[0])
        ns["sel_fold_neg"].append(sc[1])
        if len(ib):
            kb = k_u[ib]
            ns["excess_sf"].append(sf_u[ib].mean() - E_sf[kb].mean())
            ns["excess_len"].append(len_u[ib].mean() - E_len[kb].mean())
            ns["excess_can"].append(can_u[ib].mean() - E_can[kb].mean())
            ns["frac_dir_pos"].append(float(np.mean(fpb[ib] >= fnb[ib])))
            for nm, lo, hi in FULL_STRATA:
                ns_strat[nm].append(int(np.sum((kb >= lo) & (kb <= hi))))
        else:
            for key in ("excess_sf", "excess_len", "excess_can", "frac_dir_pos"):
                ns[key].append(np.nan)
            for nm in ns_strat:
                ns_strat[nm].append(0)
        if (b + 1) % 50 == 0 or b + 1 == nsel:
            log(f"null selection recompute {b + 1}/{nsel} ({time.perf_counter() - t0:.1f}s)")
    assert stab_mismatch == 0, f"{stab_mismatch} recomputed null stable counts differ from null_stab"
    ns = {k: np.array(v, float) for k, v in ns.items()}
    ns_strat = {k: np.array(v, float) for k, v in ns_strat.items()}
    a_all = C1["all"]
    obs_excess = {"excess_sf": a_all["holder_strong_pair_frac"]["difference"],
                  "excess_len": a_all["length"]["difference"],
                  "excess_can": a_all["canonical_rate"]["difference"],
                  "frac_dir_pos": float(np.mean(dir_c == "pos_enriched"))}
    nsr = {}
    for key, o in obs_excess.items():
        v = ns[key][np.isfinite(ns[key])]
        nsr[key] = null_ref(o, v) if len(v) > 1 else None
    obs_strat_counts = {nm: int(np.sum(strat_c == nm)) for nm, _, _ in FULL_STRATA}
    n_obs_tot = len(tsv_cols)
    strat_frac_ref = {}
    for nm, _, _ in FULL_STRATA:
        fr_null = ns_strat[nm] / np.maximum(ns["n_total"], 1)
        strat_frac_ref[nm] = null_ref(obs_strat_counts[nm] / max(n_obs_tot, 1), fr_null)
        strat_frac_ref[nm]["observed_count"] = obs_strat_counts[nm]
        strat_frac_ref[nm]["null_mean_count"] = float(ns_strat[nm].mean())
    C1["null_selection_reference_recomputed"] = {
        "n_permutations_used": nsel, "which": "first saved permutations perms[0:n]",
        "recomputed_stable_counts_match_saved_null_stab": stab_mismatch == 0,
        "observed_minus_matched_excess_vs_null": nsr,
        "stratum_fraction_of_stable_set_vs_null": strat_frac_ref,
        "runtime_s": time.perf_counter() - t0}
    out["C1_candidate_backgrounds"] = C1

    # ---------------- C2: correct MC interval for P3 (and all H3 variants); R1/R2 flags ----------
    pf = res["primary_family"]
    p_raw = np.array(pf["p_raw"], float)
    p_holm = np.array(pf["p_holm"], float)
    prim3 = f"T_{CFG['h3_primary']}"
    i3 = h3_names.index(prim3)
    c2_p3 = mc_ci_two_sided(H3all[i3, 0], H3all[i3, 1:])
    assert abs(c2_p3["p_two_sided"] - p_raw[2]) < 1e-12, (c2_p3["p_two_sided"], p_raw[2])
    c2_all = {nm: mc_ci_two_sided(H3all[i, 0], H3all[i, 1:]) for i, nm in enumerate(h3_names)}
    ci_used = [pf["p_monte_carlo_ci95_clopper_pearson"][0], pf["p_monte_carlo_ci95_clopper_pearson"][1],
               c2_p3["p_two_sided_mc_ci95"]]
    ordr = np.argsort(p_raw)
    rules = []
    for rank, i in enumerate(ordr):
        thr_h = CFG["fwer_alpha"] / (3 - rank)
        lo, hi = ci_used[i]
        if p_holm[i] <= CFG["fwer_alpha"]:
            dec = "Holm-significant (support)"
        elif p_raw[i] <= CFG["fwer_alpha"]:
            dec = "nominal only (raw <= 0.05, fails Holm; not support, R1)"
        else:
            dec = "not significant"
        rules.append({"test": pf["tests"][i], "p_raw": p_raw[i], "p_holm": p_holm[i], "holm_rank": rank,
                      "holm_step_threshold": thr_h, "mc_ci95_used": [lo, hi],
                      "mc_ci_source": "A1 corrected (C2)" if i == 2 else "frozen (upper-tail CP, correct)",
                      "R1_decision": dec, "R2_mc_borderline": bool(lo <= thr_h <= hi)})
    out["C2_mc_intervals"] = {"P3_corrected": c2_p3,
                              "P3_frozen_interval_superseded": pf["p_monte_carlo_ci95_clopper_pearson"][2],
                              "all_H3_variants_corrected": c2_all,
                              "primary_family_R1_R2": sorted(rules, key=lambda d: d["test"])}
    h1_supported = bool(p_holm[0] <= 0.05 or p_holm[1] <= 0.05)
    p1_supported = bool(p_holm[0] <= 0.05)

    # ---------------- C3: set-level FDR of the stable set (capped) ----------------
    n_pos_o, n_neg_o = int(st["n_stable_pos_obs"]), int(st["n_stable_neg_obs"])
    tot_o = n_pos_o + n_neg_o
    tot_null = null_stab.sum(1)

    def capped(num, den):
        return None if den == 0 else float(min(1.0, num / den))

    grid = np.array(CFG["fdr_grid"])
    fdr_raw = fdrc[1:].mean(0) / np.maximum(fdrc[0], 1)
    fdr_cap = np.minimum(1.0, fdr_raw)
    fdr_mono = np.minimum.accumulate(fdr_cap[::-1])[::-1]
    fdr_stable = capped(float(tot_null.mean()), tot_o)
    out["C3_stable_set_fdr"] = {
        "observed_stable_total": tot_o, "observed_stable_pos": n_pos_o, "observed_stable_neg": n_neg_o,
        "null_stable_total_mean": float(tot_null.mean()), "null_stable_total_median": float(np.median(tot_null)),
        "null_stable_total_q95": float(np.quantile(tot_null, 0.95)), "n_null": int(len(tot_null)),
        "FDR_stable_set_mean_based_capped": fdr_stable,
        "FDR_stable_set_median_based_capped": capped(float(np.median(tot_null)), tot_o),
        "FDR_stable_pos_capped": capped(float(null_stab[:, 0].mean()), n_pos_o),
        "FDR_stable_neg_capped": capped(float(null_stab[:, 1].mean()), n_neg_o),
        "frozen_stability_p_total_upper": st["p_total_upper"],
        "FDR_stable_by_full_incidence_stratum_recomputed_subset": {
            nm: {"observed_count": obs_strat_counts[nm], "null_mean_count": float(ns_strat[nm].mean()),
                 "FDR_capped": capped(float(ns_strat[nm].mean()), obs_strat_counts[nm]), "n_null": nsel}
            for nm, _, _ in FULL_STRATA},
        "per_grid_curve": {"threshold": grid, "observed_count": fdrc[0], "null_mean_count": fdrc[1:].mean(0),
                           "fdr_hat_frozen_uncapped": fdr_raw, "fdr_hat_capped": fdr_cap,
                           "fdr_hat_capped_monotone_descriptive": fdr_mono}}

    # ---------------- S2 diagnostics ----------------
    Yall = np.vstack([y[None, :], perms]).astype(np.float64)
    n1 = Yall.sum(1, keepdims=True)
    pub = data["F"][:, 29:34].astype(np.float64)
    pub_names = ["inc2", "inc3-5", "inc6-10", "inc11-50", "inc>50"]
    nuniq = np.asarray(data["A"].sum(axis=1)).ravel().astype(np.float64)
    private = 1.0 - pub.sum(1)

    def class_diff(X):
        return (Yall @ X) / n1 - ((1 - Yall) @ X) / (X.shape[0] - n1)

    D = class_diff(pub)
    adj5, raw5 = fp.minp_adjust(D[0], D[1:], two_sided=True)
    pooled_sd = np.sqrt(((pub[y == 1] - pub[y == 1].mean(0)) ** 2).sum(0) / 98.0
                        + ((pub[y == 0] - pub[y == 0].mean(0)) ** 2).sum(0) / 98.0)
    pub_block = {}
    for s, nm in enumerate(pub_names):
        pub_block[nm] = {"mean_pos": float(pub[y == 1, s].mean()), "mean_neg": float(pub[y == 0, s].mean()),
                         "delta_pos_minus_neg": float(D[0, s]), "standardised_delta": float(D[0, s] / pooled_sd[s]),
                         "null_sd": float(D[1:, s].std(ddof=1)), "p_two_sided": float(raw5[s]),
                         "p_minP_adj_over_5_strata": float(adj5[s])}
    extra = {}
    for nm, v in (("private_inc1_fraction", private), ("n_unique_sequences", nuniq)):
        Dx = class_diff(v[:, None])[:, 0]
        extra[nm] = {"mean_pos": float(v[y == 1].mean()), "mean_neg": float(v[y == 0].mean()),
                     **null_ref(Dx[0], Dx[1:])}
    s_oof = h1_oof[:, 0, :].mean(0)

    def within_class_spearman(a, b):
        ra, rb = stats.rankdata(a), stats.rankdata(b)
        for c in (0, 1):
            ra[y == c] -= ra[y == c].mean()
            rb[y == c] -= rb[y == c].mean()
        return float(np.sum(ra * rb) / np.sqrt(np.sum(ra ** 2) * np.sum(rb ** 2)))

    spear = {nm: {"within_class": within_class_spearman(s_oof, pub[:, s]),
                  "overall": float(stats.spearmanr(s_oof, pub[:, s])[0])} for s, nm in enumerate(pub_names)}
    h4p = res["H4"]["variants"]["publicness5"]
    # direction-specific AUCs
    ip, ineg = VNAMES.index("a0.05_weighted_posdir_only"), VNAMES.index("a0.05_weighted_negdir_only")
    auc_p, auc_n = var_auc[ip], var_auc[ineg]
    dir_auc = {"posdir_only": null_ref(auc_p, null_h1[:, ip]), "negdir_only": null_ref(auc_n, null_h1[:, ineg]),
               "difference_pos_minus_neg": null_ref(auc_p - auc_n, null_h1[:, ip] - null_h1[:, ineg]),
               "mean_of_pos_and_neg": null_ref((auc_p + auc_n) / 2, (null_h1[:, ip] + null_h1[:, ineg]) / 2),
               "frozen_minP_adj": {"posdir_only": res["H1_pred"]["variants"][VNAMES[ip]]["p_minP_adj"],
                                   "negdir_only": res["H1_pred"]["variants"][VNAMES[ineg]]["p_minP_adj"]}}
    # S+/S- asymmetry
    A_fold_o = float(asym(sel_fold_frozen[0], sel_fold_frozen[1]))
    A_fold_null = asym(ns["sel_fold_pos"], ns["sel_fold_neg"])
    A_stab_o = float(asym(n_pos_o, n_neg_o))
    A_stab_null = asym(null_stab[:, 0], null_stab[:, 1])
    kp, kn = Kall[k_names.index("K_a0.01_posdir")], Kall[k_names.index("K_a0.01_negdir")]
    A_K = asym(kp, kn)
    asym_block = {
        "index": "(n_pos - n_neg)/(n_pos + n_neg); 0 if both 0",
        "per_fold_selected_alpha0.05": {"observed_mean_sizes_pos_neg": sel_fold_frozen,
                                        "null_mean_sizes_pos_neg_recomputed": [float(ns["sel_fold_pos"].mean()),
                                                                               float(ns["sel_fold_neg"].mean())],
                                        "null_mean_total_recomputed": float((ns["sel_fold_pos"] + ns["sel_fold_neg"]).mean()),
                                        "asymmetry": null_ref(A_fold_o, A_fold_null),
                                        "total_size": null_ref(float(sel_fold_frozen.sum()),
                                                               ns["sel_fold_pos"] + ns["sel_fold_neg"]),
                                        "null_source": f"recomputed, first {nsel} saved permutations"},
        "stable_set": {"observed_pos_neg": [n_pos_o, n_neg_o], "asymmetry": null_ref(A_stab_o, A_stab_null),
                       "null_source": f"saved null_stab, {B} permutations"},
        "P2_K_a0.01_direction": {"observed_pos_neg": [float(kp[0]), float(kn[0])],
                                 "asymmetry": null_ref(float(A_K[0]), A_K[1:]),
                                 "null_source": f"saved Kall, {B} permutations"}}
    out["S2_diagnostics"] = {"publicness_class_differences": pub_block,
                             "publicness_descriptive_extras_not_in_family": extra,
                             "oof_primary_score_vs_publicness_spearman_descriptive": spear,
                             "frozen_H4_publicness5": h4p,
                             "direction_specific_aucs": dir_auc, "selected_set_asymmetry": asym_block,
                             "R7_note": "a null H4 publicness5 does not exclude a publicness-driven explanation"}

    # ---------------- S1 class-matched control + R8(b) ----------------
    t0 = time.perf_counter()
    pt = partner_three_controls(y, ctx, strong, CFG["partner_repeats"])
    ps = res["H1_partner_sensitivity"]
    d_p = float(np.max(np.abs(pt["auc_partner"] - np.array(ps["auc_partner_removed_per_repeat"]))))
    d_r = float(np.max(np.abs(pt["auc_random_frozen_control"] - np.array(ps["auc_random_removed_per_repeat"]))))
    assert d_p < 1e-6 and d_r < 1e-6, (d_p, d_r)
    aucp = np.array(ps["auc_partner_removed_per_repeat"])
    aucr = np.array(ps["auc_random_removed_per_repeat"])
    aucc = pt["auc_classmatched"]
    npn = ps.get("null_partner_removed")
    m0 = npn["mean"] if isinstance(npn, dict) else None
    p_partner = ps.get("p_partner_removed_upper")
    dr = aucp - aucr
    dc = aucp - aucc

    def spread(v):
        return {"mean": float(v.mean()), "sd": float(v.std(ddof=1)), "min": float(v.min()), "max": float(v.max()),
                "n_negative": int(np.sum(v < 0)), "per_repeat": v}

    S1 = {"label": "S1 class-matched random-removal control (descriptive; Amendment A1)",
          "reproduction_max_abs_diff_partner": d_p, "reproduction_max_abs_diff_random": d_r,
          "classmatched_shortfall_total": pt["classmatched_shortfall_total"],
          "partner_set_positive_fraction_mean": pt["partner_set_positive_fraction_mean"],
          "auc_partner_removed": spread(aucp), "auc_random_removed_frozen": spread(aucr),
          "auc_classmatched_removed": spread(aucc), "d_partner_minus_random": spread(dr),
          "d_partner_minus_classmatched": spread(dc), "runtime_s": time.perf_counter() - t0}
    r8b = {"m0_partner_null_mean": m0, "p_partner_removed_vs_null": p_partner, "B_partner": Bp,
           "applicable": False}
    if m0 is not None:
        eP, eR, eC = aucp.mean() - m0, aucr.mean() - m0, aucc.mean() - m0
        rho = float(eP / eR) if eR > 0 else None
        rhoC = float(eP / eC) if eC > 0 else None
        cls_f = r8b_one(rho, dr, p_partner)
        cls_c = r8b_one(rhoC, dc, p_partner)
        r8b.update({"e_P": float(eP), "e_R": float(eR), "e_C": float(eC), "rho_frozen_control": rho,
                    "rho_classmatched": rhoC, "n_negative_d_frozen": int(np.sum(dr < 0)),
                    "n_negative_d_classmatched": int(np.sum(dc < 0)),
                    "classification_frozen_control": cls_f, "classification_classmatched_control": cls_c})
        r8b["applicable"] = bool(p1_supported and eR > 0)
        if r8b["applicable"]:
            r8b["R8b_classification"] = cls_f if cls_f == cls_c else "indeterminate (control-dependent)"
        else:
            r8b["R8b_classification"] = "not applicable (P1 not Holm-significant or e_R <= 0); descriptive only"
    else:
        r8b["R8b_classification"] = "not applicable (partner null unavailable)"
    out["S1_classmatched_partner_control"] = S1

    # ---------------- R8(a) ----------------
    def var_entry(fam, nm):
        if fam == "P1":
            i = VNAMES.index(nm)
            nul = null_h1[:, i]
            v = res["H1_pred"]["variants"][nm]
        else:
            i = k_names.index(nm)
            nul = Kall[i, 1:].astype(float)
            v = res["H1_assoc"]["variants"][nm]
        return {"family": fam, "observed": v["observed"], "p_raw": v["p_raw"], "p_minP_adj": v["p_minP_adj"],
                "null_mean": float(nul.mean()), "null_sd": float(nul.std(ddof=1)),
                "standardised_effect": float((v["observed"] - nul.mean()) / nul.std(ddof=1)) if nul.std() > 0 else None}

    nonpub = {nm: var_entry("P1", nm) for nm in ("a0.05_weighted_traininc_4-10", "a0.05_weighted_traininc_11-40")}
    nonpub.update({nm: var_entry("P2", nm) for nm in ("K_a0.01_inc6-10", "K_a0.01_inc11-50")})
    public = {"a0.05_weighted_traininc_41-80": var_entry("P1", "a0.05_weighted_traininc_41-80"),
              "K_a0.01_inc51-100": var_entry("P2", "K_a0.01_inc51-100")}
    any_np = any(v["p_minP_adj"] <= 0.05 for v in nonpub.values())
    any_pb = any(v["p_minP_adj"] <= 0.05 for v in public.values())
    cls_a = ("not confined to the public stratum" if any_np else
             "confined to the public stratum (as far as resolvable)" if any_pb else "not localisable")
    r8a = {"applicable": h1_supported, "non_public_statistics": nonpub, "public_statistics": public,
           "classification_if_applicable": cls_a,
           "R8a_classification": cls_a if h1_supported else
           "not applicable (neither P1 nor P2 Holm-significant); descriptive only"}
    out["R8_operational_classifications"] = {"R8a_public_stratum": r8a, "R8b_partner_dependence": r8b}
    out["H1_supported_R1"] = h1_supported
    out["P1_supported_R1"] = p1_supported

    # ---------------- annotated candidate TSV ----------------
    out_tsv = os.path.join(out_dir, f"candidates_{label_mode}_labels_A1_annotated.tsv")
    with open(out_tsv, "w") as fh:
        fh.write("# Amendment A1 annotation (not part of the original preregistration). EXPLORATORY candidate "
                 "hypotheses; selection-biased; not validated. "
                 f"label_mode={label_mode}; set-level FDR of the stable list (C3, capped) = "
                 f"{fdr_stable if fdr_stable is None else round(fdr_stable, 4)}; "
                 f"H1 Holm-supported = {h1_supported}. Matched backgrounds are label-free means over all universe "
                 "sequences with the same full-data incidence.\n")
        cols = ["junction_aa", "direction", "selection_freq", "n_pos", "n_neg", "incidence", "full_incidence_stratum",
                "fisher_p2_full_descriptive", "perm_fdr_grid_capped", "perm_fdr_grid_capped_monotone",
                "set_level_fdr_stable_list", "length", "matched_mean_length_k", "canonical",
                "matched_canonical_rate_k", "holder_strong_pair_frac", "matched_strong_pair_frac_k",
                "n_universe_seqs_with_k"]
        fh.write("\t".join(cols) + "\n")
        for j, r in enumerate(tsv_rows):
            c = tsv_cols[j]
            gi = int(np.searchsorted(grid, p2_c[j], side="left"))
            fc = float(fdr_cap[gi]) if gi < len(grid) else float("nan")
            fm = float(fdr_mono[gi]) if gi < len(grid) else float("nan")
            k = int(k_u[c])
            vals = [r["junction_aa"], r["direction"], r["selection_freq"], r["n_pos"], r["n_neg"], k, stratum_of(k),
                    f"{p2_c[j]:.4g}", f"{fc:.4g}", f"{fm:.4g}",
                    "NA" if fdr_stable is None else f"{fdr_stable:.4g}", int(data["lens_u"][c]),
                    f"{E_len[k]:.3f}", bool(data["canon"][c]), f"{E_can[k]:.4f}", f"{sf_u[c]:.4g}",
                    f"{E_sf[k]:.4g}", int(cnt_k[k])]
            fh.write("\t".join(str(v) for v in vals) + "\n")
    out["annotated_candidate_tsv"] = out_tsv

    # ---------------- top-level summary ----------------
    out["summary"] = {
        "integrity_complete": integ["complete"],
        "primary_family_R1_R2": out["C2_mc_intervals"]["primary_family_R1_R2"],
        "P3_corrected_mc_ci95": c2_p3["p_two_sided_mc_ci95"],
        "FDR_stable_set_capped": fdr_stable, "n_stable": tot_o,
        "C1_all_sf_obs_vs_matched": [a_all["holder_strong_pair_frac"]["observed_mean"],
                                     a_all["holder_strong_pair_frac"]["matched_expected_mean"]],
        "R8a": r8a["R8a_classification"], "R8b": r8b["R8b_classification"]}
    out["runtime_s"] = time.perf_counter() - T0
    out_json = os.path.join(out_dir, "amendment_A1_results.json")
    with open(out_json, "w") as fh:
        json.dump(fp.to_py(out), fh, indent=1)
    log(f"wrote {out_json} and {out_tsv} in {out['runtime_s']:.1f}s")
    log("SUMMARY " + json.dumps(fp.to_py(out["summary"]), indent=1))


if __name__ == "__main__":
    main()
