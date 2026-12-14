"""D21 step 1: feasibility of the label-free H6 score (no labels; random label vectors only).

- times one complete label-free score computation on the real repertoires (all candidate link
  types and aggregations), reports peak memory;
- checks 64-bit hash exactness (full strings vs Python set; masked keys vs exact byte grouping for
  two length blocks);
- times one simulation replicate (incremental exact update) and validates it against a complete
  recomputation of the modified data.
Outputs: work/statistics/05_cycle3/feasibility_base_scores.npz,
         results/statistics/05_cycle3_design/feasibility.json
"""
import os
import sys
import json
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c3_core as C

WORK = "/workspace/work/statistics/05_cycle3"
RES = "/workspace/results/statistics/05_cycle3_design"
KINDS = ("g", "l5", "l6")
SEED_FEAS = 20261310


def exact_mask_check(base, L):
    sel = np.flatnonzero(base.len == L)
    strs = [base.str[i] for i in sel]
    A = C._encode(strs)
    idx = base.idx["g"]
    bad = 0
    for i in range(L):
        M = A.copy()
        M[:, i] = C.WILD
        V = np.ascontiguousarray(M).view(np.dtype((np.void, L))).ravel()
        _, inv, cnt = np.unique(V, return_inverse=True, return_counts=True)
        exact = cnt[inv.ravel()]
        el = idx.off[sel] + i
        k = idx.keys[el]
        hashed = C.sorted_count(idx.gs, k)
        bad += int(np.count_nonzero(exact != hashed))
    return {"L": L, "n": len(sel), "mismatched_elements": bad}


def main():
    os.makedirs(RES, exist_ok=True)
    out = {"seed_feasibility": SEED_FEAS, "kinds": KINDS}
    t0 = time.perf_counter()
    rep_ids, fnames, reps = C.load_repertoires()
    out["load_s"] = time.perf_counter() - t0
    out["n_unique_per_rep"] = [len(u) for u in reps]
    py_unique = len(set().union(*[set(u) for u in reps]))
    C.log(f"loaded {len(reps)} repertoires in {out['load_s']:.1f}s; global unique {py_unique}")
    t1 = time.perf_counter()
    base = C.Base(reps, kinds=KINDS)
    sc = base.base_scores()
    out["full_score_s"] = time.perf_counter() - t1
    out["timing"] = base.timing
    out["maxrss_mb_after_base"] = C.maxrss_mb()
    C.log(f"full label-free score computation {out['full_score_s']:.1f}s, rss {out['maxrss_mb_after_base']:.0f} MB")
    out["hash_check"] = {"global_unique_python": py_unique, "global_unique_hash": base.n_global_unique,
                         "mask_exact": [exact_mask_check(base, L) for L in (13, 15)]}
    out["n_elements"] = {kd: base.idx[kd].n_el for kd in KINDS}
    desc = {}
    for kd in KINDS:
        ix = base.idx[kd]
        e = ix.elig
        E = (ix.N - ix.O) / (C.NREP - 1)
        desc[kd] = {
            "frac_eligible": float(e.mean()),
            "mean_O": float(ix.O[e].mean()), "frac_O_ge1": float((ix.O[e] >= 1).mean()),
            "frac_O_ge2": float((ix.O[e] >= 2).mean()), "mean_E": float(E[e].mean()),
            "mean_1mexpE": float((1 - np.exp(-E[e])).mean()),
            "score_mean": sc[kd].mean(0), "score_sd": sc[kd].std(0, ddof=1),
            "score_min": sc[kd].min(0), "score_max": sc[kd].max(0),
        }
    out["descriptive"] = desc
    allS = np.column_stack([sc[kd] for kd in KINDS])
    names = [f"{kd}_{a}" for kd in KINDS for a in C.AGGS]
    out["candidate_names"] = names
    out["spearman_between_candidates"] = np.corrcoef(np.argsort(np.argsort(allS, 0), 0).T)
    np.savez(os.path.join(WORK, "feasibility_base_scores.npz"), S=allS, names=np.array(names),
             rep_ids=np.array(rep_ids))
    # --- one simulation replicate (random labels), timed, then validated ---
    t2 = time.perf_counter()
    imp = C.Implanter(base)
    out["implanter_build_s"] = time.perf_counter() - t2
    rng = np.random.default_rng(SEED_FEAS)
    y = C.random_labels(SEED_FEAS + 1)
    t3 = time.perf_counter()
    r1, a1, ar1, _ = imp.make({"type": "SM3", "G": 10, "k": 5, "w": 100}, y, rng)
    r2, a2, ar2, car2 = imp.make({"type": "CC1", "m": 160, "ncar": 25}, 1 - y, rng)
    y3 = (1 - y).copy()
    y3[car2] = 0
    r3, a3, ar3, _ = imp.make({"type": "CC2", "m": 80, "ncar": 10}, y3, rng)
    keep3 = ~np.isin(r3, r2)
    rem = np.r_[r1, r2, r3]
    adds = a1 + a2 + a3
    arep = np.r_[ar1, ar2, ar3]
    assert len(np.unique(rem)) == len(rem), "duplicate removal in validation replicate"
    assert len(set(adds)) == len(adds)
    out["make_s"] = time.perf_counter() - t3
    t4 = time.perf_counter()
    inc_sc = base.apply(rem, adds, arep)
    out["apply_s"] = time.perf_counter() - t4
    Yp = C.perm_labels(y, 999, SEED_FEAS + 2)
    t5 = time.perf_counter()
    res = C.minp_test(np.column_stack([inc_sc[kd] for kd in KINDS]), y, Yp)
    out["minp_B999_s"] = time.perf_counter() - t5
    out["validation_replicate_P_all9"] = res["P"]
    out["validation_replicate_comp_raw_p"] = res["comp_raw_p"]
    out["validation_n_removed"] = len(rem)
    out["validation_n_added"] = len(adds)
    out["validation_cc2_overlap_ok"] = bool(keep3.all())
    C.log(f"replicate: make {out['make_s']:.2f}s apply {out['apply_s']:.2f}s minP {out['minp_B999_s']:.3f}s")
    mreps = C.modified_reps(base, rem, adds, arep)
    del base, imp
    t6 = time.perf_counter()
    base2 = C.Base(mreps, kinds=KINDS)
    full_sc = base2.base_scores()
    out["full_recompute_s"] = time.perf_counter() - t6
    out["validation_max_abs_diff"] = {kd: float(np.max(np.abs(full_sc[kd] - inc_sc[kd]))) for kd in KINDS}
    out["maxrss_mb_end"] = C.maxrss_mb()
    C.log(f"validation max abs diff {out['validation_max_abs_diff']}")
    with open(os.path.join(RES, "feasibility.json"), "w") as fh:
        json.dump(C.to_py(out), fh, indent=1)
    C.log("done")


if __name__ == "__main__":
    main()
