"""D26 step 5 (A1, POST HOC scope calibration, label-free): power of the FROZEN, unchanged Cycle 3 P5
pipeline (c3_core score + single-step minP over g_ind1, g_tail, l5_tail; B = 999) under the Cycle 4
scenarios, using EXACTLY the same implant replicates as the H7 simulation (same seeds, same
random balanced y).  Random labels only.  Does not alter P5 or R3-3.

Scoring after implant uses the frozen, validated Cycle 3 incremental engine (c3_core.Base.apply).
--validate: one replicate is additionally re-scored by full recomputation (c3_core.Base on the
modified repertoires) to confirm that the engine is exact when added strings already exist in other
repertoires (a case not exercised in Cycle 3).
"""
import os
import sys
import gc
import json
import time
import argparse
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h7_core as H
C3 = H.C3

OUT = os.path.join(HERE, "a1_results.json")
SIM_SEED = 20261440          # identical to h7_simulate.py (same implants and labels)
PERM_BASE = 20261340         # Cycle 3 convention: permutation seed 20261340 + replicate index
CB = LB = IMP = OCCKEY = OCCORD = C3IDX = None


def setup(reps):
    global CB, LB, IMP, OCCKEY, OCCORD, C3IDX
    CB = C3.Base(reps, kinds=("g", "l5"))
    LB = H.H7Base(reps, build_index=False)
    IMP = H.Implanter7(LB)
    lens_occ = LB.len[LB.occ_uid]
    o = np.argsort(lens_occ, kind="stable")
    C3IDX = np.empty(len(o), dtype=np.int64)
    C3IDX[o] = np.arange(len(o))
    key = LB.occ_rep * LB.n + LB.occ_uid
    OCCORD = np.argsort(key, kind="stable")
    OCCKEY = key[OCCORD]
    chk = np.random.default_rng(1).choice(len(o), 2000, replace=False)
    assert all(CB.str[C3IDX[k]] == LB.U[LB.occ_uid[k]] and CB.rep[C3IDX[k]] == LB.occ_rep[k] for k in chk)


def to_c3(rem, add):
    key = rem[1] * LB.n + rem[0]
    p = np.searchsorted(OCCKEY, key)
    assert np.all(OCCKEY[p] == key)
    return C3IDX[OCCORD[p]], list(add[0]), np.asarray(add[1], dtype=np.int32)


def p5_matrix(S):
    return np.column_stack([S["g"][:, 0], S["g"][:, 3], S["l5"][:, 3]])


def task(args):
    sid, rep, sc = args
    rng = H.rep_rng(SIM_SEED, sid, rep)
    y = H.rep_labels(rng)
    rem, add = IMP.make(sc, y, rng)
    ro, ad, ar = to_c3(rem, add)
    S = CB.apply(ro, ad, ar)
    M = p5_matrix(S)
    r = C3.minp_test(M, y, C3.perm_labels(y, 999, PERM_BASE + rep))
    return sid, {"rep": rep, "P5": r["P"], "comp_adj_p": r["comp_adj_p"].tolist(), "n_added": len(ad)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--scen", default="")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--budget_min", type=float, default=20.0)
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--cc3_m", type=int, default=288)
    a = ap.parse_args()
    t0 = time.perf_counter()
    rep_ids, fnames, reps = H.load_repertoires()
    setup(reps)
    del reps
    gc.collect()
    H.log(f"setup {time.perf_counter() - t0:.0f}s rss {H.maxrss_mb():.0f} MB")
    store = json.load(open(OUT)) if os.path.exists(OUT) else {"meta": {"sim_seed": SIM_SEED, "perm_base": PERM_BASE,
                                                                      "B": 999, "post_hoc": True}, "scen": {}}
    ctx = mp.get_context("fork")
    with ctx.Pool(a.workers) as pool:
        for sid in [s for s in a.scen.split(",") if s]:
            if sid in store["scen"] and store["scen"][sid].get("n", 0) >= a.reps:
                continue
            if (time.perf_counter() - t0) / 60 > a.budget_min:
                H.log(f"budget reached before {sid}")
                break
            sc = dict(H.SCEN[sid])
            if sc["type"] == "CC3":
                sc["m"] = a.cc3_m
            ts = time.perf_counter()
            res = sorted([o for _, o in pool.map(task, [(sid, r, sc) for r in range(a.reps)], chunksize=1)],
                         key=lambda o: o["rep"])
            store["scen"][sid] = {"spec": sc, "n": len(res), "reps": res, "runtime_s": time.perf_counter() - ts}
            with open(OUT + ".tmp", "w") as fh:
                json.dump(H.to_py(store), fh)
            os.replace(OUT + ".tmp", OUT)
            P = np.array([o["P5"] for o in res])
            H.log(f"A1 {sid}: {time.perf_counter() - ts:.0f}s P5 power05={np.mean(P <= 0.05):.3f} n={len(P)}")
    if a.validate:
        sid = "SMF1_p50_w100"
        sc = dict(H.SCEN[sid])
        rng = H.rep_rng(SIM_SEED, sid, 0)
        y = H.rep_labels(rng)
        rem, add = IMP.make(sc, y, rng)
        ro, ad, ar = to_c3(rem, add)
        Si = p5_matrix(CB.apply(ro, ad, ar))
        mreps = H.modified_reps(LB, rem, add)
        globals()["CB"] = None
        gc.collect()
        CBf = C3.Base(mreps, kinds=("g", "l5"))
        Sf = p5_matrix(CBf.base_scores())
        d = float(np.max(np.abs(Si - Sf)))
        store["validation_incremental_vs_full"] = {"scenario": sid, "rep": 0, "max_abs_diff": d,
                                                   "max_abs_value": float(np.max(np.abs(Sf)))}
        H.log(f"validation max abs diff {d:.3e}")
        with open(OUT + ".tmp", "w") as fh:
            json.dump(H.to_py(store), fh)
        os.replace(OUT + ".tmp", OUT)
    H.log(f"finished {time.perf_counter() - t0:.0f}s peak rss {H.maxrss_mb():.0f} MB")


if __name__ == "__main__":
    main()
