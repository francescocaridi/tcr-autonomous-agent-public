"""D21 step 2: label-free simulation for H6 / P5 (random balanced class vectors only; no real labels).

Each replicate: draw a RANDOM balanced label vector y and carriers from the y == 1 class (or
independently of y for N1), implant the scenario into the real repertoires, recompute the complete
label-free score matrix exactly (incremental engine, validated in c3_feasibility.py) and store it.
P values are computed afterwards by c3_sim_analyze.py (whole-pipeline label permutation of the
stored score vectors, which is exact because the score is label-free).

Usage: c3_simulate.py --tag TAG --seed SEED --reps R --kinds g,l5 --scen ID1,ID2,... [--workers 2]
       [--budget_min 50]   (stops starting new scenarios after the budget; rerun resumes)
Scenario ids: SM1_p{100,50,20}_w{W}; SM3_{G}x{k}_w{W}; SM4_p{100,50}_w{W}; SM0_w{W} (k=4, same
motif); SM2_p{100,50}_w{W} (k=5, per-carrier motif); SM5_m{M}; CC1_m{M}; CC2_m{M}; N1_w{W}
(SM1 shape, 50 carriers drawn independently of y).
"""
import os
import sys
import json
import time
import zlib
import argparse
import multiprocessing as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c3_core as C

WORK = "/workspace/work/statistics/05_cycle3"
BASE = None
IMP = None
KINDS = None


def parse(sid):
    p = sid.split("_")
    typ = p[0]
    d = {}
    for t in p[1:]:
        if t[0] == "p":
            d["ncar"] = int(round(50 * int(t[1:]) / 100))
        elif t[0] == "w":
            d["w"] = int(t[1:])
        elif t[0] == "m":
            d["m"] = int(t[1:])
        elif "x" in t:
            g, k = t.split("x")
            d["G"], d["k"] = int(g), int(k)
    if typ == "N1":
        return {"type": "SM1", "w": d["w"], "ncar": 50, "label_independent": True}
    sc = {"type": typ, "ncar": d.get("ncar", 50)}
    sc.update({k: v for k, v in d.items() if k != "ncar"})
    if typ == "SM0":
        sc["k"] = 4
    if typ == "SM2":
        sc["k"] = 5
    if typ == "SM3":
        sc["ncar"] = sc["G"] * sc["k"]
    return sc


def task(args):
    sid, rep, seed = args
    sc = parse(sid)
    rng = np.random.default_rng(np.random.SeedSequence([seed, zlib.crc32(sid.encode()), rep]))
    y = rng.permutation(np.r_[np.ones(50, dtype=np.int64), np.zeros(50, dtype=np.int64)])
    rem, add, ar, car = IMP.make(sc, y, rng)
    S = BASE.apply(rem, add, ar)
    M = np.column_stack([S[kd] for kd in KINDS])
    return sid, rep, y.astype(np.int8), M, len(add), len(car), int(np.sum(y[car]))


def main():
    global BASE, IMP, KINDS
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--reps", type=int, required=True)
    ap.add_argument("--kinds", default="g,l5")
    ap.add_argument("--scen", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--budget_min", type=float, default=50.0)
    a = ap.parse_args()
    KINDS = tuple(a.kinds.split(","))
    scen = a.scen.split(",")
    for s in scen:
        parse(s)
    ck = os.path.join(WORK, f"sim_{a.tag}.npz")
    store = {"sid": [], "rep": [], "Y": [], "S": [], "n_add": [], "n_car": [], "car_in_pos": []}
    meta = {"tag": a.tag, "seed": a.seed, "reps": a.reps, "kinds": KINDS, "aggs": C.AGGS,
            "scenarios": scen, "scenario_specs": {s: parse(s) for s in scen}, "runs": []}
    S0 = None
    if os.path.exists(ck):
        z = np.load(ck, allow_pickle=False)
        for k in store:
            store[k] = list(z[k])
        S0 = z["S0"]
        meta = json.loads(str(z["meta"]))
        meta["scenarios"] = sorted(set(meta["scenarios"]) | set(scen), key=lambda s: (s not in scen, s))
        meta["scenario_specs"].update({s: parse(s) for s in scen})
        assert tuple(meta["kinds"]) == KINDS and meta["seed"] == a.seed and meta["reps"] == a.reps
    done = set(str(s) for s in store["sid"])
    t0 = time.perf_counter()
    rep_ids, fnames, reps = C.load_repertoires()
    BASE = C.Base(reps, kinds=KINDS)
    del reps
    IMP = C.Implanter(BASE)
    b0 = BASE.base_scores()
    S0n = np.column_stack([b0[kd] for kd in KINDS])
    if S0 is not None:
        assert np.allclose(S0, S0n, rtol=0, atol=1e-12)
    S0 = S0n
    C.log(f"base ready in {time.perf_counter() - t0:.1f}s, rss {C.maxrss_mb():.0f} MB")
    run = {"start": time.strftime("%Y-%m-%d %H:%M:%S"), "completed": [], "per_scenario_s": {}}
    ctx = mp.get_context("fork")
    with ctx.Pool(a.workers) as pool:
        for sid in scen:
            if sid in done:
                continue
            if (time.perf_counter() - t0) / 60 > a.budget_min:
                C.log("budget reached; stopping before " + sid)
                break
            ts = time.perf_counter()
            res = pool.map(task, [(sid, r, a.seed) for r in range(a.reps)], chunksize=1)
            for sid_, r, y, M, na, nc, cp in res:
                store["sid"].append(sid_)
                store["rep"].append(r)
                store["Y"].append(y)
                store["S"].append(M)
                store["n_add"].append(na)
                store["n_car"].append(nc)
                store["car_in_pos"].append(cp)
            run["completed"].append(sid)
            run["per_scenario_s"][sid] = time.perf_counter() - ts
            meta_out = dict(meta)
            meta_out["runs"] = meta["runs"] + [run]
            tmp = ck + ".tmp.npz"
            np.savez(tmp, sid=np.array(store["sid"]), rep=np.array(store["rep"]),
                     Y=np.array(store["Y"]), S=np.array(store["S"]), n_add=np.array(store["n_add"]),
                     n_car=np.array(store["n_car"]), car_in_pos=np.array(store["car_in_pos"]),
                     S0=S0, meta=json.dumps(C.to_py(meta_out)))
            os.replace(tmp, ck)
            C.log(f"{sid}: {a.reps} reps in {run['per_scenario_s'][sid]:.1f}s")
    C.log(f"finished; total {time.perf_counter() - t0:.1f}s; rss {C.maxrss_mb():.0f} MB")


if __name__ == "__main__":
    main()
