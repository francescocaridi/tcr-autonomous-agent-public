"""D26 steps 3-4: label-free simulation for H7 / P6 (random balanced or label-free pseudo-labels only).

Part A (fixed real-data structure, no implant): N0 (2000 random balanced label vectors) and CC-POP
  (pseudo-labels aligned with the label-free latent rare-sharing structure, sized to P3-type
  T = 0.034 and 0.068), tested against a fixed permutation set (B = 4999, seed 20261430).
Part B (implant scenarios): per replicate a fresh random balanced y, carriers from y == 1, exact
  incremental reconstruction of the label-free family structure (validated against full rebuild),
  B = 499 permutations (fixed set, seed 20261420), single-step minP over (ball1, red8).
Checkpointed after every scenario; rerun resumes.  Primary aggregation = odd (signed tail
asymmetry); 'even' (symmetric tail) is a logged non-primary variant.
"""
import os
import sys
import json
import time
import argparse
import multiprocessing as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h7_core as H

WORK = "/workspace/work/statistics/08_cycle4"
OUTA = os.path.join(WORK, "sim_partA.json")
OUTB = os.path.join(WORK, "sim_partB.json")
SIM_SEED = 20261440
PI_SEED = 20261420
PIN0_SEED = 20261430
N0_SEED = 20261450
POP_SEED = 20261460
BASE = CACHE = IMP = None


def p_from_null(Tobs, Tnull):
    """Single-step minP p of each observed row against a fixed null set (rows of Tnull)."""
    out = []
    for i in range(Tobs["ball1"].shape[0]):
        d = {c: np.r_[Tobs[c][i], Tnull[c]] for c in H.COMPS}
        p, pc = H.pvals_minp(d)
        out.append([p] + list(pc))
    return np.array(out)


def cc_pop_labels(R, target, nrep, seed, K=10):
    """Balanced pseudo-labels aligned with the leading label-free structure of the P3-type kernel."""
    rng = np.random.default_rng(seed)
    J = np.eye(100) - 1.0 / 100
    lam, V = np.linalg.eigh(J @ R @ J)
    idx = np.argsort(lam)[::-1][:K]
    lam, V = np.clip(lam[idx], 0, None), V[:, idx]
    sig = np.r_[0.0, np.logspace(-2, 1.5, 80)]
    Ys, Ts, tries = [], [], 0
    while len(Ys) < nrep and tries < 50 * nrep:
        tries += 1
        z = V @ (rng.standard_normal(K) * np.sqrt(lam))
        z = (z - z.mean()) / z.std()
        e = rng.standard_normal(100)
        cand = []
        for s in sig:
            v = z + s * e
            y = np.zeros(100, dtype=np.int64)
            y[np.argsort(v)[50:]] = 1
            cand.append(y)
        cand = np.array(cand)
        T = H.p3_T(R, cand)
        j = int(np.argmin(np.abs(T - target)))
        if abs(T[j] - target) <= 0.002:
            Ys.append(cand[j])
            Ts.append(float(T[j]))
    return np.array(Ys), np.array(Ts), tries


def part_a(base):
    t0 = time.perf_counter()
    R = H.p3_kernel(base)
    PiN0 = H.perm_matrix(4999, PIN0_SEED)
    rng = np.random.default_rng(N0_SEED)
    Y0 = np.array([H.rep_labels(rng) for _ in range(2000)])
    Ypop1, Tpop1, tr1 = cc_pop_labels(R, 0.034, 200, POP_SEED)
    Ypop2, Tpop2, tr2 = cc_pop_labels(R, 0.068, 200, POP_SEED + 1)
    allY = np.vstack([PiN0, Y0, Ypop1, Ypop2]) if len(Ypop2) else np.vstack([PiN0, Y0, Ypop1])
    To, Te = {}, {}
    for c in H.COMPS:
        To[c], Te[c] = H.stats_fixed(base.O[c], allY)
    nb = len(PiN0)
    res = {"B_null": 4999, "null_seed": PIN0_SEED, "n0_seed": N0_SEED, "pop_seed": POP_SEED,
           "p3_T_N0": H.p3_T(R, Y0).tolist()}
    sl = {"N0": slice(nb, nb + 2000), "CCPOP_x1": slice(nb + 2000, nb + 2000 + len(Ypop1)),
          "CCPOP_x2": slice(nb + 2000 + len(Ypop1), nb + 2000 + len(Ypop1) + len(Ypop2))}
    for agg, T in (("odd", To), ("even", Te)):
        Tnull = {c: T[c][:nb] for c in H.COMPS}
        for k, s in sl.items():
            P = p_from_null({c: T[c][s] for c in H.COMPS}, Tnull)
            res[f"{k}_{agg}"] = {"P": P[:, 0].tolist(), "p_ball1": P[:, 1].tolist(), "p_red8": P[:, 2].tolist(),
                                 "T_ball1": T["ball1"][s].tolist(), "T_red8": T["red8"][s].tolist()}
        res[f"null_{agg}_sd"] = {c: float(Tnull[c].std()) for c in H.COMPS}
    res["CCPOP_x1_p3T"] = Tpop1.tolist()
    res["CCPOP_x2_p3T"] = Tpop2.tolist()
    res["CCPOP_tries"] = [tr1, tr2]
    res["CCPOP_n"] = [len(Ypop1), len(Ypop2)]
    res["CCPOP_mean_pairwise_label_agreement_x1"] = float(np.mean(np.abs((2 * Ypop1 - 1) @ (2 * Ypop1 - 1).T) / 100)) if len(Ypop1) else None
    res["runtime_s"] = time.perf_counter() - t0
    return res


def task(args):
    sid, rep, sc = args
    rng = H.rep_rng(SIM_SEED, sid, rep)
    y = H.rep_labels(rng)
    rem, add = IMP.make(sc, y, rng)
    upd = BASE.update(rem, add)
    T = CACHE.replicate(upd, y)
    out = {"rep": rep, "n_added": len(add[0]), "n_carriers_rows": int(len(set(add[1].tolist())))}
    for j, agg in enumerate(("odd", "even")):
        d = {c: T[c][j] for c in H.COMPS}
        p, pc = H.pvals_minp(d)
        out[f"P_{agg}"] = p
        out[f"pc_{agg}"] = pc.tolist()
        out[f"zT_{agg}"] = [float((d[c][0] - d[c][1:].mean()) / d[c][1:].std()) for c in H.COMPS]
    return sid, out


def main():
    global BASE, CACHE, IMP
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=60)
    ap.add_argument("--scen", default="")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--budget_min", type=float, default=30.0)
    ap.add_argument("--skip_a", action="store_true")
    ap.add_argument("--cc3_m", type=int, default=288)
    a = ap.parse_args()
    t0 = time.perf_counter()
    rep_ids, fnames, reps = H.load_repertoires()
    BASE = H.H7Base(reps)
    del reps
    H.log(f"base ready {time.perf_counter() - t0:.1f}s rss {H.maxrss_mb():.0f} MB")
    if not a.skip_a and not os.path.exists(OUTA):
        resA = part_a(BASE)
        with open(OUTA, "w") as fh:
            json.dump(H.to_py(resA), fh)
        for k in ("N0", "CCPOP_x1", "CCPOP_x2"):
            P = np.array(resA[f"{k}_odd"]["P"])
            H.log(f"{k}: n={len(P)} rej05={np.mean(P <= 0.05):.4f} rej0083={np.mean(P <= 0.0083):.4f}")
    Pi = H.perm_matrix(499, PI_SEED)
    CACHE = H.Cache(BASE, Pi)
    IMP = H.Implanter7(BASE)
    store = json.load(open(OUTB)) if os.path.exists(OUTB) else {"meta": {"sim_seed": SIM_SEED, "pi_seed": PI_SEED,
                                                                        "B": 499, "reps": a.reps, "runs": []},
                                                               "scen": {}}
    scen = [s for s in a.scen.split(",") if s]
    ctx = mp.get_context("fork")
    with ctx.Pool(a.workers) as pool:
        for sid in scen:
            if sid in store["scen"] and store["scen"][sid].get("complete"):
                continue
            if (time.perf_counter() - t0) / 60 > a.budget_min:
                H.log(f"budget reached before {sid}")
                break
            sc = dict(H.SCEN[sid])
            if sc["type"] == "CC3":
                sc["m"] = a.cc3_m
            ts = time.perf_counter()
            res = pool.map(task, [(sid, r, sc) for r in range(a.reps)], chunksize=1)
            reps_out = sorted([o for _, o in res], key=lambda o: o["rep"])
            store["scen"][sid] = {"spec": sc, "complete": True, "reps": reps_out,
                                  "runtime_s": time.perf_counter() - ts}
            with open(OUTB + ".tmp", "w") as fh:
                json.dump(H.to_py(store), fh)
            os.replace(OUTB + ".tmp", OUTB)
            P = np.array([o["P_odd"] for o in reps_out])
            Pe = np.array([o["P_even"] for o in reps_out])
            H.log(f"{sid}: {time.perf_counter() - ts:.0f}s power05={np.mean(P <= 0.05):.3f} "
                  f"power0083={np.mean(P <= 0.0083):.3f} even05={np.mean(Pe <= 0.05):.3f} "
                  f"mean_added={np.mean([o['n_added'] for o in reps_out]):.0f}")
    H.log(f"finished {time.perf_counter() - t0:.0f}s peak rss {H.maxrss_mb():.0f} MB")


if __name__ == "__main__":
    main()
