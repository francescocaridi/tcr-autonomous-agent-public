"""D27 Task A provenance spot-check (label-free; NOT a gate input; declared descriptive/provenance only).

Recomputes, IN MEMORY, a small subset of the stored D26 simulation values with the CURRENT inherited code
(h7_core.py, h7_simulate.py functions imported, nothing inherited is executed as a script and no inherited
file is written):
  Part A: first 40 N0 vectors and first 10 CC-POP x1 / x2 pseudo-label vectors (same seeds; same fixed
          null set B = 4999), plus the null SDs.
  Part B: replicates 0 and 1 of each of the 14 scenarios (same seeds; CC3 m = 288; B = 499).
Writes ONLY: /workspace/work/statistics/08_cycle4_d27/d27_repro_check.json (refuses to overwrite).
"""
import os
import sys
import json
import time
import numpy as np

W4 = "/workspace/work/statistics/08_cycle4"
OUT = "/workspace/work/statistics/08_cycle4_d27/d27_repro_check.json"
sys.path.insert(0, W4)
import h7_core as H  # noqa: E402
import h7_simulate as S  # noqa: E402  (import only; main() not called; OUTA/OUTB never written here)


def maxdiff(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b))) if a.size else 0.0


def main():
    if os.path.exists(OUT):
        sys.exit("ABORT: output exists")
    t0 = time.perf_counter()
    A = json.load(open(os.path.join(W4, "sim_partA.json")))
    Bj = json.load(open(os.path.join(W4, "sim_partB.json")))
    rep_ids, fnames, reps = H.load_repertoires()
    base = H.H7Base(reps)
    del reps
    res = {"real_labels_read": False, "base_build_s": time.perf_counter() - t0,
           "F_ball1": int(len(base.colB)), "F_red8": int(len(base.colR))}
    H.log(f"base {res['base_build_s']:.1f}s F {res['F_ball1']} {res['F_red8']}")
    # ---------------- Part A subset ----------------
    ta = time.perf_counter()
    R = H.p3_kernel(base)
    PiN0 = H.perm_matrix(4999, S.PIN0_SEED)
    rng = np.random.default_rng(S.N0_SEED)
    Y0 = np.array([H.rep_labels(rng) for _ in range(2000)])
    Yp1, Tp1, _ = S.cc_pop_labels(R, 0.034, 10, S.POP_SEED)
    Yp2, Tp2, _ = S.cc_pop_labels(R, 0.068, 10, S.POP_SEED + 1)
    allY = np.vstack([PiN0, Y0[:40], Yp1, Yp2])
    To = {}
    for c in H.COMPS:
        To[c], _ = H.stats_fixed(base.O[c], allY)
    nb = len(PiN0)
    Tnull = {c: To[c][:nb] for c in H.COMPS}
    pa = {"p3T_N0_first40_maxdiff": maxdiff(H.p3_T(R, Y0[:40]), A["p3_T_N0"][:40]),
          "CCPOP_x1_p3T_first10_maxdiff": maxdiff(Tp1, A["CCPOP_x1_p3T"][:10]),
          "CCPOP_x2_p3T_first10_maxdiff": maxdiff(Tp2, A["CCPOP_x2_p3T"][:10]),
          "null_odd_sd": {c: [float(Tnull[c].std()), A["null_odd_sd"][c]] for c in H.COMPS}}
    for k, sl, n in (("N0", slice(nb, nb + 40), 40), ("CCPOP_x1", slice(nb + 40, nb + 50), 10),
                     ("CCPOP_x2", slice(nb + 50, nb + 60), 10)):
        P = S.p_from_null({c: To[c][sl] for c in H.COMPS}, Tnull)
        st = A[f"{k}_odd"]
        pa[k] = {"n_checked": n, "P_maxdiff": maxdiff(P[:, 0], st["P"][:n]),
                 "p_ball1_maxdiff": maxdiff(P[:, 1], st["p_ball1"][:n]), "p_red8_maxdiff": maxdiff(P[:, 2], st["p_red8"][:n]),
                 "T_ball1_maxreldiff": maxdiff(To["ball1"][sl], st["T_ball1"][:n]) / max(1.0, float(np.max(np.abs(st["T_ball1"][:n])))),
                 "T_red8_maxreldiff": maxdiff(To["red8"][sl], st["T_red8"][:n]) / max(1.0, float(np.max(np.abs(st["T_red8"][:n]))))}
    pa["runtime_s"] = time.perf_counter() - ta
    res["partA"] = pa
    H.log(f"partA {json.dumps(pa)}")
    # ---------------- Part B subset ----------------
    tb = time.perf_counter()
    S.BASE = base
    S.CACHE = H.Cache(base, H.perm_matrix(499, S.PI_SEED))
    S.IMP = H.Implanter7(base)
    pb = {}
    for sid in H.SCEN:
        sc = dict(H.SCEN[sid])
        if sc["type"] == "CC3":
            sc["m"] = 288
        for rep in (0, 1):
            _, o = S.task((sid, rep, sc))
            st = Bj["scen"][sid]["reps"][rep]
            assert st["rep"] == rep
            d = {"n_added_equal": o["n_added"] == st["n_added"],
                 "P_odd": [o["P_odd"], st["P_odd"]], "P_even": [o["P_even"], st["P_even"]],
                 "pc_odd_maxdiff": maxdiff(o["pc_odd"], st["pc_odd"]), "pc_even_maxdiff": maxdiff(o["pc_even"], st["pc_even"]),
                 "zT_odd_maxdiff": maxdiff(o["zT_odd"], st["zT_odd"]), "zT_even_maxdiff": maxdiff(o["zT_even"], st["zT_even"])}
            d["exact_P_match"] = bool(o["P_odd"] == st["P_odd"] and o["P_even"] == st["P_even"]
                                      and d["pc_odd_maxdiff"] == 0 and d["pc_even_maxdiff"] == 0)
            pb[f"{sid}/rep{rep}"] = d
            H.log(f"{sid} rep{rep}: {d}")
    res["partB"] = pb
    res["partB_runtime_s"] = time.perf_counter() - tb
    res["summary"] = {"partB_all_n_added_equal": all(v["n_added_equal"] for v in pb.values()),
                      "partB_all_exact_P_match": all(v["exact_P_match"] for v in pb.values()),
                      "partB_max_zT_odd_diff": max(v["zT_odd_maxdiff"] for v in pb.values()),
                      "partA_all_P_exact": all(pa[k]["P_maxdiff"] == 0 for k in ("N0", "CCPOP_x1", "CCPOP_x2"))}
    res["total_s"] = time.perf_counter() - t0
    res["peak_rss_mb"] = H.maxrss_mb()
    with open(OUT, "w") as fh:
        json.dump(H.to_py(res), fh, indent=1)
    H.log(f"summary {res['summary']} total {res['total_s']:.0f}s rss {res['peak_rss_mb']:.0f} MB")


if __name__ == "__main__":
    main()
