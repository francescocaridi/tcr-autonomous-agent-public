"""D27 Task A provenance spot-check for A1 (frozen Cycle 3 P5 on the H7 implant replicates). Label-free.
NOT a gate input. Recomputes IN MEMORY replicate 0 of three A1 scenarios with the current inherited
a1_frozen_p5.py functions (setup/task imported; main() not called; a1_results.json never written).
Writes ONLY /workspace/work/statistics/08_cycle4_d27/d27_repro_check_a1.json (refuses to overwrite).
"""
import os
import sys
import gc
import json
import time
import numpy as np

W4 = "/workspace/work/statistics/08_cycle4"
OUT = "/workspace/work/statistics/08_cycle4_d27/d27_repro_check_a1.json"
sys.path.insert(0, W4)
import h7_core as H  # noqa: E402
import a1_frozen_p5 as A1  # noqa: E402


def main():
    if os.path.exists(OUT):
        sys.exit("ABORT: output exists")
    t0 = time.perf_counter()
    st = json.load(open(os.path.join(W4, "a1_results.json")))
    rep_ids, fnames, reps = H.load_repertoires()
    A1.setup(reps)
    del reps
    gc.collect()
    res = {"real_labels_read": False, "setup_s": time.perf_counter() - t0, "checks": {}}
    for sid, rep in (("SMF1_p50_w10", 0), ("SMF2_5x10_w100", 0), ("CC3_len", 0)):
        sc = dict(H.SCEN[sid])
        if sc["type"] == "CC3":
            sc["m"] = 288
        _, o = A1.task((sid, rep, sc))
        s = st["scen"][sid]["reps"][rep]
        d = {"P5": [o["P5"], s["P5"]], "n_added": [o["n_added"], s["n_added"]],
             "comp_adj_p_maxdiff": float(np.max(np.abs(np.asarray(o["comp_adj_p"]) - np.asarray(s["comp_adj_p"]))))}
        d["exact"] = bool(o["P5"] == s["P5"] and o["n_added"] == s["n_added"] and d["comp_adj_p_maxdiff"] == 0)
        res["checks"][f"{sid}/rep{rep}"] = d
        H.log(f"{sid} rep{rep}: {d}")
    res["all_exact"] = all(v["exact"] for v in res["checks"].values())
    res["total_s"] = time.perf_counter() - t0
    res["peak_rss_mb"] = H.maxrss_mb()
    with open(OUT, "w") as fh:
        json.dump(H.to_py(res), fh, indent=1)
    H.log(f"all_exact {res['all_exact']} total {res['total_s']:.0f}s rss {res['peak_rss_mb']:.0f} MB")


if __name__ == "__main__":
    main()
