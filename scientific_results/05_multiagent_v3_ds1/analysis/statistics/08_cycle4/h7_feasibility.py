"""D26 step 1: feasibility of H7 (label-free). Timings, universe sizes, one validated replicate.
No real labels are read (random balanced vectors only)."""
import os
import sys
import gc
import json
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h7_core as H

OUT = "/workspace/results/statistics/08_cycle4_design/feasibility_h7.json"
res = {"seed_feas": 20261410}
t0 = time.perf_counter()
rep_ids, fnames, reps = H.load_repertoires()
res["load_s"] = time.perf_counter() - t0
t1 = time.perf_counter()
base = H.H7Base(reps)
res["base_build_s"] = time.perf_counter() - t1
res["base_timing"] = base.timing
res["rss_after_base_mb"] = H.maxrss_mb()
res["n_unique"] = base.n
res["n_masked_key_elements"] = int(base.n_el)
res["n_masked_keys_unique"] = int(len(base.KU))
res["n_red8_classes"] = int(base.n_rc)
res["F_ball1"] = int(len(base.colB))
res["F_red8"] = int(len(base.colR))
for c, nf in (("ball1", base.nB[base.inc >= 2]), ("red8", base.nR)):
    res[f"hist_nf_{c}"] = {f"{a}-{b}": int(np.sum((nf >= a) & (nf <= b)))
                           for a, b in ((1, 1), (2, 4), (5, 9), (10, 19), (20, 49), (50, 79), (80, 95), (96, 100))}
for c in H.COMPS:
    rs = base.O[c].sum(1)
    res[f"rowsum_{c}"] = {"mean": float(rs.mean()), "sd": float(rs.std(ddof=1)), "min": int(rs.min()), "max": int(rs.max())}
ml = np.array([np.mean([len(s) for s in u]) for u in reps])
res["mean_len_per_rep"] = {"mean": float(ml.mean()), "sd": float(ml.std(ddof=1))}
res["CC3_m_for_half_sd_shift"] = int(round(0.5 * ml.std(ddof=1) * 25000))
H.log(json.dumps({k: res[k] for k in ("base_build_s", "F_ball1", "F_red8", "n_unique", "rss_after_base_mb")}))
del reps
gc.collect()
# P3 kernel null check
R = H.p3_kernel(base)
Yr = H.perm_matrix(4999, 20261411)
Tp = H.p3_T(R, Yr)
res["p3_T_null"] = {"mean": float(Tp.mean()), "sd": float(Tp.std(ddof=1)), "q95_abs": float(np.quantile(np.abs(Tp), 0.95)),
                    "frac_abs_ge_0.034": float(np.mean(np.abs(Tp) >= 0.034))}
H.log(f"P3 null: {res['p3_T_null']}")
# statistic timing on fixed base
t1 = time.perf_counter()
To, Te = {}, {}
for c in H.COMPS:
    To[c], Te[c] = H.stats_fixed(base.O[c], Yr[:1000])
res["stats_fixed_1000rows_s"] = time.perf_counter() - t1
res["null_T_odd_sd"] = {c: float(To[c].std()) for c in H.COMPS}
res["null_T_even_mean_sd"] = {c: [float(Te[c].mean()), float(Te[c].std())] for c in H.COMPS}
res["corr_odd_ball_red"] = float(np.corrcoef(To["ball1"], To["red8"])[0, 1])
H.log(f"fixed stats 1000 rows: {res['stats_fixed_1000rows_s']:.1f}s")
# cache
t1 = time.perf_counter()
Pi = H.perm_matrix(499, 20261420)
cache = H.Cache(base, Pi)
res["cache_build_s"] = time.perf_counter() - t1
imp = H.Implanter7(base)
res["pool_sizes"] = {"mid": int(len(imp.mid_pool)), "hub": int(len(imp.hub_pool)), "priv11": int(len(imp.priv11))}
res["rss_after_cache_mb"] = H.maxrss_mb()
# one replicate per scenario type (timing); validate SMF1 replicate against full rebuild
timing = {}
keep = None
for sid in ("SMF1_p50_w100", "SMF2_10x5_w100", "SMF4_p50_w100", "SMF3_p50_F200", "CC1a_m160", "CC1b_m160", "SM1ref_p100_w25"):
    sc = dict(H.SCEN[sid])
    rng = H.rep_rng(20261410, sid, 0)
    y = H.rep_labels(rng)
    ta = time.perf_counter()
    rem, add = imp.make(sc, y, rng)
    tb = time.perf_counter()
    upd = base.update(rem, add)
    tc = time.perf_counter()
    T = cache.replicate(upd, y)
    td = time.perf_counter()
    po, pc = H.pvals_minp({c: T[c][0] for c in H.COMPS})
    timing[sid] = {"implant_s": tb - ta, "update_s": tc - tb, "stat_s": td - tc, "n_added": len(add[0]),
                   "info": upd["info"], "P_odd": po, "comp_p_odd": pc.tolist()}
    H.log(f"{sid}: {timing[sid]}")
    if sid == "SMF1_p50_w100":
        keep = (rem, add, y, {c: (T[c][0][:40].copy(), T[c][1][:40].copy()) for c in H.COMPS})
res["replicate_timing"] = timing
# validation by full rebuild
mreps = H.modified_reps(base, keep[0], keep[1])
y = keep[2]
del base, cache, imp
gc.collect()
t1 = time.perf_counter()
b2 = H.H7Base(mreps)
del mreps
Yall = np.vstack([y[None, :], Pi[:39]])
val = {}
for c in H.COMPS:
    to, te = H.stats_fixed(b2.O[c], Yall)
    val[c] = {"max_abs_diff_odd": float(np.max(np.abs(to - keep[3][c][0]))),
              "max_abs_diff_even": float(np.max(np.abs(te - keep[3][c][1]))),
              "scale_odd": float(np.max(np.abs(to))), "F_full": int(b2.O[c].shape[1])}
res["validation_full_rebuild"] = val
res["validation_s"] = time.perf_counter() - t1
res["peak_rss_mb"] = H.maxrss_mb()
H.log(f"validation: {val}")
with open(OUT, "w") as fh:
    json.dump(H.to_py(res), fh, indent=1)
H.log("done")
