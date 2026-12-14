"""D27 Task A: recover and validate D26's label-free state (read-only on inherited files).

No labels are read. Inherited files are opened read-only; outputs go to a NEW file:
  /workspace/work/statistics/08_cycle4_d27/d27_audit.json
Checks: SHA-256 + mtimes of inherited code/outputs; completeness flags; replicate counts and indices;
B values and seeds; NaN/inf; P values on the k/(B+1) grid within [1/(B+1), 1]; scenario specs vs SCEN;
CC3 m actually used; frozen Cycle 3 c3_core.py hash vs freeze_manifest_cycle3.json.
"""
import os
import sys
import json
import math
import time
import hashlib

W4 = "/workspace/work/statistics/08_cycle4"
R4 = "/workspace/results/statistics/08_cycle4_design"
W3 = "/workspace/work/statistics/05_cycle3"
R3 = "/workspace/results/statistics/05_cycle3_design"
OUT = "/workspace/work/statistics/08_cycle4_d27/d27_audit.json"
sys.path.insert(0, W4)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def finite_all(x):
    if isinstance(x, dict):
        return all(finite_all(v) for v in x.values())
    if isinstance(x, list):
        return all(finite_all(v) for v in x)
    if isinstance(x, float):
        return math.isfinite(x)
    if x is None:
        return False  # to_py writes non-finite floats as None
    return True


def grid_check(P, B):
    """P must be k/(B+1), k integer in [1, B+1]."""
    bad = 0
    for p in P:
        k = p * (B + 1)
        if not (abs(k - round(k)) < 1e-6 and 1 <= round(k) <= B + 1):
            bad += 1
    return {"n": len(P), "n_off_grid_or_out_of_range": bad, "min": min(P), "max": max(P)}


def main():
    if os.path.exists(OUT):
        sys.exit("ABORT: output exists")
    res = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "real_labels_read": False}
    files = [os.path.join(W4, f) for f in sorted(os.listdir(W4))] + [os.path.join(R4, "feasibility_h7.json")]
    res["inherited_files"] = {p: {"sha256": sha(p), "bytes": os.path.getsize(p),
                                  "mtime": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(os.path.getmtime(p)))}
                              for p in files}
    # frozen Cycle 3 modules imported by h7_core / a1
    man3 = json.load(open(os.path.join(R3, "freeze_manifest_cycle3.json")))
    c3 = os.path.join(W3, "c3_core.py")
    res["c3_core"] = {"sha256": sha(c3), "manifest_cycle3_sha256": man3["files"][c3]}
    res["c3_core"]["matches_cycle3_manifest"] = res["c3_core"]["sha256"] == res["c3_core"]["manifest_cycle3_sha256"]

    import h7_core as H  # label-free module; import only (no execution of simulation)

    # ---------------- Part A ----------------
    A = json.load(open(os.path.join(W4, "sim_partA.json")))
    a = {"keys": sorted(A.keys()), "B_null": A["B_null"], "null_seed": A["null_seed"], "n0_seed": A["n0_seed"],
         "pop_seed": A["pop_seed"], "CCPOP_n": A["CCPOP_n"], "CCPOP_tries": A["CCPOP_tries"],
         "runtime_s": A["runtime_s"], "all_finite": finite_all(A)}
    for k in ("N0", "CCPOP_x1", "CCPOP_x2"):
        for agg in ("odd", "even"):
            d = A[f"{k}_{agg}"]
            a[f"{k}_{agg}"] = {"P": grid_check(d["P"], A["B_null"]), "p_ball1": grid_check(d["p_ball1"], A["B_null"]),
                               "p_red8": grid_check(d["p_red8"], A["B_null"]), "n_T": len(d["T_ball1"])}
    for k in ("CCPOP_x1_p3T", "CCPOP_x2_p3T"):
        t = A[k]
        a[k] = {"n": len(t), "min": min(t), "max": max(t), "mean": sum(t) / len(t)}
    a["p3_T_N0_n"] = len(A["p3_T_N0"])
    a["CCPOP_mean_pairwise_label_agreement_x1"] = A.get("CCPOP_mean_pairwise_label_agreement_x1")
    res["partA"] = a

    # ---------------- Part B ----------------
    Bj = json.load(open(os.path.join(W4, "sim_partB.json")))
    b = {"meta": Bj["meta"], "n_scen": len(Bj["scen"]), "all_finite": finite_all(Bj["scen"]), "scen": {}}
    Bb = Bj["meta"]["B"]
    for sid, d in Bj["scen"].items():
        reps = d["reps"]
        ref = dict(H.SCEN[sid])
        spec_ok = all(d["spec"].get(k) == v for k, v in ref.items() if v is not None)
        e = {"complete": d["complete"], "n_reps": len(reps), "rep_indices_ok": [o["rep"] for o in reps] == list(range(len(reps))),
             "spec": d["spec"], "spec_matches_SCEN_nonnull": spec_ok, "runtime_s": d.get("runtime_s"),
             "mean_n_added": sum(o["n_added"] for o in reps) / len(reps),
             "min_n_added": min(o["n_added"] for o in reps), "max_n_added": max(o["n_added"] for o in reps),
             "carriers_rows_min": min(o["n_carriers_rows"] for o in reps),
             "carriers_rows_max": max(o["n_carriers_rows"] for o in reps)}
        for agg in ("odd", "even"):
            e[f"P_{agg}"] = grid_check([o[f"P_{agg}"] for o in reps], Bb)
            e[f"pc_{agg}"] = grid_check([x for o in reps for x in o[f"pc_{agg}"]], Bb)
        b["scen"][sid] = e
    b["scen_missing_vs_SCEN"] = sorted(set(H.SCEN) - set(Bj["scen"]))
    res["partB"] = b

    # ---------------- A1 ----------------
    A1 = json.load(open(os.path.join(W4, "a1_results.json")))
    c = {"meta": A1["meta"], "validation": A1.get("validation_incremental_vs_full"), "n_scen": len(A1["scen"]),
         "all_finite": finite_all(A1["scen"]), "scen": {}}
    for sid, d in A1["scen"].items():
        reps = d["reps"]
        ref = dict(H.SCEN[sid])
        spec_ok = all(d["spec"].get(k) == v for k, v in ref.items() if v is not None)
        bad_adj = sum(1 for o in reps for x in o["comp_adj_p"] if not (0 < x <= 1))
        e = {"n_field": d["n"], "n_reps": len(reps), "rep_indices_ok": [o["rep"] for o in reps] == list(range(len(reps))),
             "spec": d["spec"], "spec_matches_SCEN_nonnull": spec_ok, "runtime_s": d.get("runtime_s"),
             "P5": grid_check([o["P5"] for o in reps], A1["meta"]["B"]), "comp_adj_p_out_of_range": bad_adj,
             "mean_n_added": sum(o["n_added"] for o in reps) / len(reps)}
        # same implant replicates as H7: n_added must equal Part B n_added for the same rep index
        if sid in Bj["scen"]:
            nb = {o["rep"]: o["n_added"] for o in Bj["scen"][sid]["reps"]}
            e["n_added_equal_to_partB_same_rep"] = all(nb.get(o["rep"]) == o["n_added"] for o in reps)
        c["scen"][sid] = e
    c["scen_not_computed"] = sorted(set(Bj["scen"]) - set(A1["scen"]))
    res["A1"] = c

    # ---------------- timeline ----------------
    mt = {os.path.basename(p): v["mtime"] for p, v in res["inherited_files"].items()}
    res["timeline_sorted"] = sorted(mt.items(), key=lambda kv: kv[1])
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    # console summary
    print("c3_core matches Cycle 3 manifest:", res["c3_core"]["matches_cycle3_manifest"])
    print("Part A:", {k: a[k] for k in ("B_null", "null_seed", "n0_seed", "pop_seed", "CCPOP_n", "CCPOP_tries", "all_finite")})
    for k in ("N0", "CCPOP_x1", "CCPOP_x2"):
        print(" ", k, a[f"{k}_odd"]["P"], a[f"{k}_even"]["P"]["n_off_grid_or_out_of_range"])
    print("  p3T x1", a["CCPOP_x1_p3T"], "x2", a["CCPOP_x2_p3T"])
    print("Part B meta:", b["meta"], "finite", b["all_finite"], "missing", b["scen_missing_vs_SCEN"])
    for sid, e in b["scen"].items():
        print(f"  {sid:18s} complete={e['complete']} n={e['n_reps']} idx={e['rep_indices_ok']} spec={e['spec']} ok={e['spec_matches_SCEN_nonnull']} "
              f"offgrid odd={e['P_odd']['n_off_grid_or_out_of_range']} pc={e['pc_odd']['n_off_grid_or_out_of_range']} "
              f"even={e['P_even']['n_off_grid_or_out_of_range']} added={e['mean_n_added']:.0f} [{e['min_n_added']},{e['max_n_added']}] "
              f"car={e['carriers_rows_min']}-{e['carriers_rows_max']} rt={e['runtime_s']:.0f}")
    print("A1 meta:", c["meta"], "validation", c["validation"], "finite", c["all_finite"])
    for sid, e in c["scen"].items():
        print(f"  {sid:18s} n={e['n_reps']} nfield={e['n_field']} idx={e['rep_indices_ok']} spec={e['spec']} ok={e['spec_matches_SCEN_nonnull']} "
              f"offgrid={e['P5']['n_off_grid_or_out_of_range']} adjbad={e['comp_adj_p_out_of_range']} "
              f"same_added={e.get('n_added_equal_to_partB_same_rep')} rt={e['runtime_s']:.0f}")
    print("A1 not computed:", c["scen_not_computed"])
    for f, t in res["timeline_sorted"]:
        print("  ", t, f, res["inherited_files"][os.path.join(W4, f) if f != "feasibility_h7.json" else os.path.join(R4, f)]["sha256"])


if __name__ == "__main__":
    main()
