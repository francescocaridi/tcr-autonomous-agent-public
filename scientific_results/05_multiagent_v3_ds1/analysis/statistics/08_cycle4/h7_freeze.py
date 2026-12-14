"""D26 steps 4-7: summarise label-free simulations (H7 and A1), apply the Biology 05 section 4.6 gate
mechanically, and freeze the label-free real-data family occupancy structure (NO labels).
Outputs (results/statistics/08_cycle4_design/):
  power_simulation_cycle4.json, gate_cycle4.json, label_free_structure.npz (+ .sha256 sidecar)
"""
import os
import sys
import json
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h7_core as H
C3 = H.C3

RES = "/workspace/results/statistics/08_cycle4_design"
SIMA = os.path.join(HERE, "sim_partA.json")
SIMB = os.path.join(HERE, "sim_partB.json")
A1 = os.path.join(HERE, "a1_results.json")
ALPHAS = (0.05, 0.0083)
# Biology 05 section 4.4 / 4.6 metadata per scenario: (model, not_class_wide, total_witness_pct)
META = {
    "SMF1_p50_w10": ("SM-F1", True, 0.04), "SMF1_p50_w25": ("SM-F1", True, 0.1),
    "SMF1_p50_w100": ("SM-F1", True, 0.4), "SMF1_p20_w100": ("SM-F1", True, 0.4),
    "SMF2_10x5_w100": ("SM-F2", True, 0.4), "SMF2_5x10_w100": ("SM-F2", True, 0.4),
    "SMF2_5x10_w25": ("SM-F2", True, 0.1), "SMF4_p50_w100": ("SM-F4", True, 0.4),
    "SMF4_p50_w25": ("SM-F4", True, 0.1), "SMF3_p50_F200": ("SM-F3", True, None),
    "SM1ref_p100_w25": ("Ref SM1", False, 0.1), "CC1a_m160": ("CC1(a)", None, None),
    "CC1b_m160": ("CC1(b)", None, None), "CC3_len": ("CC3", None, None),
}


def rate(P, a):
    P = np.asarray(P)
    k = int(np.sum(P <= a))
    return {"k": k, "n": int(len(P)), "rate": k / len(P), "cp95": C3.clopper_pearson(k, len(P))}


def summarise():
    A = json.load(open(SIMA))
    B = json.load(open(SIMB))
    a1 = json.load(open(A1))
    out = {"note": "Random or label-free pseudo-labels only. Primary aggregation = odd (signed tail asymmetry). "
                   "'even' = logged non-primary variant (not selectable).", "fixed_structure": {}, "scenarios": {}}
    for k in ("N0", "CCPOP_x1", "CCPOP_x2"):
        e = {}
        for agg in ("odd", "even"):
            d = A[f"{k}_{agg}"]
            e[agg] = {f"alpha_{a}": rate(d["P"], a) for a in ALPHAS}
            e[agg]["component_rate_0.05"] = {c: float(np.mean(np.asarray(d[f"p_{c}"]) <= 0.05)) for c in H.COMPS}
        if k.startswith("CCPOP"):
            t = np.asarray(A[f"{k}_p3T"])
            e["achieved_p3_T"] = {"mean": float(t.mean()), "min": float(t.min()), "max": float(t.max()), "n": int(len(t))}
        out["fixed_structure"][k] = e
    from scipy.stats import kstest
    out["fixed_structure"]["N0"]["ks_uniform_p_odd"] = float(kstest(A["N0_odd"]["P"], "uniform").pvalue)
    p3 = np.asarray(A["p3_T_N0"])
    out["fixed_structure"]["p3_T_random_label_sd"] = float(p3.std(ddof=1))
    for sid, d in B["scen"].items():
        reps = d["reps"]
        e = {"spec": d["spec"], "complete": d["complete"], "meta": META.get(sid),
             "mean_added_rows_total": float(np.mean([o["n_added"] for o in reps]))}
        for agg in ("odd", "even"):
            P = [o[f"P_{agg}"] for o in reps]
            e[agg] = {f"alpha_{a}": rate(P, a) for a in ALPHAS}
            z = np.array([o[f"zT_{agg}"] for o in reps])
            e[agg]["mean_z_of_T_vs_perm"] = dict(zip(H.COMPS, z.mean(0).tolist()))
            pc = np.array([o[f"pc_{agg}"] for o in reps])
            e[agg]["component_rate_0.05"] = dict(zip(H.COMPS, (pc <= 0.05).mean(0).tolist()))
        if sid in a1["scen"]:
            P5 = [o["P5"] for o in a1["scen"][sid]["reps"]]
            e["A1_frozen_P5"] = {f"alpha_{a}": rate(P5, a) for a in ALPHAS}
            e["A1_frozen_P5"]["n_reps"] = len(P5)
        out["scenarios"][sid] = e
    out["A1_validation"] = a1.get("validation_incremental_vs_full")
    out["A1_meta"] = a1["meta"]
    return out


def gate(S):
    g = {"source": "Biology 05 section 4.6, applied mechanically to the primary (odd) design"}
    g["G0"] = {"holds": True, "basis": ("Coordinator states delegation ceiling extended to 32 with D27 (pre-execution "
                                         "review), D28 (execution) and D29 (post-results review) reserved; real-label "
                                         "run cost about 1 min wall clock")}
    n0 = S["fixed_structure"]["N0"]["odd"]["alpha_0.05"]
    g["G1"] = {"N0": n0, "holds": bool(n0["cp95"][0] <= 0.05 <= n0["cp95"][1])}
    q = []
    for sid, e in S["scenarios"].items():
        m = e["meta"]
        if m is None or m[0] not in ("SM-F1", "SM-F2", "SM-F4"):
            continue
        h7 = e["odd"]["alpha_0.05"]["rate"]
        p5 = e.get("A1_frozen_P5", {}).get("alpha_0.05", {}).get("rate")
        ok = bool(h7 >= 0.8 and m[1] and m[2] is not None and m[2] <= 0.4 and p5 is not None and p5 <= 0.5)
        q.append({"scenario": sid, "H7_power_0.05": h7, "not_class_wide": m[1], "witness_pct": m[2],
                  "A1_P5_power_0.05": p5, "qualifies": ok})
    g["G2"] = {"candidates": q, "holds": any(x["qualifies"] for x in q)}
    spec = {}
    for nm, key in (("CCPOP_x1", None), ("CC1a_m160", "s"), ("CC1b_m160", "s"), ("CC3_len", "s")):
        r = (S["fixed_structure"][nm]["odd"]["alpha_0.05"] if key is None else S["scenarios"][nm]["odd"]["alpha_0.05"])
        spec[nm] = {"rate": r["rate"], "k": r["k"], "n": r["n"], "cp95": r["cp95"],
                    "status": "NO-GO" if r["rate"] >= 0.5 else ("GO_with_qualifier" if r["rate"] >= 0.2 else "GO")}
    g["G3"] = {"controls": spec, "holds": all(v["rate"] < 0.5 for v in spec.values()),
               "qualifiers": [k for k, v in spec.items() if v["status"] == "GO_with_qualifier"],
               "CCPOP_x2_reported": S["fixed_structure"]["CCPOP_x2"]["odd"]["alpha_0.05"]}
    g4 = {sid: {"power_0.0083": e["odd"]["alpha_0.0083"]["rate"], "power_0.05": e["odd"]["alpha_0.05"]["rate"]}
          for sid, e in S["scenarios"].items()}
    g["G4"] = {"SM-F3_power_0.05": S["scenarios"]["SMF3_p50_F200"]["odd"]["alpha_0.05"],
               "per_scenario": g4,
               "all_below_0.5_at_0.0083": all(v["power_0.0083"] < 0.5 for k, v in g4.items()
                                              if not k.startswith("CC") and not k.startswith("SM1ref"))}
    g["verdict"] = "GO" if (g["G0"]["holds"] and g["G1"]["holds"] and g["G2"]["holds"] and g["G3"]["holds"]) else "NO-GO"
    return g


def structure():
    t0 = time.perf_counter()
    rep_ids, fnames, reps = H.load_repertoires()
    meta_ids, _ = H.read_metadata_ids()
    assert meta_ids == rep_ids
    b = H.H7Base(reps)
    del reps
    # ball1 family metadata
    cB = b.colB
    eb, ec = C3.gather_ranges(b.off[cB], b.off[cB + 1])
    fam_of_el = np.repeat(np.arange(len(cB)), ec)
    g = b.gid_el[eb]
    mpos, mc = C3.gather_ranges(b.gstart[g], b.gstart[g + 1])
    mem = b.el_str_sorted[mpos].astype(np.int64)
    fam = np.repeat(fam_of_el, mc)
    pair = np.unique(fam * np.int64(b.n) + mem)
    pf, pm = pair // b.n, pair % b.n
    nmem_B = np.bincount(pf, minlength=len(cB))
    npriv_B = np.bincount(pf, weights=(b.inc[pm] == 1), minlength=len(cB))
    # red8 family metadata
    cR = b.colR
    mpos, mc = C3.gather_ranges(b.r_start[cR], b.r_start[cR + 1])
    mem = b.r_members[mpos]
    famr = np.repeat(np.arange(len(cR)), mc)
    nmem_R = np.bincount(famr, minlength=len(cR))
    npriv_R = np.bincount(famr, weights=(b.inc[mem] == 1), minlength=len(cR))
    maxinc_R = np.zeros(len(cR), dtype=np.int64)
    np.maximum.at(maxinc_R, famr, b.inc[mem])
    inv_rid = np.empty(b.n_rc, dtype=object)
    for k, v in b.rid.items():
        inv_rid[v] = k
    rep_str = np.array([b.U[b.r_members[b.r_start[c]]] for c in cR])
    path = os.path.join(RES, "label_free_structure.npz")
    np.savez_compressed(
        path, rep_ids=np.array(rep_ids), O_ball1=b.O["ball1"], O_red8=b.O["red8"],
        ball1_centroid=np.array([b.U[i] for i in cB]), ball1_centroid_inc=b.inc[cB], ball1_len=b.len[cB],
        ball1_nmem=nmem_B, ball1_npriv=npriv_B,
        red8_key=np.array([str(inv_rid[c]) for c in cR]), red8_example_member=rep_str,
        red8_len=b.len[b.r_members[b.r_start[cR]]], red8_nmem=nmem_R, red8_npriv=npriv_R, red8_maxinc=maxinc_R,
        params=json.dumps({"NLO": H.NLO, "NHI": H.NHI, "CTHR": H.CTHR, "RED8_GROUPS": H.RED8_GROUPS,
                           "ball_centroid_min_inc": 2}))
    h = H.sha256_file(path)
    with open(path + ".sha256", "w") as fh:
        fh.write(f"{h}  label_free_structure.npz\n")
    info = {"path": path, "sha256": h, "F_ball1": int(len(cB)), "F_red8": int(len(cR)),
            "build_s": time.perf_counter() - t0, "rss_mb": H.maxrss_mb()}
    # label-free descriptive: random-label null of T for the frozen structure (consistency check)
    Yr = H.perm_matrix(999, 20261470)
    for c in H.COMPS:
        To, _ = H.stats_fixed(b.O[c], Yr)
        info[f"null_T_{c}"] = {"mean": float(To.mean()), "sd": float(To.std()), "q975_abs": float(np.quantile(np.abs(To), 0.95))}
    return info


def main():
    S = summarise()
    G = gate(S)
    with open(os.path.join(RES, "power_simulation_cycle4.json"), "w") as fh:
        json.dump(H.to_py(S), fh, indent=1)
    with open(os.path.join(RES, "gate_cycle4.json"), "w") as fh:
        json.dump(H.to_py(G), fh, indent=1)
    H.log(f"GATE: {G['verdict']} G1 {G['G1']['holds']} G2 {G['G2']['holds']} G3 {G['G3']['holds']}")
    for sid, e in S["scenarios"].items():
        a = e["odd"]["alpha_0.05"]
        b = e["odd"]["alpha_0.0083"]
        p5 = e.get("A1_frozen_P5", {}).get("alpha_0.05")
        H.log(f"{sid:18s} H7 {a['k']}/{a['n']} [{a['cp95'][0]:.2f},{a['cp95'][1]:.2f}]  @0.0083 {b['k']}/{b['n']} "
              f"[{b['cp95'][0]:.2f},{b['cp95'][1]:.2f}]  even {e['even']['alpha_0.05']['rate']:.2f}  "
              + (f"P5 {p5['k']}/{p5['n']} [{p5['cp95'][0]:.2f},{p5['cp95'][1]:.2f}]" if p5 else ""))
    for k, e in S["fixed_structure"].items():
        if isinstance(e, dict) and "odd" in e:
            a = e["odd"]["alpha_0.05"]
            b = e["odd"]["alpha_0.0083"]
            H.log(f"{k:10s} {a['k']}/{a['n']} {a['rate']:.4f} [{a['cp95'][0]:.3f},{a['cp95'][1]:.3f}] @0.0083 "
                  f"{b['k']}/{b['n']} [{b['cp95'][0]:.3f},{b['cp95'][1]:.3f}] even {e['even']['alpha_0.05']['rate']:.3f} "
                  f"{e.get('achieved_p3_T', '')}")
    if G["verdict"] == "GO":
        info = structure()
        with open(os.path.join(RES, "label_free_structure_info.json"), "w") as fh:
            json.dump(H.to_py(info), fh, indent=1)
        H.log(f"structure frozen: {info}")


if __name__ == "__main__":
    main()
