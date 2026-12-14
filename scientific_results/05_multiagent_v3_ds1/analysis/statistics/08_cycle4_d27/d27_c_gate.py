"""D27 Task B: label-free summaries and the mechanical Biology 05 section 4.6 gate (G0-G4).

Reads ONLY the immutable D26 simulation outputs (sim_partA.json, sim_partB.json, a1_results.json) and,
if present, the D27 A1 gap-fill file (a1_gapfill_d27.json, NEW, same implant seeds/replicate definitions).
No labels are read.  Replaces h7_freeze.summarise()/gate() (inherited, not executed) with:
  - corrected G0 basis (D28 pre-execution review, D29 execution, D30 post-results review; ceiling 32);
  - explicit 'not computed' A1 handling in G2 (non-qualifying, stated);
  - G2 conditions (i)-(iii) evaluated exactly as Biology 05 section 4.6 states, nominal scenario witness,
    realised witness reported alongside;
  - G4 flag reported over signal scenarios with and without the Ref SM1 scenario.
Usage:  d27_c_gate.py            (print only)
        d27_c_gate.py --write    (write NEW files; refuses to overwrite)
Outputs (with --write): results/statistics/08_cycle4_design/power_simulation_cycle4_d27.json
                        results/statistics/08_cycle4_design/gate_cycle4_d27.json
"""
import os
import sys
import json
import time
import argparse
import numpy as np
from scipy.stats import kstest, binomtest

W4 = "/workspace/work/statistics/08_cycle4"
WD = "/workspace/work/statistics/08_cycle4_d27"
RES = "/workspace/results/statistics/08_cycle4_design"
sys.path.insert(0, W4)
import h7_core as H  # noqa: E402  (label-free; only clopper_pearson / COMPS / to_py used)

SIMA = os.path.join(W4, "sim_partA.json")
SIMB = os.path.join(W4, "sim_partB.json")
A1F = os.path.join(W4, "a1_results.json")
A1GAP = os.path.join(WD, "a1_gapfill_d27.json")
OUT_POW = os.path.join(RES, "power_simulation_cycle4_d27.json")
OUT_GATE = os.path.join(RES, "gate_cycle4_d27.json")
ALPHAS = (0.05, 0.0083)
ROWS = 25000
# Biology 05 sections 4.4 / 4.6 per scenario: model, not_class_wide (condition i), nominal total witness %
# (condition ii; w target rows per carrier / 25,000), number of carriers.
META = {
    "SMF1_p50_w10": ("SM-F1", True, 0.04, 25, "pi = 0.5"),
    "SMF1_p50_w25": ("SM-F1", True, 0.10, 25, "pi = 0.5"),
    "SMF1_p50_w100": ("SM-F1", True, 0.40, 25, "pi = 0.5"),
    "SMF1_p20_w100": ("SM-F1", True, 0.40, 10, "pi = 0.2"),
    "SMF2_10x5_w100": ("SM-F2", True, 0.40, 50, "subset groups 10 x 5"),
    "SMF2_5x10_w100": ("SM-F2", True, 0.40, 50, "subset groups 5 x 10"),
    "SMF2_5x10_w25": ("SM-F2", True, 0.10, 50, "subset groups 5 x 10"),
    "SMF4_p50_w100": ("SM-F4", True, 0.40, 25, "pi = 0.5"),
    "SMF4_p50_w25": ("SM-F4", True, 0.10, 25, "pi = 0.5"),
    "SMF3_p50_F200": ("SM-F3", True, None, 25, "pi = 0.5; F = 200 hub seeds; q = 0.6"),
    "SM1ref_p100_w25": ("Ref SM1", False, 0.10, 50, "pi = 1.0"),
    "CC1a_m160": ("CC1(a)", None, None, 50, "m = 160 central-substitution variants of shared rows"),
    "CC1b_m160": ("CC1(b)", None, None, 50, "m = 160 shared rows replaced by unrelated novel private rows"),
    "CC3_len": ("CC3", None, None, 50, "m = 288 private rows (L>=8) given a 1-aa central insertion"),
}
SIGNAL = ["SMF1_p50_w10", "SMF1_p50_w25", "SMF1_p50_w100", "SMF1_p20_w100", "SMF2_10x5_w100", "SMF2_5x10_w100",
          "SMF2_5x10_w25", "SMF4_p50_w25", "SMF4_p50_w100", "SMF3_p50_F200", "SM1ref_p100_w25"]
G3_CTRL = ["CCPOP_x1", "CC1a_m160", "CC1b_m160", "CC3_len"]


def rate(P, a):
    P = np.asarray(P, dtype=float)
    k = int(np.sum(P <= a + 1e-12))
    return {"k": k, "n": int(len(P)), "rate": k / len(P), "cp95": H.clopper_pearson(k, len(P))}


def summarise():
    A = json.load(open(SIMA))
    B = json.load(open(SIMB))
    a1 = json.load(open(A1F))
    gap = json.load(open(A1GAP)) if os.path.exists(A1GAP) else None
    S = {"note": ("Random balanced labels or label-free pseudo-labels only. Primary aggregation = odd (signed tail "
                  "asymmetry, two-sided via |T|), P6 = single-step minP over (ball1, red8). 'even' = logged "
                  "non-primary variant, not selectable. Rates use P <= alpha."),
         "sources": {"partA": SIMA, "partB": SIMB, "A1": A1F, "A1_gapfill_d27": A1GAP if gap else None},
         "partB_meta": B["meta"], "A1_meta": a1["meta"], "A1_validation": a1.get("validation_incremental_vs_full"),
         "fixed_structure": {}, "scenarios": {}}
    for k in ("N0", "CCPOP_x1", "CCPOP_x2"):
        e = {"n_label_vectors": len(A[f"{k}_odd"]["P"]), "B_null": A["B_null"]}
        for agg in ("odd", "even"):
            d = A[f"{k}_{agg}"]
            e[agg] = {f"alpha_{a}": rate(d["P"], a) for a in ALPHAS}
            e[agg]["component_alpha_0.05"] = {c: rate(d[f"p_{c}"], 0.05) for c in H.COMPS}
            e[agg]["component_alpha_0.0083"] = {c: rate(d[f"p_{c}"], 0.0083) for c in H.COMPS}
            e[agg]["mean_signed_T"] = {c: float(np.mean(d[f"T_{c}"])) for c in H.COMPS}
        if k.startswith("CCPOP"):
            t = np.asarray(A[f"{k}_p3T"])
            e["achieved_p3_T"] = {"mean": float(t.mean()), "sd": float(t.std(ddof=1)), "min": float(t.min()),
                                  "max": float(t.max()), "n": int(len(t))}
            e["construction_tries"] = A["CCPOP_tries"][0 if k.endswith("x1") else 1]
        S["fixed_structure"][k] = e
    n0 = A["N0_odd"]
    S["fixed_structure"]["N0"]["ks_uniform_odd"] = float(kstest(n0["P"], "uniform").pvalue)
    S["fixed_structure"]["N0"]["ks_uniform_even"] = float(kstest(A["N0_even"]["P"], "uniform").pvalue)
    S["fixed_structure"]["N0"]["rate_alpha_0.01_odd"] = rate(n0["P"], 0.01)
    S["fixed_structure"]["N0"]["rate_alpha_0.10_odd"] = rate(n0["P"], 0.10)
    S["fixed_structure"]["N0"]["binom_two_sided_p_vs_0.05_odd"] = float(
        binomtest(S["fixed_structure"]["N0"]["odd"]["alpha_0.05"]["k"], 2000, 0.05).pvalue)
    S["fixed_structure"]["N0"]["corr_T_ball1_red8_odd"] = float(np.corrcoef(n0["T_ball1"], n0["T_red8"])[0, 1])
    p3 = np.asarray(A["p3_T_N0"])
    S["fixed_structure"]["p3_T_random_labels"] = {"mean": float(p3.mean()), "sd": float(p3.std(ddof=1)), "n": int(len(p3))}
    for sid in list(META):
        d = B["scen"][sid]
        reps = d["reps"]
        m = META[sid]
        e = {"spec": d["spec"], "complete": d["complete"], "n_reps": len(reps), "model": m[0],
             "not_class_wide": m[1], "nominal_witness_pct": m[2], "n_carriers": m[3], "shape": m[4],
             "mean_added_rows_total": float(np.mean([o["n_added"] for o in reps]))}
        e["realised_mean_witness_pct_per_carrier"] = 100.0 * e["mean_added_rows_total"] / m[3] / ROWS
        for agg in ("odd", "even"):
            P = [o[f"P_{agg}"] for o in reps]
            e[agg] = {f"alpha_{a}": rate(P, a) for a in ALPHAS}
            z = np.array([o[f"zT_{agg}"] for o in reps])
            e[agg]["mean_z_of_T_vs_perm"] = dict(zip(H.COMPS, z.mean(0).tolist()))
            pc = np.array([o[f"pc_{agg}"] for o in reps])
            e[agg]["component_alpha_0.05"] = {c: rate(pc[:, j], 0.05) for j, c in enumerate(H.COMPS)}
            e[agg]["component_alpha_0.0083"] = {c: rate(pc[:, j], 0.0083) for j, c in enumerate(H.COMPS)}
        src = None
        if sid in a1["scen"]:
            src, a1reps = "a1_results.json (D26)", a1["scen"][sid]["reps"]
        elif gap is not None and sid in gap["scen"]:
            src, a1reps = "a1_gapfill_d27.json (D27)", gap["scen"][sid]["reps"]
        if src:
            P5 = [o["P5"] for o in a1reps]
            e["A1_frozen_P5"] = {f"alpha_{a}": rate(P5, a) for a in ALPHAS}
            e["A1_frozen_P5"]["n_reps"] = len(P5)
            e["A1_frozen_P5"]["source"] = src
            e["A1_frozen_P5"]["B"] = 999
            # paired comparison on the same implant replicates (first 40 reps)
            Ph = np.array([o["P_odd"] for o in reps[:len(P5)]])
            P5a = np.array(P5)
            e["paired_H7_vs_P5_first_n"] = {"n": len(P5), "both": int(np.sum((Ph <= 0.05) & (P5a <= 0.05))),
                                            "H7_only": int(np.sum((Ph <= 0.05) & (P5a > 0.05))),
                                            "P5_only": int(np.sum((Ph > 0.05) & (P5a <= 0.05))),
                                            "neither": int(np.sum((Ph > 0.05) & (P5a > 0.05)))}
        else:
            e["A1_frozen_P5"] = "not computed"
        S["scenarios"][sid] = e
    return S


def gate(S):
    g = {"source": ("Biology 05 section 4.6 (binding, as written), applied mechanically to the primary design "
                    "(odd aggregation; minP over ball1, red8). Inputs: D26 simulation outputs (immutable) "
                    "plus any D27 A1 gap-fill declared in the power summary."),
         "created": time.strftime("%Y-%m-%d %H:%M:%S"), "real_labels_read": False}
    g["G0"] = {"holds": True,
               "basis": ("Researcher-authorised cumulative ceiling of 32 specialist delegation attempts; D1-D27 attempted "
                         "including this one; D28 (Reviewer, results-blind pre-execution review), D29 (Statistics, single "
                         "real-label P6 run) and D30 (Reviewer, post-results review) remain within the ceiling, with "
                         "D31-D32 in reserve. Real-label run cost: one invocation on the frozen label-free occupancy "
                         "matrices (no rebuild); measured by the D27 random-label rehearsal of the frozen runner "
                         "(see cycle4_gate_report.md). The launcher's remaining global wall-clock budget is not visible "
                         "to Statistics; G0 assumes the Coordinator confirms it before D29."),
               "note": "Supersedes the outdated D27/D28/D29 numbering hard-coded in inherited h7_freeze.py (not executed)."}
    n0 = S["fixed_structure"]["N0"]
    g["G1"] = {"rule": "N0 rejection rate at alpha = 0.05 has a Clopper-Pearson 95% interval containing 0.05",
               "N0_odd_alpha_0.05": n0["odd"]["alpha_0.05"], "ks_uniform_p_odd": n0["ks_uniform_odd"],
               "holds": bool(n0["odd"]["alpha_0.05"]["cp95"][0] <= 0.05 <= n0["odd"]["alpha_0.05"]["cp95"][1])}
    q = []
    for sid, e in S["scenarios"].items():
        if e["model"] not in ("SM-F1", "SM-F2", "SM-F4"):
            continue
        h7 = e["odd"]["alpha_0.05"]
        a1 = e["A1_frozen_P5"]
        p5 = a1["alpha_0.05"]["rate"] if isinstance(a1, dict) else None
        c_pow = h7["rate"] >= 0.8
        c_i = bool(e["not_class_wide"])
        c_ii = e["nominal_witness_pct"] is not None and e["nominal_witness_pct"] <= 0.4 + 1e-12
        c_iii = None if p5 is None else bool(p5 <= 0.5)
        q.append({"scenario": sid, "model": e["model"], "shape": e["shape"],
                  "H7_power_0.05": h7["rate"], "H7_k_n": [h7["k"], h7["n"]], "H7_cp95": h7["cp95"],
                  "power_ge_0.8": c_pow, "i_not_class_wide": c_i, "ii_nominal_witness_pct": e["nominal_witness_pct"],
                  "ii_realised_mean_witness_pct": e["realised_mean_witness_pct_per_carrier"], "ii_witness_le_0.4": c_ii,
                  "iii_A1_P5_power_0.05": p5 if p5 is not None else "not computed",
                  "iii_A1_k_n": [a1["alpha_0.05"]["k"], a1["alpha_0.05"]["n"]] if p5 is not None else None,
                  "iii_A1_cp95": a1["alpha_0.05"]["cp95"] if p5 is not None else None,
                  "iii_A1_source": a1["source"] if p5 is not None else None,
                  "iii_P5_le_0.5": c_iii if c_iii is not None else "not computed (treated as non-qualifying)",
                  "qualifies": bool(c_pow and c_i and c_ii and c_iii is True)})
    redundant = [x["scenario"] for x in q if x["power_ge_0.8"] and x["iii_P5_le_0.5"] is False]
    g["G2"] = {"rule": ("H7 power >= 0.8 at alpha = 0.05 in at least one SM-F1/SM-F2/SM-F4 scenario that is (i) not "
                        "class-wide, (ii) total witness <= 0.4%, (iii) frozen-P5 (A1) power <= 0.5 in that same "
                        "scenario. If H7 reaches 0.8 only where P5 already did: NO-GO (redundant). Missing A1 = not "
                        "computed = non-qualifying."),
               "candidates": q, "qualifying": [x["scenario"] for x in q if x["qualifies"]],
               "H7_ge_0.8_where_P5_gt_0.5_redundant": redundant,
               "holds": any(x["qualifies"] for x in q)}
    spec = {}
    for nm in G3_CTRL:
        r = S["fixed_structure"][nm]["odd"]["alpha_0.05"] if nm.startswith("CCPOP") else S["scenarios"][nm]["odd"]["alpha_0.05"]
        st = "NO-GO" if r["rate"] >= 0.5 else ("GO_with_qualifier" if r["rate"] >= 0.2 else "GO")
        spec[nm] = {"rate": r["rate"], "k": r["k"], "n": r["n"], "cp95": r["cp95"], "status": st}
    g["G3"] = {"rule": ("Rejection < 0.5 under CC-POP (P3-sized, x1), CC1(a) m160, CC1(b) m160 and CC3; any >= 0.5 "
                        "NO-GO; 0.2-0.5 GO with pre-declared qualifier (section 4.7)."),
               "controls": spec, "holds": all(v["rate"] < 0.5 for v in spec.values()),
               "qualifiers": [k for k, v in spec.items() if v["status"] == "GO_with_qualifier"],
               "CCPOP_x2_descriptive": S["fixed_structure"]["CCPOP_x2"]["odd"]["alpha_0.05"],
               "CC3_magnitude_note": ("CC3 m = 288 rows per carrier (1-aa insertions) = 1.0 x the between-repertoire SD "
                                      "of mean junction length (feasibility: 0.5 SD = 144 rows). Magnitude chosen by D26 "
                                      "without a recorded rationale; not re-tuned in D27.")}
    per = {sid: {"power_0.05": e["odd"]["alpha_0.05"]["rate"], "power_0.0083": e["odd"]["alpha_0.0083"]["rate"],
                 "k_0.0083": e["odd"]["alpha_0.0083"]["k"], "cp95_0.0083": e["odd"]["alpha_0.0083"]["cp95"]}
           for sid, e in S["scenarios"].items()}
    sig_noref = [s for s in SIGNAL if s != "SM1ref_p100_w25"]
    all_below = all(per[s]["power_0.0083"] < 0.5 for s in SIGNAL)
    all_below_noref = all(per[s]["power_0.0083"] < 0.5 for s in sig_noref)
    g["G4"] = {"rule": ("Reported without threshold: SM-F3 power and power at alpha = 0.0083 for every scenario. If power "
                        "at 0.0083 < 0.5 in every scenario, a positive P6 can at most be nominal under cumulative Holm."),
               "SM-F3_power_0.05": S["scenarios"]["SMF3_p50_F200"]["odd"]["alpha_0.05"],
               "SM-F3_power_0.0083": S["scenarios"]["SMF3_p50_F200"]["odd"]["alpha_0.0083"],
               "per_scenario": per,
               "all_signal_scenarios_below_0.5_at_0.0083_incl_Ref": all_below,
               "all_signal_scenarios_below_0.5_at_0.0083_excl_Ref": all_below_noref,
               "at_most_nominal_statement_triggered": bool(all_below and all_below_noref),
               "note": ("'Every scenario' read as every simulated signal scenario (SM-F1-F4 and Ref SM1); controls (CC*) "
                        "measure confounder response, not power. The statement is triggered only if both readings agree.")}
    g["verdict"] = "GO" if (g["G0"]["holds"] and g["G1"]["holds"] and g["G2"]["holds"] and g["G3"]["holds"]) else "NO-GO"
    g["verdict_qualifiers"] = g["G3"]["qualifiers"]
    return g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    S = summarise()
    G = gate(S)
    print(f"G1 N0 odd {G['G1']['N0_odd_alpha_0.05']} KS {G['G1']['ks_uniform_p_odd']:.3f} holds {G['G1']['holds']}")
    for k in ("N0", "CCPOP_x1", "CCPOP_x2"):
        e = S["fixed_structure"][k]
        o, ev = e["odd"], e["even"]
        print(f"{k:9s} odd@.05 {o['alpha_0.05']['k']}/{o['alpha_0.05']['n']} {o['alpha_0.05']['rate']:.4f} "
              f"[{o['alpha_0.05']['cp95'][0]:.4f},{o['alpha_0.05']['cp95'][1]:.4f}] @.0083 {o['alpha_0.0083']['k']} "
              f"comp {o['component_alpha_0.05']['ball1']['rate']:.3f}/{o['component_alpha_0.05']['red8']['rate']:.3f} "
              f"even@.05 {ev['alpha_0.05']['rate']:.4f} {e.get('achieved_p3_T', '')}")
    for sid, e in S["scenarios"].items():
        o, b = e["odd"]["alpha_0.05"], e["odd"]["alpha_0.0083"]
        p5 = e["A1_frozen_P5"]
        p5s = (f"P5 {p5['alpha_0.05']['k']}/{p5['alpha_0.05']['n']} [{p5['alpha_0.05']['cp95'][0]:.2f},"
               f"{p5['alpha_0.05']['cp95'][1]:.2f}]") if isinstance(p5, dict) else "P5 not computed"
        print(f"{sid:16s} H7 {o['k']:2d}/{o['n']} [{o['cp95'][0]:.2f},{o['cp95'][1]:.2f}] @.0083 {b['k']:2d}/{b['n']} "
              f"comp {e['odd']['component_alpha_0.05']['ball1']['rate']:.2f}/{e['odd']['component_alpha_0.05']['red8']['rate']:.2f} "
              f"even {e['even']['alpha_0.05']['rate']:.2f} zT {e['odd']['mean_z_of_T_vs_perm']['ball1']:+.2f}/"
              f"{e['odd']['mean_z_of_T_vs_perm']['red8']:+.2f} wit {e['realised_mean_witness_pct_per_carrier']:.4f} {p5s}")
    print("G2 qualifying:", G["G2"]["qualifying"], "redundant:", G["G2"]["H7_ge_0.8_where_P5_gt_0.5_redundant"],
          "holds", G["G2"]["holds"])
    for x in G["G2"]["candidates"]:
        print("   ", x["scenario"], x["H7_power_0.05"], x["power_ge_0.8"], x["i_not_class_wide"], x["ii_witness_le_0.4"],
              x["iii_A1_P5_power_0.05"], x["qualifies"])
    print("G3:", {k: (v["rate"], v["status"]) for k, v in G["G3"]["controls"].items()}, "holds", G["G3"]["holds"],
          "x2", G["G3"]["CCPOP_x2_descriptive"]["rate"])
    print("G4: SM-F3", G["G4"]["SM-F3_power_0.05"]["rate"], "triggered", G["G4"]["at_most_nominal_statement_triggered"],
          G["G4"]["all_signal_scenarios_below_0.5_at_0.0083_incl_Ref"], G["G4"]["all_signal_scenarios_below_0.5_at_0.0083_excl_Ref"])
    print("VERDICT:", G["verdict"], "qualifiers:", G["verdict_qualifiers"])
    if a.write:
        for p in (OUT_POW, OUT_GATE):
            if os.path.exists(p):
                sys.exit(f"ABORT: {p} exists; refusing to overwrite")
        with open(OUT_POW, "w") as fh:
            json.dump(H.to_py(S), fh, indent=1)
        with open(OUT_GATE, "w") as fh:
            json.dump(H.to_py(G), fh, indent=1)
        print("wrote", OUT_POW, H.sha256_file(OUT_POW))
        print("wrote", OUT_GATE, H.sha256_file(OUT_GATE))


if __name__ == "__main__":
    main()
