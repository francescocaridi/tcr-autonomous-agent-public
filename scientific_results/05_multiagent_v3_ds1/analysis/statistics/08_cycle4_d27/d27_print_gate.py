"""Print compact gate values (read-only) for report writing."""
import json

g = json.load(open("/workspace/results/statistics/08_cycle4_design/gate_cycle4_d27.json"))
s = json.load(open("/workspace/results/statistics/08_cycle4_design/power_simulation_cycle4_d27.json"))
for k, v in g["G3"]["controls"].items():
    print("G3", k, v["k"], v["n"], [round(x, 4) for x in v["cp95"]], v["status"])
x2 = g["G3"]["CCPOP_x2_descriptive"]
print("G3 x2", x2["k"], x2["n"], [round(t, 4) for t in x2["cp95"]])
for k, v in g["G4"]["per_scenario"].items():
    print("G4", k, v["k_0.0083"], round(v["power_0.0083"], 3), [round(t, 3) for t in v["cp95_0.0083"]])
for x in g["G2"]["candidates"]:
    print("G2", x["scenario"], x["H7_k_n"], [round(t, 3) for t in x["H7_cp95"]], x["iii_A1_k_n"],
          [round(t, 3) for t in x["iii_A1_cp95"]] if x["iii_A1_cp95"] else None, round(x["ii_realised_mean_witness_pct"], 4))
for sid, e in s["scenarios"].items():
    a = e["A1_frozen_P5"]
    if isinstance(a, dict):
        print("A1", sid, a["alpha_0.05"]["k"], a["alpha_0.05"]["n"], [round(t, 3) for t in a["alpha_0.05"]["cp95"]],
              "@0.0083", a["alpha_0.0083"]["k"], e.get("paired_H7_vs_P5_first_n"))
    print("EVEN", sid, e["even"]["alpha_0.05"]["k"], e["even"]["alpha_0.05"]["n"],
          "comp05", {c: v["k"] for c, v in e["odd"]["component_alpha_0.05"].items()})
for k in ("N0", "CCPOP_x1", "CCPOP_x2"):
    e = s["fixed_structure"][k]
    print("FIX", k, e["odd"]["alpha_0.05"]["k"], e["odd"]["alpha_0.0083"]["k"], [round(t, 4) for t in e["odd"]["alpha_0.0083"]["cp95"]],
          "even", e["even"]["alpha_0.05"]["k"], [round(t, 4) for t in e["even"]["alpha_0.05"]["cp95"]],
          "comp", {c: v["k"] for c, v in e["odd"]["component_alpha_0.05"].items()})
n0 = s["fixed_structure"]["N0"]
print("N0 extra", n0["ks_uniform_odd"], n0["ks_uniform_even"], n0["rate_alpha_0.01_odd"]["rate"], n0["rate_alpha_0.10_odd"]["rate"],
      n0["binom_two_sided_p_vs_0.05_odd"], n0["corr_T_ball1_red8_odd"])
