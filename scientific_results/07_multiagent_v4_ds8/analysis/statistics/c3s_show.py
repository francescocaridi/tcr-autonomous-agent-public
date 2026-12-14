"""C3s: print selected fields of c3_h1_readouts.json (display helper)."""
import json

d = json.load(open("/workspace/results/statistics/c3_h1_readouts.json"))
for k, v in d["readouts"].items():
    print(k, v["maxT"], "msq", {a: round(b, 4) for a, b in v["mean_z2"].items()})
for k in ["M_conv_B500", "C_conv_B500", "S1_conv_B200", "M_loose_B200", "C_loose_B200", "PC_conv_B200"]:
    c = d["readouts"][k]["counts"]
    print(k, {t: (round(x["null_sd"], 1), None if x["fdr_plugin"] is None else round(x["fdr_plugin"], 3))
              for t, x in c.items()})
