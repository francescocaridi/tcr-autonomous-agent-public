"""D30 post-run integrity verification (read-only). Prints only the fields required by the D30 task.
Does not print diagnostic values (P6 > 0.05 => diagnostics computed but not interpreted)."""
import os
import json
import hashlib

OUT = "/workspace/results/statistics/09_cycle4_primary"
EXEC = "/workspace/work/statistics/09_cycle4_exec"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


res = json.load(open(os.path.join(OUT, "cycle4_results.json")))
print("parses: True")
print("files in output dir:", sorted(os.listdir(OUT)))
print("B:", res["B"], "permseed:", res["permseed"], "labels:", res["labels"])
print("hash_gate_passed:", res["verification"].get("hash_gate_passed"))
print("verification sha256:", json.dumps(res["verification"]["sha256"], indent=1))
lv = json.load(open(os.path.join(OUT, "label_vector.json")))
y = lv["y"]
print("label vector: n =", len(y), "sum =", sum(y), "values =", sorted(set(y)), "labels field =", lv["labels"])
print("F:", res["F"])
print("P6:", repr(res["P6"]), "MC CI:", res["P6_mc_ci95"])
print("k (permuted minP <= obs):", int(round(res["P6"] * (res["B"] + 1))) - 1)
print("borderline_0.05:", res["P6_mc_borderline_0.05"], "borderline_holm:", res["P6_mc_borderline_holm_threshold"])
for c, d in res["component"].items():
    print(c, json.dumps(d))
print("leading_components:", res["leading_components"])
print("within_cycle:", res["within_cycle"])
print("holm:", json.dumps(res["cumulative_holm_m6"], indent=1))
print("reading_category:", res["reading_category"])
print("diagnostics_interpretable:", res["diagnostics_interpretable"], "| diagnostics keys:", list(res["diagnostics"]))
cand = os.path.join(OUT, "candidates_hypotheses_only.json")
print("candidates file present:", os.path.exists(cand), "| candidates_file key:", "candidates_file" in res,
      "| P6 <= 0.05:", res["P6"] <= 0.05, "| iff-consistent:", os.path.exists(cand) == (res["P6"] <= 0.05))
print("runtime_s (runner):", res["runtime_s"])
print("statement:", res["statement"])
oh = json.load(open(os.path.join(EXEC, "output_hashes.json")))
for p, h in oh["sha256"].items():
    print("output hash recorded/recomputed match:", p, h, sha(p) == h)
print("post_run_record:", open(os.path.join(EXEC, "post_run_record.json")).read())
pre = json.load(open(os.path.join(EXEC, "pre_run_provenance.json")))
print("pre timestamp:", pre["timestamp_utc_pre"])
for k, v in pre["gated_files"].items():
    print("gated", k, v["sha256"], v["matches_manifest"])
print("manifest sha (now):", sha("/workspace/results/statistics/08_cycle4_design/freeze_manifest_cycle4.json"))
for f in ("pre_run_provenance.json", "post_run_record.json", "real_run_console_log.txt", "output_hashes.json",
          "d30_run_wrapper.py"):
    print("exec artifact sha:", f, sha(os.path.join(EXEC, f)))
