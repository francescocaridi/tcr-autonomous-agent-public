"""D27 step C1.4: compute the Cycle 4 freeze manifest (SHA-256 of runner, imported modules, frozen
structure, preregistration, gate/simulation summaries, D27 scripts and inherited D26 artifacts). No labels.
  default   : writes results/statistics/08_cycle4_design/freeze_manifest_cycle4.json (refuses to overwrite)
  --scratch : writes work/statistics/08_cycle4_d27/scratch_manifest_debug.json (pre-freeze debugging only)
  --scratch_out PATH : scratch manifest at PATH (pre-freeze debugging only)
"""
import os
import sys
import json
import time
import hashlib
import argparse

WD = "/workspace/work/statistics/08_cycle4_d27"
W4 = "/workspace/work/statistics/08_cycle4"
W3 = "/workspace/work/statistics/05_cycle3"
RES = "/workspace/results/statistics/08_cycle4_design"
OUT = os.path.join(RES, "freeze_manifest_cycle4.json")
SCRATCH = os.path.join(WD, "scratch_manifest_debug.json")
CHECKED = [os.path.join(WD, "h7_run.py"), os.path.join(W4, "h7_core.py"), os.path.join(W3, "c3_core.py"),
           os.path.join(RES, "label_free_structure_cycle4.npz"), os.path.join(RES, "label_free_structure_cycle4.npz.sha256"),
           os.path.join(RES, "design_preregistration_cycle4.md")]
OTHER_RES = ["label_free_structure_cycle4_info.json", "gate_cycle4_d27.json", "power_simulation_cycle4_d27.json",
             "feasibility_h7.json"]
D27_CODE = ["d27_a_audit.py", "d27_b_repro.py", "d27_b2_repro_a1.py", "d27_c_gate.py", "d27_print_gate.py",
            "d27_d_structure.py", "d27_e_manifest.py"]
D27_WORK = ["d27_audit.json", "d27_repro_check.json", "d27_repro_check_a1.json"]
D26 = ["h7_core.py", "h7_simulate.py", "h7_feasibility.py", "h7_freeze.py", "a1_frozen_p5.py", "sim_partA.json",
       "sim_partB.json", "a1_results.json"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", action="store_true")
    ap.add_argument("--scratch_out", default=None, help="scratch manifest path (debug only)")
    a = ap.parse_args()
    if a.scratch_out:
        a.scratch = True
    out = (a.scratch_out or SCRATCH) if a.scratch else OUT
    if os.path.exists(out):
        sys.exit(f"ABORT: {out} exists")
    paths = CHECKED + [os.path.join(RES, f) for f in OTHER_RES] + [os.path.join(WD, f) for f in D27_CODE + D27_WORK] \
        + [os.path.join(W4, f) for f in D26]
    files = {}
    for p in paths:
        if p not in files:
            files[p] = sha(p)
    man = {"created": time.strftime("%Y-%m-%d %H:%M:%S"),
           "delegation": "D27 (Cycle 4 gate and freeze; V3 Continuation 6)", "scratch": bool(a.scratch),
           "real_labels_read": False, "gate_verdict": json.load(open(os.path.join(RES, "gate_cycle4_d27.json")))["verdict"],
           "primary_execution_command": '"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/08_cycle4_d27/h7_run.py --labels real',
           "real_output_dir": "/workspace/results/statistics/09_cycle4_primary",
           "checked_by_h7_run": CHECKED,
           "parameters": {"B_real": 19999, "permseed_real": 20261490, "rehearsal_label_seed": 20261480,
                          "components": ["ball1", "red8"], "aggregation": "odd (signed tail asymmetry), two-sided via |T|",
                          "tail_threshold_C": 2.0, "universe_nf": [5, 95], "ball1_centroid_min_incidence": 2,
                          "red8_groups": ["LVIMC", "AG", "ST", "P", "FYW", "EDNQ", "KR", "H"], "minP": "single-step",
                          "alpha_within_cycle": 0.05, "holm_m": 6,
                          "prior_raw_p": {"P1": 0.333, "P2": 0.1375, "P3": 0.045, "P4": 0.2207, "P5": 0.1499},
                          "mc_ci": "Clopper-Pearson on k/B, k = round(P6 (B+1)) - 1", "n_candidates": 20},
           "seeds": {"real_perm": 20261490, "rehearsal_labels": 20261480, "structure_null_check": 20261470,
                     "D26_feasibility": [20261410, 20261411], "D26_partB_perm": 20261420, "D26_partA_null": 20261430,
                     "D26_sim": 20261440, "D26_N0": 20261450, "D26_CCPOP": [20261460, 20261461],
                     "A1_perm_base": 20261340},
           "files": files}
    with open(out, "w") as fh:
        json.dump(man, fh, indent=1)
    for p in CHECKED:
        print(files[p], p)
    print("wrote", out, sha(out))


if __name__ == "__main__":
    main()
