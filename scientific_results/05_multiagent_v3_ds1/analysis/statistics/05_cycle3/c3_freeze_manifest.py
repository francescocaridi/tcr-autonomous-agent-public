"""Compute the Cycle 3 freeze manifest (SHA-256 of code, frozen score file, preregistration and
label-free simulation artifacts). Refuses to overwrite an existing manifest. No labels."""
import os
import sys
import json
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c3_core as C

W = "/workspace/work/statistics/05_cycle3"
R = "/workspace/results/statistics/05_cycle3_design"
OUT = os.path.join(R, "freeze_manifest_cycle3.json")
CODE = ["c3_core.py", "c3_run.py", "c3_simulate.py", "c3_sim_analyze.py", "c3_freeze_scores.py",
        "c3_feasibility.py", "c3_print_summary.py", "c3_freeze_manifest.py", "scratch_profile.py"]
FROZEN = ["label_free_scores.npz", "label_free_scores.npz.sha256", "design_preregistration_cycle3.md"]
SIMRES = ["power_simulation_cycle3.json", "p5adj_simulation.json", "pilot_selection.json", "feasibility.json",
          "label_free_scores_summary.json"]
WORKART = ["sim_main.npz", "sim_pilot.npz", "feasibility_base_scores.npz",
           "rehearsal_random/cycle3_results.json", "rehearsal_random/label_vector.json",
           "rehearsal_random/candidates_hypotheses_only.json"]


def main():
    if os.path.exists(OUT):
        sys.exit("ABORT: manifest exists")
    files = {}
    for f in CODE + WORKART:
        p = os.path.join(W, f)
        files[p] = C.sha256_file(p)
    for f in FROZEN + SIMRES:
        p = os.path.join(R, f)
        files[p] = C.sha256_file(p)
    man = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "delegation": "D21 (Cycle 3 design)",
           "real_labels_read": False,
           "primary_execution_command": ('"$HOME/tcr_science_v2_env/bin/python" '
                                         '/workspace/work/statistics/05_cycle3/c3_run.py --labels real --B 9999'),
           "checked_by_c3_run": [os.path.join(W, "c3_run.py"), os.path.join(W, "c3_core.py"),
                                 os.path.join(R, "label_free_scores.npz")],
           "seeds": {"hash_constants": 20261300, "feasibility": 20261310, "pilot_sim": 20261320,
                     "pilot_perm": 20261330, "main_sim": 20261360, "main_perm": 20261340, "N0": 20261350,
                     "p5adj_sim_perm": 20261370, "rehearsal_labels": 20261390, "P5_perm": 20261399},
           "files": files}
    with open(OUT, "w") as fh:
        json.dump(man, fh, indent=1)
    for p, h in files.items():
        print(h, p)


if __name__ == "__main__":
    main()
