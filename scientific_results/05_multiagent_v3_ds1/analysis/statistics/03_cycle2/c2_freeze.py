"""Write the Cycle 2 freeze manifest (SHA-256 of design document and scripts). Label-free."""
import hashlib
import json
import os
from datetime import datetime, timezone

W = "/workspace/work/statistics/03_cycle2"
R = "/workspace/results/statistics/03_cycle2_design"
FILES = {
    "design_document": os.path.join(R, "design_preregistration_cycle2.md"),
    "real_run_script_c2_run": os.path.join(W, "c2_run.py"),
    "real_run_module_c2_core": os.path.join(W, "c2_core.py"),
    "simulation_script_c2_simulate": os.path.join(W, "c2_simulate.py"),
    "freeze_script": os.path.join(W, "c2_freeze.py"),
    "simulation_output": os.path.join(R, "power_simulation_cycle2.json"),
    "pilot_smoke_output": os.path.join(R, "pilot_smoke.json"),
    "dress_rehearsal_random_output": os.path.join(W, "dress_rehearsal_random", "cycle2_results.json"),
}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


man = {"freeze_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
       "statement": "no real-label computation performed before freeze",
       "real_label_command": '"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/03_cycle2/c2_run.py --labels real --B 9999',
       "scripts_executed_by_real_run": ["c2_run.py", "c2_core.py"],
       "sha256": {k: {"path": p, "sha256": sha(p)} for k, p in FILES.items()}}
out = os.path.join(R, "freeze_manifest_cycle2.json")
with open(out, "w") as fh:
    json.dump(man, fh, indent=1)
print(json.dumps(man, indent=1))
