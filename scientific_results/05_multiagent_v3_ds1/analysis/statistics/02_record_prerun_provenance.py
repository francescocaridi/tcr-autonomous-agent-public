#!/usr/bin/env python
"""
02_record_prerun_provenance.py -- record SHA-256 hashes and modification times of the frozen and
Amendment A1 artefacts BEFORE the real-label execution (V3 Delegation 7, statistics role).

Writes /workspace/work/statistics/02_prerun_provenance.json and refuses to overwrite an existing file.
Also records whether any real-label output already exists (it must not).
"""
import datetime
import glob
import hashlib
import json
import os
import sys

OUT = "/workspace/work/statistics/02_prerun_provenance.json"
FILES = {
    "frozen_script": "/workspace/work/statistics/01_h1_h3_pipeline.py",
    "frozen_design_doc": "/workspace/results/statistics/01_design/design_preregistration.md",
    "coordinator_amendment_A1": "/workspace/results/coordination/amendment_A1_pre_observation_interpretation_rules.md",
    "statistics_amendment_A1_operationalisation": "/workspace/results/statistics/01_design/amendment_A1_statistics_operationalisation.md",
    "A1_reporting_script": "/workspace/work/statistics/02_amendment_A1_reporting.py",
    "reviewer_results_blind_review": "/workspace/results/coordination/06_reviewer_results_blind_design_review.md",
    "feasibility_timing_json": "/workspace/results/statistics/01_design/feasibility_timing.json",
    "power_simulation_json": "/workspace/results/statistics/01_design/power_simulation_random_labels.json",
    "metadata_csv_gz": "/workspace/data/benchmark_100/metadata.csv.gz",
    "A1_random_label_test_output_json": "/workspace/work/statistics/02_A1_test_random_labels/amendment_A1_results.json",
    "this_provenance_script": os.path.abspath(__file__),
}
REAL_OUT_DIR = "/workspace/results/statistics/02_cycle1_primary"
REAL_CHECKPOINT = "/workspace/work/statistics/01_pipeline/checkpoint_real.npz"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    if os.path.exists(OUT):
        sys.exit(f"refusing to overwrite existing {OUT}")
    rec = {"purpose": "pre-run provenance for the real-label execution of the frozen script (Delegation 7)",
           "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
           "real_output_dir_exists": os.path.exists(REAL_OUT_DIR),
           "real_checkpoint_exists": os.path.exists(REAL_CHECKPOINT),
           "PYTHONHASHSEED_in_this_process": os.environ.get("PYTHONHASHSEED"),
           "files": {}}
    for key, path in FILES.items():
        st = os.stat(path)
        rec["files"][key] = {"path": path, "sha256": sha256(path), "size_bytes": st.st_size,
                             "mtime_utc": datetime.datetime.fromtimestamp(st.st_mtime, datetime.timezone.utc).isoformat()}
    reps = sorted(p for p in glob.glob("/workspace/data/benchmark_100/*.gz") if not p.endswith("metadata.csv.gz"))
    agg = hashlib.sha256()
    for p in reps:
        agg.update(os.path.basename(p).encode())
        agg.update(sha256(p).encode())
    rec["repertoire_files"] = {"n": len(reps), "aggregate_sha256_of_name_and_hash": agg.hexdigest()}
    with open(OUT, "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
