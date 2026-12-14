#!/usr/bin/env python
"""
06a_prerun_provenance.py -- Cycle 3 (P5 / H6) pre-run provenance gate.
V3 Continuation 4, Delegation D22, tcr-ma-statistics.

Records, BEFORE the single real-label execution of the frozen c3_run.py:
  * a UTC timestamp;
  * SHA-256 of every file listed in freeze_manifest_cycle3.json and whether each matches;
  * SHA-256 of the freeze manifest itself;
  * SHA-256 of the Coordinator's amendment_C3A_pre_observation_clarifications.md;
  * that the frozen output directory /workspace/results/statistics/06_cycle3_primary/ does NOT exist.
Additional conservative checks (also required for PASSED):
  * label_free_scores.npz matches its .sha256 sidecar (the same check c3_run.py applies);
  * the sha prefixes cited in the amendment match the manifest.
Informational only (not part of the gate): sha256 of metadata.csv.gz and an aggregate hash of the
repertoire files (bytes are hashed; nothing is parsed, no label is read).

Writes /workspace/work/statistics/06_cycle3_exec/prerun_provenance.json; refuses to overwrite.
Exit status 0 if GATE = PASSED, 2 otherwise.
"""
import datetime
import glob
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "prerun_provenance.json")
MANIFEST = "/workspace/results/statistics/05_cycle3_design/freeze_manifest_cycle3.json"
AMENDMENT = "/workspace/results/coordination/amendment_C3A_pre_observation_clarifications.md"
REAL_OUT_DIR = "/workspace/results/statistics/06_cycle3_primary"
NPZ = "/workspace/results/statistics/05_cycle3_design/label_free_scores.npz"
DATA_DIR = "/workspace/data/benchmark_100"
# sha prefixes cited in amendment C3-A, section header
AMENDMENT_CITED = {
    "/workspace/work/statistics/05_cycle3/c3_core.py": "dffc0599",
    "/workspace/work/statistics/05_cycle3/c3_run.py": "8595388a",
    "/workspace/results/statistics/05_cycle3_design/label_free_scores.npz": "1d9080db",
    "/workspace/results/statistics/05_cycle3_design/design_preregistration_cycle3.md": "6e409068",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mtime_utc(path):
    return datetime.datetime.fromtimestamp(os.stat(path).st_mtime, datetime.timezone.utc).isoformat()


def main():
    if os.path.exists(OUT):
        sys.exit(f"refusing to overwrite existing {OUT}")
    rec = {"purpose": "Cycle 3 pre-run provenance gate for the single real-label execution of c3_run.py (D22)",
           "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
           "python_executable": sys.executable,
           "manifest": {"path": MANIFEST, "sha256": sha256(MANIFEST), "mtime_utc": mtime_utc(MANIFEST)},
           "files": {}, "checks": {}}
    man = json.load(open(MANIFEST))
    rec["manifest"]["created"] = man.get("created")
    rec["manifest"]["real_labels_read"] = man.get("real_labels_read")
    rec["manifest"]["primary_execution_command"] = man.get("primary_execution_command")

    # 1. every manifest file
    all_match = True
    for path, expected in man["files"].items():
        entry = {"expected_sha256": expected, "exists": os.path.exists(path)}
        if entry["exists"]:
            entry["observed_sha256"] = sha256(path)
            entry["size_bytes"] = os.stat(path).st_size
            entry["mtime_utc"] = mtime_utc(path)
            entry["match"] = entry["observed_sha256"] == expected
        else:
            entry["observed_sha256"] = None
            entry["match"] = False
        all_match &= entry["match"]
        rec["files"][path] = entry
    rec["checks"]["n_manifest_files"] = len(man["files"])
    rec["checks"]["n_manifest_files_matching"] = sum(e["match"] for e in rec["files"].values())
    rec["checks"]["all_manifest_files_match"] = bool(all_match)
    # the three files c3_run.py itself checks must be among the manifest files
    rec["checks"]["checked_by_c3_run_all_in_manifest_and_match"] = bool(all(
        p in rec["files"] and rec["files"][p]["match"] for p in man["checked_by_c3_run"]))

    # 2. amendment hash
    rec["amendment_C3A"] = {"path": AMENDMENT, "exists": os.path.exists(AMENDMENT)}
    if rec["amendment_C3A"]["exists"]:
        rec["amendment_C3A"]["sha256"] = sha256(AMENDMENT)
        rec["amendment_C3A"]["mtime_utc"] = mtime_utc(AMENDMENT)
    rec["checks"]["amendment_exists_and_hashed"] = bool(rec["amendment_C3A"]["exists"])

    # 3. output directory must not exist
    rec["checks"]["real_output_dir"] = REAL_OUT_DIR
    rec["checks"]["real_output_dir_absent"] = not os.path.exists(REAL_OUT_DIR)

    # additional conservative checks
    with open(NPZ + ".sha256") as fh:
        side = fh.read().split()[0]
    rec["checks"]["npz_matches_sidecar"] = (sha256(NPZ) == side)
    cited_ok = {p: rec["files"].get(p, {}).get("observed_sha256", "") is not None and
                str(rec["files"].get(p, {}).get("observed_sha256", "")).startswith(pref)
                for p, pref in AMENDMENT_CITED.items()}
    rec["checks"]["amendment_cited_prefixes_match"] = cited_ok
    rec["checks"]["amendment_cited_prefixes_all_match"] = bool(all(cited_ok.values()))

    # informational (not gated)
    meta = os.path.join(DATA_DIR, "metadata.csv.gz")
    reps = sorted(p for p in glob.glob(os.path.join(DATA_DIR, "*.gz")) if not p.endswith("metadata.csv.gz"))
    agg = hashlib.sha256()
    for p in reps:
        agg.update(os.path.basename(p).encode())
        agg.update(sha256(p).encode())
    rec["informational"] = {"metadata_csv_gz_sha256": sha256(meta),
                            "n_repertoire_files": len(reps),
                            "repertoire_files_aggregate_sha256_of_name_and_hash": agg.hexdigest()}

    gate_conditions = {
        "all_manifest_files_match": rec["checks"]["all_manifest_files_match"],
        "checked_by_c3_run_all_in_manifest_and_match": rec["checks"]["checked_by_c3_run_all_in_manifest_and_match"],
        "amendment_exists_and_hashed": rec["checks"]["amendment_exists_and_hashed"],
        "real_output_dir_absent": rec["checks"]["real_output_dir_absent"],
        "npz_matches_sidecar": rec["checks"]["npz_matches_sidecar"],
        "amendment_cited_prefixes_all_match": rec["checks"]["amendment_cited_prefixes_all_match"],
    }
    rec["gate_conditions"] = gate_conditions
    rec["GATE"] = "PASSED" if all(gate_conditions.values()) else "FAILED"
    rec["this_script"] = {"path": os.path.abspath(__file__), "sha256": sha256(os.path.abspath(__file__))}
    with open(OUT, "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps({"recorded_utc": rec["recorded_utc"], "gate_conditions": gate_conditions,
                      "n_manifest_files_matching": f'{rec["checks"]["n_manifest_files_matching"]}/'
                                                   f'{rec["checks"]["n_manifest_files"]}',
                      "amendment_sha256": rec["amendment_C3A"].get("sha256"),
                      "manifest_sha256": rec["manifest"]["sha256"],
                      "GATE": rec["GATE"]}, indent=1))
    sys.exit(0 if rec["GATE"] == "PASSED" else 2)


if __name__ == "__main__":
    main()
