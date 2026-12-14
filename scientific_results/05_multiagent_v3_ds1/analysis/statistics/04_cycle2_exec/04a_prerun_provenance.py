"""D15 Step 2: pre-run provenance and hash gate for the single authorised Cycle 2 real-label run.

- sha256 of every file listed in freeze_manifest_cycle2.json, compared with the manifest;
- sha256 + mtime of amendment C2-A, the D14 review and the final tested 04b_postprocess.py;
- consistency of 04b sha256 with the script hash recorded in its rehearsal test output;
- current UTC time;
- confirms that /workspace/results/statistics/04_cycle2_primary/cycle2_results.json does NOT exist;
- writes /workspace/work/statistics/04_cycle2_exec/prerun_provenance.json (refuses to overwrite).
Exit code 0 = GATE PASSED; 3 = GATE FAILED (do NOT run the real-label analysis).
"""
import os
import sys
import json
import time
import hashlib
import platform

MANIFEST = "/workspace/results/statistics/03_cycle2_design/freeze_manifest_cycle2.json"
OUT = "/workspace/work/statistics/04_cycle2_exec/prerun_provenance.json"
REAL_DIR = "/workspace/results/statistics/04_cycle2_primary"
REAL_RES = os.path.join(REAL_DIR, "cycle2_results.json")
EXTRA = {
    "amendment_C2A": "/workspace/results/coordination/amendment_C2A_pre_observation_clarifications.md",
    "reviewer_D14": "/workspace/results/coordination/14_reviewer_cycle2_prereg_review.md",
    "postprocess_04b": "/workspace/work/statistics/04_cycle2_exec/04b_postprocess.py",
    "postprocess_rehearsal_test_output": "/workspace/work/statistics/04_cycle2_exec/postprocess_rehearsal_random.json",
}
CRITICAL = ("design_document", "real_run_script_c2_run", "real_run_module_c2_core")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def mtime_utc(path):
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(os.path.getmtime(path)))


def main():
    if os.path.exists(OUT):
        raise SystemExit(f"refusing to overwrite existing provenance record: {OUT}")
    rec = {"recorded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "python": platform.python_version(),
           "manifest": MANIFEST, "manifest_sha256": sha256(MANIFEST)}
    with open(MANIFEST) as fh:
        man = json.load(fh)
    rec["manifest_freeze_utc"] = man["freeze_utc"]
    rec["real_label_command"] = man["real_label_command"]
    checks = {}
    for key, e in man["sha256"].items():
        p = e["path"]
        if not os.path.exists(p):
            checks[key] = {"path": p, "expected": e["sha256"], "observed": None, "match": False, "exists": False}
            continue
        obs = sha256(p)
        checks[key] = {"path": p, "expected": e["sha256"], "observed": obs, "match": obs == e["sha256"],
                       "exists": True, "mtime_utc": mtime_utc(p), "critical": key in CRITICAL}
    rec["frozen_manifest_checks"] = checks
    rec["all_manifest_hashes_match"] = all(v["match"] for v in checks.values())
    rec["critical_hashes_match"] = all(checks[k]["match"] for k in CRITICAL)
    extra = {}
    for k, p in EXTRA.items():
        extra[k] = {"path": p, "exists": os.path.exists(p)}
        if os.path.exists(p):
            extra[k].update({"sha256": sha256(p), "mtime_utc": mtime_utc(p), "size_bytes": os.path.getsize(p)})
    rec["pre_run_records"] = extra
    rh = None
    if extra["postprocess_rehearsal_test_output"]["exists"]:
        with open(EXTRA["postprocess_rehearsal_test_output"]) as fh:
            rt = json.load(fh)
        rh = rt.get("script_sha256")
        rec["rehearsal_test"] = {"status": rt.get("status"), "self_tests_all_pass": rt.get("self_tests_all_pass"),
                                 "script_sha256_in_test_output": rh, "label_mode": rt.get("label_mode")}
    rec["postprocess_sha256_equals_tested_version"] = bool(rh is not None and rh == extra["postprocess_04b"].get("sha256"))
    rec["real_results_dir_exists"] = os.path.exists(REAL_DIR)
    rec["real_results_file_exists"] = os.path.exists(REAL_RES)
    gate = (rec["all_manifest_hashes_match"] and not rec["real_results_file_exists"]
            and rec["postprocess_sha256_equals_tested_version"]
            and all(v["exists"] for v in extra.values()))
    rec["GATE"] = "PASSED" if gate else "FAILED"
    if not gate:
        rec["abort_reasons"] = [r for r, bad in (
            ("frozen manifest hash mismatch", not rec["all_manifest_hashes_match"]),
            ("real-label results already exist", rec["real_results_file_exists"]),
            ("04b sha256 differs from the tested version", not rec["postprocess_sha256_equals_tested_version"]),
            ("a pre-run record file is missing", not all(v["exists"] for v in extra.values()))) if bad]
    with open(OUT, "w") as fh:
        json.dump(rec, fh, indent=1)
    print(f"GATE {rec['GATE']}; manifest hashes match: {rec['all_manifest_hashes_match']} "
          f"({sum(v['match'] for v in checks.values())}/{len(checks)}); critical match: {rec['critical_hashes_match']}; "
          f"real results file exists: {rec['real_results_file_exists']}; "
          f"04b == tested: {rec['postprocess_sha256_equals_tested_version']}; recorded {rec['recorded_utc']}", flush=True)
    sys.exit(0 if gate else 3)


if __name__ == "__main__":
    main()
