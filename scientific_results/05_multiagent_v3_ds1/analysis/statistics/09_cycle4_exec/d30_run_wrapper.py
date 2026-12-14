"""D30 thin wrapper for the SINGLE frozen real-label execution of Cycle 4 primary test P6 (H7).

Implements the Coordinator's pre-declared contingency (cycle4_preexecution_record_and_contingency.md, section 3.1):
  (a) abort unless SHA-256(freeze_manifest_cycle4.json) equals the post-freeze record value;
  (b) abort if the real output directory already exists;
  (c) write a pre-run provenance JSON (timestamp, manifest hash, exact command, SHA-256 of the six gated files);
  (d) launch EXACTLY the frozen command as a subprocess (no added arguments), capturing stdout+stderr to
      real_run_console_log.txt (outside the output directory);
  (e) record exit status and wall time;
  (f) on success, write SHA-256 of every file in the output directory to output_hashes.json.
This wrapper never reads, parses or computes on labels. It does not modify any frozen file.
"""
import os
import sys
import json
import time
import hashlib
import datetime
import subprocess

EXEC_DIR = "/workspace/work/statistics/09_cycle4_exec"
MANIFEST = "/workspace/results/statistics/08_cycle4_design/freeze_manifest_cycle4.json"
EXPECTED_MANIFEST_SHA = "b9dbba152e8e3e345ba8cc43a14b7fe407cc1c4d10cd2020f870ab39a7a6276e"
OUT_REAL = "/workspace/results/statistics/09_cycle4_primary"
RUNNER = "/workspace/work/statistics/08_cycle4_d27/h7_run.py"
GATED = {
    "runner": RUNNER,
    "h7_core": "/workspace/work/statistics/08_cycle4/h7_core.py",
    "c3_core": "/workspace/work/statistics/05_cycle3/c3_core.py",
    "npz": "/workspace/results/statistics/08_cycle4_design/label_free_structure_cycle4.npz",
    "npz_sidecar": "/workspace/results/statistics/08_cycle4_design/label_free_structure_cycle4.npz.sha256",
    "prereg": "/workspace/results/statistics/08_cycle4_design/design_preregistration_cycle4.md",
}
COMMAND_LITERAL = '"$HOME/tcr_science_v2_env/bin/python" /workspace/work/statistics/08_cycle4_d27/h7_run.py --labels real'
PRE_JSON = os.path.join(EXEC_DIR, "pre_run_provenance.json")
POST_JSON = os.path.join(EXEC_DIR, "post_run_record.json")
LOG = os.path.join(EXEC_DIR, "real_run_console_log.txt")
OUT_HASHES = os.path.join(EXEC_DIR, "output_hashes.json")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def main():
    # single-invocation guard: refuse if a previous wrapper run left records
    for p in (PRE_JSON, POST_JSON, LOG):
        if os.path.exists(p):
            sys.exit(f"WRAPPER ABORT: previous execution record exists, refusing to re-run: {p}")
    # (a) manifest hash check
    if not os.path.exists(MANIFEST):
        sys.exit(f"WRAPPER ABORT: manifest not found: {MANIFEST}")
    msha = sha(MANIFEST)
    if msha != EXPECTED_MANIFEST_SHA:
        sys.exit(f"WRAPPER ABORT: manifest SHA-256 {msha} != expected {EXPECTED_MANIFEST_SHA}")
    print(f"[wrapper] manifest SHA-256 OK: {msha}", flush=True)
    # (b) output directory must not exist
    if os.path.exists(OUT_REAL):
        sys.exit(f"WRAPPER ABORT: output directory already exists: {OUT_REAL}")
    # (c) pre-run provenance
    home = os.environ.get("HOME", "")
    py = os.path.join(home, "tcr_science_v2_env/bin/python")
    argv = [py, RUNNER, "--labels", "real"]
    man = json.load(open(MANIFEST))
    gated = {}
    for k, p in GATED.items():
        h = sha(p)
        gated[k] = {"path": p, "sha256": h, "manifest_sha256": man.get("files", {}).get(p),
                    "matches_manifest": man.get("files", {}).get(p) == h}
    pre = {"delegation": "D30", "timestamp_utc_pre": now(), "manifest_path": MANIFEST, "manifest_sha256": msha,
           "manifest_sha256_expected": EXPECTED_MANIFEST_SHA, "manifest_check_passed": True,
           "output_dir_absent_pre": True, "command_literal": COMMAND_LITERAL, "argv_expanded": argv,
           "cwd": "/workspace", "gated_files": gated,
           "note": "Wrapper does not read labels; the runner performs its own hash gate before any label read."}
    with open(PRE_JSON, "x") as fh:
        json.dump(pre, fh, indent=1)
    print(f"[wrapper] gated files match manifest: {all(v['matches_manifest'] for v in gated.values())}", flush=True)
    print(f"[wrapper] launching: {argv}", flush=True)
    # (d) launch the frozen command exactly once
    t0 = time.perf_counter()
    start = now()
    with open(LOG, "x") as lf:
        proc = subprocess.run(argv, stdout=lf, stderr=subprocess.STDOUT, cwd="/workspace")
    wall = time.perf_counter() - t0
    # (e) record exit status and wall time
    post = {"timestamp_utc_start": start, "timestamp_utc_end": now(), "exit_status": proc.returncode,
            "wall_time_s": wall, "console_log": LOG, "output_dir_exists_post": os.path.exists(OUT_REAL)}
    # (f) output hashes on success
    if proc.returncode == 0 and os.path.isdir(OUT_REAL):
        hashes = {}
        for name in sorted(os.listdir(OUT_REAL)):
            p = os.path.join(OUT_REAL, name)
            if os.path.isfile(p):
                hashes[p] = sha(p)
        with open(OUT_HASHES, "x") as fh:
            json.dump({"timestamp_utc": now(), "output_dir": OUT_REAL, "sha256": hashes}, fh, indent=1)
        post["output_hashes_file"] = OUT_HASHES
        post["output_files"] = sorted(hashes)
    with open(POST_JSON, "x") as fh:
        json.dump(post, fh, indent=1)
    print(f"[wrapper] exit status {proc.returncode}; wall time {wall:.1f} s", flush=True)
    print("[wrapper] ---- console log ----", flush=True)
    print(open(LOG).read(), flush=True)
    sys.exit(0 if proc.returncode == 0 else 3)


if __name__ == "__main__":
    main()
