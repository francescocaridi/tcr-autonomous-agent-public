"""D27 step C1.5b: verify that the h7_run.py hash gate FAILS on deliberate mismatches (random labels only).
Uses temporary copies in $TMPDIR; frozen files are never edited. Every test must abort before any output
directory is created. Writes /workspace/work/statistics/08_cycle4_d27/d27_hashgate_test.json (no overwrite).
"""
import os
import sys
import json
import shutil
import hashlib
import subprocess

PY = sys.executable
WD = "/workspace/work/statistics/08_cycle4_d27"
RUN = os.path.join(WD, "h7_run.py")
MAN = "/workspace/results/statistics/08_cycle4_design/freeze_manifest_cycle4.json"
OUT = os.path.join(WD, "d27_hashgate_test.json")
TMP = os.path.join(os.environ.get("TMPDIR", "/tmp/claude"), "d27_hashgate")
H7CORE = "/workspace/work/statistics/08_cycle4/h7_core.py"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def run(args, outdir):
    r = subprocess.run([PY] + args + ["--labels", "random", "--out", outdir], capture_output=True, text=True, timeout=600)
    return {"cmd": " ".join([os.path.basename(PY)] + args + ["--labels", "random", "--out", outdir]),
            "returncode": r.returncode, "stderr_tail": r.stderr.strip()[-300:], "stdout_tail": r.stdout.strip()[-300:],
            "outdir_created": os.path.exists(outdir)}


def main():
    if os.path.exists(OUT):
        sys.exit("ABORT: output exists")
    os.makedirs(TMP, exist_ok=True)
    before = {p: sha(p) for p in (RUN, MAN, H7CORE)}
    man = json.load(open(MAN))
    tests = {}
    # T1: tampered copy of the runner (one appended comment line) -> not the frozen file -> must abort
    t1 = os.path.join(TMP, "h7_run_tampered_copy.py")
    shutil.copyfile(RUN, t1)
    with open(t1, "a") as fh:
        fh.write("# deliberate tamper for hash-gate test\n")
    tests["T1_tampered_runner_copy"] = run([t1], os.path.join(TMP, "out_T1"))
    # T2: manifest copy with a wrong h7_core.py hash
    m2 = json.loads(json.dumps(man))
    m2["files"][H7CORE] = "0" * 64
    p2 = os.path.join(TMP, "manifest_bad_h7core.json")
    json.dump(m2, open(p2, "w"))
    tests["T2_manifest_wrong_h7_core_hash"] = run([RUN, "--manifest", p2], os.path.join(TMP, "out_T2"))
    # T3: manifest copy with a wrong runner hash
    m3 = json.loads(json.dumps(man))
    m3["files"][RUN] = "f" * 64
    p3 = os.path.join(TMP, "manifest_bad_runner.json")
    json.dump(m3, open(p3, "w"))
    tests["T3_manifest_wrong_runner_hash"] = run([RUN, "--manifest", p3], os.path.join(TMP, "out_T3"))
    # T4: manifest copy with altered frozen parameters
    m4 = json.loads(json.dumps(man))
    m4["parameters"]["B_real"] = 999
    p4 = os.path.join(TMP, "manifest_bad_params.json")
    json.dump(m4, open(p4, "w"))
    tests["T4_manifest_wrong_parameters"] = run([RUN, "--manifest", p4], os.path.join(TMP, "out_T4"))
    # T5: manifest copy missing the npz entry
    m5 = json.loads(json.dumps(man))
    npz = "/workspace/results/statistics/08_cycle4_design/label_free_structure_cycle4.npz"
    del m5["files"][npz]
    p5 = os.path.join(TMP, "manifest_missing_npz.json")
    json.dump(m5, open(p5, "w"))
    tests["T5_manifest_missing_npz_entry"] = run([RUN, "--manifest", p5], os.path.join(TMP, "out_T5"))
    # T6: existing output directory (the rehearsal directory) -> refuse to overwrite
    r6 = subprocess.run([PY, RUN, "--labels", "random"], capture_output=True, text=True, timeout=600)
    tests["T6_existing_default_output_dir"] = {"cmd": "h7_run.py --labels random (default out exists)", "returncode": r6.returncode,
                                               "stderr_tail": r6.stderr.strip()[-300:]}
    expect = {"T1_tampered_runner_copy": "is not listed in the freeze manifest",
              "T2_manifest_wrong_h7_core_hash": "SHA-256 mismatch for " + H7CORE,
              "T3_manifest_wrong_runner_hash": "SHA-256 mismatch for " + RUN,
              "T4_manifest_wrong_parameters": "manifest parameters do not match",
              "T5_manifest_missing_npz_entry": "is not listed in the freeze manifest",
              "T6_existing_default_output_dir": "refusing to overwrite"}
    for k, v in tests.items():
        v["expected_message"] = expect[k]
        v["aborted_as_expected"] = bool(v["returncode"] != 0 and expect[k] in v["stderr_tail"] and not v.get("outdir_created", False))
    after = {p: sha(p) for p in (RUN, MAN, H7CORE)}
    res = {"real_labels_read": False, "tmpdir": TMP, "tests": tests, "frozen_files_unchanged": before == after,
           "all_aborted_as_expected": all(v["aborted_as_expected"] for v in tests.values())}
    json.dump(res, open(OUT, "w"), indent=1)
    for k, v in tests.items():
        print(k, v["returncode"], v["aborted_as_expected"], "|", v["stderr_tail"])
    print("frozen files unchanged:", res["frozen_files_unchanged"], "all as expected:", res["all_aborted_as_expected"])


if __name__ == "__main__":
    main()
