"""D16 file-evidence record for the Cycle 2 real-label run (NO label computation).

Records SHA-256, size and UTC mtime of the frozen real-run outputs, the post-processing
output, the console log and the two development tries; extracts the label-mode fields of
the dev tries; cross-checks hashes against postprocessing_real.json.input_sha256 and the
pre-run gate record; and checks that the real outputs postdate the hash gate.

Reads files only. Writes exactly one new file:
  /workspace/work/statistics/04_cycle2_exec/output_file_evidence.json
Refuses to overwrite it if it already exists.
"""
import datetime as dt
import hashlib
import json
import os

EXEC = "/workspace/work/statistics/04_cycle2_exec"
PRIM = "/workspace/results/statistics/04_cycle2_primary"
PP = "/workspace/results/statistics/04b_cycle2_postprocessing/postprocessing_real.json"
OUT = os.path.join(EXEC, "output_file_evidence.json")

FILES = {
    "primary/cycle2_results.json": os.path.join(PRIM, "cycle2_results.json"),
    "primary/candidates_top25_per_representation.tsv": os.path.join(PRIM, "candidates_top25_per_representation.tsv"),
    "primary/label_vector.json": os.path.join(PRIM, "label_vector.json"),
    "primary/permutation_statistics.npz": os.path.join(PRIM, "permutation_statistics.npz"),
    "postprocessing_real.json": PP,
    "real_run_console_log.txt": os.path.join(EXEC, "real_run_console_log.txt"),
    "dev_tries/pp_try1.json": os.path.join(EXEC, "dev_tries", "pp_try1.json"),
    "dev_tries/pp_try2.json": os.path.join(EXEC, "dev_tries", "pp_try2.json"),
}
# extra cross-check items (code / gate record; not label-dependent)
EXTRA = {
    "04b_postprocess.py": os.path.join(EXEC, "04b_postprocess.py"),
    "prerun_provenance.json": os.path.join(EXEC, "prerun_provenance.json"),
    "c2_run.py": "/workspace/work/statistics/03_cycle2/c2_run.py",
    "c2_core.py": "/workspace/work/statistics/03_cycle2/c2_core.py",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def utc(ts):
    return dt.datetime.fromtimestamp(ts, tz=dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def describe(path):
    st = os.stat(path)
    return {"path": path, "sha256": sha256(path), "size_bytes": st.st_size,
            "mtime_utc": utc(st.st_mtime), "mtime_epoch": st.st_mtime}


def main():
    if os.path.exists(OUT):
        raise SystemExit(f"refusing to overwrite {OUT}")
    rec = {"script": os.path.abspath(__file__),
           "recorded_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "purpose": "file evidence only; no label computation",
           "files": {k: describe(p) for k, p in FILES.items()},
           "extra_cross_check_files": {k: describe(p) for k, p in EXTRA.items()}}

    # dev-try label-mode fields
    dev = {}
    for k in ("dev_tries/pp_try1.json", "dev_tries/pp_try2.json"):
        with open(FILES[k]) as f:
            j = json.load(f)
        dev[k] = {f: j.get(f) for f in ("label_mode", "label_vector_mode", "in_dir",
                                        "started_utc", "script_sha256", "status")}
    rec["dev_tries_label_fields"] = dev
    rec["dev_tries_all_random"] = all(
        v["label_mode"] == "random" and v["label_vector_mode"] == "random"
        and "dress_rehearsal_random" in (v["in_dir"] or "") for v in dev.values())

    # cross-check against postprocessing input_sha256 and gate record
    with open(PP) as f:
        pp = json.load(f)
    with open(EXTRA["prerun_provenance.json"]) as f:
        prov = json.load(f)
    ish = pp["input_sha256"]
    cc = {}
    for name in ("cycle2_results.json", "candidates_top25_per_representation.tsv",
                 "label_vector.json", "permutation_statistics.npz"):
        cc[name] = rec["files"]["primary/" + name]["sha256"] == ish[name]
    rec["primary_hashes_match_postprocessing_input_sha256"] = cc
    rec["postprocessing_script_sha256_equals_gate_recorded"] = (
        rec["extra_cross_check_files"]["04b_postprocess.py"]["sha256"]
        == prov["pre_run_records"]["postprocess_04b"]["sha256"] == pp["script_sha256"])
    rec["c2_run_sha256_equals_manifest"] = (
        rec["extra_cross_check_files"]["c2_run.py"]["sha256"]
        == prov["frozen_manifest_checks"]["real_run_script_c2_run"]["expected"])
    rec["c2_core_sha256_equals_manifest"] = (
        rec["extra_cross_check_files"]["c2_core.py"]["sha256"]
        == prov["frozen_manifest_checks"]["real_run_module_c2_core"]["expected"])
    rec["postprocessing_label_fields"] = {f: pp.get(f) for f in ("label_mode", "label_vector_mode", "in_dir", "started_utc")}

    # timing relative to the hash gate
    gate = dt.datetime.strptime(prov["recorded_utc"], "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=dt.timezone.utc).timestamp()
    rec["gate_recorded_utc"] = prov["recorded_utc"]
    rec["gate_result"] = prov["GATE"]
    rec["gate_real_results_dir_existed"] = prov["real_results_dir_exists"]
    rec["gate_real_results_file_existed"] = prov["real_results_file_exists"]
    prim_keys = [k for k in FILES if k.startswith("primary/")]
    rec["primary_outputs_postdate_gate"] = {k: rec["files"][k]["mtime_epoch"] > gate for k in prim_keys}
    rec["postprocessing_postdates_primary"] = rec["files"]["postprocessing_real.json"]["mtime_epoch"] > max(
        rec["files"][k]["mtime_epoch"] for k in prim_keys)
    rec["dev_tries_predate_gate"] = {k: rec["files"][k]["mtime_epoch"] < gate for k in dev}
    span = [rec["files"][k]["mtime_epoch"] for k in prim_keys]
    rec["primary_outputs_mtime_span_s"] = max(span) - min(span)
    rec["primary_outputs_seconds_after_gate"] = {"min": min(span) - gate, "max": max(span) - gate}
    rec["single_invocation_basis"] = [
        "gate record shows results dir and cycle2_results.json absent at gate time",
        "c2_run.py lines 161-162 raise SystemExit if cycle2_results.json exists for --labels real",
        "all four primary outputs have mtimes within one short window after the gate",
        "console log records one invocation",
    ]
    with open(OUT, "w") as f:
        json.dump(rec, f, indent=1)
    print(json.dumps({k: rec[k] for k in (
        "dev_tries_all_random", "primary_hashes_match_postprocessing_input_sha256",
        "postprocessing_script_sha256_equals_gate_recorded", "c2_run_sha256_equals_manifest",
        "c2_core_sha256_equals_manifest", "primary_outputs_postdate_gate",
        "postprocessing_postdates_primary", "dev_tries_predate_gate",
        "primary_outputs_mtime_span_s", "primary_outputs_seconds_after_gate")}, indent=1))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
