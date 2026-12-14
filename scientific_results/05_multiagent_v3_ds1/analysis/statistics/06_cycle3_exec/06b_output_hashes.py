#!/usr/bin/env python
"""
06b_output_hashes.py -- record SHA-256 and integrity checks of the frozen Cycle 3 real-label outputs.
V3 Continuation 4, Delegation D22, tcr-ma-statistics. Read-only on all inputs; performs NO analysis
and NO recomputation (it parses the JSON written by c3_run.py only to verify structural integrity).

Writes /workspace/work/statistics/06_cycle3_exec/output_hashes.json; refuses to overwrite.
"""
import datetime
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "output_hashes.json")
OUTDIR = "/workspace/results/statistics/06_cycle3_primary"
EXPECTED = ["cycle3_results.json", "label_vector.json"]
CONDITIONAL = "candidates_hypotheses_only.json"   # written only if P5 <= 0.05
OTHER = [os.path.join(HERE, "prerun_provenance.json"), os.path.join(HERE, "real_run_console_log.txt"),
         os.path.join(HERE, "06a_prerun_provenance.py")]
FROZEN = {"/workspace/work/statistics/05_cycle3/c3_run.py": "8595388aa4b921735084cab8791337fdca5747c974b67005381fbf86440df35a",
          "/workspace/work/statistics/05_cycle3/c3_core.py": "dffc0599ad487187f283330895a653367c59aed0584d737d56471c13c9d123a2",
          "/workspace/results/statistics/05_cycle3_design/label_free_scores.npz":
              "1d9080db7a99dcfca85ce5c1c3ed73e9d2b0a8eeacff1cdde920ea318e71e2a1"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    if os.path.exists(OUT):
        sys.exit(f"refusing to overwrite existing {OUT}")
    rec = {"recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
           "output_dir": OUTDIR, "dir_listing": sorted(os.listdir(OUTDIR)), "outputs": {}, "checks": {}}
    for f in rec["dir_listing"]:
        p = os.path.join(OUTDIR, f)
        rec["outputs"][p] = {"sha256": sha256(p), "size_bytes": os.stat(p).st_size,
                             "mtime_utc": datetime.datetime.fromtimestamp(os.stat(p).st_mtime,
                                                                          datetime.timezone.utc).isoformat()}
    rec["checks"]["expected_files_present"] = all(f in rec["dir_listing"] for f in EXPECTED)
    res = json.load(open(os.path.join(OUTDIR, "cycle3_results.json")))
    lv = json.load(open(os.path.join(OUTDIR, "label_vector.json")))
    pos = res["P5"] <= 0.05
    rec["checks"]["candidates_file_present"] = CONDITIONAL in rec["dir_listing"]
    rec["checks"]["candidates_presence_consistent_with_P5"] = (CONDITIONAL in rec["dir_listing"]) == pos
    rec["checks"]["no_unexpected_files"] = set(rec["dir_listing"]) <= set(EXPECTED + [CONDITIONAL])
    rec["checks"]["labels_field_real"] = res["labels"] == "real" and lv["labels"] == "real"
    rec["checks"]["B_9999"] = res["B"] == 9999
    rec["checks"]["permseed_20261399"] = res["permseed"] == 20261399
    rec["checks"]["manifest_checked_true"] = res["verification"]["manifest_checked"] is True
    rec["checks"]["verification_hashes_match_frozen"] = (
        res["verification"]["sha256_c3_run"] == FROZEN["/workspace/work/statistics/05_cycle3/c3_run.py"]
        and res["verification"]["sha256_c3_core"] == FROZEN["/workspace/work/statistics/05_cycle3/c3_core.py"]
        and res["verification"]["sha256_npz"] == FROZEN["/workspace/results/statistics/05_cycle3_design/label_free_scores.npz"])
    rec["checks"]["label_vector_balanced_50_50_n100"] = len(lv["y"]) == 100 and sum(lv["y"]) == 50
    rec["checks"]["components_frozen_order"] = res["components"] == ["g_ind1", "g_tail", "l5_tail"]
    rec["checks"]["P5_equals_flag_consistency"] = res["flags"]["R3_1_P5_le_0.05"] == pos
    rec["checks"]["statement_field"] = res["statement"]
    rec["frozen_inputs_after_run"] = {p: {"sha256": sha256(p), "match": sha256(p) == h} for p, h in FROZEN.items()}
    rec["other_D22_artifacts"] = {p: sha256(p) for p in OTHER if os.path.exists(p)}
    rec["runtime_s_reported_by_c3_run"] = res["runtime_s"]
    bool_checks = [v for v in rec["checks"].values() if isinstance(v, bool) and v is not None]
    rec["all_integrity_checks_pass"] = bool(all([
        rec["checks"]["expected_files_present"], rec["checks"]["candidates_presence_consistent_with_P5"],
        rec["checks"]["no_unexpected_files"], rec["checks"]["labels_field_real"], rec["checks"]["B_9999"],
        rec["checks"]["permseed_20261399"], rec["checks"]["manifest_checked_true"],
        rec["checks"]["verification_hashes_match_frozen"], rec["checks"]["label_vector_balanced_50_50_n100"],
        rec["checks"]["components_frozen_order"], rec["checks"]["P5_equals_flag_consistency"],
        all(v["match"] for v in rec["frozen_inputs_after_run"].values())]))
    rec["this_script"] = {"path": os.path.abspath(__file__), "sha256": sha256(os.path.abspath(__file__))}
    with open(OUT, "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps(rec, indent=1))
    sys.exit(0 if rec["all_integrity_checks_pass"] else 2)


if __name__ == "__main__":
    main()
