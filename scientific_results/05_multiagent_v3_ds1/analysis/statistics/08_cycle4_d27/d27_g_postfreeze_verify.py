"""D27 post-freeze verification (no labels). Checks that every file in freeze_manifest_cycle4.json matches its
current SHA-256, that all inherited D26 files are unchanged since the start of D27 (d27_audit.json), that the
real-run output directory does not exist, and records hashes of post-manifest artifacts (rehearsal, tests).
Writes /workspace/work/statistics/08_cycle4_d27/d27_postfreeze_record.json (refuses to overwrite)."""
import os
import sys
import json
import hashlib

WD = "/workspace/work/statistics/08_cycle4_d27"
MAN = "/workspace/results/statistics/08_cycle4_design/freeze_manifest_cycle4.json"
OUT = os.path.join(WD, "d27_postfreeze_record.json")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main():
    if os.path.exists(OUT):
        sys.exit("ABORT: output exists")
    man = json.load(open(MAN))
    mism = {p: [h, sha(p)] for p, h in man["files"].items() if sha(p) != h}
    aud = json.load(open(os.path.join(WD, "d27_audit.json")))
    inh = {p: [v["sha256"], sha(p)] for p, v in aud["inherited_files"].items() if sha(p) != v["sha256"]}
    post = {}
    for sub in ("rehearsal_random",):
        for f in sorted(os.listdir(os.path.join(WD, sub))):
            p = os.path.join(WD, sub, f)
            post[p] = sha(p)
    for f in ("d27_f_hashgate_test.py", "d27_hashgate_test.json", "d27_g_postfreeze_verify.py",
              "scratch_manifest_debug.json", "scratch_manifest_debug2.json", "scratch_manifest_debug3.json"):
        post[os.path.join(WD, f)] = sha(os.path.join(WD, f))
    rec = {"real_labels_read": False, "manifest": MAN, "manifest_sha256": sha(MAN),
           "manifest_entries": len(man["files"]), "manifest_mismatches": mism,
           "inherited_files_checked": len(aud["inherited_files"]), "inherited_files_changed": inh,
           "real_output_dir_exists": os.path.exists(man["real_output_dir"]),
           "post_manifest_artifacts": post}
    reh = json.load(open(os.path.join(WD, "rehearsal_random", "cycle4_results.json")))
    rec["rehearsal_summary"] = {"labels": reh["labels"], "seed": reh["random_label_seed"], "B": reh["B"],
                                "permseed": reh["permseed"], "hash_gate_passed": reh["verification"]["hash_gate_passed"],
                                "manifest_used": reh["verification"]["manifest"], "P6": reh["P6"],
                                "P6_mc_ci95": reh["P6_mc_ci95"], "runtime_s": reh["runtime_s"],
                                "reading_category": reh["reading_category"], "top_level_keys": sorted(reh.keys()),
                                "candidates_file": reh.get("candidates_file"),
                                "verification_sha256_equal_manifest": all(
                                    reh["verification"]["sha256"][k] == man["files"][p] for k, p in
                                    zip(("runner", "h7_core", "c3_core", "npz", "npz_sidecar", "prereg"), man["checked_by_h7_run"]))}
    json.dump(rec, open(OUT, "w"), indent=1)
    print("manifest sha256", rec["manifest_sha256"], "entries", rec["manifest_entries"], "mismatches", mism)
    print("inherited changed", inh, "of", rec["inherited_files_checked"])
    print("real output dir exists", rec["real_output_dir_exists"])
    print("rehearsal", rec["rehearsal_summary"])
    for p, h in post.items():
        print(h, p)


if __name__ == "__main__":
    main()
