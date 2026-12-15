import sys
import csv
import json
import time
import hashlib
import re
from pathlib import Path
from collections import Counter

base = Path(sys.argv[1])
out = Path(__file__).resolve().parent

frozen_path = (
    out.parent
    / "ds1_cluster_validation"
    / "frozen_cluster.json"
)

expected_sha = (
    "69e061cc4e0c47ea65bc192b6c2c9eb49b"
    "045b50d823f00a4e103d98d85397b1"
)

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

assert sha256(frozen_path) == expected_sha
assert not (out / "scan_summary.json").exists(), \
    "Completed scan already exists"

original = json.loads(frozen_path.read_text())

if isinstance(original, dict):
    original = next(
        v for v in original.values()
        if isinstance(v, list)
        and len(v) == 38
        and all(isinstance(s, str) for s in v)
    )

frozen = {s.encode("ascii") for s in original}

seed = b"CASSLALDPTKSSYEQYF"

assert len(frozen) == 38
assert all(len(s) == 18 for s in frozen)
assert seed in frozen

assert all(
    sum(a != b for a, b in zip(s, seed)) <= 2
    for s in frozen
)

print("=== FROZEN CLUSTER VERIFIED ===")
print("SHA256:", sha256(frozen_path))
print("Members:", len(frozen))
print("Seed:", seed.decode())

with (base / "metadata.csv").open(
    "rt", encoding="utf-8-sig"
) as f:
    filenames = [
        r["filename"] for r in csv.DictReader(f)
    ]

assert len(filenames) == 908
assert len(set(filenames)) == 908

assert all(
    Path(name).name == name
    and (base / name).is_file()
    for name in filenames
)

# Record protocol and input hashes before scanning.

manifest = {
    "frozen_cluster": sha256(frozen_path),
    "protocol": sha256(out / "protocol.md"),
    "scan_script": sha256(Path(__file__)),
    "metadata": sha256(base / "metadata.csv")
}

(out / "freeze_manifest.json").write_text(
    json.dumps(manifest, indent=2)
)

v_pattern = re.compile(rb"TRBV7-9(?:\*[A-Za-z0-9]+)?")
j_pattern = re.compile(rb"TRBJ2-7(?:\*[A-Za-z0-9]+)?")

features = [
    "exact",
    "exact_vj",
    "hamming1",
    "hamming2",
    "hamming2_vj"
]

totals = Counter()
carriers = Counter()
all_exact_members = set()
all_near_members = set()

n_total_rows = 0
t0 = time.time()

print("\n=== SCANNING DS8 WITHOUT LABELS ===")

with (
    (out / "per_repertoire.csv.tmp").open("w") as pf,
    (out / "variant_hits.csv.tmp").open("w") as vf
):

    pw = csv.writer(pf)
    vw = csv.writer(vf)

    pw.writerow([
        "filename", "n_rows", *features
    ])

    vw.writerow([
        "filename",
        "junction_aa",
        "v_call",
        "j_call",
        "hamming_distance",
        "frozen_member",
        "vj_match",
        "n_rows"
    ])

    for i, filename in enumerate(filenames, 1):

        counts = Counter()
        variants = Counter()
        n_rows = 0

        with (base / filename).open("rb") as f:

            header = f.readline().strip().split(b"\t")

            assert header[:3] == [
                b"junction_aa",
                b"v_call",
                b"j_call"
            ]

            for line in f:

                n_rows += 1

                seq = line.partition(b"\t")[0]

                if len(seq) != 18:
                    continue

                # Any sequence within Hamming distance 2
                # must share at least one of three
                # disjoint six-residue blocks with the seed.

                if not (
                    seq[:6] == seed[:6]
                    or seq[6:12] == seed[6:12]
                    or seq[12:] == seed[12:]
                ):
                    continue

                distance = sum(
                    a != b for a, b in zip(seq, seed)
                )

                if distance > 2:
                    continue

                _, v, j, _ = line.split(b"\t", 3)

                is_exact = seq in frozen

                vj_match = bool(
                    v_pattern.fullmatch(v)
                    and j_pattern.fullmatch(j)
                )

                counts["hamming2"] += 1

                if distance <= 1:
                    counts["hamming1"] += 1

                if vj_match:
                    counts["hamming2_vj"] += 1

                if is_exact:
                    counts["exact"] += 1
                    all_exact_members.add(seq)

                    if vj_match:
                        counts["exact_vj"] += 1

                all_near_members.add(seq)

                variants[
                    (seq, v, j, distance,
                     is_exact, vj_match)
                ] += 1

        n_total_rows += n_rows

        pw.writerow([
            filename,
            n_rows,
            *[counts[k] for k in features]
        ])

        for k in features:
            totals[k] += counts[k]
            carriers[k] += int(counts[k] > 0)

        for key, count in sorted(variants.items()):

            seq, v, j, distance, exact, vj = key

            vw.writerow([
                filename,
                seq.decode(),
                v.decode(),
                j.decode(),
                distance,
                int(exact),
                int(vj),
                count
            ])

        if i % 100 == 0 or i == len(filenames):

            print(
                f"Processed {i}/{len(filenames)}",
                f"Exact carriers={carriers['exact']}",
                f"Hamming-2 carriers={carriers['hamming2']}",
                f"Elapsed={time.time() - t0:.1f}s"
            )

(out / "per_repertoire.csv.tmp").replace(
    out / "per_repertoire.csv"
)

(out / "variant_hits.csv.tmp").replace(
    out / "variant_hits.csv"
)

summary = {
    "n_repertoires": len(filenames),
    "n_total_rows": n_total_rows,
    "carrier_counts": dict(carriers),
    "matching_row_counts": dict(totals),
    "distinct_frozen_members_found": len(all_exact_members),
    "distinct_hamming2_sequences_found": len(all_near_members),
    "frozen_members_found": sorted(
        s.decode() for s in all_exact_members
    ),
    "elapsed_seconds": time.time() - t0
}

(out / "scan_summary.json").write_text(
    json.dumps(summary, indent=2)
)

print("\n=== FINAL SCAN SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\n=== FREEZE VERIFICATION ===")

assert sha256(frozen_path) == manifest["frozen_cluster"]
assert sha256(out / "protocol.md") == manifest["protocol"]
assert sha256(Path(__file__)) == manifest["scan_script"]
assert sha256(base / "metadata.csv") == manifest["metadata"]

print("All frozen hashes verified.")
print("Results saved successfully.")
