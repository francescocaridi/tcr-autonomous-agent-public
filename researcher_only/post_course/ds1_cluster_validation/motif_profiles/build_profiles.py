import sys
import csv
import json
import time
from pathlib import Path
from collections import Counter, defaultdict

import numpy as np

base = Path(sys.argv[1])
out = Path(__file__).resolve().parent

filenames = json.loads(
    (out.parent / "discovery_files.json").read_text()
)

alphabet = "ACDEFGHIKLMNPQRSTVWY"

lut = np.full(256, -1, dtype=np.int32)

for i, aa in enumerate(alphabet):
    lut[ord(aa)] = i

patterns = {
    "contiguous": (0, 1, 2),
    "gapped": (0, 2, 4)
}

profiles = {
    name: np.zeros((len(filenames), 8000), dtype=np.int64)
    for name in patterns
}

vj_profiles = []
length_profiles = []

t0 = time.time()

print("=== BUILDING LABEL-FREE MOTIF PROFILES ===")

for i, filename in enumerate(filenames):

    path = base / filename.removesuffix(".gz")

    sequences = defaultdict(list)
    vj = Counter()
    lengths = Counter()
    n_rows = 0

    with path.open("rt") as f:

        for row in csv.DictReader(f, delimiter="\t"):

            seq = row["junction_aa"]

            n_rows += 1
            lengths[len(seq)] += 1

            pair = row["v_call"] + "|" + row["j_call"]
            vj[pair] += 1

            # Remove three terminal residues on each side.
            central = seq[3:-3]

            if central:
                sequences[len(central)].append(central)

    assert n_rows == 25000

    vj_profiles.append(dict(vj))
    length_profiles.append(dict(lengths))

    for length, seqs in sequences.items():

        arr = np.frombuffer(
            "".join(seqs).encode("ascii"),
            dtype=np.uint8
        ).reshape(len(seqs), length)

        arr = lut[arr]

        for name, offsets in patterns.items():

            span = max(offsets) + 1
            width = length - span + 1

            if width <= 0:
                continue

            a = arr[:, offsets[0]:offsets[0] + width]
            b = arr[:, offsets[1]:offsets[1] + width]
            c = arr[:, offsets[2]:offsets[2] + width]

            valid = (a >= 0) & (b >= 0) & (c >= 0)

            ids = a * 400 + b * 20 + c

            profiles[name][i] += np.bincount(
                ids[valid],
                minlength=8000
            )

    if (i + 1) % 40 == 0:
        print(
            f"Processed {i + 1}/{len(filenames)}",
            f"Elapsed: {time.time() - t0:.1f}s"
        )

np.savez_compressed(
    out / "motif_counts.npz",
    **profiles
)

(out / "vj_counts.json").write_text(
    json.dumps(vj_profiles)
)

(out / "length_counts.json").write_text(
    json.dumps(length_profiles)
)

(out / "repertoire_order.json").write_text(
    json.dumps(filenames, indent=2)
)

summary = {
    "n_repertoires": len(filenames),
    "alphabet": alphabet,
    "terminal_trim": 3,
    "patterns": patterns,
    "elapsed_seconds": time.time() - t0
}

print("\n=== FEATURE SUMMARY ===")

for name, X in profiles.items():

    totals = X.sum(axis=1)

    info = {
        "shape": list(X.shape),
        "observed_motifs": int((X.sum(axis=0) > 0).sum()),
        "total_occurrences": int(X.sum()),
        "min_occurrences_per_repertoire": int(totals.min()),
        "max_occurrences_per_repertoire": int(totals.max())
    }

    summary[name] = info

    print(name, json.dumps(info, indent=2))

summary["distinct_vj_pairs"] = len(
    set().union(*(set(d) for d in vj_profiles))
)

summary["distinct_lengths"] = sorted(
    set().union(*(set(d) for d in length_profiles))
)

(out / "summary.json").write_text(
    json.dumps(summary, indent=2)
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\nProfiles saved successfully.")
