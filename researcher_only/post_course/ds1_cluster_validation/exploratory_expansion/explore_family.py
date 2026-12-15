import csv
import gzip
import json
from pathlib import Path
from collections import Counter

import numpy as np
from sklearn.metrics import (
    roc_auc_score,
    average_precision_score
)

root = Path(__file__).resolve().parent
data = Path.home() / "tcr_airrml25_discovery_320"

cluster = json.loads(
    (root.parent / "frozen_cluster.json").read_text()
)

members = set(cluster["members"])
seed = "CASSLALDPTKSSYEQYF"
L = len(seed)

assert len(members) == 38

seed_arr = np.frombuffer(
    seed.encode("ascii"), dtype=np.uint8
)

with gzip.open(data / "metadata.csv.gz", "rt") as f:
    meta = list(csv.DictReader(f))

assert len(meta) == 320

frozen_files = set(json.loads(
    (root.parent / "discovery_files.json").read_text()
))

assert {r["filename"] for r in meta} == frozen_files
assert Counter(r["label_positive"] for r in meta) == {
    "True": 160, "False": 160
}

records = []
variants = {}

for i, r in enumerate(meta, 1):

    with gzip.open(data / r["filename"], "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        seqs = [x["junction_aa"] for x in reader]

    assert len(seqs) == 25000

    exact_count = len(members.intersection(seqs))

    same_length = sorted({
        s for s in seqs if len(s) == L
    })

    if same_length:
        arr = np.frombuffer(
            "".join(same_length).encode("ascii"),
            dtype=np.uint8
        ).reshape(-1, L)

        distances = (arr != seed_arr).sum(axis=1)

        min_dist = int(distances.min())
        count1 = int((distances <= 1).sum())
        count2 = int((distances <= 2).sum())

        for j in np.flatnonzero(distances <= 2):
            s = same_length[j]

            v = variants.setdefault(s, {
                "sequence": s,
                "distance": int(distances[j]),
                "original_member": int(s in members),
                "positive_carriers": 0,
                "negative_carriers": 0
            })

            key = (
                "positive_carriers"
                if r["label_positive"] == "True"
                else "negative_carriers"
            )
            v[key] += 1

    else:
        min_dist = L + 1
        count1 = count2 = 0

    records.append({
        "repertoire_id": r["repertoire_id"],
        "label": int(r["label_positive"] == "True"),
        "A_exact_presence": int(exact_count > 0),
        "B_hamming1_presence": int(count1 > 0),
        "C_hamming2_presence": int(count2 > 0),
        "D_negative_min_distance": -min_dist,
        "E_exact_count": exact_count,
        "F_hamming1_count": count1,
        "G_hamming2_count": count2
    })

    if i % 40 == 0:
        print(f"Processed {i}/320", flush=True)

y = np.array([r["label"] for r in records])
a = np.array([r["A_exact_presence"] for r in records])

assert int(a[y == 1].sum()) == 47
assert int(a[y == 0].sum()) == 6

print("\n=== DISCOVERY SCORE COMPARISON ===")
print(f"{'Score':32s} {'AUROC':>8s} {'AUPRC':>8s}")

summary = []

for key in list(records[0])[2:]:
    score = np.array([r[key] for r in records])

    auc = roc_auc_score(y, score)
    ap = average_precision_score(y, score)

    result = {
        "score": key,
        "auroc": float(auc),
        "average_precision": float(ap)
    }

    print(f"{key:32s} {auc:8.4f} {ap:8.4f}")

    if key != "D_negative_min_distance":
        carrier = score > 0

        pos = int(carrier[y == 1].sum())
        neg = int(carrier[y == 0].sum())

        result.update({
            "positive_carriers": pos,
            "negative_carriers": neg,
            "sensitivity": pos / 160,
            "specificity": 1 - neg / 160
        })

        print(
            f"  POS={pos}/160  NEG={neg}/160"
            f"  Sens={pos/160:.3f}"
            f"  Spec={1-neg/160:.3f}"
        )

    summary.append(result)

print("\n=== FAMILY EXPANSION ===")

for radius in (0, 1, 2):
    vs = [
        v for v in variants.values()
        if v["distance"] <= radius
    ]

    novel = sum(
        not v["original_member"] for v in vs
    )

    print(
        f"Radius {radius}: "
        f"{len(vs)} distinct sequences, "
        f"{novel} outside original cluster"
    )

for name, rows in [
    ("discovery_scores.csv", records),
    ("family_variants.csv", list(variants.values()))
]:
    with (root / name).open("x") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0])
        )
        writer.writeheader()
        writer.writerows(rows)

with (root / "summary.json").open("x") as f:
    json.dump(summary, f, indent=2)

print("\nExploratory analysis completed.")
