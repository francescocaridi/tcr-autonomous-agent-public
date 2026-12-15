import sys
import csv
import json
import time
from pathlib import Path
from collections import defaultdict

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

assert len(sys.argv) == 2

base = Path(sys.argv[1])
out = Path(__file__).resolve().parent
root = out.parent

filenames = json.loads(
    (root / "discovery_files.json").read_text()
)

groups = defaultdict(dict)
t0 = time.time()

print("=== READING ORIGINAL DISCOVERY ===")

for i, filename in enumerate(filenames):
    path = base / filename.removesuffix(".gz")
    bit = 1 << i

    with path.open("rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            seq = r["junction_aa"]
            v = r["v_call"]
            j = r["j_call"]

            if not seq:
                continue

            group = groups[(v, j, len(seq))]
            group[seq] = group.get(seq, 0) | bit

    if (i + 1) % 40 == 0:
        print(f"Processed {i + 1}/{len(filenames)}")

n_groups = len(groups)
n_triples = sum(len(g) for g in groups.values())

print("\n=== INPUT SUMMARY ===")
print("V/J/length groups:", n_groups)
print("Distinct AA/V/J triples:", n_triples)

n_candidates = 0
n_components_ge2 = 0
n_edges = 0
processed = 0

def carrier_indices(mask):
    indices = []

    while mask:
        bit = mask & -mask
        indices.append(bit.bit_length() - 1)
        mask ^= bit

    return indices

print("\n=== BUILDING V/J-AWARE FAMILIES ===")

tmp = out / "families.jsonl.tmp"

with tmp.open("w") as f:

    while groups:
        (v, j, length), group = groups.popitem()
        processed += 1

        if len(group) < 2:
            continue

        seqs = sorted(group)

        arr = np.frombuffer(
            "".join(seqs).encode("ascii"),
            dtype=np.uint8
        ).reshape(len(seqs), length)

        edges_a = []
        edges_b = []

        for pos in range(length):
            masked = arr.copy()
            masked[:, pos] = 0

            keys = masked.view(
                dtype=f"S{length}"
            ).ravel()

            order = np.argsort(keys, kind="stable")
            ordered = keys[order]

            same = ordered[1:] == ordered[:-1]

            if same.any():
                edges_a.append(order[:-1][same])
                edges_b.append(order[1:][same])

        if not edges_a:
            continue

        a = np.concatenate(edges_a)
        b = np.concatenate(edges_b)

        n_edges += len(a)

        graph = sparse.coo_matrix(
            (np.ones(len(a), dtype=np.int8), (a, b)),
            shape=(len(seqs), len(seqs))
        ).tocsr()

        ncomp, comp = connected_components(
            graph,
            directed=False
        )

        sizes = np.bincount(comp, minlength=ncomp)
        n_components_ge2 += int((sizes >= 2).sum())

        components = defaultdict(list)

        for idx in np.flatnonzero(sizes[comp] >= 2):
            components[int(comp[idx])].append(seqs[idx])

        for members in components.values():
            mask = 0

            for seq in members:
                mask |= group[seq]

            k = mask.bit_count()

            if k < 8:
                continue

            n_candidates += 1

            record = {
                "family_id": n_candidates,
                "v_call": v,
                "j_call": j,
                "length": length,
                "n_members": len(members),
                "n_carriers": k,
                "members": members,
                "carrier_indices": carrier_indices(mask)
            }

            f.write(json.dumps(record) + "\n")

        if processed % 500 == 0:
            print(
                f"Groups: {processed}/{n_groups}",
                f"Candidates: {n_candidates}",
                f"Elapsed: {time.time() - t0:.1f}s"
            )

tmp.replace(out / "families.jsonl")

summary = {
    "n_repertoires": len(filenames),
    "n_vj_length_groups": n_groups,
    "n_distinct_triples": n_triples,
    "n_graph_edges": n_edges,
    "n_components_ge2": n_components_ge2,
    "n_candidate_families": n_candidates,
    "elapsed_seconds": time.time() - t0
}

(out / "summary.json").write_text(
    json.dumps(summary, indent=2)
)

(out / "repertoire_order.json").write_text(
    json.dumps(filenames, indent=2)
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))
