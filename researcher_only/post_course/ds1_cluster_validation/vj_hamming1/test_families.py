import csv
import gzip
import json
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.stats import hypergeom

out = Path(__file__).resolve().parent
root = out.parent
t0 = time.time()

B = 1999
rng = np.random.default_rng(20261215)

filenames = json.loads(
    (out / "repertoire_order.json").read_text()
)

assert filenames == json.loads(
    (root / "discovery_files.json").read_text()
)

def normalize(name):
    return name.removesuffix(".gz")

with gzip.open(
    Path.home() / "tcr_airrml25_discovery_320/metadata.csv.gz",
    "rt"
) as f:
    labels = {
        normalize(r["filename"]): r["label_positive"]
        for r in csv.DictReader(f)
    }

assert set(labels.values()) == {"True", "False"}

y = np.array([
    labels[normalize(name)] == "True"
    for name in filenames
], dtype=np.int32)

N = len(y)
P = int(y.sum())

assert N == 320 and P == 160
assert len(set(filenames)) == N

with (out / "families.jsonl").open() as f:
    families = [json.loads(line) for line in f]

F = len(families)

original = json.loads(
    (root / "frozen_cluster.json").read_text()
)

if isinstance(original, dict):
    original = next(
        v for v in original.values()
        if isinstance(v, list)
        and len(v) == 38
        and all(isinstance(s, str) for s in v)
    )

original = set(original)
assert len(original) == 38

print("=== ORIGINAL CLUSTER RECOVERY ===")

overlap = np.array([
    f["v_call"] == "TRBV7-9"
    and f["j_call"] == "TRBJ2-7"
    and bool(original.intersection(f["members"]))
    for f in families
])

exact = [
    i for i in np.flatnonzero(overlap)
    if set(families[i]["members"]) == original
]

print("Overlapping families:", int(overlap.sum()))
print("Exact cluster matches:", len(exact))

assert len(exact) == 1, "Original cluster not recovered exactly"

top_original = exact[0]
f = families[top_original]

print("Family ID:", f["family_id"])
print("Members:", f["n_members"])
print("Carriers:", f["n_carriers"])

print("\n=== BUILDING CARRIER MATRIX ===")

k = np.array([f["n_carriers"] for f in families])

indices = np.concatenate([
    np.asarray(f["carrier_indices"], dtype=np.int32)
    for f in families
])

indptr = np.concatenate([[0], np.cumsum(k)])

M = sparse.csr_matrix(
    (np.ones(len(indices), dtype=np.float32),
     indices, indptr),
    shape=(F, N)
)

assert np.all(np.asarray(M.sum(axis=1)).ravel() == k)
assert M.max() == 1

x = (M @ y.astype(np.float32)).astype(int)
neg = k - x

assert x[top_original] == 47
assert neg[top_original] == 6

print("Matrix shape:", M.shape)
print("Original positive carriers:", x[top_original])
print("Original negative carriers:", neg[top_original])

print("\n=== FISHER EXACT TESTS ===")

# Precompute two-sided Fisher p-values for each
# possible number of carriers and positive carriers.

lookup = np.ones((N + 1, P + 1))

for total in np.unique(k):
    lo = max(0, total - (N - P))
    hi = min(total, P)

    support = np.arange(lo, hi + 1)
    probs = hypergeom.pmf(support, N, P, total)

    for value, prob in zip(support, probs):
        lookup[total, value] = min(
            1.0,
            probs[probs <= prob * (1 + 1e-12)].sum()
        )

observed = lookup[k, x]
residual = ~overlap

print("Families tested:", F)
print("Residual families:", int(residual.sum()))
print("Original nominal p:", observed[top_original])

print("\n=== PERMUTATION MIN-P CORRECTION ===")

null_all = np.empty(B)
null_residual = np.empty(B)

batch_size = 32

for start in range(0, B, batch_size):
    stop = min(start + batch_size, B)

    Y = np.column_stack([
        rng.permutation(y)
        for _ in range(stop - start)
    ]).astype(np.float32)

    counts = (M @ Y).astype(np.int32)
    pvals = lookup[k[:, None], counts]

    null_all[start:stop] = pvals.min(axis=0)

    null_residual[start:stop] = (
        pvals[residual].min(axis=0)
    )

    if stop % 256 == 0 or stop == B:
        print(
            f"Permutations: {stop}/{B}",
            f"Elapsed: {time.time() - t0:.1f}s"
        )

adjusted = (
    1 + np.searchsorted(
        np.sort(null_all), observed, side="right"
    )
) / (B + 1)

adjusted_residual = (
    1 + np.searchsorted(
        np.sort(null_residual), observed, side="right"
    )
) / (B + 1)

order = np.argsort(observed, kind="stable")

print("\n=== TOP 15 FAMILIES ===")

for i in order[:15]:
    f = families[i]

    print(
        f"ID={f['family_id']}",
        f"V={f['v_call']}",
        f"J={f['j_call']}",
        f"members={f['n_members']}",
        f"POS={x[i]}",
        f"NEG={neg[i]}",
        f"p={observed[i]:.6g}",
        f"FWER={adjusted[i]:.4f}",
        f"original_overlap={bool(overlap[i])}"
    )
    print("  Example members:", f["members"][:3])

best_residual = order[residual[order]][0]

global_residual_p = float(
    adjusted_residual[best_residual]
)

print("\n=== FINAL SUMMARY ===")
print("Total families:", F)
print("Nominal p < 0.05:", int((observed < .05).sum()))
print("FWER <= 0.05:", int((adjusted <= .05).sum()))
print("Original cluster FWER:", adjusted[top_original])

print("Best residual family ID:",
      families[best_residual]["family_id"])

print("Best residual nominal p:",
      observed[best_residual])

print("Global residual p:", global_residual_p)

print(
    "Significant residual families:",
    int((residual & (adjusted_residual <= .05)).sum())
)

print("Elapsed seconds:", time.time() - t0)

with (out / "association_results.csv").open("w") as fh:
    writer = csv.writer(fh)

    writer.writerow([
        "family_id", "v_call", "j_call", "length",
        "n_members", "positive_carriers",
        "negative_carriers", "fisher_p", "fwer_p",
        "original_overlap", "residual_fwer_p"
    ])

    for i in order:
        f = families[i]

        writer.writerow([
            f["family_id"], f["v_call"], f["j_call"],
            f["length"], f["n_members"],
            x[i], neg[i], observed[i], adjusted[i],
            bool(overlap[i]),
            adjusted_residual[i] if residual[i] else ""
        ])

np.savez_compressed(
    out / "permutation_nulls.npz",
    all_families=null_all,
    residual_families=null_residual,
    B=B,
    seed=20261215
)

print("\nResults saved successfully.")
