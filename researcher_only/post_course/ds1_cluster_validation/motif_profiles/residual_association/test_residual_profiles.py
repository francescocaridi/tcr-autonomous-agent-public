import csv
import gzip
import json
from pathlib import Path

import numpy as np

out = Path(__file__).resolve().parent
profiles = out.parent
root = profiles.parent

B = 4999
rng = np.random.default_rng(20261216)

filenames = json.loads(
    (profiles / "repertoire_order.json").read_text()
)

with gzip.open(
    Path.home() / "tcr_airrml25_discovery_320/metadata.csv.gz",
    "rt"
) as f:
    labels = {
        r["filename"].removesuffix(".gz"): r["label_positive"]
        for r in csv.DictReader(f)
    }

y_full = np.array([
    labels[name.removesuffix(".gz")] == "True"
    for name in filenames
])

assert len(y_full) == 320
assert y_full.sum() == 160

family_dir = root / "vj_hamming1"

assert filenames == json.loads(
    (family_dir / "repertoire_order.json").read_text()
)

with (family_dir / "families.jsonl").open() as f:
    original = next(
        family
        for line in f
        if (family := json.loads(line))["family_id"] == 1985
    )

keep = np.ones(320, dtype=bool)
keep[original["carrier_indices"]] = False

y = y_full[keep]

N = len(y)
P = int(y.sum())
Q = N - P

assert (N, P, Q) == (267, 113, 154)

def dict_matrix(path, numeric=False):
    rows = json.loads(path.read_text())

    keys = sorted(
        set().union(*(set(r) for r in rows)),
        key=int if numeric else str
    )

    X = np.array([
        [r.get(k, 0) for k in keys]
        for r in rows
    ], dtype=float)

    return X, keys

vj, _ = dict_matrix(profiles / "vj_counts.json")

length, length_keys = dict_matrix(
    profiles / "length_counts.json",
    numeric=True
)

with np.load(profiles / "motif_counts.npz") as data:
    blocks = {
        "vj": vj[keep],
        "length": length[keep],
        "contiguous": data["contiguous"][keep],
        "gapped": data["gapped"][keep]
    }

# Observed labels followed by permuted labels.

Y = np.column_stack(
    [y] + [rng.permutation(y) for _ in range(B)]
)

W = Y.astype(float) / P - (~Y).astype(float) / Q

statistics = {}
length_details = None

print("=== RESIDUAL PROFILE ASSOCIATIONS ===")
print("Repertoires:", N)
print("Positives:", P)
print("Negatives:", Q)
print("Permutations:", B)

for name, X in blocks.items():

    raw = X / X.sum(axis=1, keepdims=True)

    Z = np.sqrt(raw)

    sd = Z.std(axis=0)
    active = sd > 0

    Z = Z[:, active]
    Z = (Z - Z.mean(axis=0)) / sd[active]

    # Global squared standardized mean difference.
    # Gram matrix avoids a large feature-permutation matrix.

    K = (Z @ Z.T) / Z.shape[1]

    statistics[name] = np.einsum(
        "ij,ij->j", W, K @ W
    )

    print(name, "active features:", Z.shape[1])

    if name == "length":

        D = np.abs(Z.T @ W)

        statistics["length_max"] = D.max(axis=0)

        p_length = np.mean(
            statistics["length_max"][None, :]
            >= D[:, [0]],
            axis=1
        )

        active_keys = np.array(length_keys)[active]

        pos_mean = X[y].mean(axis=0)[active]
        neg_mean = X[~y].mean(axis=0)[active]

        length_details = []

        for i in np.argsort(D[:, 0])[::-1]:

            length_details.append({
                "length": int(active_keys[i]),
                "positive_mean_count": float(pos_mean[i]),
                "negative_mean_count": float(neg_mean[i]),
                "difference": float(pos_mean[i] - neg_mean[i]),
                "standardized_difference": float(D[i, 0]),
                "within_length_fwer": float(p_length[i])
            })

# Empirical permutation p-values, including
# the observed configuration.

names = list(statistics)

p_matrix = []

for name in names:

    s = statistics[name]
    ordered = np.sort(s)

    p = (
        len(s) - np.searchsorted(
            ordered, s, side="left"
        )
    ) / len(s)

    p_matrix.append(p)

p_matrix = np.asarray(p_matrix)

# Min-p correction across the five statistics.

min_p = p_matrix.min(axis=0)

results = []

print("\n=== GLOBAL TEST RESULTS ===")

for i, name in enumerate(names):

    p = float(p_matrix[i, 0])

    adjusted = float(
        np.mean(min_p <= p)
    )

    result = {
        "test": name,
        "permutation_p": p,
        "adjusted_p": adjusted
    }

    results.append(result)

    print(
        f"{name:15s}",
        f"p={p:.4f}",
        f"adjusted_p={adjusted:.4f}"
    )

print("\n=== TOP LENGTH DIFFERENCES ===")

for r in length_details[:10]:

    print(
        f"Length={r['length']:2d}",
        f"POS={r['positive_mean_count']:.4f}",
        f"NEG={r['negative_mean_count']:.4f}",
        f"diff={r['difference']:+.4f}",
        f"FWER={r['within_length_fwer']:.4f}"
    )

summary = {
    "n_repertoires": N,
    "n_positive": P,
    "n_negative": Q,
    "permutations": B,
    "tests": results,
    "length_details": length_details
}

(out / "summary.json").write_text(
    json.dumps(summary, indent=2)
)

print("\nResults saved successfully.")
