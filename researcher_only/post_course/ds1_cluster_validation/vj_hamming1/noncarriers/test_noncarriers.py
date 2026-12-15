import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.stats import hypergeom

out = Path(__file__).resolve().parent
parent = out.parent

B = 1999
rng = np.random.default_rng(20261216)

filenames = json.loads(
    (parent / "repertoire_order.json").read_text()
)

with gzip.open(
    Path.home() / "tcr_airrml25_discovery_320/metadata.csv.gz",
    "rt"
) as f:
    labels = {
        r["filename"].removesuffix(".gz"): r["label_positive"]
        for r in csv.DictReader(f)
    }

assert set(labels.values()) == {"True", "False"}

y_full = np.array([
    labels[name.removesuffix(".gz")] == "True"
    for name in filenames
], dtype=np.int32)

assert len(y_full) == 320
assert y_full.sum() == 160

with (parent / "families.jsonl").open() as f:
    families = [json.loads(line) for line in f]

original = next(
    f for f in families if f["family_id"] == 1985
)

excluded = np.array(
    original["carrier_indices"], dtype=int
)

assert len(excluded) == 53
assert y_full[excluded].sum() == 47

keep = np.ones(320, dtype=bool)
keep[excluded] = False

y = y_full[keep]

N = len(y)
P = int(y.sum())
Q = N - P

assert (N, P, Q) == (267, 113, 154)

print("=== NON-CARRIER SUBSET ===")
print("Repertoires:", N)
print("Positives:", P)
print("Negatives:", Q)

sizes = np.array([
    len(f["carrier_indices"]) for f in families
])

indices = np.concatenate([
    np.asarray(f["carrier_indices"], dtype=np.int32)
    for f in families
])

M = sparse.csr_matrix(
    (
        np.ones(len(indices), dtype=np.float32),
        indices,
        np.concatenate([[0], np.cumsum(sizes)])
    ),
    shape=(len(families), 320)
)

M = M[:, keep].tocsr()

k = np.asarray(M.sum(axis=1)).ravel().astype(int)

eligible = k >= 8
selected = np.flatnonzero(eligible)

M = M[eligible]
k = k[eligible]

print("\n=== ELIGIBLE FAMILIES ===")
print("Families before filtering:", len(families))
print("Families after filtering:", len(k))

assert len(k) > 0

x = (M @ y.astype(np.float32)).astype(int)
neg = k - x

lookup = np.ones((N + 1, P + 1))

for total in np.unique(k):
    lo = max(0, total - Q)
    hi = min(total, P)

    support = np.arange(lo, hi + 1)
    probs = hypergeom.pmf(support, N, P, total)

    for value, prob in zip(support, probs):
        lookup[total, value] = min(
            1.0,
            probs[probs <= prob * (1 + 1e-12)].sum()
        )

observed = lookup[k, x]

threshold = 0.01
T_obs = int((observed < threshold).sum())

null_min = np.empty(B)
null_T = np.empty(B)

print("\n=== PERMUTATION TESTS ===")

for start in range(0, B, 32):
    stop = min(start + 32, B)

    Y = np.column_stack([
        rng.permutation(y)
        for _ in range(stop - start)
    ]).astype(np.float32)

    counts = (M @ Y).astype(int)

    pvals = lookup[k[:, None], counts]

    null_min[start:stop] = pvals.min(axis=0)
    null_T[start:stop] = (
        pvals < threshold
    ).sum(axis=0)

adjusted = (
    1 + np.searchsorted(
        np.sort(null_min),
        observed,
        side="right"
    )
) / (B + 1)

p_omnibus = float(
    (1 + (null_T >= T_obs).sum()) / (B + 1)
)

order = np.argsort(observed, kind="stable")

print("\n=== TOP 10 FAMILIES ===")

for i in order[:10]:
    f = families[selected[i]]

    print(
        f"ID={f['family_id']}",
        f"V={f['v_call']}",
        f"J={f['j_call']}",
        f"POS={x[i]}",
        f"NEG={neg[i]}",
        f"p={observed[i]:.6g}",
        f"FWER={adjusted[i]:.4f}"
    )

    print("  Members:", f["members"][:3])

summary = {
    "n_repertoires": N,
    "n_positive": P,
    "n_negative": Q,
    "families_tested": len(k),
    "significant_families": int((adjusted <= .05).sum()),
    "global_min_p_adjusted": float(adjusted.min()),
    "observed_count_p_lt_001": T_obs,
    "null_count_mean": float(null_T.mean()),
    "null_count_sd": float(null_T.std()),
    "omnibus_p": p_omnibus,
    "permutations": B
}

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

(out / "summary.json").write_text(
    json.dumps(summary, indent=2)
)

with (out / "association_results.csv").open("w") as f:
    writer = csv.writer(f)

    writer.writerow([
        "family_id",
        "positive_carriers",
        "negative_carriers",
        "fisher_p",
        "fwer_p"
    ])

    for i in order:
        writer.writerow([
            families[selected[i]]["family_id"],
            x[i], neg[i],
            observed[i], adjusted[i]
        ])

np.savez_compressed(
    out / "permutation_nulls.npz",
    min_p=null_min,
    count_p_lt_001=null_T
)
