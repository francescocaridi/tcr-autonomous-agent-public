import csv
import gzip
import json
import time
from pathlib import Path

import numpy as np

from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.linear_model import RidgeClassifier
from sklearn.model_selection import (
    StratifiedKFold,
    GridSearchCV
)
from sklearn.metrics import (
    roc_auc_score,
    average_precision_score
)

out = Path(__file__).resolve().parent
profiles = out.parent
root = profiles.parent
t0 = time.time()

filenames = json.loads(
    (profiles / "repertoire_order.json").read_text()
)

assert filenames == json.loads(
    (root / "discovery_files.json").read_text()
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

y = np.array([
    labels[name.removesuffix(".gz")] == "True"
    for name in filenames
], dtype=int)

assert len(y) == 320 and y.sum() == 160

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

carrier = np.zeros(len(y), dtype=bool)
carrier[original["carrier_indices"]] = True

assert carrier.sum() == 53
assert y[carrier].sum() == 47

# Convert dictionaries into numerical matrices.

def dict_matrix(path):
    rows = json.loads(path.read_text())
    keys = sorted(set().union(*(set(r) for r in rows)))

    return np.array([
        [r.get(k, 0) for k in keys]
        for r in rows
    ], dtype=float)

# Row-wise frequency normalization and
# square-root transformation.

def transform_counts(X):
    X = np.asarray(X, dtype=float)
    total = X.sum(axis=1, keepdims=True)

    assert np.all(total > 0)

    return np.sqrt(X / total)

with np.load(profiles / "motif_counts.npz") as data:
    blocks = {
        "vj": transform_counts(
            dict_matrix(profiles / "vj_counts.json")
        ),
        "length": transform_counts(
            dict_matrix(profiles / "length_counts.json")
        ),
        "contiguous": transform_counts(data["contiguous"]),
        "gapped": transform_counts(data["gapped"])
    }

# Training-only standardization and block weighting.

class BlockScaler(BaseEstimator, TransformerMixin):

    def fit(self, X, y=None):
        self.scaler_ = StandardScaler().fit(X)
        self.active_ = self.scaler_.var_ > 0
        self.weight_ = np.sqrt(
            max(1, int(self.active_.sum()))
        )
        return self

    def transform(self, X):
        Z = self.scaler_.transform(X)
        Z[:, ~self.active_] = 0
        return Z / self.weight_

models = {
    "M1_vj": ["vj"],
    "M2_length": ["length"],
    "M3_contiguous": ["contiguous"],
    "M4_gapped": ["gapped"],
    "M5_combined": [
        "vj", "length", "contiguous", "gapped"
    ]
}

subsets = {
    "full_discovery": np.arange(len(y)),
    "noncarriers": np.flatnonzero(~carrier)
}

alphas = [0.001, 0.01, 0.1, 1, 10, 100]

summary = []
fold_results = []
predictions = []

print("=== FEATURE DIMENSIONS ===")

for name, X in blocks.items():
    print(name, X.shape)

for subset_name, indices in subsets.items():

    ys = y[indices]

    outer = StratifiedKFold(
        n_splits=5,
        shuffle=True,
        random_state=20261215
    )

    splits = list(
        outer.split(np.zeros(len(ys)), ys)
    )

    print("\n=== SUBSET:", subset_name, "===")
    print("Repertoires:", len(ys))
    print("Positives:", int(ys.sum()))
    print("Negatives:", int(len(ys) - ys.sum()))
    print("Baseline AP:", round(ys.mean(), 4))

    for model_name, names in models.items():

        matrices = [
            blocks[name][indices]
            for name in names
        ]

        X = np.column_stack(matrices)

        transformers = []
        start = 0

        for name, matrix in zip(names, matrices):

            stop = start + matrix.shape[1]

            transformers.append(
                (name, BlockScaler(), slice(start, stop))
            )

            start = stop

        oof = np.full(len(ys), np.nan)

        aucs = []
        aps = []
        selected_alphas = []

        print("\nModel:", model_name)

        for fold, (train, test) in enumerate(splits, 1):

            pipeline = Pipeline([
                (
                    "scale",
                    ColumnTransformer(transformers)
                ),
                (
                    "classifier",
                    RidgeClassifier(solver="cholesky")
                )
            ])

            inner = StratifiedKFold(
                n_splits=4,
                shuffle=True,
                random_state=1000 + fold
            )

            search = GridSearchCV(
                pipeline,
                param_grid={
                    "classifier__alpha": alphas
                },
                scoring="roc_auc",
                cv=inner,
                n_jobs=1,
                refit=True,
                error_score="raise"
            )

            search.fit(X[train], ys[train])

            scores = search.decision_function(X[test])

            oof[test] = scores

            auc = roc_auc_score(ys[test], scores)
            ap = average_precision_score(ys[test], scores)
            alpha = search.best_params_["classifier__alpha"]

            aucs.append(auc)
            aps.append(ap)
            selected_alphas.append(alpha)

            fold_results.append({
                "subset": subset_name,
                "model": model_name,
                "fold": fold,
                "auc": float(auc),
                "ap": float(ap),
                "alpha": alpha
            })

            for idx, score in zip(test, scores):

                predictions.append({
                    "subset": subset_name,
                    "model": model_name,
                    "fold": fold,
                    "filename": filenames[indices[idx]],
                    "label": int(ys[idx]),
                    "score": float(score)
                })

            print(
                f"  Fold {fold}:",
                f"AUC={auc:.4f}",
                f"AP={ap:.4f}",
                f"alpha={alpha}"
            )

        assert np.isfinite(oof).all()

        result = {
            "subset": subset_name,
            "model": model_name,
            "n_repertoires": len(ys),
            "mean_fold_auc": float(np.mean(aucs)),
            "sd_fold_auc": float(np.std(aucs, ddof=1)),
            "mean_fold_ap": float(np.mean(aps)),
            "pooled_oof_auc": float(
                roc_auc_score(ys, oof)
            ),
            "pooled_oof_ap": float(
                average_precision_score(ys, oof)
            ),
            "selected_alphas": selected_alphas
        }

        summary.append(result)

        print(
            "  SUMMARY:",
            f"Mean AUC={result['mean_fold_auc']:.4f}",
            f"Mean AP={result['mean_fold_ap']:.4f}",
            f"OOF AUC={result['pooled_oof_auc']:.4f}"
        )

def save_csv(path, rows):
    with path.open("w") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0])
        )
        writer.writeheader()
        writer.writerows(rows)

save_csv(out / "fold_results.csv", fold_results)
save_csv(out / "oof_predictions.csv", predictions)

(out / "summary.json").write_text(
    json.dumps(summary, indent=2)
)

print("\n=== FINAL COMPARISON ===")

for r in summary:

    print(
        f"{r['subset']:18s}",
        f"{r['model']:16s}",
        f"Mean AUC={r['mean_fold_auc']:.4f}",
        f"SD={r['sd_fold_auc']:.4f}",
        f"Mean AP={r['mean_fold_ap']:.4f}",
        f"OOF AUC={r['pooled_oof_auc']:.4f}"
    )

print("\n=== ORIGINAL CLUSTER REFERENCE ===")
print("Full discovery AUC:",
      roc_auc_score(y, carrier.astype(int)))

print("Elapsed seconds:", time.time() - t0)
print("Results saved successfully.")
