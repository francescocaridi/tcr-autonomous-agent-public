#!/usr/bin/env python
"""Synthetic-data verification of the D03 engine (NO real labels). Compares engine OOF predictions with an explicit
primal ridge (unpenalized Z, in-fold residualization + normalization) using explicit GCV selection."""
import sys, numpy as np
sys.path.insert(0, "/workspace/work/statistics")
import d03_common as dc
from sklearn.metrics import roc_auc_score

rng = np.random.default_rng(1)
n, p = 240, 600
D = {"n": n, "age": rng.uniform(5, 60, n), "sex": rng.choice(["F", "M", ""], n, p=[.5, .49, .01]),
     "n_rows": rng.uniform(5e4, 2e5, n), "templates": rng.uniform(6e4, 3e5, n)}
X = rng.normal(size=(n, p)) + 0.02 * D["age"][:, None]
y = (rng.random(n) < 0.35).astype(float)
Y = np.column_stack([y, rng.permutation(y), rng.permutation(y)])


class FB:
    def X(self, rows, tr):
        return dc._std(X[rows], tr)


folds = dc.make_folds((y * 10 + (D["age"] > 30)).astype(int), 1, 7)
models = [{"name": "Mb", "Z": "B0", "blocks": ["b"], "cols": "all"}, {"name": "Mi", "Z": "int", "blocks": ["b"], "cols": "all"},
          {"name": "M2", "Z": "B0", "blocks": ["b", "b2"], "cols": "all"}]
X2 = rng.normal(size=(n, 50))


class FB2:
    def X(self, rows, tr):
        return dc._std(X2[rows], tr)


AUC, OOF, HYP, _ = dc.run_engine(D, np.arange(n), Y, {"all": np.arange(3)}, models, {"b": FB(), "b2": FB2()}, folds, log=lambda s: None)
maxdiff = {}
for M in models:
    pred = np.zeros((n, 3))
    for tr, te in folds[0]:
        Z = dc.make_Z(D, M["Z"], np.arange(n), tr); A = np.linalg.pinv(Z[tr])
        Xn = []
        for b, XX in [("b", X), ("b2", X2)][:len(M["blocks"])]:
            Xs = dc._std(XX, tr); Xr = Xs - Z @ (A @ Xs[tr]); s = (Xr[tr] ** 2).sum() / len(tr); Xn.append(Xr / np.sqrt(s))
        ths = [1.0] if len(Xn) == 1 else dc.THETAS
        best = np.full(3, np.inf); bp = np.zeros((len(te), 3))
        PZ = Z[tr] @ A
        for th in ths:
            Xc = Xn[0] * np.sqrt(th) if len(Xn) == 1 else np.hstack([Xn[0] * np.sqrt(th), Xn[1] * np.sqrt(1 - th)])
            if len(Xn) == 1:
                Xc = Xn[0]
            for lam in dc.LAMS:
                K = Xc[tr]; Minv = np.linalg.inv(K.T @ K + lam * np.eye(K.shape[1]))
                H = PZ + K @ Minv @ K.T
                for j in range(3):
                    yy = Y[tr, j]; res = yy - H @ yy
                    g = len(tr) * (res @ res) / (len(tr) - np.trace(H)) ** 2
                    if g < best[j]:
                        best[j] = g; w = Minv @ K.T @ yy; bp[:, j] = Z[te] @ (A @ yy) + Xc[te] @ w
        pred[te] = bp
    maxdiff[M["name"]] = float(np.abs(pred[:, 0] - OOF[M["name"]][0]).max())
print("max |engine - explicit primal| per model:", maxdiff)
a1 = dc.auc_cols(OOF["Mb"][0][:, None], Y[:, [0]])[0]; a2 = roc_auc_score(y, OOF["Mb"][0])
a3 = dc.boot_auc(OOF["Mb"][0], y, np.ones((1, n)))[0]
print("auc engine/sklearn/boot-unit-weights:", a1, a2, a3)
ok = all(v < 1e-6 for v in maxdiff.values()) and abs(a1 - a2) < 1e-12 and abs(a3 - a2) < 1e-12
print("ALL CHECKS PASSED" if ok else "CHECK FAILED")
