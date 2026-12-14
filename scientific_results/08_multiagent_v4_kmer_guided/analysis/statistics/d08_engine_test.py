#!/usr/bin/env python
"""D08 A0: synthetic-data verification of the d08 engine (NO real labels). Compares engine OOF predictions with an explicit
primal ridge (unpenalized Z, in-fold residualization + normalization, explicit GCV over the widened grid) for designs
'B0e+Hx' (incl. sex 'EMPTY' -> missing indicator), 'int', 'B0' and a two-block model; AUC vs sklearn.
Output: results/statistics/D08_A0_engine_verification.json"""
import sys, json
sys.path.insert(0, "/workspace/work/statistics")
import d08_common as dc
import numpy as np
from sklearn.metrics import roc_auc_score

rng = np.random.default_rng(1)
n, p = 240, 600
sex = rng.choice(["F", "M", "EMPTY"], n, p=[.5, .47, .03])
D = {"n": n, "age": rng.uniform(5, 60, n), "sex": sex, "sex_missing": ~np.isin(sex, ["F", "M"]),
     "n_rows": rng.uniform(5e4, 2e5, n), "templates": rng.uniform(6e4, 3e5, n), "n_t2": rng.uniform(4e3, 2e4, n),
     "mk": {m: rng.choice([0, 1, -1], n, p=[.6, .35, .05]) for m in dc.HLA_MARKERS}, "hla_all_empty": (rng.random(n) < .05).astype(int),
     "Hrich": rng.integers(0, 3, (n, 12)).astype(float)}
X = rng.normal(size=(n, p)) + 0.02 * D["age"][:, None]
X2 = rng.normal(size=(n, 50))
y = (rng.random(n) < 0.35).astype(float)
Y = np.column_stack([y, rng.permutation(y), rng.permutation(y)])


class FB:
    def __init__(self, M):
        self.M = M

    def X(self, rows, tr):
        return dc._std(self.M[rows], tr)


folds = dc.make_folds((y * 10 + (D["age"] > 30)).astype(int), 1, 7)
models = [{"name": "Mhx", "Z": "B0e+Hx", "blocks": ["b"], "cols": "all"}, {"name": "Mi", "Z": "int", "blocks": ["b"], "cols": "all"},
          {"name": "M2", "Z": "B0", "blocks": ["b", "b2"], "cols": "all"}, {"name": "Mz", "Z": "B0e+Hrich", "blocks": [], "cols": "all"}]
AUC, OOF, HYP, _ = dc.run_engine(D, np.arange(n), Y, {"all": np.arange(3)}, models, {"b": FB(X), "b2": FB(X2)}, folds, log=lambda s: None)
maxdiff = {}
for M in models:
    pred = np.zeros((n, 3))
    for tr, te in folds[0]:
        Z = dc.make_Z(D, M["Z"], np.arange(n), tr); A = np.linalg.pinv(Z[tr])
        if not M["blocks"]:
            pred[te] = Z[te] @ (A @ Y[tr]); continue
        Xn = []
        for b, XX in [("b", X), ("b2", X2)][:len(M["blocks"])]:
            Xs = dc._std(XX, tr); Xr = Xs - Z @ (A @ Xs[tr]); s = (Xr[tr] ** 2).sum() / len(tr); Xn.append(Xr / np.sqrt(s))
        ths = [1.0] if len(Xn) == 1 else dc.THETAS
        best = np.full(3, np.inf); bp = np.zeros((len(te), 3))
        PZ = Z[tr] @ A
        for th in ths:
            Xc = Xn[0] if len(Xn) == 1 else np.hstack([Xn[0] * np.sqrt(th), Xn[1] * np.sqrt(1 - th)])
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
a1 = dc.auc_cols(OOF["Mhx"][0][:, None], Y[:, [0]])[0]; a2 = roc_auc_score(y, OOF["Mhx"][0])
a3 = dc.boot_auc(OOF["Mhx"][0], y, np.ones((1, n)))[0]
Zt = dc.make_Z(D, "B0e+Hx", np.arange(n), np.arange(n))
from sklearn.preprocessing import SplineTransformer
nspl = SplineTransformer(n_knots=5, degree=3, knots="quantile", extrapolation="linear", include_bias=False).fit(D["age"][:, None]).transform(D["age"][:, None]).shape[1]
missing_col_ok = bool(np.array_equal(Zt[:, 1 + nspl + 1], D["sex_missing"].astype(float))) and bool(np.array_equal(Zt[:, 1 + nspl], (sex == "F").astype(float)))
ok = all(v < 1e-6 for v in maxdiff.values()) and abs(a1 - a2) < 1e-12 and abs(a3 - a2) < 1e-12 and missing_col_ok
out = {"max_abs_diff_engine_vs_explicit_primal": maxdiff, "auc_engine": float(a1), "auc_sklearn": float(a2), "auc_boot_unit_weights": float(a3),
       "sex_EMPTY_coded_as_missing_indicator": missing_col_ok, "n_sex_EMPTY_synthetic": int((sex == "EMPTY").sum()),
       "lambda_grid": [float(dc.LAMS[0]), float(dc.LAMS[-1]), len(dc.LAMS)], "Z_B0e+Hx_ncols": int(Zt.shape[1]),
       "result": "ALL CHECKS PASSED" if ok else "CHECK FAILED"}
json.dump(out, open("/workspace/results/statistics/D08_A0_engine_verification.json", "w"), indent=1)
print(json.dumps(out, indent=1))
