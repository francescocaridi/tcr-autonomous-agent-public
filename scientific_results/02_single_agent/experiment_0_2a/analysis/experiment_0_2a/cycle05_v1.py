"""
Cycle 5 (v1): Robustness of the C3 predictive signal to representation choice.

Pre-registered in results/experiment_0_2a/experiment_log.md before execution.

A: log-IDF weights, per-repertoire L2 normalisation (the originally registered form)
B: inverse-sqrt-prevalence weights, no repertoire normalisation (as implemented in C3/C4)
C: plain binary presence, per-repertoire L2 normalisation
D: single magnitude feature, total inverse-prevalence-weighted sharing (artefact test)
All: kernel ridge, nested CV (5-fold x 3 repeats, inner 3-fold lambda), 999 permutations.
"""
import json, os, sys, time
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import rankdata
sys.path.insert(0, "/workspace/work/experiment_0_2a")
import tcr_common_v1 as tc

OUT = tc.RESULTS; CACHE = os.path.join(tc.WORK, "cache"); t0 = time.time()
meta = tc.get_meta(); y = meta["label"].values.astype(np.int64); N = y.size
LAM_GRID = [0.01, 0.1, 1.0, 10.0]; SEEDS = [0, 1, 2]

def auc_score(s, lab):
    r = rankdata(s); n1 = int(lab.sum()); n0 = lab.size - n1
    return float((r[lab == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))

def folds(lab, k, seed):
    rng = np.random.default_rng(seed); out = [[] for _ in range(k)]
    for cls in (0, 1):
        idx = np.where(lab == cls)[0].copy(); rng.shuffle(idx)
        for j, i in enumerate(idx): out[j % k].append(i)
    return [np.array(sorted(x)) for x in out]

def kr(K, tr, ytr, lam):
    mu = float(ytr.mean())
    return np.linalg.solve(K[np.ix_(tr, tr)] + lam * np.eye(tr.size), ytr - mu), mu

def cv_auc(K, lab):
    fa = []
    for sd in SEEDS:
        outer = folds(lab, 5, sd)
        for f in range(5):
            te = outer[f]; tr = np.concatenate([outer[g] for g in range(5) if g != f]); ytr = lab[tr]
            inner = folds(ytr, 3, 1000 + sd * 10 + f); best = (-np.inf, None)
            for lam in LAM_GRID:
                a = []
                for g in range(3):
                    ite = inner[g]; itr = np.concatenate([inner[h] for h in range(3) if h != g])
                    al, m = kr(K, tr[itr], ytr[itr], lam)
                    a.append(auc_score(K[np.ix_(tr[ite], tr[itr])] @ al + m, ytr[ite]))
                if np.mean(a) > best[0] + 1e-12: best = (float(np.mean(a)), lam)
            al, m = kr(K, tr, ytr, best[1])
            fa.append(auc_score(K[np.ix_(te, tr)] @ al + m, lab[te]))
    return float(np.mean(fa)), float(np.std(fa, ddof=1))

A = sp.load_npz(os.path.join(CACHE, "seq_incidence.npz")).tocsr().astype(np.int32)
m = np.asarray(A.sum(axis=1)).ravel(); sel = m >= 2; As = A[sel]; ms = m[sel].astype(float)

def build(w, normalize):
    M = (sp.diags(w) @ As).T.tocsr()      # repertoire x sequence
    return tc.l2_rows(M) if normalize else M

reps = {
    "A_logidf_rowL2": build(np.log(100.0 / (1.0 + ms)), True),
    "B_invsqrt_perfeature": build(1.0 / np.sqrt(ms), False),
    "C_binary_rowL2": build(np.ones_like(ms), True),
}
K = {k: np.asarray((X @ X.T).todense()) for k, X in reps.items()}
diag = np.sqrt(np.diag(K["B_invsqrt_perfeature"]))
K["D_magnitude"] = np.outer(diag, diag)

res = {}
for name, kk in K.items():
    a, sd = cv_auc(kk, y)
    rng = np.random.default_rng(42); null = np.empty(999)
    for i in range(999):
        null[i], _ = cv_auc(kk, rng.permutation(y))
    p = (1.0 + np.sum(null >= a)) / 1000.0
    print(f"{name}: AUC={a:.4f} foldSD={sd:.3f} perm p={p:.4f} null mean={null.mean():.4f} sd={null.std(ddof=1):.4f}", flush=True)
    res[name] = dict(auc=a, fold_sd=sd, p=float(p), null_mean=float(null.mean()), null_sd=float(null.std(ddof=1)))

pk = tc.holm([res["A_logidf_rowL2"]["p"], res["B_invsqrt_perfeature"]["p"], res["C_binary_rowL2"]["p"]])
for name, ph in zip(["A_logidf_rowL2", "B_invsqrt_perfeature", "C_binary_rowL2"], pk):
    res[name]["p_holm3"] = float(ph)

print("\nKernel diagnostics:", flush=True)
for name, kk in K.items():
    print(f"  {name}: diag min {np.diag(kk).min():.3f} max {np.diag(kk).max():.3f}", flush=True)
print("  magnitude feature range: %.1f .. %.1f (CV %.3f)" % (diag.min(), diag.max(), diag.std()/diag.mean()), flush=True)

tab = pd.DataFrame([dict(representation=k, **v) for k, v in res.items()])
tab.to_csv(os.path.join(OUT, "cycle05_robustness.csv"), index=False)
with open(os.path.join(OUT, "cycle05_results_summary.json"), "w") as f:
    json.dump(dict(results=res, holm3=list(map(float, pk)), runtime_s=time.time()-t0), f, indent=2)
print("\n", tab.to_string(index=False))
print("\nruntime %.1fs" % (time.time() - t0))
