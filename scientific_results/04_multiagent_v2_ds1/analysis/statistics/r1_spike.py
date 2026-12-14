"""In-fold synthetic spike-in power check (pipeline correctness + minimal detectable effect)."""
import json, numpy as np
from scipy import sparse
import r1_lib as L
R = "/workspace/results/statistics/"; CK = "/workspace/work/statistics/r1_ckpt/"
f, X = L.load(); y = f["y"]; F = f["F3"]
nullA = np.load(CK + "perm_A_0_500.npz")["auc"]; nullB = np.load(CK + "perm_B_0_500.npz")["auc"]
pv = lambda a, null: (1 + (null >= a - 1e-12).sum()) / (1 + len(null))
res = {"A": [], "B": []}
for S in [5, 20, 50]:
    for pp in [0.08, 0.12, 0.2, 0.3]:
        det, aucs = 0, []
        for r in range(20):
            rng = np.random.default_rng(9000 + 100 * S + r)
            cols = np.zeros((320, S), np.float32)
            cols[:, :] = (rng.random((320, S)) < np.where(y[:, None] == 1, pp, 0.02))
            Xa = sparse.hstack([X, sparse.csr_matrix(cols)]).tocsr()
            oof, _ = L.cv_run("A", y, 0, X=Xa)
            a = L.auc(y, oof); aucs.append(a); det += pv(a, nullA) <= 0.025
        res["A"].append(dict(S=S, p_pos=pp, p_neg=0.02, detect_rate=det / 20, mean_auc=float(np.mean(aucs))))
        print("A", res["A"][-1], flush=True)
for S in [20]:
    for delta in [0.02, 0.05, 0.10, 0.20]:
        det, aucs = 0, []
        for r in range(20):
            rng = np.random.default_rng(9500 + r)
            j = rng.choice(8000, S, replace=False); Fs = F.copy()
            Fs[np.ix_(y == 1, j)] *= (1 + delta)
            oof, _ = L.cv_run("B", y, 0, F=Fs)
            a = L.auc(y, oof); aucs.append(a); det += pv(a, nullB) <= 0.025
        res["B"].append(dict(S=S, rel_shift_pos=delta, detect_rate=det / 20, mean_auc=float(np.mean(aucs))))
        print("B", res["B"][-1], flush=True)
json.dump(res, open(R + "r1_spike_power.json", "w"), indent=1)
