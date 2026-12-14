"""C3r feasibility benchmark on synthetic data (no repertoire data, no labels)."""
import time

import numpy as np
import scipy
import scipy.sparse as sp
import sklearn

print("numpy", np.__version__, "scipy", scipy.__version__, "sklearn", sklearn.__version__)
rng = np.random.default_rng(0)
m, n, k = 20000, 908, 2200
X = (rng.random((m, n)) < 0.03).astype(np.float32)
R = rng.standard_normal((n, k)).astype(np.float32)
t = time.perf_counter()
P = X @ R
dt = time.perf_counter() - t
print(f"dense sgemm {m}x{n}x{k}: {dt:.2f}s -> {2*m*n*k/dt/1e9:.1f} GFlop/s")
Xs = sp.csr_matrix(X)
t = time.perf_counter()
P2 = Xs @ R
dt2 = time.perf_counter() - t
print(f"sparse csr @ dense nnz={Xs.nnz:,} k={k}: {dt2:.2f}s; maxdiff {np.abs(P-P2).max():.2e}")
t = time.perf_counter()
D = np.zeros((m, n), np.float32)
D[np.repeat(np.arange(m), np.diff(Xs.indptr)), Xs.indices] = 1.0
print(f"densify {time.perf_counter()-t:.2f}s")
