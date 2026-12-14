"""C5r label-free inspection of inherited cache structure (no labels read)."""
import json
import numpy as np

C = "/workspace/work/statistics/c3r_cache/"
for f in ["c3r_fam_full.npz", "c3r_rep_full.npz"]:
    z = np.load(C + f)
    print(f)
    for k in z.files:
        a = z[k]
        print("  ", k, a.dtype, a.shape, (a[:3] if a.ndim == 1 else ""))
print(json.load(open(C + "c3r_build_full.json")).keys())
bk = np.load("/workspace/work/statistics/c5_cache_binburden.npy")
print("binburden", bk.shape, bk[:, :3])
