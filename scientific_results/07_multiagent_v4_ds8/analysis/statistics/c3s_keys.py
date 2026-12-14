"""C3s: list keys/shapes/dtypes of the c3r caches (no statistics computed)."""
import numpy as np

CACHE = "/workspace/work/statistics/c3r_cache"
for fn in ["c3r_screen_final.npz", "c3r_fam_full.npz", "c3r_rep_full.npz"]:
    z = np.load(f"{CACHE}/{fn}", mmap_mode="r")
    print("==", fn)
    for k in z.files:
        a = z[k]
        print(f"  {k}: shape {a.shape} dtype {a.dtype}")
h = np.load(f"{CACHE}/c3r_H2_CI.npy")
print("c3r_H2_CI.npy", h.shape, h.dtype)
