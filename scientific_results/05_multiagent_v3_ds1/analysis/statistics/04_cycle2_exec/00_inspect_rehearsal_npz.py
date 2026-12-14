"""Read-only inspection of the random-label rehearsal npz / label vector structure (no real labels)."""
import sys
import json
import numpy as np

d = sys.argv[1]
z = np.load(d + "/permutation_statistics.npz")
for k in z.files:
    print(k, z[k].shape, z[k].dtype)
lv = json.load(open(d + "/label_vector.json"))
print("label_vector keys:", list(lv.keys()), "label_mode:", lv["label_mode"], "n:", len(lv["y"]), "sum:", sum(lv["y"]))
print("P4 row0:", z["P4"][0])
