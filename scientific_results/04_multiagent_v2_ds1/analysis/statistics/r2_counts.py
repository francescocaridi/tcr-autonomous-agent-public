"""Label-free feasibility counts (no label used)."""
import numpy as np
h = np.load("/workspace/work/statistics/r1_cache/colcount_hist.npy")
for k in [2, 3, 5, 8, 10, 16]:
    print("seqs with >=%d carriers: %d" % (k, h[k:].sum()))
print("total distinct", h.sum())
