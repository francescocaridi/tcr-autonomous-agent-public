"""C3: label-free environment / size check (no labels used)."""
import csv

import numpy as np
import scipy
import sklearn

r = list(csv.DictReader(open("/workspace/results/statistics/c1_repertoire_summary.tsv"), delimiter="\t"))
n = np.array([int(x["n_rows"]) for x in r])
print("n_rows min/median/max", n.min(), np.median(n), n.max(), "sum", n.sum())
print("n<60000", (n < 60000).sum(), "quantiles 1/5/10%", np.quantile(n, [0.01, 0.05, 0.1]))
print("junction_len_mean range", min(float(x["junction_len_mean"]) for x in r), max(float(x["junction_len_mean"]) for x in r))
print("max nonstd char frac", max(float(x["frac_junction_nonstd_char"]) for x in r))
print(np.__version__, scipy.__version__, sklearn.__version__, "bitwise_count" in dir(np))
