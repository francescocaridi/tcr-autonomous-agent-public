"""C3r label-free size/template check (no labels read). Reads c1_repertoire_summary n_rows/total_templates only."""
import csv

import numpy as np

r = list(csv.DictReader(open("/workspace/results/statistics/c1_repertoire_summary.tsv"), delimiter="\t"))
n = np.array([int(x["n_rows"]) for x in r])
T = np.array([float(x["total_templates"]) for x in r])
e1 = np.array([float(x["frac_templates_eq1"]) for x in r])
print("n_rows min/med/max", n.min(), np.median(n), n.max())
print("templates min/med/max", T.min(), np.median(T), T.max(), "argmin T", T.argmin(), "n at argmin", n[T.argmin()])
print("templates quantiles 0,1,2,5,10%", np.quantile(T, [0, .01, .02, .05, .1]))
print("T/n ratio min/med/max", (T / n).min(), np.median(T / n), (T / n).max())
print("frac_templates_eq1 min/med/max", e1.min(), np.median(e1), e1.max())
print("sum n", n.sum(), "sum T", T.sum())
Tmin = T.min()
# expected retained rows at Tmin under binomial thinning is not computable without per-row templates; approx
print("approx retained rows if templates all 1: sum n*Tmin/T", float((n * Tmin / T).sum()))
print("spearman log n vs log T", np.corrcoef(np.argsort(np.argsort(n)), np.argsort(np.argsort(T)))[0, 1])
