"""C2: verify identity of c2_folds.tsv with the parallel analysis' c1x_folds.tsv (read-only comparison)."""
import csv
import json
import os

RES = "/workspace/results/statistics"
with open(os.path.join(RES, "c2_folds.tsv"), newline="") as fh:
    c2 = list(csv.DictReader(fh, delimiter="\t"))
with open(os.path.join(RES, "c1x_folds.tsv"), newline="") as fh:
    c1x = list(csv.DictReader(fh, delimiter="\t"))
same_order = [r["repertoire_id"] for r in c2] == [r["repertoire_id"] for r in c1x]
m1 = {r["repertoire_id"]: r["fold"] for r in c1x}
g1 = {r["repertoire_id"]: r["group_id"] for r in c1x}
n_fold_diff = sum(m1[r["repertoire_id"]] != r["fold_seed20261205"] for r in c2)
n_group_diff = sum(g1[r["repertoire_id"]] != r["group_id"] for r in c2)
out = dict(n_c2=len(c2), n_c1x=len(c1x), same_row_order=same_order, n_fold_assignments_differing=n_fold_diff,
           n_group_ids_differing=n_group_diff, identical=(n_fold_diff == 0))
print(json.dumps(out))
with open(os.path.join(RES, "c2_fold_check.json"), "w") as fh:
    json.dump(out, fh, indent=1)
