"""D02 probe: file-size distribution and header check (label-free). Read-only on input."""
import os, csv, time
import numpy as np

DATA = "/workspace/data/ds8"
with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    rows = list(csv.DictReader(fh))
fns = [r["filename"] for r in rows]
sizes = np.array([os.path.getsize(os.path.join(DATA, f)) for f in fns])
print("n files in metadata:", len(fns), "unique:", len(set(fns)))
tsvs = sorted(f for f in os.listdir(DATA) if f.endswith(".tsv"))
print("n tsv in dir:", len(tsvs), "metadata-dir set equal:", set(tsvs) == set(fns))
print("total bytes: %.3f GB" % (sizes.sum() / 1e9))
q = np.percentile(sizes, [0, 1, 5, 25, 50, 75, 95, 99, 100]) / 1e6
print("size MB quantiles 0,1,5,25,50,75,95,99,100:", np.round(q, 2))
# time reading three files of different sizes
order = np.argsort(sizes)
for idx in [order[len(order) // 2], order[-1], order[0]]:
    t = time.time()
    with open(os.path.join(DATA, fns[idx]), "rb") as fh:
        b = fh.read()
    dt = time.time() - t
    print("read %s %.2f MB in %.3f s; header=%r; lines=%d" % (fns[idx], len(b) / 1e6, dt, b[: b.find(b"\n")], b.count(b"\n")))
