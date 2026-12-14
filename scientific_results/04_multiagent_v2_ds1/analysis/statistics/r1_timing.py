import time, numpy as np
import r1_lib as L
f, X = L.load(); y = f["y"]; F = f["F3"]
yp = np.random.default_rng(1000).permutation(y)   # permuted labels only
for name, kw in [("A", dict(X=X)), ("B", dict(F=F))]:
    t = time.time(); infos = []
    oof, nothing = L.cv_run(name, yp, 0, infos=infos, **kw)
    print(name, "permuted-label CV %.1fs" % (time.time() - t), "nothing-selected folds", nothing, infos, "AUC(perm labels)", round(L.auc(yp, oof), 3))
Z = np.hstack([f["comp"], f["lenh"]])
t = time.time(); oof, _ = L.cv_run("Z", yp, 0, Z=Z); print("Z %.2fs" % (time.time() - t))
