"""Primary analysis: observed (10 split seeds) + permutation null (single seed 0 pipeline). usage: r1_primary.py obs | perm FAMILY B0 B1"""
import sys, json, os, time
import numpy as np
from scipy.stats import spearmanr
import r1_lib as L

R = "/workspace/results/statistics/"; CK = "/workspace/work/statistics/r1_ckpt/"
os.makedirs(CK, exist_ok=True)
f, X = L.load(); y = f["y"]; F = f["F3"]; Z = np.hstack([f["comp"], f["lenh"]])
kw = {"A": dict(X=X), "B": dict(F=F), "Z": dict(Z=Z), "A_unfilt": dict(X=X, tarone_filter=False), "B_ridge": dict(Z=F, Creg=0.01)}
meth = {"A": "A", "B": "B", "Z": "Z", "A_unfilt": "A", "B_ridge": "Z"}
stage = sys.argv[1]

if stage == "obs":
    out = {}
    for fam in ["A", "B", "Z", "A_unfilt", "B_ridge"]:
        aucs, oofs, infos_all, noth = [], [], [], []
        t = time.time()
        for seed in range(10):
            infos = []
            oof, nothing = L.cv_run(meth[fam], y, seed, infos=infos, **kw[fam])
            aucs.append(L.auc(y, oof)); oofs.append(oof); infos_all.append(infos); noth.append(nothing)
        oofs = np.array(oofs)
        rng = np.random.default_rng(7); avg = oofs.mean(0)
        bs = []
        for _ in range(2000):
            i = rng.integers(0, 320, 320)
            if y[i].min() == y[i].max(): continue
            bs.append(L.auc(y[i], avg[i]))
        o = dict(auc_seed0=aucs[0], auc_10seed=aucs, auc_mean=float(np.mean(aucs)), auc_sd=float(np.std(aucs)),
                 auc_of_seedavg_scores=L.auc(y, avg), boot_ci_95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                 nothing_selected_folds_per_seed=noth, fold_infos_seed0=infos_all[0],
                 n_sel_all_seeds=[[i.get("n_sel") for i in inf] for inf in infos_all], secs=time.time() - t)
        s0 = oofs[0]
        o["spearman_score_vs_nunique"] = [float(v) for v in spearmanr(s0, f["nu"])]
        o["spearman_score_vs_pubfrac"] = [float(v) for v in spearmanr(s0, f["pubfrac"])]
        o["n_nonzero_scores_seed0"] = int((s0 != 0).sum())
        o["auc_nunique"] = L.auc(y, f["nu"]); o["auc_pubfrac"] = L.auc(y, f["pubfrac"])
        out[fam] = o
        np.save(CK + "oof_%s_obs.npy" % fam, oofs)
        print(fam, {k: v for k, v in o.items() if k not in ("fold_infos_seed0",)}, flush=True)
    json.dump(out, open(R + "r1_observed.json", "w"), indent=1)
elif stage == "perm":
    fam, b0, b1 = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    fn = CK + "perm_%s_%d_%d.npz" % (fam, b0, b1)
    a, nt, ns = [], [], []
    t = time.time()
    for b in range(b0, b1):
        yp = np.random.default_rng(1000 + b).permutation(y)
        infos = []
        oof, nothing = L.cv_run(meth[fam], yp, 0, infos=infos, **kw[fam])
        a.append(L.auc(yp, oof)); nt.append(nothing); ns.append(sum(i.get("n_sel", 0) for i in infos))
        if (b - b0) % 50 == 49:
            np.savez(fn, auc=a, nothing=nt, nsel=ns, complete=False); print(fam, b + 1, "%.0fs" % (time.time() - t), flush=True)
    np.savez(fn, auc=a, nothing=nt, nsel=ns, complete=True)
    print("done", fam, b0, b1, "%.0fs" % (time.time() - t))
