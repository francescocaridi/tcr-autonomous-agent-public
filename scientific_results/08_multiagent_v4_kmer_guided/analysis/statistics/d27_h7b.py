#!/usr/bin/env python
"""D27: H7b (D24_frozen_plan.md part B) executed as frozen; implementation details in
results/statistics/D27_continuation_addendum.md section 3. d24_common.py is imported read-only (reviewed, unchanged).
Modes (checkpointed; each well under 10 min):
  core                    -> base_D / base_A reproduction (dc.strat_perms, D13 seeds, P=2000) + real-HLA D1/D2/D3:
                             P1 null P=2000 (seed 2026122411) and P2 null P=500 (seed 2026122412)  -> work/statistics/d27_h7b_core.npz
  pseudo DESIGN K0 K1     -> pseudo-HLA replicates k in [K0, K1): group seed 2026122500+k, perm seed 2026122600+k, P=500
                             -> work/statistics/d27_h7b_pseudo_DESIGN_K0_K1.npz
  pch M0 M1               -> PC-H synthetic draws m in [M0, M1) -> work/statistics/d27_h7b_pch_M0_M1.npz
  summarize               -> results/statistics/D27_H7b_results.json, D27_H7b_top_motifs.tsv"""
import os
os.environ["OMP_NUM_THREADS"] = "2"; os.environ["OPENBLAS_NUM_THREADS"] = "2"; os.environ["MKL_NUM_THREADS"] = "2"
import sys
sys.path.insert(0, "/workspace/work/statistics")
import json, time, datetime, glob, resource
import numpy as np
from scipy import sparse
import d24_common as c24      # read-only import (reviewed)
import d09_common as d9       # read-only import (metadata, dc.strat_perms for D13 reproduction)

T0 = time.time()
W = c24.WORK; R = c24.RES
NOW = lambda: datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
DEP = [("all", 3.0), ("all", 3.5), ("rare", 3.0), ("rare", 3.5)]
SEED_P1, SEED_P2 = 2026122411, 2026122412
P1, P2 = 2000, 500
DESIGNS = {"D1": ("D", "hla5"), "D2": ("A", "hla5"), "D3": ("A", "hla9")}
EXPECT_CELLS = {"D1": 421, "D2": 171, "D3": 232, "baseD": 121, "baseA": 37}


def log(s):
    print(f"[{time.time() - T0:7.1f}s] {s}", flush=True)


def setup():
    X, scan, wc, rare, PR = c24.load_X()
    M = d9.load_meta()
    y = M["y"].astype(np.float64)
    h5 = c24.hla5(M); h9 = c24.hla9(M, M["mk"]["DQB1*06:02(protective)"])
    assert [int((h5 == g).sum()) for g in range(5)] == [218, 231, 98, 214, 147]
    bD = c24.base_strata(M, "D"); bA = c24.base_strata(M, "A")
    return X, scan, wc, rare, M, y, h5, h9, bD, bA


def check_perm(Yp, y, strata):
    us, inv = np.unique(strata, return_inverse=True)
    S = sparse.csr_matrix((np.ones(len(y)), (inv, np.arange(len(y)))), shape=(len(us), len(y)))
    assert np.allclose(S @ Yp, (S @ y)[:, None]), "within-stratum label counts not preserved"


def dep_counts(Z, rare):
    out = np.zeros((len(DEP), Z.shape[1]))
    for k, (sub, t) in enumerate(DEP):
        Zs = Z if sub == "all" else Z[rare]
        out[k] = (Zs <= -t).sum(0)
    return out


def run_design(X, rare, y, strata, P, seed, gen="fast", chunk=250, keep_z=True):
    E, sd, info = c24.strat_EV(strata, y, X)
    z = c24.zcols(X, y[:, None], E, sd)[:, 0]
    obs = c24.tail_counts(z[:, None], rare)[:, 0]; obs_dep = dep_counts(z[:, None], rare)[:, 0]
    if gen == "fast":
        Yp = c24.fast_strat_perms(y, strata, P, seed)
    else:  # D13 generator (reproduction)
        Yp = d9.strat_perms(y, strata, P, seed).astype(np.float32)
    check_perm(Yp[:, :50].astype(np.float64), y, strata)
    nc = []; nd = []
    for c0 in range(0, P, chunk):
        Zp = c24.zcols(X, Yp[:, c0:c0 + chunk], E, sd)
        nc.append(c24.tail_counts(Zp, rare)); nd.append(dep_counts(Zp, rare)); del Zp
    nc = np.hstack(nc); nd = np.hstack(nd)
    e_obs, TE, TE_null, mu, sdv = c24.te_stat(obs, nc)
    out = {"obs": obs, "obs_dep": obs_dep, "null_counts": nc, "null_dep": nd, "e_obs": e_obs, "TE": TE, "TE_null": TE_null,
           "mu": mu, "sd": sdv, "n_cells": info["n_strata"], "info": info}
    if keep_z:
        out["z"] = z
    return out


def mode_core():
    X, scan, wc, rare, M, y, h5, h9, bD, bA = setup()
    log(f"loaded X {X.shape} rare {int(rare.sum())}")
    sv = {}
    meta = {"start_utc": NOW()}
    # ---- reproduction checks (D13 generator & seeds) ----
    for nm, st, seed in (("baseD", bD, 2026121320), ("baseA", bA, 2026121310)):
        o = run_design(X, rare, y, st, 2000, seed, gen="d13")
        assert o["n_cells"] == EXPECT_CELLS[nm], (nm, o["n_cells"])
        # full 12-cell D13 table (ge/le 3, 3.5, 4) for exact reproduction
        z = o["z"]; tab = {}
        Yp = d9.strat_perms(y, st, 2000, seed).astype(np.float32)
        E, sd, _ = c24.strat_EV(st, y, X)
        cn = {}
        for c0 in range(0, 2000, 250):
            Zp = c24.zcols(X, Yp[:, c0:c0 + 250], E, sd)
            for t in (3.0, 3.5, 4.0):
                for sub, mk in (("all", slice(None)), ("rare", rare)):
                    cn.setdefault(f"ge{t}_{sub}", []).extend((Zp[mk] >= t).sum(0)); cn.setdefault(f"le{t}_{sub}", []).extend((Zp[mk] <= -t).sum(0))
            del Zp
        for t in (3.0, 3.5, 4.0):
            for sub, mk in (("all", slice(None)), ("rare", rare)):
                for s, ob in (("ge", int((z[mk] >= t).sum())), ("le", int((z[mk] <= -t).sum()))):
                    nv = np.array(cn[f"{s}{t}_{sub}"])
                    tab[f"{s}{t}_{sub}"] = {"real": ob, "null_mean": float(nv.mean()), "null_q95": float(np.percentile(nv, 95)),
                                            "p_one_sided": float((1 + (nv >= ob).sum()) / (1 + len(nv)))}
        del Yp
        meta[f"{nm}_d13table"] = tab
        for k in ("obs", "obs_dep", "null_counts", "null_dep", "e_obs", "TE_null", "mu", "sd", "z"):
            sv[f"{nm}__{k}"] = o[k]
        sv[f"{nm}__TE"] = np.array(o["TE"]); meta[f"{nm}_info"] = o["info"]
        log(f"{nm}: cells {o['n_cells']} obs {o['obs']} mu {np.round(o['mu'], 3)} TE {o['TE']:.3f}")
    # ---- real-HLA designs ----
    for D, (bk, hk) in DESIGNS.items():
        base = bD if bk == "D" else bA; grp = h5 if hk == "hla5" else h9
        st = base * 10 + grp
        o1 = run_design(X, rare, y, st, P1, SEED_P1)
        assert o1["n_cells"] == EXPECT_CELLS[D], (D, o1["n_cells"])
        o2 = run_design(X, rare, y, st, P2, SEED_P2, keep_z=False)
        for k in ("obs", "obs_dep", "null_counts", "null_dep", "e_obs", "TE_null", "mu", "sd", "z"):
            sv[f"{D}__P1__{k}"] = o1[k]
        sv[f"{D}__P1__TE"] = np.array(o1["TE"])
        for k in ("obs", "null_counts", "e_obs", "TE_null", "mu", "sd"):
            sv[f"{D}__P2__{k}"] = o2[k]
        sv[f"{D}__P2__TE"] = np.array(o2["TE"])
        meta[f"{D}_info"] = o1["info"]
        log(f"{D}: cells {o1['n_cells']} obs {o1['obs']} muP1 {np.round(o1['mu'], 2)} TE_P1 {o1['TE']:.3f} TE_P2 {o2['TE']:.3f}")
    meta["end_utc"] = NOW(); meta["peak_rss_MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    sv["meta_json"] = np.array(json.dumps(meta))
    np.savez_compressed(os.path.join(W, "d27_h7b_core.npz"), **sv)
    log(f"saved core; peak RSS {meta['peak_rss_MB']} MB")


def mode_pseudo(D, K0, K1):
    X, scan, wc, rare, M, y, h5, h9, bD, bA = setup()
    bk, hk = DESIGNS[D]
    base = bD if bk == "D" else bA; grp = h5 if hk == "hla5" else h9
    TE = []; EO = []; OBS = []; MU = []; SD = []; ZK = []; NC = []
    for k in range(K0, K1):
        g = c24.pseudo_group(grp, base, y, 2026122500 + k)
        # efficiency match check: (base, label, group) counts identical
        key_r = np.unique(np.c_[base, y.astype(int), grp], axis=0, return_counts=True)
        key_p = np.unique(np.c_[base, y.astype(int), g], axis=0, return_counts=True)
        assert np.array_equal(key_r[0], key_p[0]) and np.array_equal(key_r[1], key_p[1])
        o = run_design(X, rare, y, base * 10 + g, P2, 2026122600 + k)
        TE.append(o["TE"]); EO.append(o["e_obs"]); OBS.append(o["obs"]); MU.append(o["mu"]); SD.append(o["sd"])
        ZK.append(o["z"].astype(np.float32)); NC.append(o["n_cells"])
        if (k - K0) % 5 == 0:
            log(f"{D} k={k} cells {o['n_cells']} TE {o['TE']:.3f}")
    np.savez_compressed(os.path.join(W, f"d27_h7b_pseudo_{D}_{K0}_{K1}.npz"), k=np.arange(K0, K1), TE=np.array(TE), e_obs=np.array(EO),
                        obs=np.array(OBS), mu=np.array(MU), sd=np.array(SD), z=np.array(ZK), n_cells=np.array(NC))
    log(f"saved {D} [{K0},{K1}) peak RSS {round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)} MB")


def mode_pch(M0, M1):
    X, scan, wc, rare, M, y_real, h5, h9, bD, bA = setup()
    del y_real  # PC-H uses only aggregate HLA5 rates (frozen pi), never the individual T1D labels
    pi = np.array([64 / 218, 80 / 231, 67 / 98, 37 / 214, 50 / 147])
    PP = 300; K = 19
    out = {}
    for m in range(M0, M1):
        rng = np.random.default_rng(2026122700 + m)
        ys = (rng.random(len(h5)) < pi[h5]).astype(np.float64)
        ob = run_design(X, rare, ys, bD, PP, 2026122800 + m, keep_z=False)
        oh = run_design(X, rare, ys, bD * 10 + h5, PP, 2026122810 + m, keep_z=False)
        tp = []
        for k in range(K):
            g = c24.pseudo_group(h5, bD, ys, 2026124000 + 100 * m + k)
            tp.append(run_design(X, rare, ys, bD * 10 + g, PP, 2026125000 + 100 * m + k, keep_z=False)["TE"])
        tp = np.array(tp)
        p_attr = (1 + int((tp <= oh["TE"]).sum())) / (1 + K)
        p_pers = (1 + int((oh["TE_null"] >= oh["TE"]).sum())) / (1 + PP)
        p_base = (1 + int((ob["TE_null"] >= ob["TE"]).sum())) / (1 + PP)
        out[m] = {"n_pos": int(ys.sum()), "TE_baseD": ob["TE"], "p_baseD": p_base, "obs_baseD": ob["obs"].tolist(), "mu_baseD": ob["mu"].tolist(),
                  "TE_D1": oh["TE"], "p_persist": p_pers, "obs_D1": oh["obs"].tolist(), "mu_D1": oh["mu"].tolist(),
                  "TE_pseudo": tp.tolist(), "TE_pseudo_mean": float(tp.mean()), "p_attr": p_attr}
        log(f"PC-H m={m}: npos {int(ys.sum())} TE_baseD {ob['TE']:.2f} (p {p_base:.3f}) TE_D1 {oh['TE']:.2f} pseudo mean {tp.mean():.2f} p_attr {p_attr:.3f}")
    np.savez_compressed(os.path.join(W, f"d27_h7b_pch_{M0}_{M1}.npz"), js=np.array(json.dumps(out)))


if __name__ == "__main__":
    md = sys.argv[1]
    if md == "core":
        mode_core()
    elif md == "pseudo":
        mode_pseudo(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
    elif md == "pch":
        mode_pch(int(sys.argv[2]), int(sys.argv[3]))
    else:
        raise SystemExit("unknown mode")
