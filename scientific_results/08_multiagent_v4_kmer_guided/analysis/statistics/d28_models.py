#!/usr/bin/env python
"""D28 executes the D25 frozen plan (H10) + D28_execution_addendum.md. Rows = negatives (label used only to select rows) with known
target status. Targets: class II DR3_any, DR4_any, DQB1*06:02 (primary); comparators A*02:01, DPB1*04:01 (raw-code decoding unverified).
Engine: inherited d14_common.run_engine2 / d08_common (imported read-only; not modified). Z = B0. Folds as H9 (R x 5-fold, seed
20261211+r, strata target x age band). Bootstrap B=1000 seed 20261213.
Modes:
  timing <ti>        one fold of all stage-A models (timing only; nothing saved to results)
  A <ti> [R]         stage A (19 class II models; perm null P=200 seed 20262501 for W, G, G+W) -> results JSON + OOF npz
  B <ti> [R]         stage B: OOF-calibrated pboot (P=200; seeds 20262502 G / 20262503 GX) for G vs G+W and GX vs GX+W; grouped CV R=3
  comp <ti> [R]      comparator models B0, G, W, G+W, B0+H, B0+H+W + perm null for W
  perv <ti>          per-V descriptive readout (Wc_v alone, R=1, P=100 perms seed 20262505, max-T)
  decide             frozen decision rule (addendum I12)
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
import sys, json, time, datetime
sys.path.insert(0, "/workspace/work/statistics")
import d14_common as d14
import d08_common as dc
import numpy as np

WORK = "/workspace/work/statistics"; RES = "/workspace/results/statistics"; REPR = "/workspace/work/statistics/d02_repr"
RJSON = os.path.join(RES, "D28_H10_results.json")
TARGETS = ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQB1*06:02(protective)", "A*02:01(A_201)", "DPB1*04:01(DPB1_401)"]
CLASS2 = TARGETS[:3]
SHORT = {TARGETS[0]: "DR3", TARGETS[1]: "DR4", TARGETS[2]: "DQB1_0602", TARGETS[3]: "A0201", TARGETS[4]: "DPB1_0401"}
H9REF = "/workspace/results/statistics/D14_H9_anatomy_results.json"
P_PERM = 200; SEED_PERM = 20262501; P_PB = 200; SEED_PB_G = 20262502; SEED_PB_GX = 20262503
P_PERV = 100; SEED_PERV = 20262505; B_BOOT = 1000; SEED_BOOT = 20261213; SEED_FOLD = 20261211


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


class WV:
    """Within-V data for the analysis rows r_ (local index). fV[v] = f[i,v,:] (float32, n x 8000)."""
    def __init__(self, A, r_, w_v):
        C = A["C"]; nV = C.shape[1]; n = len(r_)
        self.nV = nV; self.n = n
        self.loc = np.full(C.shape[0], -1); self.loc[r_] = np.arange(n)
        Csub = C[r_]
        self.Nv = Csub.sum(2, dtype=np.int64).astype(np.float64)
        self.O = Csub.sum(1, dtype=np.int64).astype(np.float64)
        self.Nsub = self.Nv.sum(1)
        self.u = self.Nv / self.Nsub[:, None]
        self.P = self.O / self.Nsub[:, None]
        self.fV = np.zeros((nV, n, 8000), np.float32)
        for v in range(nV):
            ok = self.Nv[:, v] > 0
            self.fV[v][ok] = Csub[ok, v, :].astype(np.float32) / self.Nv[ok, v][:, None].astype(np.float32)
        del Csub
        We = np.where(self.Nv > 0, np.asarray(w_v)[None, :], 0.0); We = We / We.sum(1, keepdims=True)
        self.Wds = np.zeros((n, 8000))
        for v in range(nV):
            self.Wds += We[:, v][:, None] * self.fV[v]
        self.n_empty_cells = int((self.Nv == 0).sum())
        self.key = None; self.cache = None; self.ncols_log = {"keepk": [], "Wc": []}

    def fold(self, rows, tr):
        key = (len(rows), int(rows.sum()), tr.tobytes())
        if key == self.key:
            return self.cache
        li = self.loc[rows]; assert (li >= 0).all()
        ltr = li[tr]
        keepk = np.median(self.O[ltr], 0) >= 5.0
        wtr = np.zeros(self.n); wtr[ltr] = 1.0
        num = np.zeros((self.nV, 8000))
        for v in range(self.nV):
            num[v] = ((wtr * self.Nv[:, v]).astype(np.float32) @ self.fV[v]).astype(np.float64)
        den = self.Nv[ltr].sum(0)
        ref = num / den[:, None]
        E = self.u[li] @ ref
        Wm = self.P[li] - E
        self.key = key
        self.cache = {"keepk": keepk, "E": E, "W": Wm, "cm": num / len(ltr), "li": li}
        self.ncols_log["keepk"].append(int(keepk.sum()))
        return self.cache


class RepBlock:
    def __init__(self, wv, kind, wdsvl=None):
        self.wv = wv; self.kind = kind; self.wdsvl = wdsvl

    def X(self, rows, tr):
        c = self.wv.fold(rows, tr); li = c["li"]; k = np.nonzero(c["keepk"])[0]
        if self.kind == "P":
            M = self.wv.P[np.ix_(li, k)]
        elif self.kind == "E":
            M = c["E"][:, k]
        elif self.kind == "W":
            M = c["W"][:, k]
        elif self.kind == "Wds":
            M = self.wv.Wds[np.ix_(li, k)]
        elif self.kind == "WdsVL":
            M = self.wdsvl[np.ix_(li, k)]
        else:
            raise ValueError(self.kind)
        return dc._std(M, tr)


class WcBlock:
    def __init__(self, wv, vsub=None, log=True):
        self.wv = wv; self.vsub = list(range(wv.nV)) if vsub is None else list(vsub); self.log = log

    def X(self, rows, tr):
        c = self.wv.fold(rows, tr); li = c["li"]
        parts = []
        for v in self.vsub:
            kk = np.nonzero(c["cm"][v] >= 5.0)[0]
            if len(kk):
                parts.append(self.wv.fV[v][np.ix_(li, kk)])
        X = np.concatenate(parts, 1)
        mu = X[tr].mean(0, dtype=np.float64).astype(np.float32); sd = X[tr].std(0, dtype=np.float64).astype(np.float32)
        ok = sd > 1e-8
        X = (X[:, ok] - mu[ok]) / sd[ok]
        if self.log:
            self.wv.ncols_log["Wc"].append(int(X.shape[1]))
        return X


class GXBlock:
    def __init__(self, D, A):
        self.G = d14.GBlock(D)
        d = np.load(os.path.join(REPR, "d_usage.npz"), allow_pickle=True)["canonical_unique"].astype(float)
        vj = np.load(os.path.join(REPR, "vj_usage.npz"), allow_pickle=True)["canonical_unique"].astype(float)
        self.dfreq = d / d.sum(1, keepdims=True); self.vjfreq = vj / vj.sum(1, keepdims=True)
        NL = A["NLEN"][:, :-1, :].astype(float)  # selected V only
        bins = [NL[:, :, :12].sum(2)] + [NL[:, :, L] for L in range(12, 19)] + [NL[:, :, 19:].sum(2)]
        B = np.stack(bins, 2)  # n x V x 9
        tot = B.sum(2, keepdims=True)
        self.vlen = np.where(tot > 0, B / np.maximum(tot, 1), 0.0).reshape(B.shape[0], -1)
        self.p_log = []

    def X(self, rows, tr):
        parts = []; ps = []
        Xg = self.G.X(rows, tr); parts.append(Xg / np.sqrt(Xg.shape[1])); ps.append(Xg.shape[1])
        for fr in (self.dfreq, self.vjfreq):
            keep = fr[rows[tr]].mean(0) >= 0.001
            Xp = dc._std(np.log(fr[rows][:, keep] + 1e-4), tr); parts.append(Xp / np.sqrt(Xp.shape[1])); ps.append(Xp.shape[1])
        Xl = dc._std(self.vlen[rows], tr); parts.append(Xl / np.sqrt(Xl.shape[1])); ps.append(Xl.shape[1])
        self.p_log.append(ps)
        return np.column_stack(parts)


def load():
    t0 = time.time()
    D = d14.load_all(need_S=True)
    A = dict(np.load(os.path.join(WORK, "d28_withinV_arrays.npz")))
    assert list(A["rid"]) == list(D["rid"])
    vset = json.load(open(os.path.join(WORK, "d28_vset.json")))
    assert list(A["genes"]) == vset["genes"]
    print(f"loaded {time.time() - t0:.1f}s", flush=True)
    return D, A, vset


def target_rows(D, tg):
    v = D["mk"][tg]; neg = D["y"] == 0
    r_ = np.nonzero(neg & (v != -1))[0]; T = (v[r_] == 1).astype(float)
    return r_, T


def mk(name, z, blocks, cols):
    return {"name": name, "Z": z, "blocks": blocks, "cols": np.asarray(cols)}


def build_blocks(D, A, vset, r_):
    wv = WV(A, r_, vset["w_v"])
    blocks = {"G": d14.GBlock(D), "GX": GXBlock(D, A), "S": dc.SBlock(D), "Kf": dc.KmerBlock(D["Cf"]), "Kd": dc.KmerBlock(D["Cd"]),
              "W": RepBlock(wv, "W"), "P": RepBlock(wv, "P"), "E": RepBlock(wv, "E"), "Wds": RepBlock(wv, "Wds"),
              "WdsVL": RepBlock(wv, "WdsVL", A["WDSVL"][r_] if False else None), "Wc": WcBlock(wv)}
    # WdsVL is indexed by local row via wv.loc -> provide local array
    blocks["WdsVL"].wdsvl = A["WDSVL"][r_]
    return wv, blocks


def stageA_models(perm_cols, drop_SKfW=False):
    c0 = [0]; pc = [0] + list(perm_cols)
    M = [mk("B0", "B0", [], c0), mk("G", "B0", ["G"], pc), mk("GX", "B0", ["GX"], c0), mk("W", "B0", ["W"], pc),
         mk("P", "B0", ["P"], c0), mk("E", "B0", ["E"], c0), mk("Kd", "B0", ["Kd"], c0), mk("Wc", "B0", ["Wc"], c0),
         mk("G+W", "B0", ["G", "W"], pc), mk("G+P", "B0", ["G", "P"], c0), mk("G+E", "B0", ["G", "E"], c0),
         mk("G+Kd", "B0", ["G", "Kd"], c0), mk("GX+W", "B0", ["GX", "W"], c0), mk("G+W+Kd", "B0", ["G", "W", "Kd"], c0),
         mk("G+Wds", "B0", ["G", "Wds"], c0), mk("GX+WdsVL", "B0", ["GX", "WdsVL"], c0), mk("G+Wc", "B0", ["G", "Wc"], c0),
         mk("S+Kf", "B0", ["S", "Kf"], c0)]
    if not drop_SKfW:
        M.append(mk("S+Kf+W", "B0", ["S", "Kf", "W"], c0))
    return M


CONTRASTS_A = {"PRIMARY_dAUC1_G+W_vs_G": ("G+W", "G"), "KEY_SECONDARY_dAUC2_GX+W_vs_GX": ("GX+W", "GX"),
               "EFFICIENCY_CONTROL_G+P_vs_G": ("G+P", "G"), "G+E_vs_G(V-usage_in_composition_form)": ("G+E", "G"),
               "Kd_beyond_G+W(G+W+Kd_vs_G+W)": ("G+W+Kd", "G+W"), "W_beyond_G+Kd(G+W+Kd_vs_G+Kd)": ("G+W+Kd", "G+Kd"),
               "Kd_beyond_G(H9_replication)": ("G+Kd", "G"), "G+Wds_vs_G": ("G+Wds", "G"), "GX+WdsVL_vs_GX": ("GX+WdsVL", "GX"),
               "G+Wc_vs_G": ("G+Wc", "G"), "S+Kf+W_vs_S+Kf": ("S+Kf+W", "S+Kf"), "GX_vs_G": ("GX", "G"), "G_vs_B0": ("G", "B0"),
               "W_vs_B0": ("W", "B0"), "P_vs_B0": ("P", "B0"), "E_vs_B0": ("E", "B0"), "Kd_vs_B0": ("Kd", "B0"), "Wc_vs_B0": ("Wc", "B0")}


def load_json():
    if os.path.exists(RJSON):
        return json.load(open(RJSON))
    return {"plan": "results/statistics/D25_frozen_plan.md", "addendum": "results/statistics/D28_execution_addendum.md",
            "created": now(), "targets": {}, "reduction_ladder": [], "status": "in progress"}


def save_json(out):
    out["updated"] = now()
    tmp = RJSON + ".tmp"
    json.dump(out, open(tmp, "w"), indent=1)
    os.replace(tmp, RJSON)


def single_vs_perm(MET, M, Tcols_null):
    a = MET[M["name"]]["pooled"]
    obs = float(a[:, 0].mean()); pos = d14.colpos(M, Tcols_null)
    nd = np.nanmean(a[:, pos], 0); k = int((nd >= obs).sum())
    return {"auc_obs": obs, "null_P": int(len(nd)), "p_one_sided": float((1 + k) / (1 + len(nd))), "p_floor": float(1 / (1 + len(nd))),
            "null_mean": float(nd.mean()), "null_q95": float(np.percentile(nd, 95)), "null_max": float(nd.max())}


def subgroup_eval(D, r_, T, OOF, pairs):
    sg = {}
    for gname in ["CTRL", "FDR"]:
        ii = np.nonzero(D["group"][r_] == gname)[0]
        if T[ii].sum() < 5 or (len(ii) - T[ii].sum()) < 5:
            sg[gname] = "too few"; continue
        Wg = dc.boot_counts(T[ii], B_BOOT, SEED_BOOT); sub = {"n": int(len(ii)), "n_pos": int(T[ii].sum())}
        R = OOF[pairs[0][0]].shape[0]
        for f, b in pairs:
            af = np.array([dc.auc_cols(OOF[f][r][ii][:, None], T[ii][:, None])[0] for r in range(R)])
            ab = np.array([dc.auc_cols(OOF[b][r][ii][:, None], T[ii][:, None])[0] for r in range(R)])
            bf = np.mean([dc.boot_auc(OOF[f][r][ii], T[ii], Wg) for r in range(R)], 0)
            bb = np.mean([dc.boot_auc(OOF[b][r][ii], T[ii], Wg) for r in range(R)], 0)
            sub[f"{f}_vs_{b}"] = {"auc_full": float(af.mean()), "auc_base": float(ab.mean()), "dAUC": float((af - ab).mean()),
                                  "dAUC_boot95": [float(np.percentile(bf - bb, 2.5)), float(np.percentile(bf - bb, 97.5))]}
        sg[gname] = sub
    return sg


def h9_check(MET, tg):
    h = json.load(open(H9REF))["targets"].get(tg)
    if h is None:
        return None
    out = {}
    for nm in ["B0", "G", "G+Kd", "Kd", "S+Kf"]:
        if nm in MET and nm in h["single_auc"]:
            mine = float(MET[nm]["pooled"][:, 0].mean()); ref = h["single_auc"][nm]["auc"]
            out[nm] = {"d28": mine, "h9": ref, "abs_diff": abs(mine - ref)}
    return out


def mode_timing(ti):
    D, A, vset = load(); tg = TARGETS[ti]; r_, T = target_rows(D, tg)
    wv, blocks = build_blocks(D, A, vset, r_)
    perms = dc.strat_perms(T, D["ageband"][r_], P_PERM, SEED_PERM)
    Y = np.column_stack([T, perms]); models = stageA_models(np.arange(1, P_PERM + 1))
    folds = dc.make_folds((T * 10 + D["ageband"][r_]).astype(int), 1, SEED_FOLD)
    t0 = time.time()
    d14.run_engine2(D, r_, Y, models, blocks, [folds[0][:1]], d14.pooled_metric_fn, log=print)
    t1 = time.time() - t0
    print(json.dumps({"target": tg, "n": len(r_), "one_fold_seconds_stageA": round(t1, 1), "keepk": wv.ncols_log["keepk"],
                      "Wc_cols": wv.ncols_log["Wc"], "GX_parts": blocks["GX"].p_log, "n_empty_cells": wv.n_empty_cells,
                      "projected_stageA_R5_seconds": round(25 * t1, 0)}), flush=True)


def mode_A(ti, R):
    T0 = time.time(); D, A, vset = load(); tg = TARGETS[ti]; r_, T = target_rows(D, tg)
    out = load_json()
    if tg not in CLASS2:
        raise ValueError("stage A is for class II targets")
    drop = any(s.get("step") == "iii" for s in out["reduction_ladder"])
    wv, blocks = build_blocks(D, A, vset, r_)
    perms = dc.strat_perms(T, D["ageband"][r_], P_PERM, SEED_PERM)
    Y = np.column_stack([T, perms]); pidx = np.arange(1, P_PERM + 1)
    models = stageA_models(pidx, drop_SKfW=drop); Mb = {M["name"]: M for M in models}
    folds = dc.make_folds((T * 10 + D["ageband"][r_]).astype(int), R, SEED_FOLD)
    MET, OOF, HYP, tf = d14.run_engine2(D, r_, Y, models, blocks, folds, d14.pooled_metric_fn, log=lambda x: None)
    Wb = dc.boot_counts(T, B_BOOT, SEED_BOOT)
    res = {"stageA_start_end": [None, now()], "n": int(len(r_)), "n_pos": int(T.sum()), "R": R, "single_auc": {}, "contrasts": {}}
    for M in models:
        nm = M["name"]; a = MET[nm]["pooled"][:, 0]
        b = np.mean([dc.boot_auc(OOF[nm][r], T, Wb) for r in range(R)], 0)
        res["single_auc"][nm] = {"auc": float(a.mean()), "rep_range": [float(a.min()), float(a.max())],
                                 "boot95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]}
    for cn, (f, b) in CONTRASTS_A.items():
        if f in Mb and b in Mb:
            res["contrasts"][cn] = d14.summarize(MET, OOF, Mb[f], Mb[b], "pooled", None, T, Wb)
    d1 = res["contrasts"]["PRIMARY_dAUC1_G+W_vs_G"]["dAUC"]; de = res["contrasts"]["EFFICIENCY_CONTROL_G+P_vs_G"]["dAUC"]
    res["share_dAUC1_over_dAUC(G+P_vs_G)_descriptive"] = float(d1 / de) if abs(de) > 1e-12 else None
    res["perm_null_W_alone"] = single_vs_perm(MET, Mb["W"], pidx)
    res["perm_null_G_alone"] = single_vs_perm(MET, Mb["G"], pidx)
    nf = d14.summarize(MET, OOF, Mb["G+W"], Mb["G"], "pooled", pidx, T, Wb)
    res["perm_noise_floor_dAUC1_reference_only"] = {k: nf[k] for k in nf if k.startswith("null") or k.startswith("p_")}
    res["subgroup_eval_negatives_descriptive"] = subgroup_eval(D, r_, T, OOF, [("G+W", "G"), ("G+P", "G")])
    res["engine_check_vs_H9"] = h9_check(MET, tg)
    res["hyper"] = d14.hyp_summary2(HYP)
    res["n_cols"] = {"P/E/W/Wds/WdsVL_keep_median_O>=5": [int(min(wv.ncols_log["keepk"])), int(max(wv.ncols_log["keepk"]))],
                     "Wc": [int(min(wv.ncols_log["Wc"])), int(max(wv.ncols_log["Wc"]))],
                     "GX_parts(G,D,VJ,perVlen)_first_fold": blocks["GX"].p_log[0], "n_empty_rep_V_cells": wv.n_empty_cells}
    res["stageA_seconds"] = round(time.time() - T0, 1); res["stageA_fold_seconds_mean"] = float(np.mean(tf))
    res["seeds"] = {"folds": [SEED_FOLD + r for r in range(R)], "perm": SEED_PERM, "boot": SEED_BOOT}
    np.savez_compressed(os.path.join(RES, f"D28_H10_oof_{SHORT[tg]}.npz"), rows=r_, T=T,
                        **{"OOF_" + k: v for k, v in OOF.items()})
    np.savez_compressed(os.path.join(WORK, f"d28_stageA_null_{SHORT[tg]}.npz"), perms=perms,
                        **{"MET_" + k: v["pooled"] for k, v in MET.items()})
    out = load_json(); out["targets"].setdefault(tg, {})["stageA"] = res; out["targets"][tg]["status"] = "stageA complete"
    save_json(out)
    c = res["contrasts"]
    print(tg, res["n"], res["n_pos"], "sec", res["stageA_seconds"], flush=True)
    print(" AUC", {k: round(v["auc"], 4) for k, v in res["single_auc"].items()}, flush=True)
    for cn, v in c.items():
        print("  ", cn, round(v["auc_base"], 4), "->", round(v["auc_full"], 4), "d", round(v["dAUC"], 4), [round(x, 4) for x in v["dAUC_boot95"]],
              "rep", [round(v["dAUC_rep_min"], 4), round(v["dAUC_rep_max"], 4)], flush=True)
    print(" W perm", dc.r4(res["perm_null_W_alone"]), flush=True)
    print(" H9 check", dc.r4(res["engine_check_vs_H9"]), flush=True)
    print(" ncols", res["n_cols"], flush=True)


def gen_pboot(s, T, P, seed):
    from sklearn.linear_model import LogisticRegression
    z = (s - s.mean()) / s.std()
    lr = LogisticRegression(C=1e6, max_iter=20000).fit(z[:, None], T)
    p = lr.predict_proba(z[:, None])[:, 1]
    rng = np.random.default_rng(seed)
    Yb = (rng.random((len(T), P)) < p[:, None]).astype(float)
    info = {"coef_per_sd": float(lr.coef_[0, 0]), "intercept": float(lr.intercept_[0]),
            "generator_auc_mean_oof_score": float(dc.auc_cols(s[:, None], T[:, None])[0]),
            "generator_expected_auc_p_vs_T": float(dc.auc_cols(p[:, None], T[:, None])[0]),
            "mean_prevalence_null": float(Yb.mean()), "prevalence_real": float(T.mean()), "P": P, "seed": seed}
    return Yb, info


def mode_B(ti, R):
    T0 = time.time(); D, A, vset = load(); tg = TARGETS[ti]; r_, T = target_rows(D, tg)
    z = np.load(os.path.join(RES, f"D28_H10_oof_{SHORT[tg]}.npz"))
    assert np.array_equal(z["rows"], r_) and np.array_equal(z["T"], T)
    out = load_json(); sa = out["targets"][tg]["stageA"]
    assert sa["R"] == R
    YG, infoG = gen_pboot(z["OOF_G"].mean(0), T, P_PB, SEED_PB_G)
    YX, infoX = gen_pboot(z["OOF_GX"].mean(0), T, P_PB, SEED_PB_GX)
    Y = np.column_stack([T, YG, YX]); ig = np.arange(1, P_PB + 1); ix = np.arange(P_PB + 1, 2 * P_PB + 1)
    wv, blocks = build_blocks(D, A, vset, r_)
    models = [mk("G", "B0", ["G"], np.r_[0, ig]), mk("G+W", "B0", ["G", "W"], np.r_[0, ig]),
              mk("GX", "B0", ["GX"], np.r_[0, ix]), mk("GX+W", "B0", ["GX", "W"], np.r_[0, ix])]
    Mb = {M["name"]: M for M in models}
    folds = dc.make_folds((T * 10 + D["ageband"][r_]).astype(int), R, SEED_FOLD)
    MET, OOF, HYP, tf = d14.run_engine2(D, r_, Y, models, blocks, folds, d14.pooled_metric_fn, log=lambda x: None)
    # determinism check: real column reproduces stage A
    det = {nm: float(np.max(np.abs(OOF[nm] - z["OOF_" + nm]))) for nm in Mb}
    Wb = dc.boot_counts(T, B_BOOT, SEED_BOOT)
    p1 = d14.summarize(MET, OOF, Mb["G+W"], Mb["G"], "pooled", ig, T, Wb)
    p2 = d14.summarize(MET, OOF, Mb["GX+W"], Mb["GX"], "pooled", ix, T, Wb)
    nullbase = {"G_null_auc_mean": float(np.nanmean(MET["G"]["pooled"][:, 1:])), "GX_null_auc_mean": float(np.nanmean(MET["GX"]["pooled"][:, 1:]))}
    resB = {"pboot_dAUC1_G+W_vs_G": p1, "pboot_dAUC2_GX+W_vs_GX": p2, "generator_G": infoG, "generator_GX": infoX,
            "null_baseline_auc": nullbase, "determinism_max_abs_oof_diff_vs_stageA": det, "stageB_seconds": round(time.time() - T0, 1)}
    np.savez_compressed(os.path.join(WORK, f"d28_stageB_null_{SHORT[tg]}.npz"), Y=Y, **{"MET_" + k: v["pooled"] for k, v in MET.items()})
    out = load_json(); out["targets"][tg]["stageB_pboot"] = resB; out["targets"][tg]["status"] = "stageB complete"; save_json(out)
    print(tg, "pboot dAUC1", dc.r4({k: p1[k] for k in ["dAUC", "dAUC_boot95", "p_one_sided", "null_mean", "null_q95", "null_max"]}), flush=True)
    print(tg, "pboot dAUC2", dc.r4({k: p2[k] for k in ["dAUC", "dAUC_boot95", "p_one_sided", "null_mean", "null_q95", "null_max"]}), flush=True)
    print(" gen", dc.r4(infoG), dc.r4(infoX), dc.r4(nullbase), "det", det, flush=True)
    # grouped CV (HLA-identical components), R=3
    t1 = time.time()
    gm = [mk("G", "B0", ["G"], [0]), mk("G+W", "B0", ["G", "W"], [0]), mk("GX", "B0", ["GX"], [0]), mk("GX+W", "B0", ["GX", "W"], [0])]
    Mg = {M["name"]: M for M in gm}
    gf = dc.make_folds(T.astype(int), 3, SEED_FOLD, groups=D["hla_ident_group"][r_])
    MG, OG, HG, _ = d14.run_engine2(D, r_, T[:, None], gm, blocks, gf, d14.pooled_metric_fn, log=lambda x: None)
    resG = {"dAUC1_G+W_vs_G": d14.summarize(MG, OG, Mg["G+W"], Mg["G"], "pooled", None, T, Wb),
            "dAUC2_GX+W_vs_GX": d14.summarize(MG, OG, Mg["GX+W"], Mg["GX"], "pooled", None, T, Wb),
            "seconds": round(time.time() - t1, 1), "R": 3, "seeds": [SEED_FOLD + r for r in range(3)]}
    out = load_json(); out["targets"][tg]["grouped_cv_R3"] = resG; out["targets"][tg]["status"] = "complete (A+B+grouped)"; save_json(out)
    print(tg, "grouped", dc.r4({k: {kk: v[kk] for kk in ["auc_base", "auc_full", "dAUC", "dAUC_boot95"]} for k, v in resG.items() if isinstance(v, dict)}), flush=True)
    print("total sec", round(time.time() - T0, 1), flush=True)


def mode_comp(ti, R):
    T0 = time.time(); D, A, vset = load(); tg = TARGETS[ti]; r_, T = target_rows(D, tg)
    out = load_json(); lite = any(s.get("step") == "iv" for s in out["reduction_ladder"])
    wv, blocks = build_blocks(D, A, vset, r_)
    perms = dc.strat_perms(T, D["ageband"][r_], P_PERM, SEED_PERM); pidx = np.arange(1, P_PERM + 1)
    Y = np.column_stack([T, perms])
    models = [mk("B0", "B0", [], [0]), mk("G", "B0", ["G"], [0]), mk("W", "B0", ["W"], np.r_[0, pidx]), mk("G+W", "B0", ["G", "W"], [0])]
    if not lite:
        models += [mk("B0+H", "B0+H", [], [0]), mk("B0+H+W", "B0+H", ["W"], [0])]
    Mb = {M["name"]: M for M in models}
    folds = dc.make_folds((T * 10 + D["ageband"][r_]).astype(int), R, SEED_FOLD)
    MET, OOF, HYP, tf = d14.run_engine2(D, r_, Y, models, blocks, folds, d14.pooled_metric_fn, log=lambda x: None)
    Wb = dc.boot_counts(T, B_BOOT, SEED_BOOT)
    res = {"n": int(len(r_)), "n_pos": int(T.sum()), "R": R, "single_auc": {}, "contrasts": {}}
    for M in models:
        nm = M["name"]; a = MET[nm]["pooled"][:, 0]
        b = np.mean([dc.boot_auc(OOF[nm][r], T, Wb) for r in range(R)], 0)
        res["single_auc"][nm] = {"auc": float(a.mean()), "rep_range": [float(a.min()), float(a.max())],
                                 "boot95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]}
    cons = {"G+W_vs_G": ("G+W", "G"), "W_vs_B0": ("W", "B0"), "G_vs_B0": ("G", "B0"), "H_over_B0(classII_LD_ref)": ("B0+H", "B0"),
            "W_beyond_H(B0+H+W_vs_B0+H)": ("B0+H+W", "B0+H")}
    for cn, (f, b) in cons.items():
        if f in Mb and b in Mb:
            res["contrasts"][cn] = d14.summarize(MET, OOF, Mb[f], Mb[b], "pooled", None, T, Wb)
    res["perm_null_W_alone"] = single_vs_perm(MET, Mb["W"], pidx)
    res["engine_check_vs_H9"] = h9_check(MET, tg)
    res["hyper"] = d14.hyp_summary2(HYP); res["seconds"] = round(time.time() - T0, 1)
    np.savez_compressed(os.path.join(RES, f"D28_H10_oof_{SHORT[tg]}.npz"), rows=r_, T=T, **{"OOF_" + k: v for k, v in OOF.items()})
    out = load_json(); out["targets"][tg] = {"comparator": res, "status": "complete" + (" (ladder iv)" if lite else "")}; save_json(out)
    print(tg, res["n"], res["n_pos"], "sec", res["seconds"], {k: round(v["auc"], 4) for k, v in res["single_auc"].items()}, flush=True)
    for cn, v in res["contrasts"].items():
        print("  ", cn, round(v["auc_base"], 4), "->", round(v["auc_full"], 4), "d", round(v["dAUC"], 4), [round(x, 4) for x in v["dAUC_boot95"]], flush=True)
    print(" W perm", dc.r4(res["perm_null_W_alone"]), "H9", dc.r4(res["engine_check_vs_H9"]), flush=True)


def mode_perv(ti):
    T0 = time.time(); D, A, vset = load(); tg = TARGETS[ti]; r_, T = target_rows(D, tg)
    wv = WV(A, r_, vset["w_v"]); genes = vset["genes"]
    blocks = {f"Wc_{g}": WcBlock(wv, [v], log=False) for v, g in enumerate(genes)}
    perms = dc.strat_perms(T, D["ageband"][r_], P_PERV, SEED_PERV); pidx = np.arange(1, P_PERV + 1)
    Y = np.column_stack([T, perms])
    models = [mk("B0", "B0", [], np.r_[0, pidx])] + [mk(f"Wc_{g}", "B0", [f"Wc_{g}"], np.r_[0, pidx]) for g in genes]
    folds = dc.make_folds((T * 10 + D["ageband"][r_]).astype(int), 1, SEED_FOLD)
    MET, OOF, HYP, tf = d14.run_engine2(D, r_, Y, models, blocks, folds, d14.pooled_metric_fn, log=lambda x: None)
    obs = np.array([MET[f"Wc_{g}"]["pooled"][0, 0] for g in genes])
    nul = np.array([MET[f"Wc_{g}"]["pooled"][0, 1:] for g in genes])  # V x P
    mx = nul.max(0)
    per = {}
    for v, g in enumerate(genes):
        per[g] = {"auc": float(obs[v]), "perm_p": float((1 + (nul[v] >= obs[v]).sum()) / (1 + P_PERV)),
                  "maxT_adj_p": float((1 + (mx >= obs[v]).sum()) / (1 + P_PERV)), "null_mean": float(nul[v].mean()),
                  "median_deep_central_per_rep": float(np.median(wv.Nv[:, v]))}
    b0 = float(MET["B0"]["pooled"][0, 0])
    res = {"n": int(len(r_)), "n_pos": int(T.sum()), "R": 1, "P": P_PERV, "seed_perm": SEED_PERV, "B0_auc": b0, "per_V": per,
           "n_V_perm_p<=0.05": int(sum(x["perm_p"] <= 0.05 for x in per.values())),
           "n_V_maxT_adj_p<=0.05": int(sum(x["maxT_adj_p"] <= 0.05 for x in per.values())),
           "seconds": round(time.time() - T0, 1), "status": "EXPLORATORY descriptive; not a test of H10"}
    out = load_json(); out.setdefault("per_V_readout", {})[tg] = res; save_json(out)
    top = sorted(per.items(), key=lambda kv: -kv[1]["auc"])[:8]
    print(tg, "B0", round(b0, 4), "nV p<=.05", res["n_V_perm_p<=0.05"], "maxT<=.05", res["n_V_maxT_adj_p<=0.05"], "sec", res["seconds"], flush=True)
    print("  top", [(g, round(x["auc"], 3), x["perm_p"], x["maxT_adj_p"]) for g, x in top], flush=True)


def mode_decide():
    out = load_json(); per = {}
    for tg in CLASS2:
        t = out["targets"].get(tg, {})
        if "stageA" not in t or "stageB_pboot" not in t:
            per[tg] = {"status": "NOT COMPLETE"}; continue
        c = t["stageA"]["contrasts"]; pb = t["stageB_pboot"]
        d1 = c["PRIMARY_dAUC1_G+W_vs_G"]; d2 = c["KEY_SECONDARY_dAUC2_GX+W_vs_GX"]; ef = c["EFFICIENCY_CONTROL_G+P_vs_G"]
        p1 = pb["pboot_dAUC1_G+W_vs_G"]["p_one_sided"]
        pm = d1["dAUC"] >= 0.01 and d1["dAUC_boot95"][0] > 0 and p1 <= 0.05
        pf = d1["dAUC"] < 0.01 or d1["dAUC_boot95"][0] <= 0
        gx = d2["dAUC"] > 0 and d2["dAUC_boot95"][0] > 0
        eo = ef["dAUC"] >= 0.01 and ef["dAUC_boot95"][0] > 0
        per[tg] = {"dAUC1": d1["dAUC"], "dAUC1_boot95": d1["dAUC_boot95"], "pboot_p1": p1, "primary_met": pm, "primary_fail": pf,
                   "dAUC2": d2["dAUC"], "dAUC2_boot95": d2["dAUC_boot95"], "pboot_p2": pb["pboot_dAUC2_GX+W_vs_GX"]["p_one_sided"], "gx_ok": gx,
                   "eff_dAUC": ef["dAUC"], "eff_boot95": ef["dAUC_boot95"], "eff_ok": eo}
    ok = [v for v in per.values() if "primary_met" in v]
    n_pm = sum(v["primary_met"] for v in ok); n_pmgx = sum(v["primary_met"] and v["gx_ok"] for v in ok)
    n_pf_eff = sum(v["primary_fail"] and v["eff_ok"] for v in ok)
    if len(ok) < 3:
        cat = "NOT DETERMINED (incomplete)"
    elif n_pmgx >= 2:
        cat = "SUPPORTED"
    elif n_pm >= 2:
        cat = "PARTIALLY SUPPORTED"
    elif n_pf_eff >= 2:
        cat = "WEAKENED"
    else:
        cat = "INCONCLUSIVE"
    strict = (n_pm >= 2 and all(v["gx_ok"] for v in ok if v["primary_met"])) if len(ok) == 3 else None
    out["decision"] = {"category": cat, "per_target": per, "n_primary_met": n_pm, "n_primary_met_and_gx_ok": n_pmgx,
                       "n_primary_fail_with_efficiency_ok": n_pf_eff, "n_primary_fail": sum(v["primary_fail"] for v in ok),
                       "strict_reading_SUPPORTED(all_primary_met_targets_gx_ok)": strict,
                       "rule": "addendum I12 (D25 s6 frozen)", "decided": now()}
    out["status"] = "complete" if len(ok) == 3 else out.get("status")
    save_json(out)
    print(json.dumps(dc.r4(out["decision"]), indent=1))


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "timing":
        mode_timing(int(sys.argv[2]))
    elif m == "A":
        mode_A(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 5)
    elif m == "B":
        mode_B(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 5)
    elif m == "comp":
        mode_comp(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 5)
    elif m == "perv":
        mode_perv(int(sys.argv[2]))
    elif m == "decide":
        mode_decide()
    else:
        raise ValueError(m)
