"""D21 step 4a: frozen label-free P5 score vector, covariates, diagnostics (NO labels).

Also (label-free simulation, random label vectors regenerated from the main-simulation seeds):
- directional signature of every simulated scenario on the 3 frozen components;
- P5adj (components residualised on covariates) power under selected scenarios, with private
  fraction and mean length recomputed per replicate (C2 PCs and partner count held at base values).
Outputs: results/statistics/05_cycle3_design/label_free_scores.npz (+ .sha256 sidecar),
         label_free_scores_summary.json, p5adj_simulation.json
"""
import os
import sys
import json
import time
import zlib
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c3_core as C
import c3_simulate as SIM

RES = "/workspace/results/statistics/05_cycle3_design"
WORK = "/workspace/work/statistics/05_cycle3"
COMPONENTS = ["g_ind1", "g_tail", "l5_tail"]
KINDS = ("g", "l5")
COV_NAMES = ["private_frac", "mean_len", "c2_pc1", "c2_pc2", "c2_pc3", "c2_pc4", "c2_pc5", "strong_partners"]
LEN_BINS = [(11, 12), (13, 13), (14, 14), (15, 15), (16, 16), (17, 17), (18, 999)]
SIM_MAIN_SEED = 20261360
ADJ_PERMSEED = 20261370
ADJ_SCEN = ["CC1_m160", "CC1_m320", "CC2_m24", "CC2_m80", "SM1_p100_w5", "SM1_p100_w25", "SM1_p20_w25",
            "SM1_p20_w100", "SM3_10x5_w25", "SM3_5x10_w25", "SM4_p100_w5", "SM4_p50_w5", "SM2_p50_w25",
            "SM0_w250", "SM5_m25", "N1_w250"]


def c2_pcs(base, can):
    elig = can & (base.inc == 1) & (base.len >= 11)
    F = np.zeros((C.NREP, 8 * 20 + len(LEN_BINS)))
    for i in np.flatnonzero(elig):
        s = base.str[i]
        r = base.rep[i]
        L = len(s)
        for j, p in enumerate((0, 1, 2, 3, L - 4, L - 3, L - 2, L - 1)):
            F[r, j * 20 + C.AA.index(s[p])] += 1
        for b, (lo, hi) in enumerate(LEN_BINS):
            if lo <= L <= hi:
                F[r, 160 + b] += 1
    n = np.bincount(base.rep[elig], minlength=C.NREP).astype(float)
    F = F / n[:, None]
    F = F[:, F.std(0) > 0]
    Z = (F - F.mean(0)) / F.std(0)
    U, sv, Vt = np.linalg.svd(Z, full_matrices=False)
    pcs = U[:, :5] * sv[:5]
    for k in range(5):
        if Vt[k, np.argmax(np.abs(Vt[k]))] < 0:
            pcs[:, k] *= -1
    return pcs, float((sv[:5] ** 2).sum() / (sv ** 2).sum())


def strong_partners(base):
    sh = np.flatnonzero(base.inc == 2)
    o = np.argsort(base.fh[sh], kind="stable")
    sh = sh[o]
    r = base.rep[sh].reshape(-1, 2)
    O = np.zeros((C.NREP, C.NREP))
    np.add.at(O, (r[:, 0], r[:, 1]), 1)
    O = O + O.T
    d = O.sum(1)
    E = np.outer(d, d) / max(d.sum() - 1.0, 1.0)
    lo = np.log((O + 0.5) / (E + 0.5))
    iu = np.triu_indices(C.NREP, 1)
    thr = np.quantile(lo[iu], 0.99)
    M = (lo >= thr)
    np.fill_diagonal(M, False)
    return M.sum(1).astype(float), float(thr)


def within_pairs(base):
    ix = base.idx["g"]
    k2 = ix.keys + (base.rep[ix.el_occ].astype(np.uint64) + np.uint64(1)) * C.PREP
    o = np.argsort(k2, kind="stable")
    s = k2[o]
    del k2
    flag = np.r_[True, s[1:] != s[:-1]]
    st = np.flatnonzero(flag)
    cnt = np.diff(np.r_[st, len(s)])
    A, B = [], []
    for m in np.unique(cnt[cnt >= 2]):
        g = st[cnt == m]
        Eid = o[g[:, None] + np.arange(m)[None, :]]
        for a in range(m):
            for b in range(a + 1, m):
                A.append(Eid[:, a])
                B.append(Eid[:, b])
    ea = np.concatenate(A)
    eb = np.concatenate(B)
    oa = ix.el_occ[ea].astype(np.int64)
    ob = ix.el_occ[eb].astype(np.int64)
    pos = ea - ix.off[oa]
    assert 2 * len(oa) == int(round(ix.O.sum())), "pair count mismatch"
    return oa, ob, pos


def diagnostics(base, can):
    ix = base.idx["g"]
    oa, ob, pos = within_pairs(base)
    L = base.len[oa]
    reach = np.zeros(len(oa), dtype=bool)
    std = np.zeros(len(oa), dtype=bool)
    for t, (a, b, p) in enumerate(zip(oa, ob, pos)):
        x, y_ = base.str[a][p], base.str[b][p]
        if x in C.SNV and y_ in C.SNV:
            std[t] = True
            reach[t] = y_ in C.SNV[x]
    flank = (pos < C.FLANK) | (pos >= L - C.FLANK)
    rp = base.rep[oa]
    npair = np.bincount(rp, minlength=C.NREP).astype(float)
    nstd = np.bincount(rp, weights=std, minlength=C.NREP)
    D = {"n_within_pairs": npair,
         "frac_pairs_snv_reachable": np.bincount(rp, weights=reach, minlength=C.NREP) / np.maximum(nstd, 1),
         "frac_pairs_flank_position": np.bincount(rp, weights=flank, minlength=C.NREP) / np.maximum(npair, 1)}
    # pooled descriptive reference: random substitution reachability under pooled central freqs
    n = base.n_occ
    G = coo_matrix((np.ones(len(oa)), (oa, ob)), shape=(n, n)).tocsr()
    ncomp, lab = connected_components(G, directed=False)
    size = np.bincount(lab, minlength=ncomp)
    deg = np.bincount(np.r_[oa, ob], minlength=n)
    edges = np.bincount(lab[oa], minlength=ncomp)
    maxdeg = np.zeros(ncomp, dtype=np.int64)
    np.maximum.at(maxdeg, lab, deg)
    crep = np.zeros(ncomp, dtype=np.int64)
    crep[lab] = base.rep
    big = size >= 3
    star = big & (edges == size - 1) & (maxdeg == size - 1)
    D["n_components_ge3"] = np.bincount(crep[big], minlength=C.NREP).astype(float)
    D["frac_star_among_ge3"] = np.bincount(crep[star], minlength=C.NREP) / np.maximum(D["n_components_ge3"], 1)
    linked = deg > 0
    D["frac_linked_in_ge3"] = (np.bincount(base.rep[linked & big[lab]], minlength=C.NREP)
                               / np.maximum(np.bincount(base.rep[linked], minlength=C.NREP), 1))
    # strata (descriptive): g_ind1 / g_tail within subsets
    priv = base.inc == 1
    for nm, msk in (("private", priv), ("shared", ~priv), ("len_lt11", base.len < 11), ("len_ge11", base.len >= 11)):
        sc = C.scores_from(ix.O, ix.N, base.rep, ix.elig & msk)
        D[f"g_ind1_{nm}"] = sc[:, 0]
        D[f"g_tail_{nm}"] = sc[:, 3]
    # label-free candidate clusters: per repertoire, top-5 components (size >= 3) by excess
    E = (ix.N - ix.O) / (C.NREP - 1)
    expct = np.bincount(lab, weights=1 - np.exp(-E), minlength=ncomp)
    excess = size - expct
    cand = {}
    members = {}
    bigc = np.flatnonzero(big)
    order_occ = np.argsort(lab, kind="stable")
    bnd = np.r_[0, np.cumsum(size)]
    for r in range(C.NREP):
        cr = bigc[crep[bigc] == r]
        top = cr[np.argsort(-excess[cr], kind="stable")[:5]]
        cand[r] = [{"size": int(size[c]), "edges": int(edges[c]), "excess": float(excess[c]),
                    "star": bool(star[c]),
                    "junctions": sorted(base.str[i] for i in order_occ[bnd[c]:bnd[c + 1]])} for c in top]
    pooled = {"n_pairs": int(len(oa)), "frac_snv_reachable": float(reach[std].mean()),
              "frac_flank_position": float(flank.mean()), "n_components_ge3": int(big.sum()),
              "frac_star_among_ge3": float(star[big].mean()) if big.any() else None}
    # reference: SNV reachability expected for a random substitution drawn from pooled central freqs
    f = np.zeros(20)
    for i in np.flatnonzero(can)[::50]:
        for ch in base.str[i][C.FLANK:base.len[i] - C.FLANK]:
            f[C.AA.index(ch)] += 1
    f /= f.sum()
    ref = 0.0
    for i, x in enumerate(C.AA):
        q = f.copy()
        q[i] = 0
        q /= q.sum()
        ref += f[i] * sum(q[C.AA.index(b)] for b in C.SNV[x])
    pooled["reference_snv_reachable_random_substitution"] = float(ref)
    return D, cand, pooled


def p5adj_simulation(base, imp, cov_base, n_r, priv_cnt, len_sum):
    z = np.load(os.path.join(WORK, "sim_main.npz"), allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    names = [f"{kd}_{a}" for kd in meta["kinds"] for a in meta["aggs"]]
    cols = [names.index(c) for c in COMPONENTS]
    sids = np.array([str(s) for s in z["sid"]])
    reps = z["rep"]
    Y = z["Y"]
    S = z["S"]
    sd0 = z["S0"][:, cols].std(0, ddof=1)
    # directional signatures for every scenario (label-free simulation output)
    sig = {}
    for s in sorted(set(sids)):
        m = np.flatnonzero(sids == s)
        dd = np.array([(S[i][:, cols][Y[i] == 1].mean(0) - S[i][:, cols][Y[i] == 0].mean(0)) / sd0 for i in m])
        sig[s] = {"mean_d_over_base_sd": dd.mean(0), "frac_positive": (dd > 0).mean(0)}
    out = {"signatures": sig, "components": COMPONENTS, "adj": {}}
    mismatch = 0
    for s in ADJ_SCEN:
        sc = SIM.parse(s)
        idxs = np.flatnonzero(sids == s)
        p_raw, p_adj, dpf = [], [], []
        for i in idxs:
            rng = np.random.default_rng(np.random.SeedSequence([SIM_MAIN_SEED, zlib.crc32(s.encode()), int(reps[i])]))
            y = rng.permutation(np.r_[np.ones(50, dtype=np.int64), np.zeros(50, dtype=np.int64)])
            if not np.array_equal(y, Y[i].astype(np.int64)):
                mismatch += 1
            rem, add, ar, car = imp.make(sc, y, rng)
            fa = C.full_hash(sorted(add, key=len), np.sort(np.fromiter(map(len, add), dtype=np.int64, count=len(add))))
            dk = np.r_[fa, base.fh[rem]]
            dv = np.r_[np.ones(len(fa)), -np.ones(len(rem))]
            Tf, inv = np.unique(dk, return_inverse=True)
            Df = np.bincount(inv.ravel(), weights=dv, minlength=len(Tf))
            remm = np.zeros(base.n_occ, dtype=bool)
            remm[rem] = True
            nz = Df != 0
            flo = np.searchsorted(base.fhs, Tf[nz], "left")
            fhi = np.searchsorted(base.fhs, Tf[nz], "right")
            fpos, fc = C.gather_ranges(flo, fhi)
            occ = base.fh_order[fpos]
            newinc = base.inc[occ] + np.repeat(Df[nz], fc)
            keep = ~remm[occ]
            occ, newinc = occ[keep], newinc[keep]
            dpriv = (np.bincount(base.rep[occ], weights=(newinc == 1).astype(float) - (base.inc[occ] == 1), minlength=C.NREP)
                     - np.bincount(base.rep[rem], weights=(base.inc[rem] == 1).astype(float), minlength=C.NREP)
                     + np.bincount(ar, minlength=C.NREP))
            n2 = n_r - np.bincount(base.rep[rem], minlength=C.NREP) + np.bincount(ar, minlength=C.NREP)
            ls2 = (len_sum - np.bincount(base.rep[rem], weights=base.len[rem].astype(float), minlength=C.NREP)
                   + np.bincount(ar, weights=np.fromiter(map(len, add), dtype=float, count=len(add)), minlength=C.NREP))
            cov = cov_base.copy()
            cov[:, 0] = (priv_cnt + dpriv) / n2
            cov[:, 1] = ls2 / n2
            Sm = S[i][:, cols]
            Yp = C.perm_labels(y, 999, ADJ_PERMSEED + int(i))
            p_raw.append(C.minp_test(Sm, y, Yp)["P"])
            p_adj.append(C.minp_test(residualise(Sm, cov), y, Yp)["P"])
            dpf.append(cov[y == 1, 0].mean() - cov[y == 0, 0].mean())
        p_raw, p_adj = np.array(p_raw), np.array(p_adj)
        xr, xa, n = int((p_raw <= 0.05).sum()), int((p_adj <= 0.05).sum()), len(p_raw)
        out["adj"][s] = {"n": n, "P5_x": xr, "P5_power": xr / n, "P5_cp95": C.clopper_pearson(xr, n),
                         "P5adj_x": xa, "P5adj_power": xa / n, "P5adj_cp95": C.clopper_pearson(xa, n),
                         "mean_private_frac_diff_pos_minus_neg": float(np.mean(dpf))}
        C.log(f"P5adj {s}: P5 {xr}/{n}  P5adj {xa}/{n}  dPF {np.mean(dpf):.5f}")
    out["label_vector_regeneration_mismatches"] = mismatch
    out["adj_permseed"] = ADJ_PERMSEED
    out["note"] = ("P5adj simulation: private fraction and mean length recomputed per replicate; C2 PCs and "
                   "strong-partner count held at base values (approximation).")
    return out


def residualise(S, X):
    Xc = np.column_stack([np.ones(len(X)), X])
    beta, *_ = np.linalg.lstsq(Xc, S, rcond=None)
    return S - Xc @ beta


def main():
    t0 = time.perf_counter()
    rep_ids, fnames, reps = C.load_repertoires()
    base = C.Base(reps, kinds=KINDS)
    del reps
    bs = base.base_scores()
    names = [f"{kd}_{a}" for kd in KINDS for a in C.AGGS]
    allS = np.column_stack([bs[kd] for kd in KINDS])
    S = allS[:, [names.index(c) for c in COMPONENTS]]
    t_score = time.perf_counter() - t0
    C.log(f"frozen score vector computed in {t_score:.1f}s")
    can = np.fromiter((C.is_canonical(s) for s in base.str), dtype=bool, count=base.n_occ)
    n_r = np.bincount(base.rep, minlength=C.NREP).astype(float)
    priv_cnt = np.bincount(base.rep, weights=(base.inc == 1).astype(float), minlength=C.NREP)
    len_sum = np.bincount(base.rep, weights=base.len.astype(float), minlength=C.NREP)
    pcs, pcs_var = c2_pcs(base, can)
    partners, thr = strong_partners(base)
    cov = np.column_stack([priv_cnt / n_r, len_sum / n_r, pcs, partners])
    extra = {"n_unique": n_r, "frac_noncanonical": 1 - np.bincount(base.rep, weights=can.astype(float), minlength=C.NREP) / n_r,
             "frac_len_lt11": np.bincount(base.rep, weights=(base.len < 11).astype(float), minlength=C.NREP) / n_r,
             "mean_E_g": np.bincount(base.rep, weights=(base.idx["g"].N - base.idx["g"].O) / 99, minlength=C.NREP) / n_r}
    D, cand, pooled = diagnostics(base, can)
    C.log("diagnostics done")
    diag_names = sorted(D)
    Dm = np.column_stack([D[k] for k in diag_names])
    corr = {}
    for j, c in enumerate(COMPONENTS):
        corr[c] = {nm: float(spearmanr(S[:, j], cov[:, k])[0]) for k, nm in enumerate(COV_NAMES)}
        corr[c].update({nm: float(spearmanr(S[:, j], v)[0]) for nm, v in extra.items()})
    npz = os.path.join(RES, "label_free_scores.npz")
    np.savez(npz, rep_ids=np.array(rep_ids), components=np.array(COMPONENTS), S=S,
             cov_names=np.array(COV_NAMES), cov=cov, diag_names=np.array(diag_names), diag=Dm,
             all_candidate_names=np.array(names), all_candidates=allS,
             extra_names=np.array(sorted(extra)), extra=np.column_stack([extra[k] for k in sorted(extra)]),
             candidates_json=json.dumps(C.to_py(cand)))
    h = C.sha256_file(npz)
    with open(npz + ".sha256", "w") as fh:
        fh.write(h + "  label_free_scores.npz\n")
    summ = {"components": COMPONENTS, "sha256_npz": h, "score_compute_s": t_score,
            "component_mean": S.mean(0), "component_sd": S.std(0, ddof=1),
            "component_min": S.min(0), "component_max": S.max(0),
            "component_spearman": spearmanr(S)[0], "covariate_names": COV_NAMES,
            "c2_pcs_variance_fraction": pcs_var, "strong_partner_logOE_threshold_q99": thr,
            "spearman_component_vs_covariates": corr, "diagnostics_pooled": pooled,
            "diag_names": diag_names, "diag_mean": Dm.mean(0), "maxrss_mb": C.maxrss_mb()}
    imp = C.Implanter(base)
    adj = p5adj_simulation(base, imp, cov, n_r, priv_cnt, len_sum)
    with open(os.path.join(RES, "p5adj_simulation.json"), "w") as fh:
        json.dump(C.to_py(adj), fh, indent=1)
    summ["total_s"] = time.perf_counter() - t0
    with open(os.path.join(RES, "label_free_scores_summary.json"), "w") as fh:
        json.dump(C.to_py(summ), fh, indent=1)
    C.log(f"done in {summ['total_s']:.1f}s; sha256 {h}")


if __name__ == "__main__":
    main()
