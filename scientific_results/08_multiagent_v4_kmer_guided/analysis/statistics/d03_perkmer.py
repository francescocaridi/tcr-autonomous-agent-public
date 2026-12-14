#!/usr/bin/env python
"""D03 per-3-mer association (frozen plan section 6). Unit = repertoire. Families: central (trim-4) primary, flank secondary.
Marginal: Mann-Whitney AUC, BH within family, max-|AUC-0.5| unrestricted permutation FWER (P=1000, seed 20261220).
Conditional: OLS x ~ y + B0 (global spline), BH within family, Freedman-Lane max-|t| FWER (P=1000, seed 20261221).
Secondary conditional sets: B0+mean CDR3 length, B0+HLA (BH counts). Split-half stability (seed 20261222).
Exploratory additions (logged as deviations): per-k-mer HLA-marker association among negatives + correlation of
disease vs marker t-profiles; split-half permutation reference (seed 20261223)."""
import sys, os, json, time, datetime
import numpy as np
from scipy import stats
sys.path.insert(0, "/workspace/work/statistics")
import d03_common as dc

T0 = time.time(); start = datetime.datetime.now().isoformat(timespec="seconds")
D = dc.load_data(need_k3=True)
n = D["n"]; y = D["y"]; allr = np.arange(n)
n1 = int(y.sum()); n0 = n - n1
neg = y == 0


def bh(p):
    m = len(p); o = np.argsort(p); q = p[o] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty(m); out[o] = np.minimum(q, 1); return out


def basis(Z):
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    return U[:, s > 1e-10 * s.max()]


def cond_t(X, yy, Z):
    Q = basis(Z); p0 = Q.shape[1]; nn = len(yy)
    ry = yy - Q @ (Q.T @ yy); ryy = ry @ ry
    Rr = X - Q @ (Q.T @ X)
    b = Rr.T @ ry / ryy
    rss = (Rr ** 2).sum(0) - b ** 2 * ryy
    df = nn - p0 - 1
    se = np.sqrt(rss / df / ryy); t = b / se
    return dict(b=b, se=se, t=t, p=2 * stats.t.sf(np.abs(t), df), df=df, Q=Q, ry=ry, ryy=ryy, Rr=Rr)


def fl_maxT(c, P, seed, chunk=50):
    rng = np.random.default_rng(seed)
    Q, ry, ryy, Rr, df = c["Q"], c["ry"], c["ryy"], c["Rr"], c["df"]
    ss = (Rr ** 2).sum(0); mx = np.empty(P)
    for s0 in range(0, P, chunk):
        k = min(chunk, P - s0)
        pinv = [np.argsort(rng.permutation(len(ry))) for _ in range(k)]
        RYP = np.column_stack([ry[pi] for pi in pinv])
        num = Rr.T @ RYP  # (d,k)
        QP = np.hstack([Q[pi] for pi in pinv])  # (n, p0*k)
        qq = (QP.T @ Rr) ** 2  # (p0*k, d)
        qq = qq.reshape(k, Q.shape[1], -1).sum(1).T  # (d,k)
        b = num / ryy
        rss = (ss[:, None] - qq) - b ** 2 * ryy
        t = b / np.sqrt(rss / df / ryy)
        mx[s0:s0 + k] = np.abs(t).max(0)
    return mx


Zb0 = dc.global_B0(D)
Zlen = np.column_stack([Zb0, D["canon_len_mean"]])
ZH = dc.make_Z(D, "B0H", allr, allr)
out = {"start": start, "n": n, "n_pos": n1}
fam_res = {}
tables = []
for fam, C in [("central_trim4", D["Cc"]), ("flank_m_lt4", D["Cf"])]:
    keep = np.nonzero(np.median(C, 0) >= 5)[0]
    L = np.log((C[:, keep] + 0.5) / C.sum(1, keepdims=True))
    X = (L - L.mean(0)) / L.std(0)
    freq = C[:, keep] / C.sum(1, keepdims=True)
    l2r = np.log2(freq[y == 1].mean(0) / freq[neg].mean(0))
    # marginal
    Rk = stats.rankdata(X, axis=0)
    U = Rk[y == 1].sum(0) - n1 * (n1 + 1) / 2
    auc = U / (n1 * n0)
    zz = (U - n1 * n0 / 2) / np.sqrt(n1 * n0 * (n + 1) / 12)
    pm = 2 * stats.norm.sf(np.abs(zz)); qm = bh(pm)
    rng = np.random.default_rng(20261220)
    mxm = np.empty(1000)
    for s0 in range(0, 1000, 100):
        Yp = np.column_stack([rng.permutation(y) for _ in range(100)])
        A = (Rk.T @ Yp - n1 * (n1 + 1) / 2) / (n1 * n0)
        mxm[s0:s0 + 100] = np.abs(A - 0.5).max(0)
    fwm = (1 + (mxm[None, :] >= np.abs(auc - 0.5)[:, None]).sum(1)) / 1001
    # conditional B0
    c = cond_t(X, y, Zb0)
    qc = bh(c["p"])
    mxc = fl_maxT(c, 1000, 20261221)
    fwc = (1 + (mxc[None, :] >= np.abs(c["t"])[:, None]).sum(1)) / 1001
    tcrit = stats.t.ppf(0.975, c["df"])
    # secondary conditional sets
    cl = cond_t(X, y, Zlen); ch = cond_t(X, y, ZH)
    ql = bh(cl["p"]); qh = bh(ch["p"])
    r = {"n_features_tested": int(len(keep)),
         "marginal": {"n_BH_q05": int((qm < 0.05).sum()), "n_FWER_05": int((fwm < 0.05).sum()),
                      "null_max_absAUCdev_q95": float(np.percentile(mxm, 95)), "max_absAUCdev_obs": float(np.abs(auc - 0.5).max()),
                      "n_auc_gt_0.5": int((auc > 0.5).sum())},
         "conditional_B0": {"n_BH_q05": int((qc < 0.05).sum()), "n_FWER_05": int((fwc < 0.05).sum()),
                            "null_max_abs_t_q95": float(np.percentile(mxc, 95)), "max_abs_t_obs": float(np.abs(c["t"]).max()),
                            "n_t_pos": int((c["t"] > 0).sum())},
         "conditional_B0+meanlen_BH_q05": int((ql < 0.05).sum()),
         "conditional_B0+HLA_BH_q05": int((qh < 0.05).sum()),
         "conditional_B0+HLA_max_abs_t": float(np.abs(ch["t"]).max()),
         "overlap": {"marg_BH_and_cond_BH": int(((qm < 0.05) & (qc < 0.05)).sum()),
                     "marg_BH_only": int(((qm < 0.05) & (qc >= 0.05)).sum()),
                     "cond_BH_only": int(((qm >= 0.05) & (qc < 0.05)).sum()),
                     "cond_BH_and_condHLA_BH": int(((qc < 0.05) & (qh < 0.05)).sum())},
         "spearman_margAUCdev_vs_condt": float(stats.spearmanr(auc - 0.5, c["t"]).statistic),
         "spearman_condt_B0_vs_B0HLA": float(stats.spearmanr(c["t"], ch["t"]).statistic),
         "median_ratio_abs_t_B0HLA_over_B0_among_condBH": float(np.median(np.abs(ch["t"][qc < 0.05]) / np.abs(c["t"][qc < 0.05]))) if (qc < 0.05).any() else None}
    # age confounding diagnostic among negatives
    rho_age = np.array([stats.spearmanr(X[neg, j], D["age"][neg]).statistic for j in range(X.shape[1])]) if X.shape[1] < 9000 else None
    r["spearman_corr_across_kmers_margAUCdev_vs_age_rho_negatives"] = float(stats.spearmanr(auc - 0.5, -rho_age).statistic)
    r["spearman_corr_across_kmers_condt_vs_age_rho_negatives"] = float(stats.spearmanr(c["t"], -rho_age).statistic)
    # HLA marker association among negatives (exploratory) + profile correlation
    hla_prof = {}
    for m in ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQB1*06:02(protective)"]:
        v = D["mk"][m]; sel = np.nonzero(neg & (v != -1))[0]
        Zs = dc.make_Z(D, "B0", sel, np.arange(len(sel)))
        cm = cond_t(X[sel], (v[sel] == 1).astype(float), Zs)
        hla_prof[m] = {"n": int(len(sel)), "n_BH_q05": int((bh(cm["p"]) < 0.05).sum()), "max_abs_t": float(np.abs(cm["t"]).max()),
                       "spearman_disease_condt_vs_marker_t": float(stats.spearmanr(c["t"], cm["t"]).statistic)}
        if fam == "central_trim4":
            r.setdefault("_marker_t", {})[m] = cm["t"]
    r["HLA_marker_assoc_negatives"] = hla_prof
    mt = r.pop("_marker_t", {})
    fam_res[fam] = r
    # tables
    codes = keep
    for crit, order in [("cond_abs_t", np.argsort(-np.abs(c["t"]))[:25]), ("marg_abs_aucdev", np.argsort(-np.abs(auc - 0.5))[:25])]:
        for rank, j in enumerate(order):
            row = {"family": fam, "ranked_by": crit, "rank": rank + 1, "kmer": dc.kmer_str(int(codes[j])),
                   "auc": auc[j], "log2_ratio_meanfreq_T1D_over_neg": l2r[j], "marg_p": pm[j], "marg_q": qm[j], "marg_fwer_p": fwm[j],
                   "cond_beta_sd": c["b"][j], "cond_ci_lo": c["b"][j] - tcrit * c["se"][j], "cond_ci_hi": c["b"][j] + tcrit * c["se"][j],
                   "cond_t": c["t"][j], "cond_p": c["p"][j], "cond_q": qc[j], "cond_fwer_p": fwc[j],
                   "condHLA_t": ch["t"][j], "condHLA_q": qh[j], "condLen_t": cl["t"][j],
                   "rho_age_negatives": rho_age[j]}
            for m, tv in mt.items():
                row[f"t_{m.split('(')[0]}_negatives"] = tv[j]
            tables.append(row)
    # full per-kmer table for central/flank
    with open(os.path.join(dc.RES, f"D03_perkmer_{fam}_all.tsv"), "w") as fh:
        fh.write("kmer\tauc\tlog2_ratio\tmarg_p\tmarg_q\tmarg_fwer_p\tcond_beta_sd\tcond_t\tcond_p\tcond_q\tcond_fwer_p\tcondHLA_t\tcondHLA_q\tcondLen_t\trho_age_neg\n")
        for j in range(len(keep)):
            fh.write(f"{dc.kmer_str(int(codes[j]))}\t{auc[j]:.4f}\t{l2r[j]:.4f}\t{pm[j]:.3g}\t{qm[j]:.3g}\t{fwm[j]:.4f}\t{c['b'][j]:.4f}\t"
                     f"{c['t'][j]:.3f}\t{c['p'][j]:.3g}\t{qc[j]:.3g}\t{fwc[j]:.4f}\t{ch['t'][j]:.3f}\t{qh[j]:.3g}\t{cl['t'][j]:.3f}\t{rho_age[j]:.3f}\n")
    if fam == "central_trim4":
        # split-half stability (exploratory) + permutation reference (addition)
        def split_half_corr(yy, nh, seed):
            rg = np.random.default_rng(seed); cors = []
            pos = np.nonzero(yy == 1)[0]; ng = np.nonzero(yy == 0)[0]
            for _ in range(nh):
                pp = rg.permutation(pos); nn_ = rg.permutation(ng)
                h1 = np.r_[pp[:len(pp) // 2], nn_[:len(nn_) // 2]]; h2 = np.r_[pp[len(pp) // 2:], nn_[len(nn_) // 2:]]
                t1 = cond_t(X[h1], yy[h1], dc.make_Z(D, "B0", h1, np.arange(len(h1))))["t"]
                t2 = cond_t(X[h2], yy[h2], dc.make_Z(D, "B0", h2, np.arange(len(h2))))["t"]
                cors.append(stats.spearmanr(t1, t2).statistic)
            return np.array(cors)
        obs = split_half_corr(y, 20, 20261222)
        Yn = dc.strat_perms(y, D["strata"], 40, 20261223)
        nullm = np.array([split_half_corr(Yn[:, k], 5, 20261223 + k).mean() for k in range(40)])
        fam_res[fam]["split_half"] = {"obs_mean_spearman_t": float(obs.mean()), "obs_min": float(obs.min()), "obs_max": float(obs.max()),
                                      "null_stratperm_mean": float(nullm.mean()), "null_q95": float(np.percentile(nullm, 95)),
                                      "null_max": float(nullm.max()), "n_null": 40}
out["families"] = fam_res
with open(os.path.join(dc.RES, "D03_perkmer_top_tables.tsv"), "w") as fh:
    ks = list(tables[0].keys()); allk = []
    for t in tables:
        for k in t:
            if k not in allk:
                allk.append(k)
    fh.write("\t".join(allk) + "\n")
    for t in tables:
        fh.write("\t".join((f"{t[k]:.4g}" if isinstance(t.get(k), (float, np.floating)) else str(t.get(k, ""))) for k in allk) + "\n")
out["end"] = datetime.datetime.now().isoformat(timespec="seconds"); out["seconds"] = round(time.time() - T0, 1)
with open(os.path.join(dc.RES, "D03_perkmer_results.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
