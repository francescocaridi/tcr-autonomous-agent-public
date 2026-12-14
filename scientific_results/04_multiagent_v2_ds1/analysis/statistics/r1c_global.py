"""r1c: corrected merge of r1_global.py + r1_global_B_fix.py (zero-variance 3-mers excluded), strict JSON (null not NaN),
permutation-based expectations instead of 'expected if uniform', no strict-tail p, M8 correlations only for non-constant scores.
Does not modify r1_* files; writes r1c_* outputs."""
import json, math, numpy as np
from scipy.stats import rankdata, norm, spearmanr
from sklearn.model_selection import StratifiedKFold
import r1_lib as L

R = "/workspace/results/statistics/"; CK = "/workspace/work/statistics/r1_ckpt/"


def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)): return None if not math.isfinite(float(o)) else float(o)
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o


f, X = L.load(); y = f["y"]; F = f["F3"]; K3 = f["K3"]
obs = json.load(open(R + "r1_observed.json"), parse_constant=lambda c: None)  # NaN -> None on read
seqs = open(L.C + "seq_ge3.txt").read().split("\n")
out = {}

# ---- (1) permutation null summaries (observed seed-0 AUC, tie mass, nothing-selected)
for fam in ["A", "B", "Z"]:
    d = np.load(CK + "perm_%s_0_500.npz" % fam)
    a = d["auc"]; o = obs[fam]["auc_seed0"]; B = len(a)
    out["perm_" + fam] = dict(
        B=B, obs_seed0=o, obs_nothing_selected_folds_seed0=obs[fam]["nothing_selected_folds_per_seed"][0],
        p_ge_inclusive=(1 + int((a >= o - 1e-12).sum())) / (1 + B),
        n_null_gt_obs=int((a > o + 1e-12).sum()), n_null_eq_obs=int((np.abs(a - o) <= 1e-12).sum()), n_null_lt_obs=int((a < o - 1e-12).sum()),
        null_min=float(a.min()), null_q025=float(np.percentile(a, 2.5)), null_median=float(np.median(a)), null_q975=float(np.percentile(a, 97.5)),
        null_max=float(a.max()), null_mean=float(a.mean()), null_sd=float(a.std()),
        tie_mass_null_exactly_0p5=float((a == 0.5).mean()),
        frac_null_nothing_selected_all_5_folds=float((d["nothing"] == 5).mean()),
        mean_nothing_selected_folds_null=float(d["nothing"].mean()),
        frac_null_any_selection=float((d["nsel"] > 0).mean()), max_total_selected_null=int(d["nsel"].max()))
    print(fam, out["perm_" + fam], flush=True)

# ---- (5) M8 correlations only for non-constant score vectors
oofs = {fam: np.load(CK + "oof_%s_obs.npy" % fam) for fam in ["A", "B", "Z", "A_unfilt", "B_ridge"]}
m8 = {}
for fam, arr in oofs.items():
    s0 = arr[0]; nconst = bool(np.all(s0 == s0[0]))
    m8[fam] = dict(score_constant_seed0=nconst, n_distinct_scores_seed0=int(len(np.unique(s0))),
                   spearman_vs_nunique=None if nconst else [float(v) for v in spearmanr(s0, f["nu"])],
                   spearman_vs_pubfrac=None if nconst else [float(v) for v in spearmanr(s0, f["pubfrac"])])
out["M8_correlations"] = m8

# ---- H-A global candidates (Tarone family on full data); permutation-based expectation of raw p<0.05 count
n, n1 = 320, 160
T, minp = L.ptable(n, n1)
k = np.asarray(X.sum(0)).ravel().astype(int); k1 = np.asarray(X.T @ y.astype(np.float32)).ravel().astype(int)
mstar, fam = L.tarone(minp[k]); fidx = np.where(fam)[0]
pobs = T[k[fidx], k1[fidx]]
Xf = X[:, fidx].tocsc()
perms = [np.random.default_rng(5000 + b).permutation(y) for b in range(1000)]
minp_null = []; n05_null = []
for yp in perms:
    pp = T[k[fidx], np.asarray(Xf.T @ yp.astype(np.float32)).ravel().astype(int)]
    minp_null.append(pp.min()); n05_null.append(int((pp < 0.05).sum()))
minp_null = np.array(minp_null); n05_null = np.array(n05_null)
o = np.argsort(pobs)[:25]
rows = []
for j in o:
    rows.append(dict(seq=seqs[fidx[j]], n_carriers=int(k[fidx[j]]), pos=int(k1[fidx[j]]), neg=int(k[fidx[j]] - k1[fidx[j]]), p_fisher_2sided=float(pobs[j]),
                     fwer_p_maxstat=(1 + int((minp_null <= pobs[j]).sum())) / 1001))
kk = np.where(minp <= L.Q / len(fidx))[0]; kk = kk[kk >= 3]
out["A_global"] = dict(m_star=int(mstar), family_size=int(len(fidx)), min_carriers_in_family=int(k[fidx].min()), min_carriers_to_reach_rank1_BH=int(kk.min()),
                       smallest_p=float(pobs.min()), n_p_lt_0p05_raw_observed=int((pobs < 0.05).sum()),
                       n_p_lt_0p05_under_permutation_mean=float(n05_null.mean()), n_p_lt_0p05_under_permutation_q025=float(np.percentile(n05_null, 2.5)),
                       n_p_lt_0p05_under_permutation_q975=float(np.percentile(n05_null, 97.5)),
                       n_FWER_sig_0p05_in_top25=int(sum(r["fwer_p_maxstat"] <= 0.05 for r in rows)),
                       min_p_null_median=float(np.median(minp_null)), min_p_null_q05=float(np.percentile(minp_null, 5)), top25=rows)
print("A_global", {kk_: v for kk_, v in out["A_global"].items() if kk_ != "top25"}, flush=True)

# ---- H-B global rank-sum max|z| with zero-variance 3-mers excluded (merged fix)
Rk = rankdata(F, axis=0); n0 = 160
var = np.zeros(8000)
for j in range(8000):
    _, t = np.unique(F[:, j], return_counts=True)
    var[j] = n1 * n0 / 12 * ((n + 1) - (t ** 3 - t).sum() / (n * (n - 1)))
ok = var > 0; mu = n1 * (n + 1) / 2
sd = np.sqrt(var[ok]); Rk = Rk[:, ok]; names = K3[ok]; Fo = F[:, ok]
zobs = (y @ Rk - mu) / sd
zn = [(np.random.default_rng(6000 + b).permutation(y) @ Rk - mu) / sd for b in range(1000)]
zmax = np.array([np.abs(z).max() for z in zn]); n05B = np.array([int((2 * norm.sf(np.abs(z)) < 0.05).sum()) for z in zn])
o = np.argsort(-np.abs(zobs))[:15]
rowsB = [dict(kmer=str(names[j]), z=float(zobs[j]), p_raw=float(2 * norm.sf(abs(zobs[j]))), fwer_p_maxz=(1 + int((zmax >= abs(zobs[j])).sum())) / 1001,
              median_freq_pos=float(np.median(Fo[y == 1, j])), median_freq_neg=float(np.median(Fo[y == 0, j]))) for j in o]
out["B_global"] = dict(n_features_tested=int(ok.sum()), n_zero_variance_excluded=int((~ok).sum()), max_abs_z=float(np.abs(zobs).max()),
                       null_maxz_median=float(np.median(zmax)), null_maxz_q95=float(np.percentile(zmax, 95)),
                       n_raw_p_lt_0p05_observed=int((2 * norm.sf(np.abs(zobs)) < 0.05).sum()), n_raw_p_lt_0p05_under_permutation_mean=float(n05B.mean()),
                       n_raw_p_lt_0p05_under_permutation_q025=float(np.percentile(n05B, 2.5)), n_raw_p_lt_0p05_under_permutation_q975=float(np.percentile(n05B, 97.5)),
                       top15=rowsB)
print("B_global", {kk_: v for kk_, v in out["B_global"].items() if kk_ != "top15"}, flush=True)

# ---- in-fold selection log (descriptive), 10 seeds x 5 folds
log = []; infoA = []
for seed in range(10):
    for fi, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(320), y)):
        sel, sg, info = L.fitA(X, y, tr)
        sb, sgb, med, ib = L.fitB(F, y, tr)
        if len(sel) or len(sb):
            log.append(dict(seed=seed, fold=fi, A=[(seqs[s], float(g)) for s, g in zip(sel, sg)], B=[(str(K3[s]), float(g)) for s, g in zip(sb, sgb)]))
        if seed == 0: infoA.append(info)
out["A_fold_info_seed0"] = infoA
out["infold_selection_log"] = log
print("log", log, flush=True)

json.dump(clean(out), open(R + "r1c_global_and_null.json", "w"), indent=1, allow_nan=False)
# strict re-write of the observed summary
json.dump(clean(obs), open(R + "r1c_observed_strict.json", "w"), indent=1, allow_nan=False)
print("written")
