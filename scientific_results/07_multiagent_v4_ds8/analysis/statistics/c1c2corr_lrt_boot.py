"""D11 correction S1: parametric-bootstrap calibration of the frozen c1x block LRTs (V4 DS8).

Frozen rule (c1x_plan_FROZEN.md section 7): "Association beyond covariates: block LRT H12 Bonferroni p < 0.05";
Bonferroni over the 5 COV-base blocks (LEN, AA, V, J, H12). This script does NOT change the rule; it replaces the
asymptotic chi-square reference distribution by a parametric bootstrap one.

Design (fixed before any bootstrap output was seen):
- Null model: label ~ COV (exactly the c1x_assoc.py COV design: age RCS with full-sample knots, sexF, sexNA,
  log10 rows, log10 templates, batch, 21 HLA columns). Fitted probabilities p0 from cm.logit_mle (unchanged).
- y*_b ~ Bernoulli(p0), per-replicate RNG seeded by (SEED_BOOT, b) so chunking does not change results.
- For each y*_b: refit null and each of the 5 alternative models (COV + block) with cm.logit_mle (identical
  procedure: tiny ridge 1e-8, Newton, maxit 200, tol 1e-9, internal standardisation); LR*_bk = 2(ll1 - ll0).
- p_boot = (1 + #{LR*_bk >= LR_obs_k}) / (B + 1); Bonferroni x5; frozen rule applied to Bonferroni p_boot(H12).
- Optional sensitivity (mode covx): the same for the COVX base (approximate; Newton non-convergence in c1x).
B rule (fixed after timing only, before the first run started at 2026-12-05T16:38:32 local; no bootstrap p-value
had been computed):
  timing 0.17-0.64 s/rep (COV), 1.39 s/rep (COVX). COV: B=1000. If the 95% Clopper-Pearson Monte Carlo interval of
  the Bonferroni-adjusted H12 p_boot straddles 0.05, extend COV to B=2000 (same per-replicate seeds) and report
  B=2000 as final. COVX (sensitivity only): B=300 if compute allows.
Diagnostics: Newton convergence flags; "new extreme fit" = alternative fit has more observations with fitted
probability < 1e-6 or > 1 - 1e-6 than the null fit on the same y* (quasi-separation induced by the block).

Usage:
  python c1c2corr_lrt_boot.py time                 -> times 3 replicates (COV) + 1 replicate (COVX); no p-values
  python c1c2corr_lrt_boot.py run  <base> <B> <maxsec>  -> resumable bootstrap until B done or maxsec elapsed
  python c1c2corr_lrt_boot.py summarise            -> writes results/statistics/c1c2corr_lrt_boot.json/.tsv
Logs are opened in APPEND mode (work/statistics/c1c2corr_lrt_boot.log); inherited files are never written.
"""
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json  # noqa: E402
import resource  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402
from scipy.special import expit  # noqa: E402

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402  (definitions only; no side effects on import)

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CDIR = os.path.join(WORK, "c1c2corr_cache")
os.makedirs(CDIR, exist_ok=True)
SEED_BOOT = 20261205 + 11000  # D11
BLOCK_NAMES = ["LEN", "AA", "V", "J", "H12"]
EXPECTED = {  # c1x_assoc.log lines 10-19 (LR, df)
    "COV": {"LEN": (13.58, 10), "AA": (35.07, 19), "V": (40.31, 26), "J": (6.80, 13), "H12": (107.71, 68)},
    "COVX": {"LEN": (17.19, 10), "AA": (38.76, 19), "V": (44.60, 26), "J": (13.08, 13), "H12": (113.50, 68)},
}
LOG = open(os.path.join(WORK, "c1c2corr_lrt_boot.log"), "a")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def std_design(X):
    """Exactly the column handling/standardisation inside cm.logit_mle (to evaluate fitted probabilities)."""
    keep = [0] + [k for k in range(1, X.shape[1]) if np.ptp(X[:, k]) > 0]
    X = X[:, keep]
    mu_, sd_ = X[:, 1:].mean(0), X[:, 1:].std(0)
    return np.column_stack([X[:, 0], (X[:, 1:] - mu_) / sd_])


def n_extreme(Xs, beta, eps=1e-6):
    pr = expit(Xs @ beta)
    return int(((pr < eps) | (pr > 1 - eps)).sum())


# ---------------- designs: exact replica of c1x_assoc.py lines 61-70 and 204-213 ----------------
D = cm.load_all()
N, y, age = D["N"], D["y"].astype(float), D["age"]
kn = cm.age_knots(age)
COVM = np.column_stack([cm.rcs_basis(age, kn),
                        np.column_stack([D["sexF"], D["sexNA"], D["log_nrows"], D["log_templates"], D["batch"]]),
                        D["HLA"]])
COVXM = np.column_stack([COVM, D["HLA_alleles"]] + [v for v in D["covx_extra_raw"].values()])


def drop1(M):
    return M[:, :-1]


BLOCKS = {"LEN": drop1(D["LEN"]["clr"]), "AA": drop1(D["AA"]["clr"]), "V": drop1(D["VF"]["clr"]),
          "J": drop1(D["J"]["clr"])}
BLOCKS["H12"] = np.column_stack([BLOCKS[b] for b in ["LEN", "AA", "V", "J"]])
BASES = {"COV": COVM, "COVX": COVXM}


def setup(base):
    X0 = np.column_stack([np.ones(N), BASES[base]])
    X1 = {b: np.column_stack([X0, BLOCKS[b]]) for b in BLOCK_NAMES}
    return X0, X1


def observed(base):
    X0, X1 = setup(base)
    ll0, beta0, c0, r0 = cm.logit_mle(X0, y)
    Xs0 = std_design(X0)
    p0 = expit(Xs0 @ beta0)
    pc = np.clip(p0, 1e-12, 1 - 1e-12)
    ll_chk = float(np.sum(y * np.log(pc) + (1 - y) * np.log(1 - pc)))
    assert abs(ll_chk - ll0) < 1e-6, (ll_chk, ll0)
    obs = {}
    for b in BLOCK_NAMES:
        ll1, beta1, c1, r1 = cm.logit_mle(X1[b], y)
        obs[b] = dict(LR=2 * (ll1 - ll0), df=int(r1 - r0), converged=bool(c0 and c1),
                      n_extreme_null=n_extreme(Xs0, beta0), n_extreme_alt=n_extreme(std_design(X1[b]), beta1))
        eLR, edf = EXPECTED[base][b]
        assert abs(obs[b]["LR"] - eLR) < 0.01 and obs[b]["df"] == edf, (base, b, obs[b], eLR, edf)
    return X0, X1, p0, obs


def one_rep(bidx, X0, X1, Xs0, Xs1, p0):
    rng = np.random.default_rng([SEED_BOOT, bidx])
    ys = (rng.random(N) < p0).astype(float)
    ll0, beta0, c0, _ = cm.logit_mle(X0, ys)
    e0 = n_extreme(Xs0, beta0)
    LR, cv1, e1 = np.zeros(5), np.zeros(5, bool), np.zeros(5, int)
    for k, b in enumerate(BLOCK_NAMES):
        ll1, beta1, c1, _ = cm.logit_mle(X1[b], ys)
        LR[k] = 2 * (ll1 - ll0)
        cv1[k] = c1
        e1[k] = n_extreme(Xs1[b], beta1)
    return LR, bool(c0), cv1, e0, e1, int(ys.sum())


def state_path(base):
    return os.path.join(CDIR, f"lrt_boot_state_{base}.npz")


def load_state(base, B):
    fp = state_path(base)
    if os.path.exists(fp):
        z = np.load(fp)
        S = {k: z[k] for k in z.files}
        if len(S["done"]) < B:  # extend arrays if a larger B is requested later
            ext = B - len(S["done"])
            for k in S:
                pad = np.zeros((ext,) + S[k].shape[1:], S[k].dtype)
                S[k] = np.concatenate([S[k], pad])
        return S
    return dict(done=np.zeros(B, bool), LR=np.zeros((B, 5)), conv0=np.zeros(B, bool), conv1=np.zeros((B, 5), bool),
                ext0=np.zeros(B, int), ext1=np.zeros((B, 5), int), npos=np.zeros(B, int), sec=np.zeros(B))


def save_state(base, S):
    fp = state_path(base)
    tmp = fp[:-4] + "_tmp.npz"
    np.savez(tmp, **S)
    os.replace(tmp, fp)


mode = sys.argv[1]
p(f"\n===== c1c2corr_lrt_boot.py {' '.join(sys.argv[1:])} | start {time.strftime('%Y-%m-%dT%H:%M:%S')} "
  f"| SEED_BOOT={SEED_BOOT} =====")

if mode == "time":
    for base, nrep in (("COV", 3), ("COVX", 1)):
        X0, X1, p0, obs = observed(base)
        p(f"[{base}] observed LRs reproduce c1x_assoc.log: " +
          ", ".join(f"{b} LR={obs[b]['LR']:.2f} df={obs[b]['df']} conv={obs[b]['converged']}" for b in BLOCK_NAMES))
        Xs0, Xs1 = std_design(X0), {b: std_design(X1[b]) for b in BLOCK_NAMES}
        for i in range(nrep):
            t = time.perf_counter()
            LR, c0, cv1, e0, e1, npos = one_rep(10_000_000 + i, X0, X1, Xs0, Xs1, p0)  # timing-only seeds
            p(f"[{base}] timing replicate {i}: {time.perf_counter()-t:.2f}s (conv0={c0}, conv1={cv1.tolist()}, "
              f"npos={npos}); LR values not used")
    p(f"time mode done {time.perf_counter()-T0:.1f}s, maxrss {rss():.0f} MB")

elif mode == "run":
    base, B, maxsec = sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
    X0, X1, p0, obs = observed(base)
    Xs0, Xs1 = std_design(X0), {b: std_design(X1[b]) for b in BLOCK_NAMES}
    S = load_state(base, B)
    todo = np.flatnonzero(~S["done"][:B])
    p(f"[{base}] B target {B}; already done {int(S['done'][:B].sum())}; to do {len(todo)}; budget {maxsec:.0f}s")
    t_start = time.perf_counter()
    n_new = 0
    for bidx in todo:
        if time.perf_counter() - t_start > maxsec:
            break
        t = time.perf_counter()
        LR, c0, cv1, e0, e1, npos = one_rep(int(bidx), X0, X1, Xs0, Xs1, p0)
        S["LR"][bidx], S["conv0"][bidx], S["conv1"][bidx] = LR, c0, cv1
        S["ext0"][bidx], S["ext1"][bidx], S["npos"][bidx] = e0, e1, npos
        S["sec"][bidx] = time.perf_counter() - t
        S["done"][bidx] = True
        n_new += 1
        if n_new % 50 == 0:
            save_state(base, S)
            p(f"   [{base}] checkpoint: {int(S['done'][:B].sum())}/{B} done; {time.perf_counter()-t_start:.0f}s")
    save_state(base, S)
    p(f"[{base}] run end: {n_new} new; {int(S['done'][:B].sum())}/{B} done; "
      f"{time.perf_counter()-t_start:.0f}s; maxrss {rss():.0f} MB")

elif mode == "summarise":
    out = dict(script="work/statistics/c1c2corr_lrt_boot.py", seed_boot=SEED_BOOT,
               seed_scheme="np.random.default_rng([SEED_BOOT, b]) per replicate b",
               fitting="c1x_common.logit_mle unchanged (ridge 1e-8, Newton, maxit 200, tol 1e-9)",
               null_model="label ~ COV (c1x_assoc.py COV design), fitted probabilities p0",
               frozen_rule="H3 association beyond COV: H12 block LRT Bonferroni(5 COV-base blocks) p < 0.05",
               bases={})
    rows = []
    for base in ("COV", "COVX"):
        if not os.path.exists(state_path(base)):
            continue
        X0, X1, p0, obs = observed(base)
        z = np.load(state_path(base))
        dn = z["done"]
        Bd = int(dn.sum())
        LRb, conv0, conv1, ext0, ext1 = z["LR"][dn], z["conv0"][dn], z["conv1"][dn], z["ext0"][dn], z["ext1"][dn]
        # bootstrap-calibrated per-replicate p (for the single-step minP family adjustment; secondary)
        pstar = np.zeros_like(LRb)
        for k in range(5):
            srt = np.sort(LRb[:, k])
            pstar[:, k] = (1 + (Bd - np.searchsorted(srt, LRb[:, k], side="left"))) / (Bd + 1)
        minp = pstar.min(1)
        res = dict(B=Bd, p0_summary=dict(mean=float(p0.mean()), n_lt_1e6=int((p0 < 1e-6).sum()),
                                         n_gt_1m1e6=int((p0 > 1 - 1e-6).sum())),
                   mean_npos_star=float(z["npos"][dn].mean()), sec_per_rep=float(z["sec"][dn].mean()),
                   null_converged_rate=float(conv0.mean()), blocks={})
        for k, b in enumerate(BLOCK_NAMES):
            L = LRb[:, k]
            df = obs[b]["df"]
            LRo = obs[b]["LR"]
            nexc = int((L >= LRo).sum())
            pb = (1 + nexc) / (Bd + 1)
            lo_cp = stats.beta.ppf(0.025, nexc, Bd - nexc + 1) if nexc > 0 else 0.0
            hi_cp = stats.beta.ppf(0.975, nexc + 1, Bd - nexc)
            kappa = float(L.mean() / df)
            var_ratio = float(L.var(ddof=1) / (2 * df))
            a_sc = float(L.var(ddof=1) / (2 * L.mean()))
            nu = float(2 * L.mean() ** 2 / L.var(ddof=1))
            qs = [0.5, 0.9, 0.95, 0.99]
            new_ext = ext1[:, k] > ext0
            ok = conv0 & conv1[:, k] & ~new_ext
            nexc_ok = int((L[ok] >= LRo).sum())
            p_asym = float(stats.chi2.sf(LRo, df))
            r = dict(
                LR_obs=LRo, df=df, p_asym=p_asym, p_asym_bonf5=min(1.0, 5 * p_asym),
                n_exceed=nexc, p_boot=pb, p_boot_bonf5=min(1.0, 5 * pb),
                exceed_prop_CP95=[float(lo_cp), float(hi_cp)],
                p_boot_bonf5_MC95=[min(1.0, 5 * float(lo_cp)), min(1.0, 5 * float(hi_cp))],
                mean_LRstar=float(L.mean()), mean_LRstar_over_df=kappa,
                mean_LRstar_over_df_SE=float(L.std(ddof=1) / np.sqrt(Bd) / df),
                var_LRstar_over_2df=var_ratio,
                quantiles_LRstar={str(q): float(np.quantile(L, q)) for q in qs},
                quantiles_chi2={str(q): float(stats.chi2.ppf(q, df)) for q in qs},
                quantile_ratio={str(q): float(np.quantile(L, q) / stats.chi2.ppf(q, df)) for q in qs},
                asym_test_size_at_0p05=float((stats.chi2.sf(L, df) < 0.05).mean()),
                asym_test_size_at_0p01=float((stats.chi2.sf(L, df) < 0.01).mean()),
                p_scaled_chi2_mean=float(stats.chi2.sf(LRo / kappa, df)),
                p_scaled_chi2_mean_bonf5=min(1.0, 5 * float(stats.chi2.sf(LRo / kappa, df))),
                p_two_moment=float(stats.chi2.sf(LRo / a_sc, nu)), two_moment_a=a_sc, two_moment_nu=nu,
                p_two_moment_bonf5=min(1.0, 5 * float(stats.chi2.sf(LRo / a_sc, nu))),
                alt_converged_rate=float(conv1[:, k].mean()),
                both_converged_rate=float((conv0 & conv1[:, k]).mean()),
                new_extreme_fit_rate=float(new_ext.mean()), negative_LR_count=int((L < 0).sum()),
                p_boot_clean_only=(1 + nexc_ok) / (int(ok.sum()) + 1), n_clean=int(ok.sum()),
                p_minP_family_adjusted=float((1 + int((minp <= pb).sum())) / (Bd + 1)),
                observed_fit_converged=obs[b]["converged"],
                observed_n_extreme_null_alt=[obs[b]["n_extreme_null"], obs[b]["n_extreme_alt"]],
            )
            res["blocks"][b] = r
            rows.append(dict(base=base, block=b, **{kk: vv for kk, vv in r.items() if not isinstance(vv, (dict, list))}))
        h = res["blocks"]["H12"]
        res["frozen_rule_readout"] = dict(
            role=("FROZEN decision rule (COV base, Bonferroni over 5 COV-base blocks)" if base == "COV" else
                  "S6 sensitivity only (COVX base; rule applied for information; Newton fits not converged, approximate)"),
            asymptotic=("SUPPORTED (association)" if h["p_asym_bonf5"] < 0.05 else "not supported"),
            bootstrap_calibrated=("SUPPORTED (association)" if h["p_boot_bonf5"] < 0.05 else "not supported"),
            p_boot_bonf5=h["p_boot_bonf5"], MC95=h["p_boot_bonf5_MC95"],
            robust_to_MC_error=bool(h["p_boot_bonf5_MC95"][1] < 0.05 or h["p_boot_bonf5_MC95"][0] >= 0.05))
        out["bases"][base] = res
        p(f"\n[{base}] B={Bd}; null converged {res['null_converged_rate']:.3f}; mean y*+ {res['mean_npos_star']:.1f}; "
          f"{res['sec_per_rep']:.2f}s/rep")
        for b in BLOCK_NAMES:
            r = res["blocks"][b]
            p(f"  {b:4s} df={r['df']:2d} LR={r['LR_obs']:7.2f} p_asym={r['p_asym']:.3g} (bonf {r['p_asym_bonf5']:.3g}) | "
              f"p_boot={r['p_boot']:.4g} [{r['n_exceed']}/{Bd}] bonf={r['p_boot_bonf5']:.3g} MC95 "
              f"[{r['p_boot_bonf5_MC95'][0]:.3g}, {r['p_boot_bonf5_MC95'][1]:.3g}] | mean LR*/df={r['mean_LRstar_over_df']:.3f}"
              f" (SE {r['mean_LRstar_over_df_SE']:.3f}) var/2df={r['var_LRstar_over_2df']:.2f} | q95 ratio "
              f"{r['quantile_ratio']['0.95']:.3f} q99 ratio {r['quantile_ratio']['0.99']:.3f} | asym size@.05 "
              f"{r['asym_test_size_at_0p05']:.3f} @.01 {r['asym_test_size_at_0p01']:.3f} | scaled-chi2 p "
              f"{r['p_scaled_chi2_mean']:.3g} (bonf {r['p_scaled_chi2_mean_bonf5']:.3g}) two-moment p {r['p_two_moment']:.3g}"
              f" | conv alt {r['alt_converged_rate']:.3f} both {r['both_converged_rate']:.3f} new-extreme "
              f"{r['new_extreme_fit_rate']:.3f} negLR {r['negative_LR_count']} | p_boot clean-only "
              f"{r['p_boot_clean_only']:.4g} (n={r['n_clean']}) | minP-adj {r['p_minP_family_adjusted']:.4g}")
        p(f"  frozen rule readout: {json.dumps(res['frozen_rule_readout'])}")
    out["runtime_summarise_s"] = time.perf_counter() - T0
    with open(os.path.join(RES, "c1c2corr_lrt_boot.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    ks = list(rows[0].keys())
    with open(os.path.join(RES, "c1c2corr_lrt_boot.tsv"), "w") as fh:
        fh.write("\t".join(ks) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in ks) + "\n")
    p(f"summarise done {time.perf_counter()-T0:.1f}s; wrote results/statistics/c1c2corr_lrt_boot.json/.tsv")
else:
    raise SystemExit(f"unknown mode {mode}")
LOG.close()
