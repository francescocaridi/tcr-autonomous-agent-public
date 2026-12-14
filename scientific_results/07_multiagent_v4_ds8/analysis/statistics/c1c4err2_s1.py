"""D16 reporting check S1 (D20): replicate-level common shocks in the cycle-3 H1-C conditional null.

READ-ONLY use of /workspace/work/statistics/c3r_cache/ (nothing is written there). c3r_screen.py / c3r_build.py are
NOT re-run. Steps:
 1. Rebuild the H1-C covariate matrix Z exactly as c3r_screen.py lines 43-90; compare with stored Z.
 2. Refit the null model (c3s_common.fit_null == c3r_screen.fit_null); compare with stored null_beta and p_null.
 3. Regenerate Y* exactly as c3r_screen.py line 153-154 (default_rng(SEED+3300).random((N, 500)) < p_hat).
 4. Verification pass: recompute ONLY the H1-C block accumulators over all 2,332,205 families (same float32
    arithmetic as the screen; single BLAS thread) and compare with the stored acc_C_* arrays for all 501 rows.
    The same pass accumulates the per-replicate sum of z over FAM_CONV (mean z = common shift; not stored before).
 5. Tabulate stored per-replicate H1-C up-counts (t = 3.719, FAM_CONV, the frozen primary) against shock summaries
    computed from Y* alone: number of y* = 1 draws among repertoires with p_hat < 0.05 (and < 0.01), the replicate
    Pearson residual norm, and the FAM_CONV-burden-weighted projected residual.
Reporting only: it cannot change the frozen H1-C category. study_group_description is not read.
Outputs: /workspace/results/statistics/c1c4err2_s1.json; log /workspace/work/statistics/c1c4err2_s1.log.
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import csv  # noqa: E402
import json  # noqa: E402
import resource  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE = os.path.join(WORK, "c3r_cache")
sys.path.insert(0, WORK)
import c1x_common as cc  # noqa: E402
from c3s_common import fit_null, project  # noqa: E402

SEED = 20261205
B_MAIN = 500
THR = np.array([3.090, 3.719, 4.265])
CHUNK = 20000
VERIFY = "--noverify" not in sys.argv
LOGF = open(os.path.join(WORK, "c1c4err2_s1.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGF.write(s + "\n")
    LOGF.flush()


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


# ---------------- 1. Z exactly as c3r_screen.py ----------------
with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    meta = list(csv.DictReader(fh))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
rep = np.load(os.path.join(CACHE, "c3r_rep_full.npz"))
ids = [m["repertoire_id"] for m in meta]
assert ids == [s["repertoire_id"] for s in summ] == list(rep["rep_ids"])
N = len(ids)
y = np.array([m["label_positive"] == "True" for m in meta]).astype(float)
age = np.array([float(m["age"]) for m in meta])
sex = np.array([m["sex"] for m in meta])
col = lambda k: np.array([float(s[k]) for s in summ])  # noqa: E731
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
hla = [{L: cc.parse_hla(m[L]) for L in LOCI} for m in meta]
allempty = np.array([all(h[L] is None for L in LOCI) for h in hla]).astype(float)
cols, names = [np.ones(N)], ["intercept"]
A = cc.rcs_basis(age, cc.age_knots(age))
for q in range(A.shape[1]):
    cols.append(A[:, q])
    names.append(f"age_rcs{q}")
extra = dict(sex_F=(sex == "F").astype(float), sex_missing=(sex == "").astype(float),
             log10_n_rows=np.log10(col("n_rows")), log10_total_templates=np.log10(col("total_templates")),
             frac_templates_eq1=col("frac_templates_eq1"), log10_max_templates=np.log10(col("max_templates")),
             batch=(col("frac_nonproductive_like") > 0.01).astype(float),
             log10_n_rare=np.log10(rep["n_rare"].astype(float)))
for k, v in extra.items():
    cols.append(v)
    names.append(k)
for nm, fn in cc.HLA_MARKERS.items():
    stt = [fn(h) for h in hla]
    cols.append(np.array([s is True for s in stt], float))
    names.append("HLA_" + nm)
    cols.append(np.array([s is None for s in stt], float) * (1 - allempty))
    names.append("HLAundet_" + nm)
cols.append(allempty)
names.append("HLA_all_empty")
Zraw = np.column_stack(cols)
keep, seen = [], set()
for q in range(Zraw.shape[1]):
    key = Zraw[:, q].tobytes()
    if (q == 0 or np.ptp(Zraw[:, q]) > 0) and key not in seen:
        keep.append(q)
        seen.add(key)
Zraw = Zraw[:, keep]
names = [names[q] for q in keep]
Z = Zraw.copy()
Z[:, 1:] = (Z[:, 1:] - Z[:, 1:].mean(0)) / Z[:, 1:].std(0)

S = np.load(os.path.join(CACHE, "c3r_screen_final.npz"))
metaj = json.load(open(os.path.join(CACHE, "c3r_screen_meta.json")))
CHK = {}
CHK["Z_equal_stored"] = bool(np.array_equal(Z, S["Z"]))
CHK["names_equal_stored"] = names == metaj["names"]
CHK["y_equal_stored"] = bool(np.array_equal(y, S["y"]))

# ---------------- 2. null fit ----------------
FIT = fit_null(Z, y, np.ones(N, bool))
CHK["null_beta_maxabsdiff"] = float(np.max(np.abs(FIT["beta"] - np.array(metaj["null_beta"]))))
CHK["p_null_maxabsdiff"] = float(np.max(np.abs(FIT["p"] - S["p_null"])))
CHK["null_conv"] = bool(FIT["conv"])
p(f"checks: {CHK}")
assert CHK["Z_equal_stored"] and CHK["y_equal_stored"] and CHK["p_null_maxabsdiff"] < 1e-12
phat = FIT["p"]

# ---------------- 3. Y* regeneration ----------------
rngC = np.random.default_rng(SEED + 3300)
Ystar = (rngC.random((N, B_MAIN)) < phat[:, None]).astype(float)
Rc = project(Z, FIT, np.column_stack([y - phat, Ystar - phat[:, None]]))  # (N, 501): col 0 observed
p(f"Y* regenerated: shape {Ystar.shape}; mean positives per replicate {Ystar.sum(0).mean():.1f} "
  f"(SD {Ystar.sum(0).std(ddof=1):.1f}); observed 298")

# ---------------- 4. verification pass (C block only) ----------------
burden = np.load(os.path.join(CACHE, "c3r_burden_conv.npy")).astype(float)
assert burden.shape == (N,)
ver = {}
if VERIFY:
    R = np.ascontiguousarray(np.column_stack([np.ones(N), Rc, FIT["w"], FIT["w"][:, None] * Z]).astype(np.float32))
    jU, jW, jWZ = (1, 1 + Rc.shape[1]), 1 + Rc.shape[1], (2 + Rc.shape[1], 2 + Rc.shape[1] + Z.shape[1])
    fam = np.load(os.path.join(CACHE, "c3r_fam_full.npz"))
    occ = fam["occ"].astype(np.int64)
    convf = fam["conv"]
    idx = fam["idx"]
    del fam
    starts = np.zeros(len(occ) + 1, np.int64)
    np.cumsum(occ, out=starts[1:])
    MF = len(occ)
    NCH = (MF + CHUNK - 1) // CHUNK
    acc = {}
    for sub in ("conv", "lonly"):
        acc[f"{sub}_cnt"] = np.zeros((B_MAIN + 1, 3, 2), np.int64)
        acc[f"{sub}_max"] = np.full(B_MAIN + 1, -np.inf)
        acc[f"{sub}_min"] = np.full(B_MAIN + 1, np.inf)
        acc[f"{sub}_ss"] = np.zeros(B_MAIN + 1)
        acc[f"{sub}_sum"] = np.zeros(B_MAIN + 1)
        acc[f"{sub}_n"] = 0
    zC0 = np.empty(MF, np.float32)
    p(f"verification pass: {MF} families, {NCH} chunks; maxRSS {rss():.0f} MB")
    for c in range(NCH):
        f0, f1 = c * CHUNK, min(MF, (c + 1) * CHUNK)
        nf = f1 - f0
        Xd = np.zeros((nf, N), np.float32)
        Xd[np.repeat(np.arange(nf), occ[f0:f1]), idx[starts[f0]:starts[f1]].astype(np.int64)] = 1.0
        P = Xd @ R
        del Xd
        assert np.allclose(P[:, 0].astype(np.float64), occ[f0:f1])
        U = P[:, jU[0]:jU[1]]
        a_ = P[:, jWZ[0]:jWZ[1]].astype(np.float64)
        V = P[:, jW].astype(np.float64) - np.einsum("ij,jk,ik->i", a_, FIT["Q"], a_)
        sV = np.where(V > 1e-8, 1.0 / np.sqrt(np.maximum(V, 1e-12)), 0.0).astype(np.float32)
        zC = U * sV[:, None]
        zC0[f0:f1] = zC[:, 0]
        cm = convf[f0:f1]
        for sub, msk in (("conv", cm), ("lonly", ~cm)):
            if not msk.any():
                continue
            zz = zC[msk]
            for t, th in enumerate(THR):
                acc[f"{sub}_cnt"][:, t, 0] += (zz >= th).sum(0)
                acc[f"{sub}_cnt"][:, t, 1] += (zz <= -th).sum(0)
            acc[f"{sub}_max"] = np.maximum(acc[f"{sub}_max"], zz.max(0))
            acc[f"{sub}_min"] = np.minimum(acc[f"{sub}_min"], zz.min(0))
            z64 = zz.astype(np.float64)
            acc[f"{sub}_ss"] += (z64 ** 2).sum(0)
            acc[f"{sub}_sum"] += z64.sum(0)
            acc[f"{sub}_n"] += int(msk.sum())
        del P, zC
        if c % 20 == 0 or c == NCH - 1:
            p(f"  chunk {c+1}/{NCH} elapsed {time.perf_counter()-T0:.0f}s maxRSS {rss():.0f} MB")
    for sub in ("conv", "lonly"):
        st = S[f"acc_C_{sub}_cnt"]
        mine = acc[f"{sub}_cnt"]
        diff = np.abs(mine - st)
        ver[sub] = dict(cnt_rows_identical=int(np.all(diff == 0, axis=(1, 2)).sum()), cnt_rows=int(st.shape[0]),
                        cnt_max_absdiff=int(diff.max()),
                        cnt_max_absdiff_primary_up=int(diff[:, 1, 0].max()),
                        max_maxabsdiff=float(np.max(np.abs(acc[f"{sub}_max"] - S[f"acc_C_{sub}_max"]))),
                        min_maxabsdiff=float(np.max(np.abs(acc[f"{sub}_min"] - S[f"acc_C_{sub}_min"]))),
                        ss_maxreldiff=float(np.max(np.abs(acc[f"{sub}_ss"] / S[f"acc_C_{sub}_ss"] - 1))))
    ver["zC_observed_maxabsdiff_vs_stored"] = float(np.max(np.abs(zC0 - S["z_C"])))
    p(f"VERIFICATION vs stored accumulators: {ver}")
    mean_z_conv = acc["conv_sum"] / acc["conv_n"]
    ss_conv_mine = acc["conv_ss"]
else:
    mean_z_conv = None

# ---------------- 5. tabulation ----------------
cnt = S["acc_C_conv_cnt"]  # stored, (501, 3, 2)
up = cnt[1:, 1, 0].astype(float)  # frozen primary: up-count t = 3.719, FAM_CONV
dn = cnt[1:, 1, 1].astype(float)
up309 = cnt[1:, 0, 0].astype(float)
mz2 = S["acc_C_conv_ss"][1:] / int(metaj["n_conv"])
cntM = S["acc_M_conv_cnt"]
upM, dnM = cntM[1:, 1, 0].astype(float), cntM[1:, 1, 1].astype(float)
low05, low01 = phat < 0.05, phat < 0.01
n05 = Ystar[low05].sum(0)
n01 = Ystar[low01].sum(0)
pearson = (((Ystar - phat[:, None]) ** 2) / FIT["w"][:, None]).sum(0)
pear_low = (((Ystar[low05] - phat[low05, None]) ** 2) / FIT["w"][low05, None]).sum(0)
rproj = Rc[:, 1:]
sbur = burden @ rproj  # burden-weighted projected residual (common direction of all family scores)
npos = Ystar.sum(0)
T = dict(n_low05=int(low05.sum()), n_low01=int(low01.sum()), expected_y1_low05=float(phat[low05].sum()),
         expected_y1_low01=float(phat[low01].sum()), observed_y1_low05=int(y[low05].sum()),
         observed_y1_low01=int(y[low01].sum()),
         n05_dist={str(int(k)): int((n05 == k).sum()) for k in np.unique(n05)},
         up_mean=float(up.mean()), up_sd=float(up.std(ddof=1)), upM_mean=float(upM.mean()),
         upM_sd=float(upM.std(ddof=1)))
p(f"\nrepertoires p_hat < 0.05: {T['n_low05']} (expected y*=1 per replicate {T['expected_y1_low05']:.2f}; observed y=1 "
  f"{T['observed_y1_low05']}); p_hat < 0.01: {T['n_low01']} (expected {T['expected_y1_low01']:.2f}; observed "
  f"{T['observed_y1_low01']})")
p(f"distribution of n05 (y*=1 among p_hat<0.05) over 500 replicates: {T['n05_dist']}")
p(f"H1-C up-count (t=3.719, FAM_CONV) over replicates: mean {T['up_mean']:.1f} SD {T['up_sd']:.1f}; H1-M permutation "
  f"null mean {T['upM_mean']:.1f} SD {T['upM_sd']:.1f}")


def assoc(xv, yv):
    rs, ps = stats.spearmanr(xv, yv)
    r, pp = stats.pearsonr(xv, yv)
    sl = np.polyfit(xv, yv, 1)[0]
    zf = np.arctanh(rs)
    se = 1.06 / np.sqrt(len(xv) - 3)
    return dict(spearman=float(rs), spearman_ci=[float(np.tanh(zf - 1.96 * se)), float(np.tanh(zf + 1.96 * se))],
                spearman_p=float(ps), pearson=float(r), R2=float(r ** 2), slope=float(sl))


SUMM = {"n_y1_low05": n05, "n_y1_low01": n01, "pearson_norm_all": pearson, "pearson_norm_low05": pear_low,
        "burden_weighted_proj_resid": sbur, "n_positives": npos}
if mean_z_conv is not None:
    SUMM["mean_z_FAMCONV"] = mean_z_conv[1:]
ASSOC = {}
for k, v in SUMM.items():
    ASSOC[k] = {"up_3.719": assoc(v, up), "dn_3.719": assoc(v, dn), "up_3.09": assoc(v, up309), "mean_z2": assoc(v, mz2)}
    a = ASSOC[k]["up_3.719"]
    p(f"  {k:28s} vs up-count(3.719): Spearman {a['spearman']:+.3f} [{a['spearman_ci'][0]:+.3f}, "
      f"{a['spearman_ci'][1]:+.3f}] p={a['spearman_p']:.2g}; Pearson R2 {a['R2']:.3f}; slope {a['slope']:+.2f}; "
      f"vs dn-count Spearman {ASSOC[k]['dn_3.719']['spearman']:+.3f}; vs mean z^2 {ASSOC[k]['mean_z2']['spearman']:+.3f}")
# table by n05 category
cats = [(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 99)]
TAB = []
for lo, hi in cats:
    m = (n05 >= lo) & (n05 <= hi)
    if m.sum() == 0:
        continue
    TAB.append(dict(n05=f"{lo}" if lo == hi else f">={lo}", n_rep=int(m.sum()), up_mean=float(up[m].mean()),
                    up_sd=float(up[m].std(ddof=1)) if m.sum() > 1 else float("nan"),
                    up_median=float(np.median(up[m])), dn_mean=float(dn[m].mean()),
                    mean_z2=float(mz2[m].mean()),
                    mean_z=float(mean_z_conv[1:][m].mean()) if mean_z_conv is not None else None))
p("\nTABLE stored H1-C up-count (t=3.719, FAM_CONV) by n05 = #y*=1 among p_hat<0.05:")
for r in TAB:
    p(f"  n05 {r['n05']:>4s}: replicates {r['n_rep']:3d} | up mean {r['up_mean']:6.1f} SD {r['up_sd']:5.1f} median "
      f"{r['up_median']:6.1f} | dn mean {r['dn_mean']:5.1f} | mean z^2 {r['mean_z2']:.4f}"
      + (f" | mean z {r['mean_z']:+.4f}" if r["mean_z"] is not None else ""))
# up/dn correlations (common-shift signature) and residual width after removing the common shift
UD = dict(C_up_dn_spearman=float(stats.spearmanr(up, dn)[0]), M_up_dn_spearman=float(stats.spearmanr(upM, dnM)[0]))
p(f"\nup vs dn count Spearman: H1-C bootstrap {UD['C_up_dn_spearman']:+.3f}; H1-M permutation {UD['M_up_dn_spearman']:+.3f}")
RESID = {}
for k in ["n_y1_low05", "burden_weighted_proj_resid"] + (["mean_z_FAMCONV"] if mean_z_conv is not None else []):
    xv = SUMM[k]
    X = np.column_stack([np.ones(len(xv)), xv, xv ** 2])
    b = np.linalg.lstsq(X, up, rcond=None)[0]
    res = up - X @ b
    RESID[k] = dict(resid_sd=float(res.std(ddof=3)), ratio_to_perm_sd=float(res.std(ddof=3) / T["upM_sd"]),
                    var_explained=float(1 - res.var() / up.var()))
    p(f"  up-count residual SD after quadratic in {k}: {RESID[k]['resid_sd']:.1f} (x{RESID[k]['ratio_to_perm_sd']:.2f} of "
      f"permutation SD {T['upM_sd']:.1f}); variance explained {RESID[k]['var_explained']:.3f}")
if mean_z_conv is not None:
    p(f"observed (real y) mean z over FAM_CONV {mean_z_conv[0]:+.4f}; replicate mean z: mean {mean_z_conv[1:].mean():+.4f} "
      f"SD {mean_z_conv[1:].std(ddof=1):.4f}; observed rank among replicates "
      f"{int((mean_z_conv[1:] >= mean_z_conv[0]).sum())}/500 replicates >= observed")
    p(f"own-pass mean z^2 check vs stored ss: max rel diff {np.max(np.abs(ss_conv_mine / S['acc_C_conv_ss'] - 1)):.2e}")
OUT = dict(checks=CHK, verification=ver, summary=T, assoc=ASSOC, table=TAB, up_dn=UD, residual=RESID,
           mean_z_conv=(mean_z_conv.tolist() if mean_z_conv is not None else None),
           per_replicate=dict(up=up.tolist(), dn=dn.tolist(), n05=n05.tolist(), n01=n01.tolist(),
                              sbur=sbur.tolist(), pearson=pearson.tolist()),
           runtime_s=time.perf_counter() - T0, maxRSS_MB=rss(),
           note="reporting only; frozen H1-C category unchanged; c3r_cache read-only")
json.dump(OUT, open(os.path.join(RES, "c1c4err2_s1.json"), "w"), indent=1)
p(f"DONE {time.perf_counter()-T0:.0f}s maxRSS {rss():.0f} MB")
