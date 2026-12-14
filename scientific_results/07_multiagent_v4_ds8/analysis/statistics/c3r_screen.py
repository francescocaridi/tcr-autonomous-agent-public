"""C3r screen (V4 DS8, D12, cycle 3). Frozen plan: /workspace/work/statistics/c3_plan_FROZEN.md (section 4).
One chunked pass over all saved families (FAM_CONV + FAM_LOOSE-only) computing, via X_chunk @ R:
  H1-M marginal hypergeometric z (observed + 500 permutations), H1-C conditional score z (observed + 500 conditional
  parametric-bootstrap replicates), PC1 DQB1*06:02 carriage z (200 permutations within determinable), S1 pair-drop
  marginal (200), and the H3 CV fold-internal selections (conditional, marginal, permuted-label marginal).
study_group_description is NOT read. Resumable via checkpoint; exits with code 3 when the time budget is used.
"""
import csv
import json
import os
import sys
import time

import numpy as np
from scipy.special import expit
from sklearn.model_selection import StratifiedGroupKFold

WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CACHE = os.path.join(WORK, "c3r_cache")
sys.path.insert(0, WORK)
import c1x_common as cc  # noqa: E402  (helper functions only; load_all is not called)

SEED = 20261205
B_MAIN, B_PC, B_S1 = 500, 200, 200
THR = np.array([3.090, 3.719, 4.265])
TSEL = 3.719
CHUNK = 20000
TBUDGET = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 420.0
CKPT = os.path.join(CACHE, "c3r_screen_ckpt.npz")
LOG = open(os.path.join(WORK, "c3r_screen.log"), "a")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


# ---------------- data (labels used from here; plan frozen 2026-12-05T15:42:39Z) ----------------
with open("/workspace/data/ds8/metadata.csv", newline="") as fh:
    meta = list(csv.DictReader(fh))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
rep = np.load(os.path.join(CACHE, "c3r_rep_full.npz"))
ids = [m["repertoire_id"] for m in meta]
assert ids == [s["repertoire_id"] for s in summ] == list(rep["rep_ids"])
N = len(ids)
y = np.array([m["label_positive"] == "True" for m in meta]).astype(float)
assert int(y.sum()) == 298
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
KZ = Z.shape[1]


def fit_null(yv, mask, ridge=1e-3):
    Zm, ym = Z[mask], yv[mask]
    pen = np.full(KZ, ridge)
    pen[0] = 0.0
    beta = np.zeros(KZ)
    beta[0] = np.log(ym.mean() / (1 - ym.mean()))
    conv = False
    for _ in range(200):
        pr = expit(Zm @ beta)
        w = pr * (1 - pr)
        g = Zm.T @ (ym - pr) - pen * beta
        H = (Zm.T * w) @ Zm + np.diag(pen)
        step = np.linalg.solve(H, g)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            conv = True
            break
    pa = expit(Z @ beta)
    wa = pa * (1 - pa)
    pa = np.where(mask, pa, 0.0)
    wa = np.where(mask, wa, 0.0)
    ZWZ = (Z[mask].T * wa[mask]) @ Z[mask]
    H = ZWZ + np.diag(pen)
    Hi = np.linalg.inv(H)
    Q = 2 * Hi - Hi @ ZWZ @ Hi
    G = Z @ Hi
    return dict(beta=beta, p=pa, w=wa, Q=Q, G=G, conv=conv, mask=mask)


def project(fit, E):
    """One-step refit residual M E, M = I - W Z H^-1 Z' (rows outside mask zeroed)."""
    m = fit["mask"]
    E = np.where(m[:, None], E, 0.0)
    return E - fit["w"][:, None] * (fit["G"] @ (Z.T @ E))


# ---------------- R matrix columns ----------------
blocks = {}
Rcols = []


def add(name, M):
    M = np.asarray(M, np.float64)
    if M.ndim == 1:
        M = M[:, None]
    start = sum(c.shape[1] for c in Rcols)
    Rcols.append(M)
    blocks[name] = (start, start + M.shape[1])


ones = np.ones(N)
add("ones", ones)
# H1-M marginal
ybar = y.mean()
rngM = np.random.default_rng(SEED + 3200)
permM = np.argsort(rngM.random((B_MAIN, N)), axis=1)
add("M", np.column_stack([y - ybar] + [y[permM[b]] - ybar for b in range(B_MAIN)]))
# H1-C conditional
full = np.ones(N, bool)
FIT = fit_null(y, full)
rngC = np.random.default_rng(SEED + 3300)
Ystar = (rngC.random((N, B_MAIN)) < FIT["p"][:, None]).astype(float)
add("C", project(FIT, np.column_stack([y - FIT["p"], Ystar - FIT["p"][:, None]])))
add("C_w", FIT["w"])
add("C_wz", FIT["w"][:, None] * Z)
# PC1 DQB1*06:02 carriage (determinable only)
st602 = [cc.carriage(h["DQB1"], lambda a: a == 602) for h in hla]
Dm = np.array([s is not None for s in st602])
hv = np.array([1.0 if s is True else 0.0 for s in st602])
hbar = hv[Dm].mean()
rngP = np.random.default_rng(SEED + 3400)
Didx = np.flatnonzero(Dm)
PCc = [np.where(Dm, hv - hbar, 0.0)]
for b in range(B_PC):
    hp = np.zeros(N)
    hp[Didx] = hv[Didx][rngP.permutation(len(Didx))] - hbar
    PCc.append(hp)
add("PC", np.column_stack(PCc))
add("PC_ones", Dm.astype(float))
# S1 pair-drop marginal
pairs = list(csv.DictReader(open(os.path.join(RES, "c1_relatedness_top_pairs.tsv")), delimiter="\t"))[:3]
pos = {r: k for k, r in enumerate(ids)}
Km = np.ones(N, bool)
for r in pairs:
    Km[pos[r["rep_j"]]] = False
Kidx = np.flatnonzero(Km)
ybarK = y[Km].mean()
rngS = np.random.default_rng(SEED + 3500)
S1c = [np.where(Km, y - ybarK, 0.0)]
for b in range(B_S1):
    yp = np.zeros(N)
    yp[Kidx] = y[Kidx][rngS.permutation(len(Kidx))] - ybarK
    S1c.append(yp)
add("S1", np.column_stack(S1c))
add("S1_ones", Km.astype(float))
# H3 CV selections
fr = list(csv.DictReader(open(os.path.join(RES, "c1x_folds.tsv")), delimiter="\t"))
assert [r["repertoire_id"] for r in fr] == ids
fold = np.array([int(r["fold"]) for r in fr])
grp = np.array([int(r["group_id"]) for r in fr])
y_perm0 = y[np.random.default_rng(SEED + 3900).permutation(N)]
cv_splits = []
for k in range(5):
    tr = np.flatnonzero(fold != k)
    sg = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED + 3600 + k)
    for j, (_, te_in) in enumerate(sg.split(np.zeros(len(tr)), y[tr], grp[tr])):
        S = np.zeros(N, bool)
        S[tr] = True
        S[tr[te_in]] = False
        f_s = fit_null(y, S)
        nm = f"cv{k}{j}"
        add(nm + "_r", project(f_s, (y - f_s["p"])[:, None]))
        add(nm + "_w", f_s["w"])
        add(nm + "_wz", f_s["w"][:, None] * Z)
        add(nm + "_a", y * S)
        add(nm + "_n", S.astype(float))
        add(nm + "_ap", y_perm0 * S)
        cv_splits.append(dict(k=k, j=j, S=S, fit=f_s, heldout=tr[te_in], ybar=y[S].mean(), ybarp=y_perm0[S].mean()))
R = np.ascontiguousarray(np.column_stack(Rcols).astype(np.float32))
NCOL = R.shape[1]
p(f"[{time.strftime('%H:%M:%S')}] setup: N {N}, KZ {KZ} covariate columns {names}, R columns {NCOL}, "
  f"null fit converged {FIT['conv']}, CV fits converged {sum(s['fit']['conv'] for s in cv_splits)}/25, "
  f"PC1 determinable {int(Dm.sum())} carriers {int(hv[Dm].sum())}, S1 n {int(Km.sum())}, {time.perf_counter()-T0:.1f}s")

# ---------------- families ----------------
fam = np.load(os.path.join(CACHE, "c3r_fam_full.npz"))
occ = fam["occ"].astype(np.int64)
convf = fam["conv"]
idx = fam["idx"]
starts = np.zeros(len(occ) + 1, np.int64)
np.cumsum(occ, out=starts[1:])
MF = len(occ)
NCH = (MF + CHUNK - 1) // CHUNK
ANA = dict(M=B_MAIN, C=B_MAIN, PC=B_PC, S1=B_S1)
if os.path.exists(CKPT):
    ck = np.load(CKPT, allow_pickle=False)
    next_chunk = int(ck["next_chunk"])
    acc = {k: ck[k] for k in ck.files if k.startswith("acc_")}
    zobs = {a: ck["z_" + a] for a in ANA}
    selcat = {k: list(ck[k][None]) if ck[k].size else [] for k in ck.files if k.startswith("sel_")}
    p(f"resumed at chunk {next_chunk}/{NCH}")
else:
    next_chunk = 0
    acc = {}
    for a, Bn in ANA.items():
        for sub in ("conv", "lonly"):
            acc[f"acc_{a}_{sub}_cnt"] = np.zeros((Bn + 1, 3, 2), np.int64)
            acc[f"acc_{a}_{sub}_max"] = np.full(Bn + 1, -np.inf)
            acc[f"acc_{a}_{sub}_min"] = np.full(Bn + 1, np.inf)
            acc[f"acc_{a}_{sub}_ss"] = np.zeros(Bn + 1)
    zobs = {a: np.full(MF, np.nan, np.float32) for a in ANA}
    selcat = {}


def accumulate(a, z, cmask):
    for sub, msk in (("conv", cmask), ("lonly", ~cmask)):
        if not msk.any():
            continue
        zz = z[msk]
        cnt = acc[f"acc_{a}_{sub}_cnt"]
        for t, th in enumerate(THR):
            cnt[:, t, 0] += (zz >= th).sum(0)
            cnt[:, t, 1] += (zz <= -th).sum(0)
        acc[f"acc_{a}_{sub}_max"] = np.maximum(acc[f"acc_{a}_{sub}_max"], zz.max(0))
        acc[f"acc_{a}_{sub}_min"] = np.minimum(acc[f"acc_{a}_{sub}_min"], zz.min(0))
        acc[f"acc_{a}_{sub}_ss"] += (zz.astype(np.float64) ** 2).sum(0)


def hyp_z(a_, n_, pbar, Ntot):
    v = n_ * pbar * (1 - pbar) * (Ntot - n_) / (Ntot - 1)
    return np.where(v > 1e-9, (a_ - n_ * pbar) / np.sqrt(np.maximum(v, 1e-12)), 0.0)


def save_ckpt(nc):
    d = dict(next_chunk=nc, **acc, **{"z_" + a: zobs[a] for a in ANA})
    for k, v in selcat.items():
        d[k] = np.concatenate(v) if v else np.zeros(0, np.int64)
    np.savez(CKPT + ".tmp.npz", **d)
    os.replace(CKPT + ".tmp.npz", CKPT)


def blk(P, name):
    a, b = blocks[name]
    return P[:, a:b]


nM_tot, nK_tot = float(N), float(Km.sum())
nD_tot = float(Dm.sum())
for c in range(next_chunk, NCH):
    tc = time.perf_counter()
    f0, f1 = c * CHUNK, min(MF, (c + 1) * CHUNK)
    nf = f1 - f0
    Xd = np.zeros((nf, N), np.float32)
    Xd[np.repeat(np.arange(nf), occ[f0:f1]), idx[starts[f0]:starts[f1]].astype(np.int64)] = 1.0
    P = Xd @ R
    del Xd
    cm = convf[f0:f1]
    n_f = blk(P, "ones")[:, 0].astype(np.float64)
    assert np.allclose(n_f, occ[f0:f1])
    # H1-M
    U = blk(P, "M")
    v = n_f * ybar * (1 - ybar) * (nM_tot - n_f) / (nM_tot - 1)
    zM = U / np.sqrt(v)[:, None].astype(np.float32)
    zobs["M"][f0:f1] = zM[:, 0]
    accumulate("M", zM, cm)
    del zM
    # H1-C
    U = blk(P, "C")
    a_ = blk(P, "C_wz").astype(np.float64)
    V = blk(P, "C_w")[:, 0].astype(np.float64) - np.einsum("ij,jk,ik->i", a_, FIT["Q"], a_)
    sV = np.where(V > 1e-8, 1.0 / np.sqrt(np.maximum(V, 1e-12)), 0.0).astype(np.float32)
    zC = U * sV[:, None]
    zobs["C"][f0:f1] = zC[:, 0]
    accumulate("C", zC, cm)
    del zC
    # PC1
    nD = blk(P, "PC_ones")[:, 0].astype(np.float64)
    vD = nD * hbar * (1 - hbar) * (nD_tot - nD) / (nD_tot - 1)
    sD = np.where(vD > 1e-9, 1.0 / np.sqrt(np.maximum(vD, 1e-12)), 0.0).astype(np.float32)
    zP = blk(P, "PC") * sD[:, None]
    zobs["PC"][f0:f1] = zP[:, 0]
    accumulate("PC", zP, cm)
    del zP
    # S1
    nK = blk(P, "S1_ones")[:, 0].astype(np.float64)
    vK = nK * ybarK * (1 - ybarK) * (nK_tot - nK) / (nK_tot - 1)
    sK = np.where(vK > 1e-9, 1.0 / np.sqrt(np.maximum(vK, 1e-12)), 0.0).astype(np.float32)
    zS = blk(P, "S1") * sK[:, None]
    zobs["S1"][f0:f1] = zS[:, 0]
    accumulate("S1", zS, cm)
    del zS
    # H3 selections (FAM_CONV only)
    gidx = np.arange(f0, f1)
    for s in cv_splits:
        nm = f"cv{s['k']}{s['j']}"
        a_ = blk(P, nm + "_wz").astype(np.float64)
        V = blk(P, nm + "_w")[:, 0].astype(np.float64) - np.einsum("ij,jk,ik->i", a_, s["fit"]["Q"], a_)
        zc = np.where(V > 1e-8, blk(P, nm + "_r")[:, 0] / np.sqrt(np.maximum(V, 1e-12)), 0.0)
        nS = blk(P, nm + "_n")[:, 0].astype(np.float64)
        NS = float(s["S"].sum())
        zm = hyp_z(blk(P, nm + "_a")[:, 0].astype(np.float64), nS, s["ybar"], NS)
        zp = hyp_z(blk(P, nm + "_ap")[:, 0].astype(np.float64), nS, s["ybarp"], NS)
        for kind, zz in (("cond", zc), ("marg", zm), ("perm", zp)):
            for d, sel in (("up", zz >= TSEL), ("dn", zz <= -TSEL)):
                sel &= cm
                if sel.any():
                    selcat.setdefault(f"sel_{kind}_{nm}_{d}", []).append(gidx[sel])
    del P
    if c % 10 == 0 or c == NCH - 1:
        p(f"[{time.strftime('%H:%M:%S')}] chunk {c+1}/{NCH} ({nf} fams) {time.perf_counter()-tc:.2f}s "
          f"elapsed {time.perf_counter()-T0:.0f}s")
    if (c + 1) % 15 == 0 or c == NCH - 1:
        save_ckpt(c + 1)
    if time.perf_counter() - T0 > TBUDGET and c < NCH - 1:
        save_ckpt(c + 1)
        p(f"time budget reached; checkpoint at chunk {c+1}/{NCH}; rerun to resume")
        sys.exit(3)
# all done: final outputs
out = dict(blocks={k: list(v) for k, v in blocks.items() if not k.startswith("cv")}, names=names, KZ=KZ,
           null_beta=FIT["beta"].tolist(), null_conv=bool(FIT["conv"]), hbar=float(hbar), nD=int(Dm.sum()),
           nK=int(Km.sum()), MF=int(MF), n_conv=int(convf.sum()), thr=THR.tolist(), B=ANA)
np.savez(os.path.join(CACHE, "c3r_screen_final.npz"), **acc, **{"z_" + a: zobs[a] for a in ANA},
         **{k: (np.concatenate(v) if v else np.zeros(0, np.int64)) for k, v in selcat.items()},
         p_null=FIT["p"], y=y, fold=fold, grp=grp, y_perm0=y_perm0,
         heldout=np.concatenate([s["heldout"] for s in cv_splits]),
         heldout_len=np.array([len(s["heldout"]) for s in cv_splits]), Z=Z)
with open(os.path.join(CACHE, "c3r_screen_meta.json"), "w") as fh:
    json.dump(out, fh, indent=1)
p(f"DONE screen {time.perf_counter()-T0:.0f}s; nan z remaining: {int(np.isnan(zobs['M']).sum())}")
