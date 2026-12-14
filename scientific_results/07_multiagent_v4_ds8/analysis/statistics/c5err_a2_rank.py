"""D23 Task 2 (optional, outcome-free): rank / singular-value / condition check of the C5-3 A2 design matrices.

Question (D22 section 5, "unverified technical risk"): a2_point() in c5ax_run.py fits the within-NEG and within-T1D
gamma regressions with np.linalg.pinv and no rank check. If HLA columns of the 21-column M2 block (plus the M1-like
covariates) are collinear within one label group only, A_NEG / A_T1D = delta' gamma_group would depend on the
minimum-norm split chosen by pinv.

OUTCOME-FREE: the outcome d (c4_repertoire_decomp.tsv) is NOT read. No regression of any outcome is fitted. No new
label contrast is computed. The only label use is the one in c5ax_run.py itself: splitting rows into NEG / T1D (and the
label column of the pooled design matrix, whose rank only is reported). The stored full-sample delta vector (label
coefficient of each HLA column given M1-like; computed and stored by c5ax_run.py in c5ax_results.json) is RE-READ, not
recomputed, to state whether a null-space direction changes A = delta' gamma.

Design construction is a faithful copy of c5ax_run.py lines 35-61 (loading, compact markers), 107-112 (m1like) and
205-227 (a2_point design matrices); bootstrap index generation is a faithful copy of lines 266-284 (seed SEED+5300).
c5ax_run.py is NOT imported (importing it would re-run it and overwrite its log and results JSON) and NOT modified.

Output: log only, /workspace/work/statistics/c5err_a2_rank.log (written by this script; also echoed to stdout).
"""
import json
import resource
import sys
import time

import numpy as np
import scipy
import scipy.linalg

sys.path.insert(0, "/workspace/work/statistics")
import c1x_common as cm  # noqa: E402  (helper module; no import-time side effects)

T0 = time.time()
RES = "/workspace/results/statistics"
LOGF = open("/workspace/work/statistics/c5err_a2_rank.log", "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOGF.write(s + "\n")
    LOGF.flush()


SEED = 20261205
D = cm.load_all()
N, y, age = D["N"], D["y"].astype(float), D["age"]
Z = D["HLA"]  # M2 block, 21 columns (as c5ax_run.py:45)
ZN = D["HLA_names"]
p(f"numpy {np.__version__}; scipy {scipy.__version__}; N={N}; M2 block {Z.shape}")
p("OUTCOME-FREE: c4_repertoire_decomp.tsv (outcome d) is not opened; no outcome regression; no new label contrast.")

# ---------------- compact markers, exactly as c5ax_run.py:50-61
loci = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
hla = [{L: cm.parse_hla(m[L]) for L in loci} for m in D["meta"]]
CMP = [("DQ8", "DQB1_0302"), ("DQ2.5", "DQB1_0201"), ("DR3/DR4", "DR3_DR4"), ("DQB1*06:02", "DQB1_0602")]
car, und = {}, {}
for lab, key in CMP:
    st = [cm.HLA_MARKERS[key](h) for h in hla]
    car[lab] = np.array([s is True for s in st], float)
    und[lab] = np.array([s is None for s in st], float)
    assert np.array_equal(car[lab], Z[:, ZN.index("HLA_" + key)])
CC = np.all(np.column_stack([und[lab] == 0 for lab, _ in CMP]), axis=1)
ZC = np.column_stack([car[lab] for lab, _ in CMP])
ZCN = ["C_" + lab for lab, _ in CMP]


def m1like(idx, age_only=False):  # c5ax_run.py:107-112
    A = cm.rcs_basis(age[idx], cm.age_knots(age[idx]))
    if age_only:
        return A
    return np.column_stack([A, D["sexF"][idx], D["sexNA"][idx], D["log_nrows"][idx], D["log_templates"][idx],
                            D["batch"][idx]])


M1N = ["age_rcs_lin", "age_rcs_nl1", "age_rcs_nl2", "age_rcs_nl3", "sexF", "sexNA", "log10_rows", "log10_templates",
       "batch"]


def designs(idx, Zx, znames):
    """Design matrices exactly as built inside a2_point (c5ax_run.py:205-227). No outcome is touched."""
    yy, Zi = y[idx], Zx[idx]
    M1 = m1like(idx)
    assert M1.shape[1] == len(M1N)
    Xa = np.column_stack([np.ones(len(idx)), yy, M1])
    Xb = np.column_stack([Xa, Zi])
    out = {"pooled_Xa (1, label, M1-like)": (Xa, ["const", "label"] + M1N, None),
           "pooled_Xb (1, label, M1-like, HLA)": (Xb, ["const", "label"] + M1N + list(znames),
                                                   np.arange(Zx.shape[1]))}
    for nm, lv in [("NEG", 0), ("T1D", 1)]:
        jj = np.flatnonzero(yy == lv)
        Zs = Zi[jj]
        const = np.ptp(Zs, axis=0) == 0
        Xs = np.column_stack([np.ones(len(jj)), m1like(idx[jj]), Zs[:, ~const]])
        names = ["const"] + M1N + [znames[k] for k in np.flatnonzero(~const)]
        out[f"within_{nm} (1, M1-like, HLA non-constant)"] = (Xs, names, np.flatnonzero(~const))
    return out


def svd_rank(X):
    s = np.linalg.svd(X, compute_uv=False)
    tol = s.max() * max(X.shape) * np.finfo(float).eps  # numpy matrix_rank default tolerance
    return s, tol, int((s > tol).sum())


def diagnose(label, X, names, zpos, delta=None, verbose=True):
    """Rank, singular values, condition numbers, exact duplicates, aliasing relations, null-space Z-part."""
    n, k = X.shape
    s, tol, r = svd_rank(X)
    r_pinv15 = int((s > 1e-15 * s.max()).sum())  # cutoff of numpy pinv default rcond=1e-15
    norms = np.linalg.norm(X, axis=0)
    zero = [names[j] for j in np.flatnonzero(norms == 0)]
    Xe = X[:, norms > 0] / norms[norms > 0]
    se = np.linalg.svd(Xe, compute_uv=False)
    res = dict(n=n, ncol=k, rank=r, rank_pinv_rcond1e15=r_pinv15, full_rank=bool(r == k),
               s_max=float(s.max()), s_min=float(s.min()), s_min_rel=float(s.min() / s.max()),
               cond_raw=float(s.max() / s.min()) if s.min() > 0 else float("inf"),
               cond_colnorm=float(se.max() / se.min()) if se.min() > 0 else float("inf"), zero_columns=zero)
    if verbose:
        p(f"  [{label}] n={n} columns={k} rank={r} (pinv rcond 1e-15 cutoff: {r_pinv15}) "
          f"{'FULL RANK' if r == k else 'RANK-DEFICIENT by ' + str(k - r)}")
        p(f"      singular values: max {s.max():.4g}, min {s.min():.4g}, min/max {s.min() / s.max():.3g}; "
          f"cond(raw) {res['cond_raw']:.3g}; cond(unit-norm columns) {res['cond_colnorm']:.3g}; "
          f"tolerance {tol:.3g}")
        p(f"      smallest 4 singular values (unit-norm columns): {', '.join(f'{v:.3g}' for v in se[-4:])}")
        if zero:
            p(f"      all-zero columns: {zero}")
    # exact duplicate columns
    dups = []
    for i in range(k):
        for j in range(i + 1, k):
            if np.array_equal(X[:, i], X[:, j]):
                dups.append((names[i], names[j]))
    res["exact_duplicate_pairs"] = dups
    if verbose and dups:
        p(f"      exact duplicate column pairs: {dups}")
    if r < k:
        # aliasing relations: pivoted QR on unit-norm columns; columns beyond the rank are expressed exactly
        nzc = np.flatnonzero(norms > 0)
        _, R, piv = scipy.linalg.qr(Xe, mode="economic", pivoting=True)
        basis = nzc[piv[:r]]
        dep = nzc[piv[r:]]
        rel = []
        for j in dep:
            c, *_ = np.linalg.lstsq(X[:, basis], X[:, j], rcond=None)
            resid = float(np.max(np.abs(X[:, basis] @ c - X[:, j])))
            terms = [(names[b], float(cc)) for b, cc in zip(basis, c) if abs(cc) > 1e-8]
            rel.append(dict(column=names[j], equals=terms, max_abs_residual=resid))
            if verbose:
                p(f"      ALIASED: {names[j]} = " + " + ".join(f"({cc:+.6g})*{nm}" for nm, cc in terms)
                  + f"   [max |residual| {resid:.2g}]")
        res["aliasing"] = rel
        # null space of raw X; Z-part and (if delta supplied) delta' v_Z
        _, S, Vt = np.linalg.svd(X, full_matrices=False)
        nulls = Vt[S <= tol]
        info = []
        for v in nulls:
            zpart = float(np.linalg.norm(v[len(names) - len(zpos):])) if zpos is not None else 0.0
            ent = dict(zpart_norm=zpart,
                       loadings=[(names[j], float(v[j])) for j in np.flatnonzero(np.abs(v) > 1e-6)])
            if delta is not None and zpos is not None:
                vZ = np.zeros(len(delta))
                vZ[zpos] = v[len(names) - len(zpos):]
                ent["delta_dot_vZ"] = float(np.dot(delta, vZ))
            info.append(ent)
            if verbose:
                p(f"      null-space direction: |Z-part| {zpart:.3g}; loadings "
                  + ", ".join(f"{nm} {vv:+.3f}" for nm, vv in ent["loadings"])
                  + (f"; delta' v_Z = {ent['delta_dot_vZ']:+.4g}" if "delta_dot_vZ" in ent else ""))
        res["null_space"] = info
    return res


# stored full-sample delta vectors (computed by c5ax_run.py; re-read, not recomputed)
J = json.load(open(f"{RES}/c5ax_results.json"))
assert J["A2"]["names"] == ZN
delta21 = np.array(J["A2"]["point"]["delta"])
deltaC = np.array(J["A2"]["compact"]["delta"])
p(f"stored delta (21 cols) re-read from c5ax_results.json; stored const_NEG {J['A2']['point']['const_NEG']}, "
  f"const_T1D {J['A2']['point']['const_T1D']}")

OUT = {}
ALL = np.arange(N)
p("\n=== FULL SAMPLE, 21-column M2 HLA block (designs of a2_point(ALL, Z)) ===")
for lab, (X, names, zpos) in designs(ALL, Z, ZN).items():
    OUT["full21|" + lab] = diagnose(lab, X, names, zpos, delta21 if zpos is not None else None)

ccx = np.flatnonzero(CC)
p(f"\n=== FULL SAMPLE, compact 4-marker version, complete case n={len(ccx)} (designs of a2_point(ccx, ZC)) ===")
for lab, (X, names, zpos) in designs(ccx, ZC, ZCN).items():
    OUT["compact|" + lab] = diagnose(lab, X, names, zpos, deltaC if zpos is not None else None)

# per-group descriptive support of the undetermined-indicator columns (how often each is 1), label-free counts
p("\n=== column sums of the 21 HLA columns within NEG / within T1D (number of repertoires with value 1) ===")
for nm, lv in [("NEG", 0), ("T1D", 1)]:
    jj = np.flatnonzero(y == lv)
    p(f"  {nm} (n={len(jj)}): " + "; ".join(f"{ZN[k]} {int(Z[jj, k].sum())}" for k in range(Z.shape[1])))

# ---------------- bootstrap resamples: same index generation as c5ax_run.py:266-284 (no outcome)
p("\n=== BOOTSTRAP RESAMPLES (B=2000, seed SEED+5300 = 20266505; index generation copied from c5ax_run.py) ===")
gid = D["groups"]
units = {}
for i in range(N):
    units.setdefault(gid[i], []).append(i)
ulist = list(units.values())
ulab = np.array(["|".join(str(int(v)) for v in sorted(set(y[u]))) for u in ulist])
p(f"  bootstrap units {len(ulist)}; strata " + ", ".join(f"{s}:{int((ulab == s).sum())}" for s in sorted(set(ulab))))
rng = np.random.default_rng(SEED + 5300)
B = 2000
cnt = {k: dict(rank_deficient=0, zpart=0, const_cols=0, min_rel_s=[]) for k in
       ["full21|NEG", "full21|T1D", "compact|NEG", "compact|T1D"]}
alias_patterns = {}
for b in range(B):
    idx = []
    for lv in sorted(set(ulab)):
        pool = np.flatnonzero(ulab == lv)
        for u in rng.choice(pool, size=len(pool), replace=True):
            idx.extend(ulist[u])
    idx = np.array(idx)
    ic = idx[CC[idx]]
    for tag, ii, Zx, zn in [("full21", idx, Z, ZN), ("compact", ic, ZC, ZCN)]:
        dz = designs(ii, Zx, zn)
        for nm in ["NEG", "T1D"]:
            key = [k for k in dz if k.startswith(f"within_{nm}")][0]
            X, names, zpos = dz[key]
            c = cnt[f"{tag}|{nm}"]
            if len(zpos) < Zx.shape[1]:
                c["const_cols"] += 1
            s, tol, r = svd_rank(X)
            c["min_rel_s"].append(float(s.min() / s.max()))
            if r < X.shape[1]:
                c["rank_deficient"] += 1
                _, S, Vt = np.linalg.svd(X, full_matrices=False)
                nz = Vt[S <= tol][:, len(names) - len(zpos):]
                if np.linalg.norm(nz) > 1e-8:
                    c["zpart"] += 1
                dup = tuple(sorted((names[i], names[j]) for i in range(len(names)) for j in range(i + 1, len(names))
                                   if np.array_equal(X[:, i], X[:, j])))
                alias_patterns.setdefault(f"{tag}|{nm}", {}).setdefault(dup, 0)
                alias_patterns[f"{tag}|{nm}"][dup] += 1
for k, c in cnt.items():
    mr = np.array(c["min_rel_s"])
    p(f"  {k:12s}: rank-deficient in {c['rank_deficient']}/{B} resamples (null space involves HLA columns in "
      f"{c['zpart']}); resamples with >=1 HLA column constant within group (dropped by a2_point): {c['const_cols']}; "
      f"min/max singular value ratio: median {np.median(mr):.3g}, min {mr.min():.3g}")
for k, pats in alias_patterns.items():
    for dup, m in sorted(pats.items(), key=lambda kv: -kv[1])[:5]:
        p(f"    {k}: exact duplicate pairs {list(dup) if dup else 'none (aliasing not a simple duplicate)'} "
          f"in {m} resamples")

p(f"\nDONE {time.time() - T0:.1f}s; maxRSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MB")
