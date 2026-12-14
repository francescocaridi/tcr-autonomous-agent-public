"""C1 covariate comparisons + relatedness feasibility (V4 DS8, delegation D2). Descriptive only.

Inputs: metadata.csv (read-only), c1_repertoire_summary.tsv, c1_repertoire_sharing_TRANSDUCTIVE.tsv,
        c1_cache/c1_pair_share_inc2.npy (pairwise counts of junction_aa found in exactly 2 repertoires),
        c1_cache/c1_v_call_usage_counts.tsv; plus a light re-read of the TSVs to count d_call 'unknown'.
Outputs: /workspace/results/statistics/c1_covariate_comparison.tsv
         /workspace/results/statistics/c1_hla_risk_carriage.tsv
         /workspace/results/statistics/c1_relatedness_top_pairs.tsv
         /workspace/results/statistics/c1_covariates_relatedness.json
Seeds: permutation baseline uses numpy default_rng(20261205).
"""
import csv
import json
import os
import time

import numpy as np
from scipy import stats

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
CACHE = os.path.join(WORK, "c1_cache")
GROUPS = ["T1D", "CTRL", "FDR", "SDR"]
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
LOG = open(os.path.join(WORK, "c1_covariates_relatedness.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = list(csv.DictReader(fh))
summ = read_tsv(os.path.join(RES, "c1_repertoire_summary.tsv"))
shar = read_tsv(os.path.join(RES, "c1_repertoire_sharing_TRANSDUCTIVE.tsv"))
order = open(os.path.join(CACHE, "c1_rep_order.txt")).read().split()
assert [m["repertoire_id"] for m in meta] == [s["repertoire_id"] for s in summ] == \
       [s["repertoire_id"] for s in shar] == order
N = len(meta)
grp = np.array([m["study_group_description"] for m in meta])
lab = np.array([m["label_positive"] == "True" for m in meta])
age = np.array([float(m["age"]) for m in meta])
p("N", N, "groups", {g: int((grp == g).sum()) for g in GROUPS})

# ---------------- d_call unknown fraction (light pass) ----------------
vuse = read_tsv(os.path.join(CACHE, "c1_v_call_usage_counts.tsv"))
v_unknown = np.array([int(r["unknown"]) for r in vuse])
t = time.perf_counter()
d_unknown = np.zeros(N)
for i, m in enumerate(meta):
    with open(os.path.join(DATA, m["filename"]), "r") as fh:
        txt = fh.read()
    # '\tunknown\t' matches v_call=='unknown' (col2) or d_call=='unknown' (col4); j_call has no
    # 'unknown' values (verified vocabulary), so d_unknown = matches - v_unknown.
    d_unknown[i] = (txt.count("\tunknown\t") - v_unknown[i]) / int(summ[i]["n_rows"])
p(f"d_call unknown pass: {time.perf_counter()-t:.1f}s")

# ---------------- covariate table ----------------
def col(name, src=summ, f=float):
    return np.array([f(r[name]) for r in src])


cov = {
    "age_years": age,
    "log10_n_rows(unique junction_aa)": np.log10(col("n_rows")),
    "log10_total_templates": np.log10(col("total_templates")),
    "mean_templates_per_row": col("mean_templates"),
    "frac_templates_eq1": col("frac_templates_eq1"),
    "log10_max_templates": np.log10(col("max_templates")),
    "frac_nonproductive_like": col("frac_nonproductive_like"),
    "junction_len_mean": col("junction_len_mean"),
    "frac_v_family_only": col("frac_v_family_only"),
    "frac_v_ambiguous_slash": col("frac_v_ambiguous_slash"),
    "frac_v_unresolved": col("frac_v_unresolved"),
    "frac_d_unknown": d_unknown,
    "n_distinct_v_call": col("n_distinct_v_call"),
    "frac_junction_in_other_reps(TRANSDUCTIVE)": col("frac_junction_in_other_reps", shar),
}


def smd(x1, x0):
    s = np.sqrt((x1.var(ddof=1) + x0.var(ddof=1)) / 2)
    return (x1.mean() - x0.mean()) / s if s > 0 else float("nan")


def smd_prop(p1, p0):
    s = np.sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
    return (p1 - p0) / s if s > 0 else float("nan")


def mq(x):
    q = np.percentile(x, [25, 50, 75])
    return f"{q[1]:.4g} [{q[0]:.4g}, {q[2]:.4g}]"


rows_out = []
neg = ~lab
p("\nCovariate comparison: median [IQR] by group; SMD T1D vs (NEG, CTRL, FDR, SDR); AUC T1D vs NEG")
for name, x in cov.items():
    r = {"covariate": name}
    for g in GROUPS:
        r[f"median_IQR_{g}"] = mq(x[grp == g])
    r["median_IQR_NEG"] = mq(x[neg])
    r["SMD_T1D_vs_NEG"] = smd(x[lab], x[neg])
    for g in ["CTRL", "FDR", "SDR"]:
        r[f"SMD_T1D_vs_{g}"] = smd(x[lab], x[grp == g])
    U, pv = stats.mannwhitneyu(x[lab], x[neg], alternative="two-sided")
    r["AUC_T1D_vs_NEG"] = U / (lab.sum() * neg.sum())
    r["MWU_p_T1D_vs_NEG"] = pv
    rows_out.append(r)
    p(f"  {name:45s} T1D {r['median_IQR_T1D']:28s} CTRL {r['median_IQR_CTRL']:28s} "
      f"FDR {r['median_IQR_FDR']:28s} SDR {r['median_IQR_SDR']:28s} | SMD neg={r['SMD_T1D_vs_NEG']:+.2f} "
      f"ctrl={r['SMD_T1D_vs_CTRL']:+.2f} fdr={r['SMD_T1D_vs_FDR']:+.2f} sdr={r['SMD_T1D_vs_SDR']:+.2f} "
      f"AUC={r['AUC_T1D_vs_NEG']:.3f} p={pv:.2g}")

# sex
sex = np.array([m["sex"] for m in meta])
r = {"covariate": "sex_female_fraction(excl. empty)"}
for g in GROUPS:
    s_ = sex[(grp == g) & (sex != "")]
    r[f"median_IQR_{g}"] = f"{(s_ == 'F').mean():.3f} (n={len(s_)})"
s_neg = sex[neg & (sex != "")]
r["median_IQR_NEG"] = f"{(s_neg == 'F').mean():.3f} (n={len(s_neg)})"
pT = (sex[lab] == "F").mean()
r["SMD_T1D_vs_NEG"] = smd_prop(pT, (s_neg == "F").mean())
for g in ["CTRL", "FDR", "SDR"]:
    s_ = sex[(grp == g) & (sex != "")]
    r[f"SMD_T1D_vs_{g}"] = smd_prop(pT, (s_ == "F").mean())
r["AUC_T1D_vs_NEG"] = float("nan")
r["MWU_p_T1D_vs_NEG"] = float("nan")
rows_out.append(r)
p(f"  sex F frac: " + ", ".join(f"{g}={r['median_IQR_'+g]}" for g in GROUPS + ["NEG"]) +
  f" SMD neg={r['SMD_T1D_vs_NEG']:+.2f}")

# age strata x size
p("\nRepertoire size (n_rows) by age stratum and label: median (n)")
nrows = col("n_rows")
strata = [(0, 18), (18, 30), (30, 200)]
age_size = {}
for lo, hi in strata:
    s = (age >= lo) & (age < hi)
    a = nrows[s & lab]
    b = nrows[s & neg]
    age_size[f"{lo}-{hi}"] = dict(T1D_median=float(np.median(a)) if len(a) else None, T1D_n=int(len(a)),
                                  NEG_median=float(np.median(b)) if len(b) else None, NEG_n=int(len(b)),
                                  SMD_log10=smd(np.log10(a), np.log10(b)) if len(a) > 1 and len(b) > 1 else None)
    p(f"  age [{lo},{hi}): T1D {np.median(a):.0f} (n={len(a)}) NEG {np.median(b):.0f} (n={len(b)}) "
      f"SMD(log10)={age_size[f'{lo}-{hi}']['SMD_log10']:+.2f}")
rho_all = stats.spearmanr(age, np.log10(nrows))
rho_t = stats.spearmanr(age[lab], np.log10(nrows[lab]))
rho_n = stats.spearmanr(age[neg], np.log10(nrows[neg]))
p(f"  Spearman(age, log10 n_rows): all {rho_all[0]:+.3f} (p={rho_all[1]:.2g}); T1D {rho_t[0]:+.3f}; NEG {rho_n[0]:+.3f}")

# batch-proxy distributions
p("\nPipeline/batch-proxy distributions (deciles 0,10,...,100%)")
for name in ["frac_v_family_only", "frac_v_ambiguous_slash", "frac_d_unknown", "frac_nonproductive_like",
             "frac_templates_eq1", "mean_templates_per_row"]:
    x = cov[name]
    p(f"  {name}: " + " ".join(f"{v:.4g}" for v in np.percentile(x, np.arange(0, 101, 10))))
    h, e = np.histogram(x, bins=20)
    p(f"      20-bin histogram counts: {h.tolist()} (range {e[0]:.4g}-{e[-1]:.4g})")

# ---------------- HLA parsing and risk carriage ----------------
def parse(field):
    f = field.strip()
    if f == "":
        return None
    return tuple(None if t == "NA" else int(t) for t in f.split(";"))


hla = [{L: parse(m[L]) for L in LOCI} for m in meta]


def carriage(h, L, pred):
    g = h[L]
    if g is None:
        return None
    if any(a is not None and pred(a) for a in g):
        return True
    if all(a is not None for a in g):
        return False
    return None


def AND(x, y):
    if x is True and y is True:
        return True
    if x is False or y is False:
        return False
    return None


markers = {
    "DQB1*03:02 (token 302)": lambda h: carriage(h, "DQB1", lambda a: a == 302),
    "DQB1*02:01 (token 201)": lambda h: carriage(h, "DQB1", lambda a: a == 201),
    "DQB1*06:02 (token 602)": lambda h: carriage(h, "DQB1", lambda a: a == 602),
    "DRB1*03 group (tokens 300-399)": lambda h: carriage(h, "DRB1", lambda a: 300 <= a < 400),
    "DRB1*04 group (tokens 400-499)": lambda h: carriage(h, "DRB1", lambda a: 400 <= a < 500),
    "DRB1*15 group (tokens 1500-1599)": lambda h: carriage(h, "DRB1", lambda a: 1500 <= a < 1600),
    "DQA1*03 group (tokens 300-399)": lambda h: carriage(h, "DQA1", lambda a: 300 <= a < 400),
    "DQA1*05 group (tokens 500-599)": lambda h: carriage(h, "DQA1", lambda a: 500 <= a < 600),
    "DR3-DQ2.5 surrogate (DRB1*03 & DQB1*02:01, unphased)":
        lambda h: AND(carriage(h, "DRB1", lambda a: 300 <= a < 400), carriage(h, "DQB1", lambda a: a == 201)),
    "DR4-DQ8 surrogate (DRB1*04 & DQB1*03:02, unphased)":
        lambda h: AND(carriage(h, "DRB1", lambda a: 400 <= a < 500), carriage(h, "DQB1", lambda a: a == 302)),
    "DR3/DR4 (DRB1*03 & DRB1*04)":
        lambda h: AND(carriage(h, "DRB1", lambda a: 300 <= a < 400), carriage(h, "DRB1", lambda a: 400 <= a < 500)),
    "DQ2.5/DQ8 (DQB1 201 & 302)":
        lambda h: AND(carriage(h, "DQB1", lambda a: a == 201), carriage(h, "DQB1", lambda a: a == 302)),
    "any DQB1 201 or 302":
        lambda h: (True if (carriage(h, "DQB1", lambda a: a in (201, 302)) is True)
                   else carriage(h, "DQB1", lambda a: a in (201, 302))),
}
hla_rows = []
p("\nHLA risk-marker carriage: carriers/determinable (frac) [undetermined]; SMD T1D vs NEG")
for name, fn in markers.items():
    st = np.array([fn(h) for h in hla], dtype=object)
    r = {"marker": name}
    fr = {}
    for g in GROUPS + ["NEG"]:
        sel = (grp == g) if g != "NEG" else neg
        v = st[sel]
        det = np.array([x is not None for x in v])
        car = np.array([x is True for x in v])
        fr[g] = car.sum() / det.sum() if det.sum() else float("nan")
        r[f"{g}_carriers"] = int(car.sum())
        r[f"{g}_determinable"] = int(det.sum())
        r[f"{g}_undetermined"] = int((~det).sum())
        r[f"{g}_frac"] = fr[g]
    r["SMD_T1D_vs_NEG"] = smd_prop(fr["T1D"], fr["NEG"])
    for g in ["CTRL", "FDR", "SDR"]:
        r[f"SMD_T1D_vs_{g}"] = smd_prop(fr["T1D"], fr[g])
    hla_rows.append(r)
    p(f"  {name:55s} " + " ".join(
        f"{g}={r[g+'_carriers']}/{r[g+'_determinable']}({r[g+'_frac']:.2f})[{r[g+'_undetermined']}]"
        for g in GROUPS + ["NEG"]) + f" SMD={r['SMD_T1D_vs_NEG']:+.2f}")

# DRB1 NA second-allele check: does the NA allele carry DRB3/4/5 copies? (is NA ~ homozygous?)
EXP = {"DRB3": {3, 11, 12, 13, 14}, "DRB4": {4, 7, 9}, "DRB5": {15, 16}}
na_check = {"NA_allele_same_DR51/52/53_as_first": 0, "different": 0, "unresolvable": 0}
for h in hla:
    g = h["DRB1"]
    if g is None or g[0] is None or g[1] is not None:
        continue
    first = g[0] // 100
    obs = {}
    ok = True
    for L in EXP:
        x = h[L]
        if x is None or any(a is None for a in x):
            ok = False
            break
        obs[L] = sum(a != 9901 for a in x)
    if not ok:
        na_check["unresolvable"] += 1
        continue
    resid = {L: obs[L] - (first in EXP[L]) for L in EXP}
    if all(v >= 0 for v in resid.values()) and sum(resid.values()) == 1:
        Lres = [L for L in EXP if resid[L] == 1][0]
        na_check["NA_allele_same_DR51/52/53_as_first" if first in EXP[Lres] else "different"] += 1
    elif sum(resid.values()) == 0 and all(v == 0 for v in resid.values()):
        # NA allele implies no DRB3/4/5 gene: same as first if first in DR1/8/10 groups
        na_check["NA_allele_same_DR51/52/53_as_first" if not any(first in s for s in EXP.values())
                 else "different"] += 1
    else:
        na_check["unresolvable"] += 1
p("\nDRB1 'x;NA' rows: DR51/52/53 group implied for NA allele vs first allele:", na_check)

# ---------------- HLA-based relatedness feasibility ----------------
S5 = ["A", "B", "C", "DRB1", "DQB1"]
typed = np.array([all(h[L] is not None for L in S5) for h in hla])


def locus_arrays(L, hl):
    a1 = np.full(N, -2, np.int64)
    a2 = np.full(N, -2, np.int64)
    for i, h in enumerate(hl):
        g = h[L]
        if g is None:
            continue
        x = [(-1 if a is None else a) for a in g]
        a1[i], a2[i] = min(x), max(x)
    return a1, a2


def pair_metrics(hl):
    share_all = np.ones((N, N), bool)
    ident_all = np.ones((N, N), bool)
    n_share = np.zeros((N, N), np.int8)
    for L in S5:
        a1, a2 = locus_arrays(L, hl)
        v1 = (a1 >= 0)
        v2 = (a2 >= 0)
        sh = np.zeros((N, N), bool)
        for x, vx in ((a1, v1), (a2, v2)):
            for y, vy in ((a1, v1), (a2, v2)):
                sh |= (x[:, None] == y[None, :]) & vx[:, None] & vy[None, :]
        full = v1 & v2
        idt = (a1[:, None] == a1[None, :]) & (a2[:, None] == a2[None, :]) & full[:, None] & full[None, :]
        share_all &= sh
        ident_all &= idt
        n_share += sh.astype(np.int8)
    return share_all, ident_all, n_share


share5, ident5, nshare5 = pair_metrics(hla)
iu = np.triu_indices(N, 1)
both_typed = typed[iu[0]] & typed[iu[1]]
ptype = np.array(["-".join(sorted((grp[i], grp[j]))) for i, j in zip(*iu)])
p(f"\nHLA 5-locus (A,B,C,DRB1,DQB1) pair metrics among {both_typed.sum():,} pairs with both typed "
  f"({typed.sum()} typed repertoires)")
p(f"  identical 5-locus genotype (no NA): {int(ident5[iu][both_typed].sum())} pairs; "
  f"share >=1 allele at all 5 loci (haplo-compatible, unphased): {int(share5[iu][both_typed].sum())} "
  f"({share5[iu][both_typed].mean():.4f})")
rel_by_type = {}
for pt in sorted(set(ptype)):
    s = (ptype == pt) & both_typed
    rel_by_type[pt] = dict(n_pairs=int(s.sum()), haplo_compat_frac=float(share5[iu][s].mean()),
                           identical5=int(ident5[iu][s].sum()))
    p(f"  {pt:10s} pairs={s.sum():7d} haplo-compatible frac={share5[iu][s].mean():.4f} "
      f"identical5={int(ident5[iu][s].sum())}")
# permutation baseline (linkage equilibrium; underestimates sharing under LD)
rng = np.random.default_rng(20261205)
perm_fracs = []
tidx = np.flatnonzero(typed)
for _ in range(5):
    hl = [dict(h) for h in hla]
    for L in S5:
        src = [hla[i][L] for i in tidx]
        perm = rng.permutation(len(tidx))
        for k, i in enumerate(tidx):
            hl[i][L] = src[perm[k]]
    sh, _, _ = pair_metrics(hl)
    perm_fracs.append(float(sh[iu][both_typed].mean()))
p(f"  per-locus-permuted (linkage-equilibrium) baseline haplo-compatible frac: "
  f"{np.mean(perm_fracs):.4f} (5 perms: {[round(x, 4) for x in perm_fracs]})")

# ---------------- rare-sequence sharing (incidence-2 junctions) ----------------
M2 = np.load(os.path.join(CACHE, "c1_pair_share_inc2.npy")).astype(np.float64)
d = M2.sum(1)
T2 = d.sum() / 2
E = np.outer(d, d) / (2 * T2)
O = M2[iu]
Ev = E[iu]
oe = O / Ev
p(f"\nIncidence-2 junction sharing: {int(T2):,} doubleton junctions; per-pair O: median {np.median(O):.0f}, "
  f"max {O.max():.0f}; O/E quantiles 50/90/99/99.9/max: "
  + " ".join(f"{v:.2f}" for v in np.percentile(oe, [50, 90, 99, 99.9])) + f" {oe.max():.2f}")
z = (O - Ev) / np.sqrt(Ev)
flag = (oe >= 3) & (O >= 30)
p(f"  pairs flagged (O/E>=3 and O>=30): {int(flag.sum())}")
compat_v = share5[iu]
ident_v = ident5[iu]
agediff = np.abs(age[iu[0]] - age[iu[1]])
bt = both_typed
for thr_name, sel in (("top 0.1% O/E", oe >= np.percentile(oe, 99.9)), ("flagged", flag),
                      ("all pairs", np.ones_like(flag))):
    s = sel & bt
    p(f"  {thr_name:14s}: n={int(sel.sum())} (both HLA-typed {int(s.sum())}); haplo-compatible frac "
      f"{compat_v[s].mean() if s.sum() else float('nan'):.3f}; identical5 {int(ident_v[s].sum())}; "
      f"median |age diff| {np.median(agediff[sel]):.1f}; pair types "
      + str({k: int(v) for k, v in zip(*np.unique(ptype[sel], return_counts=True))}))
# 2x2 association between flag and haplo-compatibility (descriptive)
a = int((flag & bt & compat_v).sum()); b = int((flag & bt & ~compat_v).sum())
c = int((~flag & bt & compat_v).sum()); d_ = int((~flag & bt & ~compat_v).sum())
orr, fp = stats.fisher_exact([[a, b], [c, d_]])
p(f"  flagged x haplo-compatible 2x2 [[{a},{b}],[{c},{d_}]] OR={orr:.2f} Fisher p={fp:.2g}")
# rank correlation O/E vs number of shared-allele loci
rho = stats.spearmanr(oe[bt], nshare5[iu][bt])
p(f"  Spearman(O/E, #loci with >=1 shared allele of 5) among typed pairs: {rho[0]:+.3f} (p={rho[1]:.2g})")
# per repertoire: has a flagged partner
partner = np.zeros(N, int)
for i, j in zip(iu[0][flag], iu[1][flag]):
    partner[i] += 1
    partner[j] += 1
p(f"  repertoires with >=1 flagged partner: {int((partner > 0).sum())}; by group: "
  + str({g: int(((partner > 0) & (grp == g)).sum()) for g in GROUPS}))
mx = M2.max(1)
p(f"  max incidence-2 sharing with a single partner per repertoire: median {np.median(mx):.0f}, "
  f"max {mx.max():.0f}; max as fraction of repertoire rows: {(mx / nrows).max():.4f}")

order_ = np.argsort(-oe)[:40]
with open(os.path.join(RES, "c1_relatedness_top_pairs.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["rep_i", "rep_j", "pair_groups_DESCRIPTIVE", "O_inc2_shared", "E_inc2", "O_over_E", "z",
                "haplo_compatible_5loci", "identical_5loci", "n_loci_sharing_allele", "both_hla_typed",
                "age_i", "age_j", "n_rows_i", "n_rows_j"])
    for k in order_:
        i, j = iu[0][k], iu[1][k]
        w.writerow([meta[i]["repertoire_id"], meta[j]["repertoire_id"], ptype[k], int(O[k]), f"{Ev[k]:.2f}",
                    f"{oe[k]:.2f}", f"{z[k]:.1f}", bool(compat_v[k]), bool(ident_v[k]), int(nshare5[iu][k]),
                    bool(bt[k]), f"{age[i]:.1f}", f"{age[j]:.1f}", int(nrows[i]), int(nrows[j])])
p("\nTop 15 pairs by O/E (groups, O, E, O/E, haplo-compat, identical5, ages):")
for k in order_[:15]:
    i, j = iu[0][k], iu[1][k]
    p(f"  {ptype[k]:9s} O={O[k]:.0f} E={Ev[k]:.1f} O/E={oe[k]:.2f} compat={bool(compat_v[k])} "
      f"ident={bool(ident_v[k])} typed={bool(bt[k])} ages={age[i]:.1f}/{age[j]:.1f}")

# mean O/E by pair type (descriptive)
oe_type = {}
for pt in sorted(set(ptype)):
    s = ptype == pt
    oe_type[pt] = dict(n=int(s.sum()), mean_OE=float(oe[s].mean()), frac_flagged=float(flag[s].mean()))
p("  mean O/E and flagged fraction by pair type: " +
  ", ".join(f"{k}: {v['mean_OE']:.3f}/{v['frac_flagged']:.4f}" for k, v in oe_type.items()))

# ---------------- outputs ----------------
cols = list(rows_out[0].keys())
with open(os.path.join(RES, "c1_covariate_comparison.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for r in rows_out:
        w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
cols = list(hla_rows[0].keys())
with open(os.path.join(RES, "c1_hla_risk_carriage.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for r in hla_rows:
        w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
np.save(os.path.join(CACHE, "c1_frac_d_unknown.npy"), d_unknown)
out = dict(age_size=age_size, spearman_age_logsize=dict(all=rho_all[0], T1D=rho_t[0], NEG=rho_n[0]),
           drb1_NA_check=na_check, hla_pair_by_type=rel_by_type, hla_perm_baseline=perm_fracs,
           inc2_total=int(T2), inc2_flagged_pairs=int(flag.sum()), inc2_flag_x_compat=[[a, b], [c, d_]],
           inc2_flag_compat_OR=orr, inc2_flag_compat_p=fp, oe_by_type=oe_type,
           runtime_s=time.perf_counter() - T0)
with open(os.path.join(RES, "c1_covariates_relatedness.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
p(f"\ndone in {time.perf_counter()-T0:.1f}s")
