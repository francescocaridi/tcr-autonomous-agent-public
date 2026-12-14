#!/usr/bin/env python
"""
D02 metadata audit (metadata-level covariate/label structure; NO sequence features).
Outputs to /workspace/results/statistics/ (D02_meta_*).
Seed: 20261210 (bootstrap + repeated CV).
"""
import os, csv, json, datetime, time
from collections import Counter, defaultdict
import numpy as np
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import SplineTransformer, StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score

SEED = 20261210
DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
os.makedirs(RES, exist_ok=True)
T0 = time.time()
start = datetime.datetime.now().isoformat(timespec="seconds")
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
EXPECTED = ["repertoire_id", "filename", "label_positive", "study_group_description", "sex", "age"] + LOCI

with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    rd = csv.reader(fh)
    header = next(rd)
    rows = [r for r in rd]
assert header == EXPECTED, header
assert all(len(r) == len(header) for r in rows)
M = [dict(zip(header, r)) for r in rows]
N = len(M)
lab = np.array([m["label_positive"] for m in M])
assert set(lab) <= {"True", "False"}
y = (lab == "True").astype(int)
grp = np.array([m["study_group_description"] for m in M])
sex = np.array([m["sex"] for m in M])
age_raw = [m["age"] for m in M]
age = np.array([float(a) if a not in ("", "NA") else np.nan for a in age_raw])
GROUPS = ["T1D", "CTRL", "FDR", "SDR"]
out = {"start": start, "seed": SEED, "n": N}

# ---------- label x group x sex ----------
ct = Counter(zip(lab, grp))
out["label_by_group"] = {f"{l}|{g}": c for (l, g), c in sorted(ct.items())}
sexct = Counter(zip(grp, sex))
with open(os.path.join(RES, "D02_meta_sex_by_group.tsv"), "w") as fh:
    fh.write("group\tlabel_positive\tn\tF\tM\tempty\tfrac_F_among_known\n")
    for g in GROUPS + ["ALL_NEG", "ALL"]:
        sel = (grp == g) if g in GROUPS else ((y == 0) if g == "ALL_NEG" else np.ones(N, bool))
        f = int(((sex == "F") & sel).sum()); m_ = int(((sex == "M") & sel).sum()); e = int(((sex == "") & sel).sum())
        other = int(sel.sum()) - f - m_ - e
        assert other == 0
        fh.write(f"{g}\t{sorted(set(lab[sel]))}\t{int(sel.sum())}\t{f}\t{m_}\t{e}\t{f/(f+m_):.3f}\n")
# sex vs label (descriptive)
tab = np.array([[((sex == s) & (y == l)).sum() for s in ["F", "M"]] for l in [1, 0]])
out["sex_label_fisher"] = {"table_rows_T1D_NEG_cols_F_M": tab.tolist(),
                           "odds_ratio": float(stats.fisher_exact(tab)[0]), "p": float(stats.fisher_exact(tab)[1])}
for g in ["CTRL", "FDR", "SDR"]:
    t2 = np.array([[((sex == s) & (grp == gg)).sum() for s in ["F", "M"]] for gg in ["T1D", g]])
    out[f"sex_fisher_T1D_vs_{g}"] = {"table": t2.tolist(), "p": float(stats.fisher_exact(t2)[1])}

# ---------- age ----------
out["age_missing"] = int(np.isnan(age).sum())
with open(os.path.join(RES, "D02_meta_age_by_group.tsv"), "w") as fh:
    fh.write("group\tn\tn_missing\tmean\tsd\tmin\tp05\tq25\tmedian\tq75\tp95\tmax\tn_lt10\tn_10_15\tn_15_20\tn_20_30\tn_30_40\tn_ge40\n")
    for g in GROUPS + ["ALL_NEG", "ALL"]:
        sel = (grp == g) if g in GROUPS else ((y == 0) if g == "ALL_NEG" else np.ones(N, bool))
        a = age[sel]; a = a[~np.isnan(a)]
        bins = [(a < 10).sum(), ((a >= 10) & (a < 15)).sum(), ((a >= 15) & (a < 20)).sum(),
                ((a >= 20) & (a < 30)).sum(), ((a >= 30) & (a < 40)).sum(), (a >= 40).sum()]
        q = np.percentile(a, [0, 5, 25, 50, 75, 95, 100])
        fh.write(f"{g}\t{int(sel.sum())}\t{int(sel.sum()) - len(a)}\t{a.mean():.2f}\t{a.std(ddof=1):.2f}\t" +
                 "\t".join(f"{v:.2f}" for v in q) + "\t" + "\t".join(str(int(b)) for b in bins) + "\n")


def auc_younger_positive(a_pos, a_neg):
    # AUC for score = -age (younger => predicted positive)
    yy = np.r_[np.ones(len(a_pos)), np.zeros(len(a_neg))]
    return roc_auc_score(yy, -np.r_[a_pos, a_neg])


rng = np.random.default_rng(SEED)
age_sep = []
for g in ["ALL_NEG", "CTRL", "FDR", "SDR"]:
    neg = (y == 0) if g == "ALL_NEG" else (grp == g)
    ap, an = age[(y == 1)], age[neg]
    auc = auc_younger_positive(ap, an)
    boots = []
    for b in range(2000):
        bp = rng.choice(ap, len(ap)); bn = rng.choice(an, len(an))
        boots.append(auc_younger_positive(bp, bn))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    # overlap metrics
    t_lo, t_hi = ap.min(), ap.max()
    t5, t95 = np.percentile(ap, [5, 95])
    frac_neg_in_T1D_range = float(((an >= t_lo) & (an <= t_hi)).mean())
    frac_neg_in_T1D_p5_95 = float(((an >= t5) & (an <= t95)).mean())
    frac_T1D_in_neg_range = float(((ap >= an.min()) & (ap <= an.max())).mean())
    edges = np.arange(0, max(ap.max(), an.max()) + 2, 1.0)
    hp = np.histogram(ap, edges)[0] / len(ap); hn = np.histogram(an, edges)[0] / len(an)
    ovl = float(np.minimum(hp, hn).sum())
    mw = stats.mannwhitneyu(ap, an, alternative="two-sided")
    age_sep.append(dict(comparison=f"T1D_vs_{g}", n_pos=len(ap), n_neg=len(an),
                        auc_younger_is_positive=auc, auc_boot95_lo=lo, auc_boot95_hi=hi,
                        mannwhitney_p=float(mw.pvalue),
                        frac_neg_within_T1D_minmax=frac_neg_in_T1D_range,
                        frac_neg_within_T1D_p5_p95=frac_neg_in_T1D_p5_95,
                        frac_T1D_within_neg_minmax=frac_T1D_in_neg_range,
                        hist_overlap_coef_1yr=ovl))

# cross-validated flexible models (age; age+sex) -- metadata-only covariate baselines
rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=20, random_state=SEED)
sex_onehot = np.c_[(sex == "M").astype(float), (sex == "").astype(float)]  # F reference; explicit missing indicator
Xage = age.reshape(-1, 1)


def cv_auc(make_model, X, yv, mask=None):
    if mask is not None:
        X, yv = X[mask], yv[mask]
    aucs = []
    preds = np.zeros(len(yv))
    for r, (tr, te) in enumerate(rskf.split(X, yv)):
        mdl = make_model(); mdl.fit(X[tr], yv[tr]); preds[te] = mdl.predict_proba(X[te])[:, 1]
        if (r + 1) % 5 == 0:
            aucs.append(roc_auc_score(yv, preds)); preds = np.zeros(len(yv))
    return float(np.mean(aucs)), float(np.min(aucs)), float(np.max(aucs))


lin = lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
spl = lambda: make_pipeline(SplineTransformer(n_knots=6, degree=3, extrapolation="linear"), StandardScaler(),
                            LogisticRegression(C=1.0, max_iter=5000))
cvres = {}
for g in ["ALL_NEG", "CTRL", "FDR", "SDR"]:
    mask = np.ones(N, bool) if g == "ALL_NEG" else ((y == 1) | (grp == g))
    cvres[f"T1D_vs_{g}"] = {
        "age_linear_logit": cv_auc(lin, Xage, y, mask),
        "age_spline_logit": cv_auc(spl, Xage, y, mask),
        "age_spline_plus_sex": cv_auc(lambda: make_pipeline(
            __import__("sklearn.compose", fromlist=["ColumnTransformer"]).ColumnTransformer(
                [("s", SplineTransformer(n_knots=6, degree=3, extrapolation="linear"), [0]), ("p", "passthrough", [1, 2])]),
            StandardScaler(), LogisticRegression(max_iter=5000)), np.c_[Xage, sex_onehot], y, mask),
    }
for a in age_sep:
    c = cvres[a["comparison"]]
    a["cv_auc_age_linear(mean,min,max over 20x5fold)"] = c["age_linear_logit"]
    a["cv_auc_age_spline"] = c["age_spline_logit"]
    a["cv_auc_age_spline_plus_sex"] = c["age_spline_plus_sex"]
with open(os.path.join(RES, "D02_meta_age_separation.tsv"), "w") as fh:
    ks = list(age_sep[0].keys())
    fh.write("\t".join(ks) + "\n")
    for a in age_sep:
        fh.write("\t".join(str(round(a[k], 4)) if isinstance(a[k], float) else str(a[k]) for k in ks) + "\n")
out["age_separation"] = age_sep
# age-matched subset feasibility: T1D vs negatives within T1D p5-p95 age window
t5, t95 = np.percentile(age[y == 1], [5, 95])
win = (age >= t5) & (age <= t95)
out["age_window_T1D_p5_p95"] = [float(t5), float(t95)]
out["n_in_window_by_group"] = {g: int((win & (grp == g)).sum()) for g in GROUPS}
out["auc_age_within_window_T1D_vs_allneg"] = float(auc_younger_positive(age[win & (y == 1)], age[win & (y == 0)]))

# ---------- HLA token inventory ----------
SPECIAL = {"NA", "9901", ""}
hla_tokens = {}
inv_rows = []
row_allempty = np.zeros(N, bool)
nonempty_field = np.zeros((N, len(LOCI)), bool)
for li, L in enumerate(LOCI):
    vals = [m[L] for m in M]
    n_field_empty = sum(1 for v in vals if v == "")
    ntok = Counter()
    tokcls = Counter()
    toks_all = []
    digit_len = Counter()
    for r, v in enumerate(vals):
        if v == "":
            toks_all.append(None); continue
        nonempty_field[r, li] = True
        t = v.split(";")
        ntok[len(t)] += 1
        toks_all.append(t)
        for x in t:
            if x == "NA": tokcls["NA"] += 1
            elif x == "9901": tokcls["9901"] += 1
            elif x == "": tokcls["empty_token"] += 1
            elif x.isdigit():
                tokcls["code"] += 1; digit_len[len(x)] += 1
            else:
                tokcls["nonnumeric_other"] += 1
    hla_tokens[L] = toks_all
    codes = Counter(x for t in toks_all if t for x in t if x not in SPECIAL)
    inv_rows.append(dict(locus=L, n_rows=N, n_field_empty=n_field_empty, tokens_per_field=dict(ntok),
                         n_NA=tokcls["NA"], n_9901=tokcls["9901"], n_empty_token=tokcls["empty_token"],
                         n_code=tokcls["code"], n_nonnumeric_other=tokcls["nonnumeric_other"],
                         code_digit_lengths=dict(sorted(digit_len.items())), n_distinct_codes=len(codes),
                         top_codes=", ".join(f"{k}:{v}" for k, v in codes.most_common(8)),
                         rows_with_any_NA=sum(1 for t in toks_all if t and "NA" in t),
                         rows_with_9901_9901=sum(1 for t in toks_all if t == ["9901", "9901"])))
row_allempty = ~nonempty_field.any(1)
with open(os.path.join(RES, "D02_meta_hla_token_inventory.tsv"), "w") as fh:
    ks = list(inv_rows[0].keys())
    fh.write("\t".join(ks) + "\n")
    for r in inv_rows:
        fh.write("\t".join(str(r[k]) for k in ks) + "\n")
out["hla_rows_all_loci_empty"] = int(row_allempty.sum())
out["hla_rows_all_loci_empty_by_group"] = {g: int((row_allempty & (grp == g)).sum()) for g in GROUPS}
out["hla_rows_partial_empty"] = int((nonempty_field.any(1) & ~nonempty_field.all(1)).sum())
# missingness (NA token) by group
na_by_group = {}
for L in LOCI:
    na_by_group[L] = {g: int(sum(1 for r in range(N) if grp[r] == g and hla_tokens[L][r] and "NA" in hla_tokens[L][r])) for g in GROUPS}
out["hla_rows_with_NA_token_by_locus_group"] = na_by_group


# ---------- decoding (documented, unverified) ----------
def decode(x):
    """'301'->('03','01'); '1501'->('15','01'); special/other -> None. Assumes leading zero of the
    2-digit allele group was dropped. UNVERIFIED interpretation."""
    if x in SPECIAL or not x.isdigit() or len(x) not in (3, 4):
        return None
    return (x[:-2].zfill(2), x[-2:])


def toks(L, r):
    t = hla_tokens[L][r]
    if t is None:
        return [None, None]
    return t if len(t) == 2 else (t + [None, None])[:2]


def carrier(L, r, pred):
    """1 carrier (any decodable allele satisfies pred); 0 non-carrier (both alleles decodable, none satisfy);
    -1 unknown."""
    t = toks(L, r)
    d = [decode(x) if x is not None else None for x in t]
    if any(dd is not None and pred(dd) for dd in d):
        return 1
    if all(dd is not None for dd in d):
        return 0
    return -1


MARKERS = {
    "DR3(DRB1*03:01)": ("DRB1", lambda d: d == ("03", "01")),
    "DR3_any(DRB1*03)": ("DRB1", lambda d: d[0] == "03"),
    "DR4_any(DRB1*04)": ("DRB1", lambda d: d[0] == "04"),
    "DR4_highrisk(DRB1*04:01/02/04/05)": ("DRB1", lambda d: d[0] == "04" and d[1] in ("01", "02", "04", "05")),
    "DQ8(DQB1*03:02)": ("DQB1", lambda d: d == ("03", "02")),
    "DQ2(DQB1*02:01)": ("DQB1", lambda d: d == ("02", "01")),
    "DQA1*05:01": ("DQA1", lambda d: d == ("05", "01")),
    "DQA1*03:01": ("DQA1", lambda d: d == ("03", "01")),
    "DQB1*06:02(protective)": ("DQB1", lambda d: d == ("06", "02")),
    "DRB1*15:01": ("DRB1", lambda d: d == ("15", "01")),
}
mk = {name: np.array([carrier(L, r, f) for r in range(N)]) for name, (L, f) in MARKERS.items()}


def both(a, b):
    return np.where((a == 1) & (b == 1), 1, np.where((a == 0) | (b == 0), 0, -1))


mk["DR3/DR4_any(both carried)"] = both(mk["DR3_any(DRB1*03)"], mk["DR4_any(DRB1*04)"])
mk["DQ2/DQ8(both carried)"] = both(mk["DQ2(DQB1*02:01)"], mk["DQ8(DQB1*03:02)"])
mk["DQ2.5_unphased(DQA1*05:01+DQB1*02:01)"] = both(mk["DQA1*05:01"], mk["DQ2(DQB1*02:01)"])
mk["DQ8.1_unphased(DQA1*03:01+DQB1*03:02)"] = both(mk["DQA1*03:01"], mk["DQ8(DQB1*03:02)"])
with open(os.path.join(RES, "D02_meta_hla_markers_by_group.tsv"), "w") as fh:
    fh.write("marker\tgroup\tn\tcarrier\tnoncarrier\tunknown\tfrac_carrier_among_known\tfisher_p_vs_T1D\todds_ratio_T1D_vs_group\n")
    for name, v in mk.items():
        for g in GROUPS + ["ALL_NEG"]:
            sel = (grp == g) if g in GROUPS else (y == 0)
            c, nc, u = int(((v == 1) & sel).sum()), int(((v == 0) & sel).sum()), int(((v == -1) & sel).sum())
            if g != "T1D":
                tc, tn = int(((v == 1) & (y == 1)).sum()), int(((v == 0) & (y == 1)).sum())
                orr, p = stats.fisher_exact([[tc, tn], [c, nc]])
                ps, os_ = f"{p:.3g}", f"{orr:.2f}"
            else:
                ps, os_ = "", ""
            fh.write(f"{name}\t{g}\t{int(sel.sum())}\t{c}\t{nc}\t{u}\t{c / max(c + nc, 1):.3f}\t{ps}\t{os_}\n")

# ---------- 9901 semantic consistency: DRB3/4/5 presence vs DRB1 haplotype group ----------
DR52 = {"03", "11", "12", "13", "14"}; DR53 = {"04", "07", "09"}; DR51 = {"15", "16"}
cons = {}
for L, grpset in [("DRB3", DR52), ("DRB4", DR53), ("DRB5", DR51)]:
    tabc = Counter()
    for r in range(N):
        d1 = [decode(x) if x else None for x in toks("DRB1", r)]
        t = toks(L, r)
        if any(dd is None for dd in d1) or any(x is None for x in t):
            tabc["unevaluable"] += 1; continue
        expected = sum(dd[0] in grpset for dd in d1)
        observed_present = sum(1 for x in t if x not in ("9901", "NA"))
        n_na = sum(1 for x in t if x == "NA")
        tabc[f"expected{expected}_observedNon9901nonNA{observed_present}_NA{n_na}"] += 1
    cons[L] = dict(sorted(tabc.items()))
out["hla_9901_consistency"] = cons
with open(os.path.join(RES, "D02_meta_hla_9901_consistency.json"), "w") as fh:
    json.dump(cons, fh, indent=1)

# ---------- HLA-marker-only covariate baseline (CV) ----------
mnames = ["DR3_any(DRB1*03)", "DR4_any(DRB1*04)", "DQ8(DQB1*03:02)", "DQ2(DQB1*02:01)", "DQB1*06:02(protective)",
          "DR3/DR4_any(both carried)", "DQ2/DQ8(both carried)"]
Xh = np.column_stack([np.c_[(mk[n] == 1).astype(float), (mk[n] == -1).astype(float)] for n in mnames])
out["cv_auc_hla_markers_T1D_vs_allneg"] = cv_auc(lin, Xh, y)
out["cv_auc_hla_markers_T1D_vs_CTRL"] = cv_auc(lin, Xh, y, (y == 1) | (grp == "CTRL"))
out["cv_auc_hla_markers_T1D_vs_FDR"] = cv_auc(lin, Xh, y, (y == 1) | (grp == "FDR"))
Xahs = np.c_[Xage, sex_onehot, Xh]
from sklearn.compose import ColumnTransformer
ahs = lambda: make_pipeline(ColumnTransformer([("s", SplineTransformer(n_knots=6, degree=3, extrapolation="linear"), [0]),
                                               ("p", "passthrough", list(range(1, Xahs.shape[1])))]),
                            StandardScaler(), LogisticRegression(max_iter=5000))
out["cv_auc_age_sex_hla_T1D_vs_allneg"] = cv_auc(ahs, Xahs, y)
out["cv_auc_age_sex_hla_T1D_vs_CTRL"] = cv_auc(ahs, Xahs, y, (y == 1) | (grp == "CTRL"))
out["cv_note"] = "Repeated stratified 5-fold CV (20 repeats, seed 20261210); AUC computed on pooled out-of-fold predictions per repeat; reported (mean, min, max) over repeats. Repertoire-level; no group/family structure available -> may be optimistic if relatives share covariates. Unknown HLA carrier status encoded with explicit indicator, not imputed."

# per-repertoire covariate table for later analyses (metadata-derived, contains labels; kept in work dir)
with open("/workspace/work/statistics/d02_covariates.tsv", "w") as fh:
    cols = list(mk.keys())
    fh.write("row\trepertoire_id\tlabel_positive\tstudy_group\tsex\tage\thla_all_empty\t" + "\t".join(cols) + "\n")
    for r in range(N):
        fh.write(f"{r}\t{M[r]['repertoire_id']}\t{y[r]}\t{grp[r]}\t{sex[r] or 'EMPTY'}\t{age[r]}\t{int(row_allempty[r])}\t" +
                 "\t".join(str(int(mk[c][r])) for c in cols) + "\n")

out["end"] = datetime.datetime.now().isoformat(timespec="seconds")
out["seconds"] = time.time() - T0
with open(os.path.join(RES, "D02_meta_audit.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if k not in ("hla_rows_with_NA_token_by_locus_group",)}, indent=1, default=float))
