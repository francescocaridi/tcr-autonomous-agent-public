"""Shared helpers for C2 (V4 DS8, D4): metadata, covariates, HLA markers, strata, folds, incidence matrix."""
import csv
import os

import numpy as np
from scipy import stats
from sklearn.model_selection import StratifiedGroupKFold

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
CACHE = os.path.join(WORK, "c2_cache")
LOCI = ["A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"]
SEED = 20261205
GROUPS4 = ["CTRL", "SDR", "FDR", "T1D"]


def load_meta():
    with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
        meta = list(csv.DictReader(fh))
    with open(os.path.join(RES, "c1_repertoire_summary.tsv"), newline="") as fh:
        summ = list(csv.DictReader(fh, delimiter="\t"))
    assert [m["repertoire_id"] for m in meta] == [s["repertoire_id"] for s in summ]
    return meta, summ


def parse(field):
    f = field.strip()
    if f == "":
        return None
    return tuple(None if t == "NA" else int(t) for t in f.split(";"))


def parse_hla(meta):
    return [{L: parse(m[L]) for L in LOCI} for m in meta]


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


MARKERS = {
    "DQB1_0302": lambda h: carriage(h, "DQB1", lambda a: a == 302),
    "DQB1_0201": lambda h: carriage(h, "DQB1", lambda a: a == 201),
    "DQB1_0602": lambda h: carriage(h, "DQB1", lambda a: a == 602),
    "DRB1_03": lambda h: carriage(h, "DRB1", lambda a: 300 <= a < 400),
    "DRB1_04": lambda h: carriage(h, "DRB1", lambda a: 400 <= a < 500),
    "DRB1_15": lambda h: carriage(h, "DRB1", lambda a: 1500 <= a < 1600),
    "DQ2.5_DQ8": lambda h: AND(carriage(h, "DQB1", lambda a: a == 201), carriage(h, "DQB1", lambda a: a == 302)),
    "DR3_DR4": lambda h: AND(carriage(h, "DRB1", lambda a: 300 <= a < 400),
                             carriage(h, "DRB1", lambda a: 400 <= a < 500)),
}


def marker_calls(hla):
    """dict marker -> float array: 1 carrier, 0 non-carrier, nan undetermined."""
    out = {}
    for name, fn in MARKERS.items():
        out[name] = np.array([np.nan if (v := fn(h)) is None else float(v) for h in hla])
    return out


def allele_carriage(hla, min_carriers=10):
    """All (locus, allele token) with >= min_carriers carriers; float arrays 1/0/nan."""
    out = {}
    for L in LOCI:
        toks = sorted({a for h in hla if h[L] is not None for a in h[L] if a is not None})
        for t in toks:
            arr = np.array([np.nan if (v := carriage(h, L, lambda a, t=t: a == t)) is None else float(v)
                            for h in hla])
            if np.nansum(arr) >= min_carriers:
                out[f"{L}*{t}"] = arr
    return out


def hla_dq_group(hla):
    g = []
    for h in hla:
        c302 = carriage(h, "DQB1", lambda a: a == 302)
        c201 = carriage(h, "DQB1", lambda a: a == 201)
        c602 = carriage(h, "DQB1", lambda a: a == 602)
        if c302 is None or c201 is None:
            g.append("undetermined")
        elif c302 and c201:
            g.append("201&302")
        elif c302:
            g.append("302only")
        elif c201:
            g.append("201only")
        elif c602:
            g.append("neither_602")
        else:
            g.append("neither_no602")
    return np.array(g)


def basic(meta, summ):
    y = np.array([m["label_positive"] == "True" for m in meta])
    grp = np.array([m["study_group_description"] for m in meta])  # DESCRIPTIVE ONLY, never a feature
    age = np.array([float(m["age"]) for m in meta])
    n_rows = np.array([int(s["n_rows"]) for s in summ])
    return y, grp, age, n_rows


def age_band(age):
    return np.digitize(age, [18.0, 30.0])  # 0: <18, 1: 18-<30, 2: >=30


def covariates(meta, summ, hla):
    age = np.array([float(m["age"]) for m in meta])
    sex = np.array([m["sex"] for m in meta])
    cols = {
        "age": age, "age2": age ** 2, "log_age": np.log(age),
        "sex_F": (sex == "F").astype(float), "sex_missing": (sex == "").astype(float),
        "log10_n_rows": np.log10([float(s["n_rows"]) for s in summ]),
        "log10_total_templates": np.log10([float(s["total_templates"]) for s in summ]),
        "frac_templates_eq1": np.array([float(s["frac_templates_eq1"]) for s in summ]),
        "batch_nonprod_gt_0.01": np.array([float(s["frac_nonproductive_like"]) > 0.01 for s in summ], float),
        "hla_all_empty": np.array([all(h[L] is None for L in LOCI) for h in hla], float),
        "DQB1_undetermined": np.array([h["DQB1"] is None or any(a is None for a in h["DQB1"]) for h in hla], float),
        "DRB1_undetermined": np.array([h["DRB1"] is None or any(a is None for a in h["DRB1"]) for h in hla], float),
    }
    for k, v in marker_calls(hla).items():
        cols[k] = np.nan_to_num(v, nan=0.0)
    names = list(cols)
    return np.column_stack([cols[k] for k in names]), names


def make_groups(meta, as_string=False):
    ids = [m["repertoire_id"] for m in meta]
    pos = {r: i for i, r in enumerate(ids)}
    with open(os.path.join(RES, "c1_relatedness_top_pairs.tsv"), newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))[:3]
    pairs = [(pos[r["rep_i"]], pos[r["rep_j"]]) for r in rows]
    if as_string:
        g = np.array(ids, dtype=object)
        for i, j in pairs:
            g[j] = g[i]
        return g, pairs
    g = np.arange(len(ids))
    for i, j in pairs:
        g[j] = g[i]
    return g, pairs


def make_folds(y, groups, seed, n_splits=5, subset=None):
    n = len(y)
    fold = np.full(n, -1, int)
    ii = np.arange(n) if subset is None else np.flatnonzero(subset)
    sgkf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for k, (tr, te) in enumerate(sgkf.split(np.zeros(len(ii)), y[ii], groups[ii])):
        fold[ii[te]] = k
    return fold


class Incidence:
    """Column-grouped presence lists: idx (int64 repertoire rows), starts, cnt."""

    def __init__(self, idx, cnt, key=None, length=None, nrep=908):
        self.idx = idx
        self.cnt = cnt.astype(np.int64)
        self.starts = np.zeros(len(cnt), np.int64)
        np.cumsum(self.cnt[:-1], out=self.starts[1:])
        self.key = key
        self.length = length
        self.nrep = nrep
        self.ncol = len(cnt)

    @classmethod
    def load(cls):
        z = np.load(os.path.join(CACHE, "c2_incidence_ge5.npz"))
        return cls(z["idx"].astype(np.int64), z["col_count"], z["col_key"], z["col_len"]), z["n_rows"], z["rep_ids"]

    def colsum(self, w):
        """w: int16 per-repertoire weights -> int16/int32 per-column sums."""
        return np.add.reduceat(w[self.idx], self.starts)

    def hits(self, cols):
        if len(cols) == 0:
            return np.zeros(self.nrep, np.int64)
        segs = [self.idx[self.starts[c]:self.starts[c] + self.cnt[c]] for c in cols]
        return np.bincount(np.concatenate(segs), minlength=self.nrep)

    def presence(self, cols):
        """dense bool matrix [len(cols), nrep]."""
        P = np.zeros((len(cols), self.nrep), bool)
        for r, c in enumerate(cols):
            P[r, self.idx[self.starts[c]:self.starts[c] + self.cnt[c]]] = True
        return P

    def thin(self, keep_prob, rng, min_inc=5):
        keep = rng.random(self.idx.shape[0]) < keep_prob[self.idx]
        newcnt = np.add.reduceat(keep.astype(np.int32), self.starts)
        colkeep = newcnt >= min_inc
        keep &= np.repeat(colkeep, self.cnt)
        sub = Incidence(self.idx[keep], newcnt[colkeep],
                        None if self.key is None else self.key[colkeep],
                        None if self.length is None else self.length[colkeep], self.nrep)
        sub.parent_col = np.flatnonzero(colkeep)
        return sub


def hyper_tables(N, K, nmax):
    """TU[n,a] = P(X>=a), TD[n,a] = P(X<=a), X~Hypergeom(N total, K positives, n draws)."""
    n = np.arange(nmax + 1)[:, None]
    a = np.arange(K + 1)[None, :]
    TU = stats.hypergeom.sf(a - 1, N, K, n)
    TD = stats.hypergeom.cdf(a, N, K, n)
    TU = np.where(a <= n, TU, 0.0)
    TD = np.where(a <= n, TD, 1.0)
    return TU, TD


def cmh_EV(inc, strata, y, include=None):
    """Stratified expectation/variance (exact finite population) of #positives per column.
    strata: int array per repertoire; include: bool mask of repertoires used (others weight 0)."""
    if include is None:
        include = np.ones(len(y), bool)
    E = np.zeros(inc.ncol)
    V = np.zeros(inc.ncol)
    for s in np.unique(strata[include]):
        m = include & (strata == s)
        Ns = int(m.sum())
        ps = y[m].mean()
        if Ns < 2 or ps in (0.0, 1.0):
            continue
        ns = inc.colsum(m.astype(np.int16)).astype(np.float64)
        E += ns * ps
        V += ns * ps * (1 - ps) * (Ns - ns) / (Ns - 1)
    return E, V


def auc(y, s):
    y = np.asarray(y, bool)
    r = stats.rankdata(s)
    n1 = y.sum()
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
