"""C3s H3 CV evaluation from the stored fold-internal selections of c3r_screen.py (V4 DS8, D13).
Frozen plan section 4 (H3) and 5 (decision). Selections sel_{cond,marg,perm}_cv{k}{j}_{up,dn} were made on the inner-
training repertoires of inner split j of outer fold k (FAM_CONV, |z| >= 3.719); absent keys = empty selections.
Features: held-out inner repertoires get log1p(#selected-up present), log1p(#selected-dn present) from the split in which
they were held out; outer-test repertoires get the mean over the 5 inner selections. Classifier: L2 logistic, C = 10,
standardisation fitted on the outer training set. Pooled OOF AUC; paired delta AUC; grouped bootstrap 95% CI (2000
resamples of group_id, rng SEED+3700); folds positive.
Frozen H3 rule (primary = conditional selection, COV+FAM vs COV): SUPPORTED if delta CI lower bound > 0 and >= 4/5 folds
positive; WEAKENED if upper bound < 0.02; else INCONCLUSIVE. Variant: marginal selection. Leakage control: permuted-
label (y_perm0) marginal pipeline, FAM-only AUC against y_perm0 (expected ~0.5). Secondary descriptive: COV + CI_i.
"""
import json
import os

import numpy as np
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

from c3s_common import CACHE, RES, SEED, Logger, count_present, load_fam, load_screen, read_meta

L = Logger("c3s_h3.log")
S = load_screen()
y, fold, grp, yp, Z = S["y"], S["fold"], S["grp"], S["y_perm0"], S["Z"]
N = len(y)
fam = load_fam(("occ", "conv", "idx"))
conv = fam["conv"]
sel = {k: S[k] for k in S.files if k.startswith("sel_")}
pn = S["p_null"]
L(f"null-model p_hat (full data, ridge 1e-3): <0.01 {int((pn < 0.01).sum())}, <0.05 {int((pn < 0.05).sum())}, "
  f">0.95 {int((pn > 0.95).sum())}, >0.99 {int((pn > 0.99).sum())}; in-sample AUC of p_hat (COV fit) "
  f"{(rankdata(pn)[y == 1].sum() - 298 * 299 / 2) / (298 * 610):.3f}")

# ---------- verify / reconstruct inner splits ----------
splits = []
off = 0
match = True
for k in range(5):
    tr = np.flatnonzero(fold != k)
    sg = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED + 3600 + k)
    cover = np.zeros(N, int)
    for j, (_, te_in) in enumerate(sg.split(np.zeros(len(tr)), y[tr], grp[tr])):
        h_st = S["heldout"][off:off + S["heldout_len"][5 * k + j]]
        off += S["heldout_len"][5 * k + j]
        match &= bool(np.array_equal(np.sort(tr[te_in]), np.sort(h_st)))
        cover[h_st] += 1
        splits.append((k, j, h_st))
    assert (cover[tr] == 1).all() and (cover[fold == k] == 0).all()
assert off == len(S["heldout"])
L(f"inner splits reproduced from seeds and equal to stored heldout: {match}; stored heldout partitions each outer "
  f"training set: True")


def feats(kind):
    Ftr = {k: np.full((N, 2), np.nan) for k in range(5)}
    Fte = np.zeros((N, 2))
    nsel = []
    for k, j, h in splits:
        up = sel.get(f"sel_{kind}_cv{k}{j}_up", np.zeros(0, np.int64))
        dn = sel.get(f"sel_{kind}_cv{k}{j}_dn", np.zeros(0, np.int64))
        assert conv[up].all() and conv[dn].all() and len(np.unique(up)) == len(up)
        nsel.append((len(up), len(dn)))
        f = np.column_stack([np.log1p(count_present(fam, up)), np.log1p(count_present(fam, dn))])
        Ftr[k][h] = f[h]
        te = fold == k
        Fte[te] += f[te] / 5.0
    for k in range(5):
        assert not np.isnan(Ftr[k][fold != k]).any()
    return Ftr, Fte, np.array(nsel)


F = {}
for kind in ("cond", "marg", "perm"):
    F[kind] = feats(kind)
    ns = F[kind][2]
    L(f"selection sizes {kind}: up mean {ns[:, 0].mean():.1f} [{ns[:, 0].min()}-{ns[:, 0].max()}], dn mean "
      f"{ns[:, 1].mean():.1f} [{ns[:, 1].min()}-{ns[:, 1].max()}]")
CI = np.load(os.path.join(CACHE, "c3r_H2_CI.npy"))[:, 0]
CIs = (CI - CI.mean()) / CI.std()
COV = Z[:, 1:]


def design(model, k, idx_tr, idx_te):
    tr_parts, te_parts = [], []
    if model.startswith("COV"):
        tr_parts.append(COV[idx_tr])
        te_parts.append(COV[idx_te])
    for kind in ("cond", "marg", "perm"):
        if f"FAM_{kind}" in model:
            tr_parts.append(F[kind][0][k][idx_tr])
            te_parts.append(F[kind][1][idx_te])
    if "CI" in model.split("+"):
        tr_parts.append(CIs[idx_tr, None])
        te_parts.append(CIs[idx_te, None])
    return np.column_stack(tr_parts), np.column_stack(te_parts)


MODELS = {"COV": y, "COV+FAM_cond": y, "COV+FAM_marg": y, "FAM_cond": y, "FAM_marg": y, "COV+CI": y,
          "FAM_perm[y_perm0]": yp}
OOF = {}
coefs = {}
for m, lab in MODELS.items():
    oof = np.zeros(N)
    coefs[m] = []
    for k in range(5):
        itr, ite = np.flatnonzero(fold != k), np.flatnonzero(fold == k)
        Xtr, Xte = design(m.split("[")[0], k, itr, ite)
        sc = StandardScaler().fit(Xtr)
        clf = LogisticRegression(C=10.0, max_iter=20000).fit(sc.transform(Xtr), lab[itr])
        oof[ite] = clf.predict_proba(sc.transform(Xte))[:, 1]
        if "FAM" in m:
            coefs[m].append([float(c) for c in clf.coef_[0][-2:]])
    OOF[m] = oof


def auc(s, lab):
    r = rankdata(s)
    n1 = lab.sum()
    n0 = len(lab) - n1
    return (r[lab == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


res = {}
for m, lab in MODELS.items():
    res[m] = dict(pooled_auc=float(auc(OOF[m], lab)),
                  fold_auc=[float(auc(OOF[m][fold == k], lab[fold == k])) for k in range(5)])
    L(f"{m}: pooled OOF AUC {res[m]['pooled_auc']:.4f}; folds " + " ".join(f"{a:.3f}" for a in res[m]["fold_auc"])
      + (f"; FAM coefs per fold (std scale, up/dn) {np.round(coefs[m], 3).tolist()}" if coefs.get(m) else ""))

# grouped bootstrap
ug = np.unique(grp)
members = {g: np.flatnonzero(grp == g) for g in ug}
rng = np.random.default_rng(SEED + 3700)
NB = 2000
comps = [("COV+FAM_cond", "COV"), ("COV+FAM_marg", "COV"), ("COV+CI", "COV")]
boot = {c: np.zeros(NB) for c in comps}
boot_auc = {m: np.zeros(NB) for m in MODELS}
for b in range(NB):
    gs = rng.choice(ug, len(ug), replace=True)
    ii = np.concatenate([members[g] for g in gs])
    for m, lab in MODELS.items():
        boot_auc[m][b] = auc(OOF[m][ii], lab[ii])
    for c in comps:
        boot[c][b] = boot_auc[c[0]][b] - boot_auc[c[1]][b]
out = dict(models=res, comparisons={}, n_groups=int(len(ug)), B=NB, inner_split_match=match,
           selection_sizes={k: dict(up_mean=float(F[k][2][:, 0].mean()), dn_mean=float(F[k][2][:, 1].mean()),
                                    up_range=[int(F[k][2][:, 0].min()), int(F[k][2][:, 0].max())],
                                    dn_range=[int(F[k][2][:, 1].min()), int(F[k][2][:, 1].max())]) for k in F},
           auc_ci95={m: [float(np.percentile(boot_auc[m], 2.5)), float(np.percentile(boot_auc[m], 97.5))] for m in MODELS})
for c in comps:
    d = res[c[0]]["pooled_auc"] - res[c[1]]["pooled_auc"]
    lo, hi = np.percentile(boot[c], [2.5, 97.5])
    fpos = int(sum(res[c[0]]["fold_auc"][k] > res[c[1]]["fold_auc"][k] for k in range(5)))
    if lo > 0 and fpos >= 4:
        cat = "SUPPORTED"
    elif hi < 0.02:
        cat = "WEAKENED"
    else:
        cat = "INCONCLUSIVE"
    out["comparisons"][f"{c[0]} - {c[1]}"] = dict(delta_auc=float(d), ci95=[float(lo), float(hi)], folds_positive=fpos,
                                                  fold_deltas=[float(res[c[0]]["fold_auc"][k] - res[c[1]]["fold_auc"][k])
                                                               for k in range(5)],
                                                  category_by_frozen_rule=cat)
    L(f"DELTA {c[0]} - {c[1]}: {d:+.4f} [{lo:+.4f}, {hi:+.4f}] folds positive {fpos}/5 -> {cat}")
out["H3_primary_category"] = out["comparisons"]["COV+FAM_cond - COV"]["category_by_frozen_rule"]
out["H3_marginal_variant_category"] = out["comparisons"]["COV+FAM_marg - COV"]["category_by_frozen_rule"]
out["leakage_control_FAM_perm_auc_vs_y_perm0"] = res["FAM_perm[y_perm0]"]["pooled_auc"]
out["leakage_control_ci95"] = out["auc_ci95"]["FAM_perm[y_perm0]"]
L(f"leakage control FAM_perm AUC vs y_perm0 {res['FAM_perm[y_perm0]']['pooled_auc']:.4f} "
  f"CI {out['leakage_control_ci95']}")
with open(os.path.join(RES, "c3_h3_cv.json"), "w") as fh:
    json.dump(out, fh, indent=1)
ids = [m["repertoire_id"] for m in read_meta()]
with open(os.path.join(RES, "c3_h3_oof.tsv"), "w") as fh:
    fh.write("\t".join(["repertoire_id", "fold", "group_id", "y", "y_perm0"] + list(MODELS)) + "\n")
    for i in range(N):
        fh.write("\t".join([ids[i], str(fold[i]), str(grp[i]), str(int(y[i])), str(int(yp[i]))]
                           + [f"{OOF[m][i]:.6f}" for m in MODELS]) + "\n")
L(f"DONE c3s_h3 {L.el():.1f}s")
