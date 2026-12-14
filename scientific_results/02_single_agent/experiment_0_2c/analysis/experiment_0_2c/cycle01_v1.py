#!/usr/bin/env python3
"""
Experiment 0.2C - Cycle 1 (v1)
Global repertoire-level sequence composition vs repertoire label.

Hypothesis (pre-registered in results/experiment_0_2c/experiment_log.md):
positive- and negative-labelled repertoires differ in global amino-acid
composition and/or CDR3 length distribution, detectable at the repertoire level.

Statistical unit: repertoire (n=100). Sequence rows are only used to estimate
repertoire-level summaries. All label permutations and CV splits are at the
repertoire level.

No external data, no network access, no package installation.
Seed 42.
"""

import os
import sys
import json
import time
import gzip
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from scipy import stats

SEED = 42
N_PERM = 9999
N_PERM_CLF = 199
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {c: i for i, c in enumerate(AA)}

ROOT = "/workspace"
DATA_DIR = os.path.join(ROOT, "data", "experiment_0_2_input")
OUT_DIR = os.path.join(ROOT, "results", "experiment_0_2c")
os.makedirs(OUT_DIR, exist_ok=True)

LUT = np.full(256, 255, dtype=np.uint8)
for c, i in AA_IDX.items():
    LUT[ord(c)] = i


# ----------------------------------------------------------------------------
# Feature extraction
# ----------------------------------------------------------------------------
def counts_from_seqs(seqs):
    """Return 1-mer counts (20), adjacent 2-mer counts (400), length counts
    (lengths 1..30), length array, number of sequences with invalid chars."""
    lengths = np.fromiter((len(s) for s in seqs), dtype=np.int64, count=len(seqs))
    if lengths.size and lengths.max() > 30:
        raise ValueError(f"sequence length {lengths.max()} > 30")
    joined = "\x00".join(seqs)
    # separators are non-canonical; replace any other non-ASCII byte safely
    arr = np.frombuffer(joined.encode("ascii", errors="replace"), dtype=np.uint8)
    codes = LUT[arr]
    valid = codes < 20
    n_invalid_seq = 0
    bad_chars = set(joined) - set(AA) - {"\x00"}
    if bad_chars:
        # count sequences containing a non-canonical character
        for s in seqs:
            if any(ch not in AA_IDX for ch in s):
                n_invalid_seq += 1
    aa_counts = np.bincount(codes[valid], minlength=20).astype(np.float64)

    a = codes[:-1]
    b = codes[1:]
    pair_valid = (a < 20) & (b < 20)
    pair_codes = a[pair_valid].astype(np.int64) * 20 + b[pair_valid]
    m2_counts = np.bincount(pair_codes, minlength=400).astype(np.float64)

    len_counts = np.bincount(lengths, minlength=31)[1:31].astype(np.float64)
    return aa_counts, m2_counts, len_counts, lengths, n_invalid_seq


def clr(counts, pseudo=0.5):
    counts = np.asarray(counts, dtype=np.float64)
    p = (counts + pseudo) / (counts.sum() + pseudo * len(counts))
    lp = np.log(p)
    return lp - lp.mean()


def freq(counts):
    counts = np.asarray(counts, dtype=np.float64)
    return counts / counts.sum()


# ----------------------------------------------------------------------------
# Distance / PERMANOVA
# ----------------------------------------------------------------------------
def sq_dist(X):
    X = np.asarray(X, dtype=np.float64)
    G = X @ X.T
    d = np.diag(G)
    D2 = d[:, None] + d[None, :] - 2.0 * G
    np.maximum(D2, 0.0, out=D2)
    return D2


def permanova(D2, labels, perms):
    """PERMANOVA pseudo-F, R^2 and permutation p-value.

    D2: n x n squared Euclidean distance matrix.
    labels: int array (0/1).
    perms: B x n matrix of permuted label arrays.
    """
    n = D2.shape[0]
    labels = np.asarray(labels).astype(np.int8)
    total_ss = D2.sum() / (2.0 * n)
    k = len(np.unique(labels))

    def within_ss(lab):
        ws = 0.0
        for g in np.unique(lab):
            idx = np.where(lab == g)[0]
            ng = idx.size
            if ng > 1:
                sub = D2[np.ix_(idx, idx)]
                ws += sub.sum() / (2.0 * ng)
        return ws

    w_obs = within_ss(labels)
    b_obs = total_ss - w_obs
    F_obs = (b_obs / (k - 1.0)) / (w_obs / (n - k))

    F_null = np.empty(perms.shape[0], dtype=np.float64)
    for j in range(perms.shape[0]):
        w = within_ss(perms[j])
        b = total_ss - w
        F_null[j] = (b / (k - 1.0)) / (w / (n - k))

    p = (1.0 + np.sum(F_null >= F_obs)) / (1.0 + perms.shape[0])
    R2 = b_obs / total_ss
    return dict(F_obs=float(F_obs), R2=float(R2), p_perm=float(p),
                null=F_null)


def holm(pvals):
    pvals = np.asarray(pvals, dtype=np.float64)
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=np.float64)
    running = 0.0
    for rank, idx in enumerate(order):
        val = (m - rank) * pvals[idx]
        running = max(running, val)
        adj[idx] = min(running, 1.0)
    return adj


# ----------------------------------------------------------------------------
# Classifier (ridge linear, L2)
# ----------------------------------------------------------------------------
def auc_score(y, score):
    y = np.asarray(y).astype(np.int8)
    score = np.asarray(score, dtype=np.float64)
    pos = score[y == 1]
    neg = score[y == 0]
    if pos.size == 0 or neg.size == 0:
        return float("nan")
    ranks = stats.rankdata(np.concatenate([pos, neg]))
    r_pos = ranks[:pos.size].sum()
    return float((r_pos - pos.size * (pos.size + 1) / 2.0) /
                 (pos.size * neg.size))


def ridge_fit_predict(Xtr, ytr, Xte, lam):
    mu = Xtr.mean(axis=0)
    sd = Xtr.std(axis=0)
    sd = np.where(sd > 0, sd, 1.0)
    Ztr = (Xtr - mu) / sd
    Zte = (Xte - mu) / sd
    ybar = ytr.mean()
    yc = ytr - ybar
    n = Ztr.shape[0]
    K = Ztr @ Ztr.T
    alpha = np.linalg.solve(K + lam * np.eye(n), yc)
    w = Ztr.T @ alpha
    return Zte @ w + ybar


def stratified_folds(y, k, rng):
    y = np.asarray(y).astype(np.int8)
    folds = np.empty(y.size, dtype=np.int16)
    for cls in (0, 1):
        idx = np.where(y == cls)[0]
        rng.shuffle(idx)
        for j, i in enumerate(idx):
            folds[i] = j % k
    return folds


def nested_cv(X, y, outer_folds, lams, seed=SEED):
    n = y.size
    oof = np.empty(n, dtype=np.float64)
    chosen = []
    fold_aucs = []
    for f in range(outer_folds.max() + 1):
        te = np.where(outer_folds == f)[0]
        tr = np.where(outer_folds != f)[0]
        rng = np.random.default_rng(seed + 100 + f)
        inner_folds = stratified_folds(y[tr], 5, rng)
        best_lam = None
        best_auc = -np.inf
        for lam in lams:
            preds = np.empty(tr.size, dtype=np.float64)
            for g in range(5):
                itr = tr[inner_folds != g]
                ite = tr[inner_folds == g]
                preds[inner_folds == g] = ridge_fit_predict(
                    X[itr], y[itr], X[ite], lam)
            a = auc_score(y[tr], preds)
            if a > best_auc:
                best_auc = a
                best_lam = lam
        oof[te] = ridge_fit_predict(X[tr], y[tr], X[te], best_lam)
        chosen.append(float(best_lam))
        fold_aucs.append(float(auc_score(y[te], oof[te])))
    return dict(pooled_auc=float(auc_score(y, oof)),
                fold_aucs=fold_aucs,
                chosen_lambdas=chosen,
                oof=oof)


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    meta = pd.read_csv(os.path.join(DATA_DIR, "metadata.csv.gz"))
    assert meta.shape[0] == 100
    assert set(meta.columns) == {"repertoire_id", "filename", "label_positive"}
    assert meta["label_positive"].sum() == 50
    y = meta["label_positive"].astype(int).to_numpy()

    n = len(meta)
    AA_F = np.zeros((n, 20))
    M2_F = np.zeros((n, 400))
    LEN_F = np.zeros((n, 30))
    AA_C = np.zeros((n, 20))
    M2_C = np.zeros((n, 400))
    LEN_C = np.zeros((n, 30))
    n_rows = np.zeros(n, dtype=int)
    n_unique = np.zeros(n, dtype=int)
    n_invalid_total = 0
    mean_len = np.zeros(n)
    sd_len = np.zeros(n)
    n_pairs = np.zeros(n, dtype=int)

    print("Reading repertoires and computing features ...")
    for i, row in meta.iterrows():
        path = os.path.join(DATA_DIR, row["filename"])
        df = pd.read_csv(path, sep="\t", dtype={"junction_aa": str})
        assert list(df.columns) == ["junction_aa"], (path, df.columns)
        seqs = df["junction_aa"].tolist()
        n_rows[i] = len(seqs)
        if len(seqs) != 25000:
            print(f"WARNING: {path} has {len(seqs)} rows")
        aa_c, m2_c, len_c, lengths, n_inv = counts_from_seqs(seqs)
        n_invalid_total += n_inv
        n_unique[i] = len(pd.unique(df["junction_aa"]))
        mean_len[i] = lengths.mean()
        sd_len[i] = lengths.std(ddof=1)
        n_pairs[i] = int(m2_c.sum())
        assert int(m2_c.sum()) == int((lengths - 1).sum())
        AA_F[i] = freq(aa_c)
        M2_F[i] = freq(m2_c)
        LEN_F[i] = freq(len_c)
        AA_C[i] = clr(aa_c)
        M2_C[i] = clr(m2_c)
        LEN_C[i] = clr(len_c)
        if (i + 1) % 20 == 0:
            print(f"  processed {i+1}/{n}")

    # ---- checks on feature construction ----
    checks = {}
    checks["n_rows_all_25000"] = bool(np.all(n_rows == 25000))
    checks["n_invalid_sequences"] = int(n_invalid_total)
    checks["aa_freq_rowsum_maxabs_err"] = float(np.max(np.abs(AA_F.sum(1) - 1)))
    checks["m2_freq_rowsum_maxabs_err"] = float(np.max(np.abs(M2_F.sum(1) - 1)))
    checks["len_freq_rowsum_maxabs_err"] = float(np.max(np.abs(LEN_F.sum(1) - 1)))
    checks["aa_clr_rowmean_maxabs"] = float(np.max(np.abs(AA_C.mean(1))))
    checks["m2_clr_rowmean_maxabs"] = float(np.max(np.abs(M2_C.mean(1))))
    checks["len_clr_rowmean_maxabs"] = float(np.max(np.abs(LEN_C.mean(1))))
    checks["n_pairs_total"] = int(n_pairs.sum())
    checks["mean_n_pairs"] = float(n_pairs.mean())
    print("Feature checks:", json.dumps(checks, indent=2))

    # ---- feature table ----
    aa_names = [f"aa_{c}" for c in AA]
    m2_names = [f"m2_{AA[a]}{AA[b]}" for a in range(20) for b in range(20)]
    len_names = [f"len_{k}" for k in range(1, 31)]
    feat = pd.DataFrame({"repertoire_id": meta["repertoire_id"],
                         "filename": meta["filename"],
                         "label_positive": meta["label_positive"].astype(bool),
                         "n_rows": n_rows,
                         "n_unique": n_unique,
                         "mean_length": mean_len,
                         "sd_length": sd_len,
                         "n_pairs": n_pairs})
    for j, name in enumerate(aa_names):
        feat[name] = AA_F[:, j]
    for j, name in enumerate(m2_names):
        feat[name] = M2_F[:, j]
    for j, name in enumerate(len_names):
        feat[name] = LEN_F[:, j]
    for j, name in enumerate(aa_names):
        feat["clr_" + name] = AA_C[:, j]
    for j, name in enumerate(m2_names):
        feat["clr_" + name] = M2_C[:, j]
    for j, name in enumerate(len_names):
        feat["clr_" + name] = LEN_C[:, j]
    feat.to_csv(os.path.join(OUT_DIR, "cycle01_repertoire_features.csv.gz"),
                index=False, compression="gzip")

    # ---- permutations (repertoire level, shared across tests) ----
    print(f"Generating {N_PERM} label permutations ...")
    perms = np.empty((N_PERM, n), dtype=np.int8)
    for b in range(N_PERM):
        perms[b] = rng.permutation(y)

    # ---- planned PERMANOVA tests ----
    print("PERMANOVA: 2-mer (primary), 1-mer, length ...")
    D2_m2 = sq_dist(M2_C)
    D2_aa = sq_dist(AA_C)
    D2_len = sq_dist(LEN_C)
    res_m2 = permanova(D2_m2, y, perms)
    res_aa = permanova(D2_aa, y, perms)
    res_len = permanova(D2_len, y, perms)
    raw_p = np.array([res_m2["p_perm"], res_aa["p_perm"], res_len["p_perm"]])
    adj_p = holm(raw_p)
    perm_rows = [
        dict(test="2mer_primary", F_obs=res_m2["F_obs"], R2=res_m2["R2"],
             p_perm=res_m2["p_perm"], p_holm=adj_p[0]),
        dict(test="1mer", F_obs=res_aa["F_obs"], R2=res_aa["R2"],
             p_perm=res_aa["p_perm"], p_holm=adj_p[1]),
        dict(test="length", F_obs=res_len["F_obs"], R2=res_len["R2"],
             p_perm=res_len["p_perm"], p_holm=adj_p[2]),
    ]
    pd.DataFrame(perm_rows).to_csv(
        os.path.join(OUT_DIR, "cycle01_permanova_results.csv"), index=False)
    pd.DataFrame({"perm": np.arange(N_PERM),
                  "F_2mer": res_m2["null"],
                  "F_1mer": res_aa["null"],
                  "F_length": res_len["null"]}).to_csv(
        os.path.join(OUT_DIR, "cycle01_permanova_null.csv.gz"),
        index=False, compression="gzip")
    print(pd.DataFrame(perm_rows).to_string(index=False))

    # ---- sensitivity: unique sequences ----
    print("Sensitivity: unique-sequence composition ...")
    AA_C_u = np.zeros((n, 20))
    M2_C_u = np.zeros((n, 400))
    for i, row in meta.iterrows():
        path = os.path.join(DATA_DIR, row["filename"])
        df = pd.read_csv(path, sep="\t", dtype={"junction_aa": str})
        seqs = pd.unique(df["junction_aa"]).tolist()
        aa_c, m2_c, _, _, _ = counts_from_seqs(seqs)
        AA_C_u[i] = clr(aa_c)
        M2_C_u[i] = clr(m2_c)
    res_m2_u = permanova(sq_dist(M2_C_u), y, perms)
    res_aa_u = permanova(sq_dist(AA_C_u), y, perms)

    # ---- sensitivity: length-residualized composition ----
    print("Sensitivity: length-residualized composition ...")
    Ld = np.column_stack([np.ones(n), LEN_C])
    B_m2, *_ = np.linalg.lstsq(Ld, M2_C, rcond=None)
    M2_res = M2_C - Ld @ B_m2
    B_aa, *_ = np.linalg.lstsq(Ld, AA_C, rcond=None)
    AA_res = AA_C - Ld @ B_aa
    res_m2_r = permanova(sq_dist(M2_res), y, perms)
    res_aa_r = permanova(sq_dist(AA_res), y, perms)

    sens_rows = [
        dict(analysis="unique_2mer", F_obs=res_m2_u["F_obs"],
             R2=res_m2_u["R2"], p_perm=res_m2_u["p_perm"]),
        dict(analysis="unique_1mer", F_obs=res_aa_u["F_obs"],
             R2=res_aa_u["R2"], p_perm=res_aa_u["p_perm"]),
        dict(analysis="length_resid_2mer", F_obs=res_m2_r["F_obs"],
             R2=res_m2_r["R2"], p_perm=res_m2_r["p_perm"]),
        dict(analysis="length_resid_1mer", F_obs=res_aa_r["F_obs"],
             R2=res_aa_r["R2"], p_perm=res_aa_r["p_perm"]),
    ]
    pd.DataFrame(sens_rows).to_csv(
        os.path.join(OUT_DIR, "cycle01_sensitivity_results.csv"), index=False)
    print(pd.DataFrame(sens_rows).to_string(index=False))

    # ---- technical descriptives by label ----
    print("Technical descriptives by label ...")
    tech = pd.DataFrame({
        "repertoire_id": meta["repertoire_id"],
        "label_positive": y,
        "n_rows": n_rows,
        "unique_fraction": n_unique / n_rows,
        "mean_length": mean_len,
        "sd_length": sd_len,
    })
    tech_rows = []
    for col in ["n_rows", "unique_fraction", "mean_length", "sd_length"]:
        a = tech.loc[y == 1, col].to_numpy()
        b = tech.loc[y == 0, col].to_numpy()
        try:
            u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        except Exception:
            p = 1.0
        tech_rows.append(dict(variable=col,
                              mean_positive=float(a.mean()),
                              mean_negative=float(b.mean()),
                              median_positive=float(np.median(a)),
                              median_negative=float(np.median(b)),
                              p_mannwhitney=float(p)))
    tech_df = pd.DataFrame(tech_rows)
    tech_df["p_bh"] = stats.false_discovery_control(
        tech_df["p_mannwhitney"].to_numpy(), method="bh")
    tech_df.to_csv(os.path.join(OUT_DIR, "cycle01_technical_descriptives.csv"),
                   index=False)
    tech.to_csv(os.path.join(OUT_DIR, "cycle01_technical_per_repertoire.csv"),
                index=False)
    print(tech_df.to_string(index=False))

    # ---- predictive check: nested CV + permutation ----
    print("Nested CV ridge classifier ...")
    X = np.column_stack([AA_C, M2_C, LEN_C])
    lams = [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0]
    outer_folds = stratified_folds(y, 5, np.random.default_rng(SEED))
    obs = nested_cv(X, y, outer_folds, lams, seed=SEED)
    print(f"  observed pooled AUC = {obs['pooled_auc']:.4f}; "
          f"folds = {[round(a,4) for a in obs['fold_aucs']]}; "
          f"lambdas = {obs['chosen_lambdas']}")

    null_aucs = np.empty(N_PERM_CLF)
    for b in range(N_PERM_CLF):
        yp = perms[b].copy()
        folds_p = stratified_folds(yp, 5, np.random.default_rng(SEED + b))
        r = nested_cv(X, yp, folds_p, lams, seed=SEED)
        null_aucs[b] = r["pooled_auc"]
        if (b + 1) % 20 == 0:
            print(f"  permutation {b+1}/{N_PERM_CLF}")
    p_auc = (1.0 + np.sum(null_aucs >= obs["pooled_auc"])) / (1.0 + N_PERM_CLF)
    clf = dict(pooled_auc=obs["pooled_auc"],
               fold_aucs=obs["fold_aucs"],
               mean_fold_auc=float(np.mean(obs["fold_aucs"])),
               sd_fold_auc=float(np.std(obs["fold_aucs"], ddof=1)),
               chosen_lambdas=obs["chosen_lambdas"],
               p_perm_auc=float(p_auc),
               n_perm=N_PERM_CLF,
               null_auc_mean=float(null_aucs.mean()),
               null_auc_sd=float(null_aucs.std(ddof=1)),
               null_auc_q95=float(np.quantile(null_aucs, 0.95)),
               null_auc_max=float(null_aucs.max()))
    with open(os.path.join(OUT_DIR, "cycle01_classifier_results.json"), "w") as fh:
        json.dump(clf, fh, indent=2)
    pd.DataFrame({"perm": np.arange(N_PERM_CLF),
                  "auc": null_aucs}).to_csv(
        os.path.join(OUT_DIR, "cycle01_classifier_null.csv"), index=False)
    pd.DataFrame({"repertoire_id": meta["repertoire_id"],
                  "label_positive": y,
                  "oof_score": obs["oof"]}).to_csv(
        os.path.join(OUT_DIR, "cycle01_classifier_oof.csv"), index=False)
    print(json.dumps(clf, indent=2))

    # ---- exploratory univariate feature associations ----
    print("Univariate feature associations (BH across features) ...")
    all_names = aa_names + m2_names + len_names
    all_freq = np.column_stack([AA_F, M2_F, LEN_F])
    uni_rows = []
    for j, name in enumerate(all_names):
        a = all_freq[y == 1, j]
        b = all_freq[y == 0, j]
        if np.all(a == a[0]) and np.all(b == b[0]):
            p = 1.0
            auc = 0.5
        else:
            try:
                _, p = stats.mannwhitneyu(a, b, alternative="two-sided")
            except Exception:
                p = 1.0
            auc = auc_score(y, all_freq[:, j])
        uni_rows.append(dict(feature=name,
                             mean_positive=float(a.mean()),
                             mean_negative=float(b.mean()),
                             diff_pos_minus_neg=float(a.mean() - b.mean()),
                             auc=float(auc),
                             p_mannwhitney=float(p)))
    uni = pd.DataFrame(uni_rows)
    uni["q_bh"] = stats.false_discovery_control(
        uni["p_mannwhitney"].to_numpy(), method="bh")
    uni = uni.sort_values(["q_bh", "p_mannwhitney"]).reset_index(drop=True)
    uni.to_csv(os.path.join(OUT_DIR, "cycle01_univariate_results.csv.gz"),
               index=False, compression="gzip")
    n_q = int((uni["q_bh"] < 0.05).sum())
    print(f"  features with BH q<0.05: {n_q} / {len(uni)}")
    print(uni.head(20).to_string(index=False))

    # ---- PCA coordinates (geometry only; labels overlaid for display) ----
    Xc = X - X.mean(axis=0)
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    pcs = U[:, :2] * S[:2]
    pd.DataFrame({"repertoire_id": meta["repertoire_id"],
                  "label_positive": y,
                  "PC1": pcs[:, 0], "PC2": pcs[:, 1]}).to_csv(
        os.path.join(OUT_DIR, "cycle01_pca_coordinates.csv"), index=False)

    # ---- run metadata ----
    runtime = time.time() - t0
    meta_out = dict(
        cycle="C1", code_version="cycle01_v1.py",
        timestamp_utc=datetime.now(timezone.utc).isoformat(),
        seed=SEED, n_repertoires=int(n), n_positive=int(y.sum()),
        n_perm_permanova=int(N_PERM), n_perm_classifier=int(N_PERM_CLF),
        runtime_seconds=float(runtime),
        feature_checks=checks,
        n_features_classifier=int(X.shape[1]),
        permanova_holm_order=["2mer_primary", "1mer", "length"],
        classifier="ridge linear (L2 least squares) on CLR 1mer+2mer+length",
        cv="outer stratified 5-fold; inner stratified 5-fold; lambda grid "
           "[0.01,0.1,1,10,100,1000]",
        univariate="two-sided Mann-Whitney per feature; BH across 450 features",
        note="All inference at repertoire level; sequence rows are not "
             "independent labelled observations.",
    )
    with open(os.path.join(OUT_DIR, "cycle01_run_metadata.json"), "w") as fh:
        json.dump(meta_out, fh, indent=2)

    print(f"Done in {runtime:.1f}s")
    print("Outputs written to", OUT_DIR)


if __name__ == "__main__":
    main()
