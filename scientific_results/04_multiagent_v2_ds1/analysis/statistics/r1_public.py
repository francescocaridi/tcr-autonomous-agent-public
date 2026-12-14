"""M5: publicness clarification. Deterministic (no Python hash)."""
import json, numpy as np
from scipy import sparse
from scipy.stats import mannwhitneyu, binom, chi2
from sklearn.metrics import roc_auc_score
C = "/workspace/work/statistics/r1_cache/"; R = "/workspace/results/statistics/"
f = np.load(C + "feat.npz"); y = f["y"]; nu = f["nu"]
S = np.load(C + "S_full.npy"); hist = np.load(C + "colcount_hist.npy")
out = {}
iu = np.triu_indices(320, 1)
s = S[iu]; nuu = np.diag(S)
frac_min = s / np.minimum(nuu[iu[0]], nuu[iu[1]]); jac = s / (nuu[iu[0]] + nuu[iu[1]] - s)
out["pairwise"] = dict(n_pairs=len(s), shared_count_mean=float(s.mean()), shared_count_median=float(np.median(s)), shared_frac_mean=float(frac_min.mean()), shared_frac_median=float(np.median(frac_min)),
                       shared_frac_max=float(frac_min.max()), jaccard_mean=float(jac.mean()), jaccard_median=float(np.median(jac)), jaccard_max=float(jac.max()),
                       implied_shared_frac_from_median_jaccard=float(2 * np.median(jac) / (1 + np.median(jac))))
# per-repertoire: fraction of unique seqs found in >=1 other repertoire
X2 = sparse.load_npz(C + "X_ge2.npz").tocsr(); c2 = np.load(C + "cnt_ge2.npy")
pub_entries = int(X2.nnz); total_entries = int(nu.sum())
out["public"] = dict(total_rep_unique_entries=total_entries, entries_in_seqs_ge2_reps=pub_entries, frac_entries_public_ge2=pub_entries / total_entries,
                     mean_per_rep_public_frac=float(f["pubfrac"].mean()), min=float(f["pubfrac"].min()), max=float(f["pubfrac"].max()),
                     sd=float(f["pubfrac"].std()))
# histogram of repertoire-count per sequence
tot = int(hist.sum()); edges = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 9), (10, 19), (20, 49), (50, 99), (100, 319), (320, 320)]
H = []
for a, b in edges:
    ns = int(hist[a:b + 1].sum()); ne = int((np.arange(len(hist))[a:b + 1] * hist[a:b + 1]).sum())
    H.append(dict(range="%d-%d" % (a, b), n_sequences=ns, n_entries=ne, frac_of_entries=ne / total_entries))
out["hist_repertoire_count_per_seq"] = H; out["max_repertoire_count"] = int(len(hist) - 1); out["n_distinct_seqs"] = tot
# contribution of ubiquitous sets to pairwise sharing
for thr in [20, 50]:
    cols = np.where(c2 >= thr)[0]; U = X2[:, cols].tocsr()
    Su = (U @ U.T).toarray(); su = Su[iu]
    # sharing excluding the set
    out["ubiquitous_ge%d" % thr] = dict(n_seqs=int(len(cols)), mean_carried_per_rep=float(np.asarray(U.sum(1)).mean()),
                                         frac_total_pairwise_sharing=float(su.sum() / s.sum()),
                                         mean_pairwise_shared_without_set=float((s - su).mean()), mean_pairwise_shared_with_set=float(s.mean()),
                                         jaccard_median_without_set=float(np.median((s - su) / (nuu[iu[0]] + nuu[iu[1]] - (s - su)))))
    k = np.asarray(U.sum(0)).ravel(); k1 = np.asarray(U.T @ y.astype(np.float32)).ravel()
    exp = k * 0.5; v = k * 0.25 * (320 - k) / 319.0   # hypergeometric variance (finite-population corrected)
    ok = v > 0; k, k1, exp, v = k[ok], k1[ok], exp[ok], v[ok]
    z = (k1 - exp) / np.sqrt(v)
    out["ubiquitous_ge%d" % thr].update(dict(frac_pos_among_carriers_mean=float((k1 / k).mean()), pos_frac_sd_obs=float((k1 / k).std()),
                                              pos_frac_sd_expected_binomial_approx=float(np.sqrt(np.mean(0.25 / k))), chi2_sum_z2=float((z ** 2).sum()), chi2_df=int(len(k)),
                                              dispersion_ratio=float((z ** 2).mean()), max_abs_z=float(np.abs(z).max())))
    car = np.asarray(U.sum(1)).ravel()
    out["ubiquitous_ge%d" % thr].update(dict(carriage_auc_pos_gt_neg=float(roc_auc_score(y, car)), carriage_mwu_p=float(mannwhitneyu(car[y == 1], car[y == 0]).pvalue),
                                              carriage_mean_pos=float(car[y == 1].mean()), carriage_mean_neg=float(car[y == 0].mean())))
# also public(>=2) carriage count vs label
car2 = np.asarray(X2.sum(1)).ravel()
out["public_ge2_carriage"] = dict(auc=float(roc_auc_score(y, car2)), mwu_p=float(mannwhitneyu(car2[y == 1], car2[y == 0]).pvalue))
json.dump(out, open(R + "r1_publicness.json", "w"), indent=1)
print(json.dumps(out, indent=1))
