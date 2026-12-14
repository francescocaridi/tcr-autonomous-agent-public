"""Cycle 3 (b): descriptive anatomy of the top Hamming-1 cluster + context. No inferential verdict. Pre-registered in design_v2_rev3.md."""
import json, collections
import numpy as np
from scipy import sparse
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score
import r1_lib as L

R = "/workspace/results/statistics/"; C = "/workspace/work/statistics/r3_cache/"; C2 = "/workspace/work/statistics/r2_cache/"
f, _ = L.load(); y = f["y"].astype(int); nu = f["nu"].astype(float)
files = json.load(open(C + "files.json"))
tc = json.load(open(C + "top_cluster_members.json")); members = tc["members"]; Pm = np.load(C + "top_member_presence.npy").astype(int)
nm = len(members); out = {}
anyc = Pm.sum(1) > 0; kk = Pm.sum(0)
out["size"] = nm; out["carriers"] = int(anyc.sum()); out["pos"] = int(anyc[y == 1].sum()); out["neg"] = int(anyc[y == 0].sum())
# ---- (1) graph and positions
arr = np.array([[ord(c) for c in s] for s in members]); Lq = arr.shape[1]
HD = (arr[:, None, :] != arr[None, :, :]).sum(2)
adj = (HD == 1); deg = adj.sum(1)
hub = int(np.lexsort((-deg, -kk))[0])  # pre-registered: most carried; ties -> highest degree
hub_deg = int(np.argmax(deg))
out["hub_most_carried"] = dict(seq=members[hub], carriers=int(kk[hub]), degree_in_cluster=int(deg[hub]), n_members_tied_for_max_carriers=int((kk == kk.max()).sum()))
out["max_degree_member"] = dict(seq=members[hub_deg], degree=int(deg[hub_deg]), carriers=int(kk[hub_deg]))
out["seed_seq_CASSLALDPTKSSYEQYF"] = dict(carriers=int(kk[members.index("CASSLALDPTKSSYEQYF")]) if "CASSLALDPTKSSYEQYF" in members else None, degree=int(deg[members.index("CASSLALDPTKSSYEQYF")]) if "CASSLALDPTKSSYEQYF" in members else None)
out["degree_distribution"] = {str(d): int((deg == d).sum()) for d in sorted(set(deg.tolist()))}
iu = np.triu_indices(nm, 1); ph = HD[iu]
out["pairwise_hamming_among_members"] = {str(d): int((ph == d).sum()) for d in sorted(set(ph.tolist()))}
for nm_, h in [("hub_most_carried", hub), ("max_degree", hub_deg)]:
    dh = HD[h]; out["hamming_to_" + nm_] = {str(d): int((dh == d).sum()) for d in sorted(set(dh.tolist()))}
    pos_count = collections.Counter(); subs = collections.Counter()
    for i in range(nm):
        if HD[h, i] == 1:
            j = int(np.where(arr[i] != arr[h])[0][0]); pos_count[j + 1] += 1; subs["%s%d%s" % (members[h][j], j + 1, members[i][j])] += 1
    out["hub_neighbour_positions_" + nm_] = {str(k): v for k, v in sorted(pos_count.items())}
    out["hub_neighbour_substitutions_" + nm_] = dict(subs)
# per-position diversity across all members (cluster-wide)
perpos = []
for j in range(Lq):
    aas = collections.Counter(members[i][j] for i in range(nm))
    perpos.append(dict(pos=j + 1, n_distinct_aa=len(aas), modal=aas.most_common(1)[0][0], n_members_not_modal=nm - aas.most_common(1)[0][1]))
out["per_position_diversity"] = perpos
out["variable_positions"] = [d["pos"] for d in perpos if d["n_distinct_aa"] > 1]
# ---- (2) members across repertoires
out["member_carrier_counts_sorted"] = sorted([int(v) for v in kk], reverse=True)
out["n_members_with_1_carrier"] = int((kk == 1).sum()); out["sum_member_carriages"] = int(kk.sum())
# ---- (3) members per carrier, co-occurrence
nper = Pm.sum(1)[anyc]
out["distinct_members_per_carrier"] = {str(d): int((nper == d).sum()) for d in sorted(set(nper.tolist()))}
out["distinct_members_per_carrier_by_label"] = dict(pos_mean=float(Pm.sum(1)[anyc & (y == 1)].mean()), neg_mean=float(Pm.sum(1)[anyc & (y == 0)].mean()),
                                                    pos_multi=int(((Pm.sum(1) >= 2) & (y == 1)).sum()), neg_multi=int(((Pm.sum(1) >= 2) & (y == 0)).sum()))
co = []
for r in np.where(Pm.sum(1) >= 2)[0]:
    idx = np.where(Pm[r] == 1)[0]
    co.append(dict(rep=int(r), label=int(y[r]), members=[members[i] for i in idx], hamming_pairs=[int(HD[a, b]) for ai, a in enumerate(idx) for b in idx[ai + 1:]],
                   includes_hub=bool(hub in idx), n_unique=int(nu[r])))
out["multi_member_carriers"] = co
# independence expectation for number of co-occurring member pairs (descriptive; members treated as independent, ignoring size effects)
exp_pairs = float(sum(kk[a] * kk[b] / 320.0 for a in range(nm) for b in range(a + 1, nm)))
obs_pairs = int(sum(Pm[:, a] @ Pm[:, b] for a in range(nm) for b in range(a + 1, nm)))
out["cooccurring_member_pairs_observed_vs_independence_expectation"] = dict(observed=obs_pairs, expected=exp_pairs)
# ---- (4) Jaccard among carriers on non-cluster sequences
P = sparse.load_npz(C + "P_presence.npz").tocsc(); comp = np.load(C + "comp.npy")
keepcol = np.where(comp != tc["comp_id"])[0]
Pn = P[:, keepcol].tocsr()
def jac_matrix(X):
    X = X.tocsr(); I = (X @ X.T).toarray(); n = np.asarray(X.sum(1)).ravel(); U = n[:, None] + n[None, :] - I
    J = I / np.maximum(U, 1); np.fill_diagonal(J, np.nan); return J, I, n
J_all, I_all, n_all = jac_matrix(Pn)
col_k = np.asarray(Pn.sum(0)).ravel()
J_pub, I_pub, n_pub = jac_matrix(Pn[:, np.where(col_k >= 3)[0]])
ter_rank = (np.argsort(np.argsort(nu, kind="stable"), kind="stable") * 3) // 320
rng_idx = lambda: None
car = np.where(anyc)[0]; non = np.where(~anyc)[0]
def mean_sub(J, ix): s = J[np.ix_(ix, ix)]; return float(np.nanmean(s))
def cross(J, a, b): return float(np.nanmean(J[np.ix_(a, b)]))
pos_i = np.where(y == 1)[0]; neg_i = np.where(y == 0)[0]
cp = car[y[car] == 1]; cn = car[y[car] == 0]
tcomp = [int((ter_rank[car] == t).sum()) for t in range(3)]
B = 2000
jres = {}
for name, J in [("all_non_cluster_sequences", J_all), ("sequences_in_ge3_repertoires", J_pub)]:
    obs = mean_sub(J, car)
    ref = {"a_unconstrained": [], "b_label_matched": [], "c_nunique_tertile_matched": []}
    for b in range(B):
        rng = np.random.default_rng(110000 + b)
        ref["a_unconstrained"].append(mean_sub(J, rng.choice(320, len(car), replace=False)))
        ref["b_label_matched"].append(mean_sub(J, np.concatenate([rng.choice(pos_i, len(cp), replace=False), rng.choice(neg_i, len(cn), replace=False)])))
        ref["c_nunique_tertile_matched"].append(mean_sub(J, np.concatenate([rng.choice(np.where(ter_rank == t)[0], tcomp[t], replace=False) for t in range(3)])))
    r = dict(observed_mean_carrier_pair_jaccard=obs, mean_carrier_vs_noncarrier=cross(J, car, non), mean_noncarrier_pairs=mean_sub(J, non),
             mean_pos_carrier_pairs=mean_sub(J, cp), mean_pos_noncarrier_pairs=mean_sub(J, np.setdiff1d(pos_i, cp)), mean_neg_noncarrier_pairs=mean_sub(J, np.setdiff1d(neg_i, cn)),
             mean_pos_carrier_vs_neg_carrier=cross(J, cp, cn))
    for k_, v in ref.items():
        v = np.array(v); r["reference_" + k_] = dict(mean=float(v.mean()), sd=float(v.std()), q025=float(np.percentile(v, 2.5)), q975=float(np.percentile(v, 97.5)),
                                                    frac_ref_ge_obs=float((v >= obs).mean()))
    # also mean intersection counts (shared sequence number)
    II = I_all if name.startswith("all") else I_pub
    r["mean_shared_seq_count_carrier_pairs"] = float(np.mean(II[np.ix_(car, car)][np.triu_indices(len(car), 1)]))
    r["mean_shared_seq_count_random_pairs_all"] = float(np.mean(II[np.triu_indices(320, 1)]))
    jres[name] = r
out["jaccard_non_cluster"] = jres
# ---- (5) n_unique
out["n_unique"] = dict(carrier_mean=float(nu[anyc].mean()), noncarrier_mean=float(nu[~anyc].mean()), carrier_median=float(np.median(nu[anyc])), noncarrier_median=float(np.median(nu[~anyc])),
                       carrier_min=float(nu[anyc].min()), carrier_max=float(nu[anyc].max()), mwu_p_descriptive=float(mannwhitneyu(nu[anyc], nu[~anyc]).pvalue),
                       auc_carrier_gt_noncarrier=float(roc_auc_score(anyc.astype(int), nu)), tertile_counts_of_carriers=tcomp,
                       pos_carrier_mean=float(nu[anyc & (y == 1)].mean()), neg_carrier_mean=float(nu[anyc & (y == 0)].mean()))
# ---- context
cs = np.load(C + "comp_ge2_size_k.npz"); size = cs["size"]; kc = cs["k"]
ctx = {}
for s in (20, 30, 38):
    for kt in (8, 20, 40, 53):
        ctx["size>=%d&k>=%d" % (s, kt)] = int(((size >= s) & (kc >= kt)).sum())
ctx["n_components_ge2_members"] = int(len(size)); ctx["n_components_size_ge38"] = int((size >= 38).sum()); ctx["n_components_k_ge53"] = int((kc >= 53).sum())
ctx["n_components_size_ge30_k_ge8_incl_giant"] = int(((size >= 30) & (kc >= 8)).sum())
M = sparse.load_npz(C2 + "clusters_all_k8.npz").tocsc(); mt = np.load(C2 + "clusters_all_meta.npz")
T, _ = L.ptable(320, 160)
k_ = np.asarray(M.sum(0)).ravel().astype(int); k1 = np.asarray(M.T @ y.astype(np.float32)).ravel().astype(int); p = T[k_, k1]
sz = mt["size"]
ix = np.where((sz >= 20) & (k_ >= 30) & (sz < 1000))[0]
ctx["tested_clusters_size20-999_k>=30"] = [dict(size=int(sz[i]), k=int(k_[i]), pos=int(k1[i]), p=float(p[i])) for i in ix[np.argsort(p[ix])]]
ctx["tested_clusters_k>=30_size>=20_n"] = int(len(ix)); ctx["n_tested"] = int(len(p))
ctx["n_p_lt_1e-3"] = int((p < 1e-3).sum()); ctx["n_p_lt_1e-4"] = int((p < 1e-4).sum()); ctx["n_p_lt_1e-2"] = int((p < 1e-2).sum())
big = np.where(sz >= 1000)[0]; ctx["giant_like_clusters_size>=1000"] = [dict(size=int(sz[i]), k=int(k_[i]), pos=int(k1[i]), p=float(p[i])) for i in big]
nl = []
MT = M.T.tocsr()
for b in range(500):
    yp = np.random.default_rng(120000 + b).permutation(y); pp = T[k_, np.asarray(MT @ yp.astype(np.float32)).ravel().astype(int)]
    nl.append([(pp < 1e-3).sum(), (pp < 1e-4).sum()])
nl = np.array(nl); ctx["null_n_p_lt_1e-3_mean_max_B500"] = [float(nl[:, 0].mean()), int(nl[:, 0].max())]; ctx["null_n_p_lt_1e-4_mean_max_B500"] = [float(nl[:, 1].mean()), int(nl[:, 1].max())]
out["context"] = ctx
json.dump(out, open(R + "r3_b_anatomy.json", "w"), indent=1, allow_nan=False, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(json.dumps({k: v for k, v in out.items() if k not in ("per_position_diversity", "multi_member_carriers")}, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
print(json.dumps(out["multi_member_carriers"], indent=1))
