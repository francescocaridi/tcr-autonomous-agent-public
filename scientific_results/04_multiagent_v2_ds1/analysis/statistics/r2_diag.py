"""POST-HOC descriptive diagnostics of the top F3 cluster (min p). Not part of the pre-registered verdict.
(1) independent re-derivation of the cluster from raw files (BFS over Hamming-1 neighbours among same-length sequences, brute-force numpy) and
    independent Fisher (scipy.stats.fisher_exact); (2) per-member carriage; (3) FWER of the min-p statistic under tertile-stratified permutation;
(4) T3 without this cluster; (5) carriage vs n_unique."""
import gzip, csv, io, json
import numpy as np
from scipy import sparse
from scipy.stats import fisher_exact, mannwhitneyu
from sklearn.metrics import roc_auc_score
import r1_lib as L

D = "/workspace/data/discovery_320/"; R = "/workspace/results/statistics/"; C2 = "/workspace/work/statistics/r2_cache/"
meta = list(csv.DictReader(io.StringIO(gzip.open(D + "metadata.csv.gz", "rt").read())))
y = np.array([m["label_positive"] in ("True", "true", "1", "1.0") for m in meta]).astype(int)
sets = []
for m in meta:
    with gzip.open(D + m["filename"], "rt") as fh:
        rd = csv.reader(fh, delimiter="\t"); next(rd)
        sets.append(set(r[0] for r in rd))
res = {}
res_top = json.load(open(R + "r2_F3_results.json"))["top15_by_p_descriptive"][0]
mem = json.load(open(C2 + "clusters_all_members.json")); mt = np.load(C2 + "clusters_all_meta.npz")
# identify top cluster id: the one with size/k matching the reported top entry
sz = int(res_top["label"].split("|")[0].split("=")[1])
cid = [int(c) for c, s, k in zip(mt["comp_id"], mt["size"], mt["k"]) if s == sz and k == res_top["k"]]
assert len(cid) == 1, cid
seed_seq = mem[str(cid[0])][0]; Lq = len(seed_seq)
allL = sorted(set(s for st in sets for s in st if len(s) == Lq))
A = np.frombuffer("".join(allL).encode("ascii"), dtype=np.uint8).reshape(len(allL), Lq)
idx = {s: i for i, s in enumerate(allL)}
inc = np.zeros(len(allL), bool); inc[idx[seed_seq]] = True; frontier = [idx[seed_seq]]
while frontier:
    new = []
    for i in frontier:
        hd = (A != A[i]).sum(1); nb = np.where((hd == 1) & ~inc)[0]
        inc[nb] = True; new.extend(nb.tolist())
    frontier = new
members = [allL[i] for i in np.where(inc)[0]]
res["rederived_cluster_size"] = len(members); res["pipeline_cluster_size"] = sz
carr = np.array([[m in st for m in members] for st in sets])  # 320 x members
anyc = carr.any(1)
k = int(anyc.sum()); k1 = int(anyc[y == 1].sum())
res["rederived_carriers"] = k; res["rederived_pos"] = k1; res["rederived_neg"] = k - k1
res["fisher_scipy_two_sided"] = float(fisher_exact([[k1, 160 - k1], [k - k1, 160 - (k - k1)]])[1]); res["odds_ratio"] = float(fisher_exact([[k1, 160 - k1], [k - k1, 160 - (k - k1)]])[0])
res["same_as_pipeline"] = bool(k == res_top["k"] and k1 == res_top["pos"])
# per-member carriage
pm = []
for j, m in enumerate(members):
    kk = int(carr[:, j].sum()); k11 = int(carr[y == 1, j].sum())
    pm.append(dict(seq=m, carriers=kk, pos=k11, neg=kk - k11, fisher_p=float(fisher_exact([[k11, 160 - k11], [kk - k11, 160 - (kk - k11)]])[1])))
pm.sort(key=lambda d: -d["carriers"]); res["members_by_carriers_top15"] = pm[:15]
res["n_members_with_ge8_carriers"] = int(sum(d["carriers"] >= 8 for d in pm)); res["n_members_with_ge1_carriers"] = int(sum(d["carriers"] >= 1 for d in pm))
nm = carr.sum(1)
res["distinct_members_per_carrier_repertoire"] = dict(pos_mean=float(nm[(y == 1) & anyc].mean()), neg_mean=float(nm[(y == 0) & anyc].mean()), max=int(nm.max()))
# does any single member explain it: best single member vs cluster; cluster excluding the most common member
top = members.index(pm[0]["seq"]); a2 = np.delete(carr, top, axis=1).any(1)
k2 = int(a2.sum()); k21 = int(a2[y == 1].sum())
res["cluster_without_most_common_member"] = dict(carriers=k2, pos=k21, p=float(fisher_exact([[k21, 160 - k21], [k2 - k21, 160 - (k2 - k21)]])[1]))
nu = np.array([len(s) for s in sets]); res["carriage_vs_nunique_auc"] = float(roc_auc_score(anyc, nu)); res["nunique_mwu_p_carriers_vs_not"] = float(mannwhitneyu(nu[anyc], nu[~anyc]).pvalue)
# (3)-(4) tertile-stratified FWER of min p and T3 without the top cluster
M = sparse.load_npz(C2 + "clusters_all_k8.npz").tocsc(); kc = np.asarray(M.sum(0)).ravel().astype(int); MT = M.T.tocsr()
T, _ = L.ptable(320, 160)
jtop = int(np.where(mt["comp_id"] == cid[0])[0][0])
kk1 = np.asarray(MT @ y.astype(np.float32)).ravel().astype(int); pobs = T[kc, kk1]
res["pipeline_p_of_top"] = float(pobs[jtop])
nu_f = L.load()[0]["nu"]; ter = (np.argsort(np.argsort(nu_f, kind="stable"), kind="stable") * 3) // 320
mins_s = []; mins_u = []; T_wo = []
for b in range(2000):
    rng = np.random.default_rng(60000 + b); yp = y.copy()
    for g in range(3):
        ix = np.where(ter == g)[0]; yp[ix] = rng.permutation(y[ix])
    p = T[kc, np.asarray(MT @ yp.astype(np.float32)).ravel().astype(int)]
    mins_s.append(p.min()); T_wo.append(int((np.delete(p, jtop) < 0.01).sum()))
mins_s = np.array(mins_s); T_wo = np.array(T_wo)
res["fwer_minp_tertile_stratified"] = (1 + int((mins_s <= pobs[jtop] + 1e-15).sum())) / 2001
To = int((np.delete(pobs, jtop) < 0.01).sum())
res["T3_without_top_cluster"] = dict(observed=To, null_mean=float(T_wo.mean()), null_sd=float(T_wo.std()), p_perm=(1 + int((T_wo >= To).sum())) / 2001)
res["n_clusters_tested"] = int(len(kc))
res["n_clusters_with_p_lt_1e-3"] = int((pobs < 1e-3).sum()); res["second_smallest_p"] = float(np.sort(pobs)[1])
json.dump(res, open(R + "r2_F3_top_cluster_posthoc.json", "w"), indent=1, allow_nan=False)
print(json.dumps(res, indent=1))
