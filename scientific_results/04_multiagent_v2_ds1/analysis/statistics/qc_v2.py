"""QC of discovery_320. Seeds: 0 for CV. Outputs to /workspace/results/statistics/."""
import gzip, csv, io, os, time, json
import numpy as np
from scipy import sparse
from scipy.stats import mannwhitneyu

D = "/workspace/data/discovery_320/"
OUT = "/workspace/results/statistics/"
t0 = time.time()

# metadata (gz or plain)
mp = D + "metadata.csv.gz"
raw = gzip.open(mp, "rt").read() if os.path.exists(mp) else open(D + "metadata.csv").read()
meta = list(csv.DictReader(io.StringIO(raw)))
print("metadata fields", list(meta[0].keys()), "n", len(meta))

rows = []
hashes = []
lenhist = []
fp = []
cols_seen = set()
for m in meta:
    f = D + m["filename"]
    with gzip.open(f, "rt") as fh:
        rd = csv.reader(fh, delimiter="\t")
        hdr = next(rd)
        cols_seen.add(tuple(hdr))
        j = hdr.index("junction_aa")
        seqs = []
        nempty = 0
        for r in rd:
            s = r[j] if j < len(r) else ""
            if not s:
                nempty += 1
                continue
            seqs.append(s)
    n = len(seqs)
    cnt = {}
    for s in seqs:
        cnt[s] = cnt.get(s, 0) + 1
    u = len(cnt)
    L = np.array([len(s) for s in cnt])           # unique-sequence lengths
    Lr = np.array([len(s) for s in seqs])         # row lengths
    noncanon = sum(1 for s in cnt if not s.isalpha() or not s.isupper())
    maxc = max(cnt.values())
    h = np.array(sorted(hash(s) & 0x7FFFFFFFFFFFFFFF for s in cnt), dtype=np.int64)
    hashes.append(h)
    fp.append(hash(h.tobytes()))
    rows.append(dict(repertoire_id=m["repertoire_id"], filename=m["filename"],
                     label=int(float(m["label_positive"] in ("True", "true", "1", "1.0")) ),
                     n_rows=n, n_empty=nempty, n_unique=u, dup_frac=1 - u / max(n, 1),
                     max_row_mult=maxc, n_noncanonical=noncanon,
                     len_mean_unique=L.mean(), len_sd_unique=L.std(), len_median_unique=float(np.median(L)),
                     len_mean_rows=Lr.mean(), frac_len_lt10=float((L < 10).mean()), frac_len_gt18=float((L > 18).mean())))
print("read time %.1fs; header variants: %s" % (time.time() - t0, cols_seen))

y = np.array([r["label"] for r in rows])
print("labels pos/neg", y.sum(), (1 - y).sum())

def auc(x, y):
    u = mannwhitneyu(x[y == 1], x[y == 0], alternative="two-sided")
    return u.statistic / ((y == 1).sum() * (y == 0).sum()), u.pvalue

summ = {}
lines = []
for k in ["n_rows", "n_unique", "dup_frac", "max_row_mult", "len_mean_unique", "len_sd_unique",
          "len_median_unique", "frac_len_lt10", "frac_len_gt18", "n_noncanonical", "n_empty"]:
    x = np.array([r[k] for r in rows], float)
    a, p = auc(x, y) if np.ptp(x) > 0 else (0.5, 1.0)
    summ[k] = dict(auc_pos_gt_neg=a, mwu_p=p, med_pos=float(np.median(x[y == 1])), med_neg=float(np.median(x[y == 0])),
                   min=float(x.min()), max=float(x.max()), q25=float(np.percentile(x, 25)), q75=float(np.percentile(x, 75)))
    lines.append("%-18s AUC=%.3f p=%.3g med_pos=%.4g med_neg=%.4g range=[%.4g,%.4g]" %
                 (k, a, p, summ[k]["med_pos"], summ[k]["med_neg"], x.min(), x.max()))
print("\n".join(lines))

# depth-only CV AUC
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, cross_val_predict, StratifiedKFold
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
X = np.log10(np.array([[r["n_rows"], r["n_unique"]] for r in rows], float) + 1)
aucs = []
for seed in range(10):
    p = cross_val_predict(make_pipeline(StandardScaler(), LogisticRegression()), X, y,
                          cv=StratifiedKFold(5, shuffle=True, random_state=seed), method="predict_proba")[:, 1]
    aucs.append(roc_auc_score(y, p))
print("depth-only (log rows, log unique) CV AUC mean %.3f sd %.3f" % (np.mean(aucs), np.std(aucs)))
# composition-only (length stats) CV AUC
X2 = np.array([[r["len_mean_unique"], r["len_sd_unique"], r["frac_len_lt10"], r["frac_len_gt18"]] for r in rows])
aucs2 = []
for seed in range(10):
    p = cross_val_predict(make_pipeline(StandardScaler(), LogisticRegression()), X2, y,
                          cv=StratifiedKFold(5, shuffle=True, random_state=seed), method="predict_proba")[:, 1]
    aucs2.append(roc_auc_score(y, p))
print("length-summary CV AUC mean %.3f sd %.3f" % (np.mean(aucs2), np.std(aucs2)))

# cross-repertoire overlap
allh = np.concatenate(hashes)
uh, inv, cnts = np.unique(allh, return_inverse=True, return_counts=True)
print("total unique rows-after-dedup %d, global unique seqs %d" % (len(allh), len(uh)))
ind = np.concatenate([np.full(len(h), i) for i, h in enumerate(hashes)])
M = sparse.csr_matrix((np.ones(len(allh), np.float32), (ind, inv)), shape=(len(hashes), len(uh)))
S = (M @ M.T).toarray()
nu = np.diag(S).copy()
np.fill_diagonal(S, 0)
J = S / (nu[:, None] + nu[None, :] - S)
iu = np.triu_indices(len(hashes), 1)
Jv = J[iu]
same = (y[iu[0]] == y[iu[1]])
print("pairwise Jaccard: median %.2e mean %.2e max %.3f; frac>0.5: %.4f" % (np.median(Jv), Jv.mean(), Jv.max(), (Jv > 0.5).mean()))
print("Jaccard mean same-label %.3e diff-label %.3e" % (Jv[same].mean(), Jv[~same].mean()))
top = np.argsort(-Jv)[:15]
pairs = []
for t in top:
    a, b = iu[0][t], iu[1][t]
    pairs.append((rows[a]["repertoire_id"], rows[b]["repertoire_id"], int(S[a, b]), float(Jv[t]), int(y[a]), int(y[b])))
    print("top pair", pairs[-1])
frac_shared_max = (S / nu[:, None]).max(1)
print("max fraction of a repertoire's unique seqs found in one other repertoire: max %.3f median %.4f" % (frac_shared_max.max(), np.median(frac_shared_max)))
dupfp = len(fp) - len(set(fp))
print("exact duplicate unique-sets (fingerprint):", dupfp)

# publicness
pub_counts = {k: int((cnts >= k).sum()) for k in (2, 3, 5, 10, 20, 50)}
print("seqs in >=k repertoires:", pub_counts)
# publicness by label (seqs present in >=2 repertoires): per-rep fraction of unique seqs that are public (>=2)
pubflag = (cnts >= 2)[inv]
pf = np.array([pubflag[ind == i].mean() for i in range(len(hashes))])
a, p = auc(pf, y)
print("per-rep fraction public(>=2 reps) AUC %.3f p %.3g" % (a, p))
for i, r in enumerate(rows):
    r["frac_public_ge2"] = pf[i]
    r["max_jaccard_other"] = float(J[i].max())

# per-rep table
keys = list(rows[0].keys())
with open(OUT + "qc_per_repertoire.tsv", "w") as fo:
    fo.write("\t".join(keys) + "\n")
    for r in rows:
        fo.write("\t".join(("%.6g" % r[k]) if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")
json.dump(dict(group_comparison=summ, depth_cv_auc=aucs, length_cv_auc=aucs2, public_counts=pub_counts,
               top_pairs=pairs, jaccard_median=float(np.median(Jv)), jaccard_max=float(Jv.max()),
               exact_dup_sets=dupfp, global_unique=int(len(uh)), total_unique_rows=int(len(allh)),
               frac_public_auc=a, frac_public_p=p),
          open(OUT + "qc_summary.json", "w"), indent=1)
np.save("/workspace/work/statistics/qc_jaccard.npy", J.astype(np.float32))
print("done %.1fs" % (time.time() - t0))
