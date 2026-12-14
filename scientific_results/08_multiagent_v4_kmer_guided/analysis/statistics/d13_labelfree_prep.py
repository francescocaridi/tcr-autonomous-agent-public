#!/usr/bin/env python
"""D13 (H7) LABEL-FREE preparation. Reads NO labels (does not open d02_covariates.tsv label column or metadata labels).
Inputs: d02_repr/k4_pos2_unique.npy (central class = 4-mers fully inside junction[4:L-4] of canonical junctions, identical to D09),
        d02_repr/qc_per_repertoire.tsv, d09_main_arrays.npz (ALREADY-COMPUTED D09 real-label selection sets; read only to
        define the characterisation set -> no new label computation), d02_pairwise_sketch_shared.npy (shape check).
Outputs (work/statistics/):
  d13_prep.npz : scan-space indices (global witness count 19..454 = D09 band [0.02,0.5] applied globally), witness counts,
                 per-repertoire label-free sample properties, characterisation set (CS) and matched reference sets.
  d13_prep_log.json : timings, counts, synthetic-label scan timing (no real labels).
Seeds: reference sampling 2026121301; synthetic timing labels 777.
Threads: 1 (concurrent D14 on a 2-CPU machine)."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
import json, time, csv, datetime
import numpy as np

REPR = "/workspace/work/statistics/d02_repr"; WORK = "/workspace/work/statistics"
AA = "ACDEFGHIKLMNPQRSTVWY"
T0 = time.time(); log = {"start_utc": datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z", "labels_read": False}


def kstr(code, k=4):
    s = []
    for _ in range(k):
        s.append(AA[code % 20]); code //= 20
    return "".join(reversed(s))


k4 = np.load(os.path.join(REPR, "k4_pos2_unique.npy"), mmap_mode="r")
C = np.ascontiguousarray(k4[:, 1, :])  # (908,160000) uint32 central counts
n = C.shape[0]
T = C.sum(1, dtype=np.int64).astype(float)
wc = (C > 0).sum(0)  # global witness COUNT (label-free)
log["load_s"] = round(time.time() - T0, 1)
lo, hi = int(np.ceil(0.02 * n)), int(np.floor(0.5 * n))
scan = np.nonzero((wc >= lo) & (wc <= hi))[0]
rare_hi = int(np.floor(0.10 * n))
rare = np.nonzero((wc >= lo) & (wc <= rare_hi))[0]
log.update({"wc_scan_range": [lo, hi], "n_scan": int(len(scan)), "wc_rare_range": [lo, rare_hi], "n_rare": int(len(rare))})
# per-repertoire label-free sample properties
pres_rare = (C[:, rare] > 0)
rich_rare = pres_rare.sum(1).astype(float)          # distinct rare-band central 4-mers present
occ_rare = C[:, rare].sum(1, dtype=np.int64).astype(float)
X = np.column_stack([np.ones(n), np.log(T)])
b = np.linalg.lstsq(X, np.log(rich_rare), rcond=None)[0]
rich_resid = np.log(rich_rare) - X @ b            # rare-richness given central-position total (label-free, all rows)
log["rich_vs_logT_coef"] = [float(v) for v in b]
log["spearman_rich_T"] = float(np.corrcoef(np.argsort(np.argsort(rich_rare)), np.argsort(np.argsort(T)))[0, 1])
with open(os.path.join(REPR, "qc_per_repertoire.tsv")) as fh:
    q = list(csv.DictReader(fh, delimiter="\t"))
qcols = ["n_rows", "total_templates", "frac_templates_eq1", "top10_template_share", "len_mean", "len_sd", "d_frac_unknown",
         "v_frac_ambiguous", "v_frac_family_only", "frac_canonical", "frac_not_start_C"]
QC = np.array([[float(r[c]) for c in qcols] for r in q])
# ---------- characterisation set from D09 stored real selection (no new computation with labels) ----------
A = np.load(os.path.join(WORK, "d09_main_arrays.npz"))
sup = A["sup"]
cs = {}
for P in ["B0", "B0HX"]:
    S = A[f"realsets400__{P}"]  # (50 fold-sets, 2 directions, 400 ranked) indices into superset
    K = S.shape[0]
    for d, dn in enumerate(["enr", "dep"]):
        u, cnt = np.unique(S[:, d, :100].reshape(-1), return_counts=True)
        g = sup[u]; f = cnt / K
        cs[(P, dn)] = {int(gg): float(ff) for gg, ff in zip(g, f)}
log["d09_check_n_ge50pct"] = {f"{P}_{dn}": int(sum(v >= 0.5 for v in cs[(P, dn)].values())) for (P, dn) in cs}
CS = {}
for dn in ["enr", "dep"]:
    keys = set(k for P in ["B0", "B0HX"] for k, v in cs[(P, dn)].items() if v >= 0.5)
    CS[dn] = np.array(sorted(keys), dtype=np.int64)
assert len(set(CS["enr"]) & set(CS["dep"])) == 0
cs_all = np.r_[CS["enr"], CS["dep"]]
selfreq = np.array([[cs[(P, dn)].get(int(g), 0.0) for P in ["B0", "B0HX"]]
                    for dn in ["enr", "dep"] for g in CS[dn]])
log["CS_sizes"] = {dn: int(len(CS[dn])) for dn in CS}
log["CS_rare_sizes"] = {dn: int(((wc[CS[dn]] >= lo) & (wc[CS[dn]] <= rare_hi)).sum()) for dn in CS}
log["CS_wc_outside_scan"] = int(((wc[cs_all] < lo) | (wc[cs_all] > hi)).sum())
# D09-selected at any frequency (either pipeline/direction) -> excluded from matched references
anysel = np.array(sorted(set(k for v in cs.values() for k in v.keys())), dtype=np.int64)
# ---------- matched random reference R1: per CS motif 20 motifs with identical global witness count ----------
rng = np.random.default_rng(2026121301)
excl = np.zeros(C.shape[1], bool); excl[anysel] = True
pool_by_wc = {}
for j in scan:
    if not excl[j]:
        pool_by_wc.setdefault(int(wc[j]), []).append(int(j))
R1 = []; R1_owner = []
used = set()
for i, g in enumerate(cs_all):
    w0 = int(wc[g]); cand = [j for j in pool_by_wc.get(w0, []) if j not in used]
    dw = 1
    while len(cand) < 20:
        cand += [j for ww in (w0 - dw, w0 + dw) for j in pool_by_wc.get(ww, []) if j not in used]; dw += 1
    pick = rng.choice(np.array(cand), 20, replace=False)
    used.update(int(p) for p in pick)
    R1 += [int(p) for p in pick]; R1_owner += [i] * 20
R1 = np.array(R1, np.int64); R1_owner = np.array(R1_owner)
# R0: uniform random sample of 3000 rare-band motifs (not D09-selected) for broad baselines
pool_rare = np.array([j for j in rare if not excl[j]])
R0 = np.sort(rng.choice(pool_rare, 3000, replace=False))
log.update({"n_R1": int(len(R1)), "n_R0": int(len(R0)), "n_anysel_excluded": int(len(anysel))})
# ---------- scan timing with SYNTHETIC labels (no real labels) ----------
Xs = (C[:, scan] > 0).astype(np.float32)
del C
rs = np.random.default_rng(777)
Y = (rs.random((n, 200)) < 0.33).astype(np.float32)
t1 = time.time(); G = Xs.T @ Y; t_mm = time.time() - t1
log["scan_timing_synthetic"] = {"n_motifs": int(Xs.shape[1]), "P": 200, "seconds_XtY": round(t_mm, 2),
                                "projected_seconds_P2000x2variants": round(t_mm * 10 * 2, 1)}
sk = np.load(os.path.join(WORK, "d02_pairwise_sketch_shared.npy"), mmap_mode="r")
log["pairwise_sketch_shape"] = list(sk.shape)
np.savez_compressed(os.path.join(WORK, "d13_prep.npz"), scan=scan, rare=rare, wc=wc, T=T, rich_rare=rich_rare,
                    occ_rare=occ_rare, rich_resid=rich_resid, QC=QC, qcols=np.array(qcols), CS_enr=CS["enr"], CS_dep=CS["dep"],
                    selfreq=selfreq, anysel=anysel, R1=R1, R1_owner=R1_owner, R0=R0)
log["CS_enr_kmers"] = [kstr(int(g)) + f":wc{int(wc[g])}" for g in CS["enr"]]
log["CS_dep_kmers"] = [kstr(int(g)) + f":wc{int(wc[g])}" for g in CS["dep"]]
import resource
log["peak_rss_MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
log["seconds_total"] = round(time.time() - T0, 1)
log["end_utc"] = datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z"
with open(os.path.join(WORK, "d13_prep_log.json"), "w") as fh:
    json.dump(log, fh, indent=1)
print(json.dumps({k: v for k, v in log.items() if k not in ("CS_enr_kmers", "CS_dep_kmers")}, indent=1))
