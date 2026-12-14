#!/usr/bin/env python
"""D28 (executes D25 frozen plan, H10) LABEL-FREE raw pass. No metadata labels are read (file order from
d02_repr/index_repertoires.tsv; V-set from D02_vcall_vocabulary.tsv; length weights from D02 canonical length histogram).

Per repertoire, canonical junctions only (D02 definition: non-empty, 20 standard residues, starts C, ends F/W), each row once
(templates NOT used). Deep-central 3-mers = D02 class CENT: p = 0-based start, q = L-p-3, m = min(p,q) >= 5.
V set (frozen rule, D25 s3): gene-level calls matching ^TCRBV\\d\\d-\\d\\d$, present in all 908 repertoires, total rows >= 0.25% of
all rows. Every other call (family-level, slash-ambiguous, orphon 'or', 'unknown', genes not in the set) -> 'other' bucket.
Outputs per repertoire:
  C[i,v,k]   deep-central 3-mer counts per selected V (+ last slot 'other', used only for verification)
  NLEN[i,v,L] canonical junction length histogram per V (+ other), L = 0..59, 60 = >=60
  NROWS[i,v] all rows (any junction) per V (+ other)
  WDSVL[i,k] direct standardisation over V x length-bin strata (bins 13-14 / 15-16 / >=17), weights w_v (D02 vocabulary rows,
             renormalised over the set) x w_b (global D02 canonical length shares, renormalised over the 3 bins); empty stratum
             (v,b) -> rep's own pooled-length f[i,v,.] (substitution counted); V with no deep-central k-mer -> weights renormalised
             over the remaining V (counted).
Verification (per repertoire, exact): sum_v C[i,v,:] + other == D02 k3_pos11_unique[i, CENT(10), :]; and per selected V the
canonical row count sum_L NLEN[i,v,L] == D02 v_usage canonical_unique[i, v].
Usage: d28_rawpass.py vset | timing N | chunks [budget_seconds] | merge
Chunks of 50 files are checkpointed to work/statistics/d28_rawpass_chunks/ (re-running skips completed chunks)."""
import os, sys, re, time, json, csv, datetime
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np

DATA = "/workspace/data/ds8"
REPR = "/workspace/work/statistics/d02_repr"
WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
CHUNKDIR = os.path.join(WORK, "d28_rawpass_chunks")
VSET_PATH = os.path.join(WORK, "d28_vset.json")
AA = b"ACDEFGHIKLMNPQRSTVWY"
LUT = np.full(256, 255, dtype=np.int64)
for _i, _c in enumerate(AA):
    LUT[_c] = _i
HEADER = b"junction_aa\tv_call\tj_call\td_call\ttemplates"
CHUNK = 50
TOTAL_ROWS = 93636523
LEN_CAP = 60


def ragged_index(starts, lens):
    tot = int(lens.sum())
    if tot == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    seg = np.repeat(np.arange(len(lens)), lens)
    off = np.arange(tot) - np.repeat(np.cumsum(lens) - lens, lens)
    return np.repeat(starts, lens) + off, seg


def make_vset():
    with open(os.path.join(RES, "D02_vcall_vocabulary.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tot = sum(int(r["total_rows"]) for r in rows)
    assert tot == TOTAL_ROWS, tot
    thr = 0.0025 * tot
    sel = [r for r in rows if re.fullmatch(r"TCRBV\d\d-\d\d", r["call"]) and int(r["n_repertoires_present"]) == 908
           and int(r["total_rows"]) >= thr]
    sel = sorted(sel, key=lambda r: r["call"])
    names = [r["call"] for r in sel]
    vrows = np.array([int(r["total_rows"]) for r in sel], float)
    excluded_gene_level = [(r["call"], int(r["total_rows"]), int(r["n_repertoires_present"])) for r in rows
                           if re.fullmatch(r"TCRBV\d\d-\d\d", r["call"]) and r["call"] not in names]
    H = np.load(os.path.join(REPR, "junction_length_hist_canonical.npy")).astype(np.int64).sum(0)
    lb = np.array([H[13:15].sum(), H[15:17].sum(), H[17:].sum()], float)
    out = {"rule": "^TCRBV\\d\\d-\\d\\d$, n_repertoires_present == 908, total_rows >= 0.25% of all rows",
           "threshold_rows": thr, "n_genes": len(names), "genes": names, "total_rows_selected": int(vrows.sum()),
           "row_coverage_fraction_all_rows": float(vrows.sum() / tot),
           "w_v": (vrows / vrows.sum()).tolist(),
           "length_bins": ["13-14", "15-16", ">=17"], "w_b": (lb / lb.sum()).tolist(),
           "global_canonical_length_counts_bins": lb.tolist(),
           "excluded_gene_level_calls": excluded_gene_level, "labels_used": False,
           "created": datetime.datetime.now().isoformat(timespec="seconds")}
    json.dump(out, open(VSET_PATH, "w"), indent=1)
    return out


def load_vset():
    return json.load(open(VSET_PATH))


def process(fn, vmap, nV, w_v, w_b):
    with open(os.path.join(DATA, fn), "rb") as fh:
        data = fh.read()
    assert b"\r" not in data, fn
    buf = np.frombuffer(data, dtype=np.uint8)
    nl = np.flatnonzero(buf == 10)
    if len(nl) == 0 or nl[-1] != len(buf) - 1:
        nl = np.r_[nl, len(buf)]
    assert data[:nl[0]] == HEADER, fn
    ls = np.r_[0, nl[:-1] + 1][1:]; le = nl[1:]
    keep = le > ls
    ls = ls[keep]; le = le[keep]
    n = len(ls)
    tabs = np.flatnonzero(buf == 9)
    assert len(tabs) == 4 * (n + 1), (fn, len(tabs), n)
    T = tabs[4:].reshape(n, 4)
    assert np.all(T[:, 0] >= ls) and np.all(T[:, 3] < le)
    # V call per row
    vs = (T[:, 0] + 1).tolist(); ve = T[:, 1].tolist()
    vid = np.fromiter((vmap.get(data[a:b], nV) for a, b in zip(vs, ve)), dtype=np.int64, count=n)
    # junctions
    jl = T[:, 0] - ls
    pos, seg = ragged_index(ls, jl)
    codes = LUT[buf[pos]]
    bad = np.bincount(seg, weights=(codes == 255).astype(float), minlength=n) > 0
    first = buf[ls]; last = buf[np.maximum(T[:, 0] - 1, ls)]
    canon = (jl > 0) & ~bad & (first == ord("C")) & ((last == ord("F")) | (last == ord("W")))
    L = jl
    nk = np.where(canon, np.maximum(L - 2, 0), 0)
    kpos, kseg = ragged_index(ls, nk)
    p = kpos - ls[kseg]
    q = L[kseg] - p - 3
    cen = np.minimum(p, q) >= 5
    kpos = kpos[cen]; kseg = kseg[cen]
    code = LUT[buf[kpos]] * 400 + LUT[buf[kpos + 1]] * 20 + LUT[buf[kpos + 2]]
    kv = vid[kseg]
    C = np.bincount(kv * 8000 + code, minlength=(nV + 1) * 8000).reshape(nV + 1, 8000)
    # V x length-bin strata (selected V only)
    Lk = L[kseg]
    b = np.where(Lk <= 14, 0, np.where(Lk <= 16, 1, 2))
    assert Lk.min() >= 13 if len(Lk) else True
    s = kv < nV
    C3 = np.bincount((kv[s] * 3 + b[s]) * 8000 + code[s], minlength=nV * 3 * 8000).reshape(nV, 3, 8000).astype(np.float64)
    Nv = C[:nV].sum(1).astype(np.float64)
    N3 = C3.sum(2)
    fv = np.zeros((nV, 8000))
    okv = Nv > 0
    fv[okv] = C[:nV][okv] / Nv[okv, None]
    f3 = np.where(N3[:, :, None] > 0, C3 / np.maximum(N3, 1)[:, :, None], fv[:, None, :])
    n_sub = int(((N3 == 0) & okv[:, None]).sum())
    wv = np.where(okv, w_v, 0.0); wv = wv / wv.sum()
    wdsvl = np.einsum("v,b,vbk->k", wv, w_b, f3)
    NLEN = np.bincount(vid[canon] * (LEN_CAP + 1) + np.minimum(L[canon], LEN_CAP), minlength=(nV + 1) * (LEN_CAP + 1)).reshape(nV + 1, LEN_CAP + 1)
    NROWS = np.bincount(vid, minlength=nV + 1)
    return {"C": C, "NLEN": NLEN, "NROWS": NROWS, "WDSVL": wdsvl, "n_sub_stratum": n_sub, "n_v_empty": int((~okv).sum()), "n_rows": n}


def read_index():
    with open(os.path.join(REPR, "index_repertoires.tsv")) as fh:
        fh.readline()
        idx = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    assert [int(r[0]) for r in idx] == list(range(len(idx)))
    return idx


def run_range(i0, i1, vset, k3u, vref):
    names = vset["genes"]; nV = len(names)
    vmap = {nm.encode(): j for j, nm in enumerate(names)}
    w_v = np.array(vset["w_v"]); w_b = np.array(vset["w_b"])
    idx = read_index()
    m = i1 - i0
    C = np.zeros((m, nV + 1, 8000), np.uint32); NLEN = np.zeros((m, nV + 1, LEN_CAP + 1), np.uint32)
    NROWS = np.zeros((m, nV + 1), np.int64); WDSVL = np.zeros((m, 8000)); nsub = np.zeros(m, np.int64); nve = np.zeros(m, np.int64)
    mism_k = []; mism_v = []; tf = []
    for j, i in enumerate(range(i0, i1)):
        t1 = time.time()
        o = process(idx[i][2], vmap, nV, w_v, w_b)
        C[j] = o["C"]; NLEN[j] = o["NLEN"]; NROWS[j] = o["NROWS"]; WDSVL[j] = o["WDSVL"]; nsub[j] = o["n_sub_stratum"]; nve[j] = o["n_v_empty"]
        ref = np.asarray(k3u[i, 10, :], dtype=np.int64)
        if not np.array_equal(ref, o["C"].sum(0).astype(np.int64)):
            mism_k.append(i)
        if not np.array_equal(vref[i], o["NLEN"][:nV].sum(1).astype(np.int64)):
            mism_v.append(i)
        tf.append(time.time() - t1)
    return C, NLEN, NROWS, WDSVL, nsub, nve, mism_k, mism_v, tf


def d02_vref(names):
    v = np.load(os.path.join(REPR, "v_usage.npz"), allow_pickle=True)
    voc = [str(x) for x in v["vocab"]]
    cu = v["canonical_unique"]
    return np.column_stack([cu[:, voc.index(nm)] for nm in names]).astype(np.int64)


def main():
    mode = sys.argv[1]
    if mode == "vset":
        o = make_vset()
        print(json.dumps({k: o[k] for k in ["n_genes", "genes", "row_coverage_fraction_all_rows", "w_b", "excluded_gene_level_calls"]}, indent=0))
        return
    vset = load_vset(); names = vset["genes"]; nV = len(names)
    k3u = np.load(os.path.join(REPR, "k3_pos11_unique.npy"), mmap_mode="r")
    vref = d02_vref(names)
    idx = read_index(); N = len(idx)
    if mode == "timing":
        n = int(sys.argv[2]); t0 = time.time()
        C, NLEN, NROWS, WDSVL, nsub, nve, mk, mv, tf = run_range(0, n, vset, k3u, vref)
        info = {"mode": "timing", "n_files": n, "seconds": round(time.time() - t0, 2), "per_file_mean_s": float(np.mean(tf)),
                "per_file_max_s": float(np.max(tf)), "n_mismatch_kmer": len(mk), "n_mismatch_vcanon": len(mv),
                "max_count": int(C[:, :nV].max()), "n_sub_stratum_total": int(nsub.sum()), "n_v_empty_total": int(nve.sum()),
                "rows": int(NROWS.sum()), "rows_other_frac": float(NROWS[:, nV].sum() / NROWS.sum()),
                "projected_full_seconds": float(np.mean(tf) * N), "end": datetime.datetime.now().isoformat(timespec="seconds")}
        json.dump(info, open(os.path.join(WORK, "d28_rawpass_timing.json"), "w"), indent=1)
        print(json.dumps(info, indent=1))
        return
    if mode == "chunks":
        budget = float(sys.argv[2]) if len(sys.argv) > 2 else 480.0
        os.makedirs(CHUNKDIR, exist_ok=True)
        t0 = time.time()
        for c0 in range(0, N, CHUNK):
            path = os.path.join(CHUNKDIR, f"chunk_{c0:04d}.npz")
            if os.path.exists(path):
                continue
            if time.time() - t0 > budget:
                print("budget reached; stopping before chunk", c0, flush=True); break
            c1 = min(N, c0 + CHUNK)
            C, NLEN, NROWS, WDSVL, nsub, nve, mk, mv, tf = run_range(c0, c1, vset, k3u, vref)
            tmp = path + ".tmp.npz"
            np.savez(tmp, C=C, NLEN=NLEN, NROWS=NROWS, WDSVL=WDSVL, nsub=nsub, nve=nve, mism_k=np.array(mk, np.int64),
                     mism_v=np.array(mv, np.int64), tf=np.array(tf), c0=c0, c1=c1)
            os.replace(tmp, path)
            print(f"chunk {c0}-{c1} done {np.sum(tf):.1f}s mism_k={len(mk)} mism_v={len(mv)} elapsed {time.time() - t0:.1f}s", flush=True)
        done = sum(os.path.exists(os.path.join(CHUNKDIR, f"chunk_{c0:04d}.npz")) for c0 in range(0, N, CHUNK))
        print("chunks complete:", done, "of", len(range(0, N, CHUNK)), flush=True)
        return
    if mode == "merge":
        t0 = time.time()
        C = np.zeros((N, nV, 8000), np.uint16); OTHER = np.zeros((N, 8000), np.uint32)
        NLEN = np.zeros((N, nV + 1, LEN_CAP + 1), np.uint32); NROWS = np.zeros((N, nV + 1), np.int64); WDSVL = np.zeros((N, 8000))
        nsub = np.zeros(N, np.int64); nve = np.zeros(N, np.int64); mk = []; mv = []; tf = []; maxc = 0
        for c0 in range(0, N, CHUNK):
            z = np.load(os.path.join(CHUNKDIR, f"chunk_{c0:04d}.npz"))
            c1 = int(z["c1"]); Cc = z["C"]
            maxc = max(maxc, int(Cc[:, :nV].max()))
            assert Cc[:, :nV].max() < 65535, "uint16 overflow"
            C[c0:c1] = Cc[:, :nV].astype(np.uint16); OTHER[c0:c1] = Cc[:, nV]
            NLEN[c0:c1] = z["NLEN"]; NROWS[c0:c1] = z["NROWS"]; WDSVL[c0:c1] = z["WDSVL"]; nsub[c0:c1] = z["nsub"]; nve[c0:c1] = z["nve"]
            mk += list(z["mism_k"]); mv += list(z["mism_v"]); tf += list(z["tf"])
        # independent re-verification of the merged arrays against D02 (exact)
        bad_k = []
        for i in range(N):
            if not np.array_equal(C[i].astype(np.int64).sum(0) + OTHER[i], np.asarray(k3u[i, 10, :], dtype=np.int64)):
                bad_k.append(i)
        bad_v = np.nonzero((NLEN[:, :nV].astype(np.int64).sum(2) != vref).any(1))[0].tolist()
        Nv = C.astype(np.int64).sum(2)
        np.savez(os.path.join(WORK, "d28_withinV_arrays.npz"), C=C, OTHER=OTHER, NLEN=NLEN, NROWS=NROWS, WDSVL=WDSVL, nsub=nsub, nve=nve,
                 genes=np.array(names), rid=np.array([r[1] for r in idx]))
        cov_rows = float(NROWS[:, :nV].sum() / NROWS.sum())
        cov_dc = float(Nv.sum() / (Nv.sum() + OTHER.astype(np.int64).sum()))
        per_rep_cov = Nv.sum(1) / (Nv.sum(1) + OTHER.astype(np.int64).sum(1))
        info = {"status": "complete", "n_files": N, "n_genes": nV, "genes": names,
                "verification_kmer_sum_equals_D02_CENT_exact": {"n_mismatch_in_pass": len(mk), "n_mismatch_merged": len(bad_k),
                                                                 "mismatch_rows": bad_k[:20]},
                "verification_per_V_canonical_rows_equal_D02_v_usage": {"n_mismatch_in_pass": len(mv), "n_mismatch_merged": len(bad_v),
                                                                         "mismatch_rows": bad_v[:20]},
                "max_count_per_cell": maxc, "uint16_overflow": False,
                "total_rows": int(NROWS.sum()), "row_coverage_selected_V": cov_rows,
                "deep_central_kmer_coverage_selected_V": cov_dc,
                "per_rep_deep_central_coverage_min_median_max": [float(per_rep_cov.min()), float(np.median(per_rep_cov)), float(per_rep_cov.max())],
                "n_rep_V_with_zero_deep_central": int((Nv == 0).sum()), "n_reps_with_any_empty_V": int((Nv == 0).any(1).sum()),
                "min_deep_central_per_rep_V": int(Nv.min()), "median_deep_central_per_rep_V": float(np.median(Nv)),
                "wdsvl_substituted_strata_total": int(nsub.sum()), "wdsvl_reps_with_substitution": int((nsub > 0).sum()),
                "wdsvl_v_empty_renormalised_total": int(nve.sum()),
                "pass_seconds_sum": float(np.sum(tf)), "per_file_mean_s": float(np.mean(tf)), "per_file_max_s": float(np.max(tf)),
                "merge_seconds": round(time.time() - t0, 1), "labels_used": False,
                "end": datetime.datetime.now().isoformat(timespec="seconds")}
        json.dump(info, open(os.path.join(RES, "D28_H10_rawpass_verification.json"), "w"), indent=1)
        print(json.dumps(info, indent=1))
        return
    raise ValueError(mode)


if __name__ == "__main__":
    main()
