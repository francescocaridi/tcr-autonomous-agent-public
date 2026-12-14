#!/usr/bin/env python
"""D08 label-free raw pass (no labels read). Builds expanded-compartment central 3-mer counts.

Per repertoire (metadata row order from d02_repr/index_repertoires.tsv), canonical junctions only (same definition as D02:
non-empty, only the 20 standard residues, starts with C, ends with F or W). Central = trim-4 central 3-mer positions
(m = min(p, q) >= 4 with q = L - p - 3; identical to D02 classes N4+C4+CENT).
Outputs (work/statistics/d08_k3c_multi.npz):
  cent_t2   (908,8000) uint32: central 3-mer counts over canonical junctions with templates >= 2, each junction once
  cent_t3   (908,8000) uint32: same for templates >= 3
  cent_t1   (908,8000) uint32: same for templates == 1 (singletons)
  per-repertoire scalars: n_canon, n_canon_t2, n_canon_t3, tmpl_canon, tmpl_canon_t2
  verification: for every repertoire, (cent_t1+cent_t2) must equal D02 k3_pos11_unique central sum and the
  template-weighted central counts must equal D02 k3_pos11_templates central sum (checked in-pass; mismatches recorded).
Usage: d08_rawpass.py timing N | full
Single process; BLAS threads limited to 1 (concurrent delegation on a 2-core machine)."""
import os, sys, time, json, datetime
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np

DATA = "/workspace/data/ds8"
REPR = "/workspace/work/statistics/d02_repr"
WORK = "/workspace/work/statistics"
RES = "/workspace/results/statistics"
AA = b"ACDEFGHIKLMNPQRSTVWY"
LUT = np.full(256, 255, dtype=np.int64)
for i, c in enumerate(AA):
    LUT[c] = i
HEADER = b"junction_aa\tv_call\tj_call\td_call\ttemplates"


def ragged_index(starts, lens):
    """global positions for ragged segments [starts[i], starts[i]+lens[i])"""
    tot = int(lens.sum())
    if tot == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    seg = np.repeat(np.arange(len(lens)), lens)
    off = np.arange(tot) - np.repeat(np.cumsum(lens) - lens, lens)
    return np.repeat(starts, lens) + off, seg


def process(fn):
    with open(os.path.join(DATA, fn), "rb") as fh:
        data = fh.read()
    assert b"\r" not in data, fn
    buf = np.frombuffer(data, dtype=np.uint8)
    nl = np.flatnonzero(buf == 10)
    if len(nl) == 0 or nl[-1] != len(buf) - 1:
        nl = np.r_[nl, len(buf)]
    assert data[:nl[0]] == HEADER, fn
    ls = np.r_[0, nl[:-1] + 1][1:]; le = nl[1:]  # body lines [ls, le)
    keep = le > ls
    ls = ls[keep]; le = le[keep]
    n = len(ls)
    tabs = np.flatnonzero(buf == 9)
    # each body line has exactly 4 tabs; header has 4
    assert len(tabs) == 4 * (n + 1), (fn, len(tabs), n)
    T = tabs[4:].reshape(n, 4)
    assert np.all(T[:, 0] >= ls) and np.all(T[:, 3] < le)
    # templates (digits between tab3+1 and line end)
    ts = T[:, 3] + 1; tl = le - ts
    assert tl.min() >= 1
    pos, seg = ragged_index(ts, tl)
    dig = buf[pos].astype(np.int64) - 48
    assert dig.min() >= 0 and dig.max() <= 9, fn
    pw = 10 ** (np.repeat(le, tl) - 1 - pos)
    tmpl = np.bincount(seg, weights=dig * pw, minlength=n).astype(np.int64)
    # junctions
    jl = T[:, 0] - ls
    pos, seg = ragged_index(ls, jl)
    codes = LUT[buf[pos]]
    bad = np.bincount(seg, weights=(codes == 255).astype(float), minlength=n) > 0
    first = buf[ls]; last = buf[np.maximum(T[:, 0] - 1, ls)]
    canon = (jl > 0) & ~bad & (first == ord("C")) & ((last == ord("F")) | (last == ord("W")))
    # 3-mers at central positions of canonical junctions with L>=3
    L = jl
    nk = np.where(canon, np.maximum(L - 2, 0), 0)
    kpos, kseg = ragged_index(ls, nk)  # kpos = global byte index of kmer start
    p = kpos - ls[kseg]
    q = L[kseg] - p - 3
    cen = np.minimum(p, q) >= 4
    kpos = kpos[cen]; kseg = kseg[cen]
    code = LUT[buf[kpos]] * 400 + LUT[buf[kpos + 1]] * 20 + LUT[buf[kpos + 2]]
    tk = tmpl[kseg]
    out = {
        "cent_t1": np.bincount(code[tk == 1], minlength=8000),
        "cent_t2": np.bincount(code[tk >= 2], minlength=8000),
        "cent_t3": np.bincount(code[tk >= 3], minlength=8000),
        "cent_w": np.bincount(code, weights=tk.astype(float), minlength=8000),
        "n_rows": n, "n_canon": int(canon.sum()), "n_canon_t2": int((canon & (tmpl >= 2)).sum()),
        "n_canon_t3": int((canon & (tmpl >= 3)).sum()), "tmpl_total": int(tmpl.sum()),
        "tmpl_canon": int(tmpl[canon].sum()), "tmpl_canon_t2": int(tmpl[canon & (tmpl >= 2)].sum()),
        "n_tmpl_le0": int((tmpl <= 0).sum()),
    }
    return out


def main():
    mode = sys.argv[1]
    with open(os.path.join(REPR, "index_repertoires.tsv")) as fh:
        fh.readline()
        idx = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    assert [int(r[0]) for r in idx] == list(range(len(idx)))
    N = len(idx) if mode == "full" else int(sys.argv[2])
    k3u = np.load(os.path.join(REPR, "k3_pos11_unique.npy"), mmap_mode="r")
    k3t = np.load(os.path.join(REPR, "k3_pos11_templates.npy"), mmap_mode="r")
    CI = [4, 9, 10]
    res = {k: np.zeros((N, 8000), np.uint32) for k in ["cent_t1", "cent_t2", "cent_t3"]}
    sc = {k: np.zeros(N, np.int64) for k in ["n_rows", "n_canon", "n_canon_t2", "n_canon_t3", "tmpl_total", "tmpl_canon", "tmpl_canon_t2", "n_tmpl_le0"]}
    mism_u = []; mism_w = []
    t0 = time.time(); tf = []
    for i in range(N):
        t1 = time.time()
        o = process(idx[i][2])
        for k in res:
            res[k][i] = o[k]
        for k in sc:
            sc[k][i] = o[k]
        refu = np.asarray(k3u[i, CI, :], dtype=np.int64).sum(0)
        refw = np.asarray(k3t[i, CI, :], dtype=np.int64).sum(0)
        if not np.array_equal(refu, o["cent_t1"].astype(np.int64) + o["cent_t2"]):
            mism_u.append(i)
        if not np.array_equal(refw, np.rint(o["cent_w"]).astype(np.int64)):
            mism_w.append(i)
        tf.append(time.time() - t1)
        if (i + 1) % 100 == 0:
            print(f"{i + 1} files {time.time() - t0:.1f}s mism_u={len(mism_u)} mism_w={len(mism_w)}", flush=True)
    info = {"mode": mode, "n_files": N, "seconds": round(time.time() - t0, 1), "per_file_mean_s": float(np.mean(tf)),
            "per_file_max_s": float(np.max(tf)), "n_mismatch_unique_vs_D02": len(mism_u), "n_mismatch_weighted_vs_D02": len(mism_w),
            "mismatch_rows_unique": mism_u[:20], "mismatch_rows_weighted": mism_w[:20],
            "n_rows_total": int(sc["n_rows"].sum()), "n_tmpl_le0_total": int(sc["n_tmpl_le0"].sum()),
            "end": datetime.datetime.now().isoformat(timespec="seconds")}
    print(json.dumps(info, indent=1))
    if mode == "full":
        np.savez_compressed(os.path.join(WORK, "d08_k3c_multi.npz"), **res, **sc,
                            rid=np.array([r[1] for r in idx]))
        json.dump(info, open(os.path.join(RES, "D08_rawpass_verification.json"), "w"), indent=1)
    else:
        json.dump(info, open(os.path.join(WORK, "d08_rawpass_timing.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
