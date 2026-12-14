#!/usr/bin/env python
"""D13 LABEL-FREE raw pass: extract every canonical junction that carries a TARGET central 4-mer.
Central 4-mer = start p, q = L - p - 4, min(p, q) >= 4 (fully inside junction[4:L-4]); canonical = non-empty, 20 standard
residues only, starts with C, ends with F or W (identical to D02/D09). No labels are read.
Targets = global witness count in [14, 90] (rare superset) U CS_enr U CS_dep U R1 U R0 (from d13_prep.npz)
          U optional work/statistics/d13_extra_targets.npy (scan-derived motifs, if present).
Per file verification: per-target central counts must equal D02 k4_pos2_unique central counts.
Outputs (full mode): work/statistics/d13_junctions.npz
  hit_rep, hit_code, hit_pos, hit_jid  : one row per (junction, target 4-mer occurrence)
  j_rep, j_aa, j_v, j_j, j_d, j_tmpl   : junction table (one row per distinct carrying junction per repertoire)
Usage: d13_rawpass.py timing N | full"""
import os, sys, time, json, datetime
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

DATA = "/workspace/data/ds8"; REPR = "/workspace/work/statistics/d02_repr"; WORK = "/workspace/work/statistics"
AA = b"ACDEFGHIKLMNPQRSTVWY"
LUT = np.full(256, 255, dtype=np.int64)
for i, c in enumerate(AA):
    LUT[c] = i
HEADER = b"junction_aa\tv_call\tj_call\td_call\ttemplates"


def ragged_index(starts, lens):
    tot = int(lens.sum())
    if tot == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    seg = np.repeat(np.arange(len(lens)), lens)
    off = np.arange(tot) - np.repeat(np.cumsum(lens) - lens, lens)
    return np.repeat(starts, lens) + off, seg


def process(fn, tgt):
    with open(os.path.join(DATA, fn), "rb") as fh:
        data = fh.read()
    buf = np.frombuffer(data, dtype=np.uint8)
    nl = np.flatnonzero(buf == 10)
    if len(nl) == 0 or nl[-1] != len(buf) - 1:
        nl = np.r_[nl, len(buf)]
    assert data[:nl[0]] == HEADER, fn
    ls = np.r_[0, nl[:-1] + 1][1:]; le = nl[1:]
    keep = le > ls; ls = ls[keep]; le = le[keep]; n = len(ls)
    tabs = np.flatnonzero(buf == 9)
    assert len(tabs) == 4 * (n + 1), fn
    TB = tabs[4:].reshape(n, 4)
    jl = TB[:, 0] - ls
    pos, seg = ragged_index(ls, jl)
    codes = LUT[buf[pos]]
    bad = np.bincount(seg, weights=(codes == 255).astype(float), minlength=n) > 0
    first = buf[ls]; last = buf[np.maximum(TB[:, 0] - 1, ls)]
    canon = (jl > 0) & ~bad & (first == ord("C")) & ((last == ord("F")) | (last == ord("W")))
    L = jl
    nk = np.where(canon, np.maximum(L - 3, 0), 0)
    kpos, kseg = ragged_index(ls, nk)
    p = kpos - ls[kseg]; q = L[kseg] - p - 4
    cen = np.minimum(p, q) >= 4
    kpos = kpos[cen]; kseg = kseg[cen]; p = p[cen]
    code = LUT[buf[kpos]] * 8000 + LUT[buf[kpos + 1]] * 400 + LUT[buf[kpos + 2]] * 20 + LUT[buf[kpos + 3]]
    h = tgt[code]
    hc = code[h]; hs = kseg[h]; hp = p[h]
    ul, inv = np.unique(hs, return_inverse=True)
    aa = []; vv = []; jj = []; dd = []; tt = []
    for li in ul:
        a = ls[li]; t = TB[li]
        aa.append(data[a:t[0]]); vv.append(data[t[0] + 1:t[1]]); jj.append(data[t[1] + 1:t[2]])
        dd.append(data[t[2] + 1:t[3]]); tt.append(int(data[t[3] + 1:le[li]]))
    return hc, hp, inv, aa, vv, jj, dd, tt, n


def main():
    mode = sys.argv[1]
    with open(os.path.join(REPR, "index_repertoires.tsv")) as fh:
        fh.readline()
        idx = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    N = len(idx) if mode == "full" else int(sys.argv[2])
    P = np.load(os.path.join(WORK, "d13_prep.npz"))
    wc = P["wc"]
    tl = np.nonzero((wc >= 14) & (wc <= 90))[0]
    parts = [tl, P["CS_enr"], P["CS_dep"], P["R1"], P["R0"]]
    ex = os.path.join(WORK, "d13_extra_targets.npy")
    n_extra = 0
    if os.path.exists(ex):
        e = np.load(ex); parts.append(e); n_extra = int(len(e))
    targets = np.unique(np.concatenate(parts)).astype(np.int64)
    tgt = np.zeros(160000, bool); tgt[targets] = True
    k4 = np.load(os.path.join(REPR, "k4_pos2_unique.npy"), mmap_mode="r")
    H = {k: [] for k in ["rep", "code", "pos", "jid"]}
    J = {k: [] for k in ["rep", "aa", "v", "j", "d", "tmpl"]}
    mism = []; t0 = time.time(); jbase = 0
    for i in range(N):
        hc, hp, inv, aa, vv, jj, dd, tt, nrow = process(idx[i][2], tgt)
        ref = np.asarray(k4[i, 1, targets], dtype=np.int64)
        got = np.bincount(np.searchsorted(targets, hc), minlength=len(targets))
        if not np.array_equal(ref, got):
            mism.append(i)
        H["rep"].append(np.full(len(hc), i, np.int16)); H["code"].append(hc.astype(np.int32))
        H["pos"].append(hp.astype(np.int8)); H["jid"].append((inv + jbase).astype(np.int32))
        J["rep"].append(np.full(len(aa), i, np.int16)); J["aa"] += aa; J["v"] += vv; J["j"] += jj; J["d"] += dd
        J["tmpl"].append(np.array(tt, np.int64)); jbase += len(aa)
        if (i + 1) % 100 == 0:
            print(f"{i + 1} files {time.time() - t0:.1f}s hits={sum(len(x) for x in H['rep'])} junctions={jbase} mism={len(mism)}", flush=True)
    info = {"mode": mode, "n_files": N, "n_targets": int(len(targets)), "n_extra_targets": n_extra,
            "seconds": round(time.time() - t0, 1), "n_hits": int(sum(len(x) for x in H["rep"])), "n_junctions": int(jbase),
            "n_files_count_mismatch_vs_D02": len(mism), "mismatch_rows": mism[:20],
            "end_utc": datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z"}
    print(json.dumps(info, indent=1))
    if mode == "full":
        np.savez(os.path.join(WORK, "d13_junctions.npz"),
                 hit_rep=np.concatenate(H["rep"]), hit_code=np.concatenate(H["code"]), hit_pos=np.concatenate(H["pos"]),
                 hit_jid=np.concatenate(H["jid"]), j_rep=np.concatenate(J["rep"]), j_aa=np.array(J["aa"]),
                 j_v=np.array(J["v"]), j_j=np.array(J["j"]), j_d=np.array(J["d"]), j_tmpl=np.concatenate(J["tmpl"]),
                 targets=targets)
        json.dump(info, open(os.path.join(WORK, "d13_rawpass_full.json"), "w"), indent=1)
    else:
        json.dump(info, open(os.path.join(WORK, "d13_rawpass_timing.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
