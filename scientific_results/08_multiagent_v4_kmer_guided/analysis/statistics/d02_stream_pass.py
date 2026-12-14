#!/usr/bin/env python
"""
D02 single streaming pass over all DS8 repertoires (LABEL-FREE).

Reads each repertoire TSV exactly once (read-only), and produces:
  * per-repertoire QC / audit metrics (no labels touched here)
  * label-free k-mer count representations (k = 1, 2, 3 with 11 positional classes; k = 4 with 2 classes)
  * template-weighted 3-mer counts (clearly labelled; NOT biological abundance)
  * V / J / D / VJ usage counts, CDR3 (junction) length histograms
  * a deterministic 1/32 consistent hash-subsample of junction_aa strings (for label-free
    duplicate-donor / overlap audit)

Definitions (documented in kmer_schema.json written by this script):
  Alphabet: 20 standard amino acids "ACDEFGHIKLMNPQRSTVWY" (code 0..19). Any other byte is non-standard.
  Canonical junction: non-empty, only standard residues, first residue 'C', last residue 'F' or 'W'.
  k-mer code: base-20 integer, first residue most significant (e.g. 3-mer code = a0*400 + a1*20 + a2).
  Positional class of a k-mer occurrence starting at 0-based index p in a junction of length L:
     q = L - p - k (residues after the k-mer); m = min(p, q); side = 'N' if p <= q else 'C'
     classes 0..4  = N0..N4 (side N, m = 0..4)
     classes 5..9  = C0..C4 (side C, m = 0..4)
     class 10      = CENT  (m >= 5)
  => trimmed-central counts with trim t (k-mer fully inside junction[t:L-t]) = sum of classes with m >= t.
  4-mers: 2 classes: 0 = flank (m < 4), 1 = central (m >= 4; i.e. fully inside junction[4:L-4]).
  Unique-junction counts: each (unique) junction row contributes each k-mer occurrence once
  (junctions are verified unique within each file; duplicates are reported).
  Template-weighted counts: each occurrence weighted by the row's `templates` value.
"""
import os, sys, csv, json, time, re, argparse, datetime
from collections import Counter
import numpy as np
from numpy.lib.format import open_memmap
from multiprocessing import get_context

DATA = "/workspace/data/ds8"
EXPECTED_HEADER = [b"junction_aa", b"v_call", b"j_call", b"d_call", b"templates"]
AA = "ACDEFGHIKLMNPQRSTVWY"
LUT = np.full(256, 255, dtype=np.uint8)
for _i, _a in enumerate(AA):
    LUT[ord(_a)] = _i
NCLS = 11
CLASS_NAMES = ["N0", "N1", "N2", "N3", "N4", "C0", "C1", "C2", "C3", "C4", "CENT"]
LEN_CAP = 60  # length histogram bins 0..59, bin 60 = >= 60
SKETCH_TOPBITS = 5  # keep hashes whose top 5 bits are zero -> 1/32 consistent sample
U64 = np.uint64
MASK64 = (1 << 64) - 1
HASH_P = 0x100000001B3


def splitmix64(z):
    z = z ^ (z >> U64(30))
    z = z * U64(0xBF58476D1CE4E5B9)
    z = z ^ (z >> U64(27))
    z = z * U64(0x94D049BB133111EB)
    z = z ^ (z >> U64(31))
    return z


def junction_hashes(concat, pos, offsets, lengths):
    """Deterministic 64-bit hash of each junction string (process-independent)."""
    n = len(lengths)
    h = np.zeros(n, dtype=U64)
    if len(concat) == 0:
        return h
    maxL = int(lengths.max())
    pw = [1] * (maxL + 1)
    for i in range(1, maxL + 1):
        pw[i] = (pw[i - 1] * HASH_P) & MASK64
    powtab = np.array(pw, dtype=U64)
    with np.errstate(over="ignore"):
        vals = (concat.astype(U64) + U64(1)) * powtab[pos]
        ne = lengths > 0
        h[ne] = np.add.reduceat(vals, offsets[ne])
        h = h ^ (lengths.astype(U64) * U64(0x9E3779B97F4A7C15))
        h = splitmix64(h)
    return h


def classify_call(s, prefix):
    if s in ("", "unknown", "unresolved", "NA", "na", "None"):
        return "unresolved"
    if "/" in s:
        return "ambiguous"
    if re.fullmatch(prefix + r"\d+-\d+(\*\d+)?", s):
        return "gene"
    if re.fullmatch(prefix + r"\d+", s):
        return "family_only"
    return "other"


def kmer_arrays(codes, pos, Lc, k):
    s = len(codes) - k + 1
    if s <= 0:
        e = np.zeros(0, dtype=np.int64)
        return e, np.zeros(0, dtype=bool), e, e
    p = pos[:s]
    Ls = Lc[:s]
    valid = p <= (Ls - k)
    code = np.zeros(s, dtype=np.int64)
    std = np.ones(s, dtype=bool)
    for o in range(k):
        c = codes[o:o + s]
        std &= c != 255
        code = code * 20 + c
    valid &= std
    q = Ls - p - k
    return code, valid, p, q


def pos_class11(p, q):
    m = np.minimum(p, q)
    side = (p > q).astype(np.int64)
    return np.where(m >= 5, 10, side * 5 + np.minimum(m, 4))


def process_file(task):
    i, fn = task
    t0 = time.time()
    path = os.path.join(DATA, fn)
    with open(path, "rb") as fh:
        data = fh.read()
    has_cr = b"\r" in data
    if has_cr:
        data = data.replace(b"\r", b"")
    lines = data.split(b"\n")
    header = lines[0].split(b"\t")
    if header != EXPECTED_HEADER:
        raise RuntimeError("Unexpected header in %s: %r" % (fn, header))
    body = lines[1:]
    n_blank = sum(1 for l in body if not l)
    rows = [l.split(b"\t") for l in body if l]
    nf = Counter(map(len, rows))
    if set(nf) != {5}:
        raise RuntimeError("Unexpected field counts in %s: %r" % (fn, nf))
    junc, vcall, jcall, dcall, tstr = zip(*rows)
    n = len(junc)
    del rows, lines, body, data

    # templates
    n_tmpl_unparsable = 0
    try:
        tmpl = np.array(tstr, dtype="S").astype(np.int64)
    except ValueError:
        vals = []
        for x in tstr:
            try:
                vals.append(int(x))
            except ValueError:
                vals.append(0)
                n_tmpl_unparsable += 1
        tmpl = np.array(vals, dtype=np.int64)
    n_tmpl_nonpos = int((tmpl <= 0).sum())

    # junction encoding
    lengths = np.fromiter(map(len, junc), dtype=np.int64, count=n)
    concat = np.frombuffer(b"".join(junc), dtype=np.uint8)
    offsets = np.zeros(n, dtype=np.int64)
    if n > 1:
        offsets[1:] = np.cumsum(lengths)[:-1]
    codes = LUT[concat]
    jid = np.repeat(np.arange(n, dtype=np.int64), lengths)
    pos = np.arange(len(concat), dtype=np.int64) - offsets[jid]
    Lc = lengths[jid]
    nonstd = codes == 255
    is_star = concat == ord("*")
    is_X = concat == ord("X")
    is_us = concat == ord("_")
    is_other = nonstd & ~(is_star | is_X | is_us)
    nn = lambda a: np.bincount(jid, weights=a, minlength=n) > 0
    j_nonstd = nn(nonstd)
    j_star, j_X, j_us, j_other = nn(is_star), nn(is_X), nn(is_us), nn(is_other)
    other_chars = Counter(bytes(concat[is_other]).decode("latin-1")) if is_other.any() else Counter()
    ne = lengths > 0
    first = np.zeros(n, dtype=np.uint8)
    last = np.zeros(n, dtype=np.uint8)
    first[ne] = concat[offsets[ne]]
    last[ne] = concat[offsets[ne] + lengths[ne] - 1]
    startC = first == ord("C")
    endF = last == ord("F")
    endW = last == ord("W")
    canon = ne & ~j_nonstd & startC & (endF | endW)
    n_unique = len(set(junc))

    # QC metrics
    qc = {
        "row_index": i, "filename": fn, "n_rows": n, "n_unique_junction_aa": n_unique,
        "n_duplicate_junction_rows": n - n_unique, "n_blank_lines": n_blank, "has_CR": int(has_cr),
        "total_templates": int(tmpl.sum()), "templates_min": int(tmpl.min()), "templates_median": float(np.median(tmpl)),
        "templates_mean": float(tmpl.mean()), "templates_p90": float(np.percentile(tmpl, 90)),
        "templates_p99": float(np.percentile(tmpl, 99)), "templates_max": int(tmpl.max()),
        "frac_templates_eq1": float((tmpl == 1).mean()), "frac_templates_le2": float((tmpl <= 2).mean()),
        "frac_templates_ge10": float((tmpl >= 10).mean()),
        "top1_template_share": float(tmpl.max() / tmpl.sum()),
        "top10_template_share": float(np.sort(tmpl)[-10:].sum() / tmpl.sum()),
        "n_templates_unparsable": n_tmpl_unparsable, "n_templates_nonpositive": n_tmpl_nonpos,
        "n_empty_junction": int((~ne).sum()),
        "len_mean": float(lengths.mean()), "len_sd": float(lengths.std()), "len_median": float(np.median(lengths)),
        "len_min": int(lengths.min()), "len_max": int(lengths.max()),
        "frac_not_start_C": float((ne & ~startC).mean()),
        "frac_not_end_F_or_W": float((ne & ~(endF | endW)).mean()),
        "frac_end_W": float(endW.mean()),
        "frac_nonstd_char": float(j_nonstd.mean()), "frac_star": float(j_star.mean()), "frac_X": float(j_X.mean()),
        "frac_underscore": float(j_us.mean()), "frac_other_nonstd": float(j_other.mean()),
        "frac_canonical": float(canon.mean()), "n_canonical": int(canon.sum()),
        "templates_canonical": int(tmpl[canon].sum()),
        "canon_len_mean": float(lengths[canon].mean()) if canon.any() else float("nan"),
    }
    vcls = Counter()
    jcls = Counter()
    vcnt = Counter(vcall)
    jcnt = Counter(jcall)
    for s, c in vcnt.items():
        vcls[classify_call(s.decode(), "TCRBV")] += c
    for s, c in jcnt.items():
        jcls[classify_call(s.decode(), "TCRBJ")] += c
    for cat in ["gene", "family_only", "ambiguous", "unresolved", "other"]:
        qc["v_frac_" + cat] = vcls[cat] / n
        qc["j_frac_" + cat] = jcls[cat] / n
    dcnt = Counter(dcall)
    qc["d_frac_unknown"] = dcnt.get(b"unknown", 0) / n

    # k-mers
    canon_c = canon[jid]
    w_c = tmpl[jid].astype(np.float64)
    out = {"qc": qc, "other_chars": dict(other_chars)}
    # k = 3
    code, valid, p, q = kmer_arrays(codes, pos, Lc, 3)
    out["k3_all"] = np.bincount(code[valid], minlength=8000).astype(np.uint32)
    mc = valid & canon_c[: len(code)]
    cls = pos_class11(p, q)
    idx = cls[mc] * 8000 + code[mc]
    out["k3_u"] = np.bincount(idx, minlength=NCLS * 8000).astype(np.uint32)
    out["k3_t"] = np.rint(np.bincount(idx, weights=w_c[: len(code)][mc], minlength=NCLS * 8000)).astype(np.uint64)
    # k = 4 (2 classes)
    code, valid, p, q = kmer_arrays(codes, pos, Lc, 4)
    mc = valid & canon_c[: len(code)]
    cls2 = (np.minimum(p, q) >= 4).astype(np.int64)
    out["k4_u"] = np.bincount(cls2[mc] * 160000 + code[mc], minlength=2 * 160000).astype(np.uint32)
    # k = 2
    code, valid, p, q = kmer_arrays(codes, pos, Lc, 2)
    mc = valid & canon_c[: len(code)]
    cls = pos_class11(p, q)
    out["k2_u"] = np.bincount(cls[mc] * 400 + code[mc], minlength=NCLS * 400).astype(np.uint32)
    # k = 1
    code, valid, p, q = kmer_arrays(codes, pos, Lc, 1)
    mc = valid & canon_c[: len(code)]
    cls = pos_class11(p, q)
    out["k1_u"] = np.bincount(cls[mc] * 20 + code[mc], minlength=NCLS * 20).astype(np.uint32)
    del code, valid, p, q, cls, idx, mc, canon_c, w_c

    # length histograms
    out["len_all"] = np.bincount(np.minimum(lengths, LEN_CAP), minlength=LEN_CAP + 1).astype(np.uint32)
    out["len_canon"] = np.bincount(np.minimum(lengths[canon], LEN_CAP), minlength=LEN_CAP + 1).astype(np.uint32)

    # gene usage (unique-row counts, canonical-only counts, template-weighted)
    def usage(calls):
        mp = {}
        ids = np.fromiter((mp.setdefault(x, len(mp)) for x in calls), dtype=np.int64, count=n)
        names = [k.decode() for k in mp]
        cu = np.bincount(ids, minlength=len(mp))
        cc = np.bincount(ids[canon], minlength=len(mp))
        ct = np.bincount(ids, weights=tmpl, minlength=len(mp))
        return names, ids, {nm: (int(cu[x]), int(cc[x]), int(round(ct[x]))) for x, nm in enumerate(names)}
    vnames, vids, out["v_usage"] = usage(vcall)
    jnames, jids, out["j_usage"] = usage(jcall)
    _, _, out["d_usage"] = usage(dcall)
    pid = vids * len(jnames) + jids
    cu = np.bincount(pid, minlength=len(vnames) * len(jnames))
    cc = np.bincount(pid[canon], minlength=len(vnames) * len(jnames))
    nzp = np.nonzero(cu)[0]
    out["vj_usage"] = {vnames[x // len(jnames)] + "|" + jnames[x % len(jnames)]: (int(cu[x]), int(cc[x])) for x in nzp}

    # hash sketch (all non-empty junctions; consistent 1/32 subsample)
    h = junction_hashes(concat, pos, offsets, lengths)
    h = h[ne]
    sel = (h >> U64(64 - SKETCH_TOPBITS)) == 0
    out["sketch"] = np.unique(h[sel])
    out["n_hashed"] = int(ne.sum())
    qc["n_hash_unique"] = int(len(np.unique(h)))
    qc["seconds"] = time.time() - t0
    return i, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0, help="process only first N files (timing test)")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--outdir", default="/workspace/work/statistics/d02_repr")
    args = ap.parse_args()
    start_wall = datetime.datetime.now().isoformat(timespec="seconds")
    T0 = time.time()
    os.makedirs(args.outdir, exist_ok=True)
    with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
        meta = list(csv.DictReader(fh))
    files = [(i, r["filename"]) for i, r in enumerate(meta)]
    rep_ids = [r["repertoire_id"] for r in meta]
    if args.limit:
        files = files[: args.limit]
    N = len(files)
    od = args.outdir
    k3u = open_memmap(os.path.join(od, "k3_pos11_unique.npy"), mode="w+", dtype=np.uint32, shape=(N, NCLS, 8000))
    k3t = open_memmap(os.path.join(od, "k3_pos11_templates.npy"), mode="w+", dtype=np.uint64, shape=(N, NCLS, 8000))
    k4u = open_memmap(os.path.join(od, "k4_pos2_unique.npy"), mode="w+", dtype=np.uint32, shape=(N, 2, 160000))
    k3all = np.zeros((N, 8000), dtype=np.uint32)
    k2u = np.zeros((N, NCLS, 400), dtype=np.uint32)
    k1u = np.zeros((N, NCLS, 20), dtype=np.uint32)
    len_all = np.zeros((N, LEN_CAP + 1), dtype=np.uint32)
    len_canon = np.zeros((N, LEN_CAP + 1), dtype=np.uint32)
    qcs = [None] * N
    v_use, j_use, d_use, vj_use = [None] * N, [None] * N, [None] * N, [None] * N
    sketches = [None] * N
    other_chars = Counter()
    done = 0
    ctx = get_context("fork")
    with ctx.Pool(processes=args.workers) as pool:
        for i, out in pool.imap_unordered(process_file, files, chunksize=1):
            k3u[i] = out["k3_u"].reshape(NCLS, 8000)
            k3t[i] = out["k3_t"].reshape(NCLS, 8000)
            k4u[i] = out["k4_u"].reshape(2, 160000)
            k3all[i] = out["k3_all"]
            k2u[i] = out["k2_u"].reshape(NCLS, 400)
            k1u[i] = out["k1_u"].reshape(NCLS, 20)
            len_all[i] = out["len_all"]
            len_canon[i] = out["len_canon"]
            qcs[i] = out["qc"]
            v_use[i], j_use[i], d_use[i], vj_use[i] = out["v_usage"], out["j_usage"], out["d_usage"], out["vj_usage"]
            sketches[i] = out["sketch"]
            other_chars.update(out["other_chars"])
            done += 1
            if done % 50 == 0 or done == N:
                el = time.time() - T0
                print("done %d/%d  elapsed %.1fs  eta %.1fs" % (done, N, el, el / done * (N - done)), flush=True)
    k3u.flush(); k3t.flush(); k4u.flush()
    del k3u, k3t, k4u
    np.save(os.path.join(od, "k3_alljunctions_unique.npy"), k3all)
    np.save(os.path.join(od, "k2_pos11_unique.npy"), k2u)
    np.save(os.path.join(od, "k1_pos11_unique.npy"), k1u)
    np.save(os.path.join(od, "junction_length_hist_all.npy"), len_all)
    np.save(os.path.join(od, "junction_length_hist_canonical.npy"), len_canon)

    # usage matrices
    def usage_mats(lst, ncol):
        vocab = sorted(set().union(*[set(d) for d in lst]))
        col = {v: x for x, v in enumerate(vocab)}
        mats = [np.zeros((N, len(vocab)), dtype=np.int64) for _ in range(ncol)]
        for r, d in enumerate(lst):
            for name, vals in d.items():
                for c in range(ncol):
                    mats[c][r, col[name]] = vals[c]
        return vocab, mats
    for name, lst, labels in [("v", v_use, ["unique", "canonical_unique", "templates"]),
                              ("j", j_use, ["unique", "canonical_unique", "templates"]),
                              ("d", d_use, ["unique", "canonical_unique", "templates"]),
                              ("vj", vj_use, ["unique", "canonical_unique"])]:
        vocab, mats = usage_mats(lst, len(labels))
        np.savez_compressed(os.path.join(od, "%s_usage.npz" % name), vocab=np.array(vocab),
                            **{lab: m for lab, m in zip(labels, mats)})
    # sketch
    sk_off = np.zeros(N + 1, dtype=np.int64)
    sk_off[1:] = np.cumsum([len(s) for s in sketches])
    np.savez_compressed(os.path.join(od, "junction_hash_sketch_1in32.npz"), hashes=np.concatenate(sketches),
                        offsets=sk_off)
    # index
    with open(os.path.join(od, "index_repertoires.tsv"), "w") as fh:
        fh.write("row\trepertoire_id\tfilename\n")
        for i, fn in files:
            fh.write("%d\t%s\t%s\n" % (i, rep_ids[i], fn))
    # QC table
    keys = list(qcs[0].keys())
    with open(os.path.join(od, "qc_per_repertoire.tsv"), "w") as fh:
        fh.write("repertoire_id\t" + "\t".join(keys) + "\n")
        for i, fn in files:
            fh.write(rep_ids[i] + "\t" + "\t".join(str(qcs[i][k]) for k in keys) + "\n")
    schema = {
        "description": "Label-free derived representations of DS8 (D02). Row order = metadata.csv row order (index_repertoires.tsv). No labels stored.",
        "alphabet": AA,
        "kmer_code": "base-20 integer over alphabet index, first residue most significant",
        "canonical_junction": "non-empty, only 20 standard residues, starts with C, ends with F or W",
        "pos11_classes": CLASS_NAMES,
        "pos11_definition": "p=0-based start, q=L-p-k, m=min(p,q), side=N if p<=q else C; classes N0..N4,C0..C4 for m<5; CENT for m>=5. Trim-t central = sum classes with m>=t.",
        "k4_pos2_classes": ["flank(m<4)", "central(m>=4)"],
        "files": {
            "k3_pos11_unique.npy": "(N,11,8000) uint32, canonical junctions, each unique junction once",
            "k3_pos11_templates.npy": "(N,11,8000) uint64, canonical junctions, occurrence weighted by templates (NOT biological abundance)",
            "k4_pos2_unique.npy": "(N,2,160000) uint32, canonical junctions",
            "k3_alljunctions_unique.npy": "(N,8000) uint32, ALL junctions (incl. non-canonical), 3-mers composed of standard residues only, no positional split",
            "k2_pos11_unique.npy": "(N,11,400) uint32 canonical", "k1_pos11_unique.npy": "(N,11,20) uint32 canonical",
            "junction_length_hist_all.npy": "(N,61) counts by junction length 0..59, 60=>=60, all rows",
            "junction_length_hist_canonical.npy": "(N,61) canonical rows",
            "v_usage.npz/j_usage.npz/d_usage.npz": "vocab (raw call strings) + matrices unique / canonical_unique / templates",
            "vj_usage.npz": "vocab 'V|J' + unique / canonical_unique",
            "junction_hash_sketch_1in32.npz": "deterministic 64-bit hash (poly+splitmix64) of junction_aa; hashes with top 5 bits zero (1/32); concatenated with offsets",
            "qc_per_repertoire.tsv": "per-repertoire QC metrics",
        },
        "n_repertoires": N,
    }
    with open(os.path.join(od, "kmer_schema.json"), "w") as fh:
        json.dump(schema, fh, indent=1)
    secs = np.array([qcs[i]["seconds"] for i, _ in files])
    log = {"start": start_wall, "end": datetime.datetime.now().isoformat(timespec="seconds"),
           "wall_seconds": time.time() - T0, "workers": args.workers, "n_files": N,
           "per_file_seconds_mean": float(secs.mean()), "per_file_seconds_max": float(secs.max()),
           "total_rows": int(sum(qcs[i]["n_rows"] for i, _ in files)),
           "other_nonstd_chars": dict(other_chars), "status": "completed", "seed": "none (deterministic, no randomness)"}
    with open(os.path.join(od, "run_log.json"), "w") as fh:
        json.dump(log, fh, indent=1)
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
