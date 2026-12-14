"""Step 1: stream each repertoire, build per-repertoire k-mer and baseline feature matrices.

Design fixed in analysis_plan.md (written before data inspection).
- Unique `junction_aa` counted once   -> primary feature set.
- Row-weighted counts               -> declared sensitivity (not abundance).
- Equal-unique-count subsample      -> declared sensitivity.
- k-mer windows are classified into junctional (inside trimmed interior) vs
  anchor-spanning (overlap a trimmed position). Disjoint, exhaustive.

Writes: features.npz (compressed), feature_extraction_log.txt
"""
import gzip, os, sys, time, json
import numpy as np
import pandas as pd

IN = "/workspace/data/experiment_0_2_input"
OUT = "/workspace/work/statistics"
K3, K4 = 3, 4
N3, N4 = 26 ** 3, 26 ** 4
AA = "ACDEFGHIKLMNPQRSTVWY"
AACODE = {a: i for i, a in enumerate(AA)}          # compact 0..19
SUBSAMPLE_N = 5000
SUBSAMPLE_SEED = 0
MIN_TRAIN_REPS = 2                                  # fold-level vocabulary rule

t0 = time.time()
meta = pd.read_csv(os.path.join(IN, "metadata.csv.gz"))
reps = list(meta["repertoire_id"])
labels = meta["label_positive"].astype(int).to_numpy()
files = list(meta["filename"])
n = len(reps)
assert n == 100 and labels.sum() == 50

# accumulate
J3 = np.zeros((n, N3), np.uint32); A3 = np.zeros((n, N3), np.uint32)
J4 = np.zeros((n, N4), np.uint32); A4 = np.zeros((n, N4), np.uint32)
J4row = np.zeros((n, N4), np.uint16); J3row = np.zeros((n, N3), np.uint16)
J4sub = np.zeros((n, N4), np.uint16); J3sub = np.zeros((n, N3), np.uint16)

b1_rows, b2_rows = [], []
uniq_counts, dup_fracs, kmers_per_seq = [], [], []
mean_mult, sd_mult, frac_single = [], [], []

P26_3 = np.array([26 ** 2, 26, 1], np.uint32)
P26_4 = np.array([26 ** 3, 26 ** 2, 26, 1], np.uint32)


def encode_padded(seqs, lens, Lmax):
    """uint8 matrix (n, Lmax) of base-26-safe codes (letter-65), zero padded."""
    joined = b"".join(s.encode() for s in seqs)
    raw = np.frombuffer(joined, dtype=np.uint8)
    A = np.zeros((n_rows := len(seqs), Lmax), np.uint8)
    mask = np.arange(Lmax)[None, :] < lens[:, None]
    A[mask] = raw - 65
    return A


def window_codes(A, k):
    """codes (n, Lmax-k+1) uint32; base-26 interpretation of letters."""
    W = A.shape[1] - k + 1
    code = A[:, 0:W].astype(np.uint32).copy()
    for t in range(1, k):
        code *= np.uint32(26)
        code += A[:, t:t + W].astype(np.uint32)
    return code, W


def count_kmers(A, lens, k, nvocab):
    """Return (junctional, anchor) count vectors, plus n_windows and richness info."""
    code, W = window_codes(A, k)
    jj = np.arange(W)[None, :]
    valid = jj + k <= lens[:, None]
    first = A[:, 0] == (ord("C") - 65)
    start = first.astype(np.int32)
    lastcode = np.take_along_axis(A, (lens - 1)[:, None], axis=1)[:, 0]
    trim_end = np.isin(lastcode, [ord("F") - 65, ord("W") - 65])
    end = np.where(trim_end, lens - 1, lens).astype(np.int32)
    junc = valid & (jj >= start[:, None]) & (jj + k <= end[:, None])
    anch = valid & ~junc
    cj = np.bincount(code[junc], minlength=nvocab).astype(np.uint32)
    ca = np.bincount(code[anch], minlength=nvocab).astype(np.uint32)
    return cj, ca, code, valid, junc


def aa_comp(row_seq, lens):
    c = np.zeros(20, np.float64)
    for s in row_seq:
        for ch in s:
            c[AACODE[ch]] += 1
    return c / c.sum()


t_file = []
for i, (fn, lab) in enumerate(zip(files, labels)):
    ts = time.time()
    s = pd.read_csv(os.path.join(IN, fn), sep="\t", usecols=["junction_aa"])["junction_aa"]
    s = s.dropna().astype(str).to_numpy()
    lens_all = np.array([len(x) for x in s], dtype=np.int32)
    ok = lens_all >= 2
    s, lens_all = s[ok], lens_all[ok]

    uniq, mult = np.unique(s, return_counts=True)          # sorted unique sequences
    nu = len(uniq)
    lens_u = np.array([len(x) for x in uniq], dtype=np.int32)
    Lmax = int(lens_u.max())
    A = encode_padded(list(uniq), lens_u, Lmax)

    cj3, ca3, _, _, _ = count_kmers(A, lens_u, K3, N3)
    cj4, ca4, _, _, _ = count_kmers(A, lens_u, K4, N4)
    J3[i], A3[i], J4[i], A4[i] = cj3, ca3, cj4, ca4

    # row-weighted (each row once, repeated strings repeated) - sensitivity
    Ar = encode_padded(list(s), lens_all, int(lens_all.max()))
    cjr3, _, _, _, _ = count_kmers(Ar, lens_all, K3, N3)
    cjr4, _, _, _, _ = count_kmers(Ar, lens_all, K4, N4)
    J3row[i], J4row[i] = cjr3.astype(np.uint16), cjr4.astype(np.uint16)

    # equal-unique-count subsample - sensitivity
    rng = np.random.default_rng(SUBSAMPLE_SEED + i)
    idx = rng.choice(nu, size=min(SUBSAMPLE_N, nu), replace=False)
    su = uniq[idx]; sl = lens_u[idx]
    As = encode_padded(list(su), sl, int(sl.max()))
    cjs3, _, _, _, _ = count_kmers(As, sl, K3, N3)
    cjs4, _, _, _, _ = count_kmers(As, sl, K4, N4)
    J3sub[i], J4sub[i] = cjs3.astype(np.uint16), cjs4.astype(np.uint16)

    # ---- B1: length + amino-acid composition of trimmed interior (unique seqs)
    # derive trim boundaries from the encoded matrix (no string ops on object arrays)
    st = (A[:, 0] == (ord("C") - 65)).astype(np.int32)
    lastc = np.take_along_axis(A, (lens_u - 1)[:, None], axis=1)[:, 0]
    en = np.where(np.isin(lastc, [ord("F") - 65, ord("W") - 65]),
                  lens_u - 1, lens_u).astype(np.int32)
    pos = np.arange(A.shape[1])[None, :]
    interior = (pos >= st[:, None]) & (pos < en[:, None])
    tri = (en - st).astype(np.float64)
    fl = lens_u.astype(np.float64)
    comp26 = np.bincount(A[interior], minlength=26).astype(np.float64)
    # map letter-65 codes -> compact 20-aa order
    comp = np.array([comp26[ord(a) - 65] for a in AA])
    comp /= comp.sum()
    b1 = np.concatenate([comp,
                         [fl.mean(), fl.std(), np.median(fl), np.percentile(fl, 10),
                          np.percentile(fl, 90), np.mean(fl <= 10), np.mean(fl >= 18),
                          tri.mean(), tri.std(), np.median(tri)]])
    b1_rows.append(b1)

    # ---- B2: depth / duplicate proxies
    cj4f = cj4.astype(np.float64); tot = cj4f.sum()
    p = cj4f[cj4f > 0] / tot
    ent = float(-(p * np.log(p)).sum())
    b2_rows.append([np.log(nu), 1.0 - nu / len(s), mult.mean(), mult.std(ddof=0),
                    float(np.mean(mult == 1)), np.log((cj4 > 0).sum()),
                    np.log((ca4 > 0).sum()), ent,
                    float(cj4f.sum() / nu)])

    uniq_counts.append(nu); dup_fracs.append(1.0 - nu / len(s))
    kmers_per_seq.append(float(cj4f.sum() / nu))
    t_file.append(time.time() - ts)
    if i % 20 == 0:
        print(f"[{i:3d}] {fn[:8]} nu={nu} t={t_file[-1]:.2f}s elapsed={time.time()-t0:.1f}s",
              flush=True)

b1 = np.vstack(b1_rows); b2 = np.vstack(b2_rows)
b1_names = ([f"aa_{a}" for a in AA] +
            ["len_mean", "len_sd", "len_median", "len_q10", "len_q90",
             "frac_len_le10", "frac_len_ge18",
             "trimlen_mean", "trimlen_sd", "trimlen_median"])
b2_names = ["log_unique", "dup_fraction", "mean_multiplicity", "sd_multiplicity",
            "frac_singleton", "log_rich_k4_junc", "log_rich_k4_anchor",
            "entropy_k4_junc", "kmers_per_unique"]

# compression only: drop columns that are zero in every repertoire (models see all 26^k cols)
def nonzero_mask(M):
    return M.sum(axis=0) > 0

m3 = nonzero_mask(J3) | nonzero_mask(A3)     # shared k=3 index space
m4 = nonzero_mask(J4) | nonzero_mask(A4)
print("k=3 kept", int(m3.sum()), "/", N3, "| k=4 kept", int(m4.sum()), "/", N4)

np.savez_compressed(
    os.path.join(OUT, "features.npz"),
    rep_ids=np.array(reps), labels=labels,
    jnc3=J3[:, m3], anc3=A3[:, m3], codes3=np.nonzero(m3)[0].astype(np.uint32),
    jnc4=J4[:, m4], anc4=A4[:, m4], codes4=np.nonzero(m4)[0].astype(np.uint32),
    jnc3_row=J3row[:, m3], jnc4_row=J4row[:, m4],
    jnc3_sub=J3sub[:, m3], jnc4_sub=J4sub[:, m4],
    b1=b1, b2=b2, b1_names=np.array(b1_names), b2_names=np.array(b2_names),
    sub_n_unique=np.array(SUBSAMPLE_N), sub_seed=np.array(SUBSAMPLE_SEED),
)
log = dict(n_reps=n, total_elapsed_s=time.time() - t0,
           per_file_s=dict(mean=float(np.mean(t_file)), max=float(np.max(t_file))),
           unique_counts=dict(min=int(min(uniq_counts)), median=float(np.median(uniq_counts)),
                              max=int(max(uniq_counts))),
           dup_fraction=dict(min=float(min(dup_fracs)), max=float(max(dup_fracs))),
           kmers_per_unique=dict(min=float(min(kmers_per_seq)), max=float(max(kmers_per_seq))),
           kept_cols_k3=int(m3.sum()), kept_cols_k4=int(m4.sum()))
with open(os.path.join(OUT, "feature_extraction_log.json"), "w") as f:
    json.dump(log, f, indent=2)
print(json.dumps(log, indent=2))
