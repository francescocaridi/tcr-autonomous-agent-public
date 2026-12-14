"""D14 label-free encoding utilities for the cycle-3 similarity-family representation.

Reads repertoire TSVs READ-ONLY. Never reads labels. Derived artifacts go to work/statistics/d14_cache/.

Encoding:
  * canonical junction (same rule as D02: only the 20 standard aa, first 'C', last 'F'/'W', non-empty)
  * residue codes 1..20 (0 = padding), MAXL = 32 columns
  * exact key  h(s)   = TL[L] XOR_p T[p, code_p]            (simple tabulation hash; universal, 64-bit)
  * family key k(s,p) = h(s) XOR T[p, code_p] XOR T[p, WILD]   for core positions 3 <= p < L-3
    -> two same-length junctions share k(.,p) iff they are identical except (possibly) at position p,
       i.e. a family = all junctions within Hamming distance <= 1 of each other at one fixed core position
       ("1-wildcard star family").
"""
import os, time
import numpy as np

DATA = '/workspace/data/ds8'
WORK = '/workspace/work/statistics'
CACHE = os.path.join(WORK, 'd14_cache')
HEADER = b'junction_aa\tv_call\tj_call\td_call\ttemplates'
AA = b'ACDEFGHIKLMNPQRSTVWY'
MAXL = 32
WILD = 21
TRIM5, TRIM3 = 3, 3          # core positions: TRIM5 <= p < L - TRIM3
LUT = np.zeros(256, np.uint8)
for _i, _a in enumerate(AA):
    LUT[_a] = _i + 1
_bg = np.random.PCG64(14140001)          # fixed seed for the tabulation tables (recorded in design)
T = _bg.random_raw(MAXL * 32).astype(np.uint64).reshape(MAXL, 32)
TL = _bg.random_raw(64).astype(np.uint64)


def parse_codes(path):
    """Return (codes uint8 [n_c, MAXL], L int16 [n_c], n_rows) for canonical junctions."""
    with open(path, 'rb') as f:
        data = f.read()
    lines = data.split(b'\n')
    del data
    if lines[0].rstrip(b'\r') != HEADER:
        raise ValueError('bad header %r' % lines[0][:80])
    junc = [l.split(b'\t', 1)[0] for l in lines[1:] if l.strip()]
    n = len(junc)
    del lines
    a = np.array(junc, dtype='S%d' % MAXL)
    del junc
    M = a.view(np.uint8).reshape(n, MAXL)
    L = (M != 0).sum(1)
    codes = LUT[M]
    last = M[np.arange(n), np.maximum(L - 1, 0)]
    canon = (L > 0) & ((codes != 0).sum(1) == L) & (M[:, 0] == ord('C')) & ((last == ord('F')) | (last == ord('W')))
    return codes[canon], L[canon].astype(np.int16), n


def exact_hash(codes, L):
    h = TL[L].copy()
    for p in range(MAXL):
        h ^= T[p][codes[:, p]]
    return h


def family_keys(codes, L, h, sel=None):
    """All family keys of (optionally selected) junctions; returns (keys uint64, parent idx int64)."""
    if sel is not None:
        codes, L, h = codes[sel], L[sel], h[sel]
        base = np.flatnonzero(sel)
    else:
        base = np.arange(h.size)
    ks, ps = [], []
    for p in range(TRIM5, MAXL - TRIM3):
        v = (L - TRIM3) > p
        if not v.any():
            continue
        idx = np.flatnonzero(v)
        ks.append(h[idx] ^ T[p][codes[idx, p]] ^ T[p][WILD])
        ps.append(base[idx])
    if not ks:
        return np.zeros(0, np.uint64), np.zeros(0, np.int64)
    return np.concatenate(ks), np.concatenate(ps)
