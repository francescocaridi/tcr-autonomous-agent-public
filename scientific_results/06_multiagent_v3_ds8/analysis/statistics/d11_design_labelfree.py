"""D11 Part B design table — NO TCR data, NO HLA-target readout.
(1) Carrier counts / determinability for HLA alleles (metadata only; label-free).
(2) Share of carriage variance lying WITHIN the 108 cycle-1 cells (1 - eta^2), and within-cell carrier/non-carrier
    pair counts (label-free: cells = age band x DR/DQ risk stratum x depth tertile).
(3) Pair counts and variance share within the 216 cells (108 x T1D): uses the T1D label ONLY as a stratification
    variable (design quantity; no TCR data).
(4) Planted-design property: expected carrier fraction among pseudo-positives for the omega grid (uses T1D per-cell
    counts n1k as margins; no TCR data).
Writes d11_out/design_labelfree.json
"""
import os, sys, json, time
import numpy as np

sys.path.insert(0, '/workspace/work/statistics')
import d11_common as cm

t0 = time.time()
G = cm.setup(build_index=False)
rows, st108, st216 = G['rows'], G['stratum108'], G['stratum216']
R = len(rows)
LOCI = ['A', 'B', 'C', 'DPA1', 'DPB1', 'DQA1', 'DQB1', 'DRB1']
out = {'R': R}


def within_share(c, det, strata, K):
    x = c[det].astype(float)
    s = strata[det]
    tot = ((x - x.mean()) ** 2).sum()
    wss, pairs = 0.0, 0
    for k in np.unique(s):
        xk = x[s == k]
        wss += ((xk - xk.mean()) ** 2).sum()
        n1 = int(xk.sum())
        pairs += n1 * (xk.size - n1)
    return float(wss / tot) if tot > 0 else float('nan'), int(pairs)


tab = []
for L in LOCI:
    codes = set()
    for r in rows:
        v = r[L].strip()
        if v:
            for tk in v.split(';'):
                if tk not in ('NA', '9901'):
                    codes.add(tk)
    for code in sorted(codes, key=int):
        c = cm.carriage(rows, L, code)
        det = c >= 0
        n1, n0, nu = int((c == 1).sum()), int((c == 0).sum()), int((c == -1).sum())
        if n1 < 60:
            continue
        w108, p108 = within_share(c, det, st108, 108)
        w216, p216 = within_share(c, det, st216, 216)
        tab.append({'allele': cm.allele_name(L, code), 'locus': L, 'code': code, 'n_carrier': n1, 'n_noncarrier': n0,
                    'n_undetermined': nu, 'carrier_freq_det': n1 / (n1 + n0), 'within108_var_share': w108,
                    'within108_pairs': p108, 'within216_var_share': w216, 'within216_pairs': p216})
tab.sort(key=lambda d: -d['n_carrier'])
out['allele_table_ncarrier_ge60'] = tab
for d in tab:
    print('%-12s car %4d non %4d und %3d freq %.3f  w108 %.3f pairs108 %6d  w216 %.3f pairs216 %6d' % (
        d['allele'], d['n_carrier'], d['n_noncarrier'], d['n_undetermined'], d['carrier_freq_det'],
        d['within108_var_share'], d['within108_pairs'], d['within216_var_share'], d['within216_pairs']))

# planted-design property for anchor A*02:01 (no TCR data)
anchor = cm.carriage(rows, 'A', '201')
y = G['y_t1d']
n1k = np.bincount(st108, weights=y, minlength=108).astype(int)
adet = anchor >= 0
pl = {}
for om in (1.0, 2.0, 4.0, 8.0, np.inf):
    rs = [cm.mh_or(adet, anchor, cm.planted_label(anchor, n1k, om, np.random.default_rng(777 + j)), st108, 108)
          for j in range(20)]
    pl[str(om)] = {q: float(np.median([r[q] for r in rs])) for q in rs[0]}
    print('omega', om, pl[str(om)])
out['planted_design_property_A0201_median_of_20'] = pl
out['T1D_cell_margin_total'] = int(n1k.sum())
out['runtime_s'] = round(time.time() - t0, 1)
json.dump(out, open(os.path.join(cm.OUT, 'design_labelfree.json'), 'w'), indent=1)
print('runtime', out['runtime_s'])
