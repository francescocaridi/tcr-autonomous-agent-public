"""D03 step 1: real-label execution of the frozen D02 §4 design (5 CV repeats; repeat 0 inferential),
descriptive overlays (M2, C3, C4, D1, H2, S2-S6 observed values), and the exploratory sequence-level
analysis (BH within arm on all 908, selection frequency over the 25 CV fits, incidence tables,
junction strings recovered by hash-matching a re-scan of the input TSVs; input read-only)."""
import os, sys, json, time, hashlib, resource
import numpy as np
from multiprocessing import get_context
from scipy.stats import norm, mannwhitneyu, spearmanr, rankdata

sys.path.insert(0, '/workspace/work/statistics')
import d03_common as cm
import d02_core as core

t0 = time.time()
G = cm.setup()
y, ix, grp = G['y'], G['ix'], G['grp']
R = y.size
log = {'setup_s': round(time.time() - t0, 1), 'depth_cut_rows': G['depth_cut'], 'age_knots': G['age_knots'],
       'pseudo_family': G['ginfo'], 'n_index_rows': int(ix.n), 'n_pos': int(y.sum()), 'n_neg': int((y == 0).sum()),
       'n_batchflag': int(G['batch'].sum()), 'n_S4_keep': int(G['masks']['S4'].sum())}
print('setup', log, flush=True)


def wr(r):
    S, nsel, sels, folds = cm.one_cv(y, cm.SEED + r, 'MC', keep_sel=True)
    return r, S, nsel, sels, folds


t1 = time.time()
with get_context('fork').Pool(4) as pool:
    res = sorted(pool.map(wr, range(5)), key=lambda t: t[0])
log['cv_5repeats_s'] = round(time.time() - t1, 1)
print('cv done', log['cv_5repeats_s'], flush=True)

keys = list(res[0][1].keys())
oe_keys = [k for k in keys if k.endswith('|oe')]
scores = np.stack([np.stack([res[r][1][k] for k in keys]) for r in range(5)])   # (5, nkeys, R)
np.savez_compressed(os.path.join(cm.OUT, 'real_oof_scores.npz'), scores=scores, keys=np.array(keys),
                    repertoire_id=np.array(G['ids']), label=y)
# per-repertoire primary OOF scores TSV
with open(os.path.join(cm.OUT, 'real_oof_scores_primary.tsv'), 'w') as fo:
    fo.write('repertoire_id\tlabel_positive\tstudy_group\tcell108\thla_stratum\trepeat\tfold\tscore_M\tscore_C\traw_M\traw_C\n')
    for r in range(5):
        fold_of = np.zeros(R, int)
        for fi, te in enumerate(res[r][4]):
            fold_of[te] = fi
        S = res[r][1]
        for i in range(R):
            fo.write('%s\t%d\t%s\t%d\t%d\t%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\n' % (
                G['ids'][i], y[i], grp[i], G['stratum108'][i], G['hla_code'][i], r, fold_of[i],
                S['M|0.0001|oe'][i], S['C|0.0001|oe'][i], S['M|0.0001|raw'][i], S['C|0.0001|raw'][i]))

# metrics per repeat (C2 on all oe keys)
met = [cm.metrics(y, res[r][1], c2_keys=set(oe_keys)) for r in range(5)]
nsel = [res[r][2] for r in range(5)]
json.dump({'keys': keys, 'metrics_per_repeat': met, 'nsel_per_repeat': nsel},
          open(os.path.join(cm.OUT, 'real_metrics.json'), 'w'), indent=1)

# M1 bootstrap CI (repeat 0, stratified by label, approximate; ignores CV dependence)
rng = np.random.default_rng(cm.SEED)
pos, neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
s0 = res[0][1]['M|0.0001|oe']
sC = res[0][1]['C|0.0001|oe']
bt, btC = [], []
for b in range(2000):
    idx = np.r_[rng.choice(pos, pos.size), rng.choice(neg, neg.size)]
    bt.append(core.auc(y[idx], s0[idx]))
    btC.append(core.auc(y[idx], sC[idx]))
extra = {'M1_boot_ci': [float(np.quantile(bt, 0.025)), float(np.quantile(bt, 0.975))],
         'auc_scoreC_boot_ci': [float(np.quantile(btC, 0.025)), float(np.quantile(btC, 0.975))]}

# D1: among negatives, association of score with DR3-DQ2 / DR4-DQ8 carriage and age
d1 = {}
negm = y == 0
cc = G['carr_cols']
for sk in ('M|0.0001|oe', 'C|0.0001|oe'):
    s = res[0][1][sk]
    dd = {}
    for mname in ('DR3DQ2_markers', 'DR4DQ8_markers', 'DQB1_0602'):
        raw = G['carr_raw'][:, cc.index(mname)]
        ok = negm & np.isin(raw, ['0', '1'])
        a1 = s[ok & (raw == '1')]
        a0 = s[ok & (raw == '0')]
        u = mannwhitneyu(a1, a0, alternative='two-sided')
        dd[mname] = {'n1': int(a1.size), 'n0': int(a0.size), 'auc_carrier_gt_noncarrier': float(u.statistic / (a1.size * a0.size)),
                     'p': float(u.pvalue), 'median1': float(np.median(a1)), 'median0': float(np.median(a0))}
    rho = spearmanr(s[negm], G['age'][negm])
    dd['age_spearman'] = {'rho': float(rho.statistic), 'p': float(rho.pvalue), 'n': int(negm.sum())}
    rhoT = spearmanr(s[~negm], G['age'][~negm])
    dd['age_spearman_T1D'] = {'rho': float(rhoT.statistic), 'p': float(rhoT.pvalue)}
    rd = spearmanr(s, np.log(ix.ncanon))
    dd['logdepth_spearman_all'] = {'rho': float(rd.statistic), 'p': float(rd.pvalue)}
    d1[sk] = dd
extra['D1'] = d1

# H2 overlay: age-adjusted group means (OLS score ~ group + rcs(age)); descriptive only
A = cm.rcs_basis(G['age'], np.array(G['age_knots']))
gl = ['T1D', 'CTRL', 'FDR', 'SDR']
D = np.column_stack([(grp == g).astype(float) for g in gl])
X = np.column_stack([D, A - A.mean(0)])
h2 = {}
for sk in ('M|0.0001|oe', 'C|0.0001|oe', 'M|0.0001|raw', 'C|0.0001|raw'):
    for r in range(5):
        s = res[r][1][sk]
        b, *_ = np.linalg.lstsq(X, s, rcond=None)
        resid = s - X @ b
        sig2 = resid @ resid / (R - X.shape[1])
        cov = sig2 * np.linalg.inv(X.T @ X)
        ent = {g: {'adj_mean': float(b[j]), 'se': float(np.sqrt(cov[j, j])), 'raw_mean': float(s[grp == g].mean()), 'n': int((grp == g).sum())}
               for j, g in enumerate(gl)}
        h2.setdefault(sk, []).append(ent)
extra['H2'] = h2
log['analysis_s'] = round(time.time() - t0, 1)

# ---------------- sequence-level exploratory (all 908; circular on discovery data)
t2 = time.time()
fs = core.fold_stats(ix, y, np.ones(R, bool), m=5)
cand = fs['cand']
pM = fs['p']
pC = norm.sf(fs['Z'])


def bh(p):
    n = p.size
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


qM, qC = bh(pM), bh(pC)
selfreq = {}
for arm in 'MC':
    cnt = np.zeros(ix.n, int)
    for r in range(5):
        for sel in res[r][3]['%s|0.0001|oe' % arm]:
            cnt[sel] += 1
    selfreq[arm] = cnt
seq = {'n_candidates': int(cand.size), 'n_q05_M': int((qM < 0.05).sum()), 'n_q05_C': int((qC < 0.05).sum()),
       'n_q05_both': int(((qM < 0.05) & (qC < 0.05)).sum()), 'n_q10_M': int((qM < 0.10).sum()), 'n_q10_C': int((qC < 0.10).sum()),
       'min_p_M': float(pM.min()), 'min_p_C': float(pC.min()),
       'n_rows_selected_ever_M': int((selfreq['M'] > 0).sum()), 'n_rows_selected_ever_C': int((selfreq['C'] > 0).sum()),
       'n_rows_selected_25of25_M': int((selfreq['M'] == 25).sum()), 'n_rows_selected_25of25_C': int((selfreq['C'] == 25).sum()),
       'n_rows_selected_ge20_M': int((selfreq['M'] >= 20).sum()), 'n_rows_selected_ge20_C': int((selfreq['C'] >= 20).sum())}
sig = np.flatnonzero((qM < 0.05) | (qC < 0.05))
order = sig[np.argsort(np.minimum(pM[sig], pC[sig]))]
rows_t = cand[order]
pub_hash = np.load(os.path.join(core.CACHE, 'pub_hash.npy'))
hashes = pub_hash[ix.row_ids[rows_t]] if rows_t.size else np.zeros(0, np.uint64)
# greedy file cover for string recovery
strings = {}
nfiles = 0
if rows_t.size:
    occ_t = np.concatenate([np.full(ix.indptr[r + 1] - ix.indptr[r], j) for j, r in enumerate(rows_t)])
    occ_r = np.concatenate([ix.ind[ix.indptr[r]:ix.indptr[r + 1]] for r in rows_t])
    uncov = np.ones(rows_t.size, bool)
    chosen = []
    while uncov.any() and len(chosen) < 80:
        m = uncov[occ_t]
        c = np.bincount(occ_r[m], minlength=R)
        rb = int(np.argmax(c))
        chosen.append(rb)
        uncov[np.unique(occ_t[occ_r == rb])] = False
    target = {int(h): j for j, h in enumerate(hashes)}
    for rb in chosen:
        fn = G['rows'][rb]['filename']
        with open(os.path.join('/workspace/data/ds8', fn), 'rb') as f:
            data = f.read()
        for line in data.split(b'\n')[1:]:
            if not line:
                continue
            parts = line.rstrip(b'\r').split(b'\t')
            j = parts[0]
            h = int.from_bytes(hashlib.blake2b(j, digest_size=8).digest(), 'little')
            if h in target and h not in strings:
                strings[h] = (j.decode(), parts[1].decode())
        nfiles += 1
seq['n_files_scanned'] = nfiles
seq['n_strings_recovered'] = len(strings)
seq['n_table_rows'] = int(rows_t.size)
cr = G['carr_raw']
dq2 = cr[:, cc.index('DR3DQ2_markers')]
dq8 = cr[:, cc.index('DR4DQ8_markers')]
hl = core.HLA_LEVELS
with open(os.path.join(cm.OUT, 'seq_exploratory_q05.tsv'), 'w') as fo:
    hdr = ['rank', 'junction_aa', 'hash64', 'v_call_example', 'length', 'sig_arms', 'p_fisher', 'q_fisher', 'Z_cmh', 'p_cmh', 'q_cmh',
           'n_carriers', 'n_T1D', 'n_NEG', 'pct_T1D', 'pct_NEG', 'OR_haldane', 'selfreq_M_of25', 'selfreq_C_of25',
           'n_CTRL_of131', 'n_FDR_of433', 'n_SDR_of46', 'carrier_median_age', 'carrier_DR3DQ2_rate', 'carrier_DR4DQ8_rate'] + \
          ['HLA_%s_T1D|NEG' % h.split('_')[0] for h in hl]
    fo.write('\t'.join(hdr) + '\n')
    for rank, (jj, r) in enumerate(zip(order, rows_t), 1):
        reps = ix.ind[ix.indptr[r]:ix.indptr[r + 1]]
        n1 = int(y[reps].sum())
        n0 = reps.size - n1
        orh = ((n1 + 0.5) * (610 - n0 + 0.5)) / ((298 - n1 + 0.5) * (n0 + 0.5))
        h = int(hashes[rank - 1])
        js, vc = strings.get(h, ('NA', 'NA'))
        arms = ('M' if qM[jj] < 0.05 else '') + ('C' if qC[jj] < 0.05 else '')
        d2 = dq2[reps]; d8 = dq8[reps]
        r2 = np.mean(d2[np.isin(d2, ['0', '1'])] == '1') if np.isin(d2, ['0', '1']).any() else np.nan
        r8 = np.mean(d8[np.isin(d8, ['0', '1'])] == '1') if np.isin(d8, ['0', '1']).any() else np.nan
        hs = ['%d/%d|%d/%d' % (int(((G['hla_code'][reps] == k) & (y[reps] == 1)).sum()), int(((G['hla_code'] == k) & (y == 1)).sum()),
                               int(((G['hla_code'][reps] == k) & (y[reps] == 0)).sum()), int(((G['hla_code'] == k) & (y == 0)).sum())) for k in range(6)]
        vals = [rank, js, h, vc, len(js) if js != 'NA' else 'NA', arms, '%.3g' % pM[jj], '%.3g' % qM[jj], '%.3f' % fs['Z'][jj],
                '%.3g' % pC[jj], '%.3g' % qC[jj], reps.size, n1, n0, '%.1f' % (100 * n1 / 298), '%.1f' % (100 * n0 / 610), '%.2f' % orh,
                selfreq['M'][r], selfreq['C'][r], int((grp[reps] == 'CTRL').sum()), int((grp[reps] == 'FDR').sum()),
                int((grp[reps] == 'SDR').sum()), '%.1f' % np.median(G['age'][reps]), '%.2f' % r2, '%.2f' % r8] + hs
        fo.write('\t'.join(str(v) for v in vals) + '\n')
# base rates for reference
seq['base_DR3DQ2_rate_all'] = float(np.mean(dq2[np.isin(dq2, ['0', '1'])] == '1'))
seq['base_DR4DQ8_rate_all'] = float(np.mean(dq8[np.isin(dq8, ['0', '1'])] == '1'))
seq['base_median_age_all'] = float(np.median(G['age']))
seq['seq_s'] = round(time.time() - t2, 1)
extra['seq'] = seq
log['total_s'] = round(time.time() - t0, 1)
log['maxrss_parent_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
extra['log'] = log
json.dump(extra, open(os.path.join(cm.OUT, 'real_extra.json'), 'w'), indent=1)
print(json.dumps(log), flush=True)
print('seq', json.dumps(seq), flush=True)
print('DONE', flush=True)
