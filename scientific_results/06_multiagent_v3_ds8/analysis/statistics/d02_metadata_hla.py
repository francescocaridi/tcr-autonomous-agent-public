"""D02 metadata parsing, HLA code verification, covariate tables and confounding diagnostics.

LABEL USE: this script uses label_positive and study_group_description ONLY for
descriptive covariate tables and confounding diagnostics (univariate AUCs and a
TCR-free covariate-only cross-validated logistic model). No TCR sequence content
is related to labels here.

Seeds: bootstrap rng 20261203; CV splits random_state 20261203 + repeat index.
"""
import csv, json, os, sys, time, itertools
from collections import Counter, defaultdict
import numpy as np

WORK = '/workspace/work/statistics'
OUT = os.path.join(WORK, 'd02_out')
META = '/workspace/data/ds8/metadata.csv'
LOCI = ['A', 'B', 'C', 'DPA1', 'DPB1', 'DQA1', 'DQB1', 'DRB1', 'DRB3', 'DRB4', 'DRB5']
SEED = 20261203
t0 = time.time()

rows = list(csv.DictReader(open(META, newline='')))
assert len(rows) == 908
prof = {r['repertoire_id']: r for r in csv.DictReader(open(os.path.join(OUT, 'repertoire_profile.tsv'), newline=''), delimiter='\t')}
assert len(prof) == 908

report = {}
# ---------------- basic metadata checks
lab = np.array([r['label_positive'] == 'True' for r in rows])
assert set(r['label_positive'] for r in rows) <= {'True', 'False'}
grp = np.array([r['study_group_description'] for r in rows])
report['group_by_label'] = {g: {'pos': int(((grp == g) & lab).sum()), 'neg': int(((grp == g) & ~lab).sum())} for g in sorted(set(grp))}
sex_raw = np.array([r['sex'] for r in rows])
report['sex_values'] = dict(Counter(sex_raw))
age = np.array([float(r['age']) if r['age'].strip() != '' else np.nan for r in rows])
report['age_missing'] = int(np.isnan(age).sum())
assert all(r['filename'] == r['repertoire_id'] + '.tsv' for r in rows)

# ---------------- HLA parsing
tok_counter = defaultdict(Counter)
fmt_counter = Counter()
hla = []  # list of dict locus -> (a1,a2) with None for NA; or None if field empty
for r in rows:
    d = {}
    for L in LOCI:
        v = r[L].strip()
        if v == '':
            d[L] = None
            fmt_counter['empty'] += 1
            continue
        parts = v.split(';')
        fmt_counter['nparts=%d' % len(parts)] += 1
        al = []
        for p in parts:
            p = p.strip()
            tok_counter[L][p] += 1
            if p == 'NA':
                al.append(None)
            elif p.isdigit():
                al.append(int(p))
            else:
                al.append(('BAD', p))
        d[L] = tuple(al)
    hla.append(d)
report['hla_field_formats'] = dict(fmt_counter)
bad_tokens = {L: [t for t in c if not (t == 'NA' or t.isdigit())] for L, c in tok_counter.items()}
report['hla_bad_tokens'] = {L: v for L, v in bad_tokens.items() if v}
report['hla_allele_spectrum'] = {L: dict(tok_counter[L].most_common()) for L in LOCI}

all_empty = np.array([all(d[L] is None for L in LOCI) for d in hla])
any_empty = np.array([any(d[L] is None for L in LOCI) for d in hla])
n_na = np.array([sum(1 for L in LOCI if d[L] is not None for a in d[L] if a is None) for d in hla])
report['hla_all_empty_total'] = int(all_empty.sum())
report['hla_partially_empty_fields_not_all'] = int((any_empty & ~all_empty).sum())
report['hla_na_alleles_by_locus'] = {L: int(sum(1 for d in hla if d[L] is not None for a in d[L] if a is None)) for L in LOCI}
report['hla_reps_with_any_NA'] = int((n_na > 0).sum())


def groups_of(d, L):
    if d[L] is None:
        return None
    return [None if a is None else a // 100 for a in d[L]]


# ---------------- 9901 verification against DRB1 groups
DRB3_G = {3, 11, 12, 13, 14}
DRB4_G = {4, 7, 9}
DRB5_G = {15, 16}
ver = Counter()
mism_examples = []
mism_table = Counter()
for i, d in enumerate(hla):
    if d['DRB1'] is None or any(d[L] is None for L in ('DRB3', 'DRB4', 'DRB5')):
        ver['skipped_missing_field'] += 1
        continue
    g = groups_of(d, 'DRB1')
    if None in g:
        ver['skipped_DRB1_NA'] += 1
        continue
    exp = {'DRB3': sum(x in DRB3_G for x in g), 'DRB4': sum(x in DRB4_G for x in g), 'DRB5': sum(x in DRB5_G for x in g)}
    obs, obs_na = {}, {}
    for L in ('DRB3', 'DRB4', 'DRB5'):
        obs[L] = sum(1 for a in d[L] if a is not None and a != 9901)
        obs_na[L] = sum(1 for a in d[L] if a is None)
    ok = all(obs[L] == exp[L] for L in exp)
    ok_na = all(obs[L] <= exp[L] <= obs[L] + obs_na[L] for L in exp)
    if ok:
        ver['exact_match'] += 1
    elif ok_na:
        ver['match_allowing_NA'] += 1
    else:
        ver['mismatch'] += 1
        key = 'DRB1grp=%s exp=%s obs=%s' % (sorted(g), [exp[L] for L in ('DRB3', 'DRB4', 'DRB5')], [obs[L] for L in ('DRB3', 'DRB4', 'DRB5')])
        mism_table[key] += 1
        if len(mism_examples) < 15:
            mism_examples.append({L: d[L] for L in ('DRB1', 'DRB3', 'DRB4', 'DRB5')})
ver_locus = Counter()
for i, d in enumerate(hla):
    if d['DRB1'] is None or any(d[L] is None for L in ('DRB3', 'DRB4', 'DRB5')):
        continue
    g = groups_of(d, 'DRB1')
    if None in g:
        continue
    for L, G in (('DRB3', DRB3_G), ('DRB4', DRB4_G), ('DRB5', DRB5_G)):
        e = sum(x in G for x in g)
        o = sum(1 for a in d[L] if a is not None and a != 9901)
        ver_locus['%s_%s' % (L, 'match' if e == o else ('obs<exp' if o < e else 'obs>exp'))] += 1
# 9901 appearing outside DRB3/4/5?
report['code_9901_outside_DRB345'] = {L: tok_counter[L].get('9901', 0) for L in LOCI if L not in ('DRB3', 'DRB4', 'DRB5')}
report['verify_9901'] = {'summary': dict(ver), 'per_locus': dict(ver_locus), 'mismatch_patterns': dict(mism_table.most_common()),
                         'mismatch_examples': [{k: list(v) for k, v in e.items()} for e in mism_examples]}

# ---------------- T1D-relevant class II carriage indicators
def carries(d, L, codes):
    if d[L] is None:
        return None
    a = d[L]
    if any(x in codes for x in a if x is not None):
        return True
    if None in a:
        return None  # NA allele could be the one -> undetermined
    return False


def count_codes(d, L, pred):
    if d[L] is None or None in d[L]:
        return None
    return sum(1 for x in d[L] if pred(x))


DR4_RISK = lambda x: x // 100 == 4 and x not in (403, 406)
feat = []
for d in hla:
    f = {}
    f['DRB1_0301'] = carries(d, 'DRB1', {301})
    f['DRB1_04any'] = None if d['DRB1'] is None else (True if any(x is not None and x // 100 == 4 for x in d['DRB1']) else (None if None in d['DRB1'] else False))
    f['DRB1_04risk'] = None if d['DRB1'] is None else (True if any(x is not None and DR4_RISK(x) for x in d['DRB1']) else (None if None in d['DRB1'] else False))
    f['DQA1_0501'] = carries(d, 'DQA1', {501})
    f['DQA1_03'] = None if d['DQA1'] is None else (True if any(x is not None and x // 100 == 3 for x in d['DQA1']) else (None if None in d['DQA1'] else False))
    f['DQB1_0201'] = carries(d, 'DQB1', {201})
    f['DQB1_0302'] = carries(d, 'DQB1', {302})
    f['DQB1_0602'] = carries(d, 'DQB1', {602})
    def all3(a, b, c):
        if a is False or b is False or c is False:
            return False
        if a is None or b is None or c is None:
            return None
        return True
    f['DR3DQ2_markers'] = all3(f['DRB1_0301'], f['DQA1_0501'], f['DQB1_0201'])
    f['DR4DQ8_markers'] = all3(f['DRB1_04risk'], f['DQA1_03'], f['DQB1_0302'])
    nDR3 = count_codes(d, 'DRB1', lambda x: x == 301)
    nDR4 = count_codes(d, 'DRB1', DR4_RISK)
    # derived genotype class (cis assumed)
    if all(d[L] is None for L in LOCI):
        cls = 'HLA_missing'
    elif f['DR3DQ2_markers'] is None or f['DR4DQ8_markers'] is None or f['DQB1_0602'] is None:
        cls = 'undetermined_NA'
    elif f['DR3DQ2_markers'] and f['DR4DQ8_markers']:
        cls = 'DR3/DR4'
    elif f['DR4DQ8_markers']:
        cls = 'DR4-DQ8/DR4-DQ8' if nDR4 == 2 else 'DR4-DQ8/x'
    elif f['DR3DQ2_markers']:
        cls = 'DR3-DQ2/DR3-DQ2' if nDR3 == 2 else 'DR3-DQ2/x'
    elif f['DQB1_0602']:
        cls = 'DQB1*06:02_noRisk'
    else:
        cls = 'other'
    f['risk_class'] = cls
    # coarse stratum for conditioning
    coarse = {'DR3/DR4': 'R1_DR3/DR4', 'DR4-DQ8/DR4-DQ8': 'R2_DR4-DQ8', 'DR4-DQ8/x': 'R2_DR4-DQ8',
              'DR3-DQ2/DR3-DQ2': 'R3_DR3-DQ2', 'DR3-DQ2/x': 'R3_DR3-DQ2', 'DQB1*06:02_noRisk': 'R5_DQB1*06:02',
              'other': 'R4_other', 'HLA_missing': 'R0_missing', 'undetermined_NA': 'R0_undetermined'}[cls]
    f['risk_stratum'] = coarse
    # flags of haplotype-marker inconsistency / phase ambiguity
    flags = []
    if f['DRB1_0301'] and not (f['DQA1_0501'] and f['DQB1_0201']):
        flags.append('DR3_without_full_DQ2_markers')
    if f['DRB1_04risk'] and f['DQB1_0302'] is False:
        flags.append('DR4risk_without_DQB1*03:02')
    if f['DQB1_0302'] and f['DRB1_04any'] is False:
        flags.append('DQB1*03:02_without_DR4')
    if f['DR4DQ8_markers'] and nDR4 == 1 and d['DQB1'] is not None and None not in d['DQB1'] and all(x // 100 == 3 for x in d['DQB1']) and d['DQB1'][0] != d['DQB1'][1]:
        flags.append('phase_ambiguous_DQB1*03_pair')
    if f['DR3DQ2_markers'] and nDR3 == 1 and d['DQB1'] is not None and None not in d['DQB1'] and all(x // 100 == 2 for x in d['DQB1']) and d['DQB1'][0] != d['DQB1'][1]:
        flags.append('phase_ambiguous_DQB1*02_pair')
    f['flags'] = ';'.join(flags)
    feat.append(f)

# ---------------- covariate table
groups = ['T1D', 'CTRL', 'FDR', 'SDR']
nrows = np.array([int(prof[r['repertoire_id']]['n_rows']) for r in rows], dtype=float)
tsum = np.array([int(prof[r['repertoire_id']]['templates_sum']) for r in rows], dtype=float)
qc_keys = ['frac_noncanonical', 'frac_not_startC', 'frac_not_endFW', 'frac_v_ambiguous', 'frac_v_family', 'frac_v_unresolved',
           'frac_d_unknown', 'frac_templates_eq1', 'templates_max', 'templates_median', 'clonality_templates', 'len_mean_canon']
qc = {k: np.array([float(prof[r['repertoire_id']][k]) for r in rows]) for k in qc_keys}

with open(os.path.join(OUT, 'covariates.tsv'), 'w', newline='') as fo:
    w = csv.writer(fo, delimiter='\t')
    hdr = ['repertoire_id', 'label_positive', 'study_group', 'sex', 'age', 'n_rows', 'templates_sum', 'hla_all_missing', 'hla_n_NA_alleles',
           'DRB1_0301', 'DRB1_04any', 'DRB1_04risk', 'DQA1_0501', 'DQA1_03', 'DQB1_0201', 'DQB1_0302', 'DQB1_0602',
           'DR3DQ2_markers', 'DR4DQ8_markers', 'risk_class', 'risk_stratum', 'hla_flags'] + qc_keys
    w.writerow(hdr)
    for i, r in enumerate(rows):
        f = feat[i]
        enc = lambda v: 'NA' if v is None else int(v)
        w.writerow([r['repertoire_id'], int(lab[i]), grp[i], sex_raw[i] if sex_raw[i] else 'NA', '%.4f' % age[i], int(nrows[i]), int(tsum[i]),
                    int(all_empty[i]), int(n_na[i])] + [enc(f[k]) for k in hdr[9:19]] + [f['risk_class'], f['risk_stratum'], f['flags']] +
                   ['%.6g' % qc[k][i] for k in qc_keys])


# ---------------- descriptive tables
def q(x):
    x = x[~np.isnan(x)]
    if x.size == 0:
        return 'NA'
    return '%.4g [%.4g-%.4g] (min %.4g, max %.4g)' % (np.median(x), np.percentile(x, 25), np.percentile(x, 75), x.min(), x.max())


desc = {}
for g in groups + ['NEG_all']:
    m = (grp == g) if g != 'NEG_all' else ~lab
    desc[g] = {
        'n': int(m.sum()),
        'age': q(age[m]), 'age_lt18_frac': float((age[m] < 18).mean()),
        'sex_M': int((sex_raw[m] == 'M').sum()), 'sex_F': int((sex_raw[m] == 'F').sum()), 'sex_missing': int((sex_raw[m] == '').sum()),
        'n_rows': q(nrows[m]), 'templates_sum': q(tsum[m]), 'templates_per_row': q(tsum[m] / nrows[m]),
        'hla_all_missing': int(all_empty[m].sum()), 'hla_any_NA_allele': int((n_na[m] > 0).sum()),
    }
    for k in qc_keys:
        desc[g]['qc_' + k] = q(qc[k][m])
report['descriptive_by_group'] = desc

carr_keys = ['DRB1_0301', 'DRB1_04any', 'DRB1_04risk', 'DQA1_0501', 'DQA1_03', 'DQB1_0201', 'DQB1_0302', 'DQB1_0602', 'DR3DQ2_markers', 'DR4DQ8_markers']
carr = {}
for g in groups + ['NEG_all']:
    m = (grp == g) if g != 'NEG_all' else ~lab
    idx = np.flatnonzero(m)
    c = {}
    for k in carr_keys:
        vals = [feat[i][k] for i in idx]
        det = [v for v in vals if v is not None]
        c[k] = '%d/%d (%.1f%%)' % (sum(det), len(det), 100.0 * sum(det) / max(1, len(det)))
    c['risk_class'] = dict(Counter(feat[i]['risk_class'] for i in idx))
    c['risk_stratum'] = dict(Counter(feat[i]['risk_stratum'] for i in idx))
    c['flags'] = dict(Counter(fl for i in idx for fl in feat[i]['flags'].split(';') if fl))
    carr[g] = c
report['hla_carriage_by_group'] = carr

# ---------------- HLA-identical genotype groups (label-blind construction; composition reported)
CORE = ['A', 'B', 'C', 'DPA1', 'DPB1', 'DQA1', 'DQB1', 'DRB1', 'DRB3', 'DRB4', 'DRB5']
sig = {}
for i, d in enumerate(hla):
    if any(d[L] is None or None in d[L] for L in CORE):
        continue
    sig.setdefault(tuple(tuple(sorted(d[L])) for L in CORE), []).append(i)
ident = [v for v in sig.values() if len(v) > 1]
comp = Counter('+'.join(sorted(grp[i] for i in v)) for v in ident)
report['hla_identical_11locus'] = {'n_complete_genotypes': int(sum(len(v) for v in sig.values())),
                                   'n_groups_size_gt1': len(ident), 'n_reps_in_groups': int(sum(len(v) for v in ident)),
                                   'group_size_dist': dict(Counter(len(v) for v in ident)), 'composition': dict(comp.most_common())}
# haplo-compatibility (share >=1 allele at every one of A,B,C,DRB1,DQB1) -- candidate first-degree pairs
COMP = ['A', 'B', 'C', 'DRB1', 'DQB1']
okidx = [i for i, d in enumerate(hla) if all(d[L] is not None and None not in d[L] for L in COMP)]
sets = {i: [set(hla[i][L]) for L in COMP] for i in okidx}
n_comp = 0
comp_lab = Counter()
for a, b in itertools.combinations(okidx, 2):
    if all(sets[a][k] & sets[b][k] for k in range(len(COMP))):
        n_comp += 1
        comp_lab['+'.join(sorted((grp[a], grp[b])))] += 1
# null: shuffle each locus independently across individuals (breaks LD -> lower bound of chance sharing)
rng = np.random.default_rng(SEED)
null_counts = []
arr_idx = np.array(okidx)
for rep in range(3):
    perm = [rng.permutation(arr_idx) for _ in COMP]
    ps = {okidx[j]: [sets[perm[k][j]][k] for k in range(len(COMP))] for j in range(len(okidx))}
    c = 0
    for a, b in itertools.combinations(okidx, 2):
        if all(ps[a][k] & ps[b][k] for k in range(len(COMP))):
            c += 1
    null_counts.append(c)
report['haplo_compatible_pairs_ABC_DRB1_DQB1'] = {'n_typed': len(okidx), 'n_pairs_total': len(okidx) * (len(okidx) - 1) // 2,
                                                  'n_compatible_pairs': n_comp, 'composition': dict(comp_lab.most_common()),
                                                  'null_locus_shuffled_counts(LD broken)': null_counts}

# ---------------- confounding diagnostics: univariate AUCs (label used; TCR-free)
from sklearn.metrics import roc_auc_score


def auc_ci(y, s, nboot=2000, seed=SEED):
    ok = ~np.isnan(s)
    y, s = y[ok], s[ok]
    a = roc_auc_score(y, s)
    rg = np.random.default_rng(seed)
    pos, neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    bs = []
    for _ in range(nboot):
        ii = np.concatenate([rg.choice(pos, pos.size), rg.choice(neg, neg.size)])
        bs.append(roc_auc_score(y[ii], s[ii]))
    return {'auc': round(float(a), 4), 'ci95': [round(float(np.percentile(bs, 2.5)), 4), round(float(np.percentile(bs, 97.5)), 4)], 'n_pos': int(pos.size), 'n_neg': int(neg.size)}


sexM = np.array([1.0 if s == 'M' else (0.0 if s == 'F' else np.nan) for s in sex_raw])
univ_vars = {'age': age, 'sex_male': sexM, 'log10_n_rows': np.log10(nrows), 'log10_templates_sum': np.log10(tsum),
             'templates_per_row': tsum / nrows}
for k in carr_keys:
    univ_vars['HLA_' + k] = np.array([np.nan if f[k] is None else float(f[k]) for f in feat])
for k in ['frac_noncanonical', 'frac_v_ambiguous', 'frac_v_family', 'frac_d_unknown', 'frac_templates_eq1', 'clonality_templates', 'len_mean_canon']:
    univ_vars['QC_' + k] = qc[k]
comparisons = {'T1D_vs_allNEG': np.ones(908, bool), 'T1D_vs_CTRL': (grp == 'T1D') | (grp == 'CTRL'),
               'T1D_vs_FDR': (grp == 'T1D') | (grp == 'FDR'), 'T1D_vs_SDR': (grp == 'T1D') | (grp == 'SDR')}
univ = {}
for vn, v in univ_vars.items():
    univ[vn] = {}
    for cn, m in comparisons.items():
        univ[vn][cn] = auc_ci(lab[m].astype(int), v[m])
report['univariate_auc'] = univ
# missing-HLA indicator vs label
report['hla_missing_by_label'] = {'T1D': int(all_empty[lab].sum()), 'NEG': int(all_empty[~lab].sum())}

# ---------------- covariate-only multivariable model (TCR-free baseline), repeated stratified CV
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler, SplineTransformer
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.compose import ColumnTransformer

strata_levels = sorted(set(f['risk_stratum'] for f in feat))
S = np.array([[1.0 if f['risk_stratum'] == s else 0.0 for s in strata_levels] for f in feat])
sex_enc = np.where(np.isnan(sexM), 0.5, sexM)
sex_miss = np.isnan(sexM).astype(float)
logn = np.log10(nrows)
logt = np.log10(tsum)
# per-allele carriage over all loci for common alleles (freq of carriage >= 2%), NA -> 0 with missing indicators
allele_cols = []
for L in LOCI:
    cnt = Counter()
    for d in hla:
        if d[L] is not None:
            for a in set(x for x in d[L] if x is not None and x != 9901):
                cnt[a] += 1
    for a, c in cnt.items():
        if c >= 0.02 * 908:
            allele_cols.append((L, a))
A = np.array([[1.0 if (d[L] is not None and a in d[L]) else 0.0 for (L, a) in allele_cols] for d in hla])
miss = all_empty.astype(float)[:, None]
blocks = {
    'age_spline': np.c_[age],
    'depth': np.c_[logn, logt],
    'sex': np.c_[sex_enc, sex_miss],
    'hla_risk_strata': S,
    'hla_all_common_alleles': np.c_[A, miss],
}


def cv_auc(X, y, spline_cols=0, n_rep=5, C_grid=(0.01, 0.1, 1.0, 10.0)):
    aucs = []
    for rep in range(n_rep):
        skf = StratifiedKFold(5, shuffle=True, random_state=SEED + rep)
        oof = np.zeros(len(y))
        for tr, te in skf.split(X, y):
            # inner selection of C on training fold only
            best, bestC = -1, None
            for C in C_grid:
                inner = StratifiedKFold(5, shuffle=True, random_state=SEED + 1000 + rep)
                io = np.zeros(len(tr))
                for itr, ite in inner.split(X[tr], y[tr]):
                    m = build(spline_cols, C)
                    m.fit(X[tr][itr], y[tr][itr])
                    io[ite] = m.decision_function(X[tr][ite])
                a = roc_auc_score(y[tr], io)
                if a > best:
                    best, bestC = a, C
            m = build(spline_cols, bestC)
            m.fit(X[tr], y[tr])
            oof[te] = m.decision_function(X[te])
        aucs.append(roc_auc_score(y, oof))
    return {'mean_auc': round(float(np.mean(aucs)), 4), 'sd_over_repeats': round(float(np.std(aucs)), 4), 'n_repeats': n_rep}


def build(spline_cols, C):
    if spline_cols:
        ct = ColumnTransformer([('sp', SplineTransformer(n_knots=5, degree=3), list(range(spline_cols)))], remainder='passthrough')
        return make_pipeline(ct, StandardScaler(), LogisticRegression(C=C, max_iter=5000))
    return make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=5000))


y = lab.astype(int)
models = {
    'age': (blocks['age_spline'], 1),
    'depth': (blocks['depth'], 0),
    'sex': (blocks['sex'], 0),
    'hla_risk_strata': (blocks['hla_risk_strata'], 0),
    'hla_all_common_alleles': (blocks['hla_all_common_alleles'], 0),
    'age+sex+depth': (np.c_[blocks['age_spline'], blocks['sex'], blocks['depth']], 1),
    'age+sex+depth+hla_risk_strata': (np.c_[blocks['age_spline'], blocks['sex'], blocks['depth'], blocks['hla_risk_strata']], 1),
    'age+sex+depth+hla_all_common_alleles': (np.c_[blocks['age_spline'], blocks['sex'], blocks['depth'], blocks['hla_all_common_alleles']], 1),
}
cov_models = {}
for name, (X, sc) in models.items():
    cov_models[name] = cv_auc(X, y, spline_cols=sc)
report['covariate_only_cv_auc'] = cov_models
report['n_common_hla_allele_columns'] = len(allele_cols)
report['seconds'] = time.time() - t0
with open(os.path.join(OUT, 'metadata_hla_report.json'), 'w') as f:
    json.dump(report, f, indent=1, default=str)
skip = {'hla_allele_spectrum'}
print(json.dumps({k: v for k, v in report.items() if k not in skip}, indent=1, default=str))
