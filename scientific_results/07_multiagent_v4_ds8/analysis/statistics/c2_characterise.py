"""C2 (c): characterisation of screen/fold candidates vs incidence-matched background (V4 DS8, D4).
Also POSTHOC sensitivity (recorded as deviation): marginal Fisher count statistic under stratified nulls S1/S2.

Inputs: c2_cache/c2_incidence_ge5.npz, c2_cache/c2_candidates.npz, c2_cache/c2_retrieved_rows.tsv,
        results/statistics/c2_candidates_screen_raw.tsv, metadata.
Outputs: results/statistics/c2_candidates.tsv (candidate table), c2_candidate_characterisation.json,
         c2_background_characterisation.tsv ; log work/statistics/c2_characterise.log
"""
import csv
import json
import os
import re
import resource
import sys
import time
from collections import Counter, defaultdict

sys.path.insert(0, "/workspace/work/statistics")
import numpy as np
from scipy import stats

from c2_common import (CACHE, RES, SEED, WORK, Incidence, age_band, allele_carriage, basic, hla_dq_group,
                       hyper_tables, load_meta, marker_calls, parse_hla)

LOG = open(os.path.join(WORK, "c2_characterise.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


meta, summ = load_meta()
hla = parse_hla(meta)
y, grp, age, n_rows = basic(meta, summ)
N = len(y)
neg = ~y
mk = marker_calls(hla)
al_all = allele_carriage(hla, min_carriers=10)
al = {k: v for k, v in al_all.items() if np.nansum(v[neg]) >= 10 and np.nansum(1 - v[neg]) >= 10}
p(f"markers {list(mk)}; alleles with >=10 carriers and >=10 non-carriers among negatives: {len(al)}")
inc, _, _ = Incidence.load()
cz = np.load(os.path.join(CACHE, "c2_candidates.npz"))
allc = cz["allc"]
sets = {k: cz[k] for k in ("A_up", "A_dn", "B_up", "B_dn", "BG_up", "BG_dn")}
with open(os.path.join(RES, "c2_candidates_screen_raw.tsv"), newline="") as fh:
    raw = {int(r["col"]): r for r in csv.DictReader(fh, delimiter="\t")}

# ---------------- retrieved strings / V / J and verification ----------------
ret = defaultdict(list)
with open(os.path.join(CACHE, "c2_retrieved_rows.tsv"), newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        ret[int(r["col"])].append((int(r["row"]), r["junction_aa"], r["v_call"], r["j_call"]))
P = inc.presence(allc)
colpos = {int(c): i for i, c in enumerate(allc)}
bad = 0
info = {}
for c in allc:
    c = int(c)
    rows = ret[c]
    strs = {s for _, s, _, _ in rows}
    rr = sorted(r for r, _, _, _ in rows)
    ok = (len(strs) == 1 and rr == sorted(np.flatnonzero(P[colpos[c]]).tolist())
          and len(next(iter(strs))) == int(inc.length[c]))
    bad += not ok
    vc = Counter(v for _, _, v, _ in rows)
    vf = Counter((re.match(r"(TCRBV\d+)", v).group(1) if re.match(r"TCRBV\d+", v) else v) for _, _, v, _ in rows)
    jc = Counter(j for _, _, _, j in rows)
    v1, nv = vc.most_common(1)[0]
    f1, nf = vf.most_common(1)[0]
    j1, nj = jc.most_common(1)[0]
    info[c] = dict(seq=next(iter(strs)), v=v1, v_frac=nv / len(rows), vfam=f1, vfam_frac=nf / len(rows),
                   j=j1, j_frac=nj / len(rows), n_v_distinct=len(vc))
p(f"verification: {len(allc)} columns; columns failing (string unique, rows == incidence presence, length): {bad}")

# ---------------- per-column tests ----------------
def fisher_marker(pres, call, sub):
    d = sub & ~np.isnan(call)
    c = call[d] == 1
    pr = pres[d]
    a = int((pr & c).sum()); b = int((pr & ~c).sum()); cc = int((~pr & c).sum()); dd = int((~pr & ~c).sum())
    if (a + b) == 0 or (a + cc) == 0 or (b + dd) == 0:
        return np.nan, 1.0
    _, pv = stats.fisher_exact([[a, b], [cc, dd]])
    orh = (a + .5) * (dd + .5) / ((b + .5) * (cc + .5))
    return orh, pv


res = {}
al_names = list(al)
for c in allc:
    c = int(c)
    pres = P[colpos[c]]
    r = {}
    for g in ("CTRL", "SDR", "FDR", "T1D"):
        r[f"n_{g}"] = int(pres[grp == g].sum())
    for mname, call in mk.items():
        r[f"NEG_{mname}_OR"], r[f"NEG_{mname}_p"] = fisher_marker(pres, call, neg)
        r[f"T1D_{mname}_OR"], r[f"T1D_{mname}_p"] = fisher_marker(pres, call, y)
    pv = [r[f"NEG_{m}_p"] for m in mk]
    r["NEG_min_marker_p"] = float(np.min(pv))
    r["NEG_min_marker"] = list(mk)[int(np.argmin(pv))]
    a1 = pres[neg & (age > 0)]
    if 0 < a1.sum() < len(a1):
        U, pa = stats.mannwhitneyu(age[neg][a1], age[neg][~a1], alternative="two-sided")
        r["NEG_age_auc"] = U / (a1.sum() * (~a1).sum())
        r["NEG_age_p"] = pa
    else:
        r["NEG_age_auc"], r["NEG_age_p"] = np.nan, 1.0
    res[c] = r
# allele scan within negatives (doubled one-sided hypergeometric), vectorised per allele
Pneg = P[:, neg]
amin = np.ones(len(allc))
aarg = np.array([""] * len(allc), dtype=object)
for name in al_names:
    call = al[name][neg]
    d = ~np.isnan(call)
    car = (call == 1) & d
    Nd, K = int(d.sum()), int(car.sum())
    n = Pneg[:, d].sum(1)
    a = (Pneg & car[None, :]).sum(1)
    pu = stats.hypergeom.sf(a - 1, Nd, K, n)
    pd = stats.hypergeom.cdf(a, Nd, K, n)
    p2 = np.minimum(1.0, 2 * np.minimum(pu, pd))
    better = p2 < amin
    amin[better] = p2[better]
    aarg[better] = name
for i, c in enumerate(allc):
    res[int(c)]["NEG_min_allele_p"] = float(amin[i])
    res[int(c)]["NEG_min_allele"] = aarg[i]


# ---------------- aggregate comparisons vs background ----------------
def arr(cols, key):
    return np.array([res[int(c)][key] for c in cols], dtype=float)


agg = {}
tests = []
for cand, bg in (("A_up", "BG_up"), ("A_dn", "BG_dn"), ("B_up", "BG_up")):
    C, Bg = sets[cand], sets[bg]
    if len(C) == 0:
        continue
    d = dict(n_cand=int(len(C)), n_bg=int(len(Bg)),
             median_incidence_cand=float(np.median(inc.cnt[C])), median_incidence_bg=float(np.median(inc.cnt[Bg])))
    # any-marker
    xc, xb = arr(C, "NEG_min_marker_p") < 0.05, arr(Bg, "NEG_min_marker_p") < 0.05
    orr, pf = stats.fisher_exact([[xc.sum(), (~xc).sum()], [xb.sum(), (~xb).sum()]])
    d["anymarker_p<0.05_frac"] = [float(xc.mean()), float(xb.mean())]
    d["anymarker_fisher_p"] = pf
    tests.append((f"{cand}: any-marker p<0.05 vs bg", pf))
    # per marker
    for m in mk:
        pc, pb = arr(C, f"NEG_{m}_p"), arr(Bg, f"NEG_{m}_p")
        oc, ob = np.log(arr(C, f"NEG_{m}_OR")), np.log(arr(Bg, f"NEG_{m}_OR"))
        d[f"{m}_p<0.05_frac"] = [float((pc < 0.05).mean()), float((pb < 0.05).mean())]
        d[f"{m}_mean_logOR"] = [float(np.nanmean(oc)), float(np.nanmean(ob))]
        d[f"{m}_logOR_MWU_p"] = float(stats.mannwhitneyu(oc[~np.isnan(oc)], ob[~np.isnan(ob)]).pvalue)
    # min allele p
    mc, mb = arr(C, "NEG_min_allele_p"), arr(Bg, "NEG_min_allele_p")
    d["min_allele_p_median"] = [float(np.median(mc)), float(np.median(mb))]
    d["min_allele_p<0.001_frac"] = [float((mc < 1e-3).mean()), float((mb < 1e-3).mean())]
    pm = stats.mannwhitneyu(mc, mb, alternative="two-sided").pvalue
    d["min_allele_MWU_p"] = pm
    tests.append((f"{cand}: min allele p vs bg (MWU)", pm))
    d["top_alleles_cand"] = Counter(res[int(c)]["NEG_min_allele"] for c in C if res[int(c)]["NEG_min_allele_p"] < 1e-3).most_common(8)
    # age
    ac, ab_ = arr(C, "NEG_age_auc"), arr(Bg, "NEG_age_auc")
    d["NEG_age_auc_mean"] = [float(np.nanmean(ac)), float(np.nanmean(ab_))]
    xa, xba = arr(C, "NEG_age_p") < 0.05, arr(Bg, "NEG_age_p") < 0.05
    d["age_p<0.05_frac"] = [float(xa.mean()), float(xba.mean())]
    pa = stats.mannwhitneyu(ac[~np.isnan(ac)], ab_[~np.isnan(ab_)]).pvalue
    d["age_auc_MWU_p"] = pa
    tests.append((f"{cand}: NEG age AUC vs bg (MWU)", pa))
    # length
    lc, lb = inc.length[C].astype(float), inc.length[Bg].astype(float)
    d["length_mean"] = [float(lc.mean()), float(lb.mean())]
    pl = stats.mannwhitneyu(lc, lb).pvalue
    d["length_MWU_p"] = pl
    tests.append((f"{cand}: length vs bg (MWU)", pl))
    # V family composition
    fc = Counter(info[int(c)]["vfam"] for c in C)
    fb = Counter(info[int(c)]["vfam"] for c in Bg)
    fams = [f for f in sorted(set(fc) | set(fb)) if fc[f] + fb[f] >= 10]
    tab = np.array([[fc[f] for f in fams] + [sum(v for k, v in fc.items() if k not in fams)],
                    [fb[f] for f in fams] + [sum(v for k, v in fb.items() if k not in fams)]])
    tab = tab[:, tab.sum(0) > 0]
    chi = stats.chi2_contingency(tab)
    d["vfam_chi2_p"] = float(chi.pvalue)
    d["vfam_top_cand"] = fc.most_common(6)
    d["vfam_top_bg"] = fb.most_common(6)
    tests.append((f"{cand}: V family composition vs bg (chi2)", chi.pvalue))
    # group incidence fractions (in-sample; T1D vs NEG difference inflated by selection)
    for g in ("CTRL", "SDR", "FDR", "T1D"):
        ng = (grp == g).sum()
        d[f"mean_inc_frac_{g}"] = [float(np.mean([res[int(c)][f"n_{g}"] / ng for c in C])),
                                   float(np.mean([res[int(c)][f"n_{g}"] / ng for c in Bg]))]
    agg[f"{cand}_vs_{bg}"] = d
    p(f"\n{cand} vs {bg}: " + json.dumps(d, default=float))

# Holm over the characterisation family (A_up, A_dn comparisons only; B_up overlaps A_up -> descriptive)
fam = [(k, v) for k, v in tests if not k.startswith("B_up")]
order = sorted(range(len(fam)), key=lambda i: fam[i][1])
holm = {}
run = 0.0
for r, i in enumerate(order):
    run = max(run, min(1.0, (len(fam) - r) * fam[i][1]))
    holm[fam[i][0]] = dict(p=fam[i][1], p_holm=run)
p("\nCharacterisation family (Holm over A_up/A_dn tests):")
for k, v in holm.items():
    p(f"   {k}: p={v['p']:.3g} holm={v['p_holm']:.3g}")

# ---------------- burden within negatives (A_up vs BG_up) ----------------
burden = {}
for nm in ("A_up", "BG_up", "A_dn", "BG_dn"):
    cols = sets[nm]
    if len(cols) == 0:
        continue
    b = P[[colpos[int(c)] for c in cols]].sum(0) / n_rows * 1e5
    d = {}
    for m, call in mk.items():
        s = neg & ~np.isnan(call)
        c1 = s & (call == 1)
        c0 = s & (call == 0)
        U, pv = stats.mannwhitneyu(b[c1], b[c0])
        d[m] = dict(auc_carrier_vs_non=U / (c1.sum() * c0.sum()), p=pv, n_car=int(c1.sum()), n_non=int(c0.sum()))
    rho = stats.spearmanr(age[neg], b[neg])
    d["age_spearman_NEG"] = [float(rho[0]), float(rho[1])]
    rho2 = stats.spearmanr(np.log10(n_rows[neg]), b[neg])
    d["log10size_spearman_NEG"] = [float(rho2[0]), float(rho2[1])]
    d["median_by_group_IN_SAMPLE"] = {g: float(np.median(b[grp == g])) for g in ("CTRL", "SDR", "FDR", "T1D")}
    burden[nm] = d
    p(f"\nburden {nm} (per 1e5 rows) within negatives: " + json.dumps(d, default=float))

# ---------------- near-neighbour components (Hamming 1) ----------------
def components(cols):
    seqs = [info[int(c)]["seq"] for c in cols]
    par = list(range(len(seqs)))

    def f(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i
    for i in range(len(seqs)):
        for j in range(i + 1, len(seqs)):
            a, b = seqs[i], seqs[j]
            if len(a) == len(b) and sum(x != y_ for x, y_ in zip(a, b)) == 1:
                par[f(i)] = f(j)
    comp = [f(i) for i in range(len(seqs))]
    cnt = Counter(comp)
    return {int(c): (comp[i] if cnt[comp[i]] > 1 else -1) for i, c in enumerate(cols)}, \
        sorted([v for v in cnt.values() if v > 1], reverse=True)


comp_up, sizes_up = components(sets["A_up"])
comp_dn, sizes_dn = components(sets["A_dn"])
comp_bg, sizes_bg = components(sets["BG_up"])
p(f"\nHamming-1 components: A_up sizes>1 {sizes_up} (n in comps {sum(sizes_up)}/{len(sets['A_up'])}); "
  f"A_dn {sizes_dn}; BG_up {sizes_bg} (n in comps {sum(sizes_bg)}/{len(sets['BG_up'])})")

# ---------------- POSTHOC: Fisher count statistic under stratified nulls ----------------
p("\nPOSTHOC: marginal Fisher count statistic under within-stratum permutation (S1, S2), B=200")
dq = hla_dq_group(hla)
ab = age_band(age)
lg = np.log10(n_rows)
S1 = ab * 3 + np.digitize(lg, np.quantile(lg, [1 / 3, 2 / 3]))
S2 = (ab * 2 + (lg > np.median(lg)).astype(int)) * 10 + np.searchsorted(np.unique(dq), dq)
n_all = inc.colsum(np.ones(N, np.int16))
TU, TD = hyper_tables(N, int(y.sum()), N)
TS = [1e-3, 1e-4, 1e-5]


def fcounts(ylab):
    a = inc.colsum(ylab.astype(np.int16))
    pu, pd = TU[n_all, a], TD[n_all, a]
    return [int((pu < t).sum()) for t in TS], [int((pd < t).sum()) for t in TS]


obs = fcounts(y)
posthoc = {}
for nm, S, sd in (("S1", S1, SEED + 7000), ("S2", S2, SEED + 8000)):
    rng = np.random.default_rng(sd)
    nu, nd = [], []
    t = time.perf_counter()
    for b in range(200):
        yp = y.copy()
        for s in np.unique(S):
            ii = np.flatnonzero(S == s)
            yp[ii] = y[ii][rng.permutation(len(ii))]
        u, d_ = fcounts(yp)
        nu.append(u)
        nd.append(d_)
    nu, nd = np.array(nu), np.array(nd)
    posthoc[nm] = dict(thresholds=TS, observed_up=obs[0], observed_dn=obs[1], null_mean_up=nu.mean(0).tolist(),
                       null_sd_up=nu.std(0, ddof=1).tolist(), null_mean_dn=nd.mean(0).tolist(),
                       null_sd_dn=nd.std(0, ddof=1).tolist(),
                       p_up=[(1 + int((nu[:, k] >= obs[0][k]).sum())) / 201 for k in range(3)],
                       p_dn=[(1 + int((nd[:, k] >= obs[1][k]).sum())) / 201 for k in range(3)])
    p(f"  {nm} ({time.perf_counter()-t:.0f}s): " + json.dumps(posthoc[nm]))

# ---------------- candidate table ----------------
order_rows = list(sets["A_up"]) + list(sets["A_dn"]) + [c for c in sets["B_up"] if c not in set(sets["A_up"])] \
    + [c for c in sets["B_dn"] if c not in set(sets["A_dn"])]
mcols = ["DQB1_0302", "DQB1_0201", "DRB1_04", "DRB1_03", "DQ2.5_DQ8", "DQB1_0602", "DRB1_15", "DR3_DR4"]
nG = {g: int((grp == g).sum()) for g in ("CTRL", "SDR", "FDR", "T1D")}
with open(os.path.join(RES, "c2_candidates.tsv"), "w") as fh:
    fh.write("# EXPLORATORY discovery-dataset associations only; not validated; not disease- or antigen-specific. "
             "A_up/A_dn = full-data marginal screen p<1e-4 (in-sample); B = selected in >=3/5 outer training folds.\n")
    hdr = ["sets", "junction_aa", "length", "v_call_majority", "v_frac", "v_family_majority", "j_call_majority",
           "incidence", "n_T1D", "n_CTRL", "n_SDR", "n_FDR", "pct_T1D", "pct_CTRL", "pct_SDR", "pct_FDR",
           "p_up_marginal", "p_dn_marginal", "z_S1_age_size", "z_S2_age_size_HLA", "FWER_P0", "FWER_P1", "FWER_P2",
           "nfolds_up", "nfolds_dn"] + [f"NEG_{m}_{s}" for m in mcols for s in ("OR", "p")] + \
          ["NEG_min_allele", "NEG_min_allele_p", "NEG_age_auc", "NEG_age_p", "hamming1_component"]
    fh.write("\t".join(hdr) + "\n")
    for c in order_rows:
        c = int(c)
        rw, r, inf = raw[c], res[c], info[c]
        comp = comp_up.get(c, comp_dn.get(c, -1))
        vals = [rw["sets"], inf["seq"], rw["length"], inf["v"], f"{inf['v_frac']:.2f}", inf["vfam"], inf["j"],
                rw["incidence"], r["n_T1D"], r["n_CTRL"], r["n_SDR"], r["n_FDR"]] + \
               [f"{100 * r[f'n_{g}'] / nG[g]:.1f}" for g in ("T1D", "CTRL", "SDR", "FDR")] + \
               [rw["p_up_marginal"], rw["p_dn_marginal"], rw["z_cmh_S1_age_size"], rw["z_cmh_S2_age_size_HLA"],
                rw["FWER_P0"], rw["FWER_P1"], rw["FWER_P2"], rw["nfolds_selected_up"], rw["nfolds_selected_dn"]] + \
               [f"{r[f'NEG_{m}_{s}']:.3g}" for m in mcols for s in ("OR", "p")] + \
               [r["NEG_min_allele"], f"{r['NEG_min_allele_p']:.3g}", f"{r['NEG_age_auc']:.3f}", f"{r['NEG_age_p']:.3g}",
                comp]
        fh.write("\t".join(str(v) for v in vals) + "\n")
with open(os.path.join(RES, "c2_background_characterisation.tsv"), "w") as fh:
    fh.write("set\tjunction_aa\tlength\tincidence\tv_family_majority\tNEG_min_marker\tNEG_min_marker_p"
             "\tNEG_min_allele\tNEG_min_allele_p\tNEG_age_auc\tNEG_age_p\n")
    for nm in ("BG_up", "BG_dn"):
        for c in sets[nm]:
            c = int(c)
            r = res[c]
            fh.write(f"{nm}\t{info[c]['seq']}\t{int(inc.length[c])}\t{int(inc.cnt[c])}\t{info[c]['vfam']}"
                     f"\t{r['NEG_min_marker']}\t{r['NEG_min_marker_p']:.3g}\t{r['NEG_min_allele']}"
                     f"\t{r['NEG_min_allele_p']:.3g}\t{r['NEG_age_auc']:.3f}\t{r['NEG_age_p']:.3g}\n")

# FWER-significant sequences summary
fw = [int(c) for c in allc if raw[int(c)]["FWER_P0"] == "True" or raw[int(c)]["FWER_P1"] == "True"
      or raw[int(c)]["FWER_P2"] == "True"]
fw_info = []
for c in fw:
    d_ = dict(seq=info[c]["seq"], v=info[c]["v"], j=info[c]["j"])
    d_.update({k: raw[c][k] for k in raw[c] if k != "col"})
    d_.update({k: v for k, v in res[c].items() if not k.startswith("T1D_")})
    fw_info.append(d_)
p("\nFWER-significant sequences:", json.dumps(fw_info, default=float))
with open(os.path.join(RES, "c2_candidate_characterisation.json"), "w") as fh:
    json.dump(dict(verification_failures=bad, n_alleles_scanned=len(al), aggregate=agg, holm_family=holm,
                   burden=burden, hamming1=dict(A_up=sizes_up, A_dn=sizes_dn, BG_up=sizes_bg),
                   posthoc_fisher_stratified_null=posthoc, fwer_sequences=fw_info,
                   runtime_s=time.perf_counter() - T0,
                   peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024), fh, indent=1, default=float)
p(f"\nDONE {time.perf_counter()-T0:.1f}s")
