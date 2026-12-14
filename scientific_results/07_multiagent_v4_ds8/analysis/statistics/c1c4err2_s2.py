"""D16 reporting check S2 (D20): CSAS.LNEKLFF member V resolution vs the putative processing-batch flag.

Re-scans the original TSVs read-only with the exact c3s_s4.py member-retrieval rules (motif CSAS[A-Z]LNEKLFF at the
start of a row, length 12; member rows counted when the rarefied count at T* = min total templates is >= 1, rng
default_rng([SEED+3100, i]) with binomial thinning, identical to c3s_s4.py lines 62-101). Also records unrarefied
member rows and, label-free, every repertoire's counts of v_call == "TCRBV20" (family-level) and "TCRBV20-01".
Batch flag = frac_nonproductive_like > 0.01 (cycle-1 proxy; 128 repertoires). Label and study group: DISPLAY only.
Reporting only; no re-test of the family. Outputs: /workspace/results/statistics/c1c4err2_s2.json, log
/workspace/work/statistics/c1c4err2_s2.log.
"""
import csv
import json
import os
import re
import time

import numpy as np
from scipy import stats

DATA = "/workspace/data/ds8"
RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
SEED = 20261205
LOGF = open(os.path.join(WORK, "c1c4err2_s2.log"), "w")
T0 = time.perf_counter()


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGF.write(s + "\n")
    LOGF.flush()


with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
    meta = list(csv.DictReader(fh))
summ = list(csv.DictReader(open(os.path.join(RES, "c1_repertoire_summary.tsv")), delimiter="\t"))
assert [m["repertoire_id"] for m in meta] == [s["repertoire_id"] for s in summ]
N = len(meta)
y = np.array([m["label_positive"] == "True" for m in meta]).astype(int)
grp = np.array([m["study_group_description"] for m in meta])  # DISPLAY only
batch = np.array([float(s["frac_nonproductive_like"]) > 0.01 for s in summ])
fvfam = np.array([float(s["frac_v_family_only"]) for s in summ])
T_tot = np.array([int(float(s["total_templates"])) for s in summ])
TSTAR = int(T_tot.min())
p(f"N {N}; batch-flagged {int(batch.sum())}; T* {TSTAR}")
rx = re.compile(rb"^(CSAS[A-Z]LNEKLFF)\t([^\t]*)\t", re.M)
hits = []  # (i, seq, vcall, templates, rarefied)
nV20, nV2001 = np.zeros(N, int), np.zeros(N, int)
for i in range(N):
    raw = open(os.path.join(DATA, meta[i]["filename"]), "rb").read()
    nV20[i] = raw.count(b"\tTCRBV20\t")
    nV2001[i] = raw.count(b"\tTCRBV20-01\t")
    data = np.frombuffer(raw, np.uint8)
    h_end = int(np.argmax(data == 10))
    body = data[h_end + 1:]
    if body.shape[0] and body[-1] != 10:
        body = np.concatenate([body, np.array([10], np.uint8)])
    nl = np.flatnonzero(body == 10)
    tabs = np.flatnonzero(body == 9).reshape(-1, 4)
    n = nl.shape[0]
    assert tabs.shape[0] == n == int(summ[i]["n_rows"])
    st = tabs[:, 3] + 1
    nd = nl - st
    tv = np.zeros(n, np.int64)
    for d in range(int(nd.max())):
        mk = nd > d
        tv[mk] = tv[mk] * 10 + (body[st[mk] + d].astype(np.int64) - 48)
    assert int(tv.sum()) == T_tot[i]
    rng = np.random.default_rng([SEED + 3100, i])
    pi = TSTAR / T_tot[i]
    cr = tv if pi >= 1.0 else rng.binomial(tv, pi)
    text = raw[h_end + 1:]
    for mt in rx.finditer(text):
        row = int(np.searchsorted(nl, mt.start(), side="left"))
        hits.append((i, mt.group(1).decode(), mt.group(2).decode(), int(tv[row]), int(cr[row])))
    if (i + 1) % 150 == 0:
        p(f"[{i+1}/{N}] {time.perf_counter()-T0:.0f}s")
p(f"scan done {time.perf_counter()-T0:.0f}s; unrarefied member rows {len(hits)}")


def vstat(v):
    return "family_level" if v == "TCRBV20" else ("gene_level_V20-01" if v == "TCRBV20-01" else "other:" + v)


OUT = dict(TSTAR=TSTAR, n_batch=int(batch.sum()))
for mode in ("rarefied_S4", "unrarefied"):
    H = [h for h in hits if (h[4] >= 1 if mode == "rarefied_S4" else True)]
    carriers = sorted({h[0] for h in H})
    vc = {}
    for h in H:
        vc[vstat(h[2])] = vc.get(vstat(h[2]), 0) + 1
    # member rows by V status x batch
    rows_tab = {}
    for h in H:
        k = (vstat(h[2]), "batch" if batch[h[0]] else "nonbatch")
        rows_tab[k] = rows_tab.get(k, 0) + 1
    # carriers by status x batch x label
    car = []
    for i in carriers:
        sts = {vstat(h[2]) for h in H if h[0] == i}
        status = "family_only" if sts == {"family_level"} else ("gene_only" if sts == {"gene_level_V20-01"} else
                                                                  "mixed:" + "+".join(sorted(sts)))
        car.append(dict(i=i, status=status, batch=bool(batch[i]), y=int(y[i]), grp=str(grp[i]),
                        n_rows=sum(1 for h in H if h[0] == i),
                        rep_V20_family_frac=float(nV20[i] / max(nV20[i] + nV2001[i], 1))))
    ct = {}
    for c in car:
        k = f"{c['status']}|{'batch' if c['batch'] else 'nonbatch'}|{'T1D' if c['y'] else 'NEG'}"
        ct[k] = ct.get(k, 0) + 1
    nb_car = sum(c["batch"] for c in car)
    # carriage vs batch (descriptive Fisher), and expected number of family-level rows from each carrier's own
    # repertoire-level V20 family-level fraction (label-free baseline)
    pres = np.zeros(N, bool)
    pres[carriers] = True
    tab2 = [[int((pres & batch).sum()), int((~pres & batch).sum())], [int((pres & ~batch).sum()), int((~pres & ~batch).sum())]]
    fis = stats.fisher_exact(tab2)
    fam_frac = nV20 / np.maximum(nV20 + nV2001, 1)
    exp_fam = float(sum(fam_frac[h[0]] for h in H if vstat(h[2]) in ("family_level", "gene_level_V20-01")))
    obs_fam = vc.get("family_level", 0)
    lab_by_batch = {b: dict(T1D=f"{int((pres & batch_m & (y == 1)).sum())}/{int((batch_m & (y == 1)).sum())}",
                            NEG=f"{int((pres & batch_m & (y == 0)).sum())}/{int((batch_m & (y == 0)).sum())}")
                    for b, batch_m in (("batch", batch), ("nonbatch", ~batch))}
    grp_disp = {g: f"{int((pres & (grp == g)).sum())}/{int((grp == g).sum())}" for g in ["CTRL", "SDR", "FDR", "T1D"]}
    OUT[mode] = dict(n_member_rows=len(H), n_carriers=len(carriers), v_calls=vc,
                     member_rows_by_status_batch={f"{a}|{b}": v for (a, b), v in sorted(rows_tab.items())},
                     carriers_by_status_batch_label=dict(sorted(ct.items())), carriers_in_batch=int(nb_car),
                     carriage_vs_batch_table=tab2, fisher_OR=float(fis[0]), fisher_p=float(fis[1]),
                     observed_family_level_rows=int(obs_fam), expected_family_level_rows_from_rep_baseline=exp_fam,
                     label_display_by_batch=lab_by_batch, group_display=grp_disp, carriers=car)
    p(f"\n[{mode}] member rows {len(H)}; carriers {len(carriers)}; V calls {vc}")
    p(f"  member rows by V status x batch: {OUT[mode]['member_rows_by_status_batch']}")
    p(f"  carriers by status|batch|label: {OUT[mode]['carriers_by_status_batch_label']}")
    p(f"  carriers in batch {nb_car}/{len(carriers)} (dataset {int(batch.sum())}/{N} = {batch.mean():.3f}); 2x2 "
      f"[[car&batch, noncar&batch],[car&nonbatch, noncar&nonbatch]] = {tab2}; Fisher OR {fis[0]:.2f} p {fis[1]:.3g}")
    p(f"  family-level member rows observed {obs_fam} vs expected {exp_fam:.1f} from carriers' own repertoire-level "
      f"V20 family-level fractions")
    p(f"  label display by batch: {lab_by_batch}; group display: {grp_disp}")
    for c in car:
        p(f"    carrier rep#{c['i']:3d} {c['status']:18s} batch={int(c['batch'])} {('T1D' if c['y'] else 'NEG')} "
          f"rows={c['n_rows']} rep_V20_family_frac={c['rep_V20_family_frac']:.3f}")
# label-free baseline: V20 family-level resolution by batch
ff = nV20 / np.maximum(nV20 + nV2001, 1)
base = dict(V20_family_frac_batch=dict(mean=float(ff[batch].mean()), median=float(np.median(ff[batch])),
                                       q10_q90=[float(np.percentile(ff[batch], 10)), float(np.percentile(ff[batch], 90))]),
            V20_family_frac_nonbatch=dict(mean=float(ff[~batch].mean()), median=float(np.median(ff[~batch])),
                                          q10_q90=[float(np.percentile(ff[~batch], 10)),
                                                   float(np.percentile(ff[~batch], 90))]),
            mannwhitney_p=float(stats.mannwhitneyu(ff[batch], ff[~batch]).pvalue),
            n_zero_family_level_batch=int((nV20[batch] == 0).sum()), n_zero_family_level_nonbatch=int((nV20[~batch] == 0).sum()),
            frac_v_family_only_all_V_batch=float(fvfam[batch].mean()),
            frac_v_family_only_all_V_nonbatch=float(fvfam[~batch].mean()),
            V20_family_frac_by_label_DISPLAY=dict(T1D=float(ff[y == 1].mean()), NEG=float(ff[y == 0].mean())))
OUT["baseline_labelfree"] = base
p(f"\nLABEL-FREE baseline: per-repertoire fraction of V20 rows called family-level 'TCRBV20' (vs 'TCRBV20-01'): "
  f"batch mean {base['V20_family_frac_batch']['mean']:.3f} (median {base['V20_family_frac_batch']['median']:.3f}, "
  f"q10-q90 {base['V20_family_frac_batch']['q10_q90']}); non-batch mean {base['V20_family_frac_nonbatch']['mean']:.3f} "
  f"(median {base['V20_family_frac_nonbatch']['median']:.3f}, q10-q90 {base['V20_family_frac_nonbatch']['q10_q90']}); "
  f"MWU p {base['mannwhitney_p']:.3g}; repertoires with zero 'TCRBV20' rows: batch {base['n_zero_family_level_batch']}, "
  f"non-batch {base['n_zero_family_level_nonbatch']}; frac_v_family_only (all V) batch "
  f"{base['frac_v_family_only_all_V_batch']:.3f} vs {base['frac_v_family_only_all_V_nonbatch']:.3f}; by label (display) "
  f"{base['V20_family_frac_by_label_DISPLAY']}")
json.dump(OUT, open(os.path.join(RES, "c1c4err2_s2.json"), "w"), indent=1)
p(f"DONE {time.perf_counter()-T0:.0f}s")
