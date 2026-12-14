"""C1 integrity verification of generated artifacts (V4 DS8, D2). Reads outputs only (and metadata)."""
import csv
import json
import os

import numpy as np

RES = "/workspace/results/statistics"
WORK = "/workspace/work/statistics"
LOG = open(os.path.join(WORK, "c1_verify.log"), "w")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")


with open(os.path.join(RES, "c1_repertoire_summary.tsv"), newline="") as fh:
    S = list(csv.DictReader(fh, delimiter="\t"))
J = json.load(open(os.path.join(RES, "c1_repertoire_pass.json")))
p("summary rows:", len(S), "distinct ids:", len({s["repertoire_id"] for s in S}))
p("all header_ok:", all(s["header_ok"] == "True" for s in S))
p("all junction_aa_unique:", all(s["junction_aa_unique"] == "True" for s in S))
p("sum n_rows:", sum(int(s["n_rows"]) for s in S), "json total_rows:", J["total_rows"])
for k in ["n_bad_field_rows", "n_empty_inner_lines", "n_templates_nonpositive", "n_templates_nonint"]:
    p(f"sum {k}:", sum(int(s[k]) for s in S))
p("max frac_junction_has_stop:", max(float(s["frac_junction_has_stop"]) for s in S),
  "max frac_junction_nonstd_char:", max(float(s["frac_junction_nonstd_char"]) for s in S))
nr = np.array([int(s["n_rows"]) for s in S])
tt = np.array([int(s["total_templates"]) for s in S])
mx = np.array([int(s["max_templates"]) for s in S])
grp = np.array([s["study_group_DESCRIPTIVE_ONLY_NOT_A_FEATURE"] for s in S])
p(f"n_rows: min {nr.min()} median {np.median(nr):.0f} max {nr.max()}; ratio max/min {nr.max()/nr.min():.1f}")
for g in ["T1D", "CTRL", "FDR", "SDR"]:
    x = nr[grp == g]
    p(f"  {g}: n_rows min {x.min()} median {np.median(x):.0f} max {x.max()}")
p(f"total templates all: {tt.sum():,}; per-rep min {tt.min()} median {np.median(tt):.0f} max {tt.max()}")
p(f"max templates single row: {mx.max()}; median per-rep max {np.median(mx):.0f}")
th = {int(k): v for k, v in J["templates_hist"].items()}
tot = sum(th.values())
p(f"rows templates==1: {th.get(1,0):,} ({th.get(1,0)/tot:.4f}); ==2 {th.get(2,0)/tot:.4f}; "
  f">=10 {sum(v for k, v in th.items() if k >= 10)/tot:.5f}; >1000 {th.get(1001,0)}")
for lab in ["True", "False"]:
    h = np.array(J["junction_len_hist"][lab])
    L = np.arange(len(h))
    c = np.cumsum(h) / h.sum()
    p(f"junction length (label {lab}): min {L[h > 0].min()} max {L[h > 0].max()} mean {(L*h).sum()/h.sum():.3f} "
      f"q01 {L[np.searchsorted(c, 0.01)]} q50 {L[np.searchsorted(c, 0.5)]} q99 {L[np.searchsorted(c, 0.99)]}")
p("frac_not_start_C overall (row-weighted):",
  f"{sum(float(s['frac_junction_not_start_C'])*int(s['n_rows']) for s in S)/nr.sum():.5f}",
  "frac_not_end_FW:", f"{sum(float(s['frac_junction_not_end_FW'])*int(s['n_rows']) for s in S)/nr.sum():.5f}")
p("n_distinct_v_call range:", min(int(s["n_distinct_v_call"]) for s in S), max(int(s["n_distinct_v_call"]) for s in S),
  "n_distinct_j_call range:", min(int(s["n_distinct_j_call"]) for s in S), max(int(s["n_distinct_j_call"]) for s in S),
  "n_distinct_d_call values:", sorted({s["n_distinct_d_call"] for s in S}))
p("JSON:", {k: J[k] for k in ["n_distinct_junction_aa", "same_rep_hash_dups", "max_incidence", "wallclock_stream_s",
                              "wallclock_total_s", "read_time_s", "proc_time_s", "peak_rss_mb", "n_v_call",
                              "n_j_call", "n_d_call", "n_vj_pairs", "headers_ok", "all_junction_unique"]})
p("incidence hist first 10:", J["incidence_hist_first30"][:10])
v = J["v_vocab"]
tot_v = sum(v.values())
fam = sum(c for k, c in v.items() if k.startswith("TCRBV") and "-" not in k)
p(f"V calls: family-only {fam/tot_v:.4f}, slash {sum(c for k, c in v.items() if '/' in k)/tot_v:.4f}, "
  f"unknown {v.get('unknown',0)/tot_v:.5f}, orphon(or09_02) {sum(c for k, c in v.items() if 'or09' in k)}, "
  f"TCRBVA* {sum(c for k, c in v.items() if k.startswith('TCRBVA'))}")
d = J["d_vocab"]
p("D calls:", {k: f"{c/sum(d.values()):.4f}" for k, c in d.items()})
