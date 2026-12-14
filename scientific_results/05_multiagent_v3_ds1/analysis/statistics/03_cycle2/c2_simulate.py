"""Cycle 2 label-free sensitivity simulation (R-P). RANDOM LABELS ONLY; never reads label_positive.

Generative models
  convergent : in carrier repertoires, w eligible private junctions (central length >= motif length)
               are chosen at random and a motif instance overwrites a random window of the central
               region (length, flanks and privateness preserved; implanted strings are checked to be
               globally novel). Motif seed residues ~ pooled central-region aa frequencies.
               deg0  : fixed 4-residue core.
               deg1  : 5 positions, each substituted w.p. 0.3 by a BLOSUM62-positive neighbour.
               deg2  : 5 positions, each substituted w.p. 0.3 by a background-frequency residue.
               flank : deg1 motif written at junction indices 1..5 (3 flank + 2 central residues).
  privateness: in signal-class repertoires m shared rows (incidence >= 2) become novel private
               near-variants (one central substitution). If a string's incidence drops to 1, the
               remaining holder gains it as a private junction. No motif structure.
Inference shortcut for power: observed statistics of each implanted replicate are referred to a
base-data permutation null (B_null rows); validated against exact per-replicate nulls (check below).
"""
import os
import sys
import json
import time
import argparse

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c2_core as C  # noqa: E402

OUT_DIR = "/workspace/results/statistics/03_cycle2_design"
CKPT = "/workspace/work/statistics/03_cycle2/sim_checkpoint.json"
SEED_NULL = 20261128
SEED_CAL = 20261129
SEED_SIM = 20261130
SEED_CHECK = 20261131

BLOSUM_POS = {"A": "S", "R": "KQ", "N": "DHS", "D": "EN", "C": "", "Q": "EKR", "E": "DQK", "G": "",
              "H": "NY", "I": "LMV", "L": "IMV", "K": "REQ", "M": "ILV", "F": "WY", "P": "",
              "S": "ANT", "T": "S", "W": "FY", "Y": "FHW", "V": "ILM"}

# witness counts per carrier repertoire (rows of 25,000): 0.02% 0.05% 0.1% 0.25% 0.5% 1%
# Frozen grid (placed after a logged label-free pilot, pilot_grid_R6.json, showed saturation at
# >= 0.05% for homogeneous implants). Witness counts: 2=0.008%, 5=0.02%, 12=0.05%, 62=0.25%, 250=1%.
SCENARIOS = [
    {"id": "N1_label_independent_implant", "kind": "conv", "deg": "deg1", "w": 125, "carriers": "random25", "R": 60},
    {"id": "S01_deg0_w0.008_prev100", "kind": "conv", "deg": "deg0", "w": 2, "carriers": "all"},
    {"id": "S02_deg0_w0.02_prev100", "kind": "conv", "deg": "deg0", "w": 5, "carriers": "all"},
    {"id": "S03_deg1_w0.008_prev100", "kind": "conv", "deg": "deg1", "w": 2, "carriers": "all"},
    {"id": "S04_deg1_w0.02_prev100", "kind": "conv", "deg": "deg1", "w": 5, "carriers": "all"},
    {"id": "S05_deg1_w0.05_prev100", "kind": "conv", "deg": "deg1", "w": 12, "carriers": "all"},
    {"id": "S06_deg2_w0.05_prev100", "kind": "conv", "deg": "deg2", "w": 12, "carriers": "all"},
    {"id": "S07_deg2_w0.25_prev100", "kind": "conv", "deg": "deg2", "w": 62, "carriers": "all"},
    {"id": "S08_hetero3_deg1_w0.02_each1of3", "kind": "conv", "deg": "deg1", "w": 5, "carriers": "hetero3"},
    {"id": "S09_hetero3_deg1_w0.05_each1of3", "kind": "conv", "deg": "deg1", "w": 12, "carriers": "hetero3"},
    {"id": "S10_subgroup20_deg1_w0.25", "kind": "conv", "deg": "deg1", "w": 62, "carriers": "sub10"},
    {"id": "S11_subgroup20_deg1_w1.00", "kind": "conv", "deg": "deg1", "w": 250, "carriers": "sub10"},
    {"id": "S12_hetero10_deg1_w1.00_each5reps", "kind": "conv", "deg": "deg1", "w": 250, "carriers": "hetero10"},
    {"id": "S13_bidirectional_deg1_w0.02_each", "kind": "conv", "deg": "deg1", "w": 5, "carriers": "bidir"},
    {"id": "S14_flankspill_deg1_w1.00_prev100", "kind": "conv", "deg": "flank", "w": 250, "carriers": "all"},
    {"id": "S15_privateness_m160", "kind": "priv", "m": 160},
    {"id": "S16_privateness_m320", "kind": "priv", "m": 320},
    {"id": "S17_privateness_m640", "kind": "priv", "m": 640},
]


class Sim:
    def __init__(self, base, feat):
        self.base = base
        self.feat = feat
        self.pf0 = base["n_private"] / base["n_unique"]
        self.inc = base["inc"]
        # central background aa frequencies (label-free)
        cnt = np.zeros(20)
        for pe in base["priv_elig"]:
            cen = "".join(s[C.NFLANK:len(s) - C.CFLANK] for s in pe)
            b = np.bincount(C.LUT[np.frombuffer(cen.encode("ascii"), dtype=np.uint8)], minlength=256)[:20]
            cnt += b
        cnt[C.AA.index("C")] = 0
        self.bg = cnt / cnt.sum()
        self.lens = [np.fromiter(map(len, pe), dtype=np.int64, count=len(pe)) for pe in base["priv_elig"]]
        self.holders = {}
        for r, sh in enumerate(base["shared"]):
            for s in sh:
                self.holders.setdefault(s, []).append(r)

    def seed_motif(self, rng, m):
        return "".join(C.AA[i] for i in rng.choice(20, size=m, p=self.bg))

    def instance(self, rng, seed, deg):
        if deg == "deg0":
            return seed
        out = []
        for c in seed:
            if rng.random() < 0.3:
                if deg in ("deg1", "flank"):
                    nb = BLOSUM_POS[c]
                    out.append(nb[rng.integers(len(nb))] if nb else c)
                else:
                    p = self.bg.copy()
                    p[C.AA.index(c)] = 0
                    out.append(C.AA[rng.choice(20, p=p / p.sum())])
            else:
                out.append(c)
        return "".join(out)

    def implant_conv(self, rng, plan, w, deg):
        """plan: list of (seed, carriers). Returns added, add_r, removed, rem_r, d_npriv, n_collisions."""
        added, add_r, removed, rem_r = [], [], [], []
        added_set = set()
        coll = 0
        used = {}
        m = 4 if deg == "deg0" else 5
        for seed, carriers in plan:
            for r in carriers:
                pe = self.base["priv_elig"][r]
                cand = np.where(self.lens[r] >= C.NFLANK + C.CFLANK + m)[0]
                u = used.setdefault(r, set())
                cand = np.array([i for i in cand if i not in u], dtype=np.int64)
                pick = rng.choice(cand, size=min(w, len(cand)), replace=False)
                for i in np.sort(pick):
                    s = pe[i]
                    u.add(int(i))
                    L = len(s)
                    ok = False
                    for _try in range(5):
                        inst = self.instance(rng, seed, deg)
                        if deg == "flank":
                            pos = 1
                        else:
                            pos = C.NFLANK + int(rng.integers(0, L - C.NFLANK - C.CFLANK - m + 1))
                        s2 = s[:pos] + inst + s[pos + m:]
                        if s2 != s and s2 not in self.inc and s2 not in added_set:
                            ok = True
                            break
                        if s2 == s and deg == "deg0":
                            break
                    if not ok:
                        coll += 1
                        continue
                    added.append(s2)
                    add_r.append(r)
                    added_set.add(s2)
                    removed.append(s)
                    rem_r.append(r)
        return added, np.array(add_r, dtype=np.int64), removed, np.array(rem_r, dtype=np.int64), np.zeros(C.NREP), coll

    def implant_priv(self, rng, carriers, m):
        added, add_r = [], []
        added_set = set()
        d_npriv = np.zeros(C.NREP)
        conv = {}
        coll = 0
        for r in carriers:
            sh = self.base["shared"][r]
            pick = np.sort(rng.choice(len(sh), size=min(m, len(sh)), replace=False))
            for i in pick:
                s = sh[i]
                L = len(s)
                ok = False
                for _try in range(10):
                    pos = int(rng.integers(C.NFLANK, L - C.CFLANK)) if L >= 9 else int(rng.integers(0, L))
                    p = self.bg.copy()
                    if s[pos] in C.AA:
                        p[C.AA.index(s[pos])] = 0
                    s2 = s[:pos] + C.AA[rng.choice(20, p=p / p.sum())] + s[pos + 1:]
                    if s2 not in self.inc and s2 not in added_set:
                        ok = True
                        break
                if not ok:
                    coll += 1
                    continue
                added_set.add(s2)
                d_npriv[r] += 1
                conv.setdefault(s, []).append(r)
                if C.is_eligible(s2):
                    added.append(s2)
                    add_r.append(r)
        for s in sorted(conv):
            rem = [h for h in self.holders[s] if h not in conv[s]]
            if len(rem) == 1:
                h = rem[0]
                d_npriv[h] += 1
                if C.is_eligible(s):
                    added.append(s)
                    add_r.append(h)
        return added, np.array(add_r, dtype=np.int64), [], np.zeros(0, dtype=np.int64), d_npriv, coll

    def modified_features(self, added, add_r, removed, rem_r):
        feat = {}
        fa = C.featurize(added, add_r) if len(added) else None
        fr = C.featurize(removed, rem_r) if len(removed) else None
        for key in C.REP_NAMES + ["c2", "nel", "lensum"]:
            v = self.feat[key].copy()
            if fa is not None:
                v = v + fa[key]
            if fr is not None:
                v = v - fr[key]
            feat[key] = v
        return feat


def null_matrix(P, Ylab, chunk=250):
    res = {"P4": [], "P4adj": [], "C2": [], "B0": []}
    for s in range(0, Ylab.shape[0], chunk):
        st = C.all_stats(C.weights_from_labels(Ylab[s:s + chunk]), P)
        for k in res:
            res[k].append(st[k])
    return {k: (np.vstack(v) if v[0].ndim == 2 else np.concatenate(v)) for k, v in res.items()}


def test_against_null(obs, null):
    """obs: dict of 1-row stats; null: dict of null matrices. Returns p-values."""
    out = {}
    for key in ("P4", "P4adj", "C2"):
        M = np.vstack([np.atleast_2d(obs[key]), null[key]])
        p, raw, adj = C.minp_test(M)
        out[key] = p
        if key == "P4":
            out["P4_comp_adj"] = adj.tolist()
            out["P4_comp_raw"] = raw.tolist()
            out["P4_argmin"] = int(np.argmin(raw))
    M = np.concatenate([np.atleast_1d(obs["B0"]), null["B0"]])
    out["B0"] = float(C.col_pvals_upper(M[:, None])[0, 0])
    return out


def balanced_labels(rng):
    return rng.permutation(np.r_[np.ones(50, dtype=np.int64), np.zeros(50, dtype=np.int64)])


def make_plan(sim, rng, sc, y):
    pos = np.where(y == 1)[0]
    neg = np.where(y == 0)[0]
    m = 4 if sc["deg"] == "deg0" else 5
    if sc["carriers"] == "all":
        return [(sim.seed_motif(rng, m), pos)]
    if sc["carriers"] == "random25":
        return [(sim.seed_motif(rng, m), np.sort(rng.choice(C.NREP, 25, replace=False)))]
    if sc["carriers"] == "sub10":
        return [(sim.seed_motif(rng, m), np.sort(rng.choice(pos, 10, replace=False)))]
    if sc["carriers"] in ("hetero3", "hetero10"):
        ng = 3 if sc["carriers"] == "hetero3" else 10
        perm = rng.permutation(pos)
        return [(sim.seed_motif(rng, m), np.sort(g)) for g in np.array_split(perm, ng)]
    if sc["carriers"] == "bidir":
        return [(sim.seed_motif(rng, m), pos), (sim.seed_motif(rng, m), neg)]
    raise ValueError(sc)


def run_replicate(sim, null, sc, si, rep, return_data=False):
    rng = np.random.default_rng([SEED_SIM, si, rep])
    y = balanced_labels(rng)
    if sc["kind"] == "conv":
        plan = make_plan(sim, rng, sc, y)
        added, add_r, removed, rem_r, d_np, coll = sim.implant_conv(rng, plan, sc["w"], sc["deg"])
        motifs = [p[0] for p in plan]
    else:
        added, add_r, removed, rem_r, d_np, coll = sim.implant_priv(rng, np.where(y == 1)[0], sc["m"])
        motifs = []
    feat = sim.modified_features(added, add_r, removed, rem_r)
    pf = (sim.base["n_private"] + d_np) / sim.base["n_unique"]
    P = C.prepare(feat, pf)
    obs = C.all_stats(C.weights_from_labels(y), P)
    res = test_against_null(obs, null)
    res.update({"n_added": len(added), "collisions": coll, "motifs": motifs,
                "d_pf_class_diff": float(pf[y == 1].mean() - pf[y == 0].mean())})
    if return_data:
        return res, P, y
    return res


def summarise(rows, alpha=0.05):
    out = {}
    n = len(rows)
    for key in ("P4", "P4adj", "C2", "B0"):
        k = int(sum(r[key] <= alpha for r in rows))
        out[key] = {"rate": k / n, "mc_se": C.binom_se(k, n), "k": k, "n": n}
    k = int(sum(r["P4"] <= 0.0125 for r in rows))
    out["P4_at_0.0125"] = {"rate": k / n, "mc_se": C.binom_se(k, n), "k": k, "n": n}
    am = np.bincount([r["P4_argmin"] for r in rows], minlength=len(C.COMPONENTS))
    out["P4_argmin_component_counts"] = dict(zip(C.COMPONENTS, am.tolist()))
    if "collisions" in rows[0]:
        out["mean_collisions"] = float(np.mean([r["collisions"] for r in rows]))
        out["mean_added"] = float(np.mean([r["n_added"] for r in rows]))
        out["mean_pf_class_diff"] = float(np.mean([r["d_pf_class_diff"] for r in rows]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=40)
    ap.add_argument("--B_null", type=int, default=999)
    ap.add_argument("--n_cal", type=int, default=1000)
    ap.add_argument("--only", type=str, default="")
    ap.add_argument("--n_check", type=int, default=3)
    ap.add_argument("--B_check", type=int, default=499)
    ap.add_argument("--tag", type=str, default="power_simulation_cycle2")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    t_all = time.perf_counter()
    os.makedirs(OUT_DIR, exist_ok=True)
    C.log("loading base (label-free)")
    base = C.load_base()
    C.log(f"loaded in {base['load_s']:.1f}s; global unique {base['n_global_unique']}")
    t0 = time.perf_counter()
    feat = C.base_features(base)
    t_feat = time.perf_counter() - t0
    C.log(f"base featurisation {t_feat:.1f}s; eligible private per rep median {np.median(feat['nel'])}")
    sim = Sim(base, feat)
    pf0 = sim.pf0
    t0 = time.perf_counter()
    P0 = C.prepare(feat, pf0)
    t_prep = time.perf_counter() - t0
    nfeat = {k: int(P0["X"][k].shape[1]) for k in C.REP_NAMES}
    C.log(f"prepare {t_prep:.2f}s; features kept {nfeat}; C2 cols {P0['X2'].shape[1]}")

    # base permutation null + independent calibration label vectors (random labels only)
    rng_n = np.random.default_rng(SEED_NULL)
    Ynull = np.array([balanced_labels(rng_n) for _ in range(args.B_null)])
    rng_c = np.random.default_rng(SEED_CAL)
    Ycal = np.array([balanced_labels(rng_c) for _ in range(args.n_cal)])
    t0 = time.perf_counter()
    null = null_matrix(P0, Ynull)
    t_null = time.perf_counter() - t0
    C.log(f"base null ({args.B_null} label vectors) {t_null:.1f}s")
    cal = null_matrix(P0, Ycal)
    cal_rows = []
    for i in range(args.n_cal):
        obs = {k: (cal[k][i:i + 1] if cal[k].ndim == 2 else cal[k][i:i + 1]) for k in cal}
        cal_rows.append(test_against_null(obs, null))
    null_cal = {"description": "N0: random labels on unmodified data, each tested against the base null",
                "summary": summarise(cal_rows),
                "summary_alpha_0.0125": {k: float(np.mean([r[k] <= 0.0125 for r in cal_rows])) for k in ("P4", "P4adj", "C2", "B0")},
                "ks_uniform_P4": None}
    from scipy import stats as ss
    null_cal["ks_uniform_P4"] = float(ss.kstest([r["P4"] for r in cal_rows], "uniform").pvalue)
    null_quant = {"P4_component_q95": np.quantile(null["P4"], 0.95, axis=0).tolist(),
                  "P4_components": C.COMPONENTS}
    C.log(f"N0 type I P4 {null_cal['summary']['P4']}")

    ck = {}
    if args.resume and os.path.exists(CKPT):
        with open(CKPT) as fh:
            ck = json.load(fh)
    results = ck.get("scenarios", {})
    timing = ck.get("timing", {})
    only = set(args.only.split(",")) if args.only else None
    for si, sc in enumerate(SCENARIOS):
        if only and sc["id"] not in only:
            continue
        if sc["id"] in results and results[sc["id"]].get("complete"):
            continue
        R = sc.get("R", args.R)
        rows = []
        t0 = time.perf_counter()
        for rep in range(R):
            rows.append(run_replicate(sim, null, sc, si, rep))
        dt = time.perf_counter() - t0
        results[sc["id"]] = {"spec": sc, "summary": summarise(rows), "complete": True,
                             "per_replicate": [{k: r[k] for k in ("P4", "P4adj", "C2", "B0", "P4_argmin", "collisions", "n_added", "motifs")} for r in rows],
                             "seconds": dt, "sec_per_replicate": dt / R}
        timing[sc["id"]] = dt / R
        s = results[sc["id"]]["summary"]
        C.log(f"{sc['id']}: P4 {s['P4']['rate']:.3f} (se {s['P4']['mc_se']:.3f}) P4adj {s['P4adj']['rate']:.3f} "
              f"C2 {s['C2']['rate']:.3f} B0 {s['B0']['rate']:.3f}  [{dt / R:.2f}s/rep]")
        with open(CKPT, "w") as fh:
            json.dump(C.to_py({"scenarios": results, "timing": timing, "partial": True}), fh)

    # validation of the base-null shortcut: exact per-replicate permutation nulls
    checks = []
    check_sc = [s for s in SCENARIOS if s["id"] in ("N1_label_independent_implant", "S04_deg1_w0.02_prev100", "S17_privateness_m640")]
    for j, sc in enumerate(check_sc[:args.n_check]):
        si = SCENARIOS.index(sc)
        t0 = time.perf_counter()
        res, P, y = run_replicate(sim, null, sc, si, 0, return_data=True)
        rng_k = np.random.default_rng([SEED_CHECK, j])
        Yk = np.array([rng_k.permutation(y) for _ in range(args.B_check)])
        own = null_matrix(P, Yk)
        obs = C.all_stats(C.weights_from_labels(y), P)
        exact = test_against_null(obs, own)
        checks.append({"scenario": sc["id"], "replicate": 0,
                       "p_base_null": {k: res[k] for k in ("P4", "P4adj", "C2", "B0")},
                       "p_exact_null": {k: exact[k] for k in ("P4", "P4adj", "C2", "B0")},
                       "P4_component_q95_base": np.quantile(null["P4"], 0.95, axis=0).tolist(),
                       "P4_component_q95_exact": np.quantile(own["P4"], 0.95, axis=0).tolist(),
                       "C2_q95_base": np.quantile(null["C2"], 0.95, axis=0).tolist(),
                       "C2_q95_exact": np.quantile(own["C2"], 0.95, axis=0).tolist(),
                       "seconds": time.perf_counter() - t0})
        C.log(f"check {sc['id']}: base {checks[-1]['p_base_null']} exact {checks[-1]['p_exact_null']}")

    out = {"label_mode": "random/permuted only (no real labels read)",
           "seeds": {"null": SEED_NULL, "calibration": SEED_CAL, "simulation": SEED_SIM, "check": SEED_CHECK},
           "params": vars(args), "features_kept": nfeat, "c2_columns": int(P0["X2"].shape[1]),
           "eligible_private_per_rep": {"median": float(np.median(feat["nel"])), "min": int(feat["nel"].min()), "max": int(feat["nel"].max())},
           "central_bg_freq": dict(zip(C.AA, sim.bg.tolist())),
           "timing_s": {"load": base["load_s"], "featurise": t_feat, "prepare": t_prep,
                        "null_per_label_vector": t_null / args.B_null, "total": time.perf_counter() - t_all},
           "null_calibration_N0": null_cal, "null_component_quantiles": null_quant,
           "scenarios": results, "base_null_shortcut_checks": checks,
           "complete": all(results.get(s["id"], {}).get("complete") for s in SCENARIOS if not only or s["id"] in only)}
    path = os.path.join(OUT_DIR, args.tag + ".json")
    with open(path, "w") as fh:
        json.dump(C.to_py(out), fh, indent=1)
    C.log(f"wrote {path}; total {time.perf_counter() - t_all:.1f}s; maxrss {C.maxrss_mb():.0f} MB")


if __name__ == "__main__":
    main()
