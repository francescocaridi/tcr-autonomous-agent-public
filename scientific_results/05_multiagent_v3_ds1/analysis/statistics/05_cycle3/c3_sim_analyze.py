"""D21: analyse stored simulation score matrices (random labels only).

For each replicate the stored label-free score matrix is tested with the frozen P5 machinery
(single-step minP over the chosen components, two-sided |mean difference|, B permutations of the
replicate's own random label vector; observed included). Power = fraction of replicates with
p <= 0.05, with exact Clopper-Pearson 95% intervals. N0 calibration: base (no-implant) scores with
many independent random balanced label vectors.

Usage: c3_sim_analyze.py --tag TAG --mode pilot|final --out PATH [--B 999] [--permseed S]
       [--n0 2000] [--final_set g_ind1,...]
"""
import os
import sys
import json
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c3_core as C

WORK = "/workspace/work/statistics/05_cycle3"

PILOT_SETS = {
    "S01": ["g_ind1"],
    "S02": ["g_ind1", "g_ind2"],
    "S03": ["g_ind1", "g_tail"],
    "S04": ["g_ind1", "l5_tail"],
    "S05": ["g_ind1", "l6_tail"],
    "S06": ["g_ind1", "l6_ind1"],
    "S07": ["g_ind1", "g_tail", "l5_tail"],
    "S08": ["g_ind1", "g_tail", "l6_tail"],
    "S09": ["g_ind1", "g_ind2", "l5_tail", "l6_tail"],
    "S10": ["g_ind1", "l5_lr"],
    "S11": ["g_ind1", "g_lr", "l5_lr", "l6_lr"],
    "S12": ["g_ind1", "g_ind2", "l6_ind1", "l6_ind2"],
}
FAMILY = lambda sid: sid.split("_")[0]


def load(tag):
    z = np.load(os.path.join(WORK, f"sim_{tag}.npz"), allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    names = [f"{kd}_{a}" for kd in meta["kinds"] for a in meta["aggs"]]
    S = z["S"]
    S = S.reshape(S.shape[0], S.shape[1], -1)
    return z, meta, names, S


def pvals(S, Y, cols, B, permseed):
    out = np.empty(S.shape[0])
    comp = np.empty((S.shape[0], len(cols)))
    for i in range(S.shape[0]):
        y = Y[i].astype(np.int64)
        r = C.minp_test(S[i][:, cols], y, C.perm_labels(y, B, permseed + i))
        out[i] = r["P"]
        comp[i] = r["comp_raw_p"]
    return out, comp


def summarise(sids, p, alpha=0.05):
    res = {}
    for s in sorted(set(sids)):
        m = sids == s
        x = int(np.sum(p[m] <= alpha))
        n = int(m.sum())
        res[s] = {"x": x, "n": n, "power": x / n, "cp95": C.clopper_pearson(x, n)}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--mode", choices=["pilot", "final"], required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--B", type=int, default=999)
    ap.add_argument("--permseed", type=int, default=20261340)
    ap.add_argument("--n0", type=int, default=2000)
    ap.add_argument("--n0seed", type=int, default=20261350)
    ap.add_argument("--final_set", default="")
    a = ap.parse_args()
    z, meta, names, S = load(a.tag)
    sids = np.array([str(s) for s in z["sid"]])
    Y = z["Y"]
    out = {"tag": a.tag, "mode": a.mode, "B": a.B, "permseed": a.permseed, "candidate_names": names,
           "sim_meta": meta, "n_replicates": int(len(sids))}
    sets = PILOT_SETS if a.mode == "pilot" else {"FINAL": a.final_set.split(",")}
    out["sets"] = sets
    table = {}
    for name, comps in sets.items():
        cols = [names.index(c) for c in comps]
        p, comp = pvals(S, Y, cols, a.B, a.permseed)
        summ = summarise(sids, p)
        fam = {}
        for s, v in summ.items():
            fam.setdefault(FAMILY(s), []).append(v["power"])
        table[name] = {"components": comps, "per_scenario": summ,
                       "family_mean_power": {f: float(np.mean(v)) for f, v in fam.items()}}
        if a.mode == "final":
            table[name]["component_power"] = {
                c: summarise(sids, comp[:, j]) for j, c in enumerate(comps)}
            table[name]["replicate_p"] = {"sid": sids.tolist(), "p": p.tolist()}
    out["table"] = table
    if a.mode == "pilot":
        # Pre-declared rule (D21_status.md, written before this run): maximise the mean over the
        # families {SM1, SM2, SM3, SM4} of the family-mean pilot power; ties within 0.025 -> fewer
        # components, then lower set index.
        score = {n: float(np.mean([t["family_mean_power"].get(f, np.nan) for f in ("SM1", "SM2", "SM3", "SM4")]))
                 for n, t in table.items()}
        best = max(score.values())
        tied = [n for n in sorted(score) if score[n] >= best - 0.025]
        tied.sort(key=lambda n: (len(sets[n]), n))
        out["selection_score"] = score
        out["selected"] = tied[0]
        out["selected_components"] = sets[tied[0]]
        C.log(f"selection scores {score}")
        C.log(f"selected {tied[0]} {sets[tied[0]]}")
    else:
        cols = [names.index(c) for c in sets["FINAL"]]
        S0 = z["S0"].reshape(100, -1)[:, cols]
        rng = np.random.default_rng(a.n0seed)
        p0 = np.empty(a.n0)
        pc0 = np.empty((a.n0, len(cols)))
        for i in range(a.n0):
            y = rng.permutation(np.r_[np.ones(50, dtype=np.int64), np.zeros(50, dtype=np.int64)])
            r = C.minp_test(S0, y, C.perm_labels(y, a.B, a.n0seed + 1 + i))
            p0[i] = r["P"]
            pc0[i] = r["comp_raw_p"]
        x = int(np.sum(p0 <= 0.05))
        out["N0"] = {"n": a.n0, "x": x, "rate": x / a.n0, "cp95": C.clopper_pearson(x, a.n0),
                     "n0seed": a.n0seed, "B": a.B,
                     "rate_at_0.01": float(np.mean(p0 <= 0.01)), "rate_at_0.10": float(np.mean(p0 <= 0.10)),
                     "component_rates": [float(np.mean(pc0[:, j] <= 0.05)) for j in range(len(cols))],
                     "ks_uniform_pvalue": None}
        from scipy.stats import kstest
        out["N0"]["ks_uniform_pvalue"] = float(kstest(p0, "uniform").pvalue)
        out["base_score_spearman"] = np.corrcoef(np.argsort(np.argsort(S0, 0), 0).T)
        C.log(f"N0 rejection {x}/{a.n0}")
    for name, t in table.items():
        C.log(f"{name} {t['components']}: " + "; ".join(
            f"{s} {v['x']}/{v['n']}" for s, v in t["per_scenario"].items()))
    with open(a.out, "w") as fh:
        json.dump(C.to_py(out), fh, indent=1)


if __name__ == "__main__":
    main()
