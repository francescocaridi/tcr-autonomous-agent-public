"""Erratum D8 arithmetic (wording/reporting support only).

Reads ONLY existing JSON artifacts. No analysis is re-run, no labels are used,
nothing is written to disk. Output goes to stdout only.
"""
import json
import math
from statistics import NormalDist

POWER = "/workspace/results/statistics/01_design/power_simulation_random_labels.json"
A1 = "/workspace/results/statistics/02_cycle1_primary/amendment_A1/amendment_A1_results.json"
A1_TEST = "/workspace/work/statistics/02_A1_test_random_labels/amendment_A1_results.json"

with open(POWER) as f:
    pw = json.load(f)
with open(A1) as f:
    a1 = json.load(f)
with open(A1_TEST) as f:
    a1t = json.load(f)

n = pw["n_rep"]
print("n_rep (replicates per scenario) =", n, "; n_null =", pw["n_null"])
print("critical_level:", pw["critical_level"])

# 1. P1 critical value at alpha/3 (normal approximation, as in design section 6)
mu, sd = pw["null_h1_mean"][0], pw["null_h1_sd"][0]
z = NormalDist().inv_cdf(1 - 0.05 / 3)
print(f"P1 null mean {mu:.5f}, SD {sd:.5f}, z(1-0.05/3) {z:.4f}, crit {mu + z*sd:.4f}")


def se(p):
    return math.sqrt(p * (1 - p) / n)


# 2. Per-scenario power and MC SE
print("\nscenario | M | P1 power (median AUC) [SE] | TPM [SE] | K(0.01) [SE] | P3 [SE]")
all_se = []
for s in pw["scenarios"]:
    p1 = s["h1_power"][0]
    med = s["h1_median_stat"][0]
    vals = [p1, s["TPM_power"], s["K_power"], s["T_power_two_sided"]]
    ses = [se(v) for v in vals]
    all_se += ses
    print(f"{s['name']} | {s['M']} | {p1:.2f} ({med:.3f}) [{ses[0]:.4f}] | "
          f"{vals[1]:.2f} [{ses[1]:.4f}] | {vals[2]:.2f} [{ses[2]:.4f}] | {vals[3]:.2f} [{ses[3]:.4f}]")
print(f"max MC SE over reported cells = {max(all_se):.4f}; theoretical max at p=0.5: {se(0.5):.4f}")

# 3. Share of each repertoire's unique sequences in the H1/P2 universe (incidence >= 3)
pub = a1["S2_publicness_and_direction_diagnostics"] if "S2_publicness_and_direction_diagnostics" in a1 else None
if pub is None:
    # locate the dict holding the inc strata generically
    def find(d):
        if isinstance(d, dict):
            if "inc3-5" in d and "inc>50" in d and isinstance(d["inc3-5"], dict) and "mean_pos" in d["inc3-5"]:
                return d
            for v in d.values():
                r = find(v)
                if r is not None:
                    return r
        return None
    pub = find(a1)
for cls in ("mean_pos", "mean_neg"):
    ge3 = sum(pub[k][cls] for k in ("inc3-5", "inc6-10", "inc11-50", "inc>50"))
    print(f"{cls}: incidence>=3 share = {ge3:.4f}; inc2 = {pub['inc2'][cls]:.4f}")

# 4. S1 arithmetic from stored per-repeat AUCs
s1 = a1["S1_classmatched_partner_control"]
P = s1["auc_partner_removed"]["mean"]
R = s1["auc_random_removed_frozen"]["mean"]
C = s1["auc_classmatched_removed"]["mean"]
print(f"\nS1: partner {P:.5f}, frozen random {R:.5f}, class-matched {C:.5f}")
print(f"share of frozen gap reproduced by class matching = (R-C)/(R-P) = {(R-C)/(R-P):.4f}")
rc = [r - c for r, c in zip(s1["auc_random_removed_frozen"]["per_repeat"],
                            s1["auc_classmatched_removed"]["per_repeat"])]
print(f"random minus class-matched: mean {sum(rc)/len(rc):.4f}; positive in {sum(x > 0 for x in rc)}/{len(rc)}")

# 5. Null correlation of posdir / negdir AUCs implied by the stored null SDs
d = None
def findd(x):
    if isinstance(x, dict):
        if "posdir_only" in x and "difference_pos_minus_neg" in x:
            return x
        for v in x.values():
            r = findd(v)
            if r is not None:
                return r
    return None
d = findd(a1)
sp, sn = d["posdir_only"]["null_sd"], d["negdir_only"]["null_sd"]
sdiff, smean = d["difference_pos_minus_neg"]["null_sd"], d["mean_of_pos_and_neg"]["null_sd"]
rho_diff = (sp**2 + sn**2 - sdiff**2) / (2 * sp * sn)
rho_mean = (4 * smean**2 - sp**2 - sn**2) / (2 * sp * sn)
print(f"\nimplied null corr(posdir, negdir): from diff SD {rho_diff:.4f}; from mean SD {rho_mean:.4f}")

# 6. O2 verification in the random-label A1 test JSON
def findlen(x, path=""):
    out = []
    if isinstance(x, dict):
        for k, v in x.items():
            if k == "length" and isinstance(v, dict) and "p_two_sided_matched_resample" in v:
                out.append((path, v["p_two_sided_matched_resample"], v.get("difference")))
            else:
                out += findlen(v, path + "/" + str(k))
    return out
print("\nrandom-label A1 test: length matched-resample p by subset")
for pth, p, diff in findlen(a1t):
    print(f"  {pth}: p = {p:.6f}, difference = {diff:.4f}")
