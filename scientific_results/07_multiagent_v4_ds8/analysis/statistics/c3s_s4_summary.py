"""C3s S4 summary (descriptive) from c3_s4_families_EXPLORATORY.json: cache-vs-scan agreement (n_mem, dominant member)
and V-call concentration of member rows per list (DISPLAY; families are V-agnostic)."""
import json

import numpy as np

d = json.load(open("/workspace/results/statistics/c3_s4_families_EXPLORATORY.json"))
fam = d["families"]
nm_ok = sum(f["n_mem_cache"] == f["n_mem_scan"] for f in fam)
dom_ok = sum(f["dominant_member_cache"] in [m for m, c in f["members_scan_incidence"]
                                            if c == f["members_scan_incidence"][0][1]] for f in fam)
inc_ok = sum(f["members_scan_incidence"][0][1] == f["max_member_incidence"] for f in fam)
print(f"n families {len(fam)}; occ match {sum(f['occ_match'] for f in fam)}; n_mem match {nm_ok}; dominant member among "
      f"max-incidence members {dom_ok}; max incidence match {inc_ok}")
for lst in ("M_up", "M_dn", "C_up", "C_dn", "PC1_FWER"):
    fs = [f for f in fam if any(t.startswith(lst) for t in f["lists"])]
    vfrac = []
    for f in fs:
        tot = sum(c for _, c in f["top_v_calls_DISPLAY"])  # top-4 only; use top-1 / total member rows below
        rows = sum(c for _, c in f["members_scan_incidence"])
        vfrac.append(f["top_v_calls_DISPLAY"][0][1] / rows if rows else np.nan)
    fp = [f["frac_pos"] for f in fs]
    fn = [f["frac_neg"] for f in fs]
    print(f"{lst}: n {len(fs)} median top-V fraction of member rows {np.nanmedian(vfrac):.2f} "
          f"[{np.nanmin(vfrac):.2f}-{np.nanmax(vfrac):.2f}]; median occupancy frac T1D-label {np.median(fp):.3f} "
          f"vs negatives {np.median(fn):.3f}; median z_M {np.median([f['z_M'] for f in fs]):.2f} z_C "
          f"{np.median([f['z_C'] for f in fs]):.2f} z_PC {np.median([f['z_PC'] for f in fs]):.2f}")
